"""Every reader of `hmmsearch --domtblout` must take the same fields.

This file exists because the same off-by-a-few bug has now been written three
times in this codebase, and each time it failed silently. A --domtblout row has
22 fixed columns followed by a free-text description, several of them integers,
so reading the wrong one yields a plausible value rather than an error:

    0   target name     the protein (hmmsearch puts the HMM in the QUERY slot)
    2   tlen            target length           <- read as the domain name
    3   query name      the Pfam family, "HAMP"
    4   query accession "PF00672.32"
    11  c-Evalue                                <- read as the domain score
    13  score           per-domain bit score
    15  hmm from        coordinates in the PROFILE
    16  hmm to                                  <- read as sequence coordinates
    17  ali from        coordinates in the SEQUENCE: what a design needs
    18  ali to
    19  env from        envelope coords on the sequence
    20  env to

prepare_rfdiffusion.py read 2 / 11 / 15 / 16. Field 2 is an integer, so
`domain == "HAMP"` never matched, every candidate was skipped with "no HAMP
domain in domtbl", and the stage wrote an empty table and exited 0.

The fixture below is a real two-protein table with coordinates chosen so that
every wrong field gives a visibly wrong answer: tlen, c-Evalue, hmm_from and
ali_from are all different numbers, and the profile coordinates are small while
the sequence coordinates are large.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "workflow" / "scripts"))

import extract_core_domains
import prepare_rfdiffusion


def _row(target, tlen, qname, qacc, c_eval, score, hmm_from, hmm_to,
         ali_from, ali_to, env_from, env_to):
    """One --domtblout data row, in HMMER's column order."""
    return " ".join(str(x) for x in [
        target, "-", tlen, qname, qacc, 300,        # 0-5
        "1.2e-40", 140.0, 0.1,                      # 6-8 full-seq E/score/bias
        1, 1,                                       # 9-10 this domain / of
        c_eval, "3.4e-41",                          # 11-12 c-Evalue, i-Evalue
        score, 0.0,                                 # 13-14 score, bias
        hmm_from, hmm_to,                           # 15-16
        ali_from, ali_to,                           # 17-18
        env_from, env_to,                           # 19-20
        0.95,                                       # 21 acc
        "a free text description with spaces",      # 22+
    ])


DOMTBL = "\n".join([
    "# target name        accession   tlen query name   accession   qlen ...",
    # HK_A: HAMP at sequence 171-220, profile 1-50. tlen 611, c-Evalue 9.9e-9.
    _row("HK_A", 611, "HAMP", "PF00672.32", "9.9e-9", 55.5, 1, 50, 171, 220, 169, 222),
    # HK_A: a sensor domain ending at 51, well before HAMP.
    _row("HK_A", 611, "Cache_1", "PF02743.22", "1.1e-7", 44.4, 2, 48, 8, 51, 6, 53),
    # HK_A: the kinase core, after HAMP.
    _row("HK_A", 611, "HisKA", "PF00512.31", "2.2e-20", 77.7, 1, 65, 240, 304, 238, 306),
    _row("HK_A", 611, "HATPase_c", "PF02518.30", "3.3e-25", 88.8, 1, 110, 400, 509, 398, 511),
    # HK_B: HAMP only, at 30-79.
    _row("HK_B", 400, "HAMP", "PF00672.32", "8.8e-9", 50.0, 1, 50, 30, 79, 28, 81),
]) + "\n"


# The sequences the table describes. Residue i of the sequence is residue i of
# the coordinates: that is the whole point of folding the mined protein.
HK_A_SEQ = "".join(
    "A" * 170       # 1-170   before HAMP
    + "H" * 50      # 171-220 HAMP
    + "G" * 19      # 221-239
    + "K" * 65      # 240-304 HisKA
    + "G" * 95      # 305-399
    + "T" * 110     # 400-509 HATPase_c
    + "G" * 102     # 510-611
)
assert len(HK_A_SEQ) == 611


@pytest.fixture
def domtbl(tmp_path):
    p = tmp_path / "hk_reps_domtbl.txt"
    p.write_text(DOMTBL)
    return p


# --------------------------------------------------------------- the parsers

def test_prepare_rfdiffusion_reads_sequence_coordinates(domtbl):
    """Domain name from field 3 and ali coords from 17/18, not 2 and 15/16."""
    doms = prepare_rfdiffusion.parse_domtbl_full(str(domtbl))

    assert set(doms) == {"HK_A", "HK_B"}, (
        "the keys are not protein ids — the target name is field 0")

    names = {d for d, _, _, _ in doms["HK_A"]}
    assert "HAMP" in names, (
        "no HAMP among HK_A's domains. Field 3 is the query (domain) name; "
        "field 2 is tlen, an integer, and the string '611' never equals 'HAMP'")

    _, ali_from, ali_to, score = next(h for h in doms["HK_A"] if h[0] == "HAMP")
    # 171/220 are the sequence coordinates; 1/50 are the profile's.
    assert (ali_from, ali_to) == (171, 220), (
        "HAMP coordinates are the profile's, not the sequence's — fields "
        "15/16 are hmm_from/hmm_to, 17/18 are ali_from/ali_to")
    # 55.5 is the domain bit score; 9.9e-9 is the c-Evalue in field 11.
    assert score == pytest.approx(55.5), (
        "score is the c-Evalue — field 13 is the per-domain bit score")


def test_prepare_rfdiffusion_junction_geometry(domtbl):
    """sensor_end before hamp_start, so the designed gap is positive."""
    sensor_end, hamp_start = prepare_rfdiffusion.get_sensor_end_hamp_start(
        prepare_rfdiffusion.parse_domtbl_full(str(domtbl))["HK_A"])

    assert hamp_start == 171
    assert sensor_end == 51, "sensor end is the ali_to of the last pre-HAMP domain"
    assert 0 < hamp_start - sensor_end, (
        "the gap is negative, so the contig would carry an inverted range. The "
        "sensor ends BEFORE HAMP begins: the operand order is "
        "hamp_start - sensor_end")


def test_linker_length_counts_residues_strictly_between_the_anchors(domtbl,
                                                                   tmp_path):
    """hamp_start - sensor_end - 1, because both anchors are kept fixed.

    HK_A's sensor ends at 51 and HAMP starts at 171, so residues 52..170 are
    the linker: 119 of them, not 120. The off-by-one is invisible in the table
    and expensive downstream — the Remodel backend reads the natural length as
    the number of positions it may REUSE, so one too many turns the
    "unchanged length" design into one that must insert a residue, and the
    insertion lands against a fixed residue and fails as a seqpos range error.
    """
    manifest = tmp_path / "esm_manifest.tsv"
    manifest.write_text(
        "protein_id\taf2_pdb\nHK_A\t" + str(tmp_path / "HK_A.pdb") + "\n")
    # A chain A of 611 CA atoms is all get_pdb_chain_length needs.
    (tmp_path / "HK_A.pdb").write_text("\n".join(
        f"ATOM  {i:5d}  CA  ALA A{i:4d}      0.000   0.000   0.000  1.00 90.00           C"
        for i in range(1, 612)) + "\nEND\n")
    cand = tmp_path / "hamp_swap_parts.tsv"
    cand.write_text("protein_id\tchimera_type\tcluster_size\tn_swap_pairs\n"
                    "HK_A\tHK_sensor_swap\t3\t9\n")
    outdir = tmp_path / "out"

    sys.argv = ["prepare_rfdiffusion.py",
                "--candidates", str(cand),
                "--af2_manifest", str(manifest),
                "--domtbl", str(domtbl),
                "--outdir", str(outdir),
                "--n_candidates", "5",
                # This test is about the Pfam-edge geometry specifically, so it
                # names it rather than riding on the default, which is now the
                # junction window.
                "--anchor", "pfam_domain"]
    prepare_rfdiffusion.main()

    import pandas as pd
    out = pd.read_csv(outdir / "candidates_for_design.tsv", sep="\t")
    row = out.set_index("protein_id").loc["HK_A"]

    assert (row["sensor_end"], row["hamp_start"]) == (51, 171)
    assert row["linker_length_original"] == 119, (
        "the linker is residues 52..170 — 119 of them. hamp_start - sensor_end "
        "counts one anchor as linker")
    # The sampled range follows the same number, one heptad either side.
    assert row["rfdiffusion_contig"] == "A1-51/112-126/A171-611"


def test_extract_core_domains_uses_accessions_and_ali_coords(domtbl, tmp_path):
    """The HK core is the HisKA + HATPase_c residues, concatenated, in order."""
    fasta = tmp_path / "hk_reps.faa"
    fasta.write_text(f">HK_A some description\n{HK_A_SEQ}\n")
    out = tmp_path / "hk_core.faa"

    sys.argv = ["extract_core_domains.py",
                "--domtbl", str(domtbl),
                "--fasta", str(fasta),
                "--accessions", "PF00512,PF02518",
                "--output", str(out)]
    extract_core_domains.main()

    seq = "".join(l.strip() for l in out.read_text().splitlines()
                  if not l.startswith(">"))
    assert seq == "K" * 65 + "T" * 110, (
        "the excised core is not the HisKA + HATPase_c residues. Accessions "
        "match on field 4 (query accession, version stripped) and residues "
        "come from ali_from/ali_to on the sequence")


def test_extract_core_domains_drops_sequences_without_the_core(domtbl, tmp_path):
    """HK_B has HAMP but no kinase core, so it is dropped, not emitted empty."""
    fasta = tmp_path / "hk_reps.faa"
    fasta.write_text(f">HK_A\n{HK_A_SEQ}\n>HK_B\n{'M' * 400}\n")
    out = tmp_path / "hk_core.faa"

    sys.argv = ["extract_core_domains.py",
                "--domtbl", str(domtbl),
                "--fasta", str(fasta),
                "--accessions", "PF00512,PF02518",
                "--output", str(out)]
    extract_core_domains.main()

    names = [l[1:].strip() for l in out.read_text().splitlines()
             if l.startswith(">")]
    assert names == ["HK_A"]


def test_extract_core_domains_merges_overlapping_spans():
    """Two hits to the same region give one span, not duplicated residues."""
    assert extract_core_domains.merge([(10, 20), (18, 30)]) == [[10, 30]]
    assert extract_core_domains.merge([(10, 20), (21, 30)]) == [[10, 30]]
    assert extract_core_domains.merge([(10, 20), (25, 30)]) == [[10, 20], [25, 30]]
    # Out-of-order input must still come back N-to-C.
    assert extract_core_domains.merge([(25, 30), (10, 20)]) == [[10, 20], [25, 30]]


def test_rr_core_is_the_receiver_domain(tmp_path):
    """The RR arm reads PF00072 by accession, which must be in the subset."""
    tbl = tmp_path / "rr_reps_domtbl.txt"
    tbl.write_text("\n".join([
        "# target name ...",
        _row("RR_A", 220, "Response_reg", "PF00072.28", "1e-30", 99.9,
             1, 110, 5, 114, 3, 116),
        _row("RR_A", 220, "Trans_reg_C", "PF00486.31", "1e-20", 60.0,
             1, 70, 145, 214, 143, 216),
    ]) + "\n")
    fasta = tmp_path / "rr_reps.faa"
    fasta.write_text(">RR_A\n" + "R" * 4 + "C" * 110 + "X" * 106 + "\n")
    out = tmp_path / "rr_core.faa"

    sys.argv = ["extract_core_domains.py",
                "--domtbl", str(tbl), "--fasta", str(fasta),
                "--accessions", "PF00072", "--output", str(out)]
    extract_core_domains.main()

    seq = "".join(l.strip() for l in out.read_text().splitlines()
                  if not l.startswith(">"))
    assert seq == "C" * 110, "the RR core is the receiver domain only"


def test_junction_anchor_bounds_the_span_and_ignores_pfam_edges(domtbl,
                                                                tmp_path):
    """--anchor junction places the rebuilt segment on the crossover call.

    HK_A's last Pfam domain before HAMP ends at 51 and HAMP starts at 171, so
    the Pfam-edge geometry hands the design stage a 119-residue "linker". It is
    not a linker: the TM helices in between match no profile in the TCS subset,
    so they are silently inside the span, and the Remodel backend refuses
    anything over 40 residues. Measured on the real candidate set that refused
    5 of 10 proteins -- half the set, selected by how close each sensor domain
    happened to sit to HAMP rather than by anything about designability.

    Anchored on the junction the span is bounded by construction: 2 * window,
    wherever the crossover is, so the TM helices cannot enter it.
    """
    manifest = tmp_path / "esm_manifest.tsv"
    manifest.write_text(
        "protein_id\taf2_pdb\nHK_A\t" + str(tmp_path / "HK_A.pdb") + "\n")
    (tmp_path / "HK_A.pdb").write_text("\n".join(
        f"ATOM  {i:5d}  CA  ALA A{i:4d}      0.000   0.000   0.000  1.00 90.00           C"
        for i in range(1, 612)) + "\nEND\n")
    cand = tmp_path / "hamp_swap_parts.tsv"
    cand.write_text(
        "protein_id\tchimera_type\tcluster_size\tn_swap_pairs\tjunction_pos\n"
        "HK_A\tHK_sensor_swap\t3\t9\t214\n")
    outdir = tmp_path / "out"

    sys.argv = ["prepare_rfdiffusion.py",
                "--candidates", str(cand),
                "--af2_manifest", str(manifest),
                "--domtbl", str(domtbl),
                "--outdir", str(outdir),
                "--n_candidates", "5",
                "--anchor", "junction",
                "--junction_window", "10"]
    prepare_rfdiffusion.main()

    import pandas as pd
    out = pd.read_csv(outdir / "candidates_for_design.tsv", sep="\t")
    row = out.set_index("protein_id").loc["HK_A"]

    # Anchors sit one window either side of the crossover, both kept fixed.
    assert (row["sensor_end"], row["hamp_start"]) == (204, 225)
    # 2 * window designable residues: 205..224 inclusive.
    assert row["linker_length_original"] == 20
    assert row["rfdiffusion_contig"] == "A1-204/13-27/A225-611"
    # The Pfam edges are still recorded, so a table can be told apart from one
    # built the other way and the discarded geometry stays inspectable.
    assert (row["pfam_sensor_end"], row["pfam_hamp_start"]) == (51, 171)
    assert row["anchor"] == "junction"
    assert row["junction_pos"] == 214


def test_junction_anchor_refuses_rather_than_guessing(domtbl, tmp_path):
    """No junction_pos, or a window off the end of the chain, is a skip.

    Both cases used to be impossible to express at all. Neither should fall
    back to the Pfam edges silently: that would put a 119-residue span into a
    table whose `anchor` column says `junction`, which is worse than an empty
    table because it looks like a result.
    """
    manifest = tmp_path / "esm_manifest.tsv"
    manifest.write_text(
        "protein_id\taf2_pdb\nHK_A\t" + str(tmp_path / "HK_A.pdb") + "\n")
    (tmp_path / "HK_A.pdb").write_text("\n".join(
        f"ATOM  {i:5d}  CA  ALA A{i:4d}      0.000   0.000   0.000  1.00 90.00           C"
        for i in range(1, 612)) + "\nEND\n")
    outdir = tmp_path / "out"
    import pandas as pd

    # (a) column absent entirely
    cand = tmp_path / "no_junction.tsv"
    cand.write_text("protein_id\tchimera_type\tcluster_size\tn_swap_pairs\n"
                    "HK_A\tHK_sensor_swap\t3\t9\n")
    sys.argv = ["prepare_rfdiffusion.py", "--candidates", str(cand),
                "--af2_manifest", str(manifest), "--domtbl", str(domtbl),
                "--outdir", str(outdir), "--anchor", "junction"]
    prepare_rfdiffusion.main()
    empty = pd.read_csv(outdir / "candidates_for_design.tsv", sep="\t")
    assert empty.empty
    # Header present even with no rows: a skipped-everything run must still be
    # readable by the next stage rather than a zero-byte parser error.
    assert "rfdiffusion_contig" in empty.columns

    # (b) window runs past the modelled chain
    cand2 = tmp_path / "late_junction.tsv"
    cand2.write_text(
        "protein_id\tchimera_type\tcluster_size\tn_swap_pairs\tjunction_pos\n"
        "HK_A\tHK_sensor_swap\t3\t9\t608\n")
    sys.argv = ["prepare_rfdiffusion.py", "--candidates", str(cand2),
                "--af2_manifest", str(manifest), "--domtbl", str(domtbl),
                "--outdir", str(outdir), "--anchor", "junction",
                "--junction_window", "10"]
    prepare_rfdiffusion.main()
    assert pd.read_csv(outdir / "candidates_for_design.tsv", sep="\t").empty
