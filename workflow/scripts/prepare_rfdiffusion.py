#!/usr/bin/env python3
"""Prepare RFDiffusion linker design inputs for top chimera candidates.

For each HK_sensor_swap candidate:
  1. Look up its AF2 PDB structure
  2. Get HAMP domain boundaries from domtblout
  3. Estimate sensor domain end position (last non-kinase domain before HAMP)
  4. Write RFDiffusion contig specification:
       A1-{sensor_end}/5-20/A{hamp_start}-{total_length}
       (fix sensor → design 5-20 linker residues → fix HAMP onward)

The contig syntax fixes the flanking domains and diffuses new linker residues.
Linker length range 5-20 encompasses the observed natural range, but per
Hatstat 2025, the designed linker length must be congruent mod 7 with the
original — so post-design filtering keeps only in-phase designs.

Requires: AF2 PDB structures (results/alphafold/) and domtblout
  (results/domains/hk_reps_domtbl.txt) to be available.
"""

import argparse
import re
from pathlib import Path

import pandas as pd


# Domains that mark the sensor / pre-kinase region (N-terminal to HAMP)
SENSOR_DOMAINS = {
    "PAS", "PAS_4", "PAS_3", "PAS_9", "GAF", "CHASE", "CHASE2", "CHASE3",
    "Cache_1", "Cache_2", "Cache_3", "MASE1", "MASE2", "PDC", "7tm_2",
    "TM_helix", "CSS-motif",
}

# Domains that mark the kinase core (C-terminal, should be fixed)
KINASE_DOMAINS = {"HAMP", "HisKA", "HisKA_3", "HisK_5", "HATPase_c"}


# HMMER --domtblout field offsets, 0-based. Spelled out because this parser
# previously read four of them wrong and the stage still exited 0:
#
#   0  target name   the protein (hmmsearch puts the HMM in the query slot)
#   2  tlen          target length  <- was read as the domain name
#   3  query name    the Pfam domain, e.g. HAMP
#   4  query acc     e.g. PF00672.x
#  11  c-Evalue      <- was read as the domain score
#  13  score         per-domain bit score
#  15  hmm from      coordinates in the PROFILE  <- was read as sequence coords
#  16  hmm to
#  17  ali from      coordinates in the SEQUENCE: what a contig needs
#  18  ali to
#
# Reading the name from field 2 meant `domain` was always an integer string,
# so `d == "HAMP"` never matched, get_sensor_end_hamp_start returned
# (None, None) for every protein, and every candidate was skipped with
# "no HAMP domain in domtbl" -- while the script exited 0 and wrote an empty
# table. This is the same off-by-one class of bug as the --tblout accession
# field: silent, plausible, and uniformly wrong.
C_TARGET, C_QNAME, C_SCORE, C_ALI_FROM, C_ALI_TO = 0, 3, 13, 17, 18


def parse_domtbl_full(domtbl_path):
    """Parse HMMER --domtblout → per-protein list of (domain, ali_from, ali_to, score)."""
    hits = {}
    with open(domtbl_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) <= C_ALI_TO:
                continue
            protein = parts[C_TARGET]
            domain = parts[C_QNAME]
            score = float(parts[C_SCORE])
            ali_from = int(parts[C_ALI_FROM])
            ali_to = int(parts[C_ALI_TO])
            hits.setdefault(protein, []).append((domain, ali_from, ali_to, score))
    return hits


def get_sensor_end_hamp_start(domain_hits):
    """Return (sensor_end, hamp_start) for a protein.

    sensor_end: ali_to of the last sensor-region domain before HAMP
    hamp_start: ali_from of the highest-scoring HAMP hit
    """
    hamp_hits = [(d, f, t, s) for d, f, t, s in domain_hits if d == "HAMP"]
    if not hamp_hits:
        return None, None
    hamp_start = min(f for _, f, _, _ in hamp_hits)

    # Sensor end: last domain that ends before HAMP starts
    pre_hamp = [(d, f, t, s) for d, f, t, s in domain_hits if t < hamp_start]
    if pre_hamp:
        sensor_end = max(t for _, f, t, _ in pre_hamp)
    else:
        # No detected sensor domain — estimate as hamp_start - 10
        sensor_end = max(1, hamp_start - 10)
    return sensor_end, hamp_start


def get_pdb_chain_length(pdb_path):
    """Return the number of residues in chain A of a PDB file."""
    max_res = 0
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == "A":
                try:
                    resnum = int(line[22:26].strip())
                    max_res = max(max_res, resnum)
                except ValueError:
                    pass
    return max_res


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True,
                        help="chimera_candidates.tsv from identify_chimera_targets.py")
    parser.add_argument("--af2_manifest", required=True,
                        help="af2_manifest.tsv from download_alphafold.py")
    parser.add_argument("--domtbl", required=True,
                        help="results/domains/hk_reps_domtbl.txt")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--n_candidates", type=int, default=10,
                        help="Number of top HK_sensor_swap candidates to prepare")
    parser.add_argument("--anchor", choices=["junction", "pfam_domain"],
                        default="junction",
                        help="What places the rebuilt segment. 'junction' "
                             "(default): a window either side of this "
                             "pipeline's own N-x-[ML] crossover call. "
                             "'pfam_domain': the span between the last Pfam "
                             "domain before HAMP and HAMP itself -- the "
                             "original behaviour, which absorbs the "
                             "Pfam-invisible TM helices into the span.")
    parser.add_argument("--junction_window", type=int, default=10,
                        help="Residues each side of the crossover to rebuild "
                             "when --anchor junction (default 10, so a "
                             "20-residue designable span).")
    args = parser.parse_args()

    Path(args.outdir).mkdir(parents=True, exist_ok=True)

    candidates = pd.read_csv(args.candidates, sep="\t")
    af2 = pd.read_csv(args.af2_manifest, sep="\t")
    domain_hits = parse_domtbl_full(args.domtbl)

    # Focus on HK_sensor_swap with AF2 structures and known HAMP boundaries
    # uniprot_id is carried when the manifest has it (the AF2 path) and left
    # blank when it does not (the ESMFold path folds the mined protein itself,
    # so there is no UniProt accession in the loop at all).
    merge_cols = ["protein_id", "af2_pdb"]
    if "uniprot_id" in af2.columns:
        merge_cols.insert(1, "uniprot_id")

    hk_candidates = (
        candidates[candidates["chimera_type"] == "HK_sensor_swap"]
        .sort_values("cluster_size", ascending=False)
        .merge(af2[merge_cols], on="protein_id", how="left")
        .dropna(subset=["af2_pdb"])
        .head(args.n_candidates)
    )
    if "uniprot_id" not in hk_candidates.columns:
        hk_candidates = hk_candidates.assign(uniprot_id=None)

    rows = []
    for _, row in hk_candidates.iterrows():
        pid = row["protein_id"]
        pdb_path = row["af2_pdb"]

        hits = domain_hits.get(pid, [])
        sensor_end, hamp_start = get_sensor_end_hamp_start(hits)
        if hamp_start is None:
            print(f"  Skip {pid}: no HAMP domain in domtbl")
            continue

        if not Path(pdb_path).exists():
            # Skip rather than abort: one absent structure should not discard
            # every other candidate's design inputs.
            print(f"  Skip {pid}: structure missing at {pdb_path}")
            continue

        chain_len = get_pdb_chain_length(pdb_path)
        if chain_len == 0:
            print(f"  Skip {pid}: PDB chain A empty or unreadable")
            continue

        # RFDiffusion contig: fix sensor → design linker → fix HAMP+kinase.
        #
        # The operands here used to be reversed: `sensor_end - hamp_start`,
        # which is negative by construction (the sensor ends BEFORE HAMP
        # begins). With real coordinates flowing through -- sensor_end 51,
        # hamp_start 171 -- that gave linker_min 5 and linker_max -105, i.e. a
        # contig "A1-51/5--105/A171-..." with an inverted, negative range. It
        # never surfaced because the domtbl parser above was reading the domain
        # name from the wrong field, so no protein ever reached this line.
        #
        # Range: one full heptad either side of the natural length, floored at
        # 5. Spanning 7 residues in each direction guarantees at least one
        # length congruent to the original mod 7 is always sampleable, which is
        # what the downstream phase filter (Hatstat 2025) selects on. A
        # narrower window can exclude every in-phase length and leave nothing
        # to keep.
        #
        # `- 1` because the linker is the residues STRICTLY BETWEEN the two
        # anchors, and both anchors are kept: sensor_end is the last fixed
        # sensor residue and hamp_start the first fixed HAMP residue, so
        # hamp_start - sensor_end counts one of them as linker. Downstream this
        # is not cosmetic. The Remodel backend treats the natural length as the
        # number of positions it may reuse, so one too many turns the
        # "unchanged length" design into a design that has to INSERT a residue;
        # the insertion then lands against a fixed residue and Remodel fails
        # with "Pose::residue(seqpos) out of range" — a coordinate error for
        # what is really an arithmetic one.
        pfam_lo, pfam_hi = sensor_end, hamp_start

        if args.anchor == "junction":
            # Anchor the rebuilt segment on the crossover this pipeline
            # actually calls, not on the gap between Pfam domain edges.
            #
            # Why the Pfam-edge anchor had to go: sensor_end is the ali_to of
            # the last Pfam domain ending before HAMP, and the TM helices
            # between that domain and HAMP match no Pfam model in the subset.
            # So the "linker" silently absorbed them. Measured over the 10
            # design candidates the gap ran 2-144 residues, and 5 of the 10
            # exceeded the Remodel backend's 40-residue refusal threshold --
            # half the candidate set never reached design at all, and the half
            # that did was the half whose sensor domain happened to sit close
            # to HAMP. Nothing about that selects for designability.
            #
            # A window around the crossover is bounded by construction, so the
            # TM span cannot enter it and no candidate is refused for a reason
            # that is really a Pfam coverage gap.
            jp = row.get("junction_pos")
            if pd.isna(jp):
                print(f"  Skip {pid}: --anchor junction but no junction_pos "
                      f"in the parts table")
                continue
            jp = int(jp)
            w = args.junction_window
            lo, hi = jp - w, jp + w + 1
            if lo < 2 or hi > chain_len:
                print(f"  Skip {pid}: junction {jp} +/-{w} falls outside "
                      f"chain 1-{chain_len}")
                continue
        else:
            lo, hi = pfam_lo, pfam_hi

        # `- 1` because the designable span is the residues STRICTLY BETWEEN
        # the two anchors, and both anchors are kept: `lo` is the last fixed
        # residue and `hi` the first fixed residue on the other side, so
        # hi - lo counts one of them as designable. Downstream this is not
        # cosmetic. The Remodel backend treats the natural length as the number
        # of positions it may reuse, so one too many turns the "unchanged
        # length" design into a design that has to INSERT a residue; the
        # insertion then lands against a fixed residue and Remodel fails with
        # "Pose::residue(seqpos) out of range" -- a coordinate error for what is
        # really an arithmetic one.
        gap = hi - lo - 1
        linker_min = max(5, gap - 7)
        linker_max = max(linker_min, gap + 7)
        contig = f"A1-{lo}/{linker_min}-{linker_max}/A{hi}-{chain_len}"

        rows.append({
            "protein_id": pid,
            "uniprot_id": row["uniprot_id"],
            "af2_pdb": pdb_path,
            # The two columns the design backends read. Named sensor_end /
            # hamp_start for continuity: they are the last fixed residue before
            # the rebuilt segment and the first fixed residue after it, whatever
            # placed them. `anchor` records which rule that was, because the two
            # produce spans that differ by 100+ residues and a table without it
            # cannot be told apart from one built the other way.
            "sensor_end": lo,
            "hamp_start": hi,
            "anchor": args.anchor,
            "chain_length": chain_len,
            "linker_length_original": gap,
            # Provenance kept for both rules regardless of which is in use, so
            # a candidate table records the geometry it did NOT use as well.
            "pfam_sensor_end": pfam_lo,
            "pfam_hamp_start": pfam_hi,
            "junction_pos": row.get("junction_pos"),
            "hamp_phase": hi % 7,
            "linker_phase_compatible": row.get("linker_phase_compatible", None),
            "cluster_size": row["cluster_size"],
            "rfdiffusion_contig": contig,
        })

    # Columns are declared so that a run where every candidate is skipped still
    # writes a header. pd.DataFrame([]) has no columns, and to_csv then emits a
    # zero-byte file that pd.read_csv refuses with "No columns to parse from
    # file" -- so an upstream stage producing nothing surfaced downstream as a
    # parser crash in an unrelated script rather than as an empty result here.
    COLUMNS = ["protein_id", "uniprot_id", "af2_pdb", "sensor_end",
               "hamp_start", "anchor", "chain_length",
               "linker_length_original", "pfam_sensor_end", "pfam_hamp_start",
               "junction_pos", "hamp_phase", "linker_phase_compatible",
               "cluster_size", "rfdiffusion_contig"]
    out_df = pd.DataFrame(rows, columns=COLUMNS)
    out_path = Path(args.outdir) / "candidates_for_design.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)

    print(f"\nRFDiffusion inputs prepared: {len(out_df)} candidates "
          f"(--anchor {args.anchor})")
    print(f"  Output: {out_path}")
    if not out_df.empty:
        print(out_df[["protein_id", "sensor_end", "hamp_start",
                       "linker_length_original", "rfdiffusion_contig"]].to_string(index=False))
        g = out_df["linker_length_original"]
        print(f"  designable span: min={g.min()} median={g.median():.0f} "
              f"max={g.max()}")


if __name__ == "__main__":
    main()
