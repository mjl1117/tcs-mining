#!/usr/bin/env python3
"""Emit a ``tcschimera``-format parts table from this workflow's chimera results.

This is the hand-off point out of the mining workflow and into
`tcschimera <https://github.com/mjl1117/tcs-cloning>`_, which turns a parts table
into chimeric constructs, SOEing/Gibson primers and an assembly plan. The schema
is tcschimera's own (``docs/parts_schema.md`` there); the canonical field names
used below are the fields of ``tcschimera.parts.Part``, not the aliases.

Three files are written:

``parts.tsv``
    One row per protein. Sensor histidine kinases are emitted with ``role=SK``
    (tcschimera's name for them; it rewrites ``HK`` to ``SK`` on load anyway),
    response regulators with ``role=RR``.

``tcschimera_config.yaml``
    The run configuration that makes those parts usable: which part is the
    chassis kinase and regulator, which regulators may donate a DNA-binding
    domain, and which HK/RR pairs form a phosphorelay. Without this, tcschimera
    falls back to its defaults — chassis ``NarX``/``NarL`` — and refuses to run,
    because no part in a mined table is called ``NarX``.

``promoter_recommendations.tsv``
    The characterized output promoters this workflow recommends per regulator.
    These are promoter *names* from the literature, not sequences, so they are
    deliberately NOT written into the parts table's ``output_promoter`` column:
    tcschimera resolves that column against its chassis definition and raises a
    ``KeyError`` on a name the chassis does not define. Supply ``--chassis`` with
    a chassis JSON that defines them and the column is filled in for the names
    that chassis actually has.

HAMP-coordinate provenance
--------------------------
tcschimera places the HAMP junction from ``hamp_start``/``hamp_end`` when they
are present and falls back to a flagged heuristic when they are not, so where a
coordinate came from decides how much a junction call is worth. Every part
therefore carries ``hamp_source=<token>`` in ``notes``, with exactly one of:

``pfam_domtbl``
    Read from an ``hmmsearch --domtblout`` table in this workflow
    (PF00672, alignment coordinates, longest hit per protein). This is the only
    source the workflow itself produces.
``uniprot_accession``
    Taken from a UniProt record matched directly on its own accession, supplied
    via ``--uniprot_hamp``.
``uniprot_refseq_xref``
    Taken from a UniProt record reached through a RefSeq cross-reference,
    supplied via ``--uniprot_hamp``. Weaker than the above: the cross-reference
    can point at a different isoform of the same gene.
``none``
    No coordinates. tcschimera will warn on load and flag every design built
    from this part.

Nothing in this workflow writes a ``--uniprot_hamp`` table today; the option is
the documented hook for one. ``select`` and ``coords`` default to ``longest``
and ``ali`` to match tcschimera's own ``--select``/``--coords`` defaults, so a
junction called from this table agrees with one called from the raw domtbl.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HAMP_PFAM = "PF00672"

#: tcschimera.parts.Part field order. Canonical names, not aliases.
PART_FIELDS = [
    "part_id", "role", "protein_seq", "family", "organism", "accession",
    "nucleotide_seq", "ligand", "output_promoter", "partner_id",
    "hamp_start", "hamp_end", "rec_start", "rec_end", "dbd_start", "dbd_end",
    "donor_role", "notes",
]

HAMP_SOURCES = {"pfam_domtbl", "uniprot_accession", "uniprot_refseq_xref", "none"}


# --------------------------------------------------------------------- loading

def sanitise_part_id(accession: str) -> str:
    """RefSeq accession -> a part_id tcschimera can put in a construct name.

    ``part_id`` is used verbatim in chimera ids, LET names and oligo comments,
    and ``_`` is tcschimera's own field separator inside those generated ids
    (``{sk}__{rr}``, ``{a}SEN-{b}KIN``). ``WP_274151919.1`` would therefore make
    an id that cannot be split back apart, so the underscore and the version
    suffix come off: ``WP274151919``. The untouched accession stays in the
    ``accession`` column and is what reaches the GenBank output.
    """
    return re.sub(r"[^A-Za-z0-9]", "", accession.split(".")[0])


def load_fasta(path: Path) -> dict[str, tuple[str, str]]:
    """{id: (sequence, description)} from a protein FASTA."""
    out: dict[str, tuple[str, str]] = {}
    pid, desc, chunks = None, "", []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if pid is not None:
                    out[pid] = ("".join(chunks), desc)
                head = line[1:].strip().split(None, 1)
                pid, desc, chunks = head[0], (head[1] if len(head) > 1 else ""), []
            elif pid is not None:
                chunks.append(line.strip())
    if pid is not None:
        out[pid] = ("".join(chunks), desc)
    return out


def organism_from_description(desc: str) -> str:
    """``... sensor histidine kinase [Chondromyces crocatus]`` -> the brackets."""
    m = re.search(r"\[([^\[\]]+)\]\s*$", desc.strip())
    return m.group(1) if m else ""


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def hamp_from_domtbl(path: Path, select: str = "longest",
                     coords: str = "ali") -> dict[str, tuple[int, int, int]]:
    """{protein_id: (start, end, n_hits)} for PF00672 from an hmmsearch domtblout.

    In ``--domtblout`` the *target* is the sequence and the *query* is the
    profile, so the Pfam accession is column 5 and the per-domain coordinates
    are columns 18-19 (alignment) or 20-21 (envelope). Envelopes are
    systematically wider than alignments; tcschimera defaults to alignment
    coordinates and so does this.

    ``select`` resolves proteins with several HAMP instances: ``longest`` takes
    the widest span, ``best_score`` the highest-scoring domain. The two disagree
    on multi-HAMP kinases, which is why the hit count travels into ``notes``.
    """
    lo_i, hi_i = (17, 18) if coords == "ali" else (19, 20)
    hits: dict[str, list[tuple[int, int, float]]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 22 or not f[4].startswith(HAMP_PFAM):
                continue
            try:
                lo, hi, score = int(f[lo_i]), int(f[hi_i]), float(f[13])
            except ValueError:
                continue
            hits[f[0]].append((lo, hi, score))
    out: dict[str, tuple[int, int, int]] = {}
    for pid, hs in hits.items():
        best = (max(hs, key=lambda h: h[1] - h[0]) if select == "longest"
                else max(hs, key=lambda h: h[2]))
        out[pid] = (best[0], best[1], len(hs))
    return out


def load_uniprot_hamp(path: Path) -> dict[str, tuple[int, int, str, str]]:
    """{protein_id: (start, end, source, uniprot_accession)} from a UniProt table.

    Expected columns: ``protein_id``, ``uniprot``, ``hamp_start``, ``hamp_end``,
    ``source``, where ``source`` is ``uniprot_accession`` (the record was found
    on its own accession) or ``uniprot_refseq_xref`` (it was reached through a
    RefSeq cross-reference). Any other value is rejected rather than guessed at:
    a provenance token that does not mean what tcschimera thinks it means is
    worse than no token.
    """
    out: dict[str, tuple[int, int, str, str]] = {}
    for row in read_tsv(path):
        src = (row.get("source") or "").strip()
        if src not in ("uniprot_accession", "uniprot_refseq_xref"):
            raise SystemExit(
                f"{path}: source {src!r} for {row.get('protein_id')!r} is not one of "
                "'uniprot_accession' or 'uniprot_refseq_xref'")
        try:
            lo, hi = int(row["hamp_start"]), int(row["hamp_end"])
        except (KeyError, TypeError, ValueError):
            continue
        out[(row.get("protein_id") or "").strip()] = (
            lo, hi, src, (row.get("uniprot") or "").strip())
    return out


def load_operon_partners(operon_dir: Path) -> dict[str, str]:
    """{protein_id: cognate partner id}, both directions, from results/operons.

    The per-genome tables are ``HK<TAB>RR<TAB>distance``. The nearest pair wins
    when a protein appears in several, since the adjacency claim gets weaker the
    further apart the genes are.
    """
    best: dict[str, tuple[int, str]] = {}
    for f in sorted(operon_dir.glob("*.tsv")):
        if f.name == "tcs_operons.tsv":        # the concatenation of the rest
            continue
        for row in read_tsv(f):
            hk, rr = (row.get("HK") or "").strip(), (row.get("RR") or "").strip()
            if not hk or not rr:
                continue
            try:
                dist = int(float(row.get("distance") or 0))
            except ValueError:
                dist = 0
            for a, b in ((hk, rr), (rr, hk)):
                if a not in best or dist < best[a][0]:
                    best[a] = (dist, b)
    return {k: v[1] for k, v in best.items()}


def load_chassis_promoters(path: Path | None) -> set[str] | None:
    """Promoter names a chassis JSON defines, or None if no chassis was given."""
    if path is None:
        return None
    import json
    return set(json.loads(Path(path).read_text()).get("output_promoters", {}))


# ------------------------------------------------------------------- selection

def pick_chassis_rr(rr_rows: list[dict], available: set[str]) -> dict | None:
    """The regulator the DBD-swap library is built around.

    Preference order: a regulator assigned to a TCS this project has confirmed
    has a literature-characterized swap (``chimera_validated``), then one matched to any
    characterized system at all, then best Swiss-Prot identity. The chassis
    regulator's REC domain is held constant across the whole library, so a
    regulator nobody has shown to phosphorylate correctly makes every design in
    the run depend on an untested assumption.
    """
    def key(r):
        return (
            str(r.get("chimera_validated", "")).strip().lower() in ("true", "yes", "1"),
            bool((r.get("known_tcs_system") or "").strip()),
            float(r.get("pident") or 0),
        )
    usable = [r for r in rr_rows if sanitise_part_id(r["protein_id"]) in available]
    return max(usable, key=key) if usable else None


# ------------------------------------------------------------------------ main

def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--chimera_candidates", required=True,
                   help="results/chimera_targets/chimera_candidates.tsv (regulator DBD swaps)")
    p.add_argument("--hamp_swap_candidates", required=True,
                   help="results/chimera_targets/hamp_swap_candidates.tsv (HK sensor-swap pairs)")
    p.add_argument("--hk_reps", required=True, help="results/representatives/hk_reps.faa")
    p.add_argument("--rr_reps", required=True, help="results/representatives/rr_reps.faa")
    p.add_argument("--domtbl", required=True,
                   help="results/domains/hk_reps_domtbl.txt — HAMP coordinates (PF00672)")
    p.add_argument("--operon_dir", default=None,
                   help="results/operons — cognate HK/RR adjacency, for partner_id "
                        "and for the relay pairs in the emitted config")
    p.add_argument("--uniprot_hamp", default=None,
                   help="optional TSV of UniProt-derived HAMP coordinates "
                        "(protein_id, uniprot, hamp_start, hamp_end, source) used "
                        "only where the domtbl has none")
    p.add_argument("--chassis", default=None,
                   help="optional tcschimera chassis JSON. Given it, output_promoter "
                        "is filled in for recommended promoters the chassis defines")
    p.add_argument("--outdir", required=True)
    p.add_argument("--top_pairs", type=int, default=25,
                   help="HK sensor-swap pairs to carry over, best junction identity first")
    p.add_argument("--top_dbd_donors", type=int, default=12,
                   help="DBD donor regulators to list in the emitted config")
    p.add_argument("--select", choices=["longest", "best_score"], default="longest")
    p.add_argument("--coords", choices=["ali", "env"], default="ali")
    p.add_argument("--min_rr_length", type=int, default=180,
                   help="shortest regulator allowed to donate a DNA-binding domain "
                        "or complete a phosphorelay (default 180 aa). A regulator "
                        "has to be long enough to hold a ~120 aa receiver AND a DBD; "
                        "the DBD-swap crossover columns sit as far in as residue 159, "
                        "so anything shorter has nothing at the column, tcschimera "
                        "maps it into an alignment gap and drops the design silently")
    p.add_argument("--max_rr_length", type=int, default=600,
                   help="longest regulator allowed to donate (default 600 aa, "
                        "tcschimera's own upper warning bound)")
    p.add_argument("--cross_family_donors", action="store_true",
                   help="allow DBD donors from the other regulator family. Off by "
                        "default: tcschimera maps the crossover column through the "
                        "chassis family's alignment, so a cross-family donor is "
                        "mapped on weaker evidence and every such design is flagged")
    a = p.parse_args(argv)

    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    hk_seqs = load_fasta(Path(a.hk_reps))
    rr_seqs = load_fasta(Path(a.rr_reps))
    hamp = hamp_from_domtbl(Path(a.domtbl), select=a.select, coords=a.coords)
    uniprot_hamp = load_uniprot_hamp(Path(a.uniprot_hamp)) if a.uniprot_hamp else {}
    partners = load_operon_partners(Path(a.operon_dir)) if a.operon_dir else {}
    known_promoters = load_chassis_promoters(Path(a.chassis) if a.chassis else None)

    cand_rows = read_tsv(Path(a.chimera_candidates))
    pair_rows = read_tsv(Path(a.hamp_swap_candidates))

    # ---- which histidine kinases to carry over, and in what capacity --------
    # A protein that is the acceptor of one pair contributes its sensor and the
    # N-terminal half of its HAMP; as a donor it contributes HAMP-C + DHp + CA.
    # A protein that does both is 'both'; tcschimera allows that and will cut it
    # at either end.
    def junction_identity(r):
        try:
            return float(r.get("junction_identity") or 0)
        except ValueError:
            return 0.0

    pair_rows.sort(key=junction_identity, reverse=True)
    pair_rows = [r for r in pair_rows
                 if (r.get("acceptor") or "").strip() in hk_seqs
                 and (r.get("donor") or "").strip() in hk_seqs]

    # ---- which regulators to carry over ------------------------------------
    rr_rows = [r for r in cand_rows
               if (r.get("chimera_type") or "").strip() == "RR_DBD_swap"
               and (r.get("protein_id") or "").strip() in rr_seqs]
    by_pident = sorted(rr_rows, key=lambda r: float(r.get("pident") or 0), reverse=True)
    rr_by_id = {(r.get("protein_id") or "").strip(): r for r in rr_rows}

    def can_donate_dbd(pid: str) -> bool:
        """Is this regulator long enough to actually have a DBD to give?

        The family call in chimera_candidates.tsv comes from a Swiss-Prot best
        hit, and a best hit against NarL annotates the receiver domain just as
        happily on a single-domain receiver protein as on a two-domain
        regulator. On the 199-genome run that put a 134 aa and a 135 aa protein
        in the DBD-donor list. Neither has anything at crossover column 159, so
        tcschimera mapped the column into a gap, returned an empty chimera and
        dropped the design — 12 of 48 enumerated designs disappeared without an
        error. Length is the discriminator available here: the workflow runs
        --domtblout only over the kinases, so there are no per-domain REC/DBD
        coordinates for regulators to test instead.
        """
        n = len(rr_seqs[pid][0])
        return a.min_rr_length <= n <= a.max_rr_length

    short_donors: list[tuple[str, int]] = []

    # the chassis regulator supplies the receiver domain for every design and the
    # DBD for the wild type, so it is held to the same length test as a donor
    rr_available = {sanitise_part_id(r["protein_id"]) for r in rr_rows
                    if can_donate_dbd((r.get("protein_id") or "").strip())}
    chassis_rr_row = pick_chassis_rr(by_pident, rr_available)
    if chassis_rr_row is None:
        raise SystemExit(
            f"{a.chimera_candidates}: no RR_DBD_swap row whose protein_id is in "
            f"{a.rr_reps} and whose length is {a.min_rr_length}-{a.max_rr_length} aa. "
            "Nothing can be exported. Either the regulator sequences and the candidate "
            "table are out of step — which happens when the clustering stage has been "
            "re-run since the candidates were scored — or every scored regulator is a "
            "single-domain receiver with no DNA-binding domain to swap.")
    chassis_rr_id = (chassis_rr_row.get("protein_id") or "").strip()
    chassis_family = (chassis_rr_row.get("dbd_family") or "").strip()

    # ---- which kinase donors can complete a phosphorelay --------------------
    # relay-swap mode replaces the chassis kinase's DHp/CA half with a donor
    # kinase AND replaces the regulator's receiver domain with that donor
    # kinase's own cognate regulator, so phosphotransfer has a reason to work.
    # A donor kinase is therefore only usable in relay-swap if the regulator
    # adjacent to it in its own genome is a two-domain regulator of the chassis
    # regulator's family — see the relay_pairs block below for why adjacency
    # alone is not enough. Computed over every pair, not just the top ones, so
    # the chassis choice can be made with the full picture.
    viable_relay: dict[str, list[tuple[str, str]]] = defaultdict(list)
    relay_rejected: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for r in pair_rows:
        acc, don = (r.get("acceptor") or "").strip(), (r.get("donor") or "").strip()
        mate = partners.get(don, "")
        mate_row = rr_by_id.get(mate)
        if not mate or mate not in rr_seqs or mate_row is None:
            relay_rejected[acc].append(
                (don, mate, "no adjacent regulator that is a scored DBD-swap regulator"))
            continue
        mate_family = (mate_row.get("dbd_family") or "").strip()
        if chassis_family and mate_family != chassis_family:
            relay_rejected[acc].append(
                (don, mate, f"partner family {mate_family or 'unknown'} != chassis "
                            f"family {chassis_family}"))
            continue
        if not can_donate_dbd(mate):
            relay_rejected[acc].append(
                (don, mate, f"partner is {len(rr_seqs[mate][0])} aa, outside "
                            f"{a.min_rr_length}-{a.max_rr_length} — too short to hold "
                            "a receiver and a DBD"))
            continue
        if (don, mate) not in viable_relay[acc]:
            viable_relay[acc].append((don, mate))

    # ---- the chassis kinase -------------------------------------------------
    # Preference order:
    #   1. the chassis regulator's own cognate kinase — a design built on a
    #      kinase/regulator pair that is adjacent in a real genome starts from a
    #      phosphorelay that is known to work, and this is the right call for
    #      dbd-swap, which is the default mode and the one the mined regulator
    #      candidates actually support;
    #   2. failing that, the sensor-swap acceptor with the most completable
    #      phosphorelays, so relay-swap and full modes have something to build;
    #   3. failing that, the best-connected acceptor.
    cognate = partners.get(chassis_rr_id, "")
    acceptor_counts = Counter((r.get("acceptor") or "").strip() for r in pair_rows)
    if cognate in hk_seqs and cognate in hamp:
        chassis_sk_id, chassis_sk_why = cognate, f"cognate kinase of {chassis_rr_id}"
    elif viable_relay:
        chassis_sk_id = max(viable_relay, key=lambda k: (len(viable_relay[k]),
                                                         acceptor_counts[k]))
        chassis_sk_why = (f"sensor-swap acceptor with the most completable "
                          f"phosphorelays ({len(viable_relay[chassis_sk_id])})")
    elif acceptor_counts:
        chassis_sk_id = acceptor_counts.most_common(1)[0][0]
        chassis_sk_why = (f"most frequent sensor-swap acceptor "
                          f"({acceptor_counts[chassis_sk_id]} pairs)")
    else:
        raise SystemExit(
            f"{a.hamp_swap_candidates} yielded no HK pair whose parents are both in "
            f"{a.hk_reps}, so there is no chassis kinase to build a design on.")

    # ---- which kinases to carry over, and in what capacity ------------------
    # The best pairs by junction identity, plus every pair the chassis kinase is
    # the acceptor of. The second part is not optional: the chassis kinase's own
    # swap partners are what the emitted config's relay_pairs name, and on a
    # real run they sit far down a table of thousands of pairs.
    kept_pairs, roles, seen_pairs = [], {}, set()
    for r in pair_rows:
        acc, don = (r.get("acceptor") or "").strip(), (r.get("donor") or "").strip()
        if (acc, don) in seen_pairs:
            continue
        if len(kept_pairs) >= a.top_pairs and acc != chassis_sk_id:
            continue
        seen_pairs.add((acc, don))
        kept_pairs.append(r)
        for pid, want in ((acc, "sensor"), (don, "kinase")):
            roles[pid] = "both" if roles.get(pid, want) != want else want

    # ---- assemble the parts -------------------------------------------------
    parts: dict[str, dict] = {}
    promoter_rows: list[dict] = []

    def hamp_for(pid):
        """(start, end, source, extra-notes) for one protein."""
        if pid in hamp:
            lo, hi, n = hamp[pid]
            extra = [f"hamp_hits={n}", f"hamp_coords={a.coords}", f"hamp_select={a.select}"]
            return lo, hi, "pfam_domtbl", extra
        if pid in uniprot_hamp:
            lo, hi, src, acc = uniprot_hamp[pid]
            return lo, hi, src, ([f"uniprot={acc}"] if acc else [])
        return None, None, "none", []

    def add_part(pid, role, donor_role, seqs, extra_notes=(), **fields):
        key = sanitise_part_id(pid)
        seq, desc = seqs[pid]
        if key in parts:
            # a protein can be reached twice (sensor in one pair, kinase in
            # another); widen its donor_role rather than overwriting the row
            prev = parts[key]["donor_role"]
            if prev != donor_role:
                parts[key]["donor_role"] = "both"
            return parts[key]
        notes = list(extra_notes)
        rec = {f: "" for f in PART_FIELDS}
        rec.update({
            "part_id": key,
            "role": role,
            "protein_seq": seq,
            "organism": organism_from_description(desc),
            "accession": pid,
            "donor_role": donor_role,
            "partner_id": sanitise_part_id(partners[pid]) if pid in partners else "",
        })
        rec.update(fields)
        if role == "SK":
            lo, hi, src, hnotes = hamp_for(pid)
            rec["hamp_start"] = lo if lo is not None else ""
            rec["hamp_end"] = hi if hi is not None else ""
            notes = [f"hamp_source={src}", *hnotes, *notes]
        rec["notes"] = "; ".join(n for n in notes if n)
        parts[key] = rec
        return rec

    # kinases: the chassis kinase first, then every pair member
    add_part(chassis_sk_id, "SK", roles.get(chassis_sk_id, "both"), hk_seqs,
             extra_notes=[f"chassis_sk: {chassis_sk_why}"])
    for pid, donor_role in roles.items():
        add_part(pid, "SK", donor_role, hk_seqs, extra_notes=["hk_sensor_swap candidate"])

    # regulators: the chassis regulator, then DBD donors
    def rr_notes(row):
        n = [f"swap={row.get('chimera_type', '')}"]
        if row.get("known_tcs_system"):
            n.append(f"known_tcs_system={row['known_tcs_system']}")
        if row.get("best_hit"):
            n.append(f"swissprot={row['best_hit']} pident={row.get('pident', '')}")
        proms = [x for x in (row.get("recommended_promoters") or "").split(",") if x]
        if proms:
            n.append("recommended_promoters=" + "|".join(proms))
        return n

    def rr_fields(row):
        proms = [x for x in (row.get("recommended_promoters") or "").split(",") if x]
        signals = [x for x in (row.get("promoter_signals") or "").split(",") if x]
        chosen = ""
        if known_promoters is not None:
            chosen = next((x for x in proms if x in known_promoters), "")
        return {
            "family": (row.get("dbd_family") or "").strip(),
            "ligand": signals[0].strip() if signals else "",
            "output_promoter": chosen,
        }

    add_part(chassis_rr_id, "RR", "both", rr_seqs,
             extra_notes=["chassis_rr: held constant as the REC donor",
                          *rr_notes(chassis_rr_row)],
             **rr_fields(chassis_rr_row))

    dbd_donors: list[str] = []
    for row in by_pident:
        pid = (row.get("protein_id") or "").strip()
        if pid == chassis_rr_id:
            continue
        fam = (row.get("dbd_family") or "").strip()
        if not a.cross_family_donors and chassis_family and fam != chassis_family:
            continue
        if not can_donate_dbd(pid):
            short_donors.append((pid, len(rr_seqs[pid][0])))
            continue
        add_part(pid, "RR", "dbd", rr_seqs, extra_notes=rr_notes(row), **rr_fields(row))
        dbd_donors.append(sanitise_part_id(pid))
        if len(dbd_donors) >= a.top_dbd_donors:
            break

    # The cognate regulators of the chassis kinase's own swap partners. These are
    # what make relay-swap mode buildable: tcschimera takes the receiver domain
    # from the donor kinase's partner so phosphotransfer has a reason to work,
    # then puts a DBD back on at the chassis family's crossover column.
    #
    # Adjacency alone is not enough, which is why viable_relay filtered on the
    # pipeline's own family call above. In relay-swap mode the cognate regulator
    # is cut at the CHASSIS family's column, so it has to be a two-domain
    # regulator of that family. A single-domain receiver — the commonest thing
    # adjacent to a kinase after its real partner — has nothing at that column,
    # so the column lands in an alignment gap, the chimera comes back empty, and
    # tcschimera drops the design without saying so. Measured on the 199-genome
    # run: an adjacency-only filter proposed a 172 aa receiver, and relay-swap
    # then produced the wild type and nothing else.
    relay_pairs = []
    for don, mate in viable_relay.get(chassis_sk_id, []):
        add_part(mate, "RR", "both", rr_seqs,
                 extra_notes=[f"cognate regulator of kinase donor {don}",
                              *rr_notes(rr_by_id[mate])],
                 **rr_fields(rr_by_id[mate]))
        relay_pairs.append({"kinase": sanitise_part_id(don),
                            "rr": sanitise_part_id(mate)})

    for row in rr_rows:
        pid = (row.get("protein_id") or "").strip()
        if sanitise_part_id(pid) in parts:
            promoter_rows.append({
                "part_id": sanitise_part_id(pid),
                "accession": pid,
                "dbd_family": row.get("dbd_family", ""),
                "recommended_promoters": row.get("recommended_promoters", ""),
                "promoter_signals": row.get("promoter_signals", ""),
                "sigma_factors": row.get("sigma_factors", ""),
                "promoter_caveats": row.get("promoter_caveats", ""),
            })

    # ---- write --------------------------------------------------------------
    parts_path = outdir / "parts.tsv"
    with parts_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=PART_FIELDS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for rec in parts.values():
            w.writerow(rec)

    prom_path = outdir / "promoter_recommendations.tsv"
    with prom_path.open("w", newline="") as fh:
        cols = ["part_id", "accession", "dbd_family", "recommended_promoters",
                "promoter_signals", "sigma_factors", "promoter_caveats"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(promoter_rows)

    cfg_path = outdir / "tcschimera_config.yaml"
    sk_key = sanitise_part_id(chassis_sk_id)
    rr_key = sanitise_part_id(chassis_rr_id)
    lines = [
        "# tcschimera run configuration, written by "
        "workflow/scripts/export_tcschimera_parts.py.",
        "#",
        "#   tcschimera design --parts parts.tsv \\",
        "#       --config tcschimera_config.yaml --out designs/",
        "#",
        "# Without this file tcschimera uses its default chassis (NarX / NarL) and",
        "# refuses to run, because no part in a mined table carries those names.",
        "run:",
        '  name: "tcs-mining hand-off"',
        "  mode: dbd-swap          # dbd-swap | relay-swap | full",
        "parts:",
        "  strict: false           # true turns schema warnings into refusals",
        "chassis:",
        f"  sk: {sk_key}            # {chassis_sk_id} — {chassis_sk_why}",
        f"  rr: {rr_key}            # {chassis_rr_id} — REC donor, held constant",
        f"  sensor_donor: {sk_key}",
        "library:",
    ]
    if dbd_donors:
        lines.append(f"  # {len(dbd_donors)} regulators of family "
                     f"{chassis_family or 'unknown'}, best Swiss-Prot identity first")
        lines.append("  dbd_donors:")
        lines += [f"    - {d}" for d in dbd_donors]
        if short_donors:
            lines.append(f"  # {len(short_donors)} same-family regulator(s) skipped as "
                         f"too short to hold a receiver and a DBD "
                         f"({a.min_rr_length}-{a.max_rr_length} aa):")
            for pid, n in short_donors[:8]:
                lines.append(f"  #   {pid}: {n} aa")
    else:
        lines.append("  dbd_donors: null        # no same-family donor found; "
                     "re-run with --cross_family_donors")
    if relay_pairs:
        lines.append("  # phosphorelay swaps: each kinase donor paired with the")
        lines.append("  # regulator adjacent to it in its own genome")
        lines.append("  relay_pairs:")
        for rp in relay_pairs:
            lines += [f"    - kinase: {rp['kinase']}", f"      rr: {rp['rr']}"]
    else:
        lines.append("  relay_pairs: []         # none proposed, so relay-swap "
                     "mode would build the wild type only.")
        lines.append(f"  # Why, for the {len(relay_rejected.get(chassis_sk_id, []))} "
                     f"swap partner(s) of chassis kinase {chassis_sk_id}:")
        for don, mate, why in relay_rejected.get(chassis_sk_id, [])[:8]:
            lines.append(f"  #   {don} -> {mate or '(no adjacent regulator)'}: {why}")
    cfg_path.write_text("\n".join(lines) + "\n")

    n_sk = sum(1 for r in parts.values() if r["role"] == "SK")
    n_rr = sum(1 for r in parts.values() if r["role"] == "RR")
    sources = Counter(
        re.search(r"hamp_source=(\w+)", r["notes"]).group(1)
        for r in parts.values()
        if r["role"] == "SK" and "hamp_source=" in r["notes"])
    print(f"{len(parts)} parts ({n_sk} SK, {n_rr} RR) -> {parts_path}", file=sys.stderr)
    print(f"  HAMP provenance: "
          f"{', '.join(f'{k}={v}' for k, v in sorted(sources.items())) or 'none'}",
          file=sys.stderr)
    print(f"  chassis: sk={sk_key} rr={rr_key} family={chassis_family or 'unknown'}",
          file=sys.stderr)
    print(f"  {len(dbd_donors)} DBD donors, {len(relay_pairs)} relay pairs "
          f"-> {cfg_path}", file=sys.stderr)
    if known_promoters is None:
        print("  output_promoter left blank (no --chassis given); recommendations in "
              f"{prom_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
