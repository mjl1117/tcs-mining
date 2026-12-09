#!/usr/bin/env python3
"""Collapse the per-PAIR HAMP swap table into a per-PROTEIN parts table.

Why this exists
---------------
The structural branch of this pipeline (AlphaFold download -> pLDDT analysis ->
RFDiffusion linker design) was wired to results/chimera_targets/chimera_candidates.tsv
and filters it for chimera_type == "HK_sensor_swap". That table holds 198 rows,
all of them RR_DBD_swap: zero sensor swaps, so the filter matched nothing and
every stage downstream wrote an empty table and exited 0.

The sensor swaps live in results/chimera_targets/hamp_swap_candidates.tsv --
6,096 acceptor/donor PAIRS. Two shapes do not line up:

  * hamp_swap_candidates.tsv is per-pair    (acceptor, donor, junction, phase)
  * download_alphafold.py / prepare_rfdiffusion.py are per-protein
    (protein_id, best_hit, chimera_type, cluster_size)

A structure is a property of a protein, not of a pair, so the fix belongs here
rather than in either script: flatten the pair table to the set of distinct
proteins that appear in it, carry the per-protein evidence, and emit the four
columns both scripts already expect. Neither script changes.

Columns emitted
---------------
protein_id            RefSeq accession (a HAMP-bearing HK representative)
best_hit              DIAMOND Swiss-Prot sseqid, sp|UniProt|Name -- the field
                      download_alphafold.py parses the UniProt ID out of
chimera_type          constant "HK_sensor_swap" -- the value both scripts filter on
cluster_size          MMseqs2 cluster membership count for this representative,
                      counted from clusters.tsv (rep -> member). Both scripts rank
                      by it, so it is a real count, not a stand-in: a large
                      cluster means the part generalises across many homologues.
n_swap_pairs          pairs this protein takes part in, either role
n_as_acceptor         pairs where it supplies the kinase core
n_as_donor            pairs where it supplies the sensor
n_phase_match         pairs whose heptad phases agree (phase_match is True)
best_motif_score      best N-x-(M/L/I/V) junction-motif score over its pairs
best_junction_ident   best junction identity (%) over its pairs
junction_pos          1-indexed position of the N in the N-x-[ML] crossover
                      anchor, in this protein's own numbering. Carried through
                      so the junction design stage can anchor on the crossover
                      this pipeline actually calls, rather than re-deriving a
                      junction from Pfam domain edges. Note what this coordinate
                      is NOT: measured over all 429 proteins it sits at a median
                      86% of the way through the HAMP domain (p10 0.80, p90
                      0.89), i.e. toward AS2, not at the start of AS1 that
                      find_junction's docstring describes. See
                      prepare_rfdiffusion.py --anchor.

Proteins with no Swiss-Prot best hit are dropped and counted: without an
accession there is no AlphaFold DB entry to fetch, so they cannot reach the
structural branch at all.

Note on hk_annotation.tsv: it has NO header row. It is raw DIAMOND outfmt 6
(qseqid sseqid pident length qcovhsp evalue bitscore stitle). Reading it with a
header would silently consume the first hit as column names.
"""

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd

ANNOT_COLS = ["qseqid", "sseqid", "pident", "length",
              "qcovhsp", "evalue", "bitscore", "stitle"]


def best_hits(path):
    """protein_id -> sseqid of its lowest-evalue DIAMOND hit."""
    ann = pd.read_csv(path, sep="\t", header=None, names=ANNOT_COLS)
    ann = ann.sort_values("evalue").drop_duplicates(subset="qseqid", keep="first")
    return dict(zip(ann["qseqid"], ann["sseqid"]))


def cluster_sizes(path):
    """representative -> number of members, from an MMseqs2 rep<TAB>member table."""
    sizes = defaultdict(int)
    with open(path) as fh:
        for line in fh:
            rep = line.split("\t", 1)[0].strip()
            if rep:
                sizes[rep] += 1
    return sizes


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--swaps", required=True,
                   help="results/chimera_targets/hamp_swap_candidates.tsv")
    p.add_argument("--annotation", required=True,
                   help="results/annotation/hk_annotation.tsv (headerless DIAMOND)")
    p.add_argument("--clusters", required=True,
                   help="results/clusters/hk_clusters/clusters.tsv")
    p.add_argument("--output", required=True)
    args = p.parse_args()

    swaps = pd.read_csv(args.swaps, sep="\t")
    hits = best_hits(args.annotation)
    sizes = cluster_sizes(args.clusters)

    # Per-protein aggregation over both roles.
    stats = defaultdict(lambda: {"acceptor": 0, "donor": 0, "phase": 0,
                                 "motif": 0.0, "ident": 0.0,
                                 "junction": set(),
                                 "junction_flag": set()})
    for _, r in swaps.iterrows():
        phase_ok = bool(r["phase_match"])
        for role, pid, jcol in (("acceptor", r["acceptor"], "junction_pos_a"),
                                ("donor", r["donor"], "junction_pos_b")):
            s = stats[pid]
            s[role] += 1
            s["phase"] += int(phase_ok)
            s["motif"] = max(s["motif"], float(r["motif_score"]))
            s["ident"] = max(s["ident"], float(r["junction_identity"]))
            # The crossover position is a property of the protein, not of the
            # pair: hamp_centric_swap_candidates.py calls find_junction once
            # per protein and copies the result into every pair it appears in.
            # Collected as a set so that stops being an assumption — a protein
            # carrying two different junctions would mean the pair table was
            # built from inconsistent inputs, and it is reported rather than
            # silently resolved by whichever row happened to come last.
            s["junction"].add(int(r[jcol]))
            # Carry the detector's own warning forward. A junction called only
            # by the fallback scan, or on a weak motif, is the one most likely
            # to be wrong, and the design stage has no way to re-derive that.
            # pandas reads an empty flag cell as NaN, which is truthy, so the
            # emptiness test has to be pd.notna and not a bare truth check.
            fcol = "junction_flag_" + jcol[-1]      # junction_pos_a -> _a
            fval = r.get(fcol)
            if pd.notna(fval) and str(fval).strip():
                s["junction_flag"].add(str(fval))

    rows, unmapped, inconsistent = [], [], []
    for pid, s in stats.items():
        hit = hits.get(pid)
        if not hit:
            unmapped.append(pid)
            continue
        if len(s["junction"]) > 1:
            inconsistent.append((pid, sorted(s["junction"])))
        rows.append({
            "protein_id": pid,
            "best_hit": hit,
            "chimera_type": "HK_sensor_swap",
            "cluster_size": sizes.get(pid, 1),
            "n_swap_pairs": s["acceptor"] + s["donor"],
            "n_as_acceptor": s["acceptor"],
            "n_as_donor": s["donor"],
            "n_phase_match": s["phase"],
            "best_motif_score": s["motif"],
            "best_junction_ident": s["ident"],
            "junction_pos": min(s["junction"]) if s["junction"] else None,
            "junction_flag": ";".join(sorted(s["junction_flag"])),
        })

    out = pd.DataFrame(rows).sort_values(
        ["cluster_size", "n_swap_pairs"], ascending=False)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)

    print(f"HAMP sensor-swap parts table: {args.output}")
    print(f"  pairs read:              {len(swaps)}")
    print(f"  distinct proteins:       {len(stats)}")
    print(f"  with Swiss-Prot hit:     {len(out)}")
    print(f"  dropped (no hit):        {len(unmapped)}")
    if inconsistent:
        print(f"  WARNING: {len(inconsistent)} protein(s) carry more than one "
              f"junction_pos across their pairs; using the lowest. "
              f"{inconsistent[:3]}")
    if not out.empty:
        print(f"  cluster_size: min={out['cluster_size'].min()} "
              f"median={int(out['cluster_size'].median())} "
              f"max={out['cluster_size'].max()}")
        print("\n  top 5 by cluster size:")
        print(out.head(5)[["protein_id", "best_hit", "cluster_size",
                           "n_swap_pairs", "best_motif_score"]].to_string(index=False))
    if unmapped:
        print(f"\n  unmapped examples: {unmapped[:5]}")


if __name__ == "__main__":
    main()
