#!/usr/bin/env python3
"""Excise the conserved catalytic core from each sequence, for phylogeny.

Why this exists
---------------
Phylogeny here was built from FULL-LENGTH cluster representatives, and that is
not a well-posed alignment problem. Two histidine kinases share only their
catalytic core (HisKA + HATPase_c); their sensor domains are unrelated by
design -- that variability is the biology this project mines. Aligning 4,152
such proteins end to end gave, measured on this dataset:

    HK: 4,152 seqs -> 38,274 columns, 98.29% gaps, 14.8x the LONGEST sequence
    RR: 2,303 seqs -> 25,148 columns, 98.71% gaps,  5.5x the LONGEST sequence

An alignment wider than its own longest member means sequences occupy largely
non-overlapping column ranges: MAFFT stacked them rather than aligning them. A
tree from ~1.5% occupancy is not interpretable, and FastTree needed hours to
produce one.

Splitting HK from RR (an earlier fix) was necessary but not sufficient -- it
only moved 93x to 58x/78x. The remaining divergence is WITHIN each family, so
the fix is to align the part that is actually homologous.

Gene Ontology cannot do this job: GO terms annotate a gene product as a whole
and carry no sequence coordinates. Domain coordinates come from matching a
domain MODEL to the sequence -- here Pfam HMMs via `hmmsearch --domtblout`,
whose ali_from/ali_to give exactly the residue ranges needed. (InterPro maps
its entries TO GO terms, so domains produce GO annotations, never the reverse.)

What it does
------------
For every sequence, take all hits to the requested Pfam accessions, merge
overlapping ranges, and concatenate the residues in N-to-C order. Sequences
with no hit to any requested accession are dropped and counted -- that is an
honest exclusion, not a silent one.
"""
import argparse
import sys
from pathlib import Path

# hmmsearch --domtblout columns, 0-based. The file is whitespace-separated with
# a free-text description at the end, so split with maxsplit and index from the
# left only.
C_TARGET = 0      # sequence name
C_QACC = 4        # query (profile) accession, e.g. PF00512.31
C_ALI_FROM = 17   # 1-based, inclusive
C_ALI_TO = 18     # 1-based, inclusive


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def read_domains(domtbl, wanted):
    """{sequence: [(start, end), ...]} for hits to `wanted`, 1-based inclusive."""
    hits = {}
    with open(domtbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split(None, 22)
            if len(f) < 19:
                continue
            acc = f[C_QACC].split(".")[0]
            if acc not in wanted:
                continue
            try:
                a, b = int(f[C_ALI_FROM]), int(f[C_ALI_TO])
            except ValueError:
                continue
            hits.setdefault(f[C_TARGET], []).append((a, b))
    return hits


def merge(spans):
    """Merge overlapping/adjacent 1-based inclusive spans, in order."""
    out = []
    for a, b in sorted(spans):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domtbl", required=True, help="hmmsearch --domtblout table")
    p.add_argument("--fasta", required=True, help="the sequences it was run on")
    p.add_argument("--accessions", required=True,
                   help="comma-separated Pfam accessions forming the core, "
                        "e.g. PF00512,PF02518 for HK or PF00072 for RR")
    p.add_argument("--output", required=True)
    p.add_argument("--min-length", type=int, default=50,
                   help="drop cores shorter than this many residues (default 50); "
                        "a very short core is a fragmentary hit, not a domain")
    args = p.parse_args()

    wanted = {a.strip().split(".")[0] for a in args.accessions.split(",") if a.strip()}
    if not wanted:
        sys.exit("--accessions is empty")

    hits = read_domains(args.domtbl, wanted)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)

    n_in = n_out = n_nohit = n_short = 0
    core_lens = []
    with open(args.output, "w") as out:
        for name, seq in read_fasta(args.fasta):
            n_in += 1
            spans = hits.get(name)
            if not spans:
                n_nohit += 1
                continue
            core = "".join(seq[a - 1:b] for a, b in merge(spans))
            if len(core) < args.min_length:
                n_short += 1
                continue
            out.write(f">{name}\n")
            for i in range(0, len(core), 60):
                out.write(core[i:i + 60] + "\n")
            core_lens.append(len(core))
            n_out += 1

    accs = ",".join(sorted(wanted))
    print(f"Core domains [{accs}] from {args.fasta}")
    print(f"  sequences in:          {n_in}")
    print(f"  no hit to the core:    {n_nohit}  (dropped)")
    print(f"  core < {args.min_length} aa:         {n_short}  (dropped)")
    print(f"  written:               {n_out}")
    if core_lens:
        core_lens.sort()
        m = core_lens[len(core_lens) // 2]
        print(f"  core length: min={core_lens[0]} median={m} max={core_lens[-1]}")
    if n_out == 0:
        sys.exit("no sequence retained a core domain -- check --accessions "
                 "against the profiles actually present in the domtbl")


if __name__ == "__main__":
    main()
