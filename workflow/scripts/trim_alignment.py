#!/usr/bin/env python3
"""Drop alignment columns below an occupancy threshold.

Progressive alignment over thousands of divergent sequences accumulates sparse
insertion columns: each one is real for the handful of sequences carrying it
and a gap for everyone else. They inflate width enormously while contributing
almost nothing a tree can use, because a column present in 2% of taxa supports
no split among the other 98%.

Measured on this dataset, HisKA (PF00512) cluster representatives:

    3,583 sequences, median domain length 65 aa
    MAFFT --auto           ->   900 columns, 92.8% gaps
    occupancy >= 50%       ->    65 columns, 91.0% mean occupancy

65 columns is the domain. The other 835 were insertions. Trimming is therefore
not discarding signal here -- it is discarding the absence of signal, and what
remains is a near-complete matrix.

Default threshold is 0.5. Raising it trims harder (>=80% gave 56 columns at
95.2% occupancy); lowering it keeps more sparse columns (>=20% gave 70 at
86.4%). Sequences left with no residues after trimming are dropped and counted.
"""
import argparse
import sys
from pathlib import Path


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="aligned FASTA")
    p.add_argument("--output", required=True)
    p.add_argument("--min-occupancy", type=float, default=0.5,
                   help="keep columns with at least this fraction of non-gap "
                        "residues (default 0.5)")
    args = p.parse_args()

    recs = list(read_fasta(args.input))
    if not recs:
        sys.exit(f"{args.input} is empty")

    widths = {len(s) for _, s in recs}
    if len(widths) != 1:
        sys.exit(f"{args.input} is not aligned: {len(widths)} distinct lengths")
    n, w = len(recs), widths.pop()

    occ = [0] * w
    for _, s in recs:
        for i, c in enumerate(s):
            if c != "-":
                occ[i] += 1
    keep = [i for i, o in enumerate(occ) if o / n >= args.min_occupancy]
    if not keep:
        sys.exit(f"no column reaches {args.min_occupancy:.0%} occupancy; "
                 f"the alignment has no conserved core to trim to")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    dropped = 0
    kept_res = 0
    with open(args.output, "w") as out:
        for name, s in recs:
            t = "".join(s[i] for i in keep)
            if t.count("-") == len(t):
                dropped += 1
                continue
            kept_res += len(t) - t.count("-")
            out.write(f">{name}\n")
            for j in range(0, len(t), 60):
                out.write(t[j:j + 60] + "\n")

    written = n - dropped
    print(f"Trimmed {args.input} at >= {args.min_occupancy:.0%} occupancy")
    print(f"  {n} seqs x {w} cols  ->  {written} seqs x {len(keep)} cols")
    print(f"  width retained:   {100*len(keep)/w:.1f}%")
    if written:
        print(f"  final occupancy:  {100*kept_res/(written*len(keep)):.1f}%")
    print(f"  all-gap rows dropped: {dropped}")


if __name__ == "__main__":
    main()
