#!/usr/bin/env python3
"""Fold the mined HAMP sensor-swap proteins with ESMFold, for linker design.

Why this exists
---------------
The structural branch used to get its structures from AlphaFold DB, mapped via
each protein's DIAMOND best hit. A best hit is by construction a HOMOLOG, not
the protein itself: over the design candidates it ran 32-65% identity, with
length differences up to +287 residues. The domain coordinates
(sensor_end, hamp_start) are measured on the MINED protein's own sequence, so
indexing them into a homolog's structure mixes two numbering systems. It
produced "Pose::residue(seqpos) out of range" in Remodel and, worse, would
have silently placed junctions at the wrong residues anywhere the lengths
happened to be compatible.

ESMFold folds the mined sequence itself, so residue i of the model IS residue i
of the sequence the domtbl describes. No coordinate transfer, nothing to
validate. That is the whole reason to prefer it here over a better-quality
model of a different protein.

Trade-off worth stating: ESMFold is generally less accurate than AlphaFold2,
and it is poor on membrane-embedded helices in particular -- expect low pLDDT
over the TM region. For this task that is acceptable, because the design
target is the sensor->HAMP junction and the HAMP/kinase core, not the TM span,
and correct numbering matters more than absolute model quality.

Outputs
-------
  <outdir>/<protein_id>.pdb      one model per protein, numbered 1..L
  <outdir>/esm_manifest.tsv      protein_id, seq_len, chain_len, mean pLDDT, path

The manifest column names match the AF2 manifest (protein_id, af2_pdb) so the
downstream design-prep script needs no change -- `af2_pdb` here means "the
structure for this protein", whatever produced it.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def pick_device(pref="auto"):
    import torch
    if pref == "auto":
        if torch.backends.mps.is_available():
            return torch.device("mps")
        if torch.cuda.is_available():
            return torch.device("cuda")
        return torch.device("cpu")
    return torch.device(pref)


def plddt_from_pdb(pdb_string):
    """Mean B-factor over CA atoms; ESMFold writes pLDDT there."""
    vals = [float(l[60:66]) for l in pdb_string.splitlines()
            if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    return sum(vals) / len(vals) if vals else float("nan")


def rescale_plddt_to_100(pdb_string):
    """Put pLDDT on the 0-100 scale AlphaFold uses. Returns (text, scaled).

    transformers' ESMFold writer emits pLDDT on 0-1 (observed range here
    0.66-0.99), while AF2 PDBs carry 0-100. Everything downstream was written
    against AF2: analyze_af2_hamp_plddt thresholds "high confidence" at
    B-factor > 70 and "disordered" at < 50. Left on the 0-1 scale, a perfectly
    confident ESMFold model scores 0.99 and reads as catastrophically
    disordered -- no error, just every protein silently failing every check.

    Detect by range rather than by transformers version: if no CA B-factor
    exceeds 1.0 the file is on the fractional scale, so multiply by 100.
    """
    lines = pdb_string.splitlines(keepends=True)
    cas = [float(l[60:66]) for l in lines
           if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    if not cas or max(cas) > 1.0:
        return pdb_string, False

    out = []
    for l in lines:
        if l.startswith(("ATOM", "HETATM")) and len(l) >= 66:
            try:
                b = float(l[60:66]) * 100.0
            except ValueError:
                out.append(l)
                continue
            out.append(f"{l[:60]}{min(b, 999.99):6.2f}{l[66:]}")
        else:
            out.append(l)
    return "".join(out), True


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--parts", required=True,
                   help="results/chimera_targets/hamp_swap_parts.tsv")
    p.add_argument("--fasta", required=True,
                   help="results/representatives/hk_reps.faa")
    p.add_argument("--outdir", required=True)
    p.add_argument("--n-proteins", type=int, default=10,
                   help="Fold the top N by --rank-column (default 10)")
    p.add_argument("--rank-column", default="n_swap_pairs")
    p.add_argument("--max-length", type=int, default=800,
                   help="Skip longer sequences: ESMFold memory is quadratic "
                        "in length (default 800)")
    p.add_argument("--device", default="auto",
                   help="auto (MPS > CUDA > CPU), mps, cuda or cpu")
    args = p.parse_args()

    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding

    parts = pd.read_csv(args.parts, sep="\t")
    seqs = read_fasta(args.fasta)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    todo = (parts.sort_values(args.rank_column, ascending=False)
                 .drop_duplicates("protein_id"))
    picked, skipped = [], []
    for _, r in todo.iterrows():
        s = seqs.get(r["protein_id"])
        if s is None:
            skipped.append((r["protein_id"], "not in fasta"))
        elif len(s) > args.max_length:
            skipped.append((r["protein_id"], f"len {len(s)} > {args.max_length}"))
        else:
            picked.append((r["protein_id"], s))
        if len(picked) >= args.n_proteins:
            break

    if not picked:
        sys.exit("No foldable protein selected; check --max-length and --parts.")

    print(f"Folding {len(picked)} proteins "
          f"(lengths {min(len(s) for _, s in picked)}-"
          f"{max(len(s) for _, s in picked)})")
    if skipped:
        print(f"  skipped {len(skipped)}: {skipped[:4]}")

    device = pick_device(args.device)
    print(f"Device: {device}")
    tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1")
    model = model.eval().to(device)

    rows = []
    for pid, seq in picked:
        out_pdb = outdir / f"{pid}.pdb"
        if out_pdb.exists() and out_pdb.stat().st_size > 0:
            txt, scaled = rescale_plddt_to_100(out_pdb.read_text())
            if scaled:
                out_pdb.write_text(txt)   # fix files written on the 0-1 scale
            rows.append({"protein_id": pid, "seq_len": len(seq),
                         "mean_plddt": plddt_from_pdb(txt),
                         "af2_pdb": str(out_pdb), "source": "esmfold",
                         "device": "cached"})
            print(f"  {pid}: cached")
            continue

        inputs = tok([seq], return_tensors="pt", add_special_tokens=False)
        used = device
        try:
            with torch.no_grad():
                out = model(**{k: v.to(device) for k, v in inputs.items()})
        except (RuntimeError, NotImplementedError) as e:
            # The documented MPS gap in ESMFold's folding trunk. Retry on CPU
            # rather than losing the protein, and say so explicitly.
            if device.type != "cpu":
                print(f"  {pid}: {device} failed ({type(e).__name__}); "
                      f"retrying on CPU")
                model.to("cpu")
                used = torch.device("cpu")
                with torch.no_grad():
                    out = model(**inputs)
            else:
                print(f"  {pid}: folding failed ({e})")
                continue

        pdb_string, _ = rescale_plddt_to_100(model.output_to_pdb(out)[0])
        out_pdb.write_text(pdb_string)
        mp = plddt_from_pdb(pdb_string)
        rows.append({"protein_id": pid, "seq_len": len(seq),
                     "mean_plddt": mp, "af2_pdb": str(out_pdb),
                     "source": "esmfold", "device": str(used)})
        print(f"  {pid}: len {len(seq)}, mean pLDDT {mp:.1f}  -> {out_pdb}")

    man = pd.DataFrame(rows)
    man_path = outdir / "esm_manifest.tsv"
    man.to_csv(man_path, sep="\t", index=False)
    print(f"\nManifest: {man_path} ({len(man)} structures)")
    if not man.empty:
        print(f"  mean pLDDT: min={man['mean_plddt'].min():.1f} "
              f"median={man['mean_plddt'].median():.1f} "
              f"max={man['mean_plddt'].max():.1f}")


if __name__ == "__main__":
    main()
