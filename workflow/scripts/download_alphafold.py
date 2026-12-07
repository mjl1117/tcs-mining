#!/usr/bin/env python3
"""Download AlphaFold2 predicted structures from EBI for chimera candidate proteins.

Uses DIAMOND best hits (Swiss-Prot sseqid) to extract UniProt accessions,
then fetches PDB files from the EBI AlphaFold database:
  https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v6.pdb
(resolved via the prediction API, which reports the current version)

pLDDT per-residue confidence scores in the B-factor column provide an
independent measure of HAMP helix structural confidence — useful for
identifying whether the linker region is well-predicted (pLDDT > 70)
or disordered (pLDDT < 50), which informs chimera design feasibility.
"""

import argparse
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests


def extract_uniprot_id(sseqid):
    """Extract UniProt accession from Swiss-Prot sseqid.

    Handles formats like:
      sp|P23837|PHOQ_ECOLI  →  P23837
      P23837                →  P23837
    """
    if pd.isna(sseqid):
        return None
    m = re.match(r"sp\|(\w+)\|", str(sseqid))
    if m:
        return m.group(1)
    # Bare accession fallback
    if re.match(r"^[A-Z][0-9][A-Z0-9]{3}[0-9]$", str(sseqid)):
        return str(sseqid)
    return None


def download_af2_structure(uniprot_id, outdir, version=4, retries=2):
    """Download AF2 PDB from the EBI AlphaFold database.

    Returns (ok, reason). `reason` is "ok", "cached", "absent" (a real 404 --
    the accession has no model), "http:<code>", or "net:<ExceptionClass>".

    This used to return a bare True/False, with False covering BOTH a 404 and
    every requests exception -- timeout, DNS failure, TLS error, proxy refusal.
    The caller then printed the failures as "Not in AF2 DB", which is a claim
    about the database that the code never checked. On a run that downloaded
    0 of 113, that message named the wrong cause with total confidence, for
    entries including P30847 (BaeS, E. coli), which certainly has a model.
    Distinguishing the two matters: "absent" is a fact about the accession and
    nothing can fix it, while "net:" is a fact about this machine's connection
    and a retry elsewhere succeeds.
    """
    outfile = Path(outdir) / f"{uniprot_id}.pdb"
    if outfile.exists() and outfile.stat().st_size > 0:
        return True, "cached"

    # Ask the API which file actually exists rather than hardcoding a version.
    #
    # This script requested model_v4 and had a 100% failure rate from the day
    # it was written: AlphaFold DB is on v6 and v3/v4/v5 are all retired, so
    # every single request 404'd. Because a 404 was reported as "not in AF2 DB",
    # the stage looked like a data limitation rather than a dead URL, and no
    # structure was ever downloaded on this machine.
    #
    # Pinning any version just moves the expiry date. The API's pdbUrl is
    # authoritative and tracks releases, so resolve through it and fall back to
    # the --af2_version template only if the API is unreachable.
    url = None
    try:
        api = requests.get(
            f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}",
            timeout=30)
        if api.status_code == 200:
            entries = api.json()
            if entries:
                url = entries[0].get("pdbUrl")
        elif api.status_code == 404:
            return False, "absent"  # the API has no entry: genuinely unmodelled
    except (requests.RequestException, ValueError):
        pass
    if not url:
        url = (f"https://alphafold.ebi.ac.uk/files/"
               f"AF-{uniprot_id}-F1-model_v{version}.pdb")

    last = "unknown"
    for attempt in range(retries + 1):
        try:
            resp = requests.get(url, timeout=30)
            if resp.status_code == 200:
                outfile.write_text(resp.text)
                return True, "ok"
            if resp.status_code == 404:
                return False, "absent"  # no model for this accession
            last = f"http:{resp.status_code}"
        except requests.RequestException as e:
            last = f"net:{type(e).__name__}"
        if attempt < retries:
            time.sleep(2 ** attempt)
    return False, last


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chimera_candidates", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--max_structures", type=int, default=150,
                        help="Download AF2 structures for top N candidates only")
    parser.add_argument("--af2_version", type=int, default=6,
                        help="Fallback AFDB file version, used only if the "
                             "prediction API is unreachable. v3-v5 are "
                             "retired; v6 is current. The API is queried "
                             "first so this rarely matters.")
    parser.add_argument("--rank_column", default="cluster_size",
                        help="Column to rank candidates by when choosing which "
                             "--max_structures to fetch (default cluster_size). "
                             "The HAMP sensor-swap parts table passes "
                             "n_swap_pairs instead: its cluster_size runs 1-16 "
                             "with a median of 1, so ranking on it would make "
                             "the cut near-arbitrary, while n_swap_pairs spans "
                             "1-95 and measures how many partners a part "
                             "actually has.")
    parser.add_argument("--manifest_name", default="af2_manifest.tsv",
                        help="Manifest filename inside --outdir. Each candidate "
                             "source needs its own: the RR DBD-swap and HAMP "
                             "sensor-swap branches share no proteins, so one "
                             "file would silently overwrite the other.")
    args = parser.parse_args()

    Path(args.outdir).mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.chimera_candidates, sep="\t")
    df["uniprot_id"] = df["best_hit"].apply(extract_uniprot_id)

    if args.rank_column not in df.columns:
        sys.exit(f"--rank_column {args.rank_column!r} is not a column of "
                 f"{args.chimera_candidates}. Available: {list(df.columns)}")

    # Prioritise HK_sensor_swap (best-ranked first), then RR_DBD_swap
    df_sorted = df.sort_values(
        ["chimera_type", args.rank_column], ascending=[True, False]
    )
    uniprot_ids = (
        df_sorted["uniprot_id"].dropna().unique()[: args.max_structures]
    )

    print(f"Downloading AF2 structures for {len(uniprot_ids)} UniProt entries...")

    downloaded = 0
    by_reason = defaultdict(list)
    for uid in uniprot_ids:
        ok, reason = download_af2_structure(
            uid, args.outdir, version=args.af2_version)
        by_reason[reason].append(uid)
        if ok:
            downloaded += 1
        time.sleep(0.1)  # Respect EBI rate limits

    print(f"Downloaded: {downloaded} / {len(uniprot_ids)}")
    for reason in sorted(by_reason):
        if reason in ("ok", "cached"):
            continue
        uids = by_reason[reason]
        label = {"absent": "no model in AF2 DB"}.get(reason, reason)
        print(f"  failed [{label}]: {len(uids)}  e.g. {uids[:5]}")

    # A run where nothing succeeded and nothing was a clean 404 is a local
    # connectivity problem, not a database gap. Say so instead of leaving the
    # next reader to conclude the accessions are bad.
    net_failures = sum(len(v) for k, v in by_reason.items()
                       if k.startswith("net:") or k.startswith("http:"))
    if downloaded == 0 and net_failures:
        print(f"\n  WARNING: 0 downloads and {net_failures} transport-level "
              f"failures. This is a connection problem (VPN, proxy or DNS), "
              f"not missing models. The accessions were never tested against "
              f"the database.")

    # Write manifest linking chimera candidates → AF2 PDB paths.
    # The phase columns exist on chimera_candidates.tsv but not on the HAMP
    # sensor-swap parts table (phase there is a property of a PAIR, not of a
    # protein), so carry them only when present rather than KeyError-ing.
    base_cols = ["protein_id", "best_hit", "uniprot_id", "chimera_type",
                 "cluster_size"]
    extra_cols = [c for c in ("linker_phase_compatible",
                              "linker_validation_required",
                              "n_swap_pairs", "n_phase_match",
                              "best_motif_score")
                  if c in df_sorted.columns]
    manifest = df_sorted[base_cols + extra_cols].dropna(
        subset=["uniprot_id"]).drop_duplicates(subset=["uniprot_id"])

    manifest["af2_pdb"] = manifest["uniprot_id"].apply(
        lambda uid: str(Path(args.outdir) / f"{uid}.pdb")
        if (Path(args.outdir) / f"{uid}.pdb").exists()
        else None
    )
    manifest_path = Path(args.outdir) / args.manifest_name
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(f"Manifest: {manifest_path} ({len(manifest)} entries, "
          f"{manifest['af2_pdb'].notna().sum()} with structures)")


if __name__ == "__main__":
    main()
