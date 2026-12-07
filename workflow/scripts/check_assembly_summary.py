#!/usr/bin/env python3
"""Verify that a local copy of NCBI's RefSeq assembly_summary.txt is complete.

This check used to run at parse time in the Snakefile, which meant no target in
the workflow could be listed, let alone built, without a 250 MB download —
including the many targets that never read the file. The workflow now derives
RefSeq FTP paths arithmetically from assembly ids, so the summary is needed only
to *describe* genomes (taxonomy, assembly level), not to find them. The check
therefore moved here and runs as part of the one stage that actually reads it.

The check itself is unchanged, and it is deliberately more than a tail check.

A ~250 MB transfer drops often enough that a *partial* file is the likely
failure, not a missing one, and a partial file is worse: pandas parses it
happily and every genome past the truncation point silently disappears, which
reads like a curation choice rather than a broken download.

Checking the tail is not enough. The guard once did only that while the error
message it raised recommended `curl -C -`. Those two together produce the one
corruption a tail check cannot see. NCBI regenerates assembly_summary.txt as
genomes are added, so a resume asks for byte N onward of a file that is no
longer the file the local prefix came from, and the result is an old prefix
spliced to a new tail. Observed on 2026-12-04 after several resumes: 556,171
data rows, 556,170 with 38 columns and exactly one with 28, at byte 246,895,745
against a logged resume offset of 246,895,010. That file was the right size,
ended with a complete line, and its last row had a full 38 columns — it passed
the old check completely.

So scan every row's column count, not just the last one. That costs a few
seconds over 250 MB, too slow to repeat on every parse, so the verdict is
memoised in a sidecar keyed on (size, mtime).
"""
from __future__ import annotations

import argparse
import os
import sys

ASSEMBLY_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/"
                "assembly_summary.txt")
ASSEMBLY_MIN_COLUMNS = 20       # the documented RefSeq minimum
VERIFIED_SUFFIX = ".verified"


def _fingerprint(path):
    st = os.stat(path)
    return f"{st.st_size} {st.st_mtime_ns}"


def _column_census(path):
    """{n_columns: (count, first_lineno, first_byte_offset)} over data rows."""
    census = {}
    offset = 0
    with open(path, "rb") as fh:
        for lineno, raw in enumerate(fh, 1):
            start = offset
            offset += len(raw)
            if raw.startswith(b"#"):
                continue
            line = raw.rstrip(b"\n")
            if not line.strip():
                continue
            n = line.count(b"\t") + 1
            if n in census:
                count, first_line, first_byte = census[n]
                census[n] = (count + 1, first_line, first_byte)
            else:
                census[n] = (1, lineno, start)
    return census


def assembly_summary_problem(path):
    """None if the file looks complete, else a phrase describing the problem."""
    if not os.path.exists(path):
        return "not found"
    with open(path, "rb") as fh:
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        if size == 0:
            return "is empty"
        fh.seek(max(0, size - 65536))
        tail = fh.read().decode("utf-8", "replace")
    if not tail.endswith("\n"):
        return (f"ends mid-line ({size / 1e6:.0f} MB) — the transfer was cut "
                "short")
    rows = [r for r in tail.splitlines() if r.strip()]
    if not rows:
        return "has no data rows in its last 64 KB"
    fields = len(rows[-1].split("\t"))
    if fields < ASSEMBLY_MIN_COLUMNS:
        return (f"has a final row of only {fields} columns, expected at least "
                f"{ASSEMBLY_MIN_COLUMNS} — the transfer was cut short")

    sidecar = path + VERIFIED_SUFFIX
    fingerprint = _fingerprint(path)
    try:
        if open(sidecar).read().strip() == fingerprint:
            return None
    except OSError:
        pass

    census = _column_census(path)
    if not census:
        return "has no data rows at all"
    modal = max(census, key=lambda n: census[n][0])
    odd = {n: v for n, v in census.items() if n != modal}
    if odd:
        total = sum(v[0] for v in census.values())
        worst = min(odd.items(), key=lambda kv: kv[1][2])   # earliest in file
        n_cols, (count, lineno, byte) = worst
        detail = ", ".join(f"{v[0]} with {n}" for n, v in sorted(odd.items()))
        return (f"is spliced, not merely short: {total} data rows, "
                f"{census[modal][0]} with {modal} columns and {detail}. The "
                f"first disagreeing row is line {lineno} ({n_cols} columns) at "
                f"byte {byte} ({byte / 1e6:.1f} MB). That is what `curl -C -` "
                "produces once the remote file has changed since the partial "
                "download — an old prefix spliced to a new tail. Compare that "
                "byte offset with the 'Resuming transfer from byte position' "
                "line in your curl output. Re-download it WITHOUT -C")

    try:
        with open(sidecar, "w") as fh:
            fh.write(fingerprint + "\n")
    except OSError:
        pass        # a read-only checkout just pays the scan each time
    return None


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--assembly_summary", required=True)
    a = p.parse_args(argv)

    problem = assembly_summary_problem(a.assembly_summary)
    if problem is None:
        print(f"{a.assembly_summary}: complete")
        return 0
    sys.stderr.write(
        f"{a.assembly_summary} {problem}.\n\n"
        "This stage cannot be evaluated without a complete copy of NCBI's "
        "RefSeq assembly summary (~250 MB, not committed). Fetch it fresh:\n"
        "  mkdir -p data/metadata && curl -L --retry 8 --retry-delay 3 \\\n"
        "    --retry-all-errors --fail --output-dir data/metadata \\\n"
        f"    -o assembly_summary.txt.part {ASSEMBLY_URL} \\\n"
        f"  && mv {a.assembly_summary}.part {a.assembly_summary}\n\n"
        "Do NOT pass '-C -' here. NCBI regenerates this file as genomes are "
        "added, so a resume splices an old prefix to a new tail and produces a "
        "file that looks complete. Download to .part and move it into place so "
        "an interrupted transfer cannot be mistaken for a finished one.\n")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
