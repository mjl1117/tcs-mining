# Proposed cross-link text for the tcschimera README

Nothing in `tcschimera` was edited to build this repository. This file holds the
wording proposed for the other side of the link, so whoever owns that README can
paste, edit or reject it.

`tcschimera`'s `src/tcschimera/parts.py` already says the parts table is "the
hand-off point from a TCS genome-mining pipeline", and `docs/parts_schema.md`
says it is "the hand-off point between a two-component-system genome-mining
pipeline and `tcschimera`". Neither names a pipeline. These two sentences are now
true of a specific, public one.

---

## Option A — a short paragraph for the section that introduces `--parts`

> ### Where a parts table comes from
>
> You can write one by hand, but it is meant to be generated.
> [tcs-mining](https://github.com/mjl1117/tcs-mining) is the companion workflow:
> it downloads RefSeq genomes, scans them for Pfam TCS domains with HMMER,
> clusters the kinases and regulators, scores chimera candidates, and emits
> `parts.tsv` in this schema along with a `tcschimera_config.yaml` that names the
> chassis and donors it picked. Together the two are genomes in, orderable
> primers out:
>
> ```bash
> snakemake --use-conda -j 8                      # in tcs-mining
> tcschimera design --parts results/tcschimera/parts.tsv \
>                   --config results/tcschimera/tcschimera_config.yaml \
>                   --out designs/
> ```
>
> Parts it emits carry `hamp_source=` in the `notes` column, recording whether
> each HAMP coordinate came from a Pfam domain table or from UniProt, and by
> which route. When a junction call here disagrees with one made elsewhere, that
> is the first thing to check.

## Option B — one line for a "See also" or "Related" section

> [tcs-mining](https://github.com/mjl1117/tcs-mining) — the genome-mining
> workflow that produces parts tables for this package: RefSeq genomes in,
> `parts.tsv` and a run config out.

## Option C — one line near the top, if the README has a "what this is not" note

> This package does not mine genomes; it starts from a parts table. For the
> mining half, see [tcs-mining](https://github.com/mjl1117/tcs-mining).

---

## The second hand-off, worth mentioning wherever `--domtbl` is documented

The `junctions`, `candidates`, `screen` and `check` subcommands take an HK FASTA
and an `hmmsearch --domtblout` table directly, with no parts table in between.
`tcs-mining` produces exactly those two files, so this path needs no conversion
at all:

```bash
tcschimera candidates --seqs   results/representatives/hk_reps.faa \
                      --domtbl results/domains/hk_reps_domtbl.txt
```

Suggested wording:

> `--domtbl` expects an `hmmsearch --domtblout` table over the same sequences.
> [tcs-mining](https://github.com/mjl1117/tcs-mining) writes one at
> `results/domains/hk_reps_domtbl.txt` beside the kinase FASTA its
> `--seqs` counterpart comes from.

---

## One correction to make if Option A is used

The schema document calls the promoter column `cognate_promoter`, and the
minimal example at the bottom of `docs/parts_schema.md` uses that name. The
canonical field on `tcschimera.parts.Part` is `output_promoter`;
`cognate_promoter` is one of its aliases in `ALIASES`, so both load correctly and
nothing is broken. But a generated table written against the documented name and
then round-tripped through `write_parts` comes back out under the canonical one,
which is a confusing diff for anyone comparing the two. Worth saying in the
schema table that `output_promoter` is the canonical name.
