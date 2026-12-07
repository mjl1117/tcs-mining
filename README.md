# tcs-mining

A Snakemake workflow that mines bacterial genomes for two-component systems
(sensor histidine kinases and their response regulators), ranks candidate
chimeras, and hands the result to
[tcschimera](https://github.com/mjl1117/tcschimera) as an orderable build.

The question it exists to answer: given a set of genomes, which HK/HK pairs
could plausibly be joined at the HAMP junction to build a sensor with a new
input and a known output, and which regulators could donate a DNA-binding
domain to redirect the output? It produces a ranked shortlist for inspection,
not a set of constructs to order — but it now ends in a file the design tool
reads directly, so the path from a genome accession to a primer order is
unbroken.

## Pipeline

![Rule graph](docs/img/rulegraph.png)

26 rules. Regenerate after any change to the workflow:

```bash
snakemake --rulegraph | dot -Tpng -Gdpi=140 -o docs/img/rulegraph.png
```

Reading it top to bottom: a TCS-specific profile database is cut out of Pfam-A,
genomes are downloaded from NCBI and scanned with HMMER, proteins are split into
HK and RR sets, clustered with MMseqs2 to one representative per cluster, then
taken down three independent branches — phylogeny (MAFFT + FastTree, **one tree
per family**), all-vs-all homology (MMseqs2), and the chimera-scoring branch.
All of it converges on `tcschimera_parts`, the rule at the bottom.

## The hand-off

This repository stops at ranked candidates. `tcschimera` starts from a parts
table and ends at oligos. The two meet at that table:

```bash
snakemake --use-conda -j 8                     # genomes -> candidates -> parts

tcschimera design --parts  results/tcschimera/parts.tsv \
                  --config results/tcschimera/tcschimera_config.yaml \
                  --out    results/tcschimera/designs
```

Three files come out of `results/tcschimera/`:

| File | What it is |
| --- | --- |
| `parts.tsv` | one row per protein in tcschimera's schema, with HAMP coordinates |
| `tcschimera_config.yaml` | which part is the chassis, which may donate, which pairs form a phosphorelay |
| `promoter_recommendations.tsv` | characterized output promoters per regulator |

The config is not a nicety. tcschimera's default chassis is `NarX`/`NarL`, and
no part in a mined table is called `NarX`, so without it `design` stops at
`chassis part 'NarX' not present in the parts table`.

**This was checked, not assumed.** Run against the 199-genome results: 140 parts
(127 kinases, 13 regulators) loaded with zero schema errors, and
`tcschimera design` produced 38 designs, 40 linear expression templates, 110
oligos and 93 PCR reactions. The oligos carry real annealing tails and the
design ids round-trip, e.g.
`WP014216879_wt__WP012935851REC-WP023275834DBD_126`.

There is a second, narrower hand-off that needs no parts table. The sensor-swap
screening subcommands take an HK FASTA and a domtblout directly, and this
workflow produces both:

```bash
tcschimera candidates --seqs   results/representatives/hk_reps.faa \
                      --domtbl results/domains/hk_reps_domtbl.txt
```

tcschimera is **not** a dependency of this workflow. Nothing here imports it.
The hand-off is a file, which is the point: the parts table is readable and
checkable with `tcschimera validate` whether or not either tool is installed.

## Requirements

```bash
snakemake --use-conda -j 8
```

That is the whole list. Every rule declares a conda environment
(`workflow/envs/`), so HMMER 3.4, MMseqs2, MAFFT, FastTree, DIAMOND and the
Python stack are provisioned for you. The reference data — a Pfam-A release,
UniProt Swiss-Prot, and the genomes themselves — have rules that fetch them.

Without `--use-conda` you need those tools on `PATH` yourself, including a
working `python` with pandas and biopython. The rules call `python`, not
`python3`; if yours is a `pyenv` shim pointing at nothing, every analysis rule
fails with a bare exit 1.

Four stages cannot be provisioned and are off by default, because the software
is not redistributable or not installable from conda: ESMFold folding and
eggNOG-mapper (expect a conda env named `esmfold-env`), RFDiffusion (a local
checkout and weights), and AlphaFold3 (a local installation). See `stages:` in
`config/config.yaml`.

## Running it

```bash
snakemake --use-conda -j 8
```

Out of the box that runs `config/genomes_demo.txt` — six complete reference
genomes, ~19,000 proteins. Measured on an M-series Mac, 14 logical cores:
17 s to cut the Pfam subset, ~90 s for the six domain scans, 47 s for
everything downstream. 158 kinases and 190 regulators found, 149 and 114
clusters, both trees built, 70 cognate HK/RR gene pairs, 6 HAMP swap pairs.

For the real thing, point `genomes:` at `config/genomes_curated_200.txt` and
expect hours plus ~1.6 GB of genomes.

### Bring your own genomes

`genomes:` in `config/config.yaml` names a text file of NCBI assembly full ids,
one per line:

```
GCF_000005845.2_ASM584v2       # Escherichia coli K-12 MG1655
GCF_000009045.1_ASM904v1       # Bacillus subtilis 168
```

A full id is the accession and the assembly name joined by an underscore, as
NCBI's own directory names give them. The FTP location is derived arithmetically
from the id, so adding a genome costs nothing but a line — no 250 MB metadata
download, and no code change. (Checked against `assembly_summary.txt` for the
200-genome set: the derived path matched the recorded one for all 199 of them
the summary still lists.)

### Sizing `-j`

`-j` matters more than per-rule threads. `hmmsearch` does not scale with
`--cpu` on a large profile database — 291 s at `--cpu 2` against 294 s at
`--cpu 8`, a 0.99x speedup, with user time pinned near 465 s in both arms,
because the bottleneck is streaming and parsing the database rather than
per-model work. Throughput comes from running more jobs at once. The full
199-genome scan took 3 h 04 m at `-j 14` against all of Pfam-A.

## Outputs

| Path | What it is |
| --- | --- |
| `results/domains/{genome}.tbl` | HMMER per-genome domain hits |
| `results/clusters/{hk,rr}_clusters/clusters.tsv` | MMseqs2 cluster assignments |
| `results/representatives/{hk,rr}_reps.faa` | one sequence per cluster |
| `results/phylogeny/{hk,rr}_tree.treefile` | FastTree ML tree, one per family |
| `results/homology/*.m8` | all-vs-all MMseqs2, within and across types |
| `results/operons/{genome}.tsv` | adjacent HK/RR gene pairs |
| `results/chimera_targets/chimera_candidates.tsv` | scored regulator DBD-swap candidates |
| `results/chimera_targets/hamp_swap_candidates.tsv` | HAMP-centric sensor-swap pairs |
| `results/deepcoil/hamp_register_predictions.tsv` | HAMP heptad register analysis |
| **`results/tcschimera/parts.tsv`** | **the hand-off to tcschimera** |

## Things worth knowing before trusting a result

**HK and RR are treed separately, on purpose.** They share no alignable core —
kinases carry HAMP / HisKA / HATPase_c, regulators carry REC / Trans_reg_C — so
a joint alignment is not a compromise, it is nonsense. The one this replaced was
6,455 x 50,048 at 98.93% gaps: 93x wider than the median sequence in it, at
1.07% occupancy. FastTree needed roughly 8.7 h to infer a tree from that, and
the tree meant nothing regardless of how long it ran. If you see a rule or
script that merges them, it is a regression.

**The ProstT5 crossover score ranks positions within a pair; it does not say a
pair is worth building.** Pair-level AUC against shuffled pairs is 0.672
[0.589, 0.751], overlapping the raw-match baseline's 0.643 [0.554, 0.726] on
50 pairs — overlapping CIs, so no demonstrated improvement. The excess is also
largest in the flanks (+0.091 beyond ±10 against +0.052 within ±3), so it points
away from the published NarX Asn218|Met219-equivalent boundary that offset 0
represents. Treat it as a shortlist for inspection. It is off by default.

**Junction calls carry flags, and most of them are flagged.** On the 199-genome
representative set tcschimera called 2,868 junctions out of 4,152 kinases and
flagged 2,639 of them. A flag is the mapper saying it is unsure, and on
benchmark those flags separated wrong calls from right ones almost perfectly.
Inspect flagged parents by hand; do not filter them out silently, and do not
read the unflagged minority as a ranking.

**The regulator family call is a Swiss-Prot best hit, and it over-reaches.** A
best hit against NarL annotates a single-domain receiver as readily as a
two-domain regulator. Regulators as short as 108 aa were called `NarL_FixJ` in
the 199-genome run, and two of them (122 aa and 135 aa) reached the DBD-donor
list — proteins with no DNA-binding domain to donate at all. The hand-off
therefore applies a length gate (`handoff_min_rr_length`, default 180 aa).

**Designs disappear silently, and the length gate is not why.** tcschimera maps
each crossover column through the chassis family's alignment, and when the
column lands in a gap the chimera comes back empty and the design is dropped
with no error. Of 49 enumerated designs (12 donors x 4 columns, plus the wild
type), 37 survived before the length gate and 38 after. The gate removed all
three under-length regulators but recovered exactly one design: the other 11
drops are alignment gaps caused by sequence divergence between a mined donor and
the family reference, which no filter on this side can fix. **Count your
designs against donors x columns + 1 and investigate the difference** — the
per-column detail is in `crossover_map.csv`, where these appear as
`column-in-gap`.

**Relay-swap mode had nothing to build on this dataset, and the config says
so.** Completing a phosphorelay needs the donor kinase's own adjacent regulator
to be a two-domain regulator of the chassis family. All 29 adjacent regulators
of kinase donors in the 199-genome run were bare receivers (~100–150 aa) or
hybrid kinases (~900 aa); none qualified. The emitted
`tcschimera_config.yaml` writes `relay_pairs: []` with the rejection reason for
each, rather than proposing pairs that silently produce only the wild type.

**Output promoters are names, not sequences.** `recommended_promoters` comes
from the literature. The parts table's `output_promoter` column is left blank
unless you pass a chassis definition that actually defines those promoters,
because tcschimera resolves that column against its chassis and raises on a name
it does not know. The names are kept in
`results/tcschimera/promoter_recommendations.tsv` and in each part's `notes`.

**The demo set is a demo.** Six genomes is far too few to say anything about how
conserved a HAMP junction is across bacteria. Cluster sizes and phase-coherence
numbers from a run that small are not comparable with the ones quoted here.

`PIPELINE_DOCS.md` has the per-stage detail and the bug record, including why
several stages were removed.

## Related

- [tcschimera](https://github.com/mjl1117/tcschimera) — the design half: parts
  table in, chimeric constructs, SOEing/Gibson primers and an assembly plan out.
- `docs/tcschimera-crosslink.md` — proposed wording for the link back, for
  whoever maintains that README.

## License

MIT. See `LICENSE`.
