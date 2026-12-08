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

28 rules plus `all`. Regenerate after any change to the workflow:

```bash
snakemake --rulegraph | dot -Tpng -Gdpi=140 -o docs/img/rulegraph.png
```

Reading it top to bottom: a TCS-specific profile database is cut out of Pfam-A,
genomes are downloaded from NCBI and scanned with HMMER, proteins are split into
HK and RR sets, clustered with MMseqs2 to one representative per cluster, then
taken down three independent branches — phylogeny (**one tree per family, built
from the conserved catalytic core**, not from full-length proteins), all-vs-all
homology (MMseqs2), and the chimera-scoring branch. All of it converges on
`tcschimera_parts`, the rule at the bottom.

`reps_domtbl` is the rule the right-hand side hangs off: a `--domtblout` search
over each family's cluster representatives, giving per-domain residue ranges
rather than a presence call. Three things need coordinates — the phylogenetic
core, the HAMP junction, and the hand-off's HAMP columns — and all three read it.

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

Plus Snakemake itself (≥8) and a conda or mamba install for it to provision
with. Every rule that invokes a tool declares a conda environment
(`workflow/envs/`), so HMMER 3.4, MMseqs2, MAFFT, FastTree, DIAMOND and the
Python stack are provisioned for you; the three that declare none run nothing
but `cat` or aggregate other rules' outputs. The reference data — a Pfam-A
release, UniProt Swiss-Prot, and the genomes themselves — have rules that fetch
them, and those rules are wired into the DAG, so a clean checkout pulls what it
needs on the first run instead of stopping at a missing input.

Checked from a clean `git clone` on an M-series Mac, 14 logical cores, nothing
cached — no conda envs, no reference data, no genomes. `snakemake --use-conda
-j 8` ran all 54 jobs to `results/tcschimera/parts.tsv` with no intervention
(Snakemake 9.17.1). Where the 2 h 30 m went:

| | |
| --- | --- |
| envs solved + built (485 MB), 6 genomes (41 MB), Swiss-Prot (275 MB), DIAMOND db | 68 s |
| `pfam_download` — 628 MB compressed, 3.4 GB on disk | **2 h 27 m** |
| everything else: Pfam subset, 6 domain scans, clustering, both trees, all-vs-all homology, chimera scoring, hand-off | 63 s |

So the first run is a download, not a computation, and effectively all of it is
one file. EBI served it at ~35 KB/s here; at a more typical rate the same run is
well under half an hour. The `curl` in that rule hit three mid-transfer TLS
resets and recovered from all three on its own — that is what the
`--retry 8 --retry-all-errors` is for, and it is the reason the stage is a rule
rather than a line in these instructions.

Budget ~4.2 GB for a first run. The Pfam release is the only large item and it
is fetched once, so a second run — or any run with `data/pfam/` already
populated — reaches the hand-off table in about a minute.

Without `--use-conda` you need those tools on `PATH` yourself, including a
working `python` with pandas and biopython. The rules call `python`, not
`python3`; if yours is a `pyenv` shim pointing at nothing, every analysis rule
fails with a bare exit 1.

Two stages cannot be provisioned and are off by default for that reason alone —
the software is not on a public conda channel, not that the stage is unfinished:
**linker design** (the Remodel backend needs PyRosetta, which needs a licensed
channel; the RFDiffusion backend needs a local checkout plus weights) and
**AF3 screening** (a local AlphaFold3 installation).
Name your own env in `config.yaml` as `pyrosetta_env` if you have one. Everything
else, ESMFold and ProstT5 included, comes out of `workflow/envs/` — those two
download model weights from HuggingFace on first use and want a GPU. See
`stages:` in `config/config.yaml` for what each one costs.

## Running it

```bash
snakemake --use-conda -j 8
```

Out of the box that runs `config/genomes_demo.txt` — six complete reference
genomes, ~19,000 proteins. Measured on an M-series Mac, 14 logical cores:
17 s to cut the Pfam subset, ~90 s for the six domain scans, under a minute for
everything downstream. 158 kinases and 190 regulators found, 149 and 114
clusters, both trees built, 70 cognate HK/RR gene pairs, 6 HAMP swap pairs.
It ends in 10 parts (7 kinases, 3 regulators) with HAMP coordinates for all 7
from the Pfam domtbl, 2 DBD donors, and a `NarL_FixJ` chassis pair — every one
of those figures reproduced exactly on the clean-clone run above.

The phylogeny on that set: all 149 kinase representatives kept a HisKA +
HATPase_c core (median 176 aa) and aligned to 428 columns, trimmed to 177 at
89.5% occupancy; 113 of 114 regulators kept a receiver core (median 111 aa,
one dropped below the 50 aa floor) and trimmed to 110 columns at 97.0%. Both
trees in seconds. Those occupancy figures are the number to watch — see the
first caveat below for what they look like when the stage is wrong.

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
| `results/domains/{hk,rr}_reps_domtbl.txt` | per-domain residue ranges on the representatives |
| `results/alignment/{hk,rr}_core_trimmed.faa` | the catalytic core each tree is built from |
| `results/phylogeny/{hk,rr}_tree.treefile` | FastTree ML tree, one per family |
| `results/homology/*.m8` | all-vs-all MMseqs2, within and across types |
| `results/operons/{genome}.tsv` | adjacent HK/RR gene pairs |
| `results/chimera_targets/chimera_candidates.tsv` | scored regulator DBD-swap candidates |
| `results/chimera_targets/hamp_swap_candidates.tsv` | HAMP-centric sensor-swap pairs |
| `results/chimera_targets/hamp_swap_parts.tsv` | the same, flattened per protein, for the structural branch |
| `results/esmfold_parts/esm_manifest.tsv` | ESMFold models of the mined sensor-swap proteins |
| `results/deepcoil/hamp_register_predictions.tsv` | HAMP heptad register analysis |
| **`results/tcschimera/parts.tsv`** | **the hand-off to tcschimera** |

## Things worth knowing before trusting a result

**The trees are of catalytic cores, not of proteins, and that is not a
shortcut.** Two things had to be fixed here, one layer apart, and both produced
a tree that looked fine and meant nothing.

HK and RR are treed separately. They share no alignable core — kinases carry
HAMP / HisKA / HATPase_c, regulators carry REC / Trans_reg_C — so a joint
alignment is not a compromise, it is nonsense. The one this replaced was
6,455 x 50,048 at 98.93% gaps, 93x wider than the median sequence in it, and
FastTree needed roughly 8.7 h on it. If you see a rule or script that merges
them, it is a regression.

Splitting by family was necessary and not sufficient. Full-length HK still gave
4,152 x 38,274 at 98.29% gaps — **14.8x wider than its own longest sequence**,
which is the diagnostic: an alignment wider than its longest member means the
sequences were stacked in non-overlapping column ranges, not aligned. The
remaining divergence is *within* each family, because two kinases share only
their catalytic core and their sensor domains are unrelated by design. That
variability is the biology this workflow mines; it is not phylogenetic signal.

So each family's core is excised before alignment — HisKA + HATPase_c for HK,
Response_reg for RR, from `--domtblout` sequence coordinates — and sparse
insertion columns are trimmed. On the 200-genome set that is 4,090 x 165 at 86%
occupancy in 44 s, against ~3.5 h for the full-length split version, with no
sequence lost to trimming. `hk_core_domains` / `rr_core_domains` /
`alignment_min_occupancy` in `config.yaml` change the marker set. **If a run
reports low single-digit occupancy, the tree is not weak, it is meaningless** —
`extract_core_domains` and `trim_alignment` both print the figures.

**Structures come from folding the mined protein, not from its best hit.** The
structural branch used to reach AlphaFold DB through each protein's DIAMOND
Swiss-Prot best hit. A best hit is a homolog: 32–65% identity over these
candidates, with lengths differing by up to +287 residues. Domain coordinates
are measured on the *mined* sequence, so indexing them into a homolog's model
mixes two numbering systems — sometimes loudly (`Pose::residue(seqpos) out of
range`), otherwise by placing the junction at the wrong residue. ESMFold folds
the mined sequence, so residue *i* of the model is residue *i* of the domtbl.
It is the less accurate predictor, and poor over membrane helices in
particular; correct numbering matters more here than model quality. The AF2
download rules remain for the RR DBD-swap branch, which indexes nothing into
them.

**A Remodel blueprint has two rules, and breaking either looks like a
coordinate bug.** The linker-design stage builds all three length classes — one
heptad short, unchanged, one heptad long — but getting there cost three rounds
of checking coordinates that were already correct, because Remodel reports both
of these as `Pose::residue(seqpos) out of range` rather than as a complaint
about the blueprint:

1. The blueprint must carry a line for **every** residue of the input pose.
   Deletion by omission is invalid.
2. An inserted residue (`0 x H`) must not sit next to a fixed (`.`) one; it has
   to be interior to the rebuilt segment. Measured at +7 residues on one
   candidate, blueprint 471 lines in every arm: inserting at the C-end against
   the fixed residue at `hamp_start` failed, inserting at the midpoint worked,
   and inserting at the midpoint as a loop rather than a helix also worked. The
   secondary-structure letter is not what matters; adjacency is.

Related, and the reason the "unchanged length" design was failing at all: the
linker is the residues **strictly between** the anchors, `hamp_start -
sensor_end - 1`. With the off-by-one, a design that should have reused every
existing position instead had to insert one, and that insertion landed against a
fixed residue. `tests/test_domtbl_offsets.py` pins the arithmetic.

The stage is off by default because neither backend can be provisioned, not
because it does not work. Scores from a `quick_and_dirty` run are not
comparable across length classes — seven residues built de novo without real
relaxation score worse by construction — so size the backbone energies from a
full-sampling run, not from a smoke test.

**Three stages used to exit 0 while producing nothing. Assume there is a
fourth.** Each was silent, plausible and uniformly wrong: a pinned AlphaFold DB
file version (`model_v4`, long retired, so every request 404'd — and a 404 was
reported as "not in AF2 DB", a claim about the database the code never checked);
a `--domtblout` parser reading the domain name from the target-length column, so
`domain == "HAMP"` never matched and every candidate was skipped; and a filter
for `HK_sensor_swap` applied to the one table that contains none of them. In all
three the components worked and the wiring was stale, which is why none of them
raised. `tests/test_domtbl_offsets.py` pins the column offsets. When a stage
reports success, check that its output has rows in it.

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
