# tcs-mining

A Snakemake workflow that mines bacterial genomes for two-component systems
(sensor histidine kinases and their response regulators), ranks candidate
chimeras, and writes a parts table that
[tcschimera](https://github.com/mjl1117/tcs-cloning) reads directly.

Given a set of genomes, it identifies HK/HK pairs that could be joined at the
HAMP junction to produce a sensor with a new input and a known output, and
response regulators that could donate a DNA-binding domain to redirect the
output. The result is a ranked shortlist. Every candidate requires inspection
before synthesis, and the caveats below describe what to inspect.

## Pipeline

![Rule graph](docs/img/rulegraph.png)

28 rules plus `all`. Regenerate after any change to the workflow:

```bash
snakemake --rulegraph | dot -Tpng -Gdpi=140 -o docs/img/rulegraph.png
```

Reading it top to bottom: a TCS-specific profile database is cut out of Pfam-A,
genomes are downloaded from NCBI and scanned with HMMER, proteins are split into
HK and RR sets and clustered with MMseqs2 to one representative per cluster.
Three independent branches follow — phylogeny (one tree per family, built from
the conserved catalytic core), all-vs-all homology (MMseqs2), and chimera
scoring. All three converge on `tcschimera_parts`, the rule at the bottom.

The right-hand side hangs off `reps_domtbl`, a `--domtblout` search over each
family's cluster representatives that yields per-domain residue ranges. Three
things need those coordinates: the phylogenetic core, the HAMP junction, and the
parts table's HAMP columns.

## Parts table for tcschimera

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

The config is required. tcschimera's default chassis is `NarX`/`NarL`, and no
part in a mined table is called `NarX`, so without the emitted config `design`
stops at `chassis part 'NarX' not present in the parts table`.

The hand-off has been run end to end. Against the 199-genome results, 140 parts
(127 kinases, 13 regulators) loaded with zero schema errors, and `tcschimera
design` produced 38 designs, 40 linear expression templates, 110 oligos and 93
PCR reactions. The oligos carry real annealing tails and the design ids
round-trip, for example
`WP014216879_wt__WP012935851REC-WP023275834DBD_126`.

A second, narrower hand-off needs no parts table. The sensor-swap screening
subcommands take an HK FASTA and a domtblout, and this workflow produces both:

```bash
tcschimera candidates --seqs   results/representatives/hk_reps.faa \
                      --domtbl results/domains/hk_reps_domtbl.txt
```

tcschimera is not a dependency of this workflow; nothing here imports it. The
two tools communicate through the parts table, which `tcschimera validate` can
check independently of either installation.

## Requirements

```bash
snakemake --use-conda -j 8
```

Snakemake itself (≥8) and a conda or mamba install for it to provision with.
Every rule that invokes a tool declares a conda environment
(`workflow/envs/`), so HMMER 3.4, MMseqs2, MAFFT, FastTree, DIAMOND and the
Python stack are provisioned automatically; the three rules that declare no
environment run only `cat` or aggregate other rules' outputs. The reference
data — a Pfam-A release, UniProt Swiss-Prot, and the genomes — each have a
fetching rule wired into the DAG, so a clean checkout downloads what it needs on
the first run.

Measured from a clean `git clone` on an M-series Mac, 14 logical cores, with no
conda envs, reference data or genomes cached. `snakemake --use-conda -j 8` ran
all 54 jobs to `results/tcschimera/parts.tsv` without intervention (Snakemake
9.17.1). Where the 2 h 30 m went:

| | |
| --- | --- |
| envs solved + built (485 MB), 6 genomes (41 MB), Swiss-Prot (275 MB), DIAMOND db | 68 s |
| `pfam_download` — 628 MB compressed, 3.4 GB on disk | **2 h 27 m** |
| everything else: Pfam subset, 6 domain scans, clustering, both trees, all-vs-all homology, chimera scoring, hand-off | 63 s |

Almost all of the first run's wall time was a single download. EBI served that
file at ~35 KB/s during this run; at a more typical rate the same run completes
in well under half an hour. The `curl` in that rule hit three mid-transfer TLS
resets and recovered from all three, which is what its
`--retry 8 --retry-all-errors` provides.

Budget ~4.2 GB for a first run. The Pfam release is the only large item and is
fetched once, so a second run — or any run with `data/pfam/` already populated —
reaches the parts table in about a minute.

Without `--use-conda`, those tools must be on `PATH`, including a `python` with
pandas and biopython. The rules call `python` rather than `python3`; a `pyenv`
shim pointing at nothing makes every analysis rule fail with a bare exit 1.

Two stages are off by default because their software cannot be provisioned from
a public conda channel: **linker design** (the Remodel backend needs PyRosetta,
which needs a licensed channel; the RFDiffusion backend needs a local checkout
plus weights) and **AF3 screening** (a local AlphaFold3 installation). Name your
own environment in `config.yaml` as `pyrosetta_env` if you have one. Everything
else, including ESMFold and ProstT5, comes out of `workflow/envs/`; those two
download model weights from HuggingFace on first use and want a GPU. See
`stages:` in `config/config.yaml` for what each one costs.

## Running it

```bash
snakemake --use-conda -j 8
```

The default is `config/genomes_demo.txt` — six complete reference genomes,
~19,000 proteins. Measured on an M-series Mac, 14 logical cores: 17 s to cut the
Pfam subset, ~90 s for the six domain scans, under a minute for everything
downstream. It finds 158 kinases and 190 regulators, 149 and 114 clusters,
builds both trees, and reports 70 cognate HK/RR gene pairs and 6 HAMP swap
pairs. It ends in 10 parts (7 kinases, 3 regulators) with HAMP coordinates for
all 7 from the Pfam domtbl, 2 DBD donors, and a `NarL_FixJ` chassis pair. Every
one of those figures reproduced exactly on the clean-clone run above.

The phylogeny on that set: all 149 kinase representatives kept a HisKA +
HATPase_c core (median 176 aa) and aligned to 428 columns, trimmed to 177 at
89.5% occupancy; 113 of 114 regulators kept a receiver core (median 111 aa, one
dropped below the 50 aa floor) and trimmed to 110 columns at 97.0%. Both trees
built in seconds. Occupancy is the figure to check — see
[Trees are built from catalytic cores](#trees-are-built-from-catalytic-cores).

For a full run, point `genomes:` at `config/genomes_curated_200.txt` and expect
hours plus ~1.6 GB of genomes.

### Bring your own genomes

`genomes:` in `config/config.yaml` names a text file of NCBI assembly full ids,
one per line:

```
GCF_000005845.2_ASM584v2       # Escherichia coli K-12 MG1655
GCF_000009045.1_ASM904v1       # Bacillus subtilis 168
```

A full id is the accession and the assembly name joined by an underscore, as
NCBI's own directory names give them. The FTP location is derived
arithmetically from the id, so adding a genome costs one line, with no metadata
download and no code change. Checked against `assembly_summary.txt` for the
200-genome set: the derived path matched the recorded one for all 199 that the
summary still lists.

### Sizing `-j`

`-j` matters more than per-rule threads. `hmmsearch` does not scale with `--cpu`
on a large profile database: 291 s at `--cpu 2` against 294 s at `--cpu 8`, a
0.99x speedup, with user time pinned near 465 s in both arms. The bottleneck is
streaming and parsing the database rather than per-model work, so throughput
comes from running more jobs at once. The full 199-genome scan took 3 h 04 m at
`-j 14` against all of Pfam-A.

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

## Limitations and known failure modes

### Trees are built from catalytic cores

HK and RR are treed separately. They share no alignable core — kinases carry
HAMP / HisKA / HATPase_c, regulators carry REC / Trans_reg_C. A joint alignment
of both families produced 6,455 x 50,048 columns at 98.93% gaps, 93x wider than
the median sequence in it, and FastTree required roughly 8.7 h on it. A rule or
script that merges the two families is a regression.

Splitting by family was not sufficient on its own. Full-length HK still gave
4,152 x 38,274 at 98.29% gaps, 14.8x wider than its own longest sequence. An
alignment wider than its longest member indicates that sequences were stacked in
non-overlapping column ranges rather than aligned. The residual divergence is
within each family: two kinases share only their catalytic core, and their
sensor domains are unrelated by design. That variability is the biology this
workflow mines, and it carries no phylogenetic signal.

Each family's core is therefore excised before alignment — HisKA + HATPase_c for
HK, Response_reg for RR, from `--domtblout` sequence coordinates — and sparse
insertion columns are trimmed. On the 200-genome set this gives 4,090 x 165 at
86% occupancy in 44 s, against ~3.5 h for the full-length split version, with no
sequence lost to trimming. `hk_core_domains`, `rr_core_domains` and
`alignment_min_occupancy` in `config.yaml` change the marker set. Occupancy in
the low single digits indicates the alignment failed and the resulting tree
carries no information; `extract_core_domains` and `trim_alignment` both print
the figures.

### Structure prediction uses the mined sequence

The structural branch previously reached AlphaFold DB through each protein's
DIAMOND Swiss-Prot best hit. Those hits are homologs: 32–65% identity over these
candidates, with lengths differing by up to +287 residues. Domain coordinates
are measured on the mined sequence, so indexing them into a homolog's model
mixes two numbering systems. That surfaced either as
`Pose::residue(seqpos) out of range` or as a junction silently placed at the
wrong residue.

ESMFold folds the mined sequence, so residue *i* of the model is residue *i* of
the domtbl. ESMFold is the less accurate predictor and is poor over membrane
helices in particular; correct numbering was the limiting factor for this
branch. The AF2 download rules remain in place for the RR DBD-swap branch, which
indexes no coordinates into them.

### Remodel blueprint constraints

The linker-design stage builds all three length classes — one heptad short,
unchanged, one heptad long. Two blueprint constraints govern this, and Remodel
reports a violation of either as `Pose::residue(seqpos) out of range`:

1. The blueprint must carry a line for every residue of the input pose.
   Deletion by omitting a trailing or boundary-adjacent run is invalid; the run
   omitted has to be interior to the rebuilt segment.
2. An inserted residue (`0 x H`) must not sit adjacent to a fixed (`.`) one.
   Measured at +7 residues on one candidate, with a 471-line blueprint in every
   arm: inserting at the C-terminal end against the fixed residue at
   `hamp_start` failed, inserting at the midpoint succeeded, and inserting at
   the midpoint as a loop also succeeded. Adjacency determines the outcome and
   the secondary-structure letter does not.

The linker is the residues strictly between the anchors,
`hamp_start - sensor_end - 1`. An earlier off-by-one here made a design that
should have reused every existing position insert one instead, and that
insertion landed adjacent to a fixed residue, which is why the unchanged-length
arm was failing. `tests/test_domtbl_offsets.py` pins the arithmetic and
`tests/test_remodel_blueprint.py` pins both constraints.

The stage is off by default because neither backend can be provisioned
automatically. Scores from a `quick_and_dirty` run are not comparable across
length classes, since seven residues built de novo without real relaxation score
worse by construction. Size backbone energies from a full-sampling run.

### Stages that exited 0 without producing output

Three stages have reported success while producing no rows. Each failure was
silent and uniform:

- A pinned AlphaFold DB file version (`model_v4`, since retired), so every
  request returned 404. The 404 was reported as "not in AF2 DB", which is a
  claim about the database that the code never tested.
- A `--domtblout` parser reading the domain name from the target-length column,
  so `domain == "HAMP"` never matched and every candidate was skipped.
- A filter for `HK_sensor_swap` applied to the one table that contains none.

In each case the components worked and the wiring was stale, which is why none
raised an exception. `tests/test_domtbl_offsets.py` pins the column offsets.
Check that a stage's output has rows in it before treating its exit status as
success.

### ProstT5 crossover scores

The score ranks candidate positions within a pair. It does not indicate whether
a pair is worth building. Pair-level AUC against shuffled pairs is 0.672
[0.589, 0.751], against the raw-match baseline's 0.643 [0.554, 0.726] on 50
pairs; the confidence intervals overlap, so no improvement is demonstrated. The
excess is largest in the flanks (+0.091 beyond ±10 against +0.052 within ±3),
away from the published NarX Asn218|Met219-equivalent boundary that offset 0
represents. Treat the output as a shortlist for inspection. The stage is off by
default.

### Junction call flags

On the 199-genome representative set, tcschimera called 2,868 junctions across
4,152 kinases and flagged 2,639 of them. A flag records that the mapper was
unsure, and on its own benchmark the flags separated incorrect calls from
correct ones almost perfectly. Inspect flagged parents individually rather than
filtering them out, and read the unflagged minority as unflagged rather than as
ranked.

### Regulator family assignment

The family call is a Swiss-Prot best hit, which annotates a single-domain
receiver as readily as a two-domain regulator. Regulators as short as 108 aa
were called `NarL_FixJ` in the 199-genome run, and two of them (122 aa and
135 aa) reached the DBD-donor list with no DNA-binding domain to donate. The
parts table therefore applies a length gate, `handoff_min_rr_length`, default
180 aa.

### Designs dropped during enumeration

tcschimera maps each crossover column through the chassis family's alignment.
When the column lands in a gap, the chimera comes back empty and the design is
dropped with no error. Of 49 enumerated designs (12 donors x 4 columns, plus the
wild type), 37 survived before the length gate and 38 after. The gate removed
all three under-length regulators and recovered one design; the remaining 11
drops are alignment gaps caused by sequence divergence between a mined donor and
the family reference, which no filter in this workflow can correct. Compare the
design count against donors x columns + 1 and investigate the difference.
Per-column detail is in `crossover_map.csv`, where these appear as
`column-in-gap`.

### Relay-swap mode on this dataset

Completing a phosphorelay requires the donor kinase's own adjacent regulator to
be a two-domain regulator of the chassis family. All 29 adjacent regulators of
kinase donors in the 199-genome run were bare receivers (~100–150 aa) or hybrid
kinases (~900 aa), and none qualified. The emitted `tcschimera_config.yaml`
writes `relay_pairs: []` with the rejection reason for each.

### Output promoters are names

`recommended_promoters` comes from the literature and contains promoter names.
The parts table's `output_promoter` column is left blank unless a chassis
definition that defines those promoters is supplied, because tcschimera resolves
that column against its chassis and raises on a name it does not know. The names
are kept in `results/tcschimera/promoter_recommendations.tsv` and in each part's
`notes`.

### Demo genome set

Six genomes is too few to characterize how conserved a HAMP junction is across
bacteria. Cluster sizes and phase-coherence figures from the demo set are not
comparable with the 199-genome figures quoted above.

`PIPELINE_DOCS.md` has the per-stage detail and the bug record, including why
several stages were removed.

## Related

- [tcschimera](https://github.com/mjl1117/tcs-cloning), the package in the
  `tcs-cloning` repository — the design half: parts table in, chimeric
  constructs, SOEing/Gibson primers and an assembly plan out.
- `docs/tcschimera-crosslink.md` — proposed wording for the link back, for
  whoever maintains that README.

## License

MIT. See `LICENSE`.
