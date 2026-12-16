# Tutorial

This tutorial runs AlleleFlux end to end on a small synthetic dataset that ships with the repository. It takes a couple of minutes on a normal desktop computer; no cluster or GPU is needed. The usual path is: get the data, run the longitudinal example from its ready-made profiles, then open the result tables. A single-timepoint example and a run from BAM files follow; background on the data is in [Details](#details).

## 1. Get the example data

Install AlleleFlux (see [Installation](../getting_started/installation.md)) and activate it:

```bash
conda activate alleleflux
```

Clone the repository and go to the example folder:

```bash
git clone https://github.com/MoellerLabPU/AlleleFlux.git
cd AlleleFlux/docs/source/examples/example_data_longitudinal
```

The example has 2 MAGs (metagenome-assembled genomes), `MAG_001` and `MAG_002`, and 4 control and 4 treatment subjects, each sampled at `pre` and `post`. All paths in its configs are relative to this folder.

## 2. Run the longitudinal example

This run starts from ready-made profiles (per-position allele counts), so the profiling step is skipped. The profiles carry a built-in treatment effect, so the tests have something to find.

Preview the jobs without running anything:

```bash
alleleflux run --config config_generated_longitudinal.yml --dry-run --threads 4
```

Snakemake lists the jobs it would run and writes no output files.

Run it:

```bash
alleleflux run --config config_generated_longitudinal.yml --threads 4
```

The results land in `output/longitudinal/`.

## 3. Look at the results

```bash
OUT=output/longitudinal

# Which MAGs were tested: both MAGs pass, with 4 replicates per group
column -t -s $'\t' $OUT/eligibility_table_pre_post-treatment_control.tsv

# Allele frequency changes for MAG_001 (a Parquet file)
python -c "import pandas as pd; print(pd.read_parquet('$OUT/allele_analysis/allele_analysis_pre_post-treatment_control/MAG_001_allele_frequency_changes_mean.parquet').head())"

# Paired t-test and Wilcoxon results for MAG_001, one row per site
zcat $OUT/significance_tests/two_sample_paired_pre_post-treatment_control/MAG_001_two_sample_paired.tsv.gz | head -5

# Divergence scores (two-sample paired test) per phylum
column -t -s $'\t' \
  $OUT/scores/processed/combined/phylum/scores_two_sample_paired-pre_post-treatment_control-phylum.tsv

# dN/dS: one folder per group, holding one folder per subject and four roll-up tables (dnds_*.tsv)
ls $OUT/dnds_analysis/pre_post-treatment_control/treatment/
```

[Interpreting Results](../usage/interpreting_results.md) explains how to read these tables.

## 4. Run the single-timepoint example

A second dataset, `example_data_single/`, has one timepoint per subject (4 control and 4 treatment subjects at timepoint `t1`). Use it if your own data has one sample per subject.

```bash
cd ../example_data_single
alleleflux run --config config_generated_single.yml --dry-run --threads 4   # preview
alleleflux run --config config_generated_single.yml --threads 4
```

Look at the results:

```bash
OUT=output/single_timepoint

# Which MAGs were tested: both MAGs pass, with 4 replicates per group
column -t -s $'\t' $OUT/eligibility_table_t1-treatment_control.tsv

# Allele frequencies of MAG_001 at the single timepoint (a Parquet file)
python -c "import pandas as pd; print(pd.read_parquet('$OUT/allele_analysis/allele_analysis_t1-treatment_control/MAG_001_allele_frequency_single.parquet').head())"

# Unpaired t-test and Mann-Whitney results for MAG_001
zcat $OUT/significance_tests/two_sample_unpaired_t1-treatment_control/MAG_001_two_sample_unpaired.tsv.gz | head -3

# MAG-level divergence scores
column -t -s $'\t' $OUT/scores/processed/combined/MAG/scores_two_sample_unpaired-t1-treatment_control-MAGs.tsv
```

How it differs from the longitudinal example:

| | Longitudinal | Single-timepoint |
|---|---|---|
| Folder | `example_data_longitudinal/` | `example_data_single/` |
| Sample names | `{group}_subj{N}_{pre,post}` | `{group}_sample{N}` |
| Samples per subject | 2 (one per timepoint) | 1 |
| What is compared | Each replicate's change from `pre` to `post` | Allele frequencies at `t1` |
| Tests between the groups | Two-sample unpaired and paired, CMH | Two-sample unpaired and paired (groups matched by replicate), CMH |
| Tests inside each group | Single-sample, CMH across time | None |
| Config (ready-made profiles) | `config_generated_longitudinal.yml` | `config_generated_single.yml` |
| Config (from BAM files) | `config_with_bams_longitudinal.yml` | `config_with_bams_single.yml` |
| Output folder | `output*/longitudinal/` | `output*/single_timepoint/` |
| dN/dS | Yes, per subject | No (needs an earlier and a later sample) |
| Regional contrast | Can be switched on | Not available (longitudinal only) |

The example configs switch the mixed model (LMM) off. QC, the allele-frequency cache, scoring and the p-value summary work the same way for both designs.

## 5. Run from BAM files

This runs the whole workflow, including profiling, from the bundled synthetic BAM files.

```bash
# Longitudinal; results in output_bams/longitudinal/, with a profiles/ folder
cd ../example_data_longitudinal
alleleflux run --config config_with_bams_longitudinal.yml --threads 4

# Single-timepoint; results in output_bams/single_timepoint/
cd ../example_data_single
alleleflux run --config config_with_bams_single.yml --threads 4
```

> **No treatment effect here.** The BAM files were simulated with `wgsim` with the same settings for every sample, so treatment and control do not differ. Significant sites in this run are chance results. This option shows that profiling works, not that the tests detect a signal.
>
> **Small numbers.** With 4 subjects per group, the Wilcoxon signed-rank test (4 pairs) cannot give a p-value below 0.125, so it reports no significant site. The Mann-Whitney test (4 against 4) can reach 0.029.

## Details

### The example dataset

| Property | Value |
|---|---|
| MAGs | 2 (`MAG_001`, `MAG_002`) |
| Samples | 16 in the comparison (4 control and 4 treatment subjects, each at `pre` and `post`), plus 2 samples of a third group, `other`, at a third timepoint, `mid`; neither the group nor the timepoint is in a comparison |
| Design | Longitudinal (pre → post) |
| Genome size | 2,940 and 2,132 positions (2 contigs each) |

The ready-made profiles carry a small set of planted facts, all listed in
`planted_truth.json` next to the data:

| Planted fact | What it is |
|---|---|
| 16 significant sites | In the treatment `post` samples a second allele takes 48% of the reads. |
| 11 standing alleles | One control subject already carries the allele at `pre` and `post`. |
| 4 de novo alleles | No earlier sample has a read of the allele: one lone site and a block of three close together. |
| 1 allele first seen after treatment began | No `pre` sample has it; one `mid` sample does. The config names `pre` as the pre-treatment timepoint (`pre_treatment_timepoints`), so the allele is labelled `first_seen_after_treatment_began` instead of `standing_variation`. |
| 1 strain change | One treatment subject's `post` sample differs from its `pre` sample at 2% of positions. |
| 2 depth spikes | Two control samples each have a 40-position stretch at ten times the usual depth. |
| 1 hot gene | Three treatment subjects each gain a private new allele in the same gene. |

The two `mid` samples are read only as baseline witnesses: they are never
tested, and QC and an allele-frequency cache are built for them because the
config uses `baseline_scope: cohort`. They sit in a group of their own so that
a null run, which swaps the labels of the two compared groups, leaves them
alone.

> **Synthetic data.** The ready-made profiles are generated directly, not derived from real BAM files. They show that the tests detect a planted signal; they do not reflect real sequencing noise.

### Folder layout

```
examples/
├── generate_synthetic_data.py      # Regenerate profiles + reference files
├── generate_bams.sh                # Regenerate BAMs from reference FASTA
└── example_data_longitudinal/
    ├── config_generated_longitudinal.yml   # Run from ready-made profiles
    ├── config_with_bams_longitudinal.yml   # Run from BAM files, includes profiling
    ├── reference/
    │   ├── combined_mags.fasta
    │   ├── prodigal_genes.fna
    │   ├── mag_mapping.tsv
    │   └── gtdbtk_taxonomy.tsv
    ├── metadata/
    │   ├── sample_metadata.tsv             # For the ready-made profiles
    │   └── sample_metadata_bams.tsv        # For the BAM files
    ├── profiles/                       # Ready-made profiles with treatment effect
    │   └── {sample}/{sample}_{MAG}_profiled.tsv.gz
    ├── bams/                           # Synthetic BAM files
    │   └── {sample}.bam[.bai]
    └── significant_sites/
        └── significant_sites.tsv
```

### Expected output folders

Longitudinal example (`output/longitudinal/`). The example config also switches on gene scores, outlier genes, pairwise ANI, strain turnover, baseline presence and gene de novo, so their folders appear too:

```
longitudinal/
├── eligibility_table_pre_post-treatment_control.tsv   # Both MAGs: all tests eligible
├── inputMetadata/  QC/  allele_freq_cache/  site_depth_filter/
├── allele_analysis/
│   └── allele_analysis_pre_post-treatment_control/
├── preprocessing_eligibility/
├── significance_tests/
│   ├── two_sample_paired_pre_post-treatment_control/
│   ├── two_sample_unpaired_pre_post-treatment_control/
│   ├── single_sample_pre_post-treatment_control/
│   ├── cmh_pre_post-treatment_control/
│   ├── cmh_across_time_pre_post-treatment_control/
│   └── preprocessed_between_groups_* / preprocessed_within_groups_*
├── p_value_summary/                     # q-values (FDR-corrected)
├── scores/                              # MAG, taxon and gene scores
├── outlier_genes/                       # experimental
├── dnds_analysis/
│   └── pre_post-treatment_control/{treatment,control}/{subject}/
├── pairwise_ani/  strain_turnover/  baseline_presence/  gene_de_novo/
└── figures/                             # score figures and run_report.html
```

Single-timepoint example (`output/single_timepoint/`):

```
single_timepoint/
├── eligibility_table_t1-treatment_control.tsv         # Both MAGs eligible
├── inputMetadata/  QC/  allele_freq_cache/  site_depth_filter/
├── allele_analysis/
│   └── allele_analysis_t1-treatment_control/
├── preprocessing_eligibility/
├── significance_tests/
│   ├── two_sample_unpaired_t1-treatment_control/
│   ├── two_sample_paired_t1-treatment_control/
│   ├── cmh_t1-treatment_control/
│   └── preprocessed_between_groups_t1-treatment_control/
├── p_value_summary/
├── scores/
├── outlier_genes/
└── pairwise_ani/
```

There is no `dnds_analysis/` and no `single_sample_*` folder: both need an earlier and a later sample of each subject.

### Expected run time

Measured on a node pinned to 4 CPU cores:

| Option | Config | Wall time | Peak memory |
|---|---|---|---|
| Ready-made profiles | `config_generated_longitudinal.yml` | ~94 s | < 150 MB |
| From BAM files | `config_with_bams_longitudinal.yml` | ~74 s | < 150 MB |

The BAM run is faster in this demo because the wgsim-derived BAMs give
sparser profiles (not every position gets even coverage), so later steps have
less data. With real whole-genome data, profiling is the slowest step.

### Regenerating the test data

Two scripts in `docs/source/examples/` rebuild the example data:

- `generate_synthetic_data.py` writes the ready-made **profiles** (with the
  simulated treatment effect) plus the reference FASTA, Prodigal genes, MAG
  mapping, GTDB taxonomy, metadata, significant-sites table and the configs.
- `generate_bams.sh` writes the **BAM files** by simulating reads from the
  reference FASTA with `wgsim` and aligning them back with `bwa mem`.

The Python generator writes the count tables directly, so it can inject a
controlled treatment effect. The bash script makes real BAMs that exercise
profiling, with no treatment effect.

#### Regenerating the profiles

```bash
# Reproduce the bundled dataset
python generate_synthetic_data.py \
    --output_dir my_test_data \
    --num_mags 2 \
    --num_samples 8 \
    --seed 42
```

Expected output (truncated):

```text
[2026-05-28 13:27:33 INFO] Generating synthetic data in: my_test_data
[2026-05-28 13:27:33 INFO] 2 MAGs, 8 samples, longitudinal design
[2026-05-28 13:27:33 INFO] Wrote reference FASTA: my_test_data/reference/combined_mags.fasta
[2026-05-28 13:27:33 INFO] Wrote Prodigal genes: my_test_data/reference/prodigal_genes.fna
[2026-05-28 13:27:33 INFO] Wrote MAG mapping: my_test_data/reference/mag_mapping.tsv
[2026-05-28 13:27:33 INFO] Wrote GTDB taxonomy: my_test_data/reference/gtdbtk_taxonomy.tsv
[2026-05-28 13:27:33 INFO] Wrote metadata: my_test_data/metadata/sample_metadata.tsv
[2026-05-28 13:27:33 INFO] Generating profiles for 8 samples...
[2026-05-28 13:27:33 INFO]   8/8: treatment_subj4_post
[2026-05-28 13:27:33 INFO] Wrote significant sites: my_test_data/significant_sites/significant_sites.tsv
[2026-05-28 13:27:33 INFO] Wrote config: my_test_data/config_generated_longitudinal.yml
[2026-05-28 13:27:33 INFO] Done. Total size: 174.5 KB
[2026-05-28 13:27:33 INFO] Run with: alleleflux run --config my_test_data/config_generated_longitudinal.yml
```

Then run the workflow on the generated config:

```bash
alleleflux run --config my_test_data/config_generated_longitudinal.yml --threads 4
```

**Common variations:**

```bash
# Larger dataset (more MAGs, more samples; useful for testing LMM/CMH)
python generate_synthetic_data.py \
    --output_dir large_test \
    --num_mags 10 \
    --num_samples 20 \
    --genes_per_contig 5

# Single-timepoint design (compares groups at one timepoint)
python generate_synthetic_data.py \
    --output_dir single_tp_test \
    --data_type single \
    --num_samples 8 \
    --timepoints t1

# Custom group names and longer contigs
python generate_synthetic_data.py \
    --output_dir custom_test \
    --groups healthy disease \
    --contig_length_min 2000 \
    --contig_length_max 5000
```

Useful flags (see `--help` for the full list):

| Flag | Default | Notes |
|---|---|---|
| `--num_mags` | 2 | Number of MAGs to generate |
| `--num_samples` | 8 | Must be divisible by `groups × timepoints` |
| `--num_contigs_per_mag` | 2 | Contigs per MAG |
| `--genes_per_contig` | 3 | Genes placed per contig (non-overlapping) |
| `--data_type` | `longitudinal` | `single` for one-timepoint designs |
| `--groups` | `control treatment` | Space-separated group names (no `_` in a name) |
| `--timepoints` | `pre post` | Space-separated timepoint labels (no `_` in a label) |
| `--coverage_min` / `--coverage_max` | 20 / 80 | Per-position coverage band |
| `--seed` | 42 | Same seed → byte-identical dataset |

#### Regenerating the bundled BAM files

To rebuild the BAMs in `example_data_longitudinal/bams/` from the committed reference:

```bash
# wgsim and bwa are NOT in the alleleflux env; install once if missing:
conda install -c bioconda bwa wgsim

# From inside docs/source/examples/:
bash generate_bams.sh
```

Expected output:

```text
[generate_bams] Script dir: /path/to/AlleleFlux/docs/source/examples
[generate_bams] Data dir:   /path/to/AlleleFlux/docs/source/examples/example_data_longitudinal
[generate_bams] Indexing reference with bwa...
[generate_bams] Reference: 7173 bp | Read pairs per sample: 1195 (~50×)
[generate_bams] Samples: 8 (from metadata)
[generate_bams] control_subj1_pre (seed=1)
[generate_bams] control_subj1_post (seed=2)
... (one line per sample) ...
[generate_bams] Done. BAMs written to: /path/to/.../example_data_longitudinal/bams
[generate_bams] Run the full pipeline with:
  (cd /path/to/.../example_data_longitudinal && alleleflux run --config config_with_bams_longitudinal.yml --threads 4)
```

The script uses the committed `reference/combined_mags.fasta`. Sample names and
order come from `metadata/sample_metadata.tsv`; seeds are assigned by row
index, so reruns give identical BAMs. It runs in under 5 seconds for the
bundled 7 kb reference.

> **Note:** `wgsim` produces reads with uniform Phred quality ~23, which is
> below the default `alleleflux-profile` threshold of 30. That is why
> `config_with_bams_longitudinal.yml` (and `config_with_bams_single.yml`) sets `min_base_quality: 0` for this synthetic dataset.

#### A fresh dataset with its own BAMs

`generate_bams.sh` accepts `--data-dir <path>`, so it works on any folder made
by `generate_synthetic_data.py`. Three commands, no config edits:

```bash
cd docs/source/examples

# 1. Generate reference + profiles + both configs (profile mode and BAM mode)
python generate_synthetic_data.py --output_dir my_bam_test --num_mags 2 --seed 42

# 2. Generate BAMs from the new reference; the samples come from
#    my_bam_test/metadata/sample_metadata.tsv
bash generate_bams.sh --data-dir my_bam_test

# 3. Run the full workflow (includes profiling)
alleleflux run --config my_bam_test/config_with_bams_longitudinal.yml --threads 4
```

Each `generate_synthetic_data.py` run writes **two** configs in the output folder:

| File | Mode | What runs |
|---|---|---|
| `config_generated_{single,longitudinal}.yml` | Profile mode | Skips profiling, reads the generated profiles |
| `config_with_bams_{single,longitudinal}.yml` | BAM mode | Full workflow including profiling from BAMs |

For a single-timepoint design, add `--data_type single --num_samples 4` to
step 1 and use `config_with_bams_single.yml` in step 3.

### How the data were generated

The ready-made profiles were made with `generate_synthetic_data.py` (seed = 42):

- Each MAG has 2 contigs (~800–2,000 bp, 3 genes per contig)
- Coverage drawn uniformly from 20–80× at every position
- The dominant allele receives 85–98% of reads; the rest are split randomly
  among the other three bases (capped at 3 reads each to stay below typical
  variant-caller minor-allele thresholds)

**Simulated treatment effect:**

```python
if is_treatment and is_post and random.random() < treatment_effect_rate:
    ref_idx = BASES.index(ref_base)
    dominant_base = BASES[(ref_idx + 1) % 4]
```

In treatment post-timepoint samples only, each position has an 8% chance of
shifting its dominant allele one step forward in the `BASES = [A, T, G, C]`
cycle relative to the reference base (`A → T`, `T → G`, `G → C`, `C → A`).
This creates real but modest allele frequency differences between groups.

The BAMs were generated with `wgsim` (150 bp paired-end, 0.5% error rate,
one seed per sample) and aligned with `bwa mem`. All samples come from the
same reference with the same settings, so there is no treatment effect at the
read level.

### File formats

#### Profile files (`*_profiled.tsv.gz`)

| Column | Type | Description |
|---|---|---|
| `contig` | string | Contig identifier |
| `position` | int | 0-based genomic position |
| `ref_base` | string | Reference base (A/C/G/T) |
| `total_coverage` | int | Read depth, equal to `A + C + G + T` |
| `A`, `C`, `G`, `T` | int | Per-base read counts (ambiguous `N` calls are not counted) |
| `gene_id` | string | Overlapping gene ID (empty if intergenic) |

#### Sample metadata

| Column | Description |
|---|---|
| `sample_id` | Unique sample identifier |
| `bam_path` | Path to BAM file or ready-made profile directory |
| `subjectID` | Biological replicate / subject ID |
| `group` | Experimental group (`control` / `treatment`; the two `mid` samples of the longitudinal example are in a third group, `other`) |
| `replicate` | Replicate letter within group |
| `time` | Timepoint (`pre` / `post`; the longitudinal example also has two samples at `mid`) |
| `collection_date` | Sampling date, `YYYY-MM-DD` (longitudinal example) |
