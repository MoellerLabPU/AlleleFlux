# Quickstart

This page takes you from input files to first results in four steps: create a config file, edit it, run the pipeline, and look at the results. It assumes AlleleFlux is installed and your input files are ready. Each step has commands you can copy.

## Before you start

You need:

- AlleleFlux installed (see [Installation](installation.md))
- These input files:
  - BAM files (sorted and indexed, with `.bai` index files)
  - Reference FASTA (combined MAG contigs; a MAG is a metagenome-assembled genome)
  - Prodigal gene predictions (`.fna` nucleotide output; Prodigal is a gene finder)
  - Sample metadata TSV (with `sample_id`, `bam_path`, `subjectID`, `group` columns, plus `time` for longitudinal data)
  - MAG mapping file (`mag_id` and `contig_id` columns: which MAG each contig belongs to)

The file formats are described in [Input Preparation](../usage/input_preparation.md).

## 1. Create a config file

The easiest way is the interactive wizard:

```bash
# Interactive configuration wizard (recommended)
alleleflux init-config
```

It asks for your input file paths, the analysis type and the main settings. Then it writes a ready-to-use `alleleflux_config.yml` (choose another name with `--output`). This page calls the file `config.yml`; to get that name, run `alleleflux init-config --output config.yml`.

Or copy the template and edit it by hand:

```bash
cp $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/config.template.yml config.yml
```

:::{tip}
`alleleflux init-config` is the recommended starting point for new users. It validates file paths and sets sensible defaults based on your analysis type (single vs. longitudinal).
:::

## 2. Edit the config file

Open `config.yml` and change the parts below. **Keep everything else in the file as it is:** the template's other sections (`quality_control`, `statistics`, `dnds`, `resources`) are needed, and their defaults are a good start.

The parts to edit, for a longitudinal study (two timepoints):

```yaml
run_name: "my_analysis"

input:
  fasta_path: "/data/combined_mags.fasta"
  prodigal_path: "/data/prodigal_genes.fna"
  metadata_path: "/data/sample_metadata.tsv"
  gtdb_path: "/data/gtdbtk.bac120.summary.tsv"
  mag_mapping_path: "/data/mag_mapping.tsv"

output:
  root_dir: "./alleleflux_output"

analysis:
  data_type: "longitudinal"
  use_significance_tests: true
  use_lmm: true
  use_cmh: true
  timepoints_combinations:
    - earlier: pre
      later: post
  groups_combinations:
    - treatment: "treatment"
      control: "control"
```

For a single-timepoint study, change the `analysis` part like this. The analyses that need two timepoints must be switched off (`use_dnds` is on in the template), or the run stops at the start and tells you so:

```yaml
analysis:
  data_type: "single"
  use_dnds: False
  timepoints_combinations:
    - timepoint: baseline
  groups_combinations:
    - treatment: "disease"
      control: "healthy"
```

Every option is described in the [Configuration Reference](../reference/configuration.md).

## 3. Run the pipeline

On your own computer:

```bash
# Run locally with 16 threads
alleleflux run --config config.yml --threads 16

# Dry run to preview the execution plan
alleleflux run --config config.yml --dry-run

# Run with memory limit
alleleflux run --config config.yml --threads 16 --memory 64G
```

On a SLURM cluster, copy the bundled native SLURM profile (the preferred one) and run with it:

```bash
# Copy the bundled SLURM profile
cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile_native ./

# Run with SLURM job submission
alleleflux run --config config.yml --profile ./slurm_profile_native
```

A second profile, `slurm_profile/` (cluster-generic executor), is shipped as a fallback; see [Running on HPC Clusters](../usage/running_workflow.md#running-on-hpc-clusters-slurm).

## 4. Look at the results

Results are written under the output directory:

```text
alleleflux_output/
└── longitudinal/                # Subdirectory matches data_type
    ├── profiles/                # Per-sample allele frequency profiles
    ├── inputMetadata/           # Per-MAG metadata tables
    ├── QC/                      # Quality control metrics per MAG
    ├── eligibility_table_*.tsv  # Which MAGs qualify for each test
    ├── allele_analysis/         # Allele frequency analysis results
    ├── significance_tests/      # Statistical test results
    │   ├── two_sample_paired_*/ #   Paired t-test & Wilcoxon
    │   ├── two_sample_unpaired_*/ # Unpaired t-test & Mann-Whitney
    │   ├── single_sample_*/     #   Single-sample t-test
    │   ├── lmm_*/               #   Linear mixed models
    │   └── cmh_*/               #   CMH tests
    ├── scores/                  # Parallelism & divergence scores
    │   ├── intermediate/        #   Per-MAG raw scores
    │   └── processed/           #   Combined & taxonomic aggregations
    │       ├── combined/        #     MAG-level score tables
    │       └── gene_scores_*/   #     Gene-level score tables (use_gene_scores: True)
    ├── outlier_genes/           # Experimental, off by default (use_outlier_detection: True)
    └── dnds_analysis/           # dN/dS evolutionary rate analysis
```

**Key output files to check first:**

```bash
OUT=alleleflux_output/longitudinal

# 1. Check MAG eligibility
column -t -s $'\t' $OUT/eligibility_table_pre_post-treatment_control.tsv | head

# 2. View MAG-level scores (parallelism and divergence)
column -t -s $'\t' \
  $OUT/scores/processed/combined/MAG/scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv

# 3. Inspect outlier genes for a specific MAG (only when outlier detection is switched on)
column -t -s $'\t' \
  $OUT/outlier_genes/pre_post-treatment_control/MAG_001_two_sample_paired_outlier_genes.tsv | head

# 4. View dN/dS results (one row per genome, for one group of the comparison)
column -t -s $'\t' \
  $OUT/dnds_analysis/pre_post-treatment_control/treatment/dnds_genome_pre_post-treatment_control_treatment.tsv
```

The workflow also draws figures of the scores and gathers them in one page, `alleleflux_output/longitudinal/figures/run_report.html`; see [Score Figures and Run Report](../usage/figures_and_report.md). Every file format is described in the [Output Files Reference](../reference/outputs.md).

### What to read first

A good order for looking at the results:

1. **Eligibility tables** (`eligibility_table_*.tsv`): start here. They show which MAGs passed quality control and can go into each statistical test. If a MAG you expect is missing from later results, check its eligibility and QC metrics first.

2. **Scores** (`scores/processed/combined/`): the MAG-level score tables rank genomes by parallelism and divergence. A high parallelism score means allele frequencies changed the same way across replicates, a hallmark of selection. Sort by a score column, named `score_<test> (%)` (for example `score_tTest_treatment (%)`), from high to low to find the most interesting MAGs.

3. **Outlier genes** (`outlier_genes/`): experimental and off by default. They are written only with `use_gene_scores: True` and `use_outlier_detection: True`. These are genes with scores above the genome-wide background: candidate targets of selection. Each file lists, per gene, the gene's score next to its MAG's score, and binomial and Poisson p-values for the gene's excess of significant sites.

4. **Statistical tests** (`significance_tests/`): p-values for each position from each test (paired/unpaired, LMM, CMH). The scoring step uses them, but you can also look up single positions here.

5. **dN/dS analysis** (`dnds_analysis/`): evolutionary rate estimates per gene. dN/dS compares changes that alter the protein (dN) with changes that do not (dS). It helps tell positive selection (dN/dS > 1) from neutral drift.

## What's next

- **[Running the Workflow](../usage/running_workflow.md)** -- Advanced execution options, resuming failed runs, and cluster configuration
- **[Input Preparation](../usage/input_preparation.md)** -- Detailed file format specifications and tips for preparing your data
- **[Interpreting Results](../usage/interpreting_results.md)** -- In-depth guide to understanding scores, p-values, and outlier detection
- **[Visualization Guide](../usage/visualization_guide.md)** -- Plot allele frequency trajectories and generate publication-ready figures
- **[Configuration Reference](../reference/configuration.md)** -- Full documentation of every configuration option
- **[Tutorial](../examples/tutorial.md)** -- End-to-end walkthrough with example data

To run one step on its own instead of the whole workflow, see [Run one step by hand](#run-one-step-by-hand).

## Details

### Run one step by hand

Each analysis step is also available as a standalone command:

```bash
# Create MAG mapping from individual FASTA files
alleleflux-create-mag-mapping \
    --dir mag_fastas/ --extension fa \
    --output-fasta combined.fasta --output-mapping mapping.tsv

# Profile a single BAM file
alleleflux-profile \
    --bam_path sample.bam \
    --fasta_path reference.fa \
    --prodigal_fasta genes.fna \
    --mag_mapping_file mapping.tsv \
    --output_dir profiles/

# Quality control for every MAG at one timepoint
# (--rootDir is the folder of per-MAG sample lists written by alleleflux-metadata)
alleleflux-qc \
    --rootDir inputMetadata/inputMetadata_post/ \
    --fasta reference.fa \
    --mag_mapping_file mapping.tsv \
    --output_dir QC/QC_post/ \
    --breadth_threshold 0.1

# Calculate dN/dS for one subject (earlier sample vs later sample)
alleleflux-dnds-from-timepoints \
    --significant_sites p_value_summary.tsv \
    --test-type two_sample_paired_tTest \
    --mag_ids Bacteroides_001 \
    --ancestral_sample_id subj1_pre \
    --derived_sample_id subj1_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir dnds/subj1 \
    --prefix subj1
```

For every option of a tool, run `alleleflux-<tool> --help` or see the [CLI Reference](../reference/cli_reference.md).
