# AlleleFlux

[![Bioconda](https://img.shields.io/conda/vn/bioconda/alleleflux?label=bioconda)](https://anaconda.org/bioconda/alleleflux)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Documentation Status](https://readthedocs.org/projects/alleleflux/badge/?version=latest)](https://alleleflux.readthedocs.io/en/latest/?badge=latest)
[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/MoellerLabPU/AlleleFlux)

**AlleleFlux** is a bioinformatics toolkit for analyzing allele frequency changes in metagenomic time-series data. While tools exist for tracking strain-level variation in microbial communities, there has been a gap in methods for systematically detecting natural selection from longitudinal metagenomics. AlleleFlux fills this gap by providing a reproducible, end-to-end pipeline that quantifies parallel and divergent evolutionary dynamics across microbial populations, enabling researchers to pinpoint genomic targets of selection directly from shotgun metagenomic data.

## Features

- **Single-timepoint and longitudinal study designs** -- flexible analysis for cross-sectional or time-series experiments
- **Parallelism and divergence scoring** -- quantify parallel allele frequency changes across replicates and divergence between groups; outlier gene detection is experimental and off by default
- **Five statistical test types** -- two-sample paired/unpaired, single-sample, Linear Mixed Models (LMM), and Cochran-Mantel-Haenszel (CMH) tests
- **dN/dS ratio calculation** -- measure selection pressure on genes via the Nei-Gojobori method with path averaging
- **Gene-level de novo accumulation** -- find genes that collect new alleles faster than the rest of their genome, or faster in one group than in the other, with the cage as the replicate (longitudinal data)
- **Strain turnover** -- pairwise ANI between samples tells a strain replacement from a change within the same strain (longitudinal data)
- **Standing variation or de novo** -- for each significant allele, was it already present in earlier samples? (longitudinal data)
- **Automated quality control** -- coverage-based filtering and MAG eligibility determination
- **Taxonomic aggregation** -- aggregate results from phylum to species using GTDB taxonomy
- **Figures and run report** -- score heatmaps and boxplots per comparison, and one HTML report for the whole run
- **Visualization workflow** -- generate allele frequency trajectory plots
- **45 standalone CLI tools** -- run individual analysis steps outside the workflow (`alleleflux tools` lists them)
- **Snakemake-based workflow** -- reproducible, parallelized execution with SLURM/HPC support
- **Bioconda and PyPI distribution** -- install via conda, pip, or from source

These scores enable direct comparisons of evolutionary dynamics across taxa, genomes, and genes, helping identify loci under strong selection.

---

### 📊 Visualize Your Results with AlleleFlux Explorer

Explore AlleleFlux results interactively with our new web-based dashboard:

**🚀 [AlleleFlux Explorer](https://github.com/MoellerLabPU/alleleflux-explorer)** — Interactive visualization of parallelism scores, divergence, allele trajectories, and dN/dS results. (Active development)

---

## Installation

### From Bioconda (Recommended)

Installation via conda typically takes 2–5 minutes on a standard desktop computer, depending on internet speed and pre-existing dependencies. All dependencies can be found here in [environment.yml](https://github.com/MoellerLabPU/AlleleFlux/blob/main/environment.yml). This software has been tested on the Red Hat Enterprise Linux 9 operating system.

```bash
# Create an environment and activate it
conda create -n alleleflux
conda activate alleleflux

# Install AlleleFlux into it (conda or mamba)
conda install -c conda-forge -c bioconda alleleflux
```

### Using environment.yml (Recommended for New Users)

```bash
# Create environment with all dependencies
conda env create -f environment.yml
conda activate alleleflux
```

### From PyPI

```bash
pip install alleleflux
```

### From Source

```bash
# Clone the repository
git clone https://github.com/MoellerLabPU/AlleleFlux.git
cd AlleleFlux

# Create environment with dependencies
conda env create -f environment.yml
conda activate alleleflux

# Or install directly with pip
pip install -e .
```

## Input Files

| File | Description |
|------|-------------|
| Reference FASTA | Combined MAG contigs (header format: `<MAG_ID>.fa_<contig_ID>`) |
| Prodigal genes | Nucleotide ORF predictions (`.fna`) matching reference contig IDs |
| MAG mapping | TSV with columns: `mag_id`, `contig_id` |
| Metadata TSV | Sample info with columns: `sample_id`, `bam_path`, `subjectID`, `group`, `time` (longitudinal data); `replicate` optional |
| GTDB taxonomy | `gtdbtk.bac120.summary.tsv` from GTDB-Tk |

See [Input Preparation Guide](https://alleleflux.readthedocs.io/en/latest/usage/input_preparation.html) for detailed format specifications.

## Quick Start

### 1. Initialize Configuration

```bash
# Interactive configuration wizard
alleleflux init-config

# Or copy the template manually
cp $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/config.template.yml config.yml
```

### 2. Edit Configuration

Edit `config.yml` with your paths and parameters. Here are the main options (the template holds every option, with a comment on each):

```yaml
run_name: "alleleflux_analysis"

# Input Files
input:
  fasta_path: ""                  # Reference FASTA file (required)
  prodigal_path: ""               # Prodigal nucleic acid output (.fna)
  metadata_path: ""               # Sample metadata file
  gtdb_path: ""                   # GTDB taxonomy file
  mag_mapping_path: ""            # MAG-to-contig mapping file

# Output Directory
output:
  root_dir: "./alleleflux_output"

log_level: "INFO"                 # DEBUG, INFO, WARNING, ERROR

# Analysis Configuration
analysis:
  data_type: "longitudinal"       # "single" or "longitudinal"
  allele_analysis_only: False     # Skip scoring/outlier detection
  use_lmm: True                   # Linear mixed models: only when each replicate appears in both groups
  use_significance_tests: True    # Two-sample and single-sample tests
  use_cmh: True                   # CMH test

  timepoints_combinations:
    - earlier: "pre"
      later: "post"

  groups_combinations:
    - treatment: "treatment"
      control: "control"

# Quality Control
quality_control:
  min_sample_num: 4
  breadth_threshold: 0.1
  coverage_threshold: 1
  disable_zero_diff_filtering: False

# Profiling
profiling:
  ignore_orphans: True
  min_base_quality: 30
  min_mapping_quality: 2
  ignore_overlaps: True

# Statistics
statistics:
  filter_type: "t-test"           # "t-test", "wilcoxon", or "both"
  preprocess_between_groups: True
  preprocess_within_groups: True
  max_zero_count: 4
  p_value_threshold: 0.05
  fdr_group_by_mag_id: False
  min_positions_after_preprocess: 1

# dN/dS Analysis
dnds:
  p_value_column: "q_value"
  dn_ds_test_type: "two_sample_paired_tTest"

# Compute Resources
resources:
  threads_per_job: 16
  mem_per_job: "8G"
  time: "24:00:00"
```

#### Configuration Parameters

| Section | Parameter | Description |
|---------|-----------|-------------|
| **input** | `fasta_path` | Reference FASTA with combined MAG contigs |
| | `prodigal_path` | Prodigal nucleotide predictions (`.fna`) |
| | `metadata_path` | Sample metadata TSV |
| | `gtdb_path` | GTDB-Tk taxonomy file |
| | `mag_mapping_path` | MAG-to-contig mapping TSV |
| **analysis** | `data_type` | `"longitudinal"` (multiple timepoints) or `"single"` |
| | `allele_analysis_only` | Skip significance tests, scoring, and outlier detection if `True` |
| | `use_lmm` | Enable Linear Mixed Models (only when each replicate appears in both groups) |
| | `use_significance_tests` | Enable two-sample/single-sample tests |
| | `use_cmh` | Enable Cochran-Mantel-Haenszel tests |
| | `timepoints_combinations` | Timepoint pairs as `earlier` / `later` (the later one is the focus) |
| | `groups_combinations` | Group pairs to compare, each written as `treatment:` and `control:` |
| **quality_control** | `min_sample_num` | Minimum samples required per MAG |
| | `breadth_threshold` | Minimum coverage breadth (0-1) |
| | `coverage_threshold` | Minimum average coverage depth |
| **profiling** | `min_base_quality` | Minimum base quality score |
| | `min_mapping_quality` | Minimum mapping quality score |
| **statistics** | `filter_type` | Preprocessing filter type |
| | `p_value_threshold` | Significance threshold |
| | `fdr_group_by_mag_id` | Apply FDR correction per MAG |
| **dnds** | `p_value_column` | `"min_p_value"` or `"q_value"` |
| | `dn_ds_test_type` | Test type for filtering dN/dS results |
| **resources** | `threads_per_job` | Threads allocated per job |
| | `mem_per_job` | Memory per job (e.g., `"8G"`, `"100G"`) |
| | `time` | Wall time limit (HH:MM:SS) |

See [Configuration Reference](https://alleleflux.readthedocs.io/en/latest/reference/configuration.html) for complete documentation.

### 3. Run the Pipeline

```bash
# Run locally
alleleflux run --config config.yml --threads 16

# Dry run to preview jobs
alleleflux run --config config.yml --dry-run
```

#### Running on SLURM

AlleleFlux ships two SLURM profiles. Copy one into your working directory and pass it to `--profile`:

```bash
# Preferred: the native SLURM executor (snakemake-executor-plugin-slurm)
cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile_native ./
alleleflux run --config config.yml --profile ./slurm_profile_native

# Fallback: the cluster-generic executor (snakemake-executor-plugin-cluster-generic)
cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile ./
alleleflux run --config config.yml --profile ./slurm_profile
```

Both executor plugins are installed with AlleleFlux. Either profile submits every job to SLURM with the threads, memory and time from the `resources` section of your config. See [Running the Workflow](https://alleleflux.readthedocs.io/en/latest/usage/running_workflow.html) for what each profile sets.

## How It Works

AlleleFlux is powered by a **Snakemake workflow** that orchestrates the complete analysis:

```text
Input Files              Profile & QC           Statistical Analysis
━━━━━━━━━━━              ━━━━━━━━━━━━           ━━━━━━━━━━━━━━━━━━━━
• Reference FASTA        • Extract alleles      • Two-sample tests
• Prodigal genes         • Quality control      • LMM / CMH tests
• Metadata TSV           • Eligibility checks   • dN/dS calculation
• MAG mapping                    ↓
                         ┌─────────────────┐
                         │ Scoring & Viz   │
                         ├─────────────────┤
                         │ • Parallelism   │
                         │ • Divergence    │
                         │ • Outliers (exp)│
                         │ • Trajectories  │
                         └─────────────────┘
```

**Pipeline Steps:**

1. **Profiling** -- Extract allele frequencies from BAM files for each MAG
2. **Quality Control** -- Filter samples by coverage breadth; determine MAG eligibility
3. **Statistical Testing** -- Apply appropriate tests based on experimental design
4. **Scoring** -- Calculate parallelism/divergence scores (outlier gene detection is experimental and off by default)
5. **dN/dS Analysis** -- Calculate evolutionary rates for genes under selection

The workflow:

- Automatically parallelizes across samples and MAGs
- Handles checkpointing and restarts gracefully
- Supports local execution and HPC clusters (SLURM)
- Tracks provenance and ensures reproducibility

## Output

Results are organized in the output directory:

```text
alleleflux_output/                  # output.root_dir
└── longitudinal/                   # single_timepoint/ when data_type is "single"
    ├── profiles/                   # Per-sample allele counts, one folder per sample
    ├── inputMetadata/              # Per-MAG sample lists, one folder per timepoint
    ├── QC/                         # Per-MAG quality control, one folder per timepoint
    ├── eligibility_table_*.tsv     # Which MAGs qualify for each test, one per comparison
    ├── allele_freq_cache/          # Per-sample allele frequencies, one folder per timepoint
    ├── site_depth_filter/          # What the per-site depth filter removed
    ├── allele_analysis/            # Allele frequency changes per comparison
    ├── preprocessing_eligibility/  # MAGs left after the preprocessing filter
    ├── significance_tests/         # Per-site test results (t-tests, LMM, CMH, ...)
    ├── p_value_summary/            # Per-site p-values and q-values, one table per test
    ├── scores/                     # Parallelism and divergence scores
    ├── dnds_analysis/              # dN/dS results (longitudinal data)
    └── figures/                    # Score figures and the HTML run report
```

Analyses that are off by default (gene scores, outlier genes, pairwise ANI, strain turnover, baseline presence, gene de novo, regional contrast) add their own folders, or subfolders of `scores/`, when switched on. Outlier gene detection and regional contrast are experimental.

See [Output Reference](https://alleleflux.readthedocs.io/en/latest/reference/outputs.html) for file format details.

**Reading the gene-level de novo tests.** Each of the two gene tests (a gene against its genome, and a gene between the two groups) reports three p-values, each with its own q-value:

| Column | Role |
|--------|------|
| `p_value_exact_*`, `q_value_exact_*` | **The result.** An exact test on the event counts, valid however few events there are. It treats every event as independent. |
| `p_value_f_*`, `q_value_f_*` | Second opinion. Asks whether the cages agree, and discounts a gene whose events sit in one cage. |
| `p_value_chi2_*`, `q_value_chi2_*` | The same second opinion on a bolder curve, for studies with many cages. |

Exact small and F small is the strongest result. Exact small and F not: check `n_cages_hit_*`, `max_events_one_cage_*`, the piles listed in `events_per_cage_*` and the `clump_flag_*` word, because one cage may be carrying the gene. See [Which p-value to read](https://alleleflux.readthedocs.io/en/latest/usage/gene_de_novo_analysis.html#which-p-value-to-read).

## CLI Tools

AlleleFlux provides 30+ standalone command-line tools:

```bash
# List all available tools
alleleflux tools

# Main commands
alleleflux run --help          # Run the full pipeline
alleleflux init-config --help  # Interactive configuration
alleleflux info                # Show installation info

# Individual analysis tools
alleleflux-profile --help      # Profile MAGs from BAM files
alleleflux-qc --help           # Quality control
alleleflux-scores --help       # Calculate parallelism/divergence scores
alleleflux-dnds-from-timepoints --help  # Calculate dN/dS ratios
```

See [CLI Reference](https://alleleflux.readthedocs.io/en/latest/reference/cli_reference.html) for the complete list.

## Citing AlleleFlux

If you use AlleleFlux in your research, please cite:

> Uppal, S. & Moeller, A.H. AlleleFlux: A bioinformatics toolkit for analyzing allele frequency dynamics in metagenomic data. GitHub: https://github.com/MoellerLabPU/AlleleFlux

## Documentation

Full documentation: **[alleleflux.readthedocs.io](https://alleleflux.readthedocs.io/)**

What changed between versions, and what to change when upgrading: **[CHANGELOG.md](CHANGELOG.md)**

- [Installation Guide](https://alleleflux.readthedocs.io/en/latest/getting_started/installation.html)
- [Quickstart Tutorial](https://alleleflux.readthedocs.io/en/latest/getting_started/quickstart.html)
- [Configuration Reference](https://alleleflux.readthedocs.io/en/latest/reference/configuration.html)
- [Interpreting Results](https://alleleflux.readthedocs.io/en/latest/usage/interpreting_results.html)

## Contributing

Contributions are welcome! See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.

## License

AlleleFlux is licensed under the [GNU General Public License v3.0](LICENSE).

## Acknowledgments

AlleleFlux was developed at [Princeton University](https://www.princeton.edu/) by Siddhartha Uppal and Andrew Moeller in the [Moeller Lab](https://github.com/MoellerLabPU).
