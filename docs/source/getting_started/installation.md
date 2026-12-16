# Installation

This page shows how to install AlleleFlux and check that it works. The usual way is conda (a package manager) or mamba, a faster drop-in replacement for it. One command installs AlleleFlux and everything it needs, including R and samtools. The workflow runs on Linux and macOS.

## Install with conda (recommended)

AlleleFlux is available on [Bioconda](https://anaconda.org/bioconda/alleleflux). Conda installs all dependencies correctly, including R and system libraries.

Create a new environment with AlleleFlux, then activate it:

```bash
# Create a new environment with AlleleFlux
conda create -n alleleflux -c conda-forge -c bioconda alleleflux

# Activate the environment
conda activate alleleflux
```

Then [check that the install works](#check-that-the-install-works).

To install into an environment you already have:

```bash
conda install -c conda-forge -c bioconda alleleflux
```

:::{tip}
We recommend [mamba](https://mamba.readthedocs.io/) as a faster drop-in replacement for conda:

```bash
mamba create -n alleleflux -c conda-forge -c bioconda alleleflux
```

:::

## Check that the install works

Run:

```bash
# Check version
alleleflux --version

# Show installation info
alleleflux info

# Verify a CLI tool is available
alleleflux-profile --help
```

`alleleflux info` prints a banner, then something like:

```text
AlleleFlux Installation Information
========================================
Version:        <installed version>
Package dir:    /path/to/alleleflux
Snakefile:      /path/to/alleleflux/smk_workflow/alleleflux_pipeline/Snakefile
Workflow dir:   /path/to/alleleflux/smk_workflow/alleleflux_pipeline

Snakemake:      <snakemake version>
```

## Other ways to install

### From the repository with environment.yml

Use this if you plan to change the source code, or need an environment that matches the development setup exactly. The `environment.yml` file sets up every dependency, including R and its packages:

```bash
git clone https://github.com/MoellerLabPU/AlleleFlux.git
cd AlleleFlux
conda env create -f environment.yml
conda activate alleleflux
```

It installs from `conda-forge` and `bioconda`:

- All Python packages (pysam, rpy2, snakemake, etc.)
- R base and the `tidyr` R package (required for CMH tests)
- AlleleFlux itself in editable/development mode via `pip install -e .`

### From source

For development or to use the latest features:

```bash
# Clone the repository
git clone https://github.com/MoellerLabPU/AlleleFlux.git
cd AlleleFlux

# Option 1: Use the provided environment file (recommended)
conda env create -f environment.yml
conda activate alleleflux

# Option 2: Install with pip (requires R and system dependencies separately)
pip install -e .
```

The `environment.yml` file includes all Python and R dependencies needed by AlleleFlux.

### From PyPI (pip)

```bash
pip install alleleflux
```

:::{warning}
Installing via pip does **not** install R or system-level dependencies (e.g., `htslib` for pysam). You must ensure R, r-tidyr, and samtools/htslib are available in your environment. For most users, the conda installation is strongly recommended.
:::

## System requirements

| Requirement | Version | Notes |
|-------------|---------|-------|
| **Python** | >= 3.10 | Required by AlleleFlux core |
| **R** | >= 4.0 (recommended) | Required for CMH tests via rpy2; R packages: `stats` (built-in), `tidyr` |
| **samtools** | >= 1.10 | Required, on the `PATH`: profiling runs `samtools mpileup` on every BAM file; also used to sort and index BAM files |
| **Snakemake** | >= 8.0.0 | Workflow orchestration engine |
| **Operating system** | Linux or macOS | A Unix-like system. Windows is supported for Python scripts but not for the Snakemake workflow |

:::{note}
If you install via conda/mamba or `environment.yml`, all of these dependencies are handled automatically, including R (`r-base`, `r-tidyr`) and samtools. Manual dependency management is only needed for pip-based installations.
:::

## Troubleshooting

### R or rpy2 not found

If you see errors related to `rpy2` or R not being found:

```text
rpy2.rinterface_lib.openrlib.ffi.error: R_HOME not found
```

**Fix**: install R through conda rather than using a system R:

```bash
conda install -c conda-forge r-base r-tidyr
```

Make sure `R_HOME` is set. Inside a conda environment this happens automatically. Outside conda, set it yourself:

```bash
export R_HOME=$(R RHOME)
```

### pysam fails to compile

If `pysam` fails to compile during `pip install` (missing `htslib` headers):

```text
fatal error: htslib/sam.h: No such file or directory
```

**Fix**: install `pysam` from conda-forge instead of building it from source:

```bash
conda install -c conda-forge pysam
```

Or install `htslib` and `samtools` system-wide and make sure they are on your `PATH` before running `pip install`.

### Snakemake is too old

AlleleFlux needs Snakemake >= 8.0.0. If you have an older version installed:

```bash
# Check current version
snakemake --version

# Upgrade within conda
conda install -c conda-forge -c bioconda 'snakemake>=8.0.0'
```

Why version 8 matters for cluster runs: see [Cluster executor plugins](#cluster-executor-plugins).

## See the command-line tools

AlleleFlux provides 30+ command-line tools organized by function:

| Category | Tools |
|----------|-------|
| **Main** | `alleleflux run`, `alleleflux init-config`, `alleleflux info`, `alleleflux tools` |
| **Analysis** | `alleleflux-profile`, `alleleflux-allele-freq`, `alleleflux-scores`, `alleleflux-outliers` |
| **Preprocessing** | `alleleflux-qc`, `alleleflux-eligibility`, `alleleflux-metadata` |
| **Statistics** | `alleleflux-lmm`, `alleleflux-cmh`, `alleleflux-two-sample-paired`, `alleleflux-single-sample` |
| **Evolution** | `alleleflux-dnds-from-timepoints` |
| **Visualization** | `alleleflux-plot-trajectories`, `alleleflux-track-alleles`, `alleleflux-terminal-nucleotide` |
| **Accessory** | `alleleflux-create-mag-mapping`, `alleleflux-add-bam-path`, `alleleflux-list-mags` |

To list all available tools:

```bash
alleleflux tools
```

For a complete reference, see [CLI Reference](../reference/cli_reference.md).

## Next steps

- [Quickstart](quickstart.md) -- Run your first analysis in minutes
- [Overview](overview.md) -- Understand the AlleleFlux pipeline
- [Input Preparation](../usage/input_preparation.md) -- Prepare your data files

## Details

### Main dependencies

AlleleFlux depends on the following major packages (installed automatically):

| Package | Purpose |
|---------|---------|
| `snakemake` >= 8.0 | Workflow orchestration |
| `pysam` | BAM file processing |
| `pandas`, `numpy` | Data manipulation |
| `scipy`, `statsmodels` | Statistical tests and LMM |
| `rpy2` | R integration for CMH tests |
| `biopython` | Sequence parsing (Prodigal genes) |
| `matplotlib`, `seaborn` | Visualization |
| `tqdm` | Progress bars |
| `click`, `questionary` | CLI interface |

For the complete list, see [`pyproject.toml`](https://github.com/MoellerLabPU/AlleleFlux/blob/main/pyproject.toml).

### Cluster executor plugins

Snakemake 8.x introduced a new plugin-based executor architecture. AlleleFlux installs two executor plugins for cluster execution: `snakemake-executor-plugin-slurm`, used by the preferred SLURM profile `slurm_profile_native/`, and `snakemake-executor-plugin-cluster-generic`, used by the fallback profile `slurm_profile/` (see [Running on HPC Clusters](../usage/running_workflow.md#running-on-hpc-clusters-slurm)).
