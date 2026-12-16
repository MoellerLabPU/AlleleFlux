# Running the Workflow

This page shows how to start an AlleleFlux run, check on it, and restart it if it stops. The usual way is one command: `alleleflux run --config config.yml`. The run can use your own computer, or send each step to a SLURM cluster (SLURM is the job scheduler on many shared computing clusters). AlleleFlux uses Snakemake, a workflow manager, to run the steps in the right order and to skip steps that are already done.

What a run does, step by step: see [The steps of a run](#the-steps-of-a-run).

## Run on your computer

1. Write a config file. Start from the template and change the parts you need (see [Change the analysis settings](#change-the-analysis-settings)).
2. Preview the run with `alleleflux run --config config.yml --dry-run`. It lists the jobs and runs nothing.
3. Start the run:

```bash
alleleflux run --config config.yml
```

`alleleflux run` starts Snakemake for you and passes on the resource settings.

### Common options

```bash
# Specify threads and memory for local execution
alleleflux run --config config.yml --threads 16 --memory 64G

# Use a cluster profile for HPC execution
alleleflux run --config config.yml --profile slurm_profile_native/

# Dry run to see what would be executed
alleleflux run --config config.yml --dry-run

# Unlock a stuck working directory after a crash
alleleflux run --config config.yml --unlock

# Pass additional Snakemake arguments
alleleflux run --config config.yml -- --forceall --reason
```

Everything after a bare `--` goes to Snakemake. To run Snakemake yourself instead, see [Run Snakemake directly](#run-snakemake-directly).

## Running on HPC Clusters (SLURM)

On a cluster, each step runs as its own SLURM job. You switch this on with a profile: a folder of settings that tells Snakemake how to submit jobs.

1. Copy the bundled native profile into your working folder.
2. Edit `slurm_profile_native/config.yaml` to match your cluster.
3. Run with `--profile`.

```bash
# Copy the bundled native SLURM profile
cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile_native ./

# Edit slurm_profile_native/config.yaml to match your cluster
# Then run with the profile
alleleflux run --config config.yml --profile ./slurm_profile_native
```

AlleleFlux ships two SLURM profiles. Use the native one. The cluster-generic one is a fallback.

| Profile | Executor plugin | Use |
|---|---|---|
| `slurm_profile_native/` | `snakemake-executor-plugin-slurm` | Preferred |
| `slurm_profile/` | `snakemake-executor-plugin-cluster-generic` | Fallback |

Both plugins are installed with AlleleFlux.

Either profile submits each job to SLURM separately. Each job gets the resource settings from your config file (`resources.threads_per_job`, `resources.mem_per_job`, `resources.time`); see [Set threads, memory and time](#set-threads-memory-and-time).

What each profile sets, where the job logs go, and how to add an account or a partition: see [SLURM Profile Setup](#slurm-profile-setup).

For other schedulers (PBS, SGE, LSF), create a custom Snakemake profile following the [Snakemake documentation](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles).

## Change the analysis settings

All settings live in one YAML config file. A working config needs every section of the template (`alleleflux/smk_workflow/config.template.yml`), so start from the template and change only what you need. The wizard writes one for you. It asks for your paths and main settings, then writes all options of the template:

```bash
alleleflux init-config --output config.yml
```

The parts you usually change look like this. Keep the template's other sections, such as `dnds` and `resources`, in the file:

```yaml
run_name: "my_analysis"

analysis:
  data_type: "longitudinal"
  use_significance_tests: true
  use_lmm: true                 # Linear mixed models: only when each replicate appears in both groups
  use_cmh: true
  timepoints_combinations:
    - earlier: pre
      later: post
  groups_combinations:
    - treatment: "treatment"
      control: "control"

input:
  fasta_path: "/path/to/reference.fa"
  prodigal_path: "/path/to/genes.fna"
  metadata_path: "/path/to/metadata.tsv"
  gtdb_path: "/path/to/gtdbtk.tsv"
  mag_mapping_path: "/path/to/mag_mapping.tsv"

output:
  root_dir: "/path/to/output"

quality_control:
  min_sample_num: 4
  breadth_threshold: 0.1
  coverage_threshold: 1.0
  disable_zero_diff_filtering: false

statistics:
  filter_type: "t-test"
  p_value_threshold: 0.05
```

Every setting is described in the [Configuration Reference](../reference/configuration.md).

### Choose single or longitudinal data

`data_type` is the most important setting:

- `longitudinal`: the same subjects are sampled at two or more timepoints.
- `single`: groups are compared at one timepoint. Results go to a `single_timepoint/` folder.

```yaml
# For studies with multiple timepoints per subject
analysis:
  data_type: "longitudinal"
  timepoints_combinations:
    - earlier: pre
      later: post
  groups_combinations:
    - treatment: "treatment"
      control: "control"

# For cross-sectional studies (one timepoint)
analysis:
  data_type: "single"
  timepoints_combinations:
    - timepoint: baseline
  groups_combinations:
    - treatment: "disease"
      control: "healthy"
```

Group names and timepoint labels must not contain an underscore (`_`).

### Switch statistical tests on or off

```yaml
analysis:
  use_significance_tests: true  # Two-sample and single-sample tests
  use_lmm: true                 # Linear mixed models: only when each replicate appears in both groups
  use_cmh: true                 # Cochran-Mantel-Haenszel tests
```

| Setting | Turns on |
|---|---|
| `use_significance_tests` | Two-sample tests (paired and unpaired) and single-sample tests |
| `use_lmm` | Linear mixed models (LMM). Use only when each replicate appears in both groups. |
| `use_cmh` | Cochran-Mantel-Haenszel (CMH) tests. These need R. |

What each test does: see [What each statistical test does](#what-each-statistical-test-does). The methods and score formulas are in the [Statistical Tests Reference](../reference/statistical_tests.md).

### Set quality control thresholds

Quality control (QC) decides which samples are good enough for each MAG (metagenome-assembled genome).

```yaml
quality_control:
  breadth_threshold: 0.1        # Minimum fraction of genome covered (0-1)
  coverage_threshold: 1.0       # Minimum average read depth
  min_sample_num: 4             # Minimum samples per group for statistical tests
  disable_zero_diff_filtering: false  # Keep constant positions if true
```

:::{tip}
- Start with `breadth_threshold: 0.1` (10% coverage); increase for high-coverage data
- Use `min_sample_num: 4` as a minimum; more replicates improve statistical power
- Set `disable_zero_diff_filtering: false` to focus on variable positions (recommended)
:::

Read filtering during profiling and the statistics settings: see [Read filtering during profiling](#read-filtering-during-profiling) and [Statistics preprocessing settings](#statistics-preprocessing-settings).

## Set threads, memory and time

Set the resources for each job in the `resources` section of your config:

```yaml
resources:
  threads_per_job: 16           # Threads allocated per job
  mem_per_job: "8G"             # Memory per job (formats: "8G", "100G", "102400M")
  time: "24:00:00"              # Wall time limit (HH:MM:SS)
  retries: 2                    # Retries per failed job (0 = none)
  mem_step: "4G"                # Memory added per retry: 8G -> 12G -> 16G
  time_step: "4:00:00"          # Time added per retry: 24h -> 28h -> 32h
```

How these values are used:

- **On your computer**: Snakemake uses `threads_per_job` to decide how many jobs fit within the `--threads` limit. For example, with `--threads 16` and `threads_per_job: 4`, up to 4 jobs run at once. Keep `mem_per_job` low enough to avoid out-of-memory errors.
- **On a SLURM cluster**: the values are passed to `sbatch` as `--cpus-per-task`, `--mem` and `--time`. SLURM allocates resources per node, so you can set higher values.

To give one step more memory or time than the others, see [Per-Rule Resource Overrides](#per-rule-resource-overrides).

## Check a run

### Preview the jobs before running

`--dry-run` lists the jobs a run would start, without running any of them:

```bash
# See what rules would be executed
alleleflux run --config config.yml --dry-run

# With Snakemake directly, add --reason to see why each rule will run
snakemake --snakefile <snakefile_path> --configfile config.yml -n --reason
```

Use it to check that a config change gives the jobs you expect before a full run.

### Follow the progress

While the run goes, Snakemake prints its progress in the terminal:

- **Rule names and wildcards**: which step is running, for which MAG, timepoints and groups
- **Job counts**: how many jobs are done and how many are left
- **Timestamps**: when each line was written, so you can see how long steps take

### Find the logs

```bash
# Check Snakemake's execution summary
snakemake --snakefile <snakefile_path> --configfile config.yml --summary

# List Snakemake log files (in the working directory, set with --working-dir; default: where you ran the command)
ls .snakemake/log/

# View the most recent log
less .snakemake/log/$(ls -t .snakemake/log/ | head -1)
```

`alleleflux run` also writes its own log, `alleleflux_{timestamp}.log`, and the settings it ran with, `config_runtime_{timestamp}.yml`, into `output.root_dir`.

On a cluster, each SLURM job has its own log file; see [SLURM Profile Setup](#slurm-profile-setup) for where.

## Resume or re-run

### Resume a run that stopped

If a run stops (a crash, `Ctrl+C`, or a cluster time limit), run the same command again:

```bash
alleleflux run --config config.yml --threads 16
```

Snakemake tracks finished steps through the timestamps of their output files. It skips every step whose output files already exist and are newer than their inputs, and goes on from where it stopped.

### Unlock the working directory

If the run was killed hard (for example `kill -9` or a node failure), Snakemake may leave a lock behind. The next run then stops with an error like:

```
Error: Directory cannot be locked. ...
```

Unlock the directory:

```bash
alleleflux run --config config.yml --unlock
```

Then run the pipeline again as normal.

### Re-run on the same data with new settings

:::{tip}
**Re-running on the same data?** Set `input.reuse_from` to a completed run's data-type
output dir to skip re-profiling, QC, and the allele-frequency cache — only the
group-dependent tail re-runs. This works standalone (add a comparison, change statistics,
recover a crash) and also powers null/permutation runs. See
[Artifact Reuse and Null Runs](artifact_reuse_and_null_runs.md).
:::

### Force steps to run again

To run a step again, along with every step after it that uses its results:

```bash
# Rerun a specific rule
alleleflux run --config config.yml -- --forcerun allele_analysis

# Rerun everything from scratch
alleleflux run --config config.yml -- --forceall

# Rerun and see the reason each job is triggered
alleleflux run --config config.yml -- --forceall --reason
```

:::{note}
`--forcerun` marks the specified rule's outputs as outdated, causing Snakemake to regenerate them and all dependent downstream outputs. Use this when you have changed parameters that affect a specific step but the input files have not changed.
:::

## Find the results

The main output folders:

```text
{root_dir}/
└── {data_type}/                    # "single_timepoint" or "longitudinal"
    ├── profiles/                   # Per-sample allele profiles
    ├── inputMetadata/              # Per-MAG sample metadata
    ├── QC/                         # Quality control metrics
    ├── eligibility_table_*.tsv     # MAG eligibility per test
    ├── allele_analysis/            # Allele frequency analysis
    ├── significance_tests/         # Statistical test results
    │   ├── two_sample_unpaired_*/
    │   ├── two_sample_paired_*/
    │   ├── single_sample_*/
    │   ├── lmm_*/
    │   └── cmh_*/
    ├── scores/                     # Parallelism & divergence scores
    │   ├── intermediate/           #   Per-MAG raw scores
    │   └── processed/
    │       ├── combined/           #   MAG-level & taxonomic summaries
    │       └── gene_scores_*/      #   Gene-level scores (use_gene_scores: True)
    ├── outlier_genes/              # Outlier gene detection (experimental, off by default)
    └── dnds_analysis/              # dN/dS results
```

The full tree and the file formats are in the [Output Files Reference](../reference/outputs.md).

## Troubleshooting

### Locked working directory

If the run was interrupted, the working directory may be locked. You will see:

```
Error: Directory cannot be locked. Please make sure that no other Snakemake process
is trying to create the same files in the following directory: ...
```

**Fix:**

```bash
alleleflux run --config config.yml --unlock
```

### rpy2 or R errors

The CMH tests need R. Common errors:

**`ModuleNotFoundError: No module named 'rpy2'`** -- Install rpy2 in your environment:

```bash
pip install rpy2
```

**`RRuntimeError: Error in library(tidyr) : there is no package called 'tidyr'`** -- Install the R `tidyr` package:

```bash
R -e "install.packages('tidyr', repos='https://cloud.r-project.org')"
```

**`R_HOME` not set** -- Make sure R is on your `PATH` and `R_HOME` is set:

```bash
R --version
# If using conda, the environment.yml includes R dependencies automatically
```

### Jobs run out of memory

**What you see**: jobs end with `Killed`, `MemoryError`, or the SLURM state `OUT_OF_MEMORY`.

**Fix**: give each job more memory in the config:

```yaml
resources:
  mem_per_job: "32G"
```

Or give more memory only to the steps that need it:

```yaml
resources_override:
  allele_analysis:
    mem_per_job: "64G"
  dnds_from_timepoints:
    mem_per_job: "200G"
```

On your own computer, also run fewer jobs at once to use less memory in total:

```bash
alleleflux run --config config.yml --threads 4 --memory 32G
```

### No MAGs eligible for tests

**What you see**: the run ends quickly with no statistical test output files, or the log says `No eligible MAGs found`.

Look at the eligibility table to see why MAGs were left out:

```bash
column -t -s $'\t' output/longitudinal/eligibility_table_pre_post-treatment_control.tsv
```

**Common causes and fixes:**

| Cause | Fix |
|-------|-----|
| `breadth_threshold` is too high for your coverage | Lower to `0.05` or `0.01` |
| `min_sample_num` exceeds your number of replicates | Reduce to match your smallest group size |
| BAM paths in metadata are incorrect or files are missing | Verify paths with `head metadata.tsv` and check files exist |
| Contig names in BAM don't match reference FASTA | Ensure BAM was aligned to the same FASTA specified in config |

### Missing or empty output files

**What you see**: expected output files are not created, or they exist but are empty (0 bytes).

```bash
# Check Snakemake logs for errors (in the working directory)
ls .snakemake/log/
less .snakemake/log/$(ls -t .snakemake/log/ | head -1)

# Check SLURM job logs (native profile)
ls slurm_logs/

# Check SLURM job logs (cluster-generic profile)
ls logs/<run_name>/
```

**Common causes:**

- An earlier step did not write a file that a later step needs. Look for errors in the earlier steps.
- The MAG had no positions passing the QC filters. Try a lower `coverage_threshold` or `breadth_threshold`.
- A worker process crashed without a clear message. Look for `ERROR` lines in the log files.

### Prodigal gene IDs do not match the contigs

**What you see**: dN/dS analysis gives no results, or gene scores are empty.

Prodigal (the gene finder) must have been run on the same combined FASTA you give as the reference:

```bash
# Check that gene headers match contig names in the reference
grep ">" prodigal_genes.fna | head -5
grep ">" combined_mags.fasta | head -5
# Gene headers should start with contig IDs from the FASTA
```

### Config errors at the start

**What you see**: the run stops at once with a configuration error.

```bash
# Compare your config with the shipped template
cp $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/config.template.yml config_template.yml
diff config.yml config_template.yml
```

Make sure the required keys are there (`input.fasta_path`, `input.metadata_path`, `input.mag_mapping_path`) and that `data_type` matches the form of your `timepoints_combinations`.

### SLURM jobs fail

**What you see**: jobs are submitted but fail with SLURM errors.

```bash
# Check SLURM job status
sacct -j <job_id> --format=JobID,State,ExitCode,MaxRSS,Elapsed

# Common SLURM states:
# TIMEOUT     -> Increase resources.time
# OUT_OF_MEMORY -> Increase resources.mem_per_job
# FAILED      -> Check the job's log file: slurm_logs/ (native profile)
#                or logs/ (cluster-generic profile)
```

If jobs fail with `TIMEOUT`, give them more time:

```yaml
resources:
  time: "48:00:00"
```

### Get help

- Check the [FAQ](../reference/faq.md) for common questions
- Open a [GitHub issue](https://github.com/MoellerLabPU/AlleleFlux/issues) with your error log
- Include `alleleflux info` output and the full error traceback

## Details

### The steps of a run

AlleleFlux is a single Snakemake pipeline that performs:

1. **Profiling**: Process BAM files to extract allele frequencies for each MAG
2. **Quality Control**: Filter samples based on coverage breadth and depth
3. **Eligibility**: Determine which MAGs qualify for each statistical test
4. **Analysis**: Analyze allele frequencies across samples
5. **Statistical Testing**: Run appropriate tests based on your experimental design
6. **Scoring**: Calculate parallelism and divergence scores
7. **Outlier Detection** (experimental, off by default): Identify genes with exceptionally high scores
8. **dN/dS Analysis**: Calculate evolutionary rates for genes under selection

The pipeline automatically manages dependencies between these steps using Snakemake checkpoints.

### Run Snakemake directly

You can also run Snakemake yourself, for more control:

```bash
# Find the Snakefile location
alleleflux info

# Run Snakemake directly
snakemake \
    --snakefile $(python -c "from alleleflux.workflow import get_snakefile; print(get_snakefile())") \
    --configfile /path/to/config.yml \
    --cores 16
```

### SLURM Profile Setup

**Native profile (preferred).** `slurm_profile_native/` uses the `snakemake-executor-plugin-slurm` executor. To set it up:

1. Copy the profile to your working directory:

   ```bash
   cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile_native ./
   ```

2. Edit `slurm_profile_native/config.yaml` if needed. Key settings include:

   ```yaml
   executor: slurm
   jobs: 300                    # Max concurrent SLURM jobs
   max-jobs-per-second: 10      # Submission rate limit
   latency-wait: 60             # Seconds to wait for output files on a shared file system
   scheduler: greedy            # Snakemake's greedy job scheduler (fast on very large workflows)
   keep-going: True             # Continue with independent jobs if one fails
   rerun-incomplete: True       # Rerun jobs that were incomplete
   restart-times: 2             # Fallback retry count; each rule sets its own from resources.retries
   slurm-jobname-prefix: "alleleflux"   # Every job is named alleleflux_<run id>
   slurm-logdir: "slurm_logs"   # One log file per job, kept for successful jobs too
   default-resources:           # Safety net only; every rule sets its own resources
     - mem_mb=20000
     - runtime=120min
   ```

   The profile names no SLURM account and no partition. The executor uses the account of your earlier SLURM jobs (it asks `sacct`) and SLURM uses the cluster's default partition. To set them, add `- slurm_account="your_account"` or `- slurm_partition="your_partition"` under `default-resources`.

3. Run with the profile:

   ```bash
   alleleflux run --config config.yml --profile ./slurm_profile_native
   ```

SLURM job logs are written to `slurm_logs/` in your working directory: one folder per rule (`rule_<rule>/`), then one per set of wildcards, with one `<job id>.log` per job. The profile keeps every log and never deletes old ones (`slurm-keep-successful-logs: True`, `slurm-delete-logfiles-older-than: -1`).

**Cluster-generic profile (fallback).** `slurm_profile/` uses the `snakemake-executor-plugin-cluster-generic` executor, which runs an `sbatch` command written in the profile:

```bash
cp -r $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/slurm_profile ./
alleleflux run --config config.yml --profile ./slurm_profile
```

Its key settings are `jobs: 100`, `latency-wait: 60`, `restart-times: 3` (again a fallback for the rules' own retries), `keep-going: True` and `rerun-incomplete: True`. The `sbatch` command passes `--cpus-per-task={threads}`, `--mem={resources.mem_mb}` and `--time={resources.time}`; edit `cluster-generic-submit-cmd` in `slurm_profile/config.yaml` to add an account or a partition. Job logs are written to `logs/{run_name}/{date}/{rule}/` in your working directory, one `.out` file per job.

**Time limits under the two profiles.** Each rule that runs as a cluster job gives its time limit in two forms, `time` (HH:MM:SS, read by the cluster-generic profile) and `runtime` (minutes, read by the native profile), so the same workflow runs under both.

### Per-Rule Resource Overrides

Override the resources of single rules in the `resources_override` section:

```yaml
resources_override:
  profile:
    threads_per_job: 8
    mem_per_job: "16G"
    time: "08:00:00"
  allele_analysis:
    mem_per_job: "32G"
  statistical_tests:
    threads_per_job: 4
    mem_per_job: "64G"
    time: "12:00:00"
  dnds_from_timepoints:
    threads_per_job: 1
    mem_per_job: "200G"
    time: "48:00:00"
```

### What each statistical test does

**Between-group tests** compare allele frequencies between two groups (for example treatment and control):

- **Two-sample unpaired** (t-test, Mann-Whitney U): For independent samples from different individuals
- **Two-sample paired** (paired t-test, Wilcoxon signed-rank): For matched samples from the same individuals
- **LMM** (Linear Mixed Models): For repeated measures with subject-level random effects
- **CMH** (Cochran-Mantel-Haenszel): For stratified categorical analysis controlling for replicates

**Within-group tests** look at change inside one group:

- **Single-sample** (one-sample t-test and Wilcoxon signed-rank test): within one group, tests whether the replicates' allele-frequency changes differ from zero
- **LMM across time**: Within-group temporal changes with random effects
- **CMH across time**: Within-group categorical changes over time

See the [Statistical Tests Reference](../reference/statistical_tests.md) for the methods and the score formulas.

### Read filtering during profiling

These settings decide which reads and bases count when allele counts are taken from the BAM files:

```yaml
profiling:
  min_base_quality: 30          # Phred score cutoff (30 = 99.9% accuracy)
  min_mapping_quality: 2        # MAPQ score cutoff
  ignore_orphans: false         # Include unpaired reads
  ignore_overlaps: true         # Avoid double-counting overlapping read pairs
```

### Statistics preprocessing settings

These settings filter positions before the tests and set the significance threshold:

```yaml
statistics:
  filter_type: "t-test"          # "t-test", "wilcoxon", or "both"
  preprocess_between_groups: true # Filter positions before between-group tests
  preprocess_within_groups: true  # Filter positions before within-group tests
  max_zero_count: 4              # Max zero-frequency samples per position
  p_value_threshold: 0.05        # Significance threshold
  fdr_group_by_mag_id: false     # Apply FDR per-MAG (true) or genome-wide (false)
  min_positions_after_preprocess: 1  # Min positions to proceed with analysis
```

For every setting, see the [Configuration Reference](../reference/configuration.md).
