# CLI Reference

AlleleFlux ships a main `alleleflux` command plus console scripts that power the Snakemake workflow. Most users only need `alleleflux run`; the other tools are available for advanced or ad‑hoc use.

## Main commands

The `alleleflux` command has four subcommands: `run`, `init-config`, `info` and `tools`. `alleleflux --version` (or `-v`) prints the installed version.

### `alleleflux run` — execute the workflow

Run the complete AlleleFlux workflow: profiling, quality control, eligibility filtering, allele frequency analysis, statistical tests and scoring.

```bash
alleleflux run --config config.yml [options] [-- <extra snakemake args>]
```

#### Arguments

| Option | Default | Description |
|--------|---------|-------------|
| `-c, --config` | (required) | Path to the AlleleFlux configuration YAML. |
| `-w, --working-dir` | `.` | Working directory for the workflow. |
| `-j, --jobs` | no limit | Max concurrent jobs; without it Snakemake schedules by `--threads`. Local runs only (ignored with `--profile`). |
| `-t, --threads` | all CPU cores | Total threads available. Local runs only (ignored with `--profile`). |
| `-m, --memory` | no limit | Total memory available, e.g. `64G`, `128GB`, `65536M`. Local runs only (ignored with `--profile`). |
| `-p, --profile` | none | Snakemake profile directory for cluster execution (e.g. SLURM). |
| `-n, --dry-run` | off | Plan the jobs without running them. |
| `--unlock` | off | Unlock the working directory (removes stale locks). |
| `--snakemake-args` | none | Extra Snakemake arguments as one quoted string, e.g. `'--forceall --reason'` (same as passing them after `--`). |

#### Examples

```bash
# Run with a config file
alleleflux run --config config.yml

# Run with limited resources
alleleflux run --config config.yml --threads 16 --memory 64G

# Dry run to see what would be executed
alleleflux run --config config.yml --dry-run

# Run with SLURM profile
alleleflux run --config config.yml --profile slurm_profile/

# Force rerun all jobs with reasoning
alleleflux run --config config.yml -- --forceall --reason

# Run with specific working directory
alleleflux run --config config.yml --working-dir /path/to/workdir
```

#### Notes

- Pass additional Snakemake flags either after `--` (no quotes needed) or as one quoted string to `--snakemake-args`.
- With `--profile`, the `--jobs`, `--threads` and `--memory` options are ignored and the profile handles resource scheduling.
- See [Running the Workflow](../usage/running_workflow.md) for detailed scheduling instructions.

### `alleleflux init-config` — create a config

Create a new AlleleFlux configuration file. Without `--template` the command asks for the settings one at a time (the first question is where to save the file, with `--output` as the suggested answer) and then writes the file.

```bash
alleleflux init-config [--template] [--output alleleflux_config.yml]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--template` | off | Print a template config to stdout instead of asking questions. |
| `--output` | `alleleflux_config.yml` | Output configuration file path. |

#### Examples

```bash
# Interactive mode (prompts for settings)
alleleflux init-config

# Print template to stdout
alleleflux init-config --template

# Interactive mode with custom output file
alleleflux init-config --output my_alleleflux_config.yml

# Save template to file
alleleflux init-config --template > my_template.yml
```

### `alleleflux info` — show install paths

Show the version, the installation path and the location of the bundled files. Useful for debugging installation issues.

```bash
alleleflux info
```

### `alleleflux tools` — list console scripts

List all console scripts grouped by category. The sections below follow the same categories.

```bash
alleleflux tools [--category {Analysis,Experimental,Preprocessing,Summary,Statistics,Evolution,Accessory,Visualization}]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `-c, --category` | none (every category) | Show the tools of one category only. |

#### Examples

```bash
# List all tools
alleleflux tools

# List only Analysis tools
alleleflux tools --category Analysis

# List Preprocessing tools
alleleflux tools --category Preprocessing
```

## Console scripts by stage

These are invoked automatically by the workflow but can be run manually for testing or custom tasks. Run any script with `--help` for full arguments. A CPU count shown as "all available" defaults to the number of CPUs of the machine.

---

## Analysis tools

### `alleleflux-profile` — profile BAM files into per-MAG allele tables

Extract base-level coverage and allele information from aligned BAM files.

```bash
alleleflux-profile --bam_path BAM --fasta_path FASTA --prodigal_fasta GENES \
  --mag_mapping_file MAPPING --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--bam_path` | Path to sorted BAM file. |
| `--fasta_path` | Path to the reference FASTA file used for the alignment. |
| `--prodigal_fasta` | Path to Prodigal predicted genes (DNA FASTA). |
| `--mag_mapping_file` | Tab-separated file mapping contigs to MAGs, with columns `mag_id` and `contig_id`. |
| `--output_dir` | Output directory for profiles. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--cpus` | all available | Number of processors to use. |
| `--sampleID` | from the BAM file name | Sample identifier (overrides the one taken from the BAM file name). |
| `--min-base-quality` | 30 | Minimum base quality score to include a base in the pileup. |
| `--min-mapping-quality` | 2 | Minimum mapping quality score to include a read in the pileup. |
| `--no-ignore-orphans` | off (orphans are ignored) | Include orphan reads (reads without a properly paired mate). |
| `--no-ignore-overlaps` | off (overlaps are ignored) | Do not ignore overlapping read segments (may double-count). |
| `--log-level` | `INFO` | Logging level (`DEBUG`, `INFO`, `WARNING`, `ERROR`, `CRITICAL`). |

#### Output

Creates `{output_dir}/{sampleID}/{sampleID}_{mag_id}_profiled.tsv.gz` with columns:
- `contig`: Contig identifier
- `position`: 0-based genomic position
- `ref_base`: Reference base at position
- `total_coverage`: Read coverage, equal to `A + C + G + T`
- `A`, `C`, `G`, `T`: Base counts (ambiguous `N` calls are not counted; positions with no A/C/G/T read are not written)
- `gene_id`: Overlapping gene identifier (if any)

A MAG with no position left to write gets no file.

#### Examples

```bash
# Basic profiling
alleleflux-profile --bam_path sample_1.bam --fasta_path reference.fa \
  --prodigal_fasta genes.fna --mag_mapping_file mag_mapping.tsv \
  --output_dir profiles/

# With custom sample ID and resource limits
alleleflux-profile --bam_path sample_1.bam --fasta_path reference.fa \
  --prodigal_fasta genes.fna --mag_mapping_file mag_mapping.tsv \
  --output_dir profiles/ --sampleID sample_1 --cpus 8

# Stricter quality filtering
alleleflux-profile --bam_path sample_1.bam --fasta_path reference.fa \
  --prodigal_fasta genes.fna --mag_mapping_file mag_mapping.tsv \
  --output_dir profiles/ --min-base-quality 35 --min-mapping-quality 10
```

---

### `alleleflux-cache-allele-freq` — build the per-timepoint allele-frequency cache

Stage 1 of the allele-frequency step: compute per-sample allele frequencies for one MAG at one timepoint, from the samples that passed QC, and write them to a Parquet cache file. The workflow writes one cache per MAG and timepoint, `allele_freq_cache/{timepoint}/{mag}_{timepoint}_allele_frequency.parquet`.

```bash
alleleflux-cache-allele-freq --magID MAG --qc_file QC_TSV --output_path PARQUET \
  [--timepoint TIMEPOINT] [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--magID` | Required | MAG ID to process. |
| `--qc_file` | Required | This MAG's QC table of this timepoint (`QC/QC_{timepoint}/{mag}_QC.tsv`). One table: a cache is one MAG at one timepoint. |
| `--timepoint` | — | Timepoint label to keep from the QC table (its `time` column). Required for `longitudinal` data; not used for `single` data. |
| `--data_type` | `longitudinal` | `longitudinal`: QC rows are filtered to `--timepoint`; `single`: every QC-passing sample is loaded. |
| `--output_path` | Required | Destination Parquet file. Read by `alleleflux-allele-freq` and by the across-time CMH and LMM tests. |
| `--cpus` | all available | Worker processes for loading profiles in parallel. |
| `--allow_empty` | off | When the MAG has no QC-passing sample at this timepoint (a header-only QC table included), write a cache with the normal columns and zero rows plus a header-only sidecar, log a warning and exit 0. Without the flag that case is an error. A sample that passed QC but whose profile cannot be read is always an error. |

The five site-depth filter flags are listed in [Site-depth filter flags](#site-depth-filter-flags) below.

#### Output

The Parquet cache at `--output_path` and, next to it, a sidecar named after it with `_site_depth_filter.tsv` in place of `.parquet` (what the site-depth filter did, per sample). `alleleflux-site-filter-summary` gathers the sidecars of a run.

---

### Site-depth filter flags

`alleleflux-cache-allele-freq` is the step that turns raw profiles into per-site counts, so it alone takes the per-site depth filter flags; the workflow passes them from the `quality_control.site_depth_filter` config block. The per-site tools after it (pairwise ANI, baseline presence, gene de novo, dN/dS, terminal nucleotide, allele tracking) read the cache it writes, so the filter is applied exactly once.

| Argument | Default | Description |
|----------|---------|-------------|
| `--disable_site_depth_filter` | off | Do not apply the filter; profiles are used as-is. |
| `--site_depth` | 0 | Minimum depth at a site after zeroing low counts; 0 = no floor (MIDAS2 uses 5). |
| `--site_ratio` | 3.0 | Drop a site when its depth divided by the sample's mean coverage over covered positions (QC's `average_coverage`) exceeds this. |
| `--min_allele_reads` | 0 | A base count must exceed this to count toward the site's depth; 0 = every read counts (MIDAS2 uses 2). |
| `--zero_low_counts` | off | MIDAS2 behaviour: at kept positions, base counts not exceeding `--min_allele_reads` are set to zero for everything downstream. Off = kept positions keep their original counts. |

---

### `alleleflux-allele-freq` — allele-frequency changes per MAG

Stage 2 of the allele-frequency step: compute allele-frequency differences for one MAG from one or two cache files written by `alleleflux-cache-allele-freq`.

```bash
alleleflux-allele-freq --magID MAG --cache_files CACHE [CACHE] --output_dir DIR [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--magID` | Required | MAG ID to process. |
| `--cache_files` | Required | This MAG's cache file(s): two for `longitudinal` data (one per timepoint), one for `single` data. |
| `--data_type` | `longitudinal` | `single` or `longitudinal`. |
| `--groups` | — | Keep only these groups before computing differences. Use it when the cache holds groups outside this comparison. |
| `--permuted_metadata` | — | Permuted metadata TSV of a null run: each sample's group is taken from this sheet (joined on `sample_id`) before the differences are computed, so the real run's cache is reused with the permuted labels. |
| `--disable_zero_diff_filtering` | off | Skip the filtering step. Single: keep positions where every nucleotide frequency is constant. Longitudinal: keep positions where the summed frequency difference across all samples is zero. |
| `--save_archival_changes` | off | Also write `{mag}_allele_frequency_changes.parquet`, the per-subject difference table with both timepoints' frequencies and coverages. No workflow step reads it; off by default to save memory and disk. |
| `--output_dir` | Required | Output directory. |

#### Output

- Longitudinal: `{mag}_allele_frequency_changes_mean.parquet` (mean differences per contig, gene, position, replicate and group) and, unless filtering is disabled, `{mag}_allele_frequency_changes_no_zero-diff.parquet`.
- Single: `{mag}_allele_frequency_single.parquet` (per-base frequencies) and, unless filtering is disabled, `{mag}_allele_frequency_no_constant.parquet`.

---

### `alleleflux-scores` — significance scores per MAG or taxon

Group a p-value table by MAG (or by a taxonomic level) and, for each test, count the sites, the sites with a p-value below `--pValue_threshold`, and their percentage.

```bash
alleleflux-scores --pValue_table PVALUES --gtdb_taxonomy TAXONOMY \
  --mag_mapping_file MAPPING [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--pValue_table` | Required | Table with p-values. |
| `--gtdb_taxonomy` | Required | GTDB-Tk taxonomy file (`gtdbtk.bac120.summary.tsv`). |
| `--mag_mapping_file` | Required | Tab-separated file mapping contigs to MAGs, with columns `mag_id` and `contig_id`. |
| `--group_by_column` | `MAG_ID` | Column to group by: `MAG_ID`, `domain`, `phylum`, `class`, `order`, `family`, `genus` or `species`. |
| `--pValue_threshold` | 0.05 | p-value threshold. |
| `--out_fPath` | — | Output file. Without it the table is written next to the p-value table. |

#### Examples

```bash
# Score every MAG of one test table
alleleflux-scores --pValue_table MAG_001_two_sample_paired.tsv.gz \
  --gtdb_taxonomy gtdbtk.bac120.summary.tsv --mag_mapping_file mag_mapping.tsv \
  --out_fPath MAG_001_score.tsv

# Group by phylum with a stricter threshold
alleleflux-scores --pValue_table MAG_001_two_sample_paired.tsv.gz \
  --gtdb_taxonomy gtdbtk.bac120.summary.tsv --mag_mapping_file mag_mapping.tsv \
  --group_by_column phylum --pValue_threshold 0.01 --out_fPath phylum_score.tsv
```

---

### `alleleflux-taxa-scores` — scores per taxonomic level

Group a MAG score table by a taxonomic level and compute new scores, keeping the higher-level taxonomy columns.

```bash
alleleflux-taxa-scores --input_df MAG_SCORES --group_by_column LEVEL --out_fPath OUTPUT
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input_df` | Required | The input table. |
| `--group_by_column` | `genus` | Taxonomic level to group by: `domain`, `phylum`, `class`, `order`, `family`, `genus` or `species`. |
| `--out_fPath` | — | Output TSV path. Give it explicitly. |

---

### `alleleflux-gene-scores` — scores per gene

Calculate a significance score for each gene from a p-value table.

```bash
alleleflux-gene-scores --pValue_table PVALUES --output_dir DIR [--prefix PREFIX] [--pValue_threshold 0.05]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--pValue_table` | Required | Table with p-values. |
| `--pValue_threshold` | 0.05 | p-value threshold. |
| `--output_dir` | Required | Output directory. |
| `--prefix` | `sample` | Prefix of the output file names. |

Writes `{prefix}_gene_scores_combined.tsv`, `{prefix}_gene_scores_individual.tsv` and `{prefix}_gene_scores_overlapping.tsv`.

---

### `alleleflux-cmh-scores` — CMH-specific score aggregation

Compute differential significance scores from CMH results for one MAG, focused on one of two timepoints. See also `alleleflux-cmh` for running CMH tests.

```bash
alleleflux-cmh-scores (--combined-file CMH | --tp1-file CMH_1 --tp2-file CMH_2) \
  --tp1-name TP1 --tp2-name TP2 --focus TP --gtdb_taxonomy TAXONOMY --mag_id MAG [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--combined-file` | — | CMH output holding both timepoints; it must have a `timepoint_analyzed` column with values matching `--tp1-name` and `--tp2-name`. Give either this or `--tp1-file` with `--tp2-file`. |
| `--tp1-file` | — | CMH output for timepoint 1. |
| `--tp2-file` | — | CMH output for timepoint 2 (needed with `--tp1-file`). |
| `--tp1-name` | Required | Name of timepoint 1. |
| `--tp2-name` | Required | Name of timepoint 2. |
| `--focus` | Required | Timepoint to consider for differential significance; must match `--tp1-name` or `--tp2-name`. |
| `--gtdb_taxonomy` | Required | GTDB-Tk taxonomy file (`gtdbtk.bac120.summary.tsv`). |
| `--mag_id` | Required | MAG ID to process. |
| `--threshold` | 0.05 | p-value threshold for significance. |
| `--out_fPath` | `CMH_score.tsv` | Output file path. |

---

## Strain turnover and baseline presence tools

These are listed under Analysis by `alleleflux tools`. See the [Strain Turnover and Baseline Presence guide](../usage/strain_turnover_analysis.md) for what these compute and how they chain.

### `alleleflux-pairwise-ani` — conANI / popANI between sample pairs of one MAG

```bash
alleleflux-pairwise-ani --mag MAG --cache_dir DIR --qc_files QC [QC ...] \
  --fasta FASTA --mag_mapping MAPPING --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--mag` | MAG identifier. |
| `--cache_dir` | The run's `allele_freq_cache/` directory. Per-sample counts are read from the cache (QC-passing samples, site-depth-filtered), never from raw profiles. A QC-passing sample missing from an existing cache file stops the run; one whose timepoint has no cache file is skipped with a warning. |
| `--qc_files` | Per-MAG QC TSV(s), one per timepoint (`QC/QC_{timepoint}/{mag}_QC.tsv`); samples that passed in any of them are compared. The workflow passes the timepoints the MAG is tested at. |
| `--fasta` | Reference FASTA. |
| `--mag_mapping` | MAG-to-contig mapping TSV (`mag_id`, `contig_id`). |
| `--output_dir` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--groups` | every group in the QC tables | Compare only samples of these groups. The workflow passes the groups of `groups_combinations`, so samples that are in the QC tables only as baseline witnesses (`cohort_witnesses: sheet`) never enter a pair. |
| `--min_cov` | 5 | Reads required in **both** samples for a position to be compared; 1 disables the depth gate. |
| `--min_freq` | 0.05 | Minimum read fraction for an allele to count as present (popANI only). |
| `--fdr` | 1e-6 | Tolerated per-position probability that sequencing error explains an allele (popANI only). |
| `--min_base_quality` | 30 | Phred floor the profiles were built with; sets the error model. |
| `--pairs` | `within_subject` | `all`, `within_subject` (every same-subject pair) or `transitions` (same-subject pairs matching `--transitions`). |
| `--transitions` | — | `EARLIER:LATER` pairs for `--pairs transitions`, e.g. `pre:end`. |
| `--store_snp_locations` | `within_subject` | Which pairs also get per-position SNP rows: `none`, `within_subject`, `all`. |

#### Output

`{mag}_pairwise_ani.tsv` (one row per pair: `compared_bases_count`, `percent_genome_compared`, `consensus_SNPs`, `population_SNPs`, `conANI`, `popANI`, `min_cov`, and each sample's subject, group, time and replicate) and `{mag}_pairwise_ani_samples.tsv`.

---

### `alleleflux-strain-turnover` — per-subject strain verdicts for one MAG

```bash
alleleflux-strain-turnover --mag MAG --pair_table TSV --output_dir DIR \
  --transitions EARLIER:LATER [EARLIER:LATER ...] [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--mag` | MAG identifier. |
| `--pair_table` | This MAG's `{mag}_pairwise_ani.tsv` from `alleleflux-pairwise-ani`. |
| `--output_dir` | Output directory. |
| `--transitions` | Transitions to call, e.g. `pre:end` or `pre:mid pre:end`. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--min_compared` | 0.1 | Minimum fraction of the genome compared for a verdict; below it both verdicts are `<NA>`. |
| `--pop_threshold` | 0.99999 | popANI below this = `strain_replacement`. |
| `--con_threshold` | 0.999 | conANI below this = `dominant_strain_change`. |

#### Output

`{mag}_strain_turnover.tsv` (one row per subject × transition) and `{mag}_turnover_rollup.tsv` (counts per group × transition).

---

### `alleleflux-replacement-classification` — roll strain verdicts up to one row per MAG

```bash
alleleflux-replacement-classification --turnover_dir DIR --output_path TSV \
  [--min_voters 8] [--vote_rule majority] [--tie not_replaced] [--replicate_rule average]
```

| Argument | Description |
|----------|-------------|
| `--turnover_dir` | Directory of `{mag}_strain_turnover.tsv` files from `alleleflux-strain-turnover`. |
| `--output_path` | Output TSV: one row per MAG × group × transition × metric, subject block and replicate block side by side. |
| `--min_voters` | Fewest subjects (or replicates) with a verdict needed for any yes/no call (default 8). Below it the flags are blank and `strain_status` reads `too_few_voters` or `no_voters`. |
| `--vote_rule` | When a checked key counts as replaced: `majority` (default: more than half the voters changed), `any` (at least one did), or `all` (every one did). |
| `--tie` | With `--vote_rule majority`, what exactly half the voters changing means for `strain_status`: `not_replaced` (default), `replaced`, or `unresolved` (its own status, `tie`). |
| `--replicate_rule` | How the subjects of one replicate become its single vote in the replicate block: `average` (default: mean conANI / popANI of the subjects with a verdict, against the metric's threshold), `any` (one changed subject is enough), or `majority` (more than half). |

---

### `alleleflux-rising-origin` — standing vs de novo for the alleles that rose

```bash
alleleflux-rising-origin --rising_dir DIR --output_dir DIR \
  [--classification TABLE [TABLE ...]] [--strain_metric METRIC] [--status_column COLUMN]
```

Reads every `*_baseline_presence_rising.tsv` in `--rising_dir` and counts, per comparison × group, the rising alleles in each origin category.

| Argument | Default | Description |
|----------|---------|-------------|
| `--rising_dir` | required | Folder of rising tables (`baseline_presence/`). |
| `--output_dir` | required | Output directory. |
| `--classification` | — | `replacement_classification.tsv` table(s), one per voter floor (`min_voters`). When given, de novo in a replaced MAG becomes `new_strain` and the summary is split by floor and strain class. |
| `--strain_metric` | `dominant_strain_change` | Classification metric (`dominant_strain_change` = conANI; `strain_replacement` = popANI, stricter). |
| `--status_column` | `strain_status_replicates` | Verdict column: `strain_status_replicates` (replicates vote) or `strain_status` (subjects vote). |
| `--cluster_window_bp` | `1000` | Cluster rule: two de novo alleles on the same contig that rose in the same group are neighbours when at most this many bp apart (any age); neighbours chain into blocks. |
| `--max_de_novo_neighbours` | `0` | Cluster rule: a de novo allele with more than this many de novo neighbours becomes a `block_event`, never an independent de novo mutation; 0 keeps only lone alleles as de novo. |
| `--turnover_dir` | — | Folder of `{mag}_strain_turnover.tsv` tables (`alleleflux-strain-turnover`): the per-subject strain verdicts the carrier gate reads for each allele's carriers. |
| `--strain_gate` | `carrier` | Which strain verdict decides whether a de novo allele stands: `carrier` = the allele's own carriers (needs `--turnover_dir`); `group` = the across-replicate vote (needs `--classification`); `both` = the stricter of the two; `none` = no strain gate. Both verdicts are written to every row whenever given. See [Outputs](outputs.md#rising-origin). |
| `--min_determined_carriers` | `3` | Carrier gate: carriers with a per-subject verdict needed before their strain is called; fewer → `strain_undetermined`. |

Outputs `rising_origin_alleles.tsv` and `rising_origin_summary.tsv`; see [Outputs](outputs.md).

---

### `alleleflux-gene-de-novo` — gene-level de novo accumulation for one comparison

```bash
alleleflux-gene-de-novo --comparison LABEL --cache_dir DIR --allele_analysis_dir DIR \
  --metadata TSV --prodigal_fasta FNA --fasta FASTA --mag_mapping TSV --output_dir DIR \
  --min_cages N --significance_level ALPHA [--strain_gate carrier --turnover_dir DIR] [options]
```

For every MAG with a mean-change table in `--allele_analysis_dir`: the letters whose cage-average share rose are the candidates; each is judged per cage with the site-level de novo rules (presence rule, baseline scope, cluster rule within the cage, carrier strain gate); the counted events are filed by gene and divided by the readable bases of the gene in that cage (subjects sampled at both timepoints, at least `--min_cov` reads at both); then Test A (gene vs its genome, per group) and Test B (gene between the groups). Each test reports an exact p-value (the result) and two second opinions (`chi2`, `f`), each with a Benjamini-Hochberg q-value. See [Outputs](outputs.md#gene-level-de-novo-accumulation) and [Which p-value to read](../usage/gene_de_novo_analysis.md#which-p-value-to-read).

| Argument | Default | Description |
|----------|---------|-------------|
| `--comparison` | required | `{earlier}_{later}-{group_a}_{group_b}`, e.g. `pre_post-treatment_control`. |
| `--cache_dir` | required | The run's `allele_freq_cache/` (QC-passing samples, site-filtered). |
| `--allele_analysis_dir` | required | The comparison's allele analysis folder: one `{mag}_allele_frequency_changes_mean.parquet` per MAG = the MAGs analysed. |
| `--metadata` | required | Sample sheet (`sample_id, subjectID, group, time[, replicate, collection_date]`). |
| `--prodigal_fasta` | required | Prodigal gene file (`.fna`). |
| `--fasta` | required | Reference FASTA (contig lengths). |
| `--mag_mapping` | required | MAG-to-contig mapping (`mag_id, contig_id`). |
| `--output_dir` | required | Output directory. |
| `--min_cages` | required | Cages per group a gene needs before it is tested (`quality_control.min_sample_num`). |
| `--significance_level` | required | The level the q-values are read against (`statistics.p_value_threshold`). The between-group test corrects only over the genes whose best possible p-value is at or below this level divided by Tarone's factor K (a bar stricter than the level itself); the other tested genes read `out_of_reach`. |
| `--turnover_dir` | — | `{mag}_strain_turnover.tsv` tables; required by `--strain_gate carrier`. |
| `--baseline_scope` | `cohort` | As `alleleflux-baseline-presence`: `individual`, `own_group`, `comparison` or `cohort`. |
| `--witness_timepoints`, `--witness_groups`, `--pre_treatment_timepoints` | no restriction / no split | As `alleleflux-baseline-presence` (below): which sheet samples outside the comparison are read as baseline witnesses under the dated `cohort` scope, and which timepoints were sampled before treatment began. With the last one, a rise whose carrying witnesses were all sampled after treatment began reads `first_seen_after_treatment_began` in `origin`; it is never an event. |
| `--cluster_window_bp` | `1000` | Cluster rule: de novo alleles within this many bp on one contig **in one cage** are neighbours. |
| `--max_de_novo_neighbours` | `0` | More de novo neighbours than this → `block_event`. |
| `--strain_gate` | `carrier` | `carrier` (the event's own carriers' turnover verdicts; needs `--turnover_dir`) or `none`. |
| `--min_determined_carriers` | `1` | Carrier gate floor; fewer carriers with a verdict → `strain_undetermined`. |
| `--block_rule` | `exclude` | `exclude` (blocks not counted) or `once` (one event per block row). |
| `--min_gene_covered_fraction` | `0.0` | A cage enters a gene only when at least this fraction of it is readable there. |
| `--fdr_group_by_mag_id` | off | Benjamini-Hochberg per MAG instead of over every gene of the comparison. |
| `--min_cov` / `--min_freq` / `--fdr` / `--min_base_quality` | `5` / `0.05` / `1e-6` / `30` | The presence rule, as pairwise ANI and baseline presence. |
| `--cpus` | all available | Worker processes. |

---

### `alleleflux-baseline-presence` — was each significant allele present at baseline?

```bash
alleleflux-baseline-presence --run_dir DIR --comparison LABEL --test_type TYPE \
  --cache_dir DIR --metadata TSV --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--run_dir` | Run root holding `p_value_summary/` and `significance_tests/`. |
| `--comparison` | Comparison label, e.g. `pre_end-treatment_control`. |
| `--test_type` | Row filter within the summary, spelled exactly as the file does (`two_sample_paired_tTest`, `two_sample_paired_Wilcoxon`, `LMM_abs`, ...). |
| `--cache_dir` | The run's `allele_freq_cache/` directory. Verdicts are read from the cache (QC-passing samples only, site-filtered), never from raw profiles; a sample with no rows in a MAG's cache did not pass QC for that MAG and gets no rows. |
| `--metadata` | Sample metadata TSV (`sample_id`, `subjectID`, `group`, `time`[, `replicate`]). |
| `--output_dir` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--summary` | `two_sample_paired` | Summary family: `two_sample_paired`, `two_sample_unpaired`, `single_sample`, `lmm`, `lmm_across_time`. CMH is not offered (no per-base p-value). |
| `--threshold_column` | `q_value` | `q_value` or `min_p_value`. |
| `--threshold` | 0.05 | Significance cutoff. |
| `--baseline_scope` | `cohort` | What "absent at baseline" is judged against: `individual` = the carrier subjects' own earlier samples; `own_group` = every earlier sample of the site's own group (within-group tests only: `single_sample`, `lmm_across_time`; an error with any other family); `comparison` = every earlier sample of both groups; `cohort` = every QC-passing sample of the run, any group, any timepoint, collected before the first carrier sample (needs `collection_date`, `YYYY-MM-DD`, for every sample in the metadata: a partly dated sheet is an error; with no dates at all "before" means an earlier timepoint label and a warning is logged). |
| `--witness_timepoints` | any timepoint of the sheet | `cohort` scope only: a sample **outside** the comparison is read as a baseline witness only when its timepoint is one of these. The workflow passes every timepoint it built allele-frequency caches at (`analysis.baseline_presence.cohort_witnesses` decides which). The comparison's own samples are always read. |
| `--witness_groups` | any group of the sheet | `cohort` scope only: the same for the sample's group. The workflow passes every group it built QC and caches for. |
| `--pre_treatment_timepoints` | no split | `cohort` scope on a fully dated sheet only: the timepoints sampled **before** treatment began. An allele a pre-treatment witness carried is `standing_variation`; one that only witnesses at other timepoints carried is `first_seen_after_treatment_began`. An error under any other scope, on a sheet without a date for every sample, or for a label that is no timepoint of the samples read. See [Three labels](../usage/strain_turnover_analysis.md#three-labels-pre_treatment_timepoints). |
| `--turnover_dir` | — | Strain-turnover outputs; adds a `strain_background` column. |
| `--mags` | all | Restrict to these MAG ids. |
| `--min_cov` | 5 | Reads at a position before any verdict (1 = off). |
| `--min_freq` | 0.05 | Presence frequency floor. |
| `--fdr` | 1e-6 | Null-model false-discovery rate. |
| `--min_base_quality` | 30 | Base quality assumed by the null model. |
| `--cpus` | all available | Worker processes. |

The command takes no site-depth filter flags: it reads the allele-frequency cache, which `alleleflux-cache-allele-freq` already filtered (see [Site-depth filter flags](#site-depth-filter-flags)). A position the filter removed reads as `not_covered` for that sample.

#### Output

`{comparison}_{family}_{statistic}_baseline_presence.tsv.gz` (long: one row per site × allele × sample) `..._summary.tsv` (one row per site × allele) and `..._rising.tsv` (one row per site × allele × group the allele rose in; see [Outputs](outputs.md)). Column names use the comparison's own timepoint labels.

---

## Experimental tools

:::{warning}
**Experimental, off by default.** `alleleflux-outliers`, `alleleflux-regional-contrast` and `alleleflux-regional-contrast-summary` are not validated. The workflow runs them only when `analysis.use_outlier_detection` (outliers, which also needs `use_gene_scores: True`) or `analysis.use_regional_contrast` (regional contrast) is set to `True`; both are `False` in the shipped config template. Interpret their results with care.
:::

### `alleleflux-outliers` — flag outlier genes (experimental)

**Experimental, off by default.** Find genes whose score stands out from their MAG's score, using Binomial and Poisson distributions.

```bash
alleleflux-outliers --mag_file MAG_SCORES --mag_id MAG --gene_file GENE_SCORES --out_fPath OUTPUT
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--mag_file` | Required | File with the MAG scores. |
| `--mag_id` | Required | MAG ID to keep from `--mag_file`. |
| `--gene_file` | Required | File with the gene scores. |
| `--out_fPath` | Required | Output table path. |

---

### `alleleflux-regional-contrast` — gene / window contrast between groups (experimental)

**Experimental, off by default.** Detect genes or sliding windows with differential allele-frequency evolution between a treatment and a control group across paired hosts. See [Regional Contrast Analysis](../usage/regional_contrast_analysis.md).

```bash
alleleflux-regional-contrast --input MEAN_CHANGES --output_dir DIR \
  --treatment_group GROUP --control_group GROUP [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input` | Required | Mean allele-frequency-changes table of one MAG, written by `alleleflux-allele-freq`. |
| `--output_dir` | Required | Output directory. |
| `--prefix` | `regional_contrast` | Output file-name prefix. |
| `--treatment_group` | Required | Value in the `group` column that marks the treatment group. |
| `--control_group` | Required | Value in the `group` column that marks the control group. |
| `--mode` | `gene` | Region type(s) to analyse: `gene`, `window` or `both`. |
| `--window_size` | 1000 | Width in bp of the non-overlapping windows. Sites are assigned to tiles [1,W], [W+1,2W], ... |
| `--agg_method` | `median` | How site scores are summarised within a region: `median`, `mean` or `trimmed_mean`. |
| `--trim_fraction` | 0.1 | Fraction cut from each tail (`trimmed_mean` only). |
| `--min_informative_sites` | 5 | Minimum number of sites present in the input per region (counted as rows, not as non-zero scores; a region where every site scores 0 still passes). 0 disables. |
| `--min_informative_fraction` | 0.0 | Minimum informative fraction of the region length (0.0 disables). |
| `--min_replicates` | 4 | Minimum number of replicates (hosts) a region needs to enter the statistical test output; regions with fewer are dropped before testing and FDR correction. |
| `--use_fisher` | off | Also compute Fisher combined p-values from percentile-derived empirical p-like values (secondary, exploratory). |

Writes `{prefix}_per_host_region.tsv.gz`, `{prefix}_region_summary.tsv` and one `{prefix}_{region_type}_region_summary.tsv` per region type of `--mode`.

---

### `alleleflux-regional-contrast-summary` — combine regional contrast results (experimental)

**Experimental, off by default.** Gather the per-MAG regional contrast summaries and apply Benjamini-Hochberg FDR correction across all MAGs. Produces one table for gene regions and one for window regions.

```bash
alleleflux-regional-contrast-summary --input-dir DIR --outdir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input-dir` | Required | Directory with the per-MAG summary files `{mag_id}_regional_contrast_{gene\|window}_region_summary.tsv`. |
| `--outdir` | Required | Output directory (created if absent). |
| `--prefix` | `region_contrast_summary` | Prefix of the output file names. |
| `--region-types` | `gene window` | Region type(s) to process. |

Writes `{prefix}_{region_type}_region_summary.tsv` per region type that has data.

---

## Preprocessing tools

### `alleleflux-metadata` — build MAG metadata from profiles

Generate MAG metadata files from sample profiles and sample sheet. The workflow runs it once per **single timepoint** (not per comparison), into `inputMetadata/inputMetadata_{timepoint}/`.

```bash
alleleflux-metadata --rootDir PROFILES_DIR --metadata SHEET --outDir DIR \
  --groups GROUP [GROUP ...] [--timepoints TIMEPOINT [TIMEPOINT ...]] [--data_type TYPE]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--rootDir` | Required | The `profiles/` directory (one sub-folder per sample). |
| `--metadata` | Required | Sample metadata TSV (`sample_id`, `subjectID`, `group`, `bam_path`; optional `time`, `replicate`). All values are read as text exactly as written (`007` stays `007`); blank identifier cells are an error. |
| `--outDir` | Required | Output directory. |
| `--groups` | Required | One or more groups to keep. Every group given is written to the files; which two are compared is decided later by `alleleflux-eligibility`. |
| `--timepoints` | — | Timepoints to keep. Required for longitudinal data (one or more; the workflow passes exactly one). At most one for single data. |
| `--data_type` | `longitudinal` | `single` or `longitudinal`. |

#### Output

One `{mag}_metadata.tsv` per MAG that has a profile under `--rootDir`, listing its samples at the requested timepoint(s) and groups, plus `summary_mag_index.tsv`. A MAG with no such sample gets a file with the header and no rows. The command stops with an error when **no** MAG has a sample for the request.

---

### `alleleflux-qc` — quality control on profiles

Perform coverage and breadth QC on MAG profiles. The workflow runs it once per **single timepoint**, on that timepoint's metadata folder, into `QC/QC_{timepoint}/`.

```bash
alleleflux-qc --rootDir METADATA_DIR --fasta FASTA --mag_mapping_file MAPPING \
  --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--rootDir` | A metadata folder written by `alleleflux-metadata` (its `*_metadata.tsv` files; every MAG of the folder is processed). |
| `--fasta` | Reference FASTA with the contigs (MAG sizes). |
| `--mag_mapping_file` | Contig-to-MAG mapping TSV (`mag_id`, `contig_id`). |
| `--output_dir` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--breadth_threshold` | 0.1 | Minimum breadth of coverage (0-1). |
| `--coverage_threshold` | 1 | Minimum `average_coverage_including_zeros` (summed depth / genome size). |
| `--data_type` | `longitudinal` | Analysis type: `single` or `longitudinal`. |
| `--cpus` | all available | Number of processors. |

#### Output

The tables hold per-sample facts only. Which subjects are readable at both timepoints of a comparison, and the replicate counts per group, are worked out by `alleleflux-eligibility`. A MAG whose metadata file is header-only gets a `{mag_id}_QC.tsv` with the header and no rows; a folder in which every metadata file is header-only is an error.

Creates `{mag_id}_QC.tsv`, one row per sample, with the sample metadata, `genome_size`, and:

- `breadth`, `breadth_threshold_passed`, `breadth_fail_reason`: fraction of the genome with at least one read, and the breadth check
- `average_coverage`: mean depth over the **covered** positions only (summed depth / number of positions with at least one read). This is the reference the per-site depth filter divides by (see `quality_control.site_depth_filter` in the config); it is computed once here and read from this table downstream.
- `average_coverage_including_zeros`: summed depth / genome size, with uncovered positions counted as zero. This is the number `--coverage_threshold` tests (`coverage_threshold_passed`, `coverage_fail_reason`).
- `median_coverage`, `median_coverage_including_zeros`, `coverage_std`, `coverage_std_including_zeros`, `length_weighted_coverage`: further depth statistics (the `_including_zeros` ones treat uncovered positions as zero)

The two averages answer different questions: a genome with a handful of very deep positions can have a high `average_coverage` and a near-zero `average_coverage_including_zeros`, and it is the latter that decides whether the sample is kept.

#### Examples

```bash
# QC of one timepoint's metadata folder
alleleflux-qc --rootDir inputMetadata/inputMetadata_pre/ --fasta reference.fa \
  --mag_mapping_file mag_mapping.tsv --output_dir QC/QC_pre/

# Custom thresholds
alleleflux-qc --rootDir inputMetadata/inputMetadata_pre/ --fasta reference.fa \
  --mag_mapping_file mag_mapping.tsv --output_dir QC/QC_pre/ \
  --breadth_threshold 0.2 --coverage_threshold 5.0
```

---

### `alleleflux-eligibility` — generate MAG eligibility tables

Create the eligibility table of one comparison from its per-timepoint QC folders. The command works out the pairing itself: which subjects passed QC at both timepoints, how many replicates each tested group then has, and how many replicates the two groups share (see [Outputs](outputs.md#eligibility-table) for a worked example).

```bash
alleleflux-eligibility --qc_dirs QC_DIR [QC_DIR] --output_file OUTPUT \
  --groups GROUP1 GROUP2 [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--qc_dirs` | Required | QC folders holding the `*_QC.tsv` files, one folder per timepoint of the comparison: exactly two for longitudinal data (`QC/QC_pre QC/QC_post`), exactly one for single data. |
| `--output_file` | Required | Output eligibility file path. |
| `--min_sample_num` | 4 | Minimum number of replicates required per group. |
| `--data_type` | `longitudinal` | Analysis type: `single` or `longitudinal`. |
| `--groups` | — | The two tested groups. The QC folders cover every group of the run; replicates and paired replicates are counted over these two only. Without it, the groups found in each MAG's rows are used and a MAG is left out unless there are exactly two. |
| `--permuted_metadata` | — | Permuted metadata TSV of a null run: each sample's group is taken from this sheet before anything is counted. |

#### Output

Creates eligibility table with columns:
- `MAG_ID`: MAG identifier
- `replicates_per_group_*`, `paired_replicates_per_group_*`: the counts behind the flags, one column per tested group
- `unpaired_test_eligible`: Eligible for unpaired tests
- `paired_test_eligible`: Eligible for paired tests
- `single_sample_eligible_*`: Per-group single-sample eligibility

Every MAG must have a QC table in every folder given (header-only when it has no sample at that timepoint); a missing table is an error.

---

### `alleleflux-preprocess-between-groups` — filter sites before the between-group tests

Filter the sites of one MAG's mean-changes table with t-test and/or Wilcoxon checks before the between-group tests.

```bash
alleleflux-preprocess-between-groups --mean_changes_fPath MEAN_CHANGES \
  --output_fPath OUTPUT --mag_id MAG [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--mean_changes_fPath` | Required | Mean changes table. |
| `--output_fPath` | Required | Output file. |
| `--mag_id` | Required | MAG ID being processed. |
| `--p_value_threshold` | 0.05 | Significance level of the filter. |
| `--data_type` | `longitudinal` | `single` or `longitudinal`. |
| `--filter_type` | `t-test` | `t-test`: remove a site if the t-test p ≥ the level; `wilcoxon`: if the Wilcoxon p ≥ the level; `both`: if both are non-significant; `either`: if at least one is non-significant. |
| `--cpus` | all available | Number of processors. |
| `--min_positions` | 1 | Minimum number of eligible positions after filtering for the MAG to stay eligible. |
| `--min_sample_num` | 4 | Minimum number of samples per group (unpaired) or shared replicates (paired) per position. |
| `--status_dir` | — | Where to write the `{mag_id}_preprocessing_status.json` status file. Without it, the status file goes next to the output. |

---

### `alleleflux-preprocess-within-group` — filter sites before the within-group tests

Drop the positions of one MAG and group where too many replicates show no change at all.

```bash
alleleflux-preprocess-within-group --df_fPath MEAN_CHANGES --mag_id MAG \
  --group GROUP --output_dir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--df_fPath` | Required | Mean changes table. |
| `--max_zero_count` | 4 | Maximum number of replicates per position whose `nucleotide_diff_mean` values are all zero; positions with more are removed. |
| `--mag_id` | Required | MAG ID to process. |
| `--group` | Required | Group to process. |
| `--output_dir` | Required | Output directory. |
| `--min_positions` | 1 | Minimum number of eligible positions after filtering for the MAG to stay eligible. |
| `--min_sample_num` | 4 | Minimum number of samples a position needs to stay eligible. |
| `--status_dir` | — | Where to write the `{mag_id}_{group}_preprocessing_status.json` status file. Without it, the status file goes to `--output_dir`. |

Writes `{mag_id}_{group}_allele_frequency_changes_mean_zeros_processed.tsv.gz`.

---

### `alleleflux-preprocessing-eligibility` — gather preprocessing status files

Build a preprocessing eligibility table from the `*_preprocessing_status.json` files written by the two preprocessing tools above.

```bash
alleleflux-preprocessing-eligibility --status_dir DIR --output_file OUTPUT \
  --preprocess_type {between_groups,within_groups} [--groups GROUP [GROUP ...]]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--status_dir` | Required | Directory with the preprocessing status JSON files. |
| `--output_file` | Required | Output eligibility table (TSV). |
| `--preprocess_type` | Required | `between_groups` or `within_groups`. |
| `--groups` | none | Group names (required for `within_groups`). |
| `--min_positions` | 1 | Minimum number of positions after filtering for eligibility. |

---

### `alleleflux-permute-metadata` — shuffle group labels for a null run

Shuffle the group labels of a metadata TSV to build a null (control) run: swap `--swaps` pairs of units, keeping the group sizes, within each `--block` when one is given. See [Artifact Reuse and Null Runs](../usage/artifact_reuse_and_null_runs.md).

```bash
alleleflux-permute-metadata --input SHEET --output PERMUTED_SHEET [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input` | Required | Input metadata TSV. |
| `--output` | Required | Where to write the permuted metadata TSV. |
| `--unit` | `subjectID` | The column of the unit that is assigned to a group and relabelled by the swap. Each value must belong to one group only. Use `subjectID` for independent subjects, or the cage/plot column when subjects share a single-group unit. |
| `--block` | — | Optional matched-pair column to swap within. Each block must hold exactly two units (one per group); a swap flips one block. Without it the swap is global, which needs exactly two groups in scope. |
| `--groups` | — | Restrict the permutation to these two groups; other groups are left untouched. Without it the whole sheet is permuted. |
| `--swaps` | half the available pairs | Number of unit pairs to swap (one unit from each group per swap); with `--block`, the number of blocks to flip. |
| `--seed` | 42 | Random seed. |

#### Examples

```bash
# Swap half of the subjects between two groups
alleleflux-permute-metadata --input metadata.tsv --output metadata_permuted.tsv \
  --groups treatment control --seed 1
```

---

## Summary tools

### `alleleflux-p-value-summary` — summarize p-values across tests

Gather the test results of one comparison and add FDR-corrected `q_value`s, one table per test family.

```bash
alleleflux-p-value-summary --input-dir DIR --timepoints LABEL --groups LABEL --outdir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input-dir` | Required | Directory holding the sub-folders of test results. |
| `--timepoints` | Required | One timepoint label to include, e.g. `pre_post` or `pre`. |
| `--groups` | Required | The group-pair label of the one comparison to summarize, e.g. `treatment_control`. Comparisons are never pooled (that would also pool their FDR). |
| `--test-types` | `two_sample_unpaired two_sample_paired lmm lmm_across_time cmh cmh_across_time single_sample` | Test types to include. |
| `--p-value-threshold` | 0.05 | Kept for reference; not used to drop sites (every site enters the FDR correction). |
| `--outdir` | Required | Output directory. |
| `--prefix` | `p_value_summary` | Prefix of the output file names. |
| `--fdr-group-by-mag-id` | off | Apply the FDR correction separately for each MAG, in addition to test type and group analyzed. |

Writes `{prefix}_{test family}_{timepoints}-{groups}.tsv`, e.g. `p_value_summary_two_sample_paired_pre_post-treatment_control.tsv`.

---

### `alleleflux-significant-sites-summary` — roll up significant sites per MAG

Summarize a run's `p_value_summary` tables: per test and group, how many sites of each MAG are significant, and a per-site table with each significant site's gene.

```bash
alleleflux-significant-sites-summary --input-dir p_value_summary/ --outdir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input-dir` | Required | A run's `p_value_summary/` directory (searched recursively). |
| `--outdir` | Required | Output directory (created if absent). |
| `--q-threshold` | 0.05 | Significance cutoff on the `q_value` column. |
| `--p-threshold` | 0.05 | Raw-p cutoff for the cell-stats `n_sig_p` / `pct_sig_p` columns. Does not affect the significant-site tables. |
| `--drop-empty` | `none` | Prune the cell-stats table: drop comparisons and/or test columns with no significant site anywhere (`none`, `comparisons`, `tests`, `both`). |
| `--cpus` | all available | Number of parallel workers (one file per worker at a time). |
| `--prefix` | `significant_sites` | Prefix of the output file names. |

Writes `{prefix}_mag_counts_long.tsv`, `{prefix}_mag_counts_pivot.tsv`, `{prefix}_sig_sites.tsv` and `{prefix}_mag_cell_stats_long.tsv`.

---

### `alleleflux-site-filter-summary` — what the site-depth filter removed, run-wide

```bash
alleleflux-site-filter-summary --cache_dir RUN/allele_freq_cache --output site_depth_filter_summary.tsv
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--cache_dir` | Required | The run's `allele_freq_cache/` directory (one sub-folder per timepoint). |
| `--output` | Required | Run-level TSV; the rollup is written next to it with the suffix `_by_mag.tsv`. |

Run automatically by the workflow once every cache job has finished (local rule `site_depth_filter_summary`, outputs under `site_depth_filter/`); also usable by hand. Stacks every `*_site_depth_filter.tsv` sidecar the cache jobs wrote into one table (one row per sample × MAG × timepoint) and writes a per-MAG × timepoint rollup next to it as `<output stem>_by_mag.tsv` with `n_samples`, `mean_of_mean_coverage`, `mean_of_mean_coverage_after_filter`, `sites_removed_high_total`, `sites_covered_total` and `fraction_removed_high`. Fails loudly when the directory holds no sidecars.

---

## Statistical test tools

### `alleleflux-cmh` — Cochran-Mantel-Haenszel stratified test

Run CMH tests on raw allele counts, stratified by replicate, using R's `mantelhaen.test`.

```bash
alleleflux-cmh --input_df INPUT [INPUT ...] --mag_id MAG --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--input_df` | Input allele frequency table(s). Several files are concatenated; files ending in `.parquet` are read as Parquet, others as TSV. For single-timepoint data the preprocessed table can be given here. |
| `--mag_id` | MAG ID to process. |
| `--output_dir` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--groups` | — | Keep only these groups (use it when the input holds groups outside this comparison). |
| `--preprocessed_df` | — | Filtered table from preprocessing, used to select positions. Needed only for `longitudinal` or `across_time` data. |
| `--min_sample_num` | 4 | Minimum number of strata (replicates) required. |
| `--data_type` | `longitudinal` | `longitudinal` (compare the groups within each timepoint), `single` (compare two groups at one timepoint) or `across_time` (compare one group across timepoints). |
| `--group` | — | `across_time` only: the group to analyze. |
| `--permuted_metadata` | — | Permuted metadata TSV of a null run: group labels are taken from this sheet (joined on `sample_id`) right after loading, before any filtering or testing. |
| `--cpus` | all available | Number of processors. |

#### Output

`{mag_id}_cmh.tsv.gz`, or `{mag_id}_cmh_across_time_{group}.tsv.gz` with `--data_type across_time`. See [Outputs](outputs.md) for the columns.

#### Examples

```bash
# Between groups, two timepoints
alleleflux-cmh --input_df MAG_001_pre.parquet MAG_001_post.parquet \
  --preprocessed_df MAG_001_preprocessed.tsv.gz --groups treatment control \
  --mag_id MAG_001 --output_dir cmh_results/

# One group across timepoints
alleleflux-cmh --input_df MAG_001_pre.parquet MAG_001_post.parquet \
  --preprocessed_df MAG_001_preprocessed.tsv.gz --data_type across_time \
  --group treatment --mag_id MAG_001 --output_dir cmh_results/ --cpus 16
```

---

### `alleleflux-lmm` — linear mixed models

Run linear mixed-effects models on allele frequency data.

```bash
alleleflux-lmm --input_df INPUT [INPUT ...] --mag_id MAG --output_dir DIR [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--input_df` | Required | Input table(s): allele frequency tables (`single`, `across_time`) or the mean changes table (`longitudinal`). Several files are concatenated; files ending in `.parquet` are read as Parquet, others as TSV. |
| `--mag_id` | Required | MAG ID to process. |
| `--output_dir` | Required | Output directory. |
| `--groups` | — | Keep only these groups (use it when the input holds groups outside this analysis). |
| `--preprocessed_df` | — | Preprocessed table used to filter positions. Only used with `--data_type across_time`. |
| `--data_type` | `longitudinal` | `longitudinal`, `single` or `across_time`. |
| `--group_to_analyze` | — | `across_time` only: the group to analyze. |
| `--input_time_format` | `column` | How time is stored in the input: `column` or `suffix`. |
| `--permuted_metadata` | — | Permuted metadata TSV of a null run: group labels are taken from this sheet (joined on `sample_id`) right after loading, before any filtering or modelling. |
| `--min_sample_num` | 4 | Minimum number of samples per group. |
| `--cpus` | all available | Number of processors. |

#### Output

`{mag_id}_lmm.tsv.gz`, or `{mag_id}_lmm_across_time_{group}.tsv.gz` with `--data_type across_time`.

---

### `alleleflux-single-sample` — within-group single-sample tests

Test, within one group, whether the mean allele-frequency change at each site differs from zero (one-sample t-test and Wilcoxon signed-rank test).

```bash
alleleflux-single-sample --df_fPath MEAN_CHANGES --mag_id MAG --group GROUP \
  --output_dir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--df_fPath` | Required | Mean changes table. |
| `--mag_id` | Required | MAG ID to process. |
| `--group` | Required | Group to test. |
| `--output_dir` | Required | Output directory. |
| `--min_sample_num` | 4 | Minimum number of replicates required. |
| `--cpus` | all available | Number of processors. |

Writes `{mag_id}_single_sample_{group}.tsv.gz`.

---

### `alleleflux-two-sample-unpaired` — unpaired two-sample tests

Compare the two groups at each site with unpaired tests (Welch's t-test and Mann-Whitney U).

```bash
alleleflux-two-sample-unpaired --input_df INPUT --mag_id MAG \
  --output_dir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input_df` | Required | Mean changes table or allele frequency table. |
| `--mag_id` | Required | MAG ID to process. |
| `--output_dir` | Required | Output directory. |
| `--min_sample_num` | 4 | Minimum number of replicates per group. |
| `--data_type` | `longitudinal` | `longitudinal` or `single`. |
| `--cpus` | all available | Number of processors. |

Writes `{mag_id}_two_sample_unpaired.tsv.gz`.

---

### `alleleflux-two-sample-paired` — paired two-sample tests

Compare the two groups at each site with paired tests on matched replicates (paired t-test and Wilcoxon signed-rank test).

```bash
alleleflux-two-sample-paired --input_df INPUT --mag_id MAG \
  --output_dir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--input_df` | Required | Mean changes table or allele frequency table. |
| `--mag_id` | Required | MAG ID to process. |
| `--output_dir` | Required | Output directory. |
| `--min_sample_num` | 4 | Minimum number of replicates per group. |
| `--data_type` | `longitudinal` | `longitudinal` or `single`. |
| `--cpus` | all available | Number of processors. |

Writes `{mag_id}_two_sample_paired.tsv.gz`.

---

## Evolution tools

### `alleleflux-dnds-from-timepoints` — calculate dN/dS ratios

Compute dN/dS (Nei-Gojobori 1986 with path averaging) for **one subject**: its earlier (ancestral) sample is compared with its later (derived) sample at the significant sites of one test, for every genome that has such sites. The workflow runs it once per subject of a dN/dS cell.

```bash
alleleflux-dnds-from-timepoints \
    --significant_sites p_value_summary/pre_post-treatment_control/p_value_summary_single_sample_pre_post-treatment_control.tsv \
    --test-type single_sample_tTest --group-analyzed treatment \
    --p_value_column q_value --p_value_threshold 0.05 \
    --ancestral_sample_id subj1_pre --derived_sample_id subj1_post \
    --ancestral_timepoint pre --derived_timepoint post \
    --cache_dir allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir dnds_analysis/pre_post/treatment/subj1 --prefix subj1
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--significant_sites` | Required | One or more per-site results tables from `alleleflux-p-value-summary`. Several tables are united: a site significant in at least one is used, once. Columns read: `mag_id`, `contig`, `position`, `gene_id`, the chosen p-value column, `test_type`, and `group_analyzed` when `--group-analyzed` is given. |
| `--mag_ids` | every genome with a significant site | Restrict the job to these genomes. |
| `--p_value_column` | `q_value` | `q_value` (FDR-corrected) or `min_p_value` (raw). |
| `--p_value_threshold` | `0.05` | A site is significant at or below this value. |
| `--test-type` | `two_sample_paired_tTest` | Keep only rows of this test (the table's `test_type` word, for example `single_sample_tTest`, `two_sample_unpaired_MannWhitney`, `CMH`, `LMM`). |
| `--group-analyzed` | none | Keep only the rows of this group (the table's `group_analyzed` column; a table without that column stops the command). Used with within-group tests. |
| `--ancestral_sample_id` | Required | Sample ID of the earlier sample. |
| `--derived_sample_id` | Required | Sample ID of the later sample. |
| `--ancestral_timepoint` | Required | Timepoint label of the earlier sample (names its cache file). |
| `--derived_timepoint` | Required | Timepoint label of the later sample (names its cache file). |
| `--cache_dir` | Required | The run's `allele_freq_cache/` directory. Per-site counts are read from the cache, never from raw profiles. |
| `--prodigal_fasta` | Required | Prodigal nucleotide FASTA with the gene sequences and coordinates. |
| `--outdir` | Required | Output directory (one sub-folder per genome is created in it). |
| `--prefix` | `ancestral_dnds` | Prefix of the output file names (the workflow passes the subject ID). |
| `--cpus` | all available | Genomes worked on at the same time. |
| `--log-level` | `INFO` | Logging level. |

A site is used only when it names exactly one gene. The command writes `{prefix}_genome_status.tsv` (one row per genome: `analysed` or `sample_not_in_cache`) and, per genome with a changed codon, the codon-event, gene, MAG and global tables. When no genome has a significant site it writes a header-only status table and an empty `no_eligible_mags` marker, and ends without an error. See [Outputs](outputs.md#dnds-analysis-outputs) for the columns and the [dN/dS Analysis Guide](../usage/dnds_analysis.md) for the method.

### `alleleflux-dnds-rollup` — gather one dN/dS cell into four tables

Gather the per-subject results of one dN/dS cell (one scope and one group) into four tables. It reads only what `alleleflux-dnds-from-timepoints` wrote; nothing is recomputed and nothing is pooled across cells.

```bash
alleleflux-dnds-rollup \
    --cell_dir dnds_analysis/pre_post/treatment \
    --subjects subj1 subj2 subj3 subj4 \
    --metadata metadata.tsv --group treatment --timepoints pre_post \
    --strain_turnover_dir strain_turnover/ \
    --out_mouse_genome dnds_analysis/pre_post/treatment/dnds_mouse_genome_pre_post_treatment.tsv \
    --out_mouse_gene dnds_analysis/pre_post/treatment/dnds_mouse_gene_pre_post_treatment.tsv \
    --out_genome dnds_analysis/pre_post/treatment/dnds_genome_pre_post_treatment.tsv \
    --out_mouse_genome_global dnds_analysis/pre_post/treatment/dnds_mouse_genome_global_pre_post_treatment.tsv
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--cell_dir` | Required | The cell's folder (`dnds_analysis/{scope}/{group}`): one sub-folder per subject. |
| `--subjects` | Required | The cell's subjects. Each must have a finished dN/dS folder with its status table; a missing one stops the command. |
| `--metadata` | Required | The run's sample sheet (the subjects' replicates are read from it). |
| `--group` | Required | The cell's group. |
| `--timepoints` | Required | The cell's timepoint pair, `{earlier}_{later}` (used for the replicates and the strain words). |
| `--strain_turnover_dir` | none | The `strain_turnover/` folder. When given, each per-subject row gets the subject's strain-background word for that genome and timepoint pair, and the genome table counts the subjects with changes per word. |
| `--out_mouse_genome` | Required | Output: one row per subject and genome (whole-gene ratio). |
| `--out_mouse_gene` | Required | Output: one row per subject, genome and gene. |
| `--out_genome` | Required | Output: one row per genome (subjects counted, median / min / max ratio). |
| `--out_mouse_genome_global` | Required | Output: one row per subject and genome (global ratio: changed codons only as the yardstick). |

See [Outputs](outputs.md#cell-tables-roll-up) for the columns.

---

## Accessory tools

### `alleleflux-create-mag-mapping` — generate MAG mapping and combined FASTA

Create the contig-to-MAG mapping file and, optionally, a combined FASTA from a folder of per-MAG FASTA files. Run it before starting the workflow. Each MAG's ID is its file name without the extension.

```bash
alleleflux-create-mag-mapping --dir MAG_DIR [--extension EXT] \
  [--output-fasta COMBINED] [--output-mapping MAPPING] [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--dir` | Required | Directory containing the MAG FASTA files. |
| `--extension` | `fa` | Exact file extension of the FASTA files (e.g. `fasta`, `fa`, `fa.gz`). |
| `--headers-unique` | `standard` | How contig headers are formatted: `standard` (each contig ID is prefixed with its MAG ID, `{mag_id}_{contig}`) or `unique` (headers are already in `MAGID_contigID` form and kept as they are). |
| `--output-fasta` | none | Path of the combined FASTA file (optional). |
| `--output-mapping` | `megamag_mapping.tsv` | Path of the mapping TSV. |
| `--output-genomes-dir` | none | Directory for individual genome files with the modified headers (optional). |
| `--sanitize-headers` | off | Replace `\|` with `_` in contig IDs (recommended for downstream compatibility). |

#### Output

- Mapping file: a TSV with columns `mag_id` and `contig_id`
- Combined FASTA (with `--output-fasta`): all contigs from all MAGs, with the new contig IDs
- With `--output-genomes-dir`: one FASTA per MAG with the new contig IDs

#### Examples

```bash
# Create mapping and combined FASTA from a directory of MAG FASTAs
alleleflux-create-mag-mapping --dir mags/ --extension fa \
  --output-fasta combined_reference.fa --output-mapping mag_mapping.tsv

# With different extension
alleleflux-create-mag-mapping --dir mags/ --extension fasta \
  --output-fasta reference.fasta --output-mapping mapping.tsv
```

---

### `alleleflux-add-bam-path` — add BAM file paths to metadata

Fill a `bam_path` column in the sample metadata by finding, for each `sample_id`, the BAM file whose name starts with it.

```bash
alleleflux-add-bam-path --metadata INPUT --output OUTPUT \
  --bam-dir DIR [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--metadata` | none (needed) | Input metadata TSV with a `sample_id` column. |
| `--output` | none (needed) | Output metadata TSV with the BAM paths. |
| `--bam-dir` | `.` | Directory to search for BAM files. |
| `--bam-extension` | `.bam` | BAM file name suffix. |
| `--drop-missing` | off | Drop rows without a matching BAM file. |

A sample whose ID matches more than one BAM file stops the command.

---

### `alleleflux-coverage-allele-stats` — mean per-position coverage across samples

Compute mean per-position coverage across samples for MAGs, from per-MAG metadata files. Two sets of statistics are given per position: over the samples where the position is covered, and over all samples with uncovered positions counted as zero.

```bash
alleleflux-coverage-allele-stats --rootDir METADATA_DIR --output_dir DIR [options]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--rootDir` | Required | Directory containing per-MAG `*_metadata.tsv` files. |
| `--output_dir` | Required | Directory for the output TSV files. |
| `--qc_dir` | — | Directory with the `*_QC.tsv` files from `alleleflux-qc`. When given, only samples that passed the breadth threshold (`breadth_threshold_passed`) are used. |
| `--cpus` | all available | Number of CPU cores. |
| `--mag_id` | — | Process only this MAG (only `{mag_id}_metadata.tsv` is read); uses less memory than processing every MAG at once. |

#### Output

One `{mag_id}_stats.tsv` per MAG in `--output_dir`.

---

### `alleleflux-list-mags` — enumerate MAG IDs

Write the IDs of the MAGs in a metadata directory, one per line, keeping only MAGs with enough samples.

```bash
alleleflux-list-mags --metadata_dir DIR --output FILE [--qc_dir DIR] [--min_samples N]
```

#### Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--metadata_dir` | Required | Directory containing `*_metadata.tsv` files. |
| `--output` | Required | Output file for the MAG list (one ID per line). |
| `--qc_dir` | — | Directory with QC files; when given, only samples that passed the breadth threshold are counted. |
| `--min_samples` | 1 | Minimum number of samples (after QC) a MAG needs to be listed. |

---

### `alleleflux-positions-qc` — QC at chosen genomic positions

Quality control on a chosen set of positions rather than the whole genome: breadth and coverage at the positions, next to the genome-wide values, per sample and per group.

```bash
alleleflux-positions-qc --metadata_dir DIR --fasta FASTA --mag_mapping_file MAPPING \
  --positions_file POSITIONS --output_dir DIR [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--metadata_dir` | Required | Directory containing `*_metadata.tsv` files (one per MAG). |
| `--fasta` | Required | FASTA file with the contigs (MAG sizes). |
| `--mag_mapping_file` | Required | Contig-to-MAG mapping TSV (`mag_id`, `contig_id`). |
| `--positions_file` | Required | TSV with columns `MAG`, `contig`, `position`: the positions to analyse. |
| `--positions_denominator` | `positions` | Denominator of the breadth and coverage at the positions: `positions` (number of positions given) or `genome` (full genome size). |
| `--data_type` | `longitudinal` | `single` or `longitudinal`. |
| `--breadth_threshold` | 0.1 | Minimum genome-wide breadth required to pass (0.0-1.0). |
| `--coverage_threshold` | 1.0 | Minimum genome-wide average coverage depth required to pass. |
| `--cpus` | all available | Number of processors. |
| `--output_dir` | Required | Output directory. |

Writes `{mag_id}_positions_QC.tsv` per MAG and the combined `ALL_MAGs_positions_QC_group_summary.tsv`, `ALL_MAGs_positions_QC_group_time_summary.tsv` and `ALL_MAGs_positions_QC_overall_summary.tsv`.

---

### `alleleflux-copy-profiles` — copy profile files for selected samples

Copy the MAG profile files of the samples chosen by group (and optionally timepoint and MAG) from `{rootDir}/profiles/{sample_id}/` to `{destination}/profiles/{sample_id}/`.

```bash
alleleflux-copy-profiles --rootDir DIR --metadata_file SHEET --destination DIR \
  --groups GROUP [GROUP ...] [--timepoints TP [TP ...]] [--mag_ids MAG [MAG ...]]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--rootDir` | Required | Root directory with a `profiles/` sub-folder holding one folder per sample. |
| `--metadata_file` | Required | Metadata TSV with `sample_id` and `group` columns. |
| `--destination` | Required | Destination root directory (its `profiles/` sub-folder is created). |
| `--groups` | Required | Groups to include, e.g. `--groups control treatment`. |
| `--timepoints` | all timepoints | Timepoints to keep. |
| `--mag_ids` | every MAG | MAG IDs to copy. |

---

## Visualization tools

### `alleleflux-plot-trajectories` — plot allele frequency trajectories

Plot allele frequency trajectories of genomic sites from a long-format frequency table.

```bash
alleleflux-plot-trajectories --input_file FILE [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--input_file` | Long-format frequency table, e.g. `{mag_id}_frequency_table.long.tsv` from `alleleflux-track-alleles`. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--value_col` | `min_p_value` | Column used to rank sites (lowest first): `min_p_value` or `q_value`. |
| `--n_sites_line` | 10 | Number of top sites for line plots (`all` or a number). |
| `--n_sites_dist` | `all` | Number of top sites for box/violin plots (`all` or a number). |
| `--n_sites_per_site` | value of `--n_sites_line` | Number of top sites for per-site plots (`all` or a number). |
| `--x_col` | `time` | X-axis column: `time` (categorical) or `day` (numeric). |
| `--x_order` | — | Order of the x-axis values (space-separated). Also a filter: only data matching these values is plotted. |
| `--plot_types` | `line` | Combined plot types: `line`, `box`, `violin` (one or more). |
| `--per_site` | off | Also draw one plot per top site, one line per subject. |
| `--output_dir` | `./plots` | Output directory. |
| `--output_format` | `png` | `png`, `pdf` or `svg`. |
| `--bin_width_days` | — | Bin width(s) in days for time binning (e.g. `10`, or `10 20 30` for a sensitivity sweep); needs a `day` column. With several widths the whole plotting pass runs once per width and each file name carries a `_bin<W>d` tag. |
| `--min_samples_per_bin` | 1 | Minimum number of valid (non-NA) samples per bin. |
| `--group_by_replicate` | off | In per-site plots, average the subjects of each replicate into one line. Needs a `replicate` column. |
| `--combined_per_replicate` | off | Also write one combined line plot per replicate to a `by_replicate/` sub-folder (same site selection, frequencies averaged within each replicate). Needs a `replicate` column. |
| `--line_alpha` | 0.8 | Line transparency (0.0 = fully transparent, 1.0 = fully opaque). |
| `--max_initial_freq` | — | Keep only sites whose frequency at the first timepoint (in `--initial_freq_group`) is at most this value (inclusive). |
| `--min_initial_freq` | — | Keep only sites whose frequency at the first timepoint (in `--initial_freq_group`) is at least this value (inclusive). |
| `--initial_freq_group` | — | Group used for the initial-frequency filter: a group name, or `both` / `all` to require the criteria in every group. Data from all groups is plotted for the sites that pass. |

#### Output

Figures in `--output_dir`: one combined figure per plot type; with `--per_site`, one figure per site; with `--combined_per_replicate`, one combined line plot per replicate under `by_replicate/`.

#### Examples

```bash
# Basic plotting
alleleflux-plot-trajectories --input_file MAG_001_frequency_table.long.tsv

# Multiple plot types with custom output
alleleflux-plot-trajectories --input_file MAG_001_frequency_table.long.tsv \
  --plot_types line box violin --output_dir results/plots/ \
  --output_format pdf

# Per-site plots for top 5 sites
alleleflux-plot-trajectories --input_file MAG_001_frequency_table.long.tsv \
  --per_site --n_sites_per_site 5 --output_format svg

# With binning and custom axis order
alleleflux-plot-trajectories --input_file MAG_001_frequency_table.long.tsv \
  --x_col day --bin_width_days 7

# Sites that start rare in the treatment group
alleleflux-plot-trajectories --input_file MAG_001_frequency_table.long.tsv \
  --x_order pre mid post --max_initial_freq 0.1 --initial_freq_group treatment
```

---

### `alleleflux-track-alleles` — track allele trajectories

Track the frequencies of predefined anchor alleles of one MAG across all samples.

```bash
alleleflux-track-alleles --mag-id MAG --anchor-file FILE --cache-dir DIR \
  --metadata META --output-dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--mag-id` | MAG identifier to process. |
| `--anchor-file` | Anchor allele file: the `{mag_id}_terminal_nucleotides.tsv` written by `alleleflux-terminal-nucleotide`. |
| `--cache-dir` | The run's `allele_freq_cache/` directory (per-sample counts are read from the cache, never from raw profiles). |
| `--metadata` | Metadata TSV with `sample_id`, `group`, `time`, `subjectID` (optional `day`, `replicate`). |
| `--output-dir` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--anchor-column` | `terminal_nucleotide_mean_freq` | Column of the anchor file used as the anchor allele: `terminal_nucleotide_mean_freq`, `terminal_nucleotide_majority_vote` or `terminal_nucleotide_freq_change`. |
| `--min-cov-per-site` | 0 | Minimum total coverage per site; sites below it are left out. |
| `--cpus` | all available | Worker processes for reading the cache, one per timepoint file; the output is the same for any value. |
| `--log-level` | `INFO` | Logging level (`DEBUG`, `INFO`, `WARNING`, `ERROR`, `CRITICAL`). |

#### Output

- `{mag_id}_frequency_table.tsv`: wide table, sites × samples, with an `n_samples_non_nan` column
- `{mag_id}_frequency_table.long.tsv`: long format (the input of `alleleflux-plot-trajectories`)

---

### `alleleflux-prepare-metadata` — prepare metadata for visualization

Clean, standardize and combine metadata tables for allele tracking.

```bash
alleleflux-prepare-metadata --metadata-in INPUT --metadata-out OUTPUT [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--metadata-in` | Input metadata table to process. |
| `--metadata-out` | Combined output metadata file. If it already exists, the new rows are appended to it. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--sample-col` | `sample_id` | Name of the sample ID column in the input. |
| `--group-col` | `group` | Name of the group column in the input. |
| `--time-col` | `time` | Name of the timepoint column in the input. |
| `--day-col` | `day` | Name of the day/order column in the input (optional column). |
| `--replicate-col` | `replicate` | Name of the replicate column in the input (optional column). |
| `--subject-col` | `subjectID` | Name of the subject ID column in the input (required column). |

#### Output

Standardized metadata with columns `sample_id`, `group`, `time`, `subjectID`, plus `day` and `replicate` when the input has them. A sample ID already present in the output file is an error.

---

### `alleleflux-terminal-nucleotide` — identify terminal nucleotides

Find the terminal (end-point) nucleotide at each significant site, from the samples of one group at one timepoint.

```bash
alleleflux-terminal-nucleotide --significant_sites SITES \
  --cache_dir DIR --metadata META --group GROUP \
  --timepoint TP --output DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--significant_sites` | Significant sites table (from `alleleflux-p-value-summary`) with columns `mag_id`, `contig`, `position`, `gene_id`, and `min_p_value` or `q_value`. |
| `--cache_dir` | The run's `allele_freq_cache/` directory (per-sample counts at the significant sites are read from the cache, never from raw profiles). |
| `--metadata` | Sample metadata table. |
| `--group` | Group whose samples define the terminal nucleotide. |
| `--timepoint` | Timepoint whose samples define the terminal nucleotide. |
| `--output` | Output directory. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--initial_timepoint` | — | Initial timepoint for a frequency-change call: when given, the terminal nucleotide is also called as the greatest positive frequency change (terminal − initial), using the same group's samples at this timepoint. |
| `--p_value_column` | `q_value` | Significance column: `min_p_value` or `q_value`. |
| `--p_value_threshold` | 0.05 | Threshold on the chosen p-value column. |
| `--test-type` | `two_sample_paired_tTest` | Test type to keep from the significant sites table. |
| `--group_analyzed` | — | Keep only the significant sites whose `group_analyzed` column holds this group (the group of a within-group test). |
| `--timepoint_analyzed` | — | Keep only the significant sites whose `timepoint_analyzed` column holds this timepoint. A between-groups CMH table of a two-timepoint run lists every site once per timepoint; use this to pick one. |
| `--cpus` | all available | Number of CPU cores. |
| `--log-level` | `INFO` | Logging level. |

#### Output

- `{mag_id}/{mag_id}_terminal_nucleotides.tsv`: terminal alleles per site
- `{mag_id}/{mag_id}_nucleotide_frequencies.tsv.gz`: the per-sample frequencies behind them
- `terminal_nucleotide_analysis_summary.tsv`: summary across MAGs

---

### `alleleflux-plot-scores` — score heatmaps and boxplots for one comparison

Draw, per test family present, a MAG × cell heatmap and two boxplots from a finished run's combined MAG score tables and significant-sites summary. Run by the workflow once per comparison (local rule `plot_scores`); see the [Score Figures and Run Report guide](../usage/figures_and_report.md).

```bash
alleleflux-plot-scores --run_dir DIR --comparison LABEL --groups GROUP_A GROUP_B \
  --output_dir DIR [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--run_dir` | The run's data-type directory (holds `scores/` and `p_value_summary/`). |
| `--comparison` | Comparison label, e.g. `pre_post-treatment_control`. |
| `--groups` | The comparison's two group labels, in configuration order (`treatment control`). |
| `--output_dir` | Where the figures and `score_figures.done` are written. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--families` | every family with a score table | Families to draw: any of `ttest`, `ttest_unpaired`, `wilcoxon`, `mannwhitney`, `lmm`, `cmh`. `ttest`/`wilcoxon` use the paired divergence test, `ttest_unpaired`/`mannwhitney` the unpaired one (the one to read when samples cannot be paired across timepoints). |
| `--tree` | None | Newick tree with MAG ids as tips; heatmap rows follow its tip order, MAGs absent from the tree are drawn below a divider. |
| `--format` | `png` | `png`: PNG only; `pdf` (or `both`): PNG plus a PDF copy of every figure. |
| `--q_threshold` | 0.05 | q below which a tile gets a star (the run's `p_value_threshold`). |
| `--min_mags_per_phylum` | 3 | By-phylum boxplot: smaller phyla are pooled into one `other` panel. |
| `--data_type` | `longitudinal` | `longitudinal` or `single`; `single` draws the divergence cell only (no within-group test). |
| `--run_name` | `""` | Shown in figure titles. |

#### Output

`score_heatmap_{family}.{format}`, `score_boxplot_{family}.{format}` and `score_boxplot_{family}_by_phylum.{format}` per family, plus `score_figures.done` listing them. Grey tiles = the MAG was not tested in that cell; a column labelled `(no eligible MAGs)` had no score table at all. Stops with an error when a score table lacks its `total_sites_per_group_*` column or its tested MAGs differ from the summary's.

---

### `alleleflux-run-report` — one self-contained HTML report for a finished run

Fold a run's bookkeeping tables and figures into one HTML page (inline CSS, images embedded, no scripts). Run by the workflow once, after every comparison's figures (local rule `run_report`); see the [Score Figures and Run Report guide](../usage/figures_and_report.md).

```bash
alleleflux-run-report --run_dir DIR --figures_dir DIR --output FILE \
  --comparisons LABEL [LABEL ...] [options]
```

#### Required Arguments

| Argument | Description |
|----------|-------------|
| `--run_dir` | The run's data-type directory. |
| `--figures_dir` | Where `alleleflux-plot-scores` wrote `figures/<comparison>/`. |
| `--output` | The HTML file to write. |
| `--comparisons` | One or more comparison labels, e.g. `pre_post-treatment_control`. |

#### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--metadata_dir` | `<reuse_from or run_dir>/inputMetadata` | The `inputMetadata/` directory (the "MAGs with profiles" funnel row). |
| `--metadata_path` | `input.metadata_path` of the runtime config | The sample sheet (the "samples in the metadata sheet" funnel rows). |
| `--config` | newest `config_runtime_*.yml` in the run root | Runtime config YAML: shown on the page and read for `reuse_from`, `metadata_path` and the permutation settings. |
| `--q_threshold` | 0.05 | A MAG counts as having a significant site when its smallest q is below this. |
| `--data_type` | `longitudinal` | `longitudinal` or `single`; shown on the page. |
| `--permuted` | off | Mark the report as a permuted (null) run (also set automatically from the config's `permutation` settings). |

#### Output

The HTML file: run and QC settings, the sample-and-MAG funnel per comparison, MAGs tested and MAGs with a significant site per test cell, the site-depth filter per timepoint, and every `score_*.png` under `figures_dir/<comparison>/` embedded with a caption. A section whose input is missing reads "not available in this run".

---

## Getting help

View detailed help for any tool:

```bash
# Main command help
alleleflux --help

# Subcommand help
alleleflux run --help
alleleflux init-config --help

# Console script help
alleleflux-profile --help
alleleflux-cmh --help
alleleflux-plot-trajectories --help
```

For configuration details, see [Configuration Reference](configuration.md). For how to run the workflow end to end, see [Running the Workflow](../usage/running_workflow.md).
