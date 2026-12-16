# Changelog

All notable changes to AlleleFlux are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [0.2.0] - unreleased

### Upgrading from 0.1.4

- **Python 3.10 or newer** is required.
- **`analysis.timepoints_combinations`** has one spelling per data type. The `focus` key is gone: the later timepoint is always the focus. The old form stops the run at start and the message shows the new spelling.
  - Longitudinal, before: `- timepoint: ["pre", "post"]` plus `focus: "post"`. Now: `- earlier: "pre"` with `later: "post"`.
  - Single timepoint, before: `- timepoint: ["end"]`. Now: `- timepoint: "end"`.
- **`analysis.groups_combinations`** entries are named. Before: `- ["treatment", "control"]`. Now: `- treatment: "treatment"` with `control: "control"`.
- **`quality_control.min_sample_num`** must be 2 or more. A value of 1 stops the run.
- **Gene scores, outlier genes and taxonomy-level scores no longer run unless you ask for them.** 0.1.4 always made them. To get them back, set `analysis.use_gene_scores: True` and `analysis.use_outlier_detection: True` (now experimental), and list the levels you want in `analysis.taxa_score_levels`. If that key is missing, only MAG-level scores are made.
- **The site-depth filter is on by default**, even when `quality_control.site_depth_filter` is missing from the config. For each sample it drops positions deeper than 3 times that sample's mean coverage. To use the profiles as they are, as 0.1.4 did, set `quality_control.site_depth_filter.enabled: False`.
- **Profile your samples again.** 0.2.0 cannot read profiles written by 0.1.4, including through `input.profiles_path`. The `N` and `mapq_scores` columns are gone, and `total_coverage` is now A+C+G+T.
- **Start a new output folder.** A 0.2.0 run cannot reuse or extend a 0.1.4 output folder (`input.reuse_from` included), because the layout changed:
  - `inputMetadata/inputMetadata_<timepoints>-<groups>/` is now `inputMetadata/inputMetadata_<timepoint>/`, and `QC/QC_<timepoints>-<groups>/` is now `QC/QC_<timepoint>/`. There is one folder per single timepoint, shared by every comparison. QC tables hold per-sample columns only.
  - New: `allele_freq_cache/<timepoint>/<mag>_<timepoint>_allele_frequency.parquet`. Every step after QC reads this file instead of the profiles.
  - In `allele_analysis/`, the per-genome tables are Parquet files instead of `.tsv.gz`. `<mag>_allele_frequency_longitudinal.tsv.gz` is no longer written. The per-subject table `<mag>_allele_frequency_changes` is written only with `analysis.save_archival_changes: True`.
  - `p_value_summary_<test>_<timepoints>.tsv` is now `p_value_summary_<test>_<timepoints>-<groups>.tsv`.
  - `dnds_analysis/<timepoints>-<groups>/<subject>/` is now `dnds_analysis/<earlier>_<later>-<treatment>_<control>/<group>/<subject>/` for a between-group test (the default `dnds.dn_ds_test_type`), and `dnds_analysis/<earlier>_<later>/<group>/<subject>/` for a within-group test.
  - In the CMH tables, the `time` and `analyzed_group` columns are replaced by `group_analyzed` and `timepoint_analyzed`. Every test table and summary table now has these two columns. `alleleflux-p-value-summary` refuses test tables written by 0.1.4.
- **Visualization workflow config:** `profile_dir` is replaced by `cache_dir`, which points to the run's `allele_freq_cache` folder. Metadata entries no longer take `base_profile_dir`.
- **Commands run by hand** keep their names. The workflow passes the new flags itself, so these changes matter only when you run a command yourself:
  - `alleleflux-allele-freq`: `--cache_files` replaces `--qc_file`, and `--cpus` is gone.
  - `alleleflux-eligibility`: `--qc_dirs` (one folder per timepoint) replaces `--qc_dir`.
  - `alleleflux-dnds-from-timepoints`: `--cache_dir`, `--ancestral_timepoint` and `--derived_timepoint` (all required) replace `--profile_dir`.
  - `alleleflux-terminal-nucleotide`: `--cache_dir` replaces `--profile_dir`.
  - `alleleflux-prepare-metadata`: `--base-profile-dir` is gone.
  - `alleleflux-p-value-summary`: `--groups` is required.

### Added

- **Allele-frequency cache.** For each genome and timepoint, the QC-passing samples are read from the profiles once, filtered once and stored in one Parquet file. Every comparison and every later step reuses that file (`alleleflux-cache-allele-freq`).
- **Pairwise ANI** (`analysis.use_pairwise_ani`, `alleleflux-pairwise-ani`): consensus and population ANI (conANI, popANI) between pairs of samples of each genome, written to `pairwise_ani/`. Settings are under `analysis.pairwise_ani`.
- **Strain turnover** (`analysis.use_strain_turnover`; needs pairwise ANI; longitudinal only). `alleleflux-strain-turnover` checks each subject and timepoint pair for a strain replacement (popANI) and a dominant-strain change (conANI). `alleleflux-replacement-classification` rolls these calls up per genome, group and timepoint pair into one `strain_status` word: `replaced`, `not_replaced`, `too_few_voters` or `no_voters`. Settings are under `analysis.strain_turnover`.
- **Baseline presence and allele origin** (`analysis.use_baseline_presence`; longitudinal only):
  - `alleleflux-baseline-presence` asks, for each allele behind a significant site, whether it was already present in earlier samples.
  - `alleleflux-rising-origin` labels the alleles that rose, for example `standing_variation`, `de_novo` or `new_strain`.
  - Baseline scopes: `cohort` (default), `comparison`, `own_group` and `individual`.
  - New alleles that sit close together count as one block event.
  - A strain gate (`strain_gate`, default `carrier`) checks the strain calls of the samples that carry the allele. It needs `use_strain_turnover` and `use_pairwise_ani`; set `strain_gate: none` to run without them.
  - `pre_treatment_timepoints` adds the label `first_seen_after_treatment_began`.
  - The step reads one test family, set by `baseline_presence.summary`: `two_sample_paired`, `two_sample_unpaired`, `single_sample`, `lmm` or `lmm_across_time`. CMH results cannot be used, because CMH gives one p-value per site and no p-value per base.
  - Sample sheets may now have `collection_date` (YYYY-MM-DD) and `cohort` columns.
- **Gene-level de novo accumulation** (`analysis.use_gene_de_novo`, `alleleflux-gene-de-novo`; longitudinal only). It finds genes that gather new alleles faster than the rest of their genome, or faster in one group than in the other. Each replicate (for example a cage) is one unit. The tests are exact (a one-sided Poisson test against the genome, a binomial test between groups) with Benjamini-Hochberg correction. Results go to `gene_de_novo/`.
- **Site-depth filter** (`quality_control.site_depth_filter`): the MIDAS2 depth rule, applied to each sample before any analysis. `alleleflux-site-filter-summary` reports what was removed in `site_depth_filter/`.
- **Figures and run report** (`analysis.figures`, on by default): score heatmaps and boxplots for each comparison and test family, plus one HTML page, `figures/run_report.html` (`alleleflux-plot-scores`, `alleleflux-run-report`).
- **Significant-sites summary** (`alleleflux-significant-sites-summary`), written to `p_value_summary/significant_sites_summary/`.
- **dN/dS summary tables** (`alleleflux-dnds-rollup`). Each cell gets four tables: per subject and genome, per subject and gene, per genome, and the global ratio. Each subject also gets a status table that lists which genomes were analysed. Set `analysis.use_dnds: False` to skip dN/dS.
- **Permutation (null) runs and reuse of a finished run** (`permutation:` block, `input.reuse_from`, `alleleflux-permute-metadata`). Group labels are shuffled and only the group-dependent steps run again; the real run's profiles, QC and cache are reused. With `analysis.run_within_group_tests: False`, only the between-group tests run.
- **Automatic retries with more resources** (`resources.retries`, `resources.mem_step`, `resources.time_step`; also per rule under `resources_override`). A failed job is submitted again with more memory and time.
- **SLURM profile for the native executor plugin**, `slurm_profile_native/`. It is now the recommended profile, and its plugin, `snakemake-executor-plugin-slurm`, is installed with AlleleFlux. The older `slurm_profile/` remains as a fallback.
- **AI-readable docs.** The documentation site also publishes `llms.txt` (a short page index) and `llms-full.txt` (all of the docs in one text file) for use with AI assistants.
- **Status columns.** Every per-site test table has a `status_<test>` column (`ok`, `flat` or `zero_spread`), and every p-value summary has `p_value_status`.
- **Visualization workflow:**
  - Per-replicate line plots (`plotting_params.combined_per_replicate`).
  - Several bin widths in one run: `plotting_params.bin_width_days` accepts a list, and binned file names end in `_bin<W>d`.
- `alleleflux-create-mag-mapping --sanitize-headers` replaces `|` with `_` in contig names.
- **Experimental, off by default:** regional contrast (`analysis.use_regional_contrast`, `alleleflux-regional-contrast`, `alleleflux-regional-contrast-summary`; longitudinal only). It looks for genes or windows where allele frequencies changed differently in the two groups. It has not been benchmarked.

### Changed

- **Metadata and QC run once per timepoint**, not once per comparison. The eligibility step works out which subjects are paired from the comparison's per-timepoint QC folders. As a result, a run has fewer jobs.
- **Profiling uses `samtools mpileup`**, which is faster. New dependencies: `samtools`, `pyarrow`, `plotnine` and `jinja2`. The conda environment installs all of them. With a pip install, `samtools` must also be on your `PATH`.
- **QC `average_coverage`** is now the mean over covered positions only. The genome-wide mean that 0.1.4 reported is now called `average_coverage_including_zeros`. `coverage_threshold` still uses the genome-wide mean, so the same samples pass QC.
- **Empty test results follow one rule.** Every test runs and keeps the p-value it returns. If it returns none, the p-value is set to 1 when nothing changed (`flat`) and to 0 when the groups differ but there is no spread within either group (`zero_spread`). In any other case the step stops and lists the sites. Rows are no longer dropped without notice.
- **Mixed model (`use_lmm`):** the docs now say it suits only designs where each replicate appears in both groups.
- **More checks when the config is read**, before any job starts. The run stops for:
  - a longitudinal-only analysis switched on for single-timepoint data (`use_dnds`, `use_regional_contrast`, `use_baseline_presence`, `use_strain_turnover` or `use_gene_de_novo`). The template sets `use_dnds: True`, so set it to `False` for single-timepoint data;
  - collection dates that contradict the earlier/later order;
  - no subject sampled at both timepoints;
  - a missing sample sheet;
  - a misspelt `dnds.dn_ds_test_type`.
- **The sample sheet is read as text.** `007` stays `007`, and a group named `20` stays the text `"20"`. Blank identifier cells and NA words stop the first step, and the error names the samples.
- **dN/dS is split into cells.** A cell is a timepoint pair plus one group, or a comparison plus one group, depending on the chosen test. Each cell runs one job per subject and then one summary job. A group that appears in several comparisons of the same timepoint pair is analysed once.
- **Outlier gene detection** (`use_outlier_detection`) is now marked experimental and is off by default.
- **A killed worker stops the step.** If a worker process is killed from outside (for example for using too much memory), the step now stops with an error. Before, it waited until its time limit ran out. This applies to every step, dN/dS included.
- **Retries happen in a new job.** The main Snakemake process resubmits a failed job as a new cluster job, with the memory and time of the next attempt. A job is never retried inside itself at the same memory limit.
- **Less memory and time** for the allele-frequency step, between-group preprocessing and reading the cache. Contig lengths are read from the FASTA's `.fai` index when one exists.
- **Documentation corrected to match the code.** For example, the README and quickstart now use `alleleflux init-config`, the `treatment:`/`control:` form of `groups_combinations`, and the native SLURM profile.
- **Example data:** `docs/source/examples/example_data/` is replaced by `example_data_longitudinal/` and `example_data_single/`. Each has one config that starts from ready-made profiles and one that starts from BAM files.

### Fixed

- **Newer package versions** (AlleleFlux now runs on pandas 3, Python 3.14 and Snakemake 9.24):
  - pandas 3: "output array is read-only" in pairwise ANI and in the gene-level de novo tests. In addition, the cache file's text columns were stored with a type that depended on the pandas version. The cache layout is now declared once and is the same on every pandas version.
  - Python 3.14: by default, Python 3.14 starts worker processes fresh instead of as copies of the main process. Left alone, that loses the log lines written inside workers and copies large lookup tables into every worker. On Linux, AlleleFlux now starts its workers as copies on every Python version.
  - Snakemake 9.24: a rule file without a final newline could fail to parse ("unterminated f-string literal"). This stopped the visualization workflow before any job ran. Every rule file now ends with a newline.
- **P-value summaries mixed group pairs.** When more than one group pair shared the same timepoints, each comparison's summary held the sites of every pair and corrected them as one family. Each summary now holds only its own comparison.
- **Mixed model with perfectly separated groups.** A site where the groups differed with no spread within either group was reported as p = 1, the least significant result. It now gets p = 0 with status `zero_spread`.
- **Gene IDs in profiles** no longer end with a space.
- **`alleleflux init-config --template > config.yml`** now saves a valid config. The banner was printed to the same stream as the template and ended up at the top of the saved file; it now goes to the error stream.
- **`alleleflux run --unlock`** now passes the config and working directory to Snakemake, so it unlocks the right run.

### Removed

- Support for Python 3.9.
- The list forms of `timepoints_combinations` (with `focus`) and `groups_combinations`.
- The profile columns `N` and `mapq_scores`.
- The output file `<mag>_allele_frequency_longitudinal.tsv.gz`, and the CMH table columns `time` and `analyzed_group`.
- The unused `alleleflux/scripts/deprecated/` folder, which held an old entry script and a runner script that nothing called.

## [0.1.4]

See the [v0.1.4 release on GitHub](https://github.com/MoellerLabPU/AlleleFlux/releases/tag/v0.1.4).
