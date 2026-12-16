# Output Files Reference

This page lists every file AlleleFlux writes and the columns of each table. **How to read it:** find the folder in the tree below, then jump to that file's section with the table of contents. Each section gives the file's path, one line on what a row is, and a table of its columns. Placeholders in paths: `{timepoints}` is `{earlier}_{later}` for longitudinal data and the timepoint itself for single data, `{groups}` is `{treatment}_{control}`, `{mag}` is a MAG (metagenome-assembled genome) id.

## Output Directory Structure

```text
{root_dir}/
├── alleleflux_{timestamp}.log      # Log of each `alleleflux run`
├── config_runtime_{timestamp}.yml  # The settings each run used
└── {data_type}/                    # "single_timepoint" or "longitudinal"
    ├── profiles/                   # Sample profiles (per MAG)
    ├── inputMetadata/              # MAG-sample mappings, one folder per timepoint
    │   └── inputMetadata_{timepoint}/
    ├── QC/                         # Quality control metrics, one folder per timepoint
    │   └── QC_{timepoint}/
    ├── eligibility_table_*.tsv     # MAG test eligibility, one per comparison
    ├── allele_freq_cache/          # Per-sample allele frequencies, one folder per timepoint
    │   └── {timepoint}/
    ├── site_depth_filter/          # Run-level summary of the per-site depth filter
    ├── allele_analysis/            # Allele frequencies
    │   └── allele_analysis_{timepoints}-{groups}/
    ├── preprocessing_eligibility/  # MAGs left after the preprocessing filter, one table per comparison
    ├── significance_tests/         # Statistical test results
    │   ├── preprocessed_between_groups_*/
    │   ├── preprocessed_within_groups_*/   # longitudinal data
    │   ├── two_sample_unpaired_*/
    │   ├── two_sample_paired_*/
    │   ├── single_sample_*/
    │   ├── lmm_*/
    │   └── cmh_*/
    ├── p_value_summary/            # Per-site p-values and q-values per test
    │   ├── {timepoints}-{groups}/
    │   └── significant_sites_summary/
    ├── scores/                     # Parallelism & divergence scores
    │   ├── intermediate/MAG_scores_*/
    │   └── processed/
    │       ├── combined/           # MAG-level summaries
    │       └── gene_scores_*/      # Gene-level summaries (use_gene_scores)
    ├── outlier_genes/              # Outlier gene detection (experimental, off by default)
    ├── dnds_analysis/              # dN/dS, one folder per cell (longitudinal data, use_dnds)
    ├── pairwise_ani/               # Pairwise conANI/popANI (use_pairwise_ani)
    ├── strain_turnover/            # Strain verdicts per MAG (use_strain_turnover)
    ├── baseline_presence/          # Allele present at baseline? (use_baseline_presence)
    │   └── rising_origin/
    ├── gene_de_novo/               # Gene-level de novo tests (use_gene_de_novo)
    │   └── {timepoints}-{groups}/
    ├── regional_contrast/          # Regional contrast (experimental, off by default)
    ├── figures/                    # Score figures and run_report.html (figures.enabled)
    └── permuted_metadata/          # Permuted sample sheets (permuted runs that generate them)
```

Folders marked with a switch appear only when it is on; `use_dnds` and `figures.enabled` are on by default, the others off.

## Core Output Files

### Profile Files

**Path:** `profiles/{sample}/{sample}_{mag}_profiled.tsv.gz`

Base-level coverage and allele counts per sample-MAG pair.

| Column | Type | Description |
|--------|------|-------------|
| `contig` | str | Contig identifier |
| `position` | int | 0-based position |
| `ref_base` | str | Reference base (A/C/G/T/N) |
| `total_coverage` | int | Total read depth |
| `A`, `C`, `G`, `T` | int | Base counts |
| `gene_id` | str | Overlapping gene (null if intergenic) |

### Sample Metadata Files

**Path:** `inputMetadata/inputMetadata_{timepoint}/{mag}_metadata.tsv`, plus `summary_mag_index.tsv` in the same folder

Built once per **single timepoint**, not per comparison and not per group pair. With comparisons `pre_post` and `pre_end` there are three folders (`pre`, `post`, `end`), and the `pre` samples are listed once. For single-timepoint data the comparison label already is one timepoint, so there is one folder per comparison label.

Each file lists the profiled samples of one MAG at that timepoint, for every group named in `groups_combinations` (plus the sheet's other groups when they are read as baseline witnesses, see `cohort_witnesses` in the [Strain Turnover and Baseline Presence guide](../usage/strain_turnover_analysis.md)): `sample_id`, `subjectID`, `time` (longitudinal data only), `group`, `replicate`, `file_path` (the profile), `bam_path`.

Every MAG that has a profile somewhere in the run gets a file in every timepoint folder. A MAG with no profiled sample at a timepoint gets a file with the header and no rows. So "no sample here" is a file you can open, and a missing file means a step failed.

`summary_mag_index.tsv` stacks the rows of every MAG of the folder into one table (`mag_id` first).

### Quality Control Files

**Path:** `QC/QC_{timepoint}/{mag}_QC.tsv`

Built once per **single timepoint**, from that timepoint's metadata folder. One row per sample listed in that metadata folder, passing or not, all groups together. The table holds facts about one sample and one MAG only; nothing in it depends on a comparison or a group pair.

| Column | Type | Description |
|--------|------|-------------|
| `sample_id`, `MAG_ID`, `file_path` | str | The sample, the MAG and the profile that was read |
| `group`, `subjectID`, `replicate` | str | Copied from the sample sheet |
| `genome_size` | int | Length of the MAG in bases |
| `breadth` | float | Fraction of the genome with at least one read (0-1) |
| `breadth_threshold_passed`, `breadth_fail_reason` | bool, str | The breadth check against `quality_control.breadth_threshold` |
| `average_coverage` | float | Mean depth over the covered positions only |
| `average_coverage_including_zeros` | float | Summed depth / genome size; the number `quality_control.coverage_threshold` tests |
| `coverage_threshold_passed`, `coverage_fail_reason` | bool, str | **The sample's QC verdict.** True only when the breadth check passed too |
| `median_coverage`, `median_coverage_including_zeros`, `coverage_std`, `coverage_std_including_zeros`, `length_weighted_coverage` | float | Further depth statistics |
| `time` | str | The timepoint (longitudinal data only) |

A MAG with no profiled sample at the timepoint gets a table with the header and no rows.

Three summary files sit next to the per-MAG tables and cover the same single timepoint: `ALL_MAGs_QC_group_summary.tsv`, `ALL_MAGs_QC_group_time_summary.tsv` (longitudinal data only) and `ALL_MAGs_QC_overall_summary.tsv`.

Which subjects were readable at both timepoints of a comparison, and how many replicates each group then has, are **not** in the QC tables. Those are questions about a comparison, and the eligibility step answers them (next section).

### Eligibility Table

**Path:** `eligibility_table_{timepoints}-{groups}.tsv`

One table per comparison (`{timepoints}` is `{earlier}_{later}` for longitudinal data, the timepoint itself for single data) and group pair. It says which MAGs qualify for each statistical test.

| Column | Description |
|--------|-------------|
| `MAG_ID` | MAG identifier |
| `replicates_per_group_{group}` | Replicates of that group among the samples that count (see below) |
| `paired_replicates_per_group_{group}` | Of those, the replicates that both tested groups have |
| `unpaired_test_eligible` | Both groups have at least `min_sample_num` replicates: unpaired tests and LMM |
| `paired_test_eligible` | Both groups have at least `min_sample_num` paired replicates: paired tests and CMH |
| `single_sample_eligible_{group}` | That group has at least `min_sample_num` replicates (longitudinal data; empty for single data) |

**How the counts are made.** The eligibility step reads the QC folders of the comparison's timepoints (two for longitudinal data, one for single) and works out the pairing itself:

1. A sample **counts** when it passed QC (`coverage_threshold_passed`) and, for longitudinal data, its subject has a passing sample at **both** timepoints of the comparison.
2. Only the two tested groups are kept.
3. Replicates are counted per group among the samples that count. A replicate is *paired* when both tested groups have it.

Small example, longitudinal, comparison `pre_post`, groups `A` and `B`, `min_sample_num` 2, replicate = cage:

| subject | group | cage | passed QC at `pre` | passed QC at `post` | counts? |
|---|---|---|---|---|---|
| a1 | A | c1 | yes | yes | yes |
| a2 | A | c2 | yes | yes | yes |
| b1 | B | c3 | yes | yes | yes |
| b2 | B | c4 | yes | no | no (not readable at `post`) |

| step | result |
|---|---|
| replicates per group | A: 2 cages (c1, c2); B: 1 cage (c3) |
| paired replicates | 0 (no cage holds both groups) |
| unpaired test | not eligible: B is below the floor of 2 |
| paired test | not eligible: 0 paired replicates |
| single-sample test | A eligible, B not |

A MAG appears in the table only when both tested groups have at least one sample that counts; a MAG with samples at only one of the two timepoints is left out. Rows are in MAG name order.

### Allele-Frequency Cache

**Path:** `allele_freq_cache/{timepoint}/{mag}_{timepoint}_allele_frequency.parquet`

One Parquet file per MAG per **single timepoint**, holding one row per (contig, position, sample) for every QC-passing sample of that timepoint, all groups together. Columns: `contig`, `position`, `ref_base`, `gene_id`, `total_coverage`, `A`, `C`, `G`, `T`, `sample_id`, `group`, `subjectID`, `replicate`, `A_frequency`, `T_frequency`, `G_frequency`, `C_frequency` and, for longitudinal data, `time`. It is built from the MAG's QC table of the same timepoint and is read by every comparison that names the timepoint. See [Allele Frequency Cache Architecture](../usage/allele_freq_cache_architecture.md).

Which (MAG, timepoint) pairs get a cache:

| Run | Caches built |
|---|---|
| Any run | Each MAG that is eligible for at least one test in a comparison, at that comparison's timepoints |
| `baseline_scope: cohort`, longitudinal data, every sample dated, baseline presence or gene de novo switched on | Each such MAG at **every witness timepoint**: every compared timepoint, plus (under `cohort_witnesses: sheet`, the default) every other timepoint of the sample sheet |

The second row exists because, under the cohort scope, a sample at *any* timepoint can show that an allele was already there (see [Which samples are the baseline](../usage/strain_turnover_analysis.md#which-samples-are-the-baseline-baseline_scope)). Example: comparisons `pre_post` and `pre_end`, the sheet also holds timepoint `mid`, and MAG `M2` is eligible in `pre_post` only. Without the cohort condition `M2` has caches at `pre` and `post`. With it, `M2` has caches at `pre`, `post`, `end` and `mid`.

**Zero-row caches.** A MAG can have no QC-passing sample at one of those timepoints. Its cache is then a Parquet file with the normal columns and **no rows**, and its sidecar (see [Site-Depth Filter Sidecars](#site-depth-filter-sidecars) below) has the header only. Baseline presence and the gene-level de novo analysis read such a file as "no sample of this MAG at this timepoint". A cache file that is missing altogether stops them with an error naming the path.

### Allele Frequency Files

**Path:** `allele_analysis/allele_analysis_{timepoints}-{groups}/`

Per-site allele frequencies of the two groups of a comparison, read from the cache. All files are Parquet; read them with `pandas.read_parquet`. `{base}` is `A`, `T`, `G` or `C`.

| File | Data | Rows | Columns |
|---|---|---|---|
| `{mag}_allele_frequency_changes_mean.parquet` | longitudinal | one per site × group × replicate | `contig`, `gene_id`, `position`, `replicate`, `group`, `{base}_frequency_diff_mean` (the replicate's mean change, later minus earlier), `subjectID_count` (subjects averaged) |
| `{mag}_allele_frequency_changes_no_zero-diff.parquet` | longitudinal, when zero-difference filtering is on (`quality_control.disable_zero_diff_filtering: false`, the default) | one per site × subject | `subjectID`, `gene_id`, `contig`, `position`, `replicate`, `group`, `{base}_frequency_{earlier}`, `{base}_frequency_{later}`, `{base}_frequency_diff` |
| `{mag}_allele_frequency_changes.parquet` | longitudinal, only with `analysis.save_archival_changes: true` | one per site × subject | the per-subject change table with the frequency and coverage columns of both timepoints; no later step reads it |
| `{mag}_allele_frequency_single.parquet` | single | one per site × sample | `contig`, `position`, `gene_id`, `total_coverage`, `A`, `C`, `G`, `T`, `group`, `subjectID`, `replicate`, `{base}_frequency` |
| `{mag}_allele_frequency_no_constant.parquet` | single, when zero-difference filtering is on | the same, without sites where no base varies across samples | as above |

### Site-Depth Filter Sidecars

**Path:** `allele_freq_cache/{timepoint}/{mag}_{timepoint}_allele_frequency_site_depth_filter.tsv`

Written next to every allele-frequency cache file: what the per-site depth filter (`quality_control.site_depth_filter`) did to each sample's profile before the cache was built. One row per sample; header only next to a zero-row cache.

| Column | Type | Description |
|--------|------|-------------|
| `sample_id`, `mag_id`, `timepoint` | str | The sample and MAG the row describes |
| `mean_coverage` | float | The sample's mean coverage over covered positions (QC's `average_coverage`), the number each position's depth was compared against |
| `mean_coverage_after_filter` | float | The same mean over the positions that were kept; the drop from `mean_coverage` is how much pile the filter removed from this sample |
| `n_sites_covered` | int | Positions with at least one read before filtering |
| `n_removed_low` | int | Positions dropped for depth below `site_depth` (0 with the default floor of 0) |
| `n_removed_high` | int | Positions dropped for depth above `site_ratio` × `mean_coverage` |
| `n_kept` | int | Positions that entered the cache |

The workflow's `site_depth_filter_summary` rule runs `alleleflux-site-filter-summary` once every cache job has finished and writes `site_depth_filter/site_depth_filter_summary.tsv` (every sidecar stacked into one run-level table) and `site_depth_filter/site_depth_filter_summary_by_mag.tsv` next to it, one row per MAG × timepoint with `n_samples`, `mean_of_mean_coverage`, `mean_of_mean_coverage_after_filter`, `sites_removed_high_total`, `sites_covered_total` and `fraction_removed_high` (the share of covered positions the ceiling removed). A header-only sidecar holds no sample, so a zero-row cache adds no row to either table. Pairwise ANI, baseline presence, dN/dS and the plotting tools read this cache rather than raw profiles, so a position removed for a sample is absent for that sample everywhere downstream.

## Statistical Test Results

**Path:** `significance_tests/{test}_{timepoints}-{groups}/`, one gzipped table per MAG (and per group for the within-group tests). One row per tested site; a site that was not tested (too few replicates) is not in the table.

Every test table starts with the site (`contig`, `gene_id`, `position`; the CMH tables also `mag_id`), then `group_analyzed` and `timepoint_analyzed`, then one p-value column per base and test, then the `status_*` label columns, a count column and `notes`. `{base}` below is `A`, `T`, `G` or `C`. The folders `preprocessed_between_groups_*` and `preprocessed_within_groups_*` hold the sites left after preprocessing, the input of the tests.

:::{seealso}
How the tests work and how they become scores: [Statistical Tests Reference](statistical_tests.md).
:::

### Where each p-value came from: the status columns

Every per-site test table has one label column per test, named `status_` plus the test's name:

| Table | Label columns |
|---|---|
| Two-sample paired | `status_tTest`, `status_Wilcoxon`; longitudinal data also `status_tTest_abs`, `status_Wilcoxon_abs` |
| Two-sample unpaired | `status_tTest`, `status_MannWhitney`; longitudinal data also `status_tTest_abs`, `status_MannWhitney_abs` |
| Single-sample | `status_tTest_{group}`, `status_Wilcoxon_{group}` |
| LMM | `status_LMM`; longitudinal data also `status_LMM_abs` |
| CMH | `status_CMH` |

A test always runs, and the p-value it returns is always kept. A p-value is written by rule only when the test returns nothing, and only when the data explain why:

| Label | Meaning | p-value |
|---|---|---|
| `ok` | the test's own p-value | as returned |
| `flat` | the test returned nothing because nothing changed at all | 1 |
| `zero_spread` | the test returned nothing; there is no spread inside the groups and the groups differ | 0 |

A site has up to four bases and one label per test: `zero_spread` if any base has it, `flat` only if every base is flat, `ok` otherwise. This is the label of the base that supplies the site's smallest p-value. The `notes` column names each base and test whose p-value was written by rule. The CMH test has no rule-filled value, so `status_CMH` is always `ok`.

**No table holds an empty p-value.** A site that was not tested (too few replicates) is left out of the table. If a tested site comes back without a p-value and neither rule applies, the step stops once every site of the genome has been tried, writes nothing, and lists those sites (see "A test step stops" under [Common Warnings](faq.md#common-warnings) in the FAQ).

The summary table (`p_value_summary/`) copies the label of each row's test into its last column, `p_value_status`. The summary step stops on a test table that has an empty p-value, lacks a label column or holds any other label.

### Which group and timepoint a row is about: `group_analyzed` and `timepoint_analyzed`

Every per-site test table and every summary table has two text columns, always present, directly after `position` (test tables) or `test_type` (summary tables). They say which group, or which timepoint, the row's test was run on. An empty cell means the test is not about one group, or not about one timepoint.

| Test | `group_analyzed` | `timepoint_analyzed` |
|---|---|---|
| Single-sample test | the group | empty |
| LMM across time, CMH across time | the group | empty |
| CMH between groups, longitudinal data | empty | the row's timepoint |
| CMH between groups, single-timepoint data | empty | empty |
| LMM between groups, two-sample paired, two-sample unpaired | empty | empty |

Example. A longitudinal run with timepoints `pre` and `post` and groups `treatment` and `control` gives, for one site:

| Table | Rows for the site | `group_analyzed` | `timepoint_analyzed` |
|---|---|---|---|
| Single-sample, `treatment` | 1 | `treatment` | |
| Two-sample paired | 1 | | |
| CMH between groups | 2 | | `pre` on one row, `post` on the other |

What follows from this:

- **The two timepoints of a between-groups CMH site are two rows**, told apart only by `timepoint_analyzed`. Keep that column in any grouping or join, or the two rows are taken for one.
- **The correction families are unchanged.** The summary step corrects p-values within one `test_type`, one `group_analyzed` and one `timepoint_analyzed`, which are the same families as before the timepoint had its own column. q-values do not change.
- **The names are text.** A group or timepoint called `20` is the text `20`; read both columns as text (`dtype=str` in pandas), or an empty cell next to a number turns `20` into `20.0`.
- The significant-sites roll-up (`significant_sites_mag_counts_long.tsv`, `significant_sites_mag_cell_stats_long.tsv`, `significant_sites_sig_sites.tsv`) carries both columns, `timepoint_analyzed` directly after `group_analyzed`. The pivot's column labels join comparison, test, group and timepoint with `|` and leave empty parts out, for example `pre_post-treatment_control|CMH|post`.
- A step that reads one of these tables stops when a column is missing; tables written before the two columns existed are not read.

### Two-Sample Tests

**Paths:**

- `significance_tests/two_sample_unpaired_{timepoints}-{groups}/{mag}_two_sample_unpaired.tsv.gz`
- `significance_tests/two_sample_paired_{timepoints}-{groups}/{mag}_two_sample_paired.tsv.gz`

| Column | Type | Description |
|--------|------|-------------|
| `contig`, `gene_id`, `position` | str, str, int | The site (`gene_id` empty between genes) |
| `group_analyzed`, `timepoint_analyzed` | str | Always empty for these tests (see above) |
| `{base}_frequency_p_value_tTest` | float | t-test p-value: Welch's t-test (unpaired) or paired t-test (paired) |
| `{base}_frequency_p_value_MannWhitney` | float | Mann-Whitney U p-value (unpaired table) |
| `{base}_frequency_p_value_Wilcoxon` | float | Wilcoxon signed-rank p-value (paired table) |
| `{base}_frequency_p_value_tTest_abs`, `..._MannWhitney_abs` / `..._Wilcoxon_abs` | float | Longitudinal data only: the same tests on the absolute change |
| `status_tTest`, `status_MannWhitney` / `status_Wilcoxon` (and `_abs` forms on longitudinal data) | str | How each test's p-value was obtained (see the status columns above) |
| `num_samples_{group}` | int | Unpaired table: values tested in each group |
| `num_pairs` | int | Paired table: replicates present in both groups |
| `notes` | str | The bases and tests whose p-value was written by rule |

### Single-Sample Test

**Path:** `significance_tests/single_sample_{timepoints}-{groups}/{mag}_single_sample_{group}.tsv.gz` (longitudinal data; one table per group)

Tests whether one group's mean change (later minus earlier) differs from zero.

| Column | Type | Description |
|--------|------|-------------|
| `contig`, `gene_id`, `position` | str, str, int | The site |
| `group_analyzed` | str | The group |
| `timepoint_analyzed` | str | Always empty |
| `{base}_frequency_p_value_tTest_{group}` | float | One-sample t-test p-value |
| `{base}_frequency_p_value_Wilcoxon_{group}` | float | Wilcoxon signed-rank p-value |
| `status_tTest_{group}`, `status_Wilcoxon_{group}` | str | How each p-value was obtained |
| `num_samples_{group}` | int | Replicates tested |
| `notes` | str | The bases and tests whose p-value was written by rule |

### CMH Test

**Path:** `significance_tests/cmh_{timepoints}-{groups}/{mag}_cmh.tsv.gz`

Cochran-Mantel-Haenszel test of the base counts, stratified by replicate.

Other paths: `significance_tests/cmh_across_time_{timepoints}-{groups}/{mag}_cmh_across_time_{group}.tsv.gz` (longitudinal data; one table per group).

| Column | Description |
| ------ | ----------- |
| `mag_id`, `contig`, `gene_id`, `position` | The site |
| `group_analyzed` | The group, for the across-time test; empty for the between-groups test |
| `timepoint_analyzed` | The timepoint of the row, for the between-groups test on longitudinal data (one row per site and timepoint); empty otherwise |
| `num_pairs` | Replicates the test used at this site (see below) |
| `p_value_CMH` | CMH test p-value (one per site, not per base) |
| `status_CMH` | Always `ok`: the CMH test has no rule-filled value |
| `notes` | Empty unless the test left a note |

**Which replicates count at a site.** A replicate is a pair at a site only when **both** groups have a row for it at that site (for the across-time test: both timepoints). "A row" means a sample of that replicate has the position in its allele-frequency data, that is, it has reads there. A replicate with reads in one group and no row in the other is not a pair. The site is tested only when at least `min_sample_num` pairs remain. Example with replicates 1 to 4 and `min_sample_num` 4: replicate 4 has reads in the treatment group and no row in the control group, so the site has 3 pairs and is not tested. See [Statistical Tests Reference](statistical_tests.md).

**Which bases count at a site.** The test compares the two groups inside each replicate, so a base enters the test only when at least one replicate has reads of that base and of another base (the reads of both groups added up). A base seen only in replicates that show nothing else carries no comparison and is left out; a replicate left with one read or none of the remaining bases is dropped, and the site is tested only when at least two bases and `min_sample_num` replicates remain. Example (reads of both groups added up):

| Replicate | A | T | G |
|---|---|---|---|
| 1 | 18 | 0 | 4 |
| 2 | 0 | 4 | 0 |
| 3 | 43 | 0 | 8 |

A and G occur together in replicates 1 and 3, so both count. T is seen only in replicate 2, which shows nothing else, so T is left out and replicate 2 is dropped: the test runs on A and G in replicates 1 and 3 (when `min_sample_num` is 2 or less).

**CMH Score Calculation (Differential Significance):**

On longitudinal data, unlike other tests, the CMH score between groups measures **sites that become significant only at the focus (later) timepoint**. On single-timepoint data, and for CMH across time, the CMH score is the standard share of significant sites:

1. **Identify common sites**: Positions present in results from BOTH timepoints
2. **Find differential sites**: Sites where `p_value_CMH < threshold` at focus timepoint BUT NOT at the other timepoint
3. **Calculate percentage**: `Score (%) = (Differential Sites / Common Sites) × 100`

**Mathematical formula:**

```text
Let S_focus = sites significant at focus timepoint
Let S_other = sites significant at other timepoint
Let S_common = sites in both timepoints

Differential = (S_focus - S_other) ∩ S_common
Score = |Differential| / |S_common| × 100
```

**Interpretation:**

- High scores indicate strong timepoint-specific selection at the focus timepoint
- The focus timepoint (typically the later/derived state) determines directionality
- Example: For the pair `earlier: pre`, `later: post`, the score measures sites that became significant from pre→post

### LMM Test

**Paths:** `significance_tests/lmm_{timepoints}-{groups}/{mag}_lmm.tsv.gz`; across time (longitudinal data): `significance_tests/lmm_across_time_{timepoints}-{groups}/{mag}_lmm_across_time_{group}.tsv.gz`

Linear mixed model with the group (across time: the timepoint) as fixed effect and a random intercept per replicate. Columns are taken from the script; the bundled example runs switch the LMM off.

| Column | Description |
|--------|-------------|
| `contig`, `gene_id`, `position` | The site |
| `group_analyzed` | The group for the across-time model; empty between groups |
| `timepoint_analyzed` | Always empty |
| `n_rows_position` | Rows the model was fitted on |
| `{base}_coef_LMM`, `{base}_p_value_LMM`, `{base}_t_value_LMM (z-score)` | The fixed effect's estimate, p-value and test statistic |
| `{base}_warnings`, `{base}_n_warnings`, `{base}_converged_LMM` | Fit warnings and whether the fit converged |
| `{base}_coef_LMM_abs`, `{base}_p_value_LMM_abs`, `{base}_t_value_LMM_abs (z-score)`, `{base}_warnings_abs`, `{base}_n_warnings_abs`, `{base}_converged_LMM_abs` | Longitudinal data, between groups only: the same on the absolute change |
| `status_LMM` (and `status_LMM_abs`) | How the p-value was obtained |
| `notes` | Notes from the fits |

`{base}` here is the bare letter: `A_p_value_LMM`, not `A_frequency_...`.

## P-value Summary

**Path:** `p_value_summary/{timepoints}-{groups}/p_value_summary_{test}_{timepoints}-{groups}.tsv` (one per test), plus a run-wide roll-up in `p_value_summary/significant_sites_summary/`

One row per site and test variant: the smallest p-value over the four bases and its Benjamini-Hochberg q-value. dN/dS, baseline presence and the score figures read these tables.

| Column | Description |
|--------|-------------|
| `period` | The comparison's `{timepoints}` label |
| `mag_id`, `contig`, `position`, `gene_id` | The site |
| `test_type` | The test variant, e.g. `two_sample_paired_tTest`, `single_sample_Wilcoxon`, `CMH`, `LMM_abs` |
| `group_analyzed`, `timepoint_analyzed` | As in the test table |
| `min_p_value` | The site's smallest p-value over the four bases |
| `source_file` | The test table the row came from |
| `q_value` | Benjamini-Hochberg q-value, corrected within one `test_type`, `group_analyzed` and `timepoint_analyzed` (per MAG when `statistics.fdr_group_by_mag_id` is true) |
| `p_value_status` | The row's label from the test table's `status_*` column |

The roll-up folder holds `significant_sites_mag_counts_long.tsv`, `significant_sites_mag_cell_stats_long.tsv`, `significant_sites_mag_counts_pivot.tsv` and `significant_sites_sig_sites.tsv`.

## Score Files

### MAG-Level Scores

**Path:** `scores/processed/combined/MAG/scores_{test_type}-{timepoints}-{groups}-MAGs.tsv`

Within-group tests add the group: `scores_single_sample-{timepoints}-{groups}_{group}-MAGs.tsv`. The CMH between-groups table adds the focus timepoint: `scores_cmh-{timepoints}-{groups}-MAGs-{focus}.tsv` (on single data `{focus}` is the timepoint itself). One row per MAG; one set of three columns per test variant (`{test}` = `tTest`, `Wilcoxon`, `tTest_abs`, `MannWhitney`, `LMM`, `CMH`, ...; within-group tables add the group, e.g. `tTest_treatment`).

**Standard tables (two-sample, LMM, single-sample, across-time tests, and CMH on single data):**

| Column | Description |
| ------ | ----------- |
| `MAG_ID` | MAG identifier |
| `domain`, `phylum`, `class`, `order`, `family`, `genus`, `species` | Taxonomy from the GTDB file |
| `total_sites_per_group_{test}` | Sites tested |
| `significant_sites_per_group_{test}` | Sites with a p-value below `statistics.p_value_threshold` in at least one base |
| `score_{test} (%)` | Percentage of significant sites: `(significant/total) × 100` |
| `grouped_by` | The grouping level, here `MAG_ID` |

**CMH between groups, longitudinal data (special calculation):**

| Column | Description |
| ------ | ----------- |
| `MAG_ID` | MAG identifier |
| `focus_timepoint` | The focus timepoint: the comparison's `later` timepoint |
| `significant_sites_per_group_CMH` | Differential significant sites (focus only) |
| `total_sites_per_group_CMH` | Number of common sites across both timepoints |
| `score_CMH (%)` | Percentage: `(differential sites / common sites) × 100` |
| `grouped_by` | `MAG_ID` |
| `domain` ... `species` | Taxonomy |

**Per-taxon tables:** `scores/processed/combined/{level}/scores_{test_type}-{timepoints}-{groups}-{level}.tsv` for each level in `analysis.taxa_score_levels` (CMH: `...-{level}-{focus}.tsv`). One row per taxon: the taxonomy columns down to `{level}`, the summed `total_sites_per_group_{test}` and `significant_sites_per_group_{test}`, `unique_MAGs` (MAGs in the taxon), `score_{test} (%)` and `grouped_by` (the level).

**Per-MAG intermediate files:** `scores/intermediate/MAG_scores_{timepoints}-{groups}/{mag}_score_{test_type}.tsv` (within-group tests add `_{group}`, CMH adds `_{focus}`): the same row for one MAG, before the MAGs are combined.

**Understanding the scores:**

- **Higher scores** indicate more genomic positions showing evolutionary signatures
- **Standard tests**: Direct measure of selection strength across the genome
- **CMH scores (longitudinal)**: Measure of timepoint-specific directional changes

### Gene-Level Scores

**Path:** `scores/processed/gene_scores_{timepoints}-{groups}/{mag}_{test_type}_gene_scores_{kind}.tsv`

Scores aggregated by gene; written only when `analysis.use_gene_scores` is on. Within-group tests add the group to the name (`{mag}_single_sample_{group}_...`). `{kind}` says how a site inside two overlapping genes is counted: `individual` (the site counts for each gene), `combined` (overlapping genes are kept together as one entry, e.g. `gene_9,gene_10`) and `overlapping` (only those joined entries; a header-only table when no genes overlap).

| Column | Description |
|--------|-------------|
| `gene_id` | Gene identifier |
| `total_sites_per_group_{test}` | Sites of the gene tested |
| `significant_sites_per_group_{test}` | Of those, sites below the significance threshold |
| `score_{test} (%)` | Percentage of significant sites |

### Outlier Gene Files

:::{warning}
**Experimental.** Outlier gene detection (binomial and Poisson tests, `alleleflux-outliers`) was not used or benchmarked in the AlleleFlux publication. It is off by default (`use_outlier_detection: False`); these files are only produced if you opt in. It needs `use_gene_scores: True` as well, because it reads the gene score tables.
:::

**Path:** `outlier_genes/{timepoints}-{groups}/{mag}_{test_type}_outlier_genes.tsv` (within-group tests add the group, e.g. `{mag}_single_sample_{group}_outlier_genes.tsv`; the CMH test adds the focus timepoint, `{mag}_cmh_{timepoint}_outlier_genes.tsv`)

Genes with exceptionally high scores (potential adaptive targets). One row per gene, and for each test variant `{test}` of the table (e.g. `tTest`, `Wilcoxon_abs`):

| Column | Description |
|--------|-------------|
| `gene_id` | Gene identifier |
| `mag_score_{test} (%)`, `gene_score_{test} (%)` | Share of significant sites in the whole MAG and in the gene |
| `total_sites_gene_{test}`, `significant_sites_gene_{test}` | The gene's tested and significant sites |
| `p_value_binomial_{test}`, `p_value_poisson_{test}` | Chance of at least this many significant sites in the gene if it had its MAG's share |

## dN/dS Analysis Outputs

Longitudinal data only. Two commands write this folder: `alleleflux-dnds-from-timepoints` (one job per subject) and `alleleflux-dnds-rollup` (one job per cell). See the [dN/dS Analysis Guide](../usage/dnds_analysis.md) for the method and for how to read the numbers.

### Layout: one folder per cell

A **cell** is a scope plus one group. The scope depends on the test chosen in [`dnds.dn_ds_test_type`](configuration.md#dnds): the timepoint pair (`{earlier}_{later}`) for a within-group test, the comparison (`{earlier}_{later}-{groupA}_{groupB}`) for a between-group test.

```text
dnds_analysis/
└── {scope}/
    └── {group}/                                        # one cell
        ├── dnds_mouse_genome_{scope}_{group}.tsv        # roll-up: subject × genome, whole-gene ratio
        ├── dnds_mouse_gene_{scope}_{group}.tsv          # roll-up: subject × genome × gene
        ├── dnds_genome_{scope}_{group}.tsv              # roll-up: one row per genome
        ├── dnds_mouse_genome_global_{scope}_{group}.tsv # roll-up: subject × genome, global ratio
        └── {subject}/                                   # one job per subject
            ├── {subject}_genome_status.tsv              # one row per genome the job looked at
            ├── no_eligible_mags                         # empty marker, only when no genome had a significant site
            └── {mag}/
                ├── {subject}_{mag}_{test}_{p_col}_ancestral_orfs.ffn
                ├── {subject}_{mag}_{test}_{p_col}_codon_events_ng86.tsv
                ├── {subject}_{mag}_{test}_{p_col}_gene_summary_ng86.tsv
                ├── {subject}_{mag}_{test}_{p_col}_mag_summary_ng86.tsv
                └── {subject}_{mag}_{test}_{p_col}_global_dnds_ng86_summary.tsv
```

"mouse" in the roll-up file names and `n_mice_*` in their columns mean *subject*; `n_cages_*` means *replicate*. `{test}` is the test word used in the per-site summary (for example `single_sample_tTest`, `CMH`, `LMM`) and `{p_col}` is `q_value` or `min_p_value`. All tables are plain (not gzipped) TSV.

Example: a within-group test on `pre`→`post`, group `control`, subject `subj1`, genome `MAG_001` gives `dnds_analysis/pre_post/control/subj1/MAG_001/subj1_MAG_001_single_sample_tTest_q_value_gene_summary_ng86.tsv` and the cell table `dnds_analysis/pre_post/control/dnds_genome_pre_post_control.tsv`.

### Per-subject files

**Status table** `{subject}_genome_status.tsv`: one row per genome that has at least one significant site for the job. It tells "looked and found nothing" apart from "could not look".

| Column | Description |
|--------|-------------|
| `mag_id` | Genome |
| `n_significant_sites` | Significant sites of this cell in the genome (each names exactly one gene) |
| `status` | `analysed`: both of the subject's samples are in the genome's cache and the sites were examined. `sample_not_in_cache`: the earlier or the later sample did not pass QC for this genome, so nothing could be examined |
| `n_codon_events` | Codons whose majority base changed (0 = examined, nothing changed) |

A genome with status `analysed` and no changed codon has only the `*_ancestral_orfs.ffn` file in its folder; the four tables below are written only when at least one codon changed. A `sample_not_in_cache` genome has no folder.

**Codon events** `*_codon_events_ng86.tsv`: one row per changed codon.

| Column | Description |
|--------|-------------|
| `mag_id`, `contig`, `gene_id`, `strand` | Where the codon is (`strand` is `1` or `-1`) |
| `contig_position`, `gene_position`, `codon_position` | The changed position(s): 0-based on the contig, within the gene, and within the codon. Comma-separated when more than one position of the codon changed |
| `codon_start_index` | 0-based start of the codon within the gene |
| `ancestral_allele`, `derived_allele` | Majority base in the earlier and the later sample (comma-separated when `k` > 1) |
| `ancestral_codon`, `derived_codon`, `ancestral_aa`, `derived_aa` | The codon and its amino acid before and after |
| `mutation_type` | `S` (same amino acid) or `NS` (different amino acid) |
| `k` | Number of positions changed in the codon (1, 2 or 3) |
| `frac_S`, `frac_NS` | Path-averaged synonymous and non-synonymous counts; they sum to `k` |
| `num_valid_paths` | Mutational paths that do not pass through a stop codon |
| `potential_S_codon`, `potential_NS_codon` | Possible synonymous / non-synonymous sites of the ancestral codon (sum to 3) |
| `potential_S_sites_gene`, `potential_NS_sites_gene` | The same, summed over every codon of the reconstructed ancestral gene |
| `is_valid` | `False` when every path hits a stop codon; such codons are left out of all sums |

**Gene summary** `*_gene_summary_ng86.tsv`: one row per gene with a changed codon: `mag_id`, `gene_id`, `total_frac_s`, `total_frac_ns`, `num_codon_events`, `potential_S_sites_gene`, `potential_NS_sites_gene`, `dN` (= `total_frac_ns` / `potential_NS_sites_gene`), `dS` (= `total_frac_s` / `potential_S_sites_gene`), `dN_dS_ratio` (empty when `dS` is 0).

**MAG summary** `*_mag_summary_ng86.tsv`: one row, the **whole-gene ratio** of the genome: `mag_id`, `total_frac_ns`, `total_frac_s`, `num_genes`, `potential_NS_sites`, `potential_S_sites` (summed over the genes that have a changed codon), `dN`, `dS`, `dN_dS_ratio`.

**Global summary** `*_global_dnds_ng86_summary.tsv`: a two-column `Metric` / `Value` table, the **global ratio** of the genome. Same observed counts as the MAG summary, but the possible sites are those of the changed codons only (each codon once). Rows: `Total Unique Codons Analyzed`, `Codons with k=1 (single change)`, `Codons with k=2 (two changes)`, `Codons with k=3 (three changes)`, `Invalid Codons (all paths hit stops)`, `Total Potential Non-Synonymous Sites (ns)`, `Total Potential Synonymous Sites (s)`, `Observed Non-Synonymous Substitutions (NS)`, `Observed Synonymous Substitutions (S)`, `pNS (NS / ns)`, `pS (S / s)`, `Global dN/dS (pNS/pS)`.

**Ancestral sequences** `*_ancestral_orfs.ffn`: the genes with significant sites, rebuilt from the earlier sample's majority bases. Record names are the gene names with an `ancestral_` prefix.

### Cell tables (roll-up)

Written by `alleleflux-dnds-rollup` once every subject of the cell has finished. Nothing is pooled across cells.

**`dnds_mouse_genome_{scope}_{group}.tsv`**: one row per subject and genome, taken from the status table and the MAG summary.

| Column | Description |
|--------|-------------|
| `subjectID`, `replicate` | The subject and its replicate from the sample sheet (the subject itself when the sheet has no `replicate` column) |
| `mag_id`, `status`, `n_significant_sites`, `n_codon_events` | As in the status table |
| `num_genes`, `total_frac_ns`, `total_frac_s`, `potential_NS_sites`, `potential_S_sites`, `dN`, `dS`, `dN_dS_ratio` | The MAG summary's numbers; empty when no codon changed or the sample was not in the cache. `dN_dS_ratio` is also empty when no synonymous change was seen |
| `strain_background` | Only with strain turnover on: the subject's word for this genome and timepoint pair from `strain_turnover/{mag}_strain_turnover.tsv` (`stable`, `strain_replacement`, `dominant_strain_change`, `strain_replacement+dominant_strain_change`, `undetermined`), or `not_in_strain_table` when that table has no row for the subject |

**`dnds_mouse_genome_global_{scope}_{group}.tsv`**: the same rows, with the global summary's numbers instead: `subjectID`, `replicate`, `mag_id`, `status`, `n_codon_events`, `total_frac_ns`, `total_frac_s`, `global_potential_NS_sites`, `global_potential_S_sites`, `global_dN`, `global_dS`, `global_dN_dS_ratio` (and `strain_background`). `global_dN` and `global_dS` are not proportions and can be above 1, because the yardstick is the changed codons only.

**`dnds_mouse_gene_{scope}_{group}.tsv`**: every gene summary of the cell stacked: `subjectID`, `replicate`, `mag_id`, `gene_id`, `num_codon_events`, `total_frac_ns`, `total_frac_s`, `potential_NS_sites_gene`, `potential_S_sites_gene`, `dN`, `dS`, `dN_dS_ratio`.

**`dnds_genome_{scope}_{group}.tsv`**: one row per genome, a summary of the whole-gene ratio over the cell's subjects.

| Column | Description |
|--------|-------------|
| `mag_id` | Genome |
| `n_mice_examined` | Subjects with status `analysed` |
| `n_mice_not_in_cache` | Subjects with status `sample_not_in_cache` |
| `n_mice_with_changes` | Examined subjects with at least one changed codon |
| `n_cages_with_changes` | Distinct replicates among those subjects |
| `n_mice_ratio_defined` | Subjects with a `dN_dS_ratio` (at least one synonymous change) |
| `median_dN_dS`, `min_dN_dS`, `max_dN_dS` | Over the subjects with a ratio |
| `mice_with_changes_by_strain_background` | Only with strain turnover on: the subjects with changes counted per strain word, for example `stable:4, undetermined:2` |

:::{note}
The median leans low. A subject with non-synonymous changes but no synonymous change has no ratio and drops out of the median, while a subject with synonymous changes but no non-synonymous change stays in at 0. Compare `n_mice_with_changes` with `n_mice_ratio_defined` before reading `median_dN_dS`.
:::

## Strain Turnover and Baseline Presence Outputs

Written only when the corresponding `analysis.use_*` flag is on. See the [Strain Turnover and Baseline Presence guide](../usage/strain_turnover_analysis.md).

### Pairwise ANI

**Path:** `pairwise_ani/{mag}_pairwise_ani.tsv`, `pairwise_ani/{mag}_pairwise_ani_samples.tsv`

One row per compared sample pair.

| Column | Description |
|--------|-------------|
| `compared_bases_count`, `percent_genome_compared`, `coverage_overlap` | Positions with ≥ `min_cov` reads in both samples, and that as a fraction of the genome |
| `consensus_SNPs`, `conANI` | Positions whose majority base differs, and 1 − that / compared |
| `population_SNPs`, `popANI` | Positions sharing no allele, and 1 − that / compared |
| `min_cov` | The depth gate the metric was computed with |
| `subjectID_1/2`, `group_1/2`, `time_1/2`, `replicate_1/2` | Each sample's metadata |

### Strain Turnover

**Path:** `strain_turnover/{mag}_strain_turnover.tsv`, `strain_turnover/{mag}_turnover_rollup.tsv`

One row per subject × transition.

| Column | Description |
|--------|-------------|
| `transition`, `sample_t1`, `sample_t2` | The earlier and later sample of this subject |
| `compared_bases_count`, `percent_genome_compared`, `conANI`, `popANI` | Copied from the pair |
| `strain_replacement` | popANI < `pop_threshold`; `<NA>` when undetermined |
| `dominant_strain_change` | conANI < `con_threshold`; `<NA>` when undetermined |
| `background` | `stable`, `strain_replacement`, `dominant_strain_change` or `undetermined` |
| `frequency_shift`, `min_compared`, `pop_threshold`, `con_threshold`, `min_cov` | Provenance: the thresholds the verdicts were called with |

### Replacement Classification

**Path:** `strain_turnover/replacement_classification.tsv`

One row per MAG × group × transition × metric (`strain_replacement` and `dominant_strain_change` stacked in a `metric` column).

| Column | Description |
|--------|-------------|
| `n_mice_with_call`, `n_mice_undetermined`, `n_mice_changed` | Mice with a verdict, without one, and with a True verdict |
| `majority_mice_changed`, `any_mouse_changed`, `all_mice_changed`, `no_mouse_changed` | Mouse-block flags. **Blank** when fewer than `min_voters` mice had a verdict: a blank means "no verdict", never "not changed" |
| `strain_status` | **The column to filter on.** Under the default `vote_rule: majority`: `replaced` (at least `min_voters` mice with a verdict, more than half changed), `not_replaced` (at least `min_voters`, half or fewer changed), `too_few_voters` (1 to `min_voters`-1), `no_voters` (none), and `tie` (exactly half, only with `tie: unresolved`). With `vote_rule: any` or `all` the line between the first two moves; the last three do not |
| `n_replicates_with_call`, `n_replicates_changed`, `majority_replicates_changed`, `all_replicates_changed` | Replicate block; whether a replicate counts as changed follows `replicate_rule` (by default: if the mean ANI of its mice with a verdict is below the threshold). Flags blank under the same floor, counted in replicates |
| `strain_status_replicates` | The same status word with replicates as the voters |
| `min_voters`, `vote_rule`, `tie_rule`, `replicate_rule` | The settings that produced the row |

A key is in one of three situations (replaced, checked and not replaced, not
checkable) and a True/False flag can hold only two. Keep
`strain_status == "not_replaced"` to select verified MAGs; testing a flag for
`True` would let every unchecked MAG through.

### Baseline Presence

**Path:** `baseline_presence/{comparison}_{family}_{statistic}_baseline_presence.tsv.gz` (long), `..._summary.tsv`, `..._rising.tsv`

Long table: one row per significant site × allele × sample, with `allele_reads`, `total_reads`, `detection_threshold_reads`, `allele_frequency`, `allele_status` (`present`, `below_detection`, `absent`, `not_covered`; `not_covered` covers both "too few reads" and "position removed for this sample by the site-depth filter", since neither leaves a cache row), `origin_in_own_mouse`, and optionally `strain_background`. Two sample-context columns, `collection_date` (ISO `YYYY-MM-DD`, e.g. `2017-01-10`) and `cohort`, are copied from the metadata when it has them and are blank otherwise (see [inputs](inputs.md), optional columns).

Summary: one row per site × allele. Sample-count columns (`origin_any_mouse`, `n_{earlier}_samples_allele_present`, `n_{earlier}_samples_covered`, `n_replicates_with_allele_at_{earlier}`, `{earlier}_mice_allele_present`, `{later}_mice_allele_present` (the carriers), `n_mice_standing_variation`, `n_mice_de_novo_candidate`, ...) apply the presence rule; read-count columns (`total_reads_{tp}`, `allele_reads_{tp}`, `allele_frequency_{tp}`) are unfiltered sums over every sample at that timepoint. Two reporting-only columns say how hard the baseline was looked at (no verdict depends on them): `n_baseline_reads`, the reads at the position over the *covered* baseline samples only, and `n_carriers_own_baseline_absent`, the carriers whose own earlier sample was covered and clean, the strictest per-mouse evidence of a new allele. Timepoint names in column headers are the comparison's own labels.

Five witness-count columns follow `n_carriers_own_baseline_absent` in the summary and in the rising table. They are **always in the header**. They are filled only when the run names its pre-treatment timepoints (`analysis.baseline_presence.pre_treatment_timepoints`, dated `cohort` scope only) and are empty otherwise. A *witness* is a covered baseline sample of the row; it is *pre-treatment* when its timepoint label is in the list and *on-treatment* when it is not.

| Column | Counts |
|---|---|
| `n_pre_treatment_witnesses_covered` | Pre-treatment witnesses |
| `n_pre_treatment_witnesses_allele_present` | Of those, the ones carrying the allele (presence rule) |
| `n_pre_treatment_witnesses_below_detection` | Of those, the ones with a few reads of the allele under the detection bar. They do not carry it, so they never make it standing; a `first_seen_after_treatment_began` label with a count here is a weaker call |
| `n_on_treatment_witnesses_covered` | On-treatment witnesses |
| `n_on_treatment_witnesses_allele_present` | Of those, the ones carrying the allele |

The two `covered` counts add up to `n_{earlier}_samples_covered` and the two `allele_present` counts to `n_{earlier}_samples_allele_present`. With the list set, `origin_any_mouse` can also read `first_seen_after_treatment_began` (see [Three labels](../usage/strain_turnover_analysis.md#three-labels-pre_treatment_timepoints)).

Rising table: the summary's columns plus `rose_in`, `frequency_change`, `n_replicates`, `n_mice`; one row per (site, allele, group the allele rose in). At a biallelic site both alleles are candidates and both are listed in the summary, but only one rose; the one that fell was the common allele at baseline and always reads standing. The rising table leaves it out, and checks end-point presence in the `rose_in` group only. Count standing vs de novo from this table.

### Rising Origin

**Path:** `baseline_presence/rising_origin/rising_origin_summary.tsv`, `rising_origin_alleles.tsv`

Written by `alleleflux-rising-origin` once every comparison's rising table exists. Each rising allele gets one origin:

| origin | meaning |
|---|---|
| `standing_variation` | present in at least one covered earlier sample; in a run that names its pre-treatment timepoints, in at least one covered **pre-treatment** witness |
| `first_seen_after_treatment_began` | only in a run that names its pre-treatment timepoints: present in at least one covered witness, but in none sampled before treatment began. A label, not a proof: the allele may have arisen under treatment, or it may have been there all along in no sampled pre-treatment witness. Never relabelled by the cluster rule or the strain gate |
| `de_novo` | earlier samples covered, the allele in none of them |
| `de_novo_below_detection` | a few earlier reads, under the detection bar |
| `new_strain` | de novo, but the strain gate says the allele most likely arrived with a new strain: the group's across-cage vote says replaced (gate `group`), or more than half of the allele's own carriers changed strain (gate `carrier`) |
| `strain_undetermined` | de novo, but the strain gate could not say: fewer than `min_determined_carriers` carriers with a per-mouse verdict (gate `carrier`), or a group vote that is neither replaced nor not replaced: too few voters, no voters, not in the table, a tie (gate `group`). Never counted as de novo |
| `block_event` | de novo (either flavour) with more than `max_de_novo_neighbours` other de novo alleles within `cluster_window_bp` on the same contig, in the same group, at any age: one imported or recombined chunk, never counted as independent mutations. `block_id` (`{mag}:{contig}:{group}:{k}`) names the block and `n_de_novo_neighbours` the count; both columns are in the allele table for every row |
| `not_present_later` | no covered later sample of the group shows it |
| `baseline_not_covered` | no earlier sample deep enough to judge |

The first five are verdicts and are counted in `n_called`; `block_event`, `strain_undetermined` and the last two are not, so a block or an undetermined strain drops out of `n_called` and lowers the de novo share. An allele labelled `first_seen_after_treatment_began` would read `standing_variation` without the pre-treatment list, so `n_called` is the same number with and without it. Two different letters rising at the *same* position (possible only at a site where three or four bases were tested) are two alleles 0 bp apart and form a block: two independent mutations at one base in one group is about as unlikely as it gets, while reads from a related strain mapping with a mismatch there, or an imported chunk carrying a different letter, produce exactly this picture; neither is two clean de novo events. The cluster rule runs before any strain gate, on every de novo candidate, because adjacency is a fact about positions and a gate that ran first could hide a block member's neighbours. With strain turnover on, every allele is joined to its MAG's verdict for that period: a within-group allele reads the group it rose in, and a between-group allele reads both groups and takes the dirtier arm. A MAG never classified is `unverified` (`strain_status = not_in_strain_table`).

**The strain gate** (`--strain_gate`, config `analysis.baseline_presence.strain_gate`) decides which verdict relabels a de novo allele; only the two de novo flavours are ever relabelled. Two verdicts are available and **both are written to every row** whenever their input was given, whatever the gate: under `group` the carrier columns are reporting only, under `carrier` the group columns are. The gate decides which is *read*, so the two can always be compared on the same run.

- the *group* verdict (`strain_status`, `strain_class`): the across-cage vote of the replacement-classification table for the allele's MAG, group and period;
- the *carrier* verdict (`carrier_strain_status`, `n_carriers`, `n_carriers_determined`, `n_carriers_strain_changed`): the mice carrying the allele at the later timepoint (`{later}_mice_allele_present` in the rising table) looked up in the per-mouse `{mag}_strain_turnover.tsv` for the allele's period; a carrier is *determined* when its `dominant_strain_change` verdict is not blank and *changed* when it is true; more than half changed → `new_strain_carriers`, fewer determined than `min_determined_carriers` (default 3) → `strain_undetermined`, otherwise `same_strain_carriers`. A MAG with no turnover table is `strain_undetermined` with a warning.

| gate | relabels from | replaced / new strain carriers | not replaced / same strain | anything else |
|---|---|---|---|---|
| `carrier` (default) | the carrier verdict | `new_strain` | kept | `strain_undetermined` |
| `group` | the group verdict | `new_strain` | kept | `strain_undetermined` |
| `both` | both: one undetermined verdict → `strain_undetermined` (removed, not explained); else one replaced / new-strain verdict → `new_strain`; else kept | | | |
| `none` | nothing | | | |

Allele table (`rising_origin_alleles.tsv`): one row per rising allele with its `origin`, the five witness-count columns of its rising-table row (`n_pre_treatment_witnesses_covered` ... `n_on_treatment_witnesses_allele_present`; empty when the run names no pre-treatment timepoints), `block_id`, `n_de_novo_neighbours` and the strain columns described above.

Summary (`rising_origin_summary.tsv`): one row per floor × comparison × group × strain class × origin, zero counts included, with `n_alleles`, `n_mags`, `n_rising`, `n_called`, `pct_of_all` (of every rising allele in the block) and `pct_of_called` (of the verdicts). The `first_seen_after_treatment_began` rows are there only when the run made the split; the command reads that from the rising tables themselves (their witness-count columns are filled). Strain classes are each class present plus `all`; without strain verdicts only `all`, with no floor. Comparisons and groups are never pooled.

## Gene-Level De Novo Accumulation

**Path:** `gene_de_novo/{comparison}/gene_de_novo_tests_{comparison}.tsv` (one per comparison) plus three files per MAG: `{mag}_gene_de_novo_events.tsv`, `{mag}_gene_de_novo_genes.tsv`, `{mag}_gene_de_novo_cages.tsv`

Written by `alleleflux-gene-de-novo` when `use_gene_de_novo` is on (longitudinal only). The cage (`group` × `replicate`) is the replicate throughout; see the [Gene De Novo guide](../usage/gene_de_novo_analysis.md) for the method.

**Events** (`{mag}_gene_de_novo_events.tsv`): one row per candidate rise, a (cage, contig, position, letter) whose cage-average share went up in the mean-change table, with the columns of the rise (`contig`, `position`, `gene_id`, blank between genes, `replicate`, `group`, `allele`, `diff_mean`, `subjectID_count`) and the verdict: `origin` (`de_novo`, `de_novo_below_detection`, `standing_variation`, `first_seen_after_treatment_began`, `block_event`, `new_strain`, `strain_undetermined`, `not_present_later`, `baseline_not_covered`; the same words as [rising origin](#rising-origin), judged per cage; `first_seen_after_treatment_began` appears only when the run names its pre-treatment timepoints), `block_id` (`{mag}:{contig}:{group}|{replicate}:{k}`: blocks never span two cages), `n_de_novo_neighbours`, `carriers` (the cage's later-timepoint mice carrying the letter), `n_carriers`, `carrier_strain_status`, `n_carriers_determined`, `n_carriers_strain_changed`, `n_baseline_samples_covered`, `n_baseline_samples_present`. The two de novo flavours count as events; a `block_event` counts only under `block_rule: once`. `first_seen_after_treatment_began` is a reported label and never an event, so the genes, cages and tests tables are the same with and without the pre-treatment list; the events table gets no extra column for it.

**Genes** (`{mag}_gene_de_novo_genes.tsv`): one row per gene × cage, zero rows kept: `n_de_novo` (counted events in the gene), `n_de_novo_strict` (how many of those are worded exactly `de_novo`, the rest being `de_novo_below_detection` or, under `block_rule: once`, block rows; a reported count that no test reads; 0 when the cage does not enter), `n_block_excluded` (block rows dropped by `block_rule: exclude`), `covered_bp` (readable bases of the gene in that cage: the denominator, never the gene length), `gene_length`, `covered_fraction`, `entered` (readable above `min_gene_covered_fraction`; a cage that does not enter reports `covered_bp` 0 and `n_de_novo` 0 so the tests never see it), `rate` (`n_de_novo / covered_bp`, blank when not entered). Overlapping genes: a position inside two genes carries both ids joined by a comma in the events table (`gene_10,gene_9`), and an event there counts for each of the two genes, because each gene's `covered_bp` includes the shared bases. The cage total counts it once, so the genes' counts can sum to more than `n_de_novo_total`.

**Cages** (`{mag}_gene_de_novo_cages.tsv`): one row per cage: `n_de_novo_total` (every counted event of the cage, between genes included) and `covered_bp_total` (readable bases of the whole genome). These are the "fair share" numbers of Test A.

**Tests** (`gene_de_novo_tests_{comparison}.tsv`): one row per MAG × gene over every MAG of the comparison, 57 columns for a comparison of two groups. Each test reports three p-values, each with its own q-value. **The exact one is the result**; the chi2 and F ones are second opinions that ask whether the cages agree. How to read the three together: [Which p-value to read](../usage/gene_de_novo_analysis.md#which-p-value-to-read).

Leading columns: `mag_id`, `gene_id`, `gene_length`, `min_covered_fraction` (the smallest covered fraction among the entered cages).

Per group `{g}` (18 columns; Test A, the gene against its genome):

| column | meaning |
|---|---|
| `n_cages_{g}` | entered cages |
| `n_de_novo_{g}` | their counted events in the gene: the number both tests use |
| `n_de_novo_strict_{g}` | how many of those events are worded exactly `de_novo`; reported only, no statistic reads it; see [Two words, one count](../usage/gene_de_novo_analysis.md#two-words-one-count-and-a-second-number-beside-it) |
| `n_cages_hit_{g}` | entered cages with at least one event in the gene |
| `max_events_one_cage_{g}` | the largest count in one entered cage; 1 means the events are spread, 2 or more means a cage holds a clump |
| `events_per_cage_{g}` | the piles themselves: every entered cage that holds at least one of the gene's events, as `name:count`, largest pile first, equal piles by cage name (`cage_7:3, cage_2:1, cage_9:1`); blank when the group has no event in the gene; reported only. The two counts above summarise this list. A cage that leads it in gene after gene of one genome runs hot across that genome |
| `clump_flag_{g}` | blank, `clump_no_discount` or `clump_discounted` (table below); reported only |
| `expected_{g}` | the sum over cages of the cage's genome-wide events × the gene's share of the cage's readable genome |
| `rate_ratio_vs_genome_{g}` | observed events over expected events |
| `dispersion_{g}` | cage disagreement (quasi-Poisson scale, floored at 1): the number the two second opinions divide the statistic by |
| `df_resid_vs_genome_{g}` | spare cages: cages used − 1. A cage with no event anywhere in the genome expects 0 in every gene and is not used |
| `lrt_vs_genome_{g}` | the likelihood-ratio statistic before the discount |
| `p_value_exact_vs_genome_{g}`, `q_value_exact_vs_genome_{g}` | **the result.** The exact Poisson chance of at least `n_de_novo_{g}` events when `expected_{g}` were due. A gene with no event reads 1 |
| `p_value_chi2_vs_genome_{g}`, `q_value_chi2_vs_genome_{g}` | second opinion: the discounted statistic on the normal curve |
| `p_value_f_vs_genome_{g}`, `q_value_f_vs_genome_{g}` | second opinion: the same discounted statistic on the t curve with `df_resid_vs_genome_{g}` spare cages (blank when only one cage is used: no spare cage) |
| `note_{g}` | why the group's test did not run (table below) |

All three Test A p-values ask one question only, "more events than the gene's share?". A gene with fewer events than its share reads near 1 in each; no column can call a cold gene.

Between the groups `{a}` and `{b}` (15 columns; Test B):

| column | meaning |
|---|---|
| `rate_{a}`, `rate_{b}` | pooled events per readable base |
| `rate_ratio_{a}_vs_{b}` | the first rate over the second (infinite when the second group has no event) |
| `dispersion_between` | cage disagreement around the two group rates, floored at 1 |
| `df_resid_between` | spare cages: cages − 2 |
| `lrt_between` | the likelihood-ratio statistic before the discount |
| `clump_flag_between` | the flag word for a clump in either group, read with `dispersion_between` |
| `p_value_best_between` | the smallest exact p-value the gene's total events could give (all of them in one group); it decides whether the gene is in the correction family |
| `p_value_exact_between`, `q_value_exact_between` | **the result.** The exact binomial chance of a split at least this lopsided when both groups collect events at the same rate per readable base; two-sided |
| `p_value_chi2_between`, `q_value_chi2_between` | second opinion: the discounted statistic on chi-square with 1 df; two-sided |
| `p_value_f_between`, `q_value_f_between` | second opinion: the same discounted statistic on F(1, `df_resid_between`); two-sided |
| `note_between` | why Test B did not run, or `out_of_reach` (table below) |

The p-value without the discount is not stored; it can be rebuilt from a kept column (`lrt_*`). Test B: `scipy.stats.chi2.sf(lrt_between, 1)`. Test A (one-sided): `scipy.stats.norm.sf(sign(rate_ratio_vs_genome − 1) × sqrt(lrt_vs_genome))`.

| `clump_flag` | rule | what it tells the reader |
|---|---|---|
| (blank) | no entered cage holds 2 or more of the gene's events | the events are spread over cages; read the exact p-value |
| `clump_no_discount` | a cage holds 2 or more, and the cage disagreement is 1 (or could not be computed) | the discount did not react, so the chi2 and F columns give no protection on this row; weigh the two count columns |
| `clump_discounted` | a cage holds 2 or more, and the cage disagreement is above 1 | the discount reacted; compare the exact p-value with the F one |

The flag never changes a p-value, a q-value or a family. The word says whether the discount moved, not by how much (read `dispersion_*` for the size). In Test B, two events in one cage of two equal-sized groups with equal readable bases give a disagreement of exactly 1, so a lone pair reads `clump_no_discount`; with unequal groups the same pair can read a little above 1 (1.15 in the larger group of 16 against 12 cages) and `clump_discounted`.

| note | meaning |
|---|---|
| (blank) | tested. For Test A this includes a gene with no event in the group but a non-zero expectation: rate ratio 0, exact p-value 1, statistic 2 × `expected_{g}`, dispersion 1 |
| `below_cage_floor` | fewer entered cages than `quality_control.min_sample_num` in that group (Test B: in either group); nothing tested |
| `no_events` | Test B only (`note_between`): neither group has an event in the gene, so there is nothing to compare; no p-value |
| `no_exposure` | the expectation is zero (the group's cages have no event anywhere in the genome, or no readable base in the gene); nothing to compare against |
| `no_residual_df` | Test B with one cage per group: no replicate, no verdict; the rate ratio is reported, no p-value of any kind |
| `out_of_reach` | Test B only: the gene was tested and keeps its three p-values, but its best case does not beat the family's bar (`p_value_best_between` is above `alpha / K`, Tarone's rule), so it is left out of the correction and its three q-values are blank. The bar is stricter than `alpha` itself, so a gene whose best case lies between the two is left out as well; K is not stored. When no gene beats the bar, every tested gene reads this note |

Benjamini-Hochberg gives every p-value column its own q-value, per MAG when `statistics.fdr_group_by_mag_id` is true, otherwise over every gene of the comparison across all its MAGs. **Test A** (per group): the family is **every gene that was examined** (at the cage floor, with a non-zero expectation), hit or not, and each q column is corrected over those of them that have its p-value: all of them for `exact` and `chi2`, and for `f` the genes with more than one kept cage (the `f` p-value is blank otherwise, so its family can be smaller). A gene that could have been hit and was not still counts in the correction, otherwise only the genes that were hit would be corrected over and single-event genes would pass together whenever events are rare. **Test B**: the family is the tested genes whose best case is at or below `alpha / K`, found by Tarone's rule from `p_value_best_between` at `statistics.p_value_threshold` (`--significance_level`); the three q columns share that one family, so the same genes are compared under three calculators. A tested gene outside it reads `out_of_reach`; on sparse data that can be every tested gene. Untested genes keep blank q-values. See [Which genes count in the correction](../usage/gene_de_novo_analysis.md#which-genes-count-in-the-correction).

## Figures and run report

Written by the local rules `plot_scores` and `run_report` when `analysis.figures.enabled` is on (the default), for every comparison that has combined MAG score tables; nothing when `analysis.allele_analysis_only` is on. See the [Score Figures and Run Report guide](../usage/figures_and_report.md).

**Path:** `figures/{comparison}/`, `figures/run_report.html`

| File | Description |
|------|-------------|
| `figures/{comparison}/score_heatmap_{family}.png` | Rows = every MAG tested in any cell of the family (taxonomy order, or tree tip order with `tree_path`), a phylum strip, then one tile per cell (parallelism per group, divergence) coloured by score 0-100 %, with the smallest BH q as stars (`***` < 0.001, `**` < 0.01, `*` < threshold); grey = not tested in that cell |
| `figures/{comparison}/score_boxplot_{family}.png` | One box per cell, one dot per MAG, a grey line joining a MAG's two parallelism scores, `n=` under each box |
| `figures/{comparison}/score_boxplot_{family}_by_phylum.png` | The same, one panel per phylum with at least `min_mags_per_phylum` MAGs; smaller phyla pooled as `other` |
| `figures/{comparison}/score_figures.done` | The figure files written for the comparison (the workflow's sentinel); `.pdf` files alongside or instead of `.png` under `format: both` / `pdf` |
| `figures/run_report.html` | One self-contained page: run and QC settings, the sample-and-MAG funnel per comparison, MAGs tested and MAGs with a significant site (`min_q_value < threshold`) per test cell, the site-depth filter per timepoint, and every PNG figure embedded with a caption |

`{family}` is one of `ttest`, `ttest_unpaired`, `wilcoxon`, `mannwhitney`, `lmm`, `cmh`; a family with no score table is skipped.

## File Format Notes

- Per-site test tables are gzip-compressed TSV (`.tsv.gz`); the allele-frequency cache and the allele-analysis files are Parquet; most other tables are plain TSV
- Position numbering is **0-based**
- Missing values: `NaN` or empty string
- p-values: [0, 1] range; significant sites typically p < 0.05
- Allele frequencies: [0, 1] range (proportion of reads)

See also: [Interpreting Results](../usage/interpreting_results.md), [CLI Reference](cli_reference.md)
