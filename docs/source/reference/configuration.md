# Configuration Reference

This page lists every setting of the AlleleFlux config file (a YAML file), section by section. The usual way to make a config is to copy the template, set your input paths, the data type, the timepoints and the groups, and keep the other defaults. The quick start below shows those few keys; each section then lists its settings in a table. How the workflow checks some settings, and other background, is in [Details](#details).

## Quick Start

Copy the template configuration:

```bash
cp $(python -c "import alleleflux; print(alleleflux.__path__[0])")/smk_workflow/config.template.yml my_config.yml
```

Edit `my_config.yml` with your file paths and analysis parameters. Or run the interactive wizard, `alleleflux init-config --output my_config.yml`, which asks for the paths and main settings and writes every option.

The keys you always set:

```yaml
input:
  fasta_path: /path/to/combined_mags.fasta
  prodigal_path: /path/to/prodigal_genes.fna
  metadata_path: /path/to/sample_metadata.tsv
  gtdb_path: /path/to/gtdbtk.bac120.summary.tsv
  mag_mapping_path: /path/to/mag_mapping.tsv

output:
  root_dir: ./alleleflux_output

analysis:
  data_type: longitudinal        # or single
  timepoints_combinations:
    - earlier: pre               # single data: - timepoint: "pre"
      later: post
  groups_combinations:
    - treatment: "treatment"
      control: "control"
```

Group names and timepoint labels must not contain an underscore (`_`); see [Timepoints and groups](#timepoints-and-groups).

## Core Parameters

**run_name** (optional)

Unique identifier for this analysis.

```yaml
run_name: my_study_2024
```

---

### input

Paths to required input files.

| Parameter | Description |
|-----------|-------------|
| `fasta_path` | Path to the combined reference FASTA file containing all MAG contigs. Header format should be `<MAG_ID>.fa_<contig_ID>`. |
| `prodigal_path` | Path to Prodigal gene predictions (nucleotide FASTA). Gene IDs must match contig IDs in the reference FASTA. |
| `metadata_path` | Path to sample metadata TSV file. Must contain columns: `sample_id`, `bam_path`, `subjectID`, `group`, `replicate`. For longitudinal data, also include `time`. |
| `gtdb_path` | Path to GTDB-Tk taxonomy file (`gtdbtk.bac120.summary.tsv`). Used for taxonomic aggregation of scores. |
| `mag_mapping_path` | Path to contig-to-MAG mapping file (TSV with the columns `mag_id` and `contig_id`, both required). |
| `profiles_path` | *(Optional)* Path to an existing `profiles/` directory from a prior run. Reuses **only** the Step 1 pileup output; QC and the allele-frequency cache are still rebuilt. See [Artifact Reuse and Null Runs](../usage/artifact_reuse_and_null_runs.md). |
| `reuse_from` | *(Optional)* Path to a completed run's **data-type output dir** (e.g. `.../output/longitudinal`). Reuses profiles **+ QC + allele-frequency cache** — only the group-dependent tail re-runs. Works standalone (no permutation required). See [Artifact Reuse and Null Runs](../usage/artifact_reuse_and_null_runs.md). |

**Example:**

```yaml
input:
  fasta_path: /path/to/combined_mags.fasta
  prodigal_path: /path/to/prodigal_genes.fna
  metadata_path: /path/to/sample_metadata.tsv
  gtdb_path: /path/to/gtdbtk.bac120.summary.tsv
  mag_mapping_path: /path/to/mag_mapping.tsv
```

---

### output

Output directory configuration.

| Parameter | Description |
|-----------|-------------|
| `root_dir` | Root directory for all output files. Subdirectories will be created for each analysis step. |

**Example:**

```yaml
output:
  root_dir: ./alleleflux_output
```

---

### analysis

Core analysis settings.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `data_type` | `longitudinal` | Type of analysis: `single` (one timepoint) or `longitudinal` (multiple timepoints). The longitudinal-only analyses (`use_dnds`, `use_regional_contrast`, `use_baseline_presence`, `use_strain_turnover`, `use_gene_de_novo`) cannot be switched on for `single` data. What is checked when the run starts: see [Details](#checks-when-a-run-starts). |
| `allele_analysis_only` | `false` | If true, only run allele frequency analysis without statistical tests. |
| `save_archival_changes` | `false` | If true, the allele-analysis step also writes `{mag}_allele_frequency_changes.parquet`: the per-subject change table with the frequency and coverage columns of both timepoints. No later step reads it, and it needs much more memory on large MAGs. |
| `use_lmm` | `true` | Enable Linear Mixed Models (LMM). Only for designs where each replicate appears in both groups; when each replicate belongs to one group only its p-values are arbitrary, also in a longitudinal run where every replicate is sampled at both timepoints, see [When the mixed model can be used](../examples/use_cases.md#when-the-mixed-model-can-be-used). |
| `use_significance_tests` | `true` | Enable two-sample (t-test, Mann-Whitney) and single-sample statistical tests. Best for simple comparisons. |
| `use_cmh` | `true` | Enable Cochran-Mantel-Haenszel tests for stratified categorical analysis. Best for detecting consistent directional changes. |
| `use_dnds` | `true` | Enable dN/dS (Nei-Gojobori) evolutionary-rate analysis. **Longitudinal data only.** Set to `false` to skip the dN/dS step entirely (its parameters live under the top-level [`dnds`](#dnds) section). |
| `use_pairwise_ani` | `false` | Pairwise conANI/popANI between QC-passing sample pairs, one job per tested MAG (see [`pairwise_ani`](#pairwise_ani-strain_turnover-and-baseline_presence)). |
| `use_strain_turnover` | `false` | Per-mouse strain-background verdicts per MAG plus the all-MAG classification. Requires `use_pairwise_ani` and longitudinal data. |
| `use_baseline_presence` | `false` | For each significant site, was the allele present at the earlier timepoint? One job per comparison, after the statistics. |
| `use_gene_de_novo` | `false` | Gene-level de novo accumulation: which genes collect new alleles faster than their genome (per group) or than the other group, with the cage as the replicate. One job per comparison, after the allele-frequency step; longitudinal only, off under `allele_analysis_only`. See the [Gene De Novo guide](../usage/gene_de_novo_analysis.md) and [`gene_de_novo`](#gene_de_novo). |
| `use_regional_contrast` | `false` | **Experimental**, off by default. Regional contrast: genes or windows whose allele frequencies evolve differently in the two groups. Longitudinal data only; it reads the raw allele-frequency changes (no preprocessing). Its settings are in the top-level [`regional_contrast`](#regional_contrast) section. |
| `run_within_group_tests` | `true` | `false` skips the within-group (across-time) tests, `single_sample`, `lmm_across_time` and `cmh_across_time`, and keeps only the between-group tests. Permuted (null) runs set it to `false` unless the config says otherwise, since a divergence null needs only the between-group test. |
| `use_gene_scores` | `false` | Gene-level significance scores (`alleleflux-gene-scores`), written under `scores/processed/gene_scores_{timepoints}-{groups}/`. Needs the Prodigal gene predictions (`input.prodigal_path`). |
| `use_outlier_detection` | `false` | **Experimental**, off by default. Outlier genes (`alleleflux-outliers`): compares each gene's score with its MAG's score, with binomial and Poisson tests. Requires `use_gene_scores: true` as well, since it reads the gene score tables. |
| `taxa_score_levels` | all six levels | Taxonomy levels at which MAG scores are also aggregated: any of `phylum`, `class`, `order`, `family`, `genus`, `species` (the template lists all six). The MAG level is always computed. `[]`, or leaving the key out, gives the MAG level only. |
| `figures.enabled` | `true` | Score heatmaps and boxplots per comparison and test family, plus one HTML run report, once the scores exist (see the [Score Figures and Run Report guide](../usage/figures_and_report.md)). `false` = no figures, no report. Off automatically under `allele_analysis_only`. Heatmap stars use `statistics.p_value_threshold`. |
| `figures.families` | `[]` | Families to draw: a subset of `ttest`, `ttest_unpaired`, `wilcoxon`, `mannwhitney`, `lmm`, `cmh`; `[]` = every family that has a score table. |
| `figures.tree_path` | `""` | Optional Newick tree with MAG ids as tip names; heatmap rows follow its tip order instead of taxonomy, MAGs absent from the tree go below a divider. An input of the figure rule, so a new tree redraws the figures. |
| `figures.format` | `png` | `png`: PNG only; `pdf` (or `both`): PNG plus a PDF copy of every figure. A PNG is always written because the report embeds PNGs. |
| `figures.min_mags_per_phylum` | 3 | By-phylum boxplot: a phylum with fewer MAGs than this is pooled into one `other` panel. |
| `timepoints_combinations` | Required | List of timepoint combinations to analyze (see below). |
| `groups_combinations` | Required | List of group pairs to compare (see below). |

:::{seealso}
For detailed information about statistical tests and score calculations, see [Statistical Tests Reference](statistical_tests.md).
:::

### Timepoints and groups

Group names and timepoint labels must not contain an underscore (`_`). The workflow joins them with `_` in folder and file names (for example `pre_post-treatment_control`) and splits those names on `_` again to get the names back, so a name like `high_fat` would be read as two names.

**Timepoints Configuration:**

For longitudinal analysis, specify each comparison as its **earlier** and **later** timepoint (names exactly as in the metadata's `time` column):

```yaml
analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: pre
      later: post  # The later/derived timepoint
    - earlier: pre
      later: mid
```

**The later timepoint is the focus.** Everything directional reads the order from these two keys: the allele-frequency change is later minus earlier, dN/dS treats the later timepoint as the derived state and the earlier one as ancestral, and the CMH score counts sites that became significant at the later timepoint. There is no separate `focus` key; an entry spelled any other way stops the run with a message showing the expected spelling. If the sample sheet has collection dates, the order is checked against them: see [Details](#checks-when-a-run-starts).


**Examples:**

```yaml
# Typical longitudinal study: Day 0 → Day 30
analysis:
  timepoints_combinations:
    - earlier: day0
      later: day30  # day30 is derived, day0 is ancestral

# Treatment study: Baseline → Post-treatment
analysis:
  timepoints_combinations:
    - earlier: baseline
      later: treated  # treated is the derived state
```

For single timepoint analysis:

```yaml
analysis:
  data_type: single
  timepoints_combinations:
    - timepoint: baseline
```

**Groups Configuration:**

Specify pairs of groups to compare. Each entry names a `treatment` group and a `control` group, spelled as in the metadata's `group` column (no `_` in a name):

```yaml
analysis:
  groups_combinations:
    - treatment: "treatment"
      control: "control"
    - treatment: "highfat"
      control: "standard"
```

---

### quality_control

Parameters for filtering samples and positions.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `min_sample_num` | `4` | Minimum number of replicates per group (for paired tests and CMH: replicates present in both groups) a MAG needs to be tested. MAGs with fewer are marked as ineligible. Must be a whole number of 2 or more: one sample has no spread to judge a difference against, so the run stops at the start on a smaller value. |
| `breadth_threshold` | `0.1` | Minimum breadth of coverage (fraction of genome with ≥1x coverage). Range: 0.0-1.0. |
| `coverage_threshold` | `1.0` | Minimum `average_coverage_including_zeros` (summed depth / genome size, uncovered positions as zero) required. Samples below this are excluded. The covered-sites `average_coverage` is not a QC criterion. |
| `disable_zero_diff_filtering` | `false` | If true, keep positions where allele frequencies do not change. By default, constant positions are filtered out. |
| `site_depth_filter.enabled` | `true` | Per-site depth filter, applied to each sample's profile before the allele-frequency cache, pairwise ANI and baseline presence read it. MIDAS2's rule: a position is dropped for a sample when its depth is far above that sample's typical depth for the genome, the signature of reads from another organism piling onto a conserved stretch. |
| `site_depth_filter.site_depth` | `0` | Minimum depth at a position; `0` = no floor. MIDAS2 uses 5. |
| `site_depth_filter.site_ratio` | `3.0` | Drop a position whose depth exceeds this multiple of the sample's mean coverage over covered positions (QC's `average_coverage`). MIDAS2's default. |
| `site_depth_filter.min_allele_reads` | `0` | A base count must exceed this to count toward the position's depth; `0` = every read counts. MIDAS2 uses 2. |
| `site_depth_filter.keep_original_counts` | `true` | Kept positions keep their original counts. `false` = MIDAS2 behaviour: base counts not exceeding `min_allele_reads` are zeroed for everything downstream. |

MIDAS2's own settings are `site_depth: 5`, `min_allele_reads: 2`, `keep_original_counts: false`. What the filter removed is reported per sample in the cache sidecars and summarised by `alleleflux-site-filter-summary` (see [Output Files](outputs.md)).

**Example:**

```yaml
quality_control:
  min_sample_num: 4
  breadth_threshold: 0.1
  coverage_threshold: 1.0
  disable_zero_diff_filtering: false
```

---

### profiling

Parameters for BAM file processing during profiling.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `ignore_orphans` | `true` | Ignore orphan reads (unpaired reads). Set to `false` to include unpaired reads. |
| `min_base_quality` | `30` | Minimum Phred base quality score to include a base in the pileup. |
| `min_mapping_quality` | `2` | Minimum mapping quality (MAPQ) score to include a read. |
| `ignore_overlaps` | `true` | Ignore overlapping segments of read pairs to avoid double-counting. |

**Example:**

```yaml
profiling:
  ignore_orphans: true
  min_base_quality: 30
  min_mapping_quality: 2
  ignore_overlaps: true
```

:::{note}
Higher `min_base_quality` values (e.g., 30) reduce sequencing errors but may also reduce coverage. For high-quality data, the default of 30 is recommended.
:::

---

### statistics

Parameters for statistical testing.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `filter_type` | `t-test` | Type of initial filter for preprocessing positions. |
| `preprocess_between_groups` | `true` | Enable preprocessing for between-group comparisons. |
| `preprocess_within_groups` | `true` | Enable preprocessing for within-group comparisons. |
| `max_zero_count` | `4` | Maximum number of zero-frequency samples allowed per position in preprocessing. |
| `p_value_threshold` | `0.05` | Significance threshold (alpha) for statistical tests. |
| `fdr_group_by_mag_id` | `false` | If true, apply FDR correction within each MAG. If false, apply across all positions. |
| `min_positions_after_preprocess` | `1` | Minimum number of positions required after preprocessing to proceed with analysis. |

**Example:**

```yaml
statistics:
  filter_type: t-test
  preprocess_between_groups: true
  preprocess_within_groups: true
  max_zero_count: 4
  p_value_threshold: 0.05
  fdr_group_by_mag_id: false
  min_positions_after_preprocess: 1
```

---

### dnds

Parameters for dN/dS (synonymous/non-synonymous) ratio calculations.

:::{note}
dN/dS analysis is **only applicable to longitudinal data** (`data_type: longitudinal`). To turn it on or off, use the [`analysis.use_dnds`](#analysis) toggle (defaults to `true`); the parameters below are read only when that toggle is enabled.
:::

| Parameter | Default | Description |
|-----------|---------|-------------|
| `p_value_column` | `q_value` | The column a site must pass to count as significant: `q_value` (FDR-corrected) or `min_p_value` (raw). The cutoff is [`statistics.p_value_threshold`](#statistics). |
| `dn_ds_test_type` | `two_sample_paired_tTest` | The test whose significant sites feed dN/dS. One of `two_sample_paired_tTest`, `two_sample_paired_Wilcoxon`, `two_sample_unpaired_tTest`, `two_sample_unpaired_MannWhitney` (each also with an `_abs` ending), `single_sample_tTest`, `single_sample_Wilcoxon`, `lmm`, `lmm_across_time`, `cmh`, `cmh_across_time`. Pick a test the run performs. A misspelt value stops the run while the Snakefile is read. |

**Example:**

```yaml
dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_unpaired_tTest
```

The test type also decides how the results are split into folders (*cells*): see [dN/dS cells](#dnds-cells) in Details.


---

### regional_contrast

:::{warning}
**Experimental.** Regional contrast analysis was not used or benchmarked in the AlleleFlux publication. It is off by default: the switch is `analysis.use_regional_contrast` (not a key of this section); set it to `true` to opt in.
:::

Parameters for regional contrast analysis (longitudinal data only). Detects genes or sliding windows where treatment and control groups show consistently different allele-frequency evolution across paired hosts.

:::{note}
Regional contrast analysis is **only applicable to longitudinal data** (`data_type: longitudinal`). It operates on raw allele-frequency changes without statistical preprocessing to avoid selection bias.
:::

| Parameter | Default | Description |
|-----------|---------|-------------|
| `mode` | `both` | Region type(s) to analyze: `gene` (gene annotations), `window` (sliding windows), or `both`. |
| `window_size` | `1000` | Non-overlapping tile width in base pairs for sliding window analysis. Used when mode is `window` or `both`. |
| `agg_method` | `median` | How to summarize site scores within a region: `median` (robust), `mean` (simple average), or `trimmed_mean` (robust mean with custom tail trimming). |
| `trim_fraction` | `0.1` | Fraction of values to trim from each tail when using `agg_method: trimmed_mean`. Ignored for other aggregation methods. |
| `min_informative_sites` | `5` | Minimum number of variable sites required per region. Regions with fewer sites are excluded. Set to `0` to disable. **Note:** Sites with `site_score == 0` (perfect evolutionary stasis) are counted if they exist in the input. |
| `min_informative_fraction` | `0.0` | Minimum fraction of region length that must be covered by informative sites (0.0–1.0). Set to `0.0` to disable. |
| `use_fisher` | `true` | Also compute Fisher combined p-values from percentile-derived empirical p-values (secondary/exploratory analysis). Set to `false` to skip this computationally intensive step. |

**Example with default settings** (the switch itself sits under `analysis`):

```yaml
analysis:
  use_regional_contrast: true

regional_contrast:
  mode: both
  window_size: 1000
  agg_method: median
  min_informative_sites: 5
  min_informative_fraction: 0.0
  use_fisher: true
```

**Example with stringent filtering:**

```yaml
regional_contrast:
  mode: both
  window_size: 1000
  agg_method: trimmed_mean
  trim_fraction: 0.15
  min_informative_sites: 10
  min_informative_fraction: 0.5
  use_fisher: false
```

How to choose these values: see [Regional contrast parameters](#regional-contrast-parameters) in Details.


---

### pairwise_ani, strain_turnover and baseline_presence

Settings for the strain-turnover branch (see the [Strain Turnover and Baseline Presence guide](../usage/strain_turnover_analysis.md)). All three sit under `analysis:`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `pairwise_ani.min_cov` | 5 | Reads required in both samples for a position to be compared; 1 disables the depth gate. Also the depth gate of baseline presence. |
| `pairwise_ani.min_freq` | 0.05 | Minimum read fraction for an allele to count as present (popANI; baseline presence). |
| `pairwise_ani.fdr` | 1e-6 | Tolerated chance that sequencing error alone explains an allele (popANI; baseline presence). |
| `pairwise_ani.pairs` | `within_subject` (longitudinal), `all` (single) | `within_subject`, `transitions` (only same-subject pairs matching `timepoints_combinations`; what strain turnover consumes) or `all`. Single-timepoint data has one sample per mouse and therefore no same-mouse pairs, so only `all` is accepted there and the other two words stop the run at parse time. |
| `pairwise_ani.store_snp_locations` | `within_subject` (longitudinal), `none` (single) | `none`, `within_subject` or `all` (large). `within_subject` is refused on single-timepoint data for the same reason. |
| `strain_turnover.min_compared` | 0.1 | Fraction of the genome both samples must cover for a verdict. |
| `strain_turnover.pop_threshold` | 0.99999 | popANI below this = `strain_replacement`. |
| `strain_turnover.con_threshold` | 0.999 | conANI below this = `dominant_strain_change`. |
| `strain_turnover.min_voters` | 8 | Fewest mice (or replicates) with a verdict that a MAG × group × transition needs. Below it the classification gives no verdict (`too_few_voters` / `no_voters`). Applies to the classification step only; changing it does not rerun pairwise ANI or the per-mouse calls. |
| `strain_turnover.vote_rule` | `majority` | When a checked key counts as replaced: `majority` (more than half its voters changed), `any` (at least one did) or `all` (every one did). |
| `strain_turnover.tie` | `not_replaced` | With `vote_rule: majority`, what an exact half-and-half vote means: `not_replaced`, `replaced` or `unresolved`. |
| `strain_turnover.replicate_rule` | `average` | When a replicate holds several subjects (e.g. a cage), how they become its one vote in the replicate block: `average` (the mean conANI / popANI of its subjects with a verdict is below the threshold), `any` (one changed subject is enough) or `majority` (more than half). |
| `baseline_presence.summary` | `two_sample_paired` | Which `p_value_summary` family to annotate: `two_sample_paired`, `two_sample_unpaired`, `single_sample`, `lmm` or `lmm_across_time`. The CMH families (`cmh`, `cmh_across_time`) cannot be used: CMH reports one p-value per site, not one per base, so the step cannot tell which allele to look for at baseline. |
| `baseline_presence.test_type` | required | Row filter, spelled as the summary file does (e.g. `two_sample_unpaired_tTest`, `LMM_abs`). |
| `baseline_presence.threshold_column` | `q_value` | `q_value` (BH) or `min_p_value`. |
| `baseline_presence.threshold` | 0.05 | Significance cutoff. |
| `baseline_presence.cluster_window_bp` | 1000 | Cluster rule: de novo alleles within this many bp on one contig, in one group, at any age, chain into one block event, never counted as independent mutations. |
| `baseline_presence.max_de_novo_neighbours` | 0 | A de novo allele with more than this many such neighbours becomes a `block_event`; 0 keeps only lone alleles as de novo. |
| `baseline_presence.strain_gate` | `carrier` | Which strain verdict decides whether a de novo allele stands: `carrier` (the allele's own carriers' per-mouse turnover verdicts), `group` (the across-cage classification vote), `both` (one undetermined verdict → undetermined, else one swap verdict → `new_strain`), `none`. Every gate but `none` requires `use_strain_turnover`; both verdicts are written to every row regardless. See [outputs](outputs.md#rising-origin). |
| `baseline_presence.min_determined_carriers` | 3 | Carrier gate: carriers with a per-mouse verdict needed before their strain is called; fewer → `strain_undetermined`, not de novo. |
| `baseline_presence.baseline_scope` | `cohort` | Which earlier samples "absent at baseline" is judged against: `individual` (the carrier mice's own), `own_group` (the site's own group; within-group tests only), `comparison` (both groups), `cohort` (every QC-passing sample of the run, any group, any age, collected before the first carrier sample; needs a `collection_date` column, `YYYY-MM-DD`, for every sample: a partly dated sheet is an error, a sheet with no dates narrows the baseline to the comparison's earlier timepoint with a warning). See the [usage guide](../usage/strain_turnover_analysis.md#which-samples-are-the-baseline-baseline_scope). |
| `baseline_presence.cohort_witnesses` | `sheet` | Who may testify under `baseline_scope: cohort`. `sheet`: any sample of the metadata sheet, at any timepoint and in any group; timepoints and groups that sit in no comparison then get sample metadata, QC and allele-frequency caches too (they are read as witnesses, never tested). `comparisons`: only samples at a timepoint named in `timepoints_combinations` **and** in a group named in `groups_combinations`; no extra QC. Either way every MAG that is eligible in some comparison gets a cache at every witness timepoint (zero rows when it has no QC-passing sample there). Used only with longitudinal data, a `collection_date` for every sample and baseline presence or gene de novo on; ignored otherwise. With either analysis on, any other word stops the run. |
| `baseline_presence.pre_treatment_timepoints` | `[]` | A list of the timepoint labels sampled **before** treatment began, e.g. `["pre"]`. Empty = no split. When set (dated `cohort` scope only), an allele that an earlier-dated sample carried is `standing_variation` if a pre-treatment witness carried it and `first_seen_after_treatment_began` if only witnesses sampled after treatment began did. A witness's class comes from its timepoint label only. The label is not a proof: the allele may have been there all along in no sampled pre-treatment witness. The run stops while the workflow is being read when the list is filled under another scope or on a sheet without a date for every sample, when the value is not a list, or when a label is blank, is not a timepoint of the sheet, or is not a witness timepoint. See [Three labels](../usage/strain_turnover_analysis.md#three-labels-pre_treatment_timepoints). |

### gene_de_novo

Settings for the gene-level de novo analysis (see the [Gene De Novo guide](../usage/gene_de_novo_analysis.md)), under `analysis:`. The analysis reuses `baseline_presence.baseline_scope`, `cohort_witnesses`, `pre_treatment_timepoints`, `cluster_window_bp`, `max_de_novo_neighbours` and `strain_gate` (only `carrier` or `none`: a cage has no across-cage vote, so `group` and `both` stop the run at parse time naming `gene_de_novo`), `quality_control.min_sample_num` as the number of cages per group a gene needs before it is tested, `statistics.fdr_group_by_mag_id` for the Benjamini-Hochberg families, and `statistics.p_value_threshold` as the significance level at which the between-group test finds the genes it corrects over (see [Which genes count in the correction](../usage/gene_de_novo_analysis.md#which-genes-count-in-the-correction)). Three knobs are its own:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `gene_de_novo.block_rule` | `exclude` | What a block of neighbouring de novo alleles in one cage counts for: `exclude` (one imported or recombined chunk, not a mutation: not counted) or `once` (every block row counts as one event). Under `once` a block of k neighbouring alleles in one cage reaches the gene tests as k independent events, and the exact p-values cannot see that they share a cage: read `clump_flag_*` and the `f` column on every called gene ([limits](../usage/gene_de_novo_analysis.md#limits)). |
| `gene_de_novo.min_gene_covered_fraction` | 0.0 | A cage enters a gene only when at least this fraction of the gene is readable in it (readable = at least `pairwise_ani.min_cov` reads at both timepoints in a mouse sampled at both). `0.0` = any readable base; the fraction is reported for every gene × cage either way. |
| `gene_de_novo.min_determined_carriers` | 1 | The carrier gate's floor for this analysis: carrier mice with a strain-turnover verdict needed before the event's strain is called; fewer → `strain_undetermined`, not counted. The site-level analysis keeps its own floor (`baseline_presence.min_determined_carriers`, default 3). |

Resource overrides use the rule name `gene_de_novo`.

Which MAGs these analyses cover: see [Details](#mags-covered-by-the-strain-and-baseline-analyses). Resource overrides use the rule names `pairwise_ani` and `baseline_presence`; `strain_turnover` and `replacement_classification` run locally.

### Multiple Group Combinations

AlleleFlux supports running regional contrast (and all other analyses) on **multiple group pairs simultaneously**. Each pair is analyzed independently:

```yaml
analysis:
  groups_combinations:
    - treatment: "highfat"
      control: "control"
    - treatment: "highfat"
      control: "standard"
```

For each group combination:
- A separate eligibility table is generated based on sample quality metrics for that specific pair
- Regional contrast analysis runs independently with separate output directories:
  - `regional_contrast/regional_contrast_{timepoints}-highfat_control/`
  - `regional_contrast/regional_contrast_{timepoints}-highfat_standard/`
- Results files are segregated by group combination, preventing cross-contamination

**Key note:** The `treatment` and `control` wildcards in the Snakemake rule are constrained to valid values from your configuration, ensuring that only defined group pairs are processed.

---

### permutation

Optional. Builds a permutation null for the divergence score: the group labels are shuffled and only the group-dependent part of the workflow is run again, reusing the real run's profiles, QC and allele-frequency cache. Labels are shuffled between whole units (the counts per group stay the same) and only the `group` column changes. Each seed becomes one run under `{output.root_dir}/{output_subdir}/perm_{seed}/`. See [Artifact Reuse and Null Runs](../usage/artifact_reuse_and_null_runs.md).

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | `false` | Master switch. When `true`, this run builds permuted (null) runs instead of the real analysis. Requires `input.reuse_from`, pointing at the completed real run. |
| `unit` | `subjectID` | Metadata column whose units have their group shuffled: `subjectID` for independent subjects, a cage or plot column when subjects share a unit that holds one group. |
| `block` | `""` | Optional column of matched pairs to swap within (for example `replicate`). Each block must hold exactly two units, one per group. `""` = swap across the whole sheet. |
| `swaps` | `null` | Number of unit pairs to swap per group pair (with `block`: number of blocks to flip). `null` = half of the available pairs. |
| `n_permutations` | `1` | How many permutations to build (seeds 1 to N). Ignored when `seeds` is given. |
| `seeds` | not set | Explicit list of seeds, e.g. `[1, 2, 3]`; replaces `n_permutations`. |
| `output_subdir` | `permuted` | Folder under `output.root_dir` that holds the per-seed runs. |
| `permuted_metadata_dir` | not set | Use your own permuted sheets instead of generated ones: a folder holding one `permuted_metadata_{treatment}_{control}.tsv` per `groups_combinations` pair, each a copy of the metadata sheet with the `group` column shuffled. `unit`, `block`, `swaps` and the seeds are then ignored; `input.reuse_from` is still required. |

In the permuted runs, `analysis.run_within_group_tests` is `false` unless the config sets it.

**Example:**

```yaml
input:
  reuse_from: "/path/to/alleleflux_output/longitudinal"

permutation:
  enabled: true
  unit: "subjectID"
  n_permutations: 10
```

---

### resources

Computational resource allocation for cluster execution.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `threads_per_job` | `16` | Number of CPU threads allocated to each job. |
| `mem_per_job` | `8G` | Memory allocation per job. Formats: `8G`, `16GB`, `8192M`. |
| `time` | `24:00:00` | Maximum wall time per job in HH:MM:SS format. |
| `retries` | `2` | How many times a failed job is run again (`0` = never). Each retry gets more memory and time when the two steps below are set. |
| `mem_step` | `4G` | Memory added per retry: attempt N gets `mem_per_job + (N - 1) × mem_step`, e.g. 8G, then 12G, then 16G. |
| `time_step` | `4:00:00` | Wall time added per retry, the same way: 24 h, then 28 h, then 32 h. |

**Example:**

```yaml
resources:
  threads_per_job: 16
  mem_per_job: 8G
  time: '24:00:00'
  retries: 2
  mem_step: 4G
  time_step: '4:00:00'
```

Any of these keys can be set for one rule under `resources_override`, keyed by the rule name (for example `resources_override: {allele_analysis: {mem_per_job: "32G", mem_step: "8G"}}`). The template lists the rule names in a commented-out `resources_override` block.

---

## Complete Configuration Example

```yaml
run_name: my_analysis

input:
  fasta_path: /data/mags/combined_mags.fasta
  prodigal_path: /data/mags/prodigal_genes.fna
  metadata_path: /data/metadata/samples_with_bam.tsv
  gtdb_path: /data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: /data/mags/mag_mapping.tsv

output:
  root_dir: ./results

log_level: INFO

analysis:
  data_type: longitudinal
  allele_analysis_only: false
  use_lmm: true
  use_significance_tests: true
  use_cmh: true
  use_dnds: true
  use_regional_contrast: false   # experimental; the regional_contrast section below is read only when true
  timepoints_combinations:
    - earlier: pre
      later: post
  groups_combinations:
    - treatment: "highfat"
      control: "control"

quality_control:
  min_sample_num: 4
  breadth_threshold: 0.1
  coverage_threshold: 1.0
  disable_zero_diff_filtering: false

profiling:
  ignore_orphans: true
  min_base_quality: 30
  min_mapping_quality: 2
  ignore_overlaps: true

statistics:
  filter_type: t-test
  preprocess_between_groups: true
  preprocess_within_groups: true
  max_zero_count: 4
  p_value_threshold: 0.05
  fdr_group_by_mag_id: false
  min_positions_after_preprocess: 1

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_unpaired_tTest

regional_contrast:
  mode: both
  window_size: 1000
  agg_method: median
  min_informative_sites: 5
  min_informative_fraction: 0.0
  use_fisher: true

resources:
  threads_per_job: 16
  mem_per_job: 8G
  time: '24:00:00'
  retries: 2
  mem_step: 4G
  time_step: '4:00:00'
```

## Quick Tips

- **breadth_threshold**: Start with `0.1` (10% coverage); increase for high-coverage data
- **min_sample_num**: Minimum `4` replicates per group for robust inference
- **min_base_quality**: Keep at `30` for Illumina; lower to `20` for older data
- **Resource allocation**: Adjust `threads_per_job` and `mem_per_job` based on MAG sizes

For worked examples, see [Use Cases](../examples/use_cases.md).

## Details

### Checks when a run starts

These checks run while the workflow is read, before any job starts:

- **`data_type`** must be `single` or `longitudinal`.
- **Timepoint spelling.** Every `timepoints_combinations` entry must be spelled `timepoint: "name"` for `single` data and `earlier:` + `later:` (two different names) for `longitudinal` data.
- **Longitudinal-only analyses.** On `single` data an explicit `use_dnds`, `use_regional_contrast`, `use_baseline_presence`, `use_strain_turnover` or `use_gene_de_novo: true` stops the run: these compare a sample with an earlier one, which single data does not have. Leaving those keys out is fine: absent means off for single data.
- **`min_sample_num`** must be a whole number of 2 or more.
- **`use_strain_turnover`** needs `use_pairwise_ani`.
- **Timepoint order (longitudinal data).** When the metadata sheet has a `collection_date` column (`YYYY-MM-DD`), the Snakefile checks the listed order against the dates before any job starts: any mouse sampled at both timepoints whose "later" sample is dated before its "earlier" one stops the run, naming the mouse (a swapped pair or a wrong date; neither may run), and a sheet with no subject sampled at both timepoints stops as well, since longitudinal analysis pairs each subject's two samples. A sheet without dates is taken on trust, with a warning.

### dN/dS cells

**The test type decides the layout.** dN/dS is worked out per subject (earlier sample against later sample) inside a *cell*, and what a cell is depends on the kind of test:

| Kind of test | `dn_ds_test_type` values | A cell is | Folder |
|--------------|--------------------------|-----------|--------|
| Within-group (sites that changed inside one group) | `single_sample_*`, `lmm_across_time`, `cmh_across_time` | a timepoint pair + a group | `dnds_analysis/{earlier}_{later}/{group}/` |
| Between-group (sites that differ between two groups) | `two_sample_*`, `lmm`, `cmh` | a comparison + one of its groups | `dnds_analysis/{earlier}_{later}-{groupA}_{groupB}/{group}/` |

With a within-group test, a group that appears in several comparisons of the same timepoint pair (a shared control, for example) is analysed **once**, at the union of its significant sites in those comparisons. Example: comparisons `fat` vs `control` and `lean` vs `control` at `pre`→`post` give three cells (`pre_post/fat`, `pre_post/lean`, `pre_post/control`) with a within-group test and four cells with a between-group test (`pre_post-fat_control/fat`, `pre_post-fat_control/control`, `pre_post-lean_control/lean`, `pre_post-lean_control/control`).

A cell exists only when at least one genome is eligible for the test in that group and at least one subject of the group is sampled at both timepoints. Each cell runs one `dnds_from_timepoints` job per subject and one `dnds_rollup` job; both rule names can be used under `resources_override`. The files are described in the [Output Files Reference](outputs.md#dnds-analysis-outputs). When [`analysis.use_strain_turnover`](#analysis) is on, the roll-up also copies each subject's strain-background word onto its rows.

### Regional contrast parameters

- **mode**: `gene` focuses on annotated genes; `window` focuses on fixed-size genomic tiles; `both` runs both analyses in parallel.
- **window_size**: Typical values range from 500 bp (fine-grained) to 5000 bp (coarse-grained). Smaller windows increase power for localized signals; larger windows increase robustness to sparse data.
- **agg_method**: `median` is recommended for skewed data; `trimmed_mean` is robust to outliers; `mean` is simple but sensitive to extreme values.
- **min_informative_sites**: Higher values improve statistical power but reduce the number of analyzable regions. A region with all sites showing `site_score == 0` still counts as having full informative sites (no signal ≠ sparse data).
- **min_informative_fraction**: Ensures that only well-sampled regions are tested. A value of 0.5 requires at least 50% of the region to have observed variable sites.
- **use_fisher**: Fisher combined p-values provide an orthogonal statistical perspective but require additional computation. Set to `false` for large datasets if runtime is a concern.

### MAGs covered by the strain and baseline analyses

The MAG universe of this branch is the set of **tested** MAGs: the union over every comparison and enabled test of the MAGs the eligibility (and preprocessing, when enabled) checkpoints admitted.
