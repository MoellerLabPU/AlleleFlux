# Statistical Tests Reference

This page explains the tests AlleleFlux runs at each site and how the tests become scores. Start with the table below to see which tests run on your data and which config switch turns them on. Each test then has a short section: what it compares and when to use it. The column-by-column layout of the result tables is in the [Output Files Reference](outputs.md#statistical-test-results); the fine print on the CMH test is in [Details](#details).

## Which tests run on your data

| Test | What it compares | `single` data | `longitudinal` data | Switch (`analysis:`) |
|---|---|---|---|---|
| **Two-sample unpaired** (Welch t-test, Mann-Whitney U) | The two groups, as independent samples | Yes | Yes | `use_significance_tests` |
| **Two-sample paired** (paired t-test, Wilcoxon signed-rank) | The two groups, matched replicate by replicate | Yes | Yes | `use_significance_tests` |
| **LMM** (linear mixed model) | The two groups, with a random effect per replicate | Yes | Yes | `use_lmm` |
| **CMH** (Cochran-Mantel-Haenszel) | Base counts of the two groups, stratified by replicate | Yes | Yes | `use_cmh` |
| **Single-sample** (one-sample t-test, Wilcoxon signed-rank) | One group's change against zero | No | Yes | `use_significance_tests` |
| **LMM across time** | One group's earlier against later samples | No | Yes | `use_lmm` |
| **CMH across time** | One group's earlier against later base counts | No | Yes | `use_cmh` |

- **Between-group tests** (the first four) give **divergence** scores.
- **Within-group tests** (the last three) give **parallelism** scores, one per group. `analysis.run_within_group_tests: false` switches them all off.
- On **longitudinal** data every between-group test compares each replicate's change from the earlier to the later timepoint. On **single** data it compares allele frequencies.

```yaml
analysis:
  use_significance_tests: true  # two-sample and single-sample tests
  use_lmm: true                 # linear mixed models: only when each replicate appears in both groups
  use_cmh: true                 # Cochran-Mantel-Haenszel tests
```

Switch `use_lmm` off when each replicate belongs to one group only: see [When the mixed model can be used](../examples/use_cases.md#when-the-mixed-model-can-be-used).

## Choose tests for your design

| Your data | Tests to read first |
|-----------|-----------------|
| Independent samples, one timepoint | Two-sample unpaired |
| Independent samples, several timepoints | Two-sample unpaired (on the changes) |
| Replicates matched across the two groups (for example shared cages) | Two-sample paired, LMM |
| Several independent replicates per group | CMH |
| Change inside one group over time | Single-sample, CMH across time |

- **Matched replicates**: if the same replicate appears in both groups, use the paired tests or the LMM.
- **Non-normal data**: the rank tests (Mann-Whitney, Wilcoxon) are more robust.
- **Strata**: CMH controls for replicates by stratifying on them.
- **Power**: paired tests usually have more power than unpaired ones when the pairing is real.

## Between-group tests

### Two-sample unpaired tests

**Use when** the two groups hold different, independent replicates (for example treatment mice A, B, C and control mice D, E, F).

- **Welch's t-test** (unequal variances) and **Mann-Whitney U test**, two-sided, for each of the four bases.
- On longitudinal data the same two tests also run on the **absolute** change (`_abs`): does the size of the change differ, whatever its direction?

### Two-sample paired tests

**Use when** each replicate appears in both groups (for example a cage that holds one mouse of each group).

- Replicates present in **both** groups form the pairs; the site needs at least `quality_control.min_sample_num` pairs.
- **Paired t-test** and **Wilcoxon signed-rank test**, for each of the four bases; longitudinal data also gets the `_abs` versions.

### Linear mixed models (LMM)

**Use only** when each replicate appears in both groups; see [When the mixed model can be used](../examples/use_cases.md#when-the-mixed-model-can-be-used).

- Models the allele frequency (single data) or its change (longitudinal data) with the group as a fixed effect and a random intercept per replicate.
- Longitudinal data also gets an `_abs` model on the absolute change.

### Cochran-Mantel-Haenszel (CMH) test

**Use when** you have several independent replicates and want allele differences that agree across them.

- Compares the base counts of the two groups, stratified by replicate.
- A replicate counts only when both groups have reads for it at the site; the site needs at least `quality_control.min_sample_num` such replicates. The rules are in [Details](#cmh-which-replicates-and-bases-enter-the-test).
- On longitudinal data the test runs once per timepoint, so each site has two rows, told apart by `timepoint_analyzed`.

## Within-group tests (longitudinal data)

These tests look at **one group** at a time.

### Single-sample test

- **One-sample t-test** and **Wilcoxon signed-rank test** of each replicate's mean change (later minus earlier) against zero.
- A site is tested when the group has at least `quality_control.min_sample_num` replicates there.

### LMM across time

- Compares one group's earlier and later samples, with time as the fixed effect and a random intercept per replicate.

### CMH across time

- The two timepoints take the place of the two groups. A replicate counts at a site only when it has reads at **both** timepoints there.

## How scores are calculated

A score is the share of a MAG's tested sites that are significant, in percent:

```text
Score (%) = significant sites / tested sites × 100
```

- **Per test variant.** Each variant gets its own score: `tTest`, `Wilcoxon`, `tTest_abs`, `MannWhitney`, `LMM`, `CMH`, and so on.
- **Significant site**: the p-value of at least one of its four bases is below `statistics.p_value_threshold` (default 0.05).
- **Raw p-values.** Scores use the per-site p-values of the test tables, not the FDR-corrected q-values.
- **Tested sites**: the sites with a p-value for that variant.

**The exception: CMH between groups on longitudinal data.** This score counts the sites that became significant at the later timepoint (the focus timepoint):

```text
Score (%) = sites significant at the later timepoint but not at the earlier one
            / sites tested at both timepoints × 100
```

On single data the CMH score uses the standard formula above. The CMH across-time score does too.

The score tables hold `total_sites_per_group_{test}`, `significant_sites_per_group_{test}` and `score_{test} (%)` for each variant. The CMH table of longitudinal data also has `focus_timepoint`. Column details: [Score Files](outputs.md#score-files).

## Details

### CMH: which replicates and bases enter the test

The strata are the replicates. A replicate is a *pair* at a site only when **both** groups have a row for it at that site. A row means a sample of that replicate has reads at the position. A replicate with reads in one group and nothing in the other is not a pair and is left out. The site is tested only when at least `quality_control.min_sample_num` pairs remain, and the result's `num_pairs` column reports how many were used.

Example: one site, replicates `r1` to `r4`, `min_sample_num` 4.

| replicate | row in group A | row in group B | pair? |
|---|---|---|---|
| r1 | yes | yes | yes |
| r2 | yes | yes | yes |
| r3 | yes | yes | yes |
| r4 | yes | no | no |

| step | result |
|---|---|
| pairs at the site | 3 (`r1`, `r2`, `r3`) |
| floor | `min_sample_num` = 4 |
| outcome | 3 < 4, so the site is not tested. With a floor of 3 it is tested and `num_pairs` reads 3 |

Two further filters apply after pairing: the site needs at least two bases with reads, and a pair whose total read count over those bases is 1 or less is dropped (the floor is checked again afterwards).

For CMH across time, the two timepoints take the place of the two groups, and a replicate is a pair only when it has a row at **both** timepoints.

### CMH score on longitudinal data, step by step

```text
Let:
  S_focus  = {sites where p_value_CMH < threshold at the focus (later) timepoint}
  S_other  = {sites where p_value_CMH < threshold at the other timepoint}
  S_common = {sites present at both timepoints}

Differential sites = (S_focus - S_other) ∩ S_common
Score (%) = |Differential sites| / |S_common| × 100
```

- It measures the **share of shared sites** that became significant only at the focus timepoint.
- High scores mean strong selection specific to the later timepoint.
- Unlike the other scores it is **directional**: the focus is always the `later` timepoint of the `timepoints_combinations` entry. For `earlier: pre`, `later: post`, the focus is `post`.

### Standard score, step by step

```python
# For each test variant (tTest, Wilcoxon, tTest_abs, ...):
for test_name, p_value_columns in test_variants.items():
    tested = sites with a p-value in any of p_value_columns
    significant = tested sites where any of p_value_columns < threshold
    score = len(significant) / len(tested) * 100
```

### Configuration examples

**Every test** (only for designs where each replicate appears in both groups):

```yaml
analysis:
  use_significance_tests: true
  use_lmm: true
  use_cmh: true
```

**Two-sample and single-sample tests only**:

```yaml
analysis:
  use_significance_tests: true
  use_lmm: false
  use_cmh: false
```

**LMM and CMH only**:

```yaml
analysis:
  use_significance_tests: false
  use_lmm: true
  use_cmh: true
```

## See Also

- [Configuration Reference](configuration.md): all config options
- [Output Files Reference](outputs.md): the test result tables
- [Interpreting Results](../usage/interpreting_results.md): how to read the scores
