# Interpreting Results

This guide shows how to read AlleleFlux results, from the eligibility tables to the MAG and gene scores. Work through the six steps below after a run, then load the score tables in Python or R with the examples. A divergence score compares the two groups; a parallelism score looks at one group. Column-by-column tables, outlier genes and follow-up validation are in [Details](#details).

## Read your results in six steps

1. **Check eligibility.** Open `eligibility_table_*.tsv` and count the MAGs (metagenome-assembled genomes) with `True` in the test columns you care about. If fewer than about 10 MAGs are eligible, lower the QC thresholds or check coverage.
2. **Compare MAG scores.** Open `scores/processed/combined/MAG/` and find the 10-20 MAGs with the highest parallelism or divergence scores. These are your main candidates.
3. **Examine gene scores** (with `use_gene_scores: True`). For the top MAGs, open `scores/processed/gene_scores_{timepoints}-{groups}/{mag}_{test}_gene_scores_individual.tsv` to see which genes carry the MAG's signal.
4. **Check outlier genes** (only if you switched on the experimental outlier detection). Open `outlier_genes/{timepoints}-{groups}/{mag}_{test}_outlier_genes.tsv`. Genes with small binomial and Poisson p-values are the strongest candidates.
5. **Check dN/dS** (longitudinal data, `analysis.use_dnds: true`). Read the cell tables under `dnds_analysis/` for your candidate genomes (see the [dN/dS Analysis Guide](dnds_analysis.md)). High scores with dN/dS above 1 suggest positive selection.
6. **Compare tests.** Compare the scores of different tests (two-sample paired, LMM, CMH). Genes significant in two or more tests are more robust.

## Where your results are

```text
output/
└── longitudinal/                   # single_timepoint/ for single-timepoint data
    ├── profiles/                   # Per-sample allele counts
    ├── inputMetadata/              # Per-MAG sample metadata, one folder per timepoint
    ├── QC/                         # Quality control results, one folder per timepoint
    ├── eligibility_table_*.tsv     # MAG eligibility for tests
    ├── allele_analysis/            # Allele frequency analysis
    ├── significance_tests/         # Statistical test results, one folder per test and comparison
    │   ├── two_sample_unpaired_{timepoints}-{groups}/
    │   ├── two_sample_paired_{timepoints}-{groups}/
    │   ├── single_sample_{timepoints}-{groups}/
    │   ├── lmm_{timepoints}-{groups}/
    │   └── cmh_{timepoints}-{groups}/
    ├── p_value_summary/            # Per-site p-values and q-values, one table per test
    ├── scores/
    │   ├── intermediate/           # Per-MAG scores
    │   └── processed/
    │       ├── combined/           # Aggregated MAG/taxa scores
    │       └── gene_scores_{timepoints}-{groups}/   # Gene-level scores (use_gene_scores: True)
    ├── outlier_genes/              # High-scoring outlier genes (experimental, off by default)
    │   └── {timepoints}-{groups}/
    └── dnds_analysis/              # dN/dS results
```

The [Output Files Reference](../reference/outputs.md#output-directory-structure) shows the full tree.

## Key files

| What | File | Notes |
|---|---|---|
| Eligibility | `eligibility_table_{timepoints}-{groups}.tsv` | Which MAGs qualify for each test |
| Per-site test results | `significance_tests/{test}_{timepoints}-{groups}/{mag}_{test}.tsv.gz` | Raw p-values per base, e.g. `A_frequency_p_value_tTest` |
| Per-site q-values | `p_value_summary/{timepoints}-{groups}/p_value_summary_{test}_{timepoints}-{groups}.tsv` | `min_p_value` and `q_value` per site |
| MAG scores | `scores/processed/combined/MAG/scores_{test}-{timepoints}-{groups}-MAGs.tsv` | One row per MAG |
| Taxon scores | `scores/processed/combined/{level}/scores_{test}-{timepoints}-{groups}-{level}.tsv` | Phylum to species |
| Gene scores | `scores/processed/gene_scores_{timepoints}-{groups}/{mag}_{test}_gene_scores_individual.tsv` | With `use_gene_scores: True` |

Within-group tests add the group to the score file names (`scores_single_sample-pre_post-treatment_control_treatment-MAGs.tsv`), and the CMH table adds the later timepoint (`scores_cmh-pre_post-treatment_control-MAGs-post.tsv`).

## What the scores mean

| Score | Comes from | High score means |
|---|---|---|
| **Parallelism** (0-100%) | Within-group tests (single-sample, LMM and CMH across time): one score per group | Many sites changed the same way across the group's replicates: selection rather than random drift |
| **Divergence** (0-100%) | Between-group tests (two-sample, LMM, CMH) | Many sites differ between the groups: different selection in the two conditions |

A score is the share of a MAG's tested sites whose p-value is below `statistics.p_value_threshold`. The CMH score between groups on longitudinal data counts the sites that became significant at the later timepoint only; see the [Statistical Tests Reference](../reference/statistical_tests.md#how-scores-are-calculated).

**Score columns.** Each test variant has its own columns: `score_tTest (%)`, `score_Wilcoxon (%)`, `score_tTest_abs (%)`, `score_MannWhitney (%)`, `score_LMM (%)`, `score_CMH (%)`. Within-group tables add the group: `score_tTest_treatment (%)`.

## Load results in Python

### Top 10 MAGs by divergence score

```python
import pandas as pd
import matplotlib.pyplot as plt

# Divergence scores of the two-sample paired tests
scores = pd.read_csv(
    "output/longitudinal/scores/processed/combined/MAG/"
    "scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv",
    sep="\t",
)

# Top 10 MAGs by the paired t-test score
top_mags = scores.nlargest(10, "score_tTest (%)")
print(top_mags[["MAG_ID", "score_tTest (%)", "total_sites_per_group_tTest", "phylum", "family"]])
```

For parallelism inside one group, read `scores_single_sample-pre_post-treatment_control_treatment-MAGs.tsv` and its column `score_tTest_treatment (%)`.

### Plot the score distribution

```python
fig, ax = plt.subplots(figsize=(10, 6))
scores["score_tTest (%)"].hist(bins=50, ax=ax, edgecolor="black")
ax.set_xlabel("Divergence score, paired t-test (%)")
ax.set_ylabel("Number of MAGs")
ax.axvline(scores["score_tTest (%)"].median(), color="red", linestyle="--", label="Median")
plt.legend()
plt.tight_layout()
plt.savefig("score_distribution.png", dpi=150)

print(f"Mean score: {scores['score_tTest (%)'].mean():.2f}%")
print(f"Median score: {scores['score_tTest (%)'].median():.2f}%")
print(f"95th percentile: {scores['score_tTest (%)'].quantile(0.95):.2f}%")
```

### Compare scores across tests

```python
base = "output/longitudinal/scores/processed/combined/MAG/"
paired = pd.read_csv(f"{base}scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv", sep="\t")
unpaired = pd.read_csv(f"{base}scores_two_sample_unpaired-pre_post-treatment_control-MAGs.tsv", sep="\t")
cmh = pd.read_csv(f"{base}scores_cmh-pre_post-treatment_control-MAGs-post.tsv", sep="\t")
# With use_lmm: true there is also scores_lmm-pre_post-treatment_control-MAGs.tsv (column "score_LMM (%)")

merged = (
    paired[["MAG_ID", "score_tTest (%)"]].rename(columns={"score_tTest (%)": "paired"})
    .merge(unpaired[["MAG_ID", "score_tTest (%)"]].rename(columns={"score_tTest (%)": "unpaired"}),
           on="MAG_ID", how="outer")
    .merge(cmh[["MAG_ID", "score_CMH (%)"]].rename(columns={"score_CMH (%)": "cmh"}),
           on="MAG_ID", how="outer")
)

# Correlation between the tests (MAGs missing from a test are left out of that pair)
print(merged[["paired", "unpaired", "cmh"]].corr())

# MAGs with a score above 50% in at least two tests
high = (merged[["paired", "unpaired", "cmh"]] > 50).sum(axis=1)
print(merged[high >= 2])
```

## Load results in R

### Top MAGs

```r
library(tidyverse)

scores <- read_tsv("output/longitudinal/scores/processed/combined/MAG/scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv")

scores %>%
  arrange(desc(`score_tTest (%)`)) %>%
  select(MAG_ID, `score_tTest (%)`, total_sites_per_group_tTest, phylum, family) %>%
  head(10)

# Save the top 20
scores %>%
  arrange(desc(`score_tTest (%)`)) %>%
  slice_head(n = 20) %>%
  write_csv("top_20_mags.csv")
```

### Summaries by family and phylum

```r
family_summary <- scores %>%
  group_by(family) %>%
  summarise(
    mean_score = mean(`score_tTest (%)`, na.rm = TRUE),
    max_score = max(`score_tTest (%)`, na.rm = TRUE),
    n_mags = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_score))
print(family_summary)

# Boxplot by phylum
scores %>%
  ggplot(aes(x = reorder(phylum, `score_tTest (%)`, FUN = median), y = `score_tTest (%)`)) +
  geom_boxplot(fill = "lightblue") +
  geom_jitter(width = 0.2, alpha = 0.3) +
  coord_flip() +
  labs(x = "Phylum", y = "Divergence score, paired t-test (%)") +
  theme_minimal()
ggsave("phylum_boxplot.png", width = 10, height = 6, dpi = 150)
```

AlleleFlux also writes these sums per taxon itself: `scores/processed/combined/{level}/`.

### Join several tests

```r
base <- "output/longitudinal/scores/processed/combined/MAG/"
paired <- read_tsv(paste0(base, "scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv")) %>%
  select(MAG_ID, score_paired = `score_tTest (%)`)
unpaired <- read_tsv(paste0(base, "scores_two_sample_unpaired-pre_post-treatment_control-MAGs.tsv")) %>%
  select(MAG_ID, score_unpaired = `score_tTest (%)`)
cmh <- read_tsv(paste0(base, "scores_cmh-pre_post-treatment_control-MAGs-post.tsv")) %>%
  select(MAG_ID, score_cmh = `score_CMH (%)`)

merged_scores <- paired %>%
  full_join(unpaired, by = "MAG_ID") %>%
  full_join(cmh, by = "MAG_ID")

# MAGs with a score above 50% in at least two tests
merged_scores %>%
  mutate(n_high = rowSums(across(starts_with("score_"), ~ .x > 50), na.rm = TRUE)) %>%
  filter(n_high >= 2)

# Correlation between the tests
merged_scores %>% select(starts_with("score_")) %>% cor(use = "pairwise.complete.obs")
```

## Troubleshooting

**No results / empty files**

- Check the eligibility table: MAGs may not meet `min_sample_num` or `breadth_threshold`.
- Check the input file paths in the configuration.
- Check the Snakemake logs in `.snakemake/log/` of the working directory (and `slurm_logs/` or `logs/` on a cluster).

**Low scores across all MAGs**

- The selection may be weak, or the timepoints too close together.
- Try a looser `statistics.p_value_threshold` (for example 0.1 instead of 0.05).
- Check whether the experimental conditions were strong enough.

**Tests disagree**

- The LMM needs replicates that appear in both groups; see [When the mixed model can be used](../examples/use_cases.md#when-the-mixed-model-can-be-used).
- Two-sample tests are affected by unbalanced groups.
- CMH is best for consistent directional changes across replicates.
- Use several tests for robust conclusions.

**Missing gene IDs**

- Make sure Prodigal ran on the same reference FASTA and its gene names start with the contig names.
- Check `input.prodigal_path` in the configuration.

For plots of allele frequency over time, see the [Visualization Guide](visualization_guide.md).

## Details

### Columns at a glance

| File | Main columns |
|---|---|
| Profile (`profiles/{sample}/{sample}_{mag}_profiled.tsv.gz`) | `contig`, `position`, `ref_base`, `total_coverage`, `A`, `C`, `G`, `T`, `gene_id` |
| Per-site test (`significance_tests/...`) | `contig`, `gene_id`, `position`, `group_analyzed`, `timepoint_analyzed`, one p-value per base and test (e.g. `A_frequency_p_value_tTest`), `status_*`, `notes` |
| P-value summary | `mag_id`, `contig`, `position`, `gene_id`, `test_type`, `min_p_value`, `q_value`, `p_value_status` |
| Gene scores | `gene_id`, `total_sites_per_group_{test}`, `significant_sites_per_group_{test}`, `score_{test} (%)` |
| Outlier genes | `gene_id`, `mag_score_{test} (%)`, `gene_score_{test} (%)`, `total_sites_gene_{test}`, `significant_sites_gene_{test}`, `p_value_binomial_{test}`, `p_value_poisson_{test}` |

Every column is described in the [Output Files Reference](../reference/outputs.md).

### Gene scores and outlier genes

:::{warning}
**Experimental.** Outlier gene detection (binomial and Poisson tests) was not used or benchmarked in the AlleleFlux publication. It is off by default (`use_outlier_detection: False`); the outlier examples below apply only if you opt in. It needs `use_gene_scores: True` as well, because it reads the gene score tables.
:::

**Outlier genes in Python:**

```python
import pandas as pd
import matplotlib.pyplot as plt

mag_id = "MAG_001"
outliers = pd.read_csv(
    f"output/longitudinal/outlier_genes/pre_post-treatment_control/"
    f"{mag_id}_two_sample_paired_outlier_genes.tsv",
    sep="\t",
)

# The t-test columns; other variants end in _Wilcoxon, _tTest_abs, _Wilcoxon_abs
cols = ["gene_id", "gene_score_tTest (%)", "mag_score_tTest (%)",
        "p_value_binomial_tTest", "p_value_poisson_tTest"]
print(outliers.nlargest(20, "gene_score_tTest (%)")[cols])

# Genes significant in both tests
significant = outliers[
    (outliers["p_value_binomial_tTest"] < 0.05) & (outliers["p_value_poisson_tTest"] < 0.05)
]
print(f"Genes significant in both tests: {len(significant)}")

# Bar chart of the top 30 genes
top = outliers.sort_values("gene_score_tTest (%)", ascending=False).head(30)
fig, ax = plt.subplots(figsize=(12, 6))
ax.barh(range(len(top)), top["gene_score_tTest (%)"])
ax.set_yticks(range(len(top)))
ax.set_yticklabels(top["gene_id"], fontsize=9)
ax.set_xlabel("Gene score, paired t-test (%)")
plt.tight_layout()
plt.savefig(f"{mag_id}_outliers.png", dpi=150)
```

**Gene scores and outlier genes in R:**

```r
library(tidyverse)
mag_id <- "MAG_001"

gene_scores <- read_tsv(
  glue::glue("output/longitudinal/scores/processed/gene_scores_pre_post-treatment_control/{mag_id}_two_sample_paired_gene_scores_individual.tsv")
)
gene_scores %>%
  arrange(desc(`score_tTest (%)`)) %>%
  select(gene_id, `score_tTest (%)`, total_sites_per_group_tTest, significant_sites_per_group_tTest) %>%
  head(20)

outliers <- read_tsv(
  glue::glue("output/longitudinal/outlier_genes/pre_post-treatment_control/{mag_id}_two_sample_paired_outlier_genes.tsv")
)
outliers %>%
  filter(p_value_binomial_tTest < 0.05, p_value_poisson_tTest < 0.05) %>%
  arrange(desc(`gene_score_tTest (%)`))
```

### Scores by taxon in Python

```python
scores = pd.read_csv(
    "output/longitudinal/scores/processed/combined/MAG/"
    "scores_two_sample_paired-pre_post-treatment_control-MAGs.tsv",
    sep="\t",
)
phylum_stats = scores.groupby("phylum").agg(
    mean_score=("score_tTest (%)", "mean"),
    max_score=("score_tTest (%)", "max"),
    num_mags=("MAG_ID", "count"),
).sort_values("mean_score", ascending=False)
print(phylum_stats)
```

The per-taxon tables that AlleleFlux writes (`scores/processed/combined/{level}/`) sum the sites over the MAGs of each taxon instead of averaging the MAG scores, and add a `unique_MAGs` column.

### Follow-up and validation

After finding candidate MAGs and genes, check them with these approaches.

**Functional annotation**

- **KEGG**: assign enzymes and pathways to candidate genes. Look for pathways that fit your conditions:
  - Antibiotic exposure → resistance genes (aminoglycoside modifying enzymes, β-lactamases, efflux pumps)
  - Nutrient limitation → transport proteins, biosynthetic pathways
  - High temperature → chaperones, thermostability proteins
- **COG**: count significant genes per COG category and test for over-representation (for example with Fisher's exact test).
- **Pfam**: protein domains of the candidate genes.
- **Tools**:
  ```bash
  # eggNOG-mapper (recommended for MAGs)
  emapper.py -i candidate_genes.fasta --output annotation_results -m diamond --data_dir /path/to/eggnog_data

  # InterProScan for detailed domain analysis
  interproscan.sh -i candidate_genes.fasta -f tsv -o annotation_results.tsv
  ```

**Databases and literature**

- **CARD** (antibiotic resistance), **VFDB** (virulence factors), **BioCyc** (metabolic pathways), **TCDB** (membrane transporters).
- Search the literature for the MAG's genus or family plus your condition, and compare with published selection signatures.
- Example, joining outlier genes with your own CARD annotation table:
  ```python
  outliers = pd.read_csv("MAG_001_two_sample_paired_outlier_genes.tsv", sep="\t")
  card = pd.read_csv("card_annotations.tsv", sep="\t")   # your own annotation table
  resistance_genes = outliers.merge(card, on="gene_id", how="inner")
  print(f"Outlier genes matching CARD: {len(resistance_genes)}")
  ```

**Genomic context**

- **Operons**: candidate genes that sit together may work in one pathway.
  ```bash
  samtools faidx reference.fa contig:start-end > region.fa
  ```
- **Mobile genetic elements**: candidate genes near transposases, integrases or IS elements suggest recent horizontal transfer. If you annotate mobile elements yourself, you can filter on the distance to the nearest one (a column you add, here `distance_to_nearest_mobile_element`):
  ```python
  near_mobile = outliers[outliers["distance_to_nearest_mobile_element"] < 5000]  # 5 kb window
  ```
- **Genomic islands**: unusual GC content or codon usage may mark acquired genes (SIGI-HMM, IslandViewer).

**dN/dS**

- dN/dS above 1 suggests positive selection; below 1, purifying selection.
  ```bash
  # With analysis.use_dnds: true (longitudinal data): one folder per scope and group,
  # four tables in each. With the default between-group test the scope is the comparison:
  ls dnds_analysis/pre_post-treatment_control/treatment/
  # dnds_genome_pre_post-treatment_control_treatment.tsv
  # dnds_mouse_gene_pre_post-treatment_control_treatment.tsv
  # dnds_mouse_genome_pre_post-treatment_control_treatment.tsv
  # dnds_mouse_genome_global_pre_post-treatment_control_treatment.tsv
  ```
  See the [dN/dS Analysis Guide](dnds_analysis.md) for the layout and how to read the ratios.
- High score + dN/dS > 1 → a gene evolving adaptively. High score + dN/dS < 1 → changes that keep the protein (for example regulatory). High score + dN/dS ≈ 1 → neutral evolution or a recent sweep.
- Combining outlier genes with dN/dS:
  ```python
  outliers = pd.read_csv("MAG_001_two_sample_paired_outlier_genes.tsv", sep="\t")
  # One cell's gene table: one row per subject, genome and gene
  dnds = pd.read_csv(
      "dnds_analysis/pre_post-treatment_control/treatment/"
      "dnds_mouse_gene_pre_post-treatment_control_treatment.tsv",
      sep="\t",
      dtype={"subjectID": str, "replicate": str, "mag_id": str, "gene_id": str},
  )
  combined = outliers.merge(dnds, on="gene_id", how="inner")   # a gene appears once per subject where it changed
  positive = combined[combined["dN_dS_ratio"] > 1]
  print(positive[["gene_id", "subjectID", "gene_score_tTest (%)", "dN_dS_ratio"]])
  ```

**Laboratory follow-up**

- **Allele frequency confirmation**: targeted sequencing or qPCR of the predicted sites.
- **Phenotypes**: culture strains with different alleles and measure growth with and without antibiotics, on different substrates, or under stress (pH, temperature, osmolarity).
- **Heterologous expression**: express candidate genes in a model organism (for example *E. coli*) and compare the allelic variants.

### Command-line walk-through

From the output folder (`output/longitudinal/`):

```bash
# 1. Eligibility
column -t -s $'\t' eligibility_table_pre_post-treatment_control.tsv

# 2. MAG scores, and the same per family
column -t -s $'\t' scores/processed/combined/MAG/scores_two_sample_unpaired-pre_post-treatment_control-MAGs.tsv | head
column -t -s $'\t' scores/processed/combined/family/scores_two_sample_unpaired-pre_post-treatment_control-family.tsv | head

# 3. Gene scores and outlier genes of one MAG
head scores/processed/gene_scores_pre_post-treatment_control/MAG_001_two_sample_unpaired_gene_scores_individual.tsv
head outlier_genes/pre_post-treatment_control/MAG_001_two_sample_unpaired_outlier_genes.tsv
```

Then compare the tests (step 6 above) and annotate the candidate genes.
