# Overview

AlleleFlux finds genes under natural selection in microbial communities, using allele frequencies from shotgun metagenomic data. This page explains what it measures, which study designs it supports and the terms used throughout the documentation. To start using it, go to [Installation](installation.md) and then the [Quickstart](quickstart.md).

## What AlleleFlux does

AlleleFlux reads your sequencing reads mapped to MAGs (metagenome-assembled genomes: draft genomes rebuilt from metagenomic data). For every position of every MAG it counts the bases in each sample, then tests whether allele frequencies change in parallel across replicates or differ between your groups.

It reports:

- **Parallelism scores**: how many sites change the same way across the replicates of one group.
- **Divergence scores**: how many sites differ between two groups.
- **dN/dS ratios**: whether the changes alter proteins more or less often than chance would predict (Nei-Gojobori 1986; longitudinal data).
- **Scores per taxon**: the same scores summed from phylum to species, using GTDB-Tk classifications.
- **Gene scores** (optional) and **outlier genes** (experimental, off by default): genes with more significant sites than their genome.

AlleleFlux was built because few tools detect **parallel evolution** and **directional selection** from longitudinal shotgun metagenomic data.

## Choose your study design

Set the design with `analysis.data_type` in the configuration file.

### One timepoint: `data_type: "single"`

Compare allele frequencies between groups sampled once (for example treatment vs. control).

- **Tests**: two-sample unpaired (t-test, Mann-Whitney U), two-sample paired (paired t-test, Wilcoxon; the groups matched by replicate), LMM and CMH, all between the two groups.
- **Scores**: divergence scores.
- **Config**: one entry per timepoint, `- timepoint: "end"`.

### Several timepoints: `data_type: "longitudinal"`

Follow the same subjects over time and compare each subject's earlier and later sample.

- **Tests between the groups**: two-sample unpaired, two-sample paired, LMM and CMH, on each replicate's change.
- **Tests inside each group**: single-sample (one-sample t-test, Wilcoxon), LMM across time and CMH across time.
- **Scores**: parallelism scores (inside each group), divergence scores (between the groups) and dN/dS ratios.
- **Config**: one entry per comparison, giving its two timepoints as `earlier:` and `later:`. The later timepoint is the derived state: changes are measured from earlier to later.

```yaml
analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: pre
      later: post
```

## Statistical tests at a glance

| Test | What it compares | Data type |
|------|------------------|-----------|
| Two-sample unpaired (t-test, Mann-Whitney U) | The two groups, replicates treated as independent | Single or longitudinal |
| Two-sample paired (paired t-test, Wilcoxon) | The two groups, matched replicate by replicate | Single or longitudinal |
| Linear mixed model (LMM) | The two groups, with a random effect per replicate | Single or longitudinal |
| Cochran-Mantel-Haenszel (CMH) | Base counts of the two groups, stratified by replicate | Single or longitudinal |
| Single-sample (one-sample t-test, Wilcoxon) | One group's change against zero | Longitudinal |
| LMM across time, CMH across time | One group's earlier against later samples | Longitudinal |

See the [Statistical Tests Reference](../reference/statistical_tests.md) for details and the [Use Cases](../examples/use_cases.md#when-the-mixed-model-can-be-used) page for when the mixed model can be used.

## Key terms

### MAGs (metagenome-assembled genomes)

Each MAG stands for one microbial population. AlleleFlux analyses every MAG on its own. A mapping file links each contig to its MAG.

### Parallelism score

The share of a MAG's sites whose allele frequencies change significantly inside one group. A high score means the same alleles rose or fell across independent replicates: a sign of selection rather than random drift. Scores exist per MAG, per taxon and, optionally, per gene.

### Divergence score

The share of a MAG's sites whose allele frequencies differ significantly between two groups. A high score points to group-specific selection.

### dN/dS ratio

The rate of protein-changing (non-synonymous, dN) against silent (synonymous, dS) changes:

- **dN/dS > 1**: positive selection; protein changes are favoured.
- **dN/dS = 1**: neutral evolution.
- **dN/dS < 1**: purifying selection; protein changes are removed.

AlleleFlux compares each subject's earlier and later sample at the significant sites (Nei-Gojobori method).

### Eligibility

Not every MAG has enough data for every test. For each comparison, an eligibility table says which MAGs have enough replicates passing quality control for each test. Only those MAGs are tested.

## What you can use it for

- **Experimental evolution**: microbial adaptation under controlled conditions.
- **Longitudinal microbiome studies**: allele frequency changes during diet changes, antibiotic treatment, disease or environmental change.
- **Group comparisons**: genes that evolve differently between treatment and control.
- **Selection targets**: genes under positive or purifying selection.

For worked examples, see the [Tutorial](../examples/tutorial.md), [Use Cases](../examples/use_cases.md) and [Interpreting Results](../usage/interpreting_results.md).

## Requirements

- Python >= 3.10
- R (for CMH tests via rpy2)
- samtools (for profiling)
- Snakemake >= 8.0
- See [Installation](installation.md) for the full list

## Next steps

- [Installation](installation.md): install AlleleFlux
- [Quickstart](quickstart.md): run your first analysis
- [Input Preparation](../usage/input_preparation.md): prepare your data

## Details

### How the workflow runs

AlleleFlux is one Snakemake workflow. It runs in two stages:

```text
BAM files + FASTA + Metadata
    |
    v
Stage 1: Profiling -> Metadata -> QC -> Eligibility (checkpoint)
    |
    v
Stage 2: Allele Analysis -> Preprocessing -> Statistical Tests -> P-value Summary -> Scores
                                                 |
                                  +--------------+--------------+
                                  v                             v
                           Between groups                 Inside each group
                  (unpaired, paired, LMM, CMH)   (single-sample, LMM/CMH across time;
                                                        longitudinal data)
```

**Stage 1: profiling and quality control**

1. **Profiling**: count the bases (A, C, G, T) at every position of every MAG in each BAM file, with `samtools mpileup`.
2. **Sample lists**: write, for each MAG and timepoint, the list of samples and their profiles.
3. **Quality control**: keep the samples whose coverage breadth and depth pass the thresholds.
4. **Eligibility**: decide which MAGs have enough passing replicates for each test. Only those MAGs go on to stage 2.

**Stage 2: analysis and scoring**

5. **Allele frequency analysis**: compute allele frequencies, and for longitudinal data each replicate's change from the earlier to the later timepoint.
6. **Preprocessing** (optional, on by default): drop sites that a quick screening test (`statistics.filter_type`, `statistics.max_zero_count`) finds unlikely to be significant.
7. **Statistical testing**: run the switched-on tests: between the groups (unpaired, paired, LMM, CMH) and, for longitudinal data, inside each group (single-sample, LMM across time, CMH across time).
8. **P-value summary**: one table per test with each site's smallest p-value and its Benjamini-Hochberg q-value (FDR).
9. **Scoring**: parallelism and divergence scores per MAG and per taxon: the share of a MAG's tested sites whose p-value is below `statistics.p_value_threshold`. The CMH test between groups on longitudinal data counts differently; see [Statistical Tests](../reference/statistical_tests.md).
10. **Gene scores and outlier genes** (optional; outlier genes are experimental): the same scores per gene, and genes with more significant sites than their genome.
11. **dN/dS analysis** (longitudinal data): synonymous and non-synonymous changes at the significant sites, per subject.
12. **Figures**: score heatmaps and boxplots per comparison, and one HTML run report.

Allele frequency trajectory plots are made with separate tools; see the [Visualization Guide](../usage/visualization_guide.md).

The workflow runs MAGs and samples side by side, resumes after an interruption, and runs on a workstation or a SLURM cluster.

### Quality control in short

- Samples are filtered by coverage breadth and depth.
- Each MAG's eligibility is decided per test.
- Optional site-level preprocessing runs before the tests.
- p-values get a Benjamini-Hochberg correction, over all sites or per MAG (`statistics.fdr_group_by_mag_id`).
