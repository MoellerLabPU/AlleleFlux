# dN/dS Analysis Guide

This guide covers dN/dS ratio analysis in AlleleFlux using the Nei-Gojobori (1986) method with path averaging.

## Overview

The **dN/dS ratio** (ω) measures evolutionary selection by comparing:
- **dN**: Rate of non-synonymous substitutions (change amino acid)
- **dS**: Rate of synonymous substitutions (silent mutations)

**Interpretation:**

| dN/dS | Selection Mode |
|-------|----------------|
| < 1 | **Purifying selection** – deleterious mutations removed |
| ≈ 1 | **Neutral evolution** – no selective pressure |
| > 1 | **Positive selection** – advantageous mutations favored |

## Methodology

### Nei-Gojobori Method with Path Averaging

AlleleFlux implements the **NG86 method** to calculate dN/dS ratios from statistically significant sites identified by the workflow.

#### Key Features

1. **Potential Sites Calculation**
   - For each codon, determine how many possible single-nucleotide changes are synonymous vs. non-synonymous
   - Results in fractional S and N values (e.g., ATG: S=1.0, N=8.0)

2. **Path Averaging for Multi-Position Changes**
   - When multiple positions change in a codon (k=2 or k=3), enumerate all possible mutational pathways
   - Average S/NS classifications across paths
   - Exclude pathways through intermediate stop codons
   - Example: AAA→TTG has 6 pathways (3!), each potentially classifying mutations differently

3. **Codon-Level Analysis**
   - Pre-computed cache for all 64 codons (potential sites)
   - Pre-computed cache for all 4,096 codon pairs (path-averaged counts)
   - O(1) lookups during analysis for efficiency

**Formula:**

```text
For each gene:
  Total_S = Σ(potential S sites for each codon)
  Total_N = Σ(potential N sites for each codon)

  Observed_S = Σ(path-averaged S count for changed codons)
  Observed_N = Σ(path-averaged NS count for changed codons)

  pS = Observed_S / Total_S
  pN = Observed_N / Total_N

  dN/dS = pN / pS
```

### What Is Compared

dN/dS is worked out **per subject**. For one subject and one genome:

1. Take the genome's significant sites (from one statistical test, see below). Only sites that name exactly one gene are used.
2. Rebuild each of those genes as it was in the subject's **earlier** sample: at every covered position the majority base of that sample replaces the reference base.
3. At each significant site, read the majority base of the subject's **later** sample. A codon whose majority base differs between the two samples is a *codon event*.
4. Classify the events (synonymous / non-synonymous, path-averaged) and divide by the possible sites.

A significant site where the subject's majority base did not change adds nothing. The counts come from the allele-frequency cache (QC-passing samples, after the site-depth filter), never from raw profiles.

### Two Ratios per Genome

The same observed counts are divided by two different yardsticks, and both are reported:

| Ratio | Possible sites counted over | Where |
|-------|-----------------------------|-------|
| **Whole-gene** | every codon of every gene that has at least one codon event | `*_mag_summary_ng86.tsv`, `dnds_mouse_genome_*.tsv` |
| **Global** | only the codons that changed, each once | `*_global_dnds_ng86_summary.tsv`, `dnds_mouse_genome_global_*.tsv` |

Both equal `(observed NS / observed S) × (possible S / possible NS)`; they differ only in the mix of possible sites. Small example: a subject has 2 non-synonymous and 2 synonymous events.

| | Possible NS | Possible S | dN | dS | dN/dS |
|---|---|---|---|---|---|
| Whole-gene (all codons of the genes hit) | 20 | 4 | 2/20 = 0.10 | 2/4 = 0.50 | 0.20 |
| Global (the changed codons only) | 9 | 3 | 2/9 = 0.22 | 2/3 = 0.67 | 0.33 |

The two tend to come closer as the number of events grows; with a handful of events they can differ noticeably. In the global table `dN` and `dS` are not proportions and can exceed 1.

### Workflow Integration

dN/dS follows statistical testing:

```text
Statistical tests → alleleflux-p-value-summary → significant sites (one table per comparison)
                                                        ↓
     alleleflux-dnds-from-timepoints   (one job per subject of a cell)
                                                        ↓
     alleleflux-dnds-rollup            (one job per cell → four tables)
```

Turn it on with `analysis.use_dnds: true` (longitudinal data only) and choose the test whose significant sites are used with `dnds.dn_ds_test_type` ([configuration](../reference/configuration.md#dnds)). The work is split into **cells**, and nothing is pooled across them:

| Kind of test | A cell is | Folder |
|--------------|-----------|--------|
| Within-group (`single_sample_*`, `lmm_across_time`, `cmh_across_time`) | a timepoint pair + a group | `dnds_analysis/{earlier}_{later}/{group}/` |
| Between-group (`two_sample_*`, `lmm`, `cmh`) | a comparison + one of its groups | `dnds_analysis/{earlier}_{later}-{groupA}_{groupB}/{group}/` |

With a within-group test each group is analysed with its own subjects at its own significant sites. A group that appears in several comparisons of the same timepoint pair (a shared control, for example) is one cell: its sites are the union of its significant sites in those comparisons' tables. With a between-group test the sites belong to the comparison, and each of its two groups is a cell analysed at those same sites.

**Inputs of a subject's job:**

1. The cell's per-site results table(s) from `alleleflux-p-value-summary`
2. The allele-frequency cache of the two timepoints
3. Prodigal gene predictions (nucleotide FASTA)

When strain turnover is on (`analysis.use_strain_turnover: true`), the roll-up waits for the strain tables and copies each subject's strain-background word onto its rows.

## Usage

Inside the workflow nothing needs to be run by hand. The commands below are what the two rules run, and can be used on their own.

### One Subject

```bash
alleleflux-dnds-from-timepoints \
    --significant_sites p_value_summary/pre_post-treatment_control/p_value_summary_single_sample_pre_post-treatment_control.tsv \
    --test-type single_sample_tTest \
    --group-analyzed treatment \
    --p_value_column q_value \
    --p_value_threshold 0.05 \
    --ancestral_sample_id subj1_pre \
    --derived_sample_id subj1_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir dnds_analysis/pre_post/treatment/subj1 \
    --prefix subj1
```

### Key Parameters

| Parameter | Description |
|-----------|-------------|
| `--significant_sites` | One or more per-site results tables from `alleleflux-p-value-summary`. Several tables are united: a site significant in at least one is used, once |
| `--test-type` | Keep only rows of this test, as written in the table's `test_type` column (e.g. `single_sample_tTest`, `two_sample_paired_tTest`, `CMH`, `LMM`) |
| `--group-analyzed` | Keep only the rows of this group (within-group tests). A table without a `group_analyzed` column stops the command |
| `--p_value_column` | `q_value` (FDR-corrected) or `min_p_value` (default: `q_value`) |
| `--p_value_threshold` | Significance cutoff (default: 0.05) |
| `--ancestral_sample_id`, `--derived_sample_id` | The subject's earlier and later sample |
| `--ancestral_timepoint`, `--derived_timepoint` | The two timepoint labels (they name the cache files) |
| `--cache_dir` | The run's `allele_freq_cache/` folder |
| `--mag_ids` | Optional: restrict the job to these genomes (default: every genome with a significant site) |
| `--cpus` | Genomes worked on at the same time |

The summary table also has a `timepoint_analyzed` column: it is filled only for the between-groups CMH test on longitudinal data, where each site has one row per timepoint and `group_analyzed` is empty (see [Output Files Reference](../reference/outputs.md)). For that test a site is used when at least one of its two rows passes the cutoff.

### A Group Shared by Several Comparisons

Give every table that holds the group's rows; the sites are united.

```bash
alleleflux-dnds-from-timepoints \
    --significant_sites \
        p_value_summary/pre_post-fat_control/p_value_summary_single_sample_pre_post-fat_control.tsv \
        p_value_summary/pre_post-lean_control/p_value_summary_single_sample_pre_post-lean_control.tsv \
    --test-type single_sample_tTest \
    --group-analyzed control \
    --ancestral_sample_id subj7_pre --derived_sample_id subj7_post \
    --ancestral_timepoint pre --derived_timepoint post \
    --cache_dir allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir dnds_analysis/pre_post/control/subj7 --prefix subj7
```

### The Cell's Tables

Once every subject of a cell has finished:

```bash
alleleflux-dnds-rollup \
    --cell_dir dnds_analysis/pre_post/treatment \
    --subjects subj1 subj2 subj3 subj4 \
    --metadata metadata.tsv \
    --group treatment \
    --timepoints pre_post \
    --strain_turnover_dir strain_turnover/ \
    --out_mouse_genome dnds_analysis/pre_post/treatment/dnds_mouse_genome_pre_post_treatment.tsv \
    --out_mouse_gene dnds_analysis/pre_post/treatment/dnds_mouse_gene_pre_post_treatment.tsv \
    --out_genome dnds_analysis/pre_post/treatment/dnds_genome_pre_post_treatment.tsv \
    --out_mouse_genome_global dnds_analysis/pre_post/treatment/dnds_mouse_genome_global_pre_post_treatment.tsv
```

`--strain_turnover_dir` is optional. Every subject listed must have a finished folder; a missing one stops the command instead of being left out silently.

## Output Files

Full column lists are in the [Output Files Reference](../reference/outputs.md#dnds-analysis-outputs). In short:

```text
dnds_analysis/{scope}/{group}/
├── dnds_mouse_genome_{scope}_{group}.tsv         # subject × genome, whole-gene ratio
├── dnds_mouse_gene_{scope}_{group}.tsv           # subject × genome × gene
├── dnds_genome_{scope}_{group}.tsv               # one row per genome
├── dnds_mouse_genome_global_{scope}_{group}.tsv  # subject × genome, global ratio
└── {subject}/
    ├── {subject}_genome_status.tsv
    └── {mag}/{subject}_{mag}_{test}_{p_col}_*.tsv   (+ *_ancestral_orfs.ffn)
```

("mouse" in the file names means subject.)

### Per-Subject Files

| File | One row per | Key columns |
|------|-------------|-------------|
| `{subject}_genome_status.tsv` | genome with a significant site | `status` (`analysed` or `sample_not_in_cache`), `n_significant_sites`, `n_codon_events` |
| `*_codon_events_ng86.tsv` | changed codon | `ancestral_codon`, `derived_codon`, `ancestral_aa`, `derived_aa`, `k`, `frac_S`, `frac_NS`, `potential_S_codon`, `potential_NS_codon` |
| `*_gene_summary_ng86.tsv` | gene with a changed codon | `total_frac_s`, `total_frac_ns`, `num_codon_events`, `potential_S_sites_gene`, `potential_NS_sites_gene`, `dN`, `dS`, `dN_dS_ratio` |
| `*_mag_summary_ng86.tsv` | genome (one row) | `total_frac_ns`, `total_frac_s`, `num_genes`, `potential_NS_sites`, `potential_S_sites`, `dN`, `dS`, `dN_dS_ratio` (whole-gene ratio) |
| `*_global_dnds_ng86_summary.tsv` | metric (`Metric` / `Value`) | counts of codons by `k`, possible and observed sites, `Global dN/dS (pNS/pS)` (global ratio) |
| `*_ancestral_orfs.ffn` | gene | the gene rebuilt from the earlier sample, named `ancestral_{gene_id}` |

The status table is what tells an empty result apart from a missing one: `analysed` with `n_codon_events` 0 means the sites were examined and no majority base changed; `sample_not_in_cache` means one of the subject's two samples did not pass QC for that genome.

### Cell Tables

| File | One row per | Use it for |
|------|-------------|-----------|
| `dnds_mouse_genome_*.tsv` | subject and genome | the per-subject whole-gene ratio, with `status`, `replicate` and (optionally) `strain_background` |
| `dnds_mouse_genome_global_*.tsv` | subject and genome | the per-subject global ratio |
| `dnds_mouse_gene_*.tsv` | subject, genome and gene | gene-level counts across subjects |
| `dnds_genome_*.tsv` | genome | how many subjects were examined, had changes, had a defined ratio; median / min / max of the whole-gene ratio |

## Interpreting Results

### Understanding dN/dS Values

| dN/dS Range | Interpretation | Example Genes |
|-------------|----------------|---------------|
| 0 - 0.3 | Strong purifying selection | Essential housekeeping genes |
| 0.3 - 0.7 | Moderate constraint | Metabolic enzymes |
| 0.7 - 1.3 | Neutral/weak selection | Structural proteins |
| 1.3 - 3.0 | Positive selection | Antibiotic resistance genes |
| > 3.0 | Strong positive selection | Host-pathogen interaction genes |

**Empty ratio:** `dN_dS_ratio` is empty when no synonymous change was observed (dS = 0). Common for single genes, which often hold one codon event.

### Reading Within-Subject Ratios

These ratios compare two samples of the same subject at sites chosen because they changed, so a few habits help:

- **Compare within a cell, not against 1 alone.** Set a genome's ratio against the other genomes and subjects of the same cell before calling it high or low.
- **A changed majority base is not always a new mutation.** It can also be a shift between strains that were both already present. With strain turnover on, the `strain_background` column shows which subjects had a strain replacement or a dominant-strain change for that genome.
- **Check how many subjects carry the number.** In `dnds_genome_*.tsv`, compare `n_mice_with_changes` with `n_mice_ratio_defined`. The median leans low: a subject with non-synonymous but no synonymous change has no ratio and drops out, while a subject with synonymous but no non-synonymous change stays in at 0.
- **Gene-level ratios are coarse.** With one or two codon events a gene's ratio is 0, empty, or very large; use the gene table for counts across subjects rather than for single ratios.

### Understanding k-Values

The **k** value indicates how many positions changed in a codon:

- **k=1**: Single-position change (e.g., ATG→ATC) – straightforward S/NS classification
- **k=2**: Two positions changed (e.g., ATG→ACG) – 2! = 2 pathways averaged
- **k=3**: Three positions changed (e.g., ATG→CAA) – 3! = 6 pathways averaged

Higher k-values may indicate:
- Longer time between samples
- Stronger selection pressure
- Less reliable dN/dS estimates (fewer intermediate observations)

### Biological Interpretation

**High dN/dS (>1) scenarios:**

1. **Antibiotic exposure**: Resistance gene mutations selected
2. **Nutrient shifts**: Metabolic adaptation to new resources
3. **Immune evasion**: Surface protein diversification
4. **Novel environment**: Rapid adaptation to colonization

**Low dN/dS (<0.5) scenarios:**

1. **Core metabolism**: Essential enzymes under constraint
2. **Structural genes**: Protein folding requirements
3. **Information processing**: Ribosomal proteins, polymerases

## Common Use Cases

### Use Case 1: Genes Under Selection

**Goal:** Identify genes with dN/dS > 1 indicating positive selection.

**Workflow:**

```python
import pandas as pd

# One cell's gene table: subject x genome x gene (names read as text)
genes = pd.read_csv(
    "dnds_analysis/pre_post/treatment/dnds_mouse_gene_pre_post_treatment.tsv",
    sep="\t",
    dtype={"subjectID": str, "replicate": str, "mag_id": str, "gene_id": str},
)

# Per gene: in how many subjects and replicates it changed, and its summed counts
per_gene = genes.groupby(["mag_id", "gene_id"]).agg(
    n_subjects=("subjectID", "nunique"),
    n_replicates=("replicate", "nunique"),
    total_ns=("total_frac_ns", "sum"),
    total_s=("total_frac_s", "sum"),
)
print(per_gene.sort_values("n_subjects", ascending=False).head(20))
```

**Interpretation:** A gene with non-synonymous changes in many subjects and replicates of a cell is a stronger candidate than a gene with a high ratio in one subject.

### Use Case 2: Comparing Selection Across MAGs

**Goal:** Compare selection patterns between microbial taxa.

**Workflow:**

```bash
# One row per genome of the cell: subjects examined, subjects with changes,
# subjects with a defined ratio, and the median / min / max ratio
column -t -s $'\t' dnds_analysis/pre_post/treatment/dnds_genome_pre_post_treatment.tsv | less -S
```

**Interpretation:** Compare genomes within the same cell, and only where enough subjects have a defined ratio (`n_mice_ratio_defined`). Keep cells separate: a different group or timepoint pair is a different table.

### Use Case 3: Pathway-Level Analysis

**Goal:** Determine if functional pathways show coordinated selection.

**Workflow:**

```bash
# Annotate genes (e.g., with KEGG)
# Join gene summary with annotations

# Summarize by pathway
awk '{pathway=$5; dnds=$3; sum[pathway]+=dnds; count[pathway]++}
     END {for (p in sum) print p, sum[p]/count[p]}' annotated_genes.tsv
```

**Interpretation:** Pathways with elevated mean dN/dS suggest functional adaptation.

## Limitations and Considerations

### Majority-Base Calls at Low Depth

- A change is called from the **majority base** of each of the subject's two samples. There is no minimum read depth for that call: a position covered by two reads counts as much as one covered by two hundred.
- **Ties.** When two bases share the top count, the reference base is taken if it is one of them; otherwise one of the tied bases is picked **at random, without a fixed seed**. Two runs on the same data can therefore differ at such positions. They sit at very low depth (for example two reads, one for each of two bases, neither of them the reference base).
- At thinly covered genomes many "changes" may be sampling noise between two small sets of reads rather than real shifts. Check the genome's coverage before reading its ratio.

### Low Coverage Regions

- Insufficient depth → unreliable allele frequency estimates
- Apply QC filters (`breadth_threshold` in config)

### Multiple Substitutions (k>1)

- Path averaging assumes all pathways equally likely
- High k-values may reduce accuracy
- Consider time between sampling points

### Stop Codons

- Intermediate stop codons in pathways are excluded (biologically unrealistic)
- Final stop codons allowed (represent valid termination)

### Sample Size

- Small sample sizes → less statistical power
- Ensure sufficient replicates for significance testing upstream

### Recombination

- dN/dS assumes vertical inheritance
- Horizontal gene transfer can inflate dN/dS estimates
- Consider phylogenetic context

### Time Between Samples

- Short intervals: fewer substitutions, many NaN values
- Long intervals: multiple substitutions (high k), path uncertainty
- Optimal: intermediate divergence (1-5% nucleotide difference)

## Troubleshooting

**Error: "Column(s) [...] not found in the results table"**
: The table lacks a column the job needs: `mag_id`, `contig`, `position`, `gene_id`, the chosen p-value column, `test_type`, or `group_analyzed` when `--group-analyzed` is given. The command stops rather than skip the filter, because skipping it would hand the job another group's sites.

**A subject's folder holds only a status table and a `no_eligible_mags` marker**
: No genome has a significant site for that cell (test, group and cutoff). This is a valid result, not an error.

**Status `sample_not_in_cache`**
: The subject's earlier or later sample did not pass QC for that genome, so it has no rows in the genome's cache. Nothing could be examined; the row is kept so the case is visible.

**Status `analysed` with 0 codon events**
: The sites were examined and the subject's majority base did not change at any of them. Sites that are significant for the group as a whole often do not flip the majority in every subject.

**Warning: "Reference base mismatch"**
: The reference base stored in the cache does not match the Prodigal gene sequence. Verify that the same reference was used throughout the workflow.

**Many empty dN/dS values**
: No synonymous change was observed (dS = 0). Common for single genes and for subjects with few codon events; read counts across subjects instead of single ratios.

**The roll-up stops with "No strain-turnover table for ..."**
: `--strain_turnover_dir` was given but the folder has no table for a genome dN/dS reports on. Inside the workflow the strain step runs first; when running by hand, run it first or leave the flag out.

**Jobs run slowly**
: Each job reads its subject's two samples out of every genome's cache files, which hold all samples of a timepoint. Time grows with the number of genomes that have significant sites and with the size of those cache files; give the job several `--cpus` to work on genomes side by side.

### Validation

Sanity checks:

```bash
# Each changed codon: synonymous + non-synonymous counts add up to k,
# and its possible sites add up to 3
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) c[$i]=i; next}
     {print $c["k"], $c["frac_S"] + $c["frac_NS"], $c["potential_S_codon"] + $c["potential_NS_codon"]}' \
    *_codon_events_ng86.tsv | sort | uniq -c

# The global table's observed counts equal the MAG summary's
cat *_mag_summary_ng86.tsv
grep "Observed" *_global_dnds_ng86_summary.tsv
```

## Further Reading

**Primary References:**

- Nei & Gojobori (1986). *Mol Biol Evol* 3:418-426. [DOI:10.1093/oxfordjournals.molbev.a040410](https://doi.org/10.1093/oxfordjournals.molbev.a040410)
- Yang & Nielsen (2000). *Mol Biol Evol* 17:32-43. (Review of dN/dS methods)

**Related AlleleFlux Documentation:**

- [Interpreting Results](interpreting_results.md) – Allele frequency interpretation
- [Output Files Reference](../reference/outputs.md) – Output file specifications
- [CLI Reference](../reference/cli_reference.md) – Command-line options

**External Tools:**

- [PAML](http://abacus.gene.ucl.ac.uk/software/paml.html) – Phylogeny-based dN/dS
- [HyPhy](http://hyphy.org/) – Hypothesis testing for positive selection
- [SNPGenie](https://github.com/chasewnelson/SNPGenie) – Within-population dN/dS
