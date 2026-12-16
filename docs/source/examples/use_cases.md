# Use Cases

This page gives complete example configurations for six common study designs. Pick the one closest to your study, copy it into your config, and change the paths and names. Each example ends with the files to open first and how to read them. Help with choosing settings comes after the examples; the mixed-model rule and resource tuning are in [Details](#details).

## Before you copy an example

- **Start from the template.** Each block shows the settings to put in a copy of the template (`alleleflux init-config`, or copy `config.template.yml`). Keep the template's other settings.
- **Names.** Group names and timepoint labels must not contain an underscore (`_`). Use `hightemp`, not `high_temp`.
- **Several timepoint pairs in one run.** List every pair under `timepoints_combinations`. Each pair is analysed on its own, and a timepoint shared by two pairs is read only once.
- **Outlier genes** appear in several interpretations below. They are experimental and off by default. To produce them, set `use_gene_scores: true` and `use_outlier_detection: true`.

## Where to find the results

Every example writes into `{root_dir}/longitudinal/`. A comparison is named `{earlier}_{later}-{treatment}_{control}`, for example `pre_during-antibiotic_control`.

| What | File |
|---|---|
| Which MAGs (metagenome-assembled genomes) were tested | `eligibility_table_{comparison}.tsv` |
| Divergence scores (between the two groups) | `scores/processed/combined/MAG/scores_two_sample_paired-{comparison}-MAGs.tsv` (also `two_sample_unpaired`, `lmm`) |
| CMH divergence scores | `scores/processed/combined/MAG/scores_cmh-{comparison}-MAGs-{later}.tsv` |
| Parallelism scores (inside one group) | `scores/processed/combined/MAG/scores_single_sample-{comparison}_{group}-MAGs.tsv` |
| Scores per taxon | `scores/processed/combined/{level}/scores_{test}-{comparison}-{level}.tsv`, `{level}` = `phylum`, `class`, ... (CMH files end in `-{level}-{later}.tsv`) |
| Gene scores (`use_gene_scores: true`) | `scores/processed/gene_scores_{comparison}/{mag}_{test}_gene_scores_individual.tsv` |
| Per-site p-values and q-values | `p_value_summary/{comparison}/p_value_summary_{test}_{comparison}.tsv` |
| Outlier genes (experimental) | `outlier_genes/{comparison}/{mag}_{test}_outlier_genes.tsv` |
| dN/dS per genome | `dnds_analysis/{comparison}/{group}/dnds_genome_{comparison}_{group}.tsv` |

See the [Output Files Reference](../reference/outputs.md) for every file and column.

## Antibiotic resistance evolution

**Question**: How do bacterial communities evolve under antibiotic treatment?

**Design**: Longitudinal fecal samples from 10 antibiotic-treated and 8 control mice, each sampled pre, during and post treatment (54 samples). Two comparisons: pre→during and during→post.

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna   # Prodigal nucleotide output (-d)
  metadata_path: data/metadata/sample_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/antibiotic/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: pre        # early response
      later: during
    - earlier: during     # late response
      later: post
  groups_combinations:
    - treatment: "antibiotic"
      control: "control"
  use_lmm: false          # each mouse is in one group only: see "When the mixed model can be used"
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true

quality_control:
  min_sample_num: 6       # at least 6 replicates per group
  breadth_threshold: 0.2  # 20% of the genome covered
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 8
  mem_per_job: "8G"
  time: "01:00:00"
```

**Run**:

```bash
alleleflux run --config config_antibiotic.yml --threads 16
```

**Files to open** (under `output/antibiotic/longitudinal/`):

- `eligibility_table_pre_during-antibiotic_control.tsv` and `eligibility_table_during_post-antibiotic_control.tsv`: which MAGs were tested
- `scores/processed/combined/MAG/scores_single_sample-pre_during-antibiotic_control_antibiotic-MAGs.tsv`: parallelism in the treated mice during the early response
- `scores/processed/combined/MAG/scores_single_sample-during_post-antibiotic_control_antibiotic-MAGs.tsv`: the same for the late response
- `scores/processed/combined/MAG/scores_two_sample_paired-pre_during-antibiotic_control-MAGs.tsv`: divergence between treated and control mice
- `scores/processed/gene_scores_pre_during-antibiotic_control/`: gene scores, for resistance candidates

**Reading the results**:

1. **Early response (pre→during)**: MAGs with parallelism scores above 2-3% adapt quickly to antibiotic stress. Expect lower scores than in the late phase.
2. **Late response (during→post)**: scores may rise further if selection continues, or level off once the community has stabilized.
3. **Compare the phases**: genes selected in both phases point to core resistance mechanisms; genes in one phase only point to rapid response or fine-tuning.
4. **Compare the groups**: controls should show low parallelism (below 2%) in both phases.
5. **Gene-level outliers** (experimental): look for genes in the CARD database (antibiotic resistance genes). Unknown genes are candidates for new resistance mechanisms.
6. **CMH significance**: p-values below 0.05 show allele changes that agree across mice, not noise inside one mouse.
7. **Example**: a *Bacteroides* MAG with 3% parallelism in pre→during (treated group) and early outliers including `tetR`, then 6% in during→post with more outliers in a porin gene, suggests (1) early selection for direct resistance and (2) later selection for drug efflux.

## Diet-microbiome adaptation

**Question**: How do microbiomes adapt to dietary changes?

**Design**: Two diet groups (high-fat and standard diet), 12 mice per group, sampled at baseline, week 1 and week 4 (72 samples).

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna
  metadata_path: data/metadata/diet_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/diet/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: baseline   # initial response
      later: week1
    - earlier: week1      # longer-term adaptation
      later: week4
  groups_combinations:
    - treatment: "highfat"
      control: "standard"
  use_lmm: false          # each mouse is in one group only
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true
  taxa_score_levels: [phylum, family]

quality_control:
  min_sample_num: 4
  breadth_threshold: 0.1  # lower threshold: coverage may depend on diet
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 12
  mem_per_job: "12G"
  time: "01:30:00"
```

**Run**:

```bash
alleleflux run --config config_diet.yml --threads 12
```

**Files to open** (under `output/diet/longitudinal/`):

- `eligibility_table_baseline_week1-highfat_standard.tsv` and `eligibility_table_week1_week4-highfat_standard.tsv`
- `scores/processed/combined/MAG/scores_single_sample-baseline_week1-highfat_standard_highfat-MAGs.tsv`: early response of the high-fat group
- `scores/processed/combined/MAG/scores_single_sample-week1_week4-highfat_standard_highfat-MAGs.tsv`: later adaptation
- `scores/processed/combined/phylum/` and `scores/processed/combined/family/`: the same scores per phylum and family
- `scores/processed/gene_scores_baseline_week1-highfat_standard/`: metabolic genes under selection

**Reading the results**:

1. **Two phases**: baseline→week1 shows the fast first response; week1→week4 shows slower stabilization.
2. **Metabolic genes**: filter the gene scores for carbohydrate transport, lipid metabolism and short-chain fatty acid synthesis.
3. **Taxa**: in the high-fat group, expect high scores for Bacteroidetes (fiber fermenters) and *Faecalibacterium* (SCFA producers). The standard diet should stay low in both phases.
4. **Phase comparison**: scores may rise, level off or fall from phase 1 to phase 2, depending on how fast the community adapts.
5. **Example**: a *Roseburia* MAG with 3% parallelism in phase 1 and outliers in carbohydrate transport, then 5% in phase 2 with more outliers in propionate synthesis genes, suggests colonization first and metabolic fine-tuning later.

## Host-microbe co-evolution

**Question**: How do host genotypes shape microbial evolution?

**Design**: Wild-type and knockout mice, 10 per group, sampled at weeks 0, 4 and 8 (60 samples).

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna
  metadata_path: data/metadata/host_genotype_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/host/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: week0      # early genotype effects
      later: week4
    - earlier: week4      # late genotype effects
      later: week8
  groups_combinations:
    - treatment: "knockout"
      control: "wildtype"
  use_lmm: false          # each mouse has one genotype
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true

quality_control:
  min_sample_num: 5
  breadth_threshold: 0.15
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 8
  mem_per_job: "8G"
  time: "01:00:00"
```

**Run**:

```bash
alleleflux run --config config_host.yml --threads 16
```

**Files to open** (under `output/host/longitudinal/`):

- `scores/processed/combined/MAG/scores_single_sample-week0_week4-knockout_wildtype_knockout-MAGs.tsv` and `..._wildtype-MAGs.tsv`: parallelism in each genotype, early phase
- `scores/processed/combined/MAG/scores_two_sample_unpaired-week0_week4-knockout_wildtype-MAGs.tsv`: divergence between the genotypes
- the same files with `week4_week8` for the late phase
- `scores/processed/gene_scores_week0_week4-knockout_wildtype/`: gene scores, for surface proteins and secretion systems

**Reading the results**:

1. **Genotype-specific MAGs**: high scores in knockout mice but low or zero in wild-type mice point to selection that depends on the host genotype.
2. **Test significance**: p-values below 0.05 in the unpaired two-sample tests show a genotype effect. Each mouse has one genotype, so the mixed model is off; see [When the mixed model can be used](#when-the-mixed-model-can-be-used).
3. **Genes**: focus on outer membrane proteins, secretion systems (T6SS, Sec) and immune-related factors.
4. **Convergent evolution**: several MAGs with similar outlier genes (for example the same flagellar genes) suggest host-driven convergence.
5. **Timing**: compare week0→week4 with week4→week8 to see whether selection is fast early or gradual.
6. **Example**: a *Bacteroides* MAG with 0% parallelism in wild-type but 4% in knockout mice in phase 1, then 0% and 7% in phase 2, with outliers in flagellar genes and mucus-degrading glycosidases in both phases, suggests growing genotype-dependent selection for motile mucus colonizers.

## Environmental adaptation

**Question**: How do soil communities adapt to pollution?

**Design**: Contaminated and pristine soil sites, each site sampled at months 0, 3 and 6. Four to five sites per treatment.

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna
  metadata_path: data/metadata/environmental_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/environmental/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: month0     # initial response
      later: month3
    - earlier: month3     # sustained adaptation
      later: month6
  groups_combinations:
    - treatment: "contaminated"
      control: "pristine"
  use_lmm: false          # each site is in one group only
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true

quality_control:
  min_sample_num: 3       # 4-5 sites per group
  breadth_threshold: 0.1  # environmental samples often have lower coverage
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 8
  mem_per_job: "8G"
  time: "01:00:00"
```

**Run**:

```bash
alleleflux run --config config_env.yml --threads 8
```

**Files to open** (under `output/environmental/longitudinal/`):

- `scores/processed/combined/MAG/scores_single_sample-month0_month3-contaminated_pristine_contaminated-MAGs.tsv`: parallelism at the contaminated sites, first phase
- `scores/processed/combined/MAG/scores_cmh-month0_month3-contaminated_pristine-MAGs-month3.tsv`: CMH divergence, first phase
- `p_value_summary/month0_month3-contaminated_pristine/p_value_summary_cmh_month0_month3-contaminated_pristine.tsv`: per-site CMH p-values and q-values
- the same files with `month3_month6` for the second phase
- `scores/processed/gene_scores_month0_month3-contaminated_pristine/`: gene scores, for pathway annotation

**Reading the results**:

1. **Two phases**: month0→month3 shows the fast first response; month3→month6 shows sustained or stronger adaptation.
2. **CMH significance**: p below 0.05 confirms parallel evolution across contaminated sites in that phase.
3. **Over time**: scores at contaminated sites may rise across both phases; pristine sites should stay low.
4. **Genes**: heavy metal efflux (CzcA, CopA), hydrocarbon degradation (alkane hydroxylase, cytochrome P450) or other xenobiotic pathways are credible pollution-responsive genes.
5. **Pathways**: use KEGG annotation to find whole degradation operons under selection.
6. **Example**: an *Arthrobacter* MAG with 5% parallelism at contaminated sites in phase 1 and outliers for mercury resistance (merA), then 9.5% in phase 2 with more outliers for arsenic efflux (arsB), suggests a mercury response first and broader tolerance later. If these genes are absent at pristine sites in both phases, pollution drove the selection.

## Fecal microbiota transplant (FMT) study

**Question**: How does a transplanted microbiome adapt and stabilize in its recipients?

**Design**: 15 FMT recipients and 10 placebo recipients, each sampled before treatment and at day 1, week 1 and month 3 after it (100 samples). Every subject is sampled at every timepoint, because a longitudinal comparison pairs each subject's two samples.

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna
  metadata_path: data/metadata/fmt_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/fmt/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: prefmt     # whole period
      later: month3
    - earlier: prefmt     # colonization shock
      later: day1
    - earlier: day1       # establishment
      later: week1
    - earlier: week1      # stabilization
      later: month3
  groups_combinations:
    - treatment: "fmt"
      control: "placebo"
  use_lmm: false          # each subject is in one group only
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true

quality_control:
  min_sample_num: 5
  breadth_threshold: 0.15 # clinical samples vary; balance coverage and MAG count
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 12
  mem_per_job: "16G"
  time: "02:00:00"
```

**Run**:

```bash
alleleflux run --config config_fmt.yml --threads 16
```

**Files to open** (under `output/fmt/longitudinal/`):

- `scores/processed/combined/MAG/scores_single_sample-prefmt_month3-fmt_placebo_fmt-MAGs.tsv`: parallelism in the FMT recipients over the whole period
- the same file for `prefmt_day1`, `day1_week1` and `week1_month3`: one score table per phase
- `scores/processed/combined/MAG/scores_cmh-week1_month3-fmt_placebo-MAGs-month3.tsv`: CMH divergence in the late phase

**Reading the results**:

1. **Whole period**: placebo recipients should stay low (about 0-2%); FMT recipients rise, for example from about 1% to 3-8% by month 3.
2. **Phases**:
   - **prefmt→day1**: colonization shock; large allele frequency swings, weak but detectable parallelism (about 1-2%).
   - **day1→week1**: scores rise toward a plateau.
   - **week1→month3**: scores level off as the transplanted community settles; CMH p-values get smaller (p < 0.01), a sign of shared adaptation across recipients.
3. **Genes by phase**:
   - **Early**: stress response and first adhesion.
   - **Late**: colonization (adhesins, mucin binding), nutrient scavenging (vitamin synthesis, carbohydrate transport) and immune evasion (flagellar reduction, LPS modification).
4. **Parallelism across recipients**: strong CMH signals in the late phase mean that similar lineages meet similar pressures in different recipients.
5. **Example**: a *Faecalibacterium* MAG with 1% in prefmt→day1, 2% in day1→week1 and 5% in week1→month3, with month-3 outliers in butyrate production and flagellar genes, while placebo recipients stay near 0%, points to selection inside the FMT recipients.

## Experimental evolution in bioreactors

**Question**: How do microbial communities evolve during serial passage in bioreactors?

**Design**: Four replicate bioreactors at high temperature (40°C) and four at standard temperature (37°C), sampled at generations 0, 100 and 200 (24 samples).

```yaml
input:
  fasta_path: data/reference/combined_mags.fa
  prodigal_path: data/prodigal/combined_genes.fna
  metadata_path: data/metadata/bioreactor_metadata.tsv
  gtdb_path: data/taxonomy/gtdbtk.bac120.summary.tsv
  mag_mapping_path: data/mapping/mag_mapping.tsv

output:
  root_dir: output/bioreactor/

analysis:
  data_type: longitudinal
  timepoints_combinations:
    - earlier: gen0       # whole experiment
      later: gen200
    - earlier: gen0       # early adaptation
      later: gen100
    - earlier: gen100     # late adaptation
      later: gen200
  groups_combinations:
    - treatment: "hightemp"
      control: "standard"
  use_lmm: false          # each reactor is in one group only
  use_significance_tests: true
  use_cmh: true
  use_gene_scores: true

quality_control:
  min_sample_num: 4       # 4 reactors per group; a higher value leaves no MAG eligible
  breadth_threshold: 0.2  # controlled design, high and even coverage
  coverage_threshold: 1

statistics:
  p_value_threshold: 0.05

dnds:
  p_value_column: q_value
  dn_ds_test_type: two_sample_paired_tTest

resources:
  threads_per_job: 8
  mem_per_job: "8G"
  time: "01:00:00"
```

**Run**:

```bash
alleleflux run --config config_bioreactor.yml --threads 16
```

**Files to open** (under `output/bioreactor/longitudinal/`):

- `scores/processed/combined/MAG/scores_single_sample-gen0_gen200-hightemp_standard_hightemp-MAGs.tsv`: parallelism over 200 generations at high temperature
- the same file for `gen0_gen100` and `gen100_gen200`: early and late adaptation
- `p_value_summary/gen0_gen200-hightemp_standard/p_value_summary_cmh_gen0_gen200-hightemp_standard.tsv`: per-site CMH p-values and q-values across reactors
- `dnds_analysis/gen0_gen200-hightemp_standard/hightemp/dnds_genome_gen0_gen200-hightemp_standard_hightemp.tsv`: dN/dS per genome

**Reading the results**:

1. **Strong parallelism** (gen0→gen200): expect 10-20% in the high-temperature group (cleaner than in animals because conditions are controlled). The standard group should stay below 2%.
2. **CMH strength**: four independent reactors per group can give very small CMH p-values (p < 0.001), a sign of reproducible evolution.
3. **Timing**:
   - **gen0→gen100**: weak to moderate signal (about 1-5%), early beneficial mutations sweep.
   - **gen100→gen200**: scores level off or keep rising, from stabilization or second-site mutations.
   - **gen0→gen200**: the combined signal (10-20% in total).
4. **Gene timeline**: compare the outlier genes of each phase. Early outliers are first-hit beneficial genes (for example heat shock regulators); late outliers are compensatory mutations or fine-tuning.
5. **Expected heat-adaptation genes**: heat shock proteins (GroEL, DnaK), membrane lipid remodeling, oxidative stress resistance (catalase, superoxide dismutase).
6. **dN/dS**: outlier genes with dN/dS above 1 support positive selection. Values near 0-0.2 may mean purifying selection or hitchhiking.
7. **Example**: a MAG with 2% parallelism in gen0→gen100 and an early outlier flagellar gene (possibly thermotaxis), then 13% more in gen100→gen200 with outliers in GroEL and a transporter, and a CMH p-value of 1e-6 across all four high-temperature reactors, while the standard reactors stay below 1%, suggests a thermotaxis response first and protein stability and nutrient transport later.

## Choose your settings

### Single or longitudinal data

| | `data_type: single` | `data_type: longitudinal` |
|---|---|---|
| **Use when** | One timepoint per subject; groups compared side by side | Each subject sampled at two or more timepoints |
| **Example designs** | Disease vs. healthy; treatment A vs. treatment B | Pre/during/post; day 0 → day 7 → day 30 |
| **What is compared** | Allele frequencies of the two groups | Each replicate's change from the earlier to the later timepoint |
| **Tests between the groups** | Two-sample unpaired and paired, LMM, CMH | The same four |
| **Tests inside each group** | None | Single-sample, LMM across time, CMH across time |
| **dN/dS** | No | Yes |
| **Output folder** | `single_timepoint/` | `longitudinal/` |

**Rule of thumb**: if each subject was sampled at several timepoints, use `longitudinal`.

### Which tests to switch on

| Test | Switch | Score column in the score tables | When |
|---|---|---|---|
| Two-sample unpaired and paired, single-sample | `use_significance_tests: true` | `score_tTest (%)`, `score_MannWhitney (%)`, `score_Wilcoxon (%)`; single-sample adds the group, `score_tTest_{group} (%)` | Any design with two groups; the basic tests |
| LMM | `use_lmm: true` | `score_LMM (%)` | Only when each replicate appears in both groups; see [When the mixed model can be used](#when-the-mixed-model-can-be-used) |
| CMH | `use_cmh: true` | `score_CMH (%)` | Several independent replicates (4 or more); finds allele changes that agree across replicates |

**Rules of thumb**:

- **Longitudinal + CMH**: designs with several independent replicates (bioreactors, replicate mice).
- **Longitudinal + LMM**: paired designs only, where the same replicate is measured in both groups (for example a crossover study or matched cages).
- **Single + two-sample tests**: cross-sectional studies.

### Quality control: `breadth_threshold` and `min_sample_num`

| Scenario | `breadth_threshold` | `min_sample_num` | Why |
|---|---|---|---|
| **Isolated culture, high quality** | 0.5-1.0 | 3 | Even coverage; can be strict |
| **Human gut, high biomass** | 0.2-0.3 | 5-6 | Deep sequencing, abundant organisms |
| **Environmental samples** | 0.05-0.1 | 3-4 | Sparse coverage; keep rare MAGs |
| **Very low biomass (lung, blood)** | 0.01-0.05 | 2-3 | Contamination risk; threshold matters |
| **Mixed or stressed communities** | 0.15 | 4 | In between; uneven sampling |

- **`breadth_threshold`**: the fraction of the genome with at least one read. 0.2 means a sample must cover at least 20% of the MAG to pass QC.
- **`min_sample_num`**: the fewest replicates per group (for paired tests, replicates in both groups) a MAG needs to be tested. It must be at least 2.

**How to tune**:

1. Start strict (breadth 0.2, `min_sample_num` 6) for a clean signal.
2. If too few MAGs pass, relax to 0.15 and 5, or 0.1 and 4.
3. Do not go below 0.05 breadth: mapping errors then cause false positives.
4. Never set `min_sample_num` above the number of replicates in your smallest group: no MAG would be eligible.

### Settings for typical studies

These are the keys to change in the template. Each sits in its own section.

**Large animal study** (for example 30 cattle, 3 timepoints):

```yaml
analysis:
  data_type: longitudinal
  use_lmm: false        # each animal is in one group only
  use_cmh: true         # 30 animals = many replicates
quality_control:
  breadth_threshold: 0.2
  min_sample_num: 8
```

**Clinical trial** (for example a probiotic, 20 subjects, pre/post):

```yaml
analysis:
  data_type: longitudinal
  use_lmm: false        # each subject is in one group only
  use_significance_tests: true
  use_cmh: false        # only 20 subjects
quality_control:
  breadth_threshold: 0.15
  min_sample_num: 5
```

**Bioreactor experiment** (4 replicates, 5 timepoints, controlled):

```yaml
analysis:
  data_type: longitudinal
  use_lmm: false        # each reactor is in one group only
  use_cmh: true         # 4 replicates suit CMH
quality_control:
  breadth_threshold: 0.2
  min_sample_num: 4     # the replicate count; higher leaves no MAG eligible
```

**Environmental survey** (for example 10 soil sites, low coverage, sampled once):

```yaml
analysis:
  data_type: single     # one sampling
  use_lmm: false
  use_significance_tests: true
quality_control:
  breadth_threshold: 0.1
  min_sample_num: 3
```

---

For a full worked run, see the [Tutorial](tutorial.md) and [Interpreting Results](../usage/interpreting_results.md).

## Details

### When the mixed model can be used

The mixed model (`use_lmm`) separates two sources of spread: differences between
replicates, and leftover noise. It can only do that when each replicate is measured
more than once in the comparison:

| Design | Rows per replicate | Mixed model |
|---|---|---|
| Each replicate appears in both groups (paired design) | 2 | usable |
| Each replicate belongs to one group only (for example one animal, one diet), also when it is sampled at both timepoints | 1 | **not usable: switch it off** |

With one measurement per replicate nothing in the data says how much of a value is the
replicate's own effect and how much is noise. The model still returns p-values and still
reports that it converged, but the numbers are arbitrary: in a simulation with no true
difference between the groups it called 34 % of sites significant at 0.05 (the unpaired
t-test: 7 %), and refitting the same site with changes at the twelfth decimal moved its
p-value more than ten-fold at most sites. Use the unpaired tests
(`use_significance_tests`) for such designs. Designs where only some replicates are
shared between the groups have not been evaluated.

One switch turns on both mixed models of a longitudinal run: the comparison between the
two groups (one row per replicate and group: the replicate's change between the two
timepoints) and the comparison across the two timepoints inside each group (one row per
replicate and timepoint). When each replicate belongs to one group only, the second
would be usable but cannot be switched on alone; switch `use_lmm` off and read the
change inside a group from the one-group tests (`use_significance_tests`).

### Resources

Set the default for every job under `resources`, and raise it for heavy steps under `resources_override`, keyed by rule name:

```yaml
resources:
  threads_per_job: 8      # threads per job
  mem_per_job: "8G"       # memory per job
  time: "02:00:00"        # wall time per job

resources_override:
  allele_freq_cache:      # reads every sample's profile of one MAG at one timepoint
    mem_per_job: "16G"
  statistical_tests:      # all per-site test rules
    threads_per_job: 16
    mem_per_job: "32G"
    time: "04:00:00"
```

Rough guides:

- **Threads**: give `--threads` the number of cores you have; AlleleFlux runs MAGs side by side.
- **Memory**: 8 GB for a small dataset, 16 GB for a typical study (50-200 MAGs), 32 GB or more for over 500 MAGs, over 1,000 samples or CMH tests with many replicates.
- **Time**: profiling grows with sequencing depth; the per-site tests grow with the number of sites, tests and replicates. CMH tests take the longest on designs with many replicates.

See [Configuration Reference: resources](../reference/configuration.md#resources) for retries and per-rule settings.

### Running the whole workflow inside one SLURM job

You can run the workflow locally inside one SLURM allocation:

```bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=240

alleleflux run --config config.yml --threads 16
```

To submit each step as its own SLURM job instead, use a SLURM profile; see [Running the Workflow](../usage/running_workflow.md#running-on-hpc-clusters-slurm).
