# Gene-Level De Novo Accumulation

Which genes collect new alleles faster than the rest of their genome, and faster in one group than in the other? Here a *de novo* allele is a letter that turned up at the later timepoint and that no covered baseline sample carried; a letter that was already there at baseline is *standing variation*. Switch this on for longitudinal data when you want a list of genes, not only a list of sites. You get one table per comparison with two tests for every gene of every MAG (metagenome-assembled genome).

Events are counted per *replicate*, the unit of subjects that share a microbiome. On this page the replicate is a cage of mice, so the columns say "cage". The analysis reuses the site-level de novo rules of the [Strain Turnover and Baseline Presence guide](strain_turnover_analysis.md): read that first for the presence rule, the baseline scopes and the strain gate.

## Switch it on

```yaml
analysis:
  data_type: "longitudinal"     # longitudinal data only
  use_gene_de_novo: true
  use_pairwise_ani: true        # the default strain gate (carrier) reads the strain-turnover tables,
  use_strain_turnover: true     # so switch these two on, or set baseline_presence.strain_gate: none
```

The workflow then runs `alleleflux-gene-de-novo` once per comparison, right after the allele-frequency step. Every other setting has a default: see [All settings](#all-settings).

The default baseline scope, `cohort`, reads a `collection_date` column in the metadata; see [Which samples are the baseline](strain_turnover_analysis.md#which-samples-are-the-baseline-baseline_scope).

## What you get

All files are in `gene_de_novo/{comparison}/`:

| File | One row per | Read it for |
|---|---|---|
| `gene_de_novo_tests_{comparison}.tsv` | MAG × gene | the two tests: start here |
| `{mag}_gene_de_novo_events.tsv` | candidate rise (cage, position, letter) | the verdict on each new allele, in `origin` |
| `{mag}_gene_de_novo_genes.tsv` | gene × cage | the events and readable bases of each gene in each cage |
| `{mag}_gene_de_novo_cages.tsv` | cage | the cage's events and readable bases over the whole genome |

Every column is listed in [Outputs](../reference/outputs.md#gene-level-de-novo-accumulation).

## How to read the result

### What the two tests ask

Every cage keeps a diary of the new letters that appeared in a genome between the two timepoints of a comparison. Each entry is filed under the gene it landed in. Two questions are then asked of every gene:

* **Test A, within a group:** did the gene get more entries than its share of the readable genome? If a cage saw 20 new alleles across its 1,000,000 readable bases, a gene that is 1 percent of those bases deserves 0.2 of them. The shares of all the group's cages are added up, and the test asks how often chance alone would give the gene at least as many entries as it got.
* **Test B, between the groups:** did the gene collect entries per readable base faster in one group than in the other? Treatment cages caught 5 in 400 metres of river, control caught 0 in 400 metres. If both rivers were equally stocked, each catch is a coin flip between the two, and five on the same side happens 1 time in 16.

The cage is the replicate throughout: mice in a cage share a microbiome, so two mice of one cage carrying the same new allele are one observation, not two.

What counts as an event, and how the tests compute their p-values: see [Details](#details).

### The columns to look at

In the tests table, `{g}` stands for a group name (`n_de_novo_treatment`), and `{a}_vs_{b}` for the two groups of the comparison (`rate_ratio_treatment_vs_control`).

| Column | What it tells you |
|---|---|
| `n_de_novo_{g}` | the counted new alleles in the gene, over group `{g}`'s cages: the number both tests use |
| `expected_{g}` | how many the gene would get at its genome's rate: Test A's fair share |
| `p_value_exact_vs_genome_{g}`, `q_value_exact_vs_genome_{g}` | Test A, the result: more events than the gene's share? |
| `rate_ratio_{a}_vs_{b}` | Test B's direction: above 1 means group `a` collected events faster per readable base |
| `p_value_exact_between`, `q_value_exact_between` | Test B, the result: faster in one group than in the other? |
| `n_cages_hit_{g}`, `max_events_one_cage_{g}` | how many cages share the events, and the largest pile in one cage |
| `note_{g}`, `note_between` | why a test has no p-value or no q-value ([the note words](#what-the-note-words-mean)) |

### A worked example

One gene, eight cages per group, both groups holding the same share of the gene's readable bases. Made-up numbers:

| column | value | reading |
|---|---|---|
| `n_de_novo_treatment` | 6 | six counted new alleles in the treatment cages |
| `expected_treatment` | 0.9 | at its genome's rate, the gene was due 0.9 |
| `p_value_exact_vs_genome_treatment` | 0.00034 | Test A: six where 0.9 were due is rare by chance |
| `n_de_novo_control` | 0 | no new allele in the control cages |
| `rate_ratio_treatment_vs_control` | inf | every event is in treatment |
| `p_value_exact_between` | 0.031 | Test B: six against none, at equal shares |
| `n_cages_hit_treatment`, `max_events_one_cage_treatment` | 6, 1 | six cages, one event each: no single cage carries the gene |

Both exact p-values are small, and the events are spread over six cages. Now read the two `q_value_exact_*` columns: the q-value decides a call, because thousands of genes are tested. If `q_value_exact_between` is blank and `note_between` reads `out_of_reach`, the gene was left out of Test B's correction.

### Which p-value to read

| Column | Role | Trust it when |
|---|---|---|
| `p_value_exact_*`, `q_value_exact_*` | **the result** | always. It is exact for any count, however small. It assumes each event is an independent draw |
| `p_value_f_*`, `q_value_f_*` | second opinion | a gene has many events and the cages may differ. It is the only one that asks whether the cages agree |
| `p_value_chi2_*`, `q_value_chi2_*` | the same second opinion on the bolder curve | many cages |

Reading rule:

* **Exact small and F small:** the strongest result.
* **Exact small and F not:** look at `n_cages_hit_{g}` (cages with at least one of the gene's events) and `max_events_one_cage_{g}` (the largest pile in one cage). One loud cage may be carrying the gene. `events_per_cage_{g}` lists the piles themselves with their cage names, largest first: twenty events reading `c3:10, c1:3, c5:2, c7:2, c8:2, c2:1` lean on one cage, twenty reading `c1:4, c2:3, c3:3, c5:3, c6:3, c7:2, c8:2` do not, and the exact p-value is the same for both. A cage that leads the list in gene after gene of one genome runs hot across that genome.
* **The exact column is the result on every dataset.** Never pick the column by which one gives more calls.

Example: 15 cages per group, ten events in treatment, none in control.

| pattern | cages hit | largest pile | exact | `chi2` | `f` | flag |
|---|---|---|---|---|---|---|
| ten events in ten different cages | 10 | 1 | 0.0020 | 0.0002 | 0.0009 | (blank) |
| ten events in one cage | 1 | 10 | 0.0020 | 0.096 | 0.107 | `clump_discounted` |

The exact p-value is the same in both rows: it counts events and cannot see which cage they came from. The second opinions and the two count columns can.

The `clump_flag_*` column is blank when no cage holds 2 or more of a gene's events. Otherwise it reads `clump_no_discount` or `clump_discounted`; see [The clump flag](#the-clump-flag).

### What the note words mean

| `note_*` word | What happened |
|---|---|
| (blank) | the test ran |
| `below_cage_floor` | fewer than `quality_control.min_sample_num` of the group's cages entered the gene (Test B: of either group), so nothing was tested |
| `no_events` | Test B: no event in either group, so there is nothing to compare |
| `no_exposure` | the expectation is zero, so there is nothing to compare against |
| `no_residual_df` | Test B with one cage per group: no replicate, no verdict |
| `out_of_reach` | Test B: too few events to beat the bar; the p-values are kept and the q-values are blank ([why](#which-genes-count-in-the-correction)) |

## Details

### What counts as an event

1. **Candidates** are the letters whose cage-average share went up between the two timepoints, read from the pipeline's mean-change table (`allele_freq.py`, mice sampled at both timepoints, after the zero-difference filter). Nothing else can become an event.
2. Each candidate is judged **per cage** with the site-level rules, reused as they are: a later-timepoint mouse of the cage must carry the letter by the presence rule (otherwise `not_present_later`); the letter must be absent from every covered baseline sample under `baseline_scope` (`standing_variation` when present, `de_novo_below_detection` when a whisper of it was there, `baseline_not_covered` when no baseline sample was deep enough); de novo alleles within `cluster_window_bp` of one another **in the same cage** form a block (`block_event`: one imported or recombined chunk, never independent mutations; the window never spans two cages); under `strain_gate: carrier` the cage's carriers are looked up in the strain-turnover table (`new_strain` when more than half of them changed strain, `strain_undetermined` when fewer than `min_determined_carriers` have a verdict).
3. **Counted events** are `de_novo` and `de_novo_below_detection`, plus `block_event` rows when `block_rule: once`.

### Two words, one count, and a second number beside it

The two counted words differ in what the baseline samples showed:

| word | what the covered baseline samples hold |
|---|---|
| `de_novo` | not a single read of the letter, in any of them |
| `de_novo_below_detection` | at least one read of it in at least one of them, but under the detection bar |

Both are events, and both tests use their sum (`n_de_novo`). Beside it the gene and tests tables report `n_de_novo_strict`: how many of the counted events carry the first word. It is a count and nothing else. No expected value, statistic, p-value or q-value reads it.

Example: a gene collects 4 counted events in a group, 1 of them worded `de_novo` and 3 worded `de_novo_below_detection`. The tables read `n_de_novo` 4 and `n_de_novo_strict` 1, and the test is the test for 4 events.

Why the second number is worth reading: each baseline sample that is searched is one more place where a single read of the letter can turn up. So the weaker word becomes more common as more baseline samples are searched, and under `baseline_scope: cohort` in a large study it can be the word of most counted events. The strict count shows how much of a gene's count rests on the stricter evidence. A block row counted under `block_rule: once` is worded `block_event`, so it is in `n_de_novo` and never in the strict count. The word of each single event is in the events table (`origin`).

Under `baseline_scope: cohort` the baseline samples are the same witnesses the site-level analysis reads: the workflow builds their allele-frequency caches (a zero-row cache for a genome with no QC-passing sample at a witness timepoint) and passes this command the same witness lists; see [What `cohort` builds](strain_turnover_analysis.md#which-samples-are-the-baseline-baseline_scope). When the run names its pre-treatment timepoints (`analysis.baseline_presence.pre_treatment_timepoints`), a rise whose carrying witnesses were all sampled after treatment began reads `first_seen_after_treatment_began` in the `origin` column instead of `standing_variation`; see [Three labels](strain_turnover_analysis.md#three-labels-pre_treatment_timepoints). That label is reported only. It is never an event, so the gene counts, the cage counts and both tests are identical with and without the list.

### The denominator: readable bases, never gene length

A gene read over 300 of its 1,200 bases was searched over 300. A base is readable in a cage when some mouse of the cage that was sampled at both timepoints has at least `min_cov` reads there at **both** timepoints (the same `min_cov` as the presence rule). The per-gene and genome-wide readable base counts are the denominators of both tests. A cage made only of mice sampled once was never searched and contributes nothing, rather than "zero mutations in N bases". `min_gene_covered_fraction` (default 0.0) lets a thin reading of a gene keep that cage out of the gene's test; the covered fraction is reported either way.

### How the two tests work

Each test reports **three p-values**, each with its own q-value. **The exact one is the result.** The other two (`chi2` and `f`) are second opinions that ask one extra thing: do the cages agree with one another? [Which p-value to read](#which-p-value-to-read) says how to use the three together.

**Test A** (`gene_vs_genome`), once per group. Each cage contributes the events observed in the gene (`o`) and the events expected if the gene mutated at the cage's genome-wide rate (`e` = the cage's events × the gene's share of the cage's readable genome). With `k = Σo` events and `E = Σe` expected (`expected_{g}`):

```
p_value_exact_vs_genome = P(Poisson(E) >= k)
```

It asks one question only: more events than the gene's share? A gene with no event reads 1.

| events in the gene (`k`) | expected (`E`) | exact p |
|---|---|---|
| 4 | 0.84 | 0.0107 |
| 3 | 0.4 | 0.0079 |
| 1 | 0.005 | 0.0050 |
| 0 | 1.2 | 1 |

This is the Poisson test Good et al. 2017 (*Nature* 551:45-50) use for genes with more mutations than expected.

**Test B** (`group_vs_group`), once per gene. Take the gene's `n` events of both groups together. If the two groups collect events at the same rate, each event lands in group a with a chance equal to group a's share of the gene's readable bases, `L_a / (L_a + L_b)`, so the number in group a is binomial:

```
p_value_exact_between = two-sided binomial test of O_a out of n, at chance L_a / (L_a + L_b)
```

Two-sided means either group may be the faster one: the p-value adds up the chance of every split that is no more likely than the one seen (`scipy.stats.binomtest`).

| events, a vs b | group a's share of the readable bases | exact p |
|---|---|---|
| 5 vs 0 | 50 % | 0.0625 |
| 10 vs 0 | 50 % | 0.0020 |
| 5 vs 0 | 37 % | 0.0069 |
| 0 vs 5 | 37 % | 0.165 |
| 5 vs 0 | 50.3 % | 0.0625 |
| 0 vs 5 | 50.3 % | 0.0303 |

Rows 3 and 4 differ because five events all in the group that holds fewer of the bases is the more surprising split.

**Mirror-image splits can differ by a factor of two even when the shares are almost equal** (the last two rows). That is the two-sided rule at work, not an error. At a share of 50.3 %, "all five in a" has a chance of 0.0322 and "all five in b" a chance of 0.0303. Seeing all five in b, the mirror split is the more likely one, so it is not added: p = 0.0303. Seeing all five in a, the mirror split is the less likely one, so it is added: p = 0.0322 + 0.0303 = 0.0625. Only when the two shares are exactly equal do both splits read 0.0625, and real tables almost never have exactly equal shares. Read `rate_ratio_{a}_vs_{b}` for the direction.

The binomial form of a two-rate comparison is described by Han 2008 (doi 10.1002/pst.289).

**The two second opinions** (`p_value_chi2_*`, `p_value_f_*`). Both start from the likelihood-ratio statistic of the same counts (`lrt_*`) and divide it by the cage disagreement, `dispersion_* = max(1, Pearson X² / spare cages)`: 1 when the cages scatter as chance predicts, larger when a few cages carry the events. That discounted statistic is then read off two curves. `chi2` is the bolder curve, right with many cages. `f` also charges for the disagreement being estimated from few cages.

* Test B's two are two-sided like its exact p-value: chi-square with 1 df, and F(1, `df_resid_between`).
* Test A's two are one-sided like its exact p-value. With `z = sign(rate ratio − 1) × sqrt(lrt / dispersion)`, the `chi2` column is the normal tail above `z` and the `f` column is the t tail above `z` with `df_resid_vs_genome_{g}` spare cages (a t variable squared is an F variable). A gene with fewer events than its share reads near 1 in all three Test A columns, so no column can call a cold gene.

One gene under the three calculators (Test A, three cages, `o = [3, 0, 1]`, `e = [0.2, 0.14, 0.5]`): exact 0.0107, `chi2` 0.074, `f` 0.142. The second opinions are weaker here because three of the four events sit in one cage (disagreement 2.9).

A gene is tested in a group only when at least `quality_control.min_sample_num` of that group's cages entered it (Test B: both groups); below that the note reads `below_cage_floor`. Test B with one cage per group gives no p-value of any kind (`no_residual_df`): no replicate, no verdict.

### The clump flag

A clump is a cage that holds 2 or more of a gene's events. `clump_flag_{g}` (Test A: that group's cages, read with `dispersion_{g}`) and `clump_flag_between` (Test B: a clump in either group, read with `dispersion_between`) put the count and the discount in one word, so a reader can decide whether the second opinions matter on a row.

| word | rule | what it tells you | example (Test B, 8 cages per group, no event in control) |
|---|---|---|---|
| (blank) | no cage holds 2 or more | the events are spread over cages; read exact | 5 events in 5 cages: exact 0.0625, `f` 0.020 |
| `clump_no_discount` | a cage holds 2 or more, and the disagreement is 1 (or could not be computed) | the discount did not react, so the second opinions give no protection on this row; weigh the two count columns | 2 events in one cage: exact 0.5, disagreement exactly 1.00 |
| `clump_discounted` | a cage holds 2 or more, and the disagreement is above 1 | the discount reacted; compare exact with `f` | one cage holds 4 and another 1: exact 0.0625, disagreement 1.59, `f` 0.055 (it would be 0.020 without the discount) |

The flag is a report. It never changes a p-value, a q-value or a family. The word says only whether the discount moved, not by how much: read `dispersion_*` for the size. A lone pair shows why.

| lone pair (2 events in one cage, no other event, every cage reads the same number of bases) | disagreement | word |
|---|---|---|
| Test B, 8 against 8 cages | exactly 1 | `clump_no_discount` |
| Test B, 16 against 12 cages, pair in the group of 16 | 1.15 | `clump_discounted` |
| Test B, 16 against 12 cages, pair in the group of 12 | 1 | `clump_no_discount` |
| Test A, cages that expect the same count | 2 | `clump_discounted` |

With equal groups the discount cannot see a pair at all. With unequal groups the word can change while the discount stays too small to protect much.

### Limits

* **The exact tests treat every event as independent.** Nothing in them discounts a loud cage. The guards are the block rule upstream (under `block_rule: exclude`, the default, new alleles within `cluster_window_bp` of each other in one cage are set aside as a `block_event` before anything is counted), the two count columns, the flag and the `f` column. Under `block_rule: once` that guard is off: every row of a block counts as an event, so a block of k neighbouring alleles in one cage reaches the exact tests as k independent events, the pattern the burst rows [below](#how-the-tests-were-checked) show failing. Two events of one cage that lie further apart than that window inside a long gene are still counted, so look at how a called gene's events are spread over cages before reading it as a hotspot.
* **Exact tests on counts are cautious.** Counts come in steps, so the real false-call rate sits below the promised one, and that costs some power ([numbers below](#how-the-tests-were-checked)).
* **Test A treats the expected count as known**, although it is built from the cages' own genome-wide counts.
* **Test B assumes that the cages of a group collect events at the same rate.** It splits a gene's events between the groups by readable bases alone. When a few cages of one group run hot across a whole genome, that group collects more events in every gene of that genome, and on a dense table a gene with many events shows the tilt although nothing about the gene differs ([numbers below](#how-the-tests-were-checked)). The clump flag does not tell the two apart on such a gene: seven events dropped at random on a group of 8 cages put two in the same cage 98 times in 100, hot cage or not. Check a called gene against its own genome instead. `expected_{a}` and `expected_{b}` are what each group's cages would give the gene from their own genome-wide counts. Five events all in group b where the expected counts read 0.22 against 0.21 stand out from the genome (by that split, five of five in b has a chance of 0.49⁵ = 0.028). Where they read 0.1 against 0.4 the gene mostly repeats its genome (0.8⁵ = 0.33).

### Which genes count in the correction

Every p-value column gets a Benjamini-Hochberg q-value, per MAG when `statistics.fdr_group_by_mag_id` is true, otherwise over every gene of the comparison across all its MAGs. What differs between the two tests is which genes are corrected over.

**Test A corrects over every gene that was examined, hit or not.** A gene at the cage floor with a non-zero expectation gets a p-value whether it collected an event or not (exact p 1 when it did not; blank note). A gene nobody hit had the chance to be hit, so it belongs in the multiple-testing family.

Why it matters, in one example. 200 genes of equal length, eight cages, three cages hold one event each, in three different genes. Each hit gene was due 0.015 events and reads exact p = 0.0149.

| Corrected over | Genes in the family | q of each hit gene | Called |
|---|---|---|---|
| the genes that were hit | 3 | 0.015 | all three |
| every gene examined | 200 | 0.99 | none |

Correcting over the hit genes alone judges luck among the winners: when events are rare, nearly every hit gene looks surprising, and they pass together. Published gene-level tests of this kind run their multiple-testing step over all genes for the same reason (for example Good et al. 2017, *Nature* 551:45-50; Martincorena et al. 2017, *Cell* 171:1029-1041). The consequence: with tens of thousands of genes in the family and expectations far below one event per gene, **a gene needs several events to be called**.

**Test B corrects only over the genes that hold enough events to beat the bar.** A gene with no event in either group is not tested (`no_events`): there is nothing to compare. Among the tested genes most hold one or two events, and a count test has a smallest p-value it can ever give. With one event the most lopsided split possible is 1 against 0. Its best case reads p = 1 when the two groups hold exactly equal shares of the readable bases and about 0.5 otherwise; with two events 0.5 and about 0.25. Such a gene cannot pass whatever its split, yet under plain BH it would still raise the bar for the few genes that can. So each tested gene gets `p_value_best_between`, the smallest exact p-value its total events could give (all of them in one group), and Tarone's rule (Tarone 1990, *Biometrics* 46:515-22) finds the family from those values at the run's significance level `alpha` (`statistics.p_value_threshold`, passed as `--significance_level`):

```
M(k)   = number of tested genes with p_value_best_between <= alpha / k
K      = the smallest k >= 1 with M(k) <= k
family = the tested genes with p_value_best_between <= alpha / K
```

Example: six tested genes, equal shares, `alpha` 0.05.

| gene | total events | best possible p | in the family |
|---|---|---|---|
| 1 | 1 | 1 | no |
| 2 | 1 | 1 | no |
| 3 | 2 | 0.5 | no |
| 4 | 3 | 0.25 | no |
| 5 | 8 | 0.0078 | yes |
| 6 | 10 | 0.0020 | yes |

At k = 1, two genes have a best case at or under 0.05, which is more than 1. At k = 2, two genes are at or under 0.025, which is not more than 2. So K = 2, the family is genes 5 and 6, and BH runs over 2 genes instead of 6. Genes 1 to 4 keep their three p-values, get blank q-values and the note `out_of_reach`.

How to read it:

* **`out_of_reach` means the gene's best case does not beat the family's bar, `alpha / K`.** It says nothing about the groups. The bar is stricter than BH itself needs, so a gene whose best case lies between `alpha / K` and `alpha` is left out as well: add a seventh gene with six events to the example (best case 0.031) and K stays 2, the bar stays 0.025, and that gene reads `out_of_reach`. K is not stored in the table; it can be rebuilt from `p_value_best_between` with the three lines above.
* **The family can be empty.** When no tested gene holds enough events to beat the bar, every tested gene reads `out_of_reach` and the three between-group q columns are blank for the whole table. That is the rule saying no gene could be judged between the groups, and it is the usual outcome on sparse data ([numbers below](#how-the-tests-were-checked)).
* **The family is chosen without looking at the answer.** It reads total events and readable bases only, and those say nothing about which group the events fell in. That is what makes the filter fair (Bourgon et al. 2010, *PNAS* 107:9546-51).
* **The three between-group q columns share the one family**, so the same genes are compared under three calculators.
* **How many events a gene needs.** With exactly equal shares, at least six in total before it can be in the family at 0.05: five against none reads 0.0625, six against none 0.031. With any difference in the shares five can be enough, because the best case then counts one split only: 0.0303 at a share of 50.3 %. With clearly unequal shares it drops further: five events all in a group that holds 37 % of the bases read 0.0069. Whether such a gene ends up in the family still depends on K.

### How the tests were checked

Both tests were run on made-up counts in which no gene is special: 40,000 genes in 20 genomes per comparison, 0.3 to 10 events per cage and genome, cages with equal or unequal rates, 2,000 simulated comparisons per scenario (500 in the scenarios with a planted gene, which measure power). In the unequal scenarios every cage's rate in every genome is multiplied by its own random factor (mean 1, standard deviation 1), so cages differ a lot while the two groups stay alike on average. Test B was also run at 30, 50 and 100 events per cage and genome, because below that its family is almost always empty. Of those twelve denser scenarios ten are in the table; the two at 100 events with 16 against 12 cages were not run to the end. The grid, the random seed and the pass rule were fixed before each run. The promise on trial: at most 5 percent of comparisons with any gene at q < 0.05. The scripts are `notebooks/gene_test_null_simulation.py` (Test A; 8 or 16 cages) and `notebooks/gene_test_between_groups_simulation.py` (Test B; 8 against 8 and 16 against 12 cages); each writes its results table beside it.

Share of comparisons with at least one false call:

| scenarios | exact (the result) | `chi2` | `f` |
|---|---|---|---|
| Test A, no signal, 0.3 to 10 events (16) | 0.3 to 1.25 % | 0.85 to 2.6 % | 0 % |
| Test B, no signal, 0.3 to 10 events (16) | 0 to 2.0 % | 0 to 5.75 % | 0 to 4.4 % |
| Test B, no signal, 30 to 100 events, equal cages (5) | 2.05 to 3.0 % | 5.3 to 9.65 % | 2.2 to 4.65 % |
| Test B, no signal, 30 to 100 events, unequal cages (5) | **4.15 to 13.2 %** | 9.15 to 21.9 % | 6.65 to 10.0 % |
| Test A, events arrive in bursts (4) | 100 % | 98 to 100 % | 0 to 0.15 % |
| Test B, events arrive in bursts (4) | 56 to 92 % | 7 to 55 % | 2 to 36 % |

* **Up to 10 events per cage and genome the promise holds for the exact column in all 32 scenarios.** For Test B that evidence is thinner than the count suggests. In its 8 scenarios with 0.3 or 1 event per cage and genome no gene could beat the bar: the family was empty in every comparison, so 0 % false calls is automatic. At 3 events it was empty in 97.4 to 99.9 % of comparisons. Only the 4 scenarios with 10 events put the test to work (family empty in 54 to 93 % of comparisons, a false call in 0.3 to 2.0 %).
* **Denser tables, Test B: the promise holds with equal cages and breaks with very unequal ones.** These ten scenarios give the test real work (families of 0.9 to 15 genes on average). With equal cage rates the exact column made a false call in 2.05 to 3.0 % of comparisons, in all five scenarios. With unequal cage rates: 4.75 % (8 against 8 cages) and 4.15 % (16 against 12) at 30 events per cage and genome, 7.85 % and 6.0 % at 50, and 13.2 % at 100 (8 against 8). The pass rule (the lower end of the 95 % interval at or below 5 %) fails at 7.85 % and at 13.2 %, and the 6.0 % row passes it by a single comparison. The cause is the last of the [limits](#limits): no gene differs between the groups, yet a few hot cages tilt a whole genome toward their group, and a gene with many events shows that tilt. Neither second opinion rescues these rows: `chi2` reads 9 to 22 %, and `f` does not climb with the density but sits at 6.7 to 10 %, above the promise in all five. So the pass means "safe up to 30 events per cage and genome, and beyond that only when the cages of a group are alike". To place a real table on this scale, take the mean of `n_de_novo_total` over a genome's cages in `{mag}_gene_de_novo_cages.tsv`; to check a called gene, compare its split with `expected_{a}` against `expected_{b}`.
* **An exact calculation with no random draw, for small families.** For a family of a few genes every possible split of every gene's events can be listed, and the chance that the correction calls any gene added up, with no sampling noise. Over a grid of made-up families (1 to 6 genes, 5 to 20 events per gene, group a holding 50 %, 50.3 % or 16 / 28 of the readable bases), 86 of 108 can be a family at all, and the largest chance of a false call among them is 4.87 %. The table is `notebooks/gene_test_between_groups_exact_families_results.tsv` (the script's `--exact-families-only`). It covers what it assumes, that every event lands in a group by that group's share of the readable bases: unequal cages are outside it.
* **Bursts break the exact tests.** In the burst scenarios every arrival puts 1 + Poisson(1) events into the same gene and cage (about two arrivals in three bring two or more). That is a deliberately harsh setting: every event may be part of a clump. The pass above means "safe when events are independent", not "safe with clumps". How clumped a real table is can be read from the table itself: count the rows whose `clump_flag` is not blank. The `f` column holds for Test A; for Test B it only softens the damage.
* **Power.** Test A: a gene that mutated 100 times faster than its genome was called by the exact column in 80 % of comparisons when it collected about six events (16 cages), in 34 % at about three (8 cages), and in 2 % when it collected fewer than one. The `f` column called it in 18 %, 0 % and 0 %. Test B: a gene that mutated 100 times faster in one group, at 10 events per cage and genome, was called by the exact column in 44 % of comparisons at 16 against 12 cages and in 8 % at 8 against 8; by the `f` column in 62 % and 16 %. At 1 event per cage and genome the exact column never called the planted gene, in any of the six scenarios: the family was empty in 99 to 100 % of those comparisons.
* **Why the exact p-value is the result all the same.** A variant of Test B that used the `f` p-value, with a family found from its own best case, was run on the same no-signal counts. It made a false call in 8.0 and 9.5 % of comparisons in the two largest scenarios (the table's `f_own_family` columns). At small counts a curve lookup reads far below the exact probability: five events all in one group with equal shares are exact 0.0625, and 0.0136 on the F curve with 28 spare cages.

### A worked cage

Cage A (treatment) has mice m1 and m2 at both timepoints. Position 150 of gene g1: every baseline sample reads 40 A and no T; m1's later sample reads 20 A and 20 T. The mean-change table says T rose in cage A, so (cage A, 150, T) is a candidate. m1 carries T later; no covered baseline sample has it; no other de novo allele within 1,000 bp in cage A; m1 kept its strain. One `de_novo` event, filed under g1. Cage A read all 300 bases of g1 and 1,000 bases of the genome, and caught one event in all: g1's fair share is 1 × 300 / 1000 = 0.3, observed 1. Now take one such event in each of two treatment cages and none in two control cages. Test A for treatment: 2 events where 0.6 were due, exact p = 0.12. Test B: 4 cages, `df_resid_between` 2, rate ratio infinite, exact p = 0.5 (`f` 0.24). Two events cannot say much whatever the split, and at a significance level of 0.05 the gene is `out_of_reach`.

### Running by hand

```bash
alleleflux-gene-de-novo \
  --comparison pre_post-treatment_control \
  --cache_dir output/longitudinal/allele_freq_cache \
  --allele_analysis_dir output/longitudinal/allele_analysis/allele_analysis_pre_post-treatment_control \
  --metadata metadata/sample_metadata.tsv \
  --prodigal_fasta reference/prodigal_genes.fna \
  --fasta reference/combined_mags.fasta \
  --mag_mapping reference/mag_mapping.tsv \
  --output_dir output/longitudinal/gene_de_novo/pre_post-treatment_control \
  --strain_gate carrier --turnover_dir output/longitudinal/strain_turnover \
  --min_cages 4 --significance_level 0.05 --cpus 8
```

### All settings

```yaml
analysis:
  use_gene_de_novo: true
  gene_de_novo:
    block_rule: "exclude"
    min_gene_covered_fraction: 0.0
    min_determined_carriers: 1
  baseline_presence:          # the shared de novo rules
    baseline_scope: "cohort"
    cohort_witnesses: "sheet"       # who may testify under cohort: sheet | comparisons
    pre_treatment_timepoints: []    # e.g. ["pre"]: reports first_seen_after_treatment_began
    cluster_window_bp: 1000
    max_de_novo_neighbours: 0
    strain_gate: "carrier"    # needs use_strain_turnover (and use_pairwise_ani); or none
```

### How the step runs in the workflow

The rule reads the comparison's mean-change tables and cache files, the sample sheet, the gene file, the reference and the MAG mapping, plus the strain-turnover tables under the carrier gate.

* `strain_gate: group` or `both` stops the run at parse time: a cage has no across-cage vote.
* Under `allele_analysis_only` no gene de novo job is made, like every other downstream analysis.
* A permuted (null) run switches the analysis off together with dN/dS, baseline presence, pairwise ANI and strain turnover (logged at startup): it reads the sample sheet's own labels, not the permuted sheet, and its carrier gate needs the turnover tables a null run does not make.
* The synonymous / nonsynonymous split of the events is deferred: computed against the assembly's codon it would be wrong at every fixed difference between the population and an unrelated reference genome, so it will be added against the baseline codon, the way the dN/dS step reconstructs its ancestral sequence.
