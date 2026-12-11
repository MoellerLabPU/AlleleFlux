
# dN/dS Analysis from Timepoint Comparisons (NG86 Path Averaging)

## 1. Overview

The [`dnds_from_timepoints.py`](../../../alleleflux/scripts/evolution/dnds_from_timepoints.py) script performs **dN/dS ratio analysis** to detect evolutionary selection patterns by comparing ancestral and derived states at statistically significant sites identified by AlleleFlux.

**Important Update:** As of the latest version, this script implements the **Nei-Gojobori (1986) path averaging method** for codons where multiple positions change. This provides more accurate dN/dS estimates than the previous per-site approach.

### Purpose

The **dN/dS ratio** (also written as ω) is the ratio of the rate of **non-synonymous substitutions** (dN) to the rate of **synonymous substitutions** (dS) in protein-coding sequences. This ratio is a fundamental measure in molecular evolution that helps distinguish between different modes of natural selection:

- **dN/dS < 1**: **Purifying (negative) selection** - Most mutations are deleterious and are removed by natural selection. This indicates functional constraint on the protein.
- **dN/dS ≈ 1**: **Neutral evolution** - Mutations are neither beneficial nor harmful, accumulating at random.
- **dN/dS > 1**: **Positive (adaptive) selection** - Non-synonymous mutations confer a fitness advantage and are favored by natural selection.

### Role in AlleleFlux Workflow

This script integrates into the AlleleFlux workflow by:
1. Accepting significant sites identified by [`p_value_summary.py`](../../../alleleflux/scripts/summary/p_value_summary.py)
2. Reconstructing ancestral sequences from one subject's earlier sample (read from the allele-frequency cache)
3. Identifying the codons whose majority base changed in the same subject's later sample
4. Calculating dN/dS ratios at multiple levels (codon, gene, MAG, global)

One run is one subject. The workflow runs it for every subject of a dN/dS *cell* (a scope and a group, see Section 6), and a second script, [`dnds_rollup.py`](../../../alleleflux/scripts/evolution/dnds_rollup.py) (`alleleflux-dnds-rollup`), gathers the cell's subjects into four tables.

### Nei-Gojobori Method with Path Averaging

The script implements the **Nei-Gojobori (1986)** method for calculating dN/dS ratios with proper **path averaging** for multi-position changes. This method:

1. **Calculates potential synonymous (S) and non-synonymous (N) sites** for each codon by considering all possible single-nucleotide changes
2. **Groups sites by codon** to identify codons where multiple positions have changed (k=1, 2, or 3)
3. **For single-position changes (k=1)**: Directly classifies as synonymous or non-synonymous
4. **For multi-position changes (k>1)**: Enumerates all k! mutational pathways and averages S/NS classifications across paths, accounting for path-dependent amino acid changes
5. **Computes fractional counts** for each codon and sums across codons:
   - pN = (sum of fractional NS counts) / (potential non-synonymous sites)
   - pS = (sum of fractional S counts) / (potential synonymous sites)
   - dN/dS = pN / pS

**Why Path Averaging Matters:** When multiple positions change in a codon, the classification of each change (S vs NS) depends on which mutations occurred first. The NG86 method accounts for this by considering all possible orders and averaging, providing more accurate estimates than treating each position independently.

The Nei-Gojobori method is computationally efficient and appropriate for analyzing within-species polymorphism data from metagenomic samples.

---

## 2. Detailed Methodology

### 2.1 Nei-Gojobori Method Implementation

#### Potential Sites Calculation

For each codon, the method determines the **potential** number of synonymous and non-synonymous sites by examining all possible single-nucleotide changes.

**Algorithm:**

For a given codon (e.g., "ATG"):

1. Iterate through each of the 3 positions in the codon
2. For each position, consider all 3 possible alternative nucleotides (excluding the original)
3. Create the mutant codon and translate it to an amino acid
4. Compare the mutant amino acid to the original:
   - If they match → count as **synonymous** (S)
   - If they differ → count as **non-synonymous** (NS)
5. Since there are 9 total changes (3 positions × 3 alternatives), each position contributes 1/3 to the final count

**Fractional Site Counts:**

The final potential S and N sites for a codon are fractional values calculated as:
- **S = (count of synonymous changes) / 3**
- **N = (count of non-synonymous changes) / 3**

This averaging approach accounts for the fact that each nucleotide position can have different proportions of synonymous vs. non-synonymous changes.

#### Path Averaging for Multi-Nucleotide Changes (k > 1)

**Key Innovation:** When a codon has multiple positions changed (k=2 or k=3), the script enumerates all k! mutational pathways and averages the S/NS classifications.

**Why This Matters:**

Consider codon "AAA" (Lysine) changing to "TTG" (Leucine) - 3 positions changed:
- Path 1: AAA → TAA (stop) → TTA (Leu) → TTG (Leu)
- Path 2: AAA → ATA (Ile) → TTA (Leu) → TTG (Leu)
- Path 3: AAA → AAT (Asn) → TAT (Tyr) → TTG (Leu)
- ... (3! = 6 total pathways)

Each pathway may classify the mutations differently. The NG86 method:
1. Enumerates all pathways
2. Classifies each mutation in each pathway
3. **Excludes pathways through intermediate stop codons**
4. Averages the S/NS counts across valid pathways
5. Reports fractional counts (e.g., 1.5 NS, 1.5 S if half the paths yield different classifications)

**Stop Codon Handling:**
- Pathways that create intermediate stop codons are excluded (biologically unrealistic)
- Final stop codons are allowed (represent valid termination mutations)

**Formulas:**

For a gene with multiple codons:
```
Total_potential_S = Σ(S_codon_i)
Total_potential_N = Σ(N_codon_i)
```

For observed substitutions (with fractional counts from path averaging):
```
pN = Σ(fractional_NS_codon_i) / Total_potential_N
pS = Σ(fractional_S_codon_i) / Total_potential_S
dN/dS = pN / pS
```

#### Codon-by-Codon Analysis with NG86 Cache

The implementation uses **two pre-computed caches** to maximize efficiency:

1. **Potential sites cache** (`_CODON_SITE_CACHE`): All 64 codons with their S/N potential sites
2. **NG86 path averaging cache** (`_NG86_CODON_PAIR_CACHE`): All 4,096 codon pairs (64 × 64) with pre-computed fractional S/NS counts

**Cache building at startup:**
- The `_precompute_codon_sites_cache()` function calculates S and N values for all 64 codons
- The `_build_ng86_codon_pair_cache()` function pre-computes path-averaged S/NS counts for all codon pairs
- During analysis, lookups are O(1) for instant retrieval

**Benefits:**
- Avoids redundant pathway enumerations during analysis
- Significant performance improvement for large datasets
- Guarantees consistent results across all analyses

### 2.2 Data Processing Pipeline

#### Step 1: Loading and Filtering Significant Sites

The `load_significant_sites()` function reads one or more per-site results tables written by [`p_value_summary.py`](../../../alleleflux/scripts/summary/p_value_summary.py), each table once, and keeps the sites of this job:

1. Rows of the chosen test (`--test-type`) and, when given, of the chosen group (`--group-analyzed`)
2. Rows with an empty p-value are dropped (their number is logged as a warning)
3. Rows at or below `--p_value_threshold` in the chosen column:
   - `min_p_value`: Raw p-values from statistical tests
   - `q_value`: FDR-corrected q-values (recommended)
4. Rows that name exactly one gene (a site with no gene, or with several genes joined by a comma, cannot be placed in a codon)

The surviving rows of all tables are then **united**: a site that passes in at least one table is kept, once. Several tables are given when the job's group sits in several comparisons of the same timepoint pair.

The sites are split by genome, and every genome with at least one site is worked on (or only those named in `--mag_ids`).

**Required columns in each table:**
- `mag_id`: Metagenome-assembled genome identifier
- `contig`: Contig name
- `position`: 0-based position on the contig
- `gene_id`: Gene identifier from Prodigal
- Selected p-value column (`min_p_value` or `q_value`)
- `test_type` (when `--test-type` is given, which it is by default)
- `group_analyzed` (when `--group-analyzed` is given)

A missing column stops the command: skipping a filter would hand the job another test's or another group's sites.

**No significant site at all** is a valid result: the command writes a header-only status table and an empty `no_eligible_mags` marker, and ends without an error.

#### Step 2: Loading the Two Samples' Counts

The `load_sample_counts()` function reads the subject's earlier and later sample out of the genome's **allele-frequency cache** (`--cache_dir`, one Parquet file per genome and timepoint). The cache holds QC-passing samples only, after the site-depth filter, so dN/dS sees exactly the positions every other per-site step sees. Raw profiles are not read.

**Columns used:**
```
contig  position  ref_base  gene_id  total_coverage  A  C  G  T
contig1 1000      G         gene_1   160             5  3  150 2
contig1 1001      A         gene_1   160             148 6 2   4
```

Each row is one covered position of the sample, with the read count of each nucleotide.

If either sample has no rows in the genome's cache (it did not pass QC for that genome), the genome gets the status `sample_not_in_cache` and is skipped; otherwise its status is `analysed`. Both are written to the per-job status table (Section 5.3).

#### Step 3: Ancestral Sequence Reconstruction

The `reconstruct_ancestral_sequences()` function:

1. Starts with the **reference sequence** from the Prodigal FASTA file
2. For each covered position of the gene in the earlier sample:
   - Determines the **major allele** using the `get_major_allele()` function
   - Handles ties by preferring the reference base or choosing randomly
3. Substitutes major alleles into the reference sequence
4. Handles strand orientation properly (see Section 2.3)

**Major Allele Determination:**
- Counts for each nucleotide (A, T, G, C) are compared
- The allele with the highest count is selected
- A position with no reads keeps the reference base
- In case of ties, the reference base is preferred
- If the reference isn't part of the tie, a random selection breaks the tie. The draw has no fixed seed, so two runs on the same data can differ at such positions (they sit at very low depth, for example one read each for two bases)
- There is no minimum read depth for a majority call

#### Step 4: Identifying Substitutions with NG86 Path Averaging

The `analyze_codon_substitutions_with_ng86_paths()` function:

1. **Groups sites by codon:**
   - For each significant site, determine which codon it belongs to
   - Group all significant sites within the same codon together
   - Identify how many positions changed (k=1, 2, or 3)

2. **For each codon with substitutions:**
   - Retrieve ancestral and derived sequences
   - Extract the codon before and after
   - Look up pre-computed fractional S/NS counts from NG86 cache
   - If not in cache (rare), compute via path enumeration

3. **Path Enumeration (when needed):**
   - The `_enumerate_ng86_paths()` function generates all k! mutation pathways
   - Each pathway is checked for intermediate stop codons (excluded if found)
   - Each valid pathway's mutations are classified as S or NS
   - Fractional counts are averaged across all valid pathways

4. **Output:**
   - Returns codon-level events with fractional S/NS counts
   - Each row represents one codon, even if multiple positions changed
   - Preserves all positional information for tracking

**Example with k=2 (two positions changed):**

Codon "ATG" (Met) → "CTT" (Leu):
- Positions 0 and 2 changed
- 2! = 2 pathways:
  1. ATG → CTG → CTT: NS (Met→Leu), S (Leu→Leu) = 1 NS, 1 S
  2. ATG → ATT → CTT: NS (Met→Ile), NS (Ile→Leu) = 2 NS, 0 S
- Average: **1.5 NS, 0.5 S** (fractional counts)

#### Step 5: Global dN/dS Calculation with Fractional Counts

The `calculate_global_dnds_for_sites()` function implements **codon-level summation** of fractional counts:

**Algorithm:**
1. Load codon-level substitution results (from NG86 analysis)
2. For each codon event:
   - Extract potential S/N sites for the codon
   - Add `frac_S` and `frac_NS` (fractional observed counts) to totals
   - Track unique codons using `(gene_id, codon_start_index)` tuples
3. Sum fractional counts across all codons:
   - `Total_observed_S = Σ(frac_S_codon_i)`
   - `Total_observed_NS = Σ(frac_NS_codon_i)`
4. Calculate rates and ratio:
   - `pS = Total_observed_S / Total_potential_S`
   - `pN = Total_observed_NS / Total_potential_N`
   - `dN/dS = pN / pS`

**Key Difference from Previous Version:**
- Now sums **fractional** S/NS counts (not integer counts)
- Properly handles multi-position changes via path averaging
- Still maintains anti-double-counting for potential sites

**Example:**

| Codon | k | frac_S | frac_NS | Potential S | Potential N |
|-------|---|--------|--------|-------------|-------------|
| ATG→CTT | 2 | 0.5 | 1.5 | 0.0 | 3.0 |
| GTA→GTG | 1 | 1.0 | 0.0 | 0.67 | 2.33 |
| **Totals** | | **1.5** | **1.5** | **0.67** | **5.33** |

- pS = 1.5 / 0.67 = 2.24
- pN = 1.5 / 5.33 = 0.28
- dN/dS = 0.28 / 2.24 = 0.125

### 2.3 Coordinate Systems and Strand Handling

#### Coordinate Systems

The script handles two coordinate systems:

1. **Contig coordinates (0-based):** Positions from the allele frequency profiles
2. **Gene coordinates (0-based):** Positions within individual gene sequences

**Prodigal coordinates** are 1-based in the FASTA headers but are converted to 0-based for internal calculations.

#### Forward Strand Genes

For forward strand genes (strand = +1):

```
Contig:  0    1    2    3    4    5    6    7    8    9   ...
Gene:              0    1    2    3    4    5
         ←gene start (1-based = 3)
```

Position in gene = contig_position - (gene_start - 1)

**Example:** If a SNV is at contig position 5, and the gene starts at position 3 (1-based):
- Position in gene = 5 - (3 - 1) = 5 - 2 = 3

#### Reverse Strand Genes

For reverse strand genes (strand = -1):

The gene sequence in the FASTA file is the **reverse complement** of the genomic sequence. The first base of this sequence corresponds to the gene's **end** position on the contig.

```
Contig:  0    1    2    3    4    5    6    7    8    9   ...
Gene:                            5    4    3    2    1    0
                                              ←gene end (1-based = 8)
```

Position in gene = (gene_end - 1) - contig_position

**Example:** If a SNV is at contig position 5, and the gene ends at position 8 (1-based):
- Position in gene = (8 - 1) - 5 = 7 - 5 = 2

#### Strand-Specific Allele Handling

**Major Alleles vs. Effective Alleles:**

- **Major alleles** from profiles are always on the **forward strand**
- **Effective alleles** for gene sequences must match the strand orientation

For **reverse strand genes**, alleles must be **complemented**:
- A ↔ T
- G ↔ C

The `get_codon_from_site()` function handles this coordinate conversion automatically.

---

## 3. Worked Examples

### Example 1: Calculating Potential Sites for Codon "ATG" (Methionine/Start)

**Original codon:** ATG → Amino acid: **M** (Methionine)

**Step-by-step analysis of all 9 possible changes:**

**Position 0 (A):**
- A→**T**: TTG → **L** (Leucine) - **NS**
- A→**G**: GTG → **V** (Valine) - **NS**
- A→**C**: CTG → **L** (Leucine) - **NS**

**Position 1 (T):**
- T→**A**: AAG → **K** (Lysine) - **NS**
- T→**G**: AGG → **R** (Arginine) - **NS**
- T→**C**: ACG → **T** (Threonine) - **NS**

**Position 2 (G):**
- G→**A**: ATA → **I** (Isoleucine) - **NS**
- G→**T**: ATT → **I** (Isoleucine) - **NS**
- G→**C**: ATC → **I** (Isoleucine) - **NS**

**Summary:**
- Synonymous changes: **0** out of 9
- Non-synonymous changes: **9** out of 9

**Final calculation:**
- S = 0 / 3 = **0.0** potential synonymous sites
- N = 9 / 3 = **3.0** potential non-synonymous sites

**Interpretation:** ATG is the start codon and codes uniquely for methionine. Every single-nucleotide change results in a different amino acid, making it highly constrained.

### Example 2: Calculating Potential Sites for Codon "TTT" (Phenylalanine)

**Original codon:** TTT → Amino acid: **F** (Phenylalanine)

**Step-by-step analysis:**

**Position 0 (T):**
- T→**A**: ATT → **I** (Isoleucine) - **NS**
- T→**G**: GTT → **V** (Valine) - **NS**
- T→**C**: CTT → **L** (Leucine) - **NS**

**Position 1 (T):**
- T→**A**: TAT → **Y** (Tyrosine) - **NS**
- T→**G**: TGT → **C** (Cysteine) - **NS**
- T→**C**: TCT → **S** (Serine) - **NS**

**Position 2 (T):**
- T→**A**: TTA → **L** (Leucine) - **NS**
- T→**G**: TTG → **L** (Leucine) - **NS**
- T→**C**: TTC → **F** (Phenylalanine) - **S** ✓

**Summary:**
- Synonymous changes: **1** out of 9 (position 2: T→C)
- Non-synonymous changes: **8** out of 9

**Final calculation:**
- S = 1 / 3 = **0.33** potential synonymous sites
- N = 8 / 3 = **2.67** potential non-synonymous sites

**Interpretation:** TTT has partial synonymy at the third position (wobble position), where one change (T→C) maintains phenylalanine.

### Example 3: Complete Substitution Analysis with Path Averaging (k=2)

Let's work through a complete workflow with a multi-position change.

**Scenario:**
- Gene: `gene_12345` on forward strand
- Two adjacent positions both have significant changes
- Position 1020: Ancestral G (150 reads) → Derived A (145 reads)
- Position 1021: Ancestral T (148 reads) → Derived C (150 reads)
- These positions fall in the same codon

**Step 1: Extract ancestral codon context**

From the ancestral sequence at positions 1020-1022:
- Position in gene for 1020 = 1020 - (gene_start - 1) = 1020 - 999 = 21
- Codon start = (21 // 3) × 3 = 21 (positions 21, 22, 23)
- Ancestral codon = "**GT**A" (positions 0,1,2 of codon map to contig 1020,1021,1022)

**Step 2: Create derived codon**

Replace positions 0 and 1 with new alleles A and C:
- Derived codon = "**AC**A"

**Step 3: Identify k value**

- Positions 0 and 1 changed
- k = 2, so we need path averaging (2! = 2 pathways)

**Step 4: Enumerate pathways**

Using the `_enumerate_ng86_paths()` function:

**Pathway 1:** Change position 0 first, then position 1
- GTA (Val) → **A**TA (Ile) - **NS** (Val ≠ Ile)
- ATA (Ile) → A**C**A (Thr) - **NS** (Ile ≠ Thr)
- Result: **2 NS, 0 S**

**Pathway 2:** Change position 1 first, then position 0
- GTA (Val) → G**C**A (Ala) - **NS** (Val ≠ Ala)
- GCA (Ala) → **A**CA (Thr) - **NS** (Ala ≠ Thr)
- Result: **2 NS, 0 S**

**Step 5: Average across pathways**

- Average NS = (2 + 2) / 2 = **2.0 NS**
- Average S = (0 + 0) / 2 = **0.0 S**

**Step 6: Record the codon-level event**

```
mag_id: MAG_001
contig: contig_1
position: 1020,1021  (both positions listed)
gene_id: gene_12345
ancestral_codon: GTA
derived_codon: ACA
ancestral_aa: V
derived_aa: T
k: 2
frac_S: 0.0
frac_NS: 2.0
potential_S_codon: 0.67
potential_NS_codon: 2.33
```

**Interpretation:** Even though both pathways yielded the same classification (all NS), the NG86 approach correctly accounts for the path-dependent nature of multi-position changes.

### Example 4: Global dN/dS Calculation with Fractional Counts

Let's calculate a global dN/dS ratio with NG86 path-averaged data.

**Data:**

| Codon Event | Gene | Codon Start | k | Codon Before→After | frac_S | frac_NS | S_codon | N_codon |
|-------------|------|-------------|---|-------------------|--------|--------|---------|---------|
| Event 1 | gene_1 | 21 | 2 | GTA→ACA | 0.0 | 2.0 | 0.67 | 2.33 |
| Event 2 | gene_1 | 24 | 1 | CCT→CCA | 1.0 | 0.0 | 0.33 | 2.67 |
| Event 3 | gene_2 | 15 | 3 | ATG→TTC | 0.83 | 2.17 | 0.00 | 3.00 |

**Step 1: Identify unique codons** (anti-double-counting for potential sites)

All three events are in different codons, so all contribute to potential sites.

**Step 2: Sum potential sites for all codons**

- Total potential S = 0.67 + 0.33 + 0.00 = **1.00**
- Total potential N = 2.33 + 2.67 + 3.00 = **8.00**

**Step 3: Sum fractional observed counts**

- Total observed S = 0.0 + 1.0 + 0.83 = **1.83**
- Total observed NS = 2.0 + 0.0 + 2.17 = **4.17**

**Step 4: Calculate rates**

- pS = 1.83 / 1.00 = **1.830**
- pN = 4.17 / 8.00 = **0.521**

**Step 5: Calculate dN/dS**

- dN/dS = 0.521 / 1.830 = **0.285**

**Interpretation:** The dN/dS ratio of 0.285 indicates **purifying selection**. Note how fractional counts from path averaging (Event 3 with k=3) are properly incorporated into the global calculation.

---

## 4. Functional Breakdown

### 4.1 Core Calculation Functions

#### `_enumerate_ng86_paths(codon1, codon2, table)`

**Purpose:** Enumerate all mutational pathways between two codons and compute path-averaged S/NS counts.

**Input:**
- `codon1` (str): Starting codon (3 bases)
- `codon2` (str): Ending codon (3 bases)
- `table` (CodonTable): Biopython genetic code table

**Output:**
- Tuple of (frac_S, frac_NS, k_value) where:
  - `frac_S`: Average synonymous count across valid pathways
  - `frac_NS`: Average non-synonymous count across valid pathways
  - `k_value`: Number of positions that differ

**Algorithm:**
1. Identify which positions differ (k = 1, 2, or 3)
2. Generate all k! permutations of mutation orders
3. For each pathway:
   - Apply mutations in order
   - Check for intermediate stop codons (exclude pathway if found)
   - Classify each mutation as S or NS
   - Track cumulative S/NS counts for the pathway
4. Average counts across all valid (non-stop) pathways
5. Return fractional results

**Example:**
```python
from Bio.Data import CodonTable
table = CodonTable.unambiguous_dna_by_id[11]
frac_s, frac_n, k = _enumerate_ng86_paths("ATG", "CTT", table)
# Returns: (0.5, 1.5, 2) for a k=2 change with path averaging
```

#### `_build_ng86_codon_pair_cache()`

**Purpose:** Pre-compute fractional S/NS counts for all 4,096 codon pairs (64×64).

**Input:**
- None (uses NCBI genetic code table 11 internally)

**Output:**
- Dictionary mapping `(codon1, codon2)` tuples to `(frac_S, frac_NS, k)` tuples

**Key points:**
- Called once at script startup
- Stores results in global `_NG86_CODON_PAIR_CACHE`
- Enables O(1) lookup during analysis
- Includes all possible codon transitions including multi-position changes

#### `_get_ng86_cache()`

**Purpose:** Lazy initialization wrapper for the NG86 cache.

**Output:**
- Reference to the global `_NG86_CODON_PAIR_CACHE` (builds if not yet initialized)

**Usage:** Called internally by analysis functions to ensure cache exists before lookups.

#### `_calculate_codon_sites(codon, table)`

**Purpose:** Calculate potential S and N sites for a single codon.

**Input:**
- `codon` (str): 3-base DNA string (e.g., "ATG")
- `table` (CodonTable): Biopython genetic code table (default: table 11 for bacteria)

**Output:**
- Tuple of (S_sites, N_sites) as floats

**Algorithm:**
1. Determine the amino acid for the original codon
2. For each of the 3 positions:
   - Test all 3 alternative bases
   - Translate the mutant codon
   - Compare amino acids to classify as S or NS
3. Return (total_S / 3, total_N / 3)

**Example usage:**
```python
from Bio.Data import CodonTable
table = CodonTable.unambiguous_dna_by_id[11]
s_sites, n_sites = _calculate_codon_sites("ATG", table)
# Returns: (0.0, 3.0)
```

#### `_precompute_codon_sites_cache()`

**Purpose:** Pre-compute S/N potential sites for all 64 codons to maximize performance.

**Input:**
- None (uses NCBI genetic code table 11 internally)

**Output:**
- Dictionary mapping codon strings to (S, N) tuples

**Key points:**
- Called once at script startup
- Stores results in the global `_CODON_SITE_CACHE` variable
- Eliminates redundant calculations during analysis

#### `calculate_potential_sites_for_gene(gene_seq_str)`

**Purpose:** Sum potential S and N sites across an entire gene sequence.

**Input:**
- `gene_seq_str` (str): DNA sequence of the gene

**Output:**
- Dictionary with keys "S" and "N" containing totals

**Algorithm:**
1. Iterate through sequence in 3-base steps
2. Look up pre-computed values from cache for each codon
3. Skip partial codons (sequence length not divisible by 3)
4. Sum values across all complete codons

**Example:**
```python
gene_seq = "ATGAAACGTTAA"  # 12 bases = 4 codons
potential_sites = calculate_potential_sites_for_gene(gene_seq)
# Returns: {"S": sum of S values, "N": sum of N values}
```

#### `_group_sites_into_codon_events(sites_df, ancestral_major_alleles, derived_profile_df, prodigal_records, ancestral_seqs)`

**Purpose:** Transform per-site data into per-codon structure for NG86 analysis.

**Input:**
- `sites_df` (DataFrame): Significant sites with columns mag_id, contig, position, gene_id
- `ancestral_major_alleles` (dict): Maps (contig, position) to forward-strand ancestral allele
- `derived_profile_df` (DataFrame): Derived timepoint profile data
- `prodigal_records` (dict): Gene metadata (start, end, strand)
- `ancestral_seqs` (dict): Reconstructed ancestral sequences

**Output:**
- Dictionary (not DataFrame) mapping codon_key to codon_data:
  - codon_key: `(mag_id, gene_id, contig, codon_start_index, strand)`
  - codon_data: Dict with keys:
    - `gene_info`: gene metadata dict
    - `ancestral_seq`: full gene sequence string
    - `contig`: contig name
    - `changes`: list of dicts with per-position change info

**Algorithm:**
1. For each significant site, determine its codon using coordinate conversion
2. Group sites by `(mag_id, gene_id, contig, codon_start_index, strand)` tuple
3. For each codon group:
   - Extract ancestral codon from reconstructed sequence
   - Build derived codon by looking up major alleles in derived profile
   - Handle strand orientation (complement alleles for reverse strand)
   - Record which positions changed (0, 1, and/or 2)
   - Validate alleles (reject ambiguous bases like N, Y, etc.)
   - Store all changes for this codon in a list
4. Return dictionary mapping codon_key to codon_data

#### `analyze_codon_substitutions_with_ng86_paths(sites_df, ancestral_seqs, prodigal_records, derived_profile_df, ancestral_major_alleles, ng86_cache=None)`

**Purpose:** Apply NG86 path averaging to codon-level events and compute fractional S/NS counts.

**Input:**
- `sites_df` (DataFrame): Significant sites with columns mag_id, contig, position, gene_id
- `ancestral_seqs` (dict): Maps gene_id to reconstructed ancestral sequence
- `prodigal_records` (dict): Maps gene_id to gene metadata (start, end, strand)
- `derived_profile_df` (DataFrame): Profile data for derived timepoint
- `ancestral_major_alleles` (dict): Maps (contig, position) to ancestral allele
- `ng86_cache` (dict, optional): Pre-built NG86 codon-pair cache; if None, uses global cache

**Output:**
- DataFrame with one row per codon event, containing:
  - Codon identifiers: `mag_id`, `gene_id`, `contig`, `codon_start_index`, `strand`
  - Sequences: `ancestral_codon`, `derived_codon` (3-base strings)
  - Alleles: `ancestral_allele`, `derived_allele` (comma-separated if k>1)
  - Translations: `ancestral_aa`, `derived_aa`
  - NG86 metrics: `k` (positions changed), `frac_S`, `frac_NS`, `num_valid_paths`
  - Potential sites: `potential_S_codon`, `potential_NS_codon`
  - Position tracking: `changed_positions`, contig positions, gene positions
  - Validity: `is_valid` (False if all paths hit stop codons)

**Algorithm:**
1. Call `_group_sites_into_codon_events()` to transform per-site data to per-codon dict
2. For each codon event:
   - Look up fractional counts from NG86 cache
   - If not cached, compute via `_enumerate_ng86_paths()`
   - Get potential sites from codon sites cache
   - Translate codons to amino acids
   - Classify mutation type based on amino acid change
3. Compile comprehensive results per codon
4. Return enriched DataFrame

**Key Features:**
- Handles k=1, 2, and 3 uniformly through cache lookup or dynamic computation
- Automatically excludes pathways through intermediate stop codons
- Returns fractional counts (not integer per-site counts)
- One row per codon (not per site)

#### `calculate_global_dnds_for_sites(substitution_results_df)`

**Purpose:** Calculate a single global dN/dS ratio using fractional counts with proper codon deduplication.

**Input:**
- `substitution_results_df` (DataFrame): Codon-level substitution results with fractional counts (from `analyze_codon_substitutions_with_ng86_paths`)

**Output:**
- One DataFrame (`Metric` / `Value` rows): the global dN/dS metrics including the k-value distribution, or `None` when there is no codon event

**Key Algorithm:**
1. Use a set to track unique `(gene_id, codon_start_index)` tuples
2. For each codon event:
   - Extract the codon's potential S/NS sites (`potential_S_codon`, `potential_NS_codon`)
   - Only add to global potential totals if codon not previously seen
3. Sum fractional `frac_S` and `frac_NS` across all codons (not deduplicated - each codon counted once)
4. Calculate pN, pS, and dN/dS
5. Include statistics on k-value distribution

**Handles edge cases:**
- Multiple codon events (already deduplicated at codon level)
- Invalid codons (logs warning and skips)
- Division by zero (returns NaN)
- Fractional counts (proper summation)

### 4.2 Data Loading and Reconstruction Functions

#### `load_significant_sites(paths, p_value_column, p_value_threshold, test_type=None, group_analyzed=None)`

**Purpose:** The significant sites one job works on, from one or more results tables.

**Input:**
- `paths` (list of Path): One or more p_value_summary output TSVs
- `p_value_column` (str): "min_p_value" or "q_value"
- `p_value_threshold` (float): A site is significant at or below this value
- `test_type` (str, optional): Keep only rows of this test
- `group_analyzed` (str, optional): Keep only rows of this group

**Output:**
- DataFrame with columns `mag_id`, `contig`, `position`, `gene_id`, one row per site, sorted; empty (same columns) when no site survives

**Filtering steps (per table, each table read once):**
1. Check the needed columns exist (a missing one raises `ValueError`)
2. Keep the rows of the test type and of the group, when given
3. Drop rows with an empty p-value, then apply the significance threshold
4. Keep rows that name exactly one gene

The tables' surviving rows are then concatenated and de-duplicated on `(mag_id, contig, position, gene_id)`.

**Example:** two tables for group `c`. Table 1 holds site 5 (q = 0.01) and site 6 (q = 0.8); table 2 holds sites 5 and 6 (both q = 0.01). With threshold 0.05 the result is sites 5 and 6, each once.

#### `load_sample_counts(cache_dir, mag_id, timepoint, sample_id)`

**Purpose:** One sample's per-position counts of one genome, from the allele-frequency cache.

**Output:**
- DataFrame with columns `contig`, `position`, `ref_base`, `gene_id`, `total_coverage`, `A`, `C`, `G`, `T`, sorted by contig and position; `None` when the sample has no rows in that genome's cache

#### `process_mag(mag_id, sites_to_process, args, prodigal_records)`

**Purpose:** dN/dS of one genome for the job's subject: loads the two samples, rebuilds the ancestral genes, finds the codon events, writes the genome's files.

**Output:**
- The genome's status row: `mag_id`, `n_significant_sites`, `status` (`analysed` or `sample_not_in_cache`), `n_codon_events`

`main()` runs `process_mag` for every genome in a worker pool and writes the rows as `{prefix}_genome_status.tsv`.

#### `get_major_allele(row, ref_base)`

**Purpose:** Determine the most frequent allele at a position.

**Input:**
- `row` (Series): DataFrame row with A, T, G, C count columns
- `ref_base` (str): Reference allele for tie-breaking

**Output:**
- Single character string representing the major allele

**Tie-breaking logic:**
1. Find maximum count across A, T, G, C
2. If only one allele has max count, return it
3. If multiple alleles tie:
   - Prefer reference base if it's in the tie
   - Otherwise, choose randomly to avoid systematic bias

**Example:**
```python
row = pd.Series({"A": 50, "T": 50, "G": 5, "C": 5})
major = get_major_allele(row, "A")  # Returns "A" (ref base breaks tie)

row = pd.Series({"A": 45, "T": 50, "G": 5, "C": 5})
major = get_major_allele(row, "G")  # Returns "T" (clear winner)
```

#### `reconstruct_ancestral_sequences(unique_genes, prodigal_records, profile_by_gene)`

**Purpose:** Reconstruct ancestral sequences by substituting major alleles into reference sequences.

**Input:**
- `unique_genes` (list): Gene IDs to reconstruct
- `prodigal_records` (dict): Gene metadata and sequences
- `profile_by_gene` (DataFrameGroupBy): Ancestral profile data grouped by gene

**Output:**
- Tuple of:
  - `ancestral_orfs` (dict): Maps gene_id to reconstructed sequence string
  - `ancestral_major_alleles` (dict): Maps (contig, position) to forward-strand major allele

**Algorithm:**
1. Start with reference sequence from Prodigal
2. For each variable site in the gene's profile:
   - Get major allele from profile
   - Convert coordinates to gene-relative position
   - Handle strand orientation (complement for reverse strand)
   - Substitute into sequence
3. Store both the sequence and the forward-strand allele

**Coordinate handling:**
- Uses the `get_codon_from_site()` function for coordinate conversion
- Properly handles forward and reverse strand genes

### 4.3 Substitution Analysis Functions

#### `get_codon_from_site(position, gene_info, sequence)`

**Purpose:** Convert contig position to gene position and extract the containing codon.

**Input:**
- `position` (int): 0-based contig position
- `gene_info` (dict): Gene metadata (start, end, strand)
- `sequence` (list or str): Gene sequence

**Output:**
- Tuple of (codon_string, pos_in_gene) or (None, None) if invalid

**Coordinate conversion:**
- **Forward strand:** `pos_in_gene = position - (gene_start - 1)`
- **Reverse strand:** `pos_in_gene = (gene_end - 1) - position`

**Codon extraction:**
1. Validate position is within gene bounds
2. Find codon start: `(pos_in_gene // 3) × 3`
3. Extract 3-base codon from sequence
4. Validate codon is complete (length = 3)

---

## 5. Usage Guidelines

### 5.1 Required Input Files

#### Significant Sites File (from `p_value_summary.py`)

**Format:** Tab-separated values (TSV)

**Required columns:**
- `mag_id`: Metagenome-assembled genome identifier
- `contig`: Contig name
- `position`: 0-based position on contig
- `gene_id`: Gene identifier from Prodigal annotation
- `min_p_value` or `q_value`: the column chosen with `--p_value_column` (raw p-value, or FDR-corrected q-value, recommended)
- `test_type`: Statistical test of the row (e.g., "two_sample_paired_tTest"); read whenever `--test-type` is in force, which it is by default
- `group_analyzed`: The group a within-group row is about; read when `--group-analyzed` is given

Columns are picked by name, so extra columns are ignored. Several tables can be given; their significant sites are united.

**Other columns of the table (not read):**
- `timepoint_analyzed`: The row's timepoint, filled only for the between-groups CMH test on longitudinal data (one row per site and timepoint, `group_analyzed` empty)

**Example:**
```text
mag_id	contig	position	gene_id	test_type	min_p_value	q_value
MAG_001	contig_1	1020	gene_12345	two_sample_paired_tTest	0.001	0.02
MAG_001	contig_1	1021	gene_12345	two_sample_paired_tTest	0.003	0.04
MAG_001	contig_2	5500	gene_67890	two_sample_paired_tTest	0.0001	0.005
```

**Source:** Generated by [`p_value_summary.py`](../../../alleleflux/scripts/summary/p_value_summary.py) in the AlleleFlux workflow.

#### Allele-Frequency Cache

**Format:** Parquet, one file per genome and timepoint, holding every QC-passing sample of that timepoint

**Location pattern:**
```
{cache_dir}/{timepoint}/{mag_id}_{timepoint}_allele_frequency.parquet
```

**Columns read:** `contig`, `position` (0-based), `ref_base` (reference base, forward strand), `gene_id`, `total_coverage`, `A`, `C`, `G`, `T` (read counts), for the one sample named by `--ancestral_sample_id` or `--derived_sample_id`.

**Source:** Written by `alleleflux-cache-allele-freq` in the AlleleFlux workflow (see [Allele-Frequency Cache](../usage/allele_freq_cache_architecture.md)). The script does not read raw profile files.

#### Prodigal FASTA File

**Format:** FASTA with Prodigal-format headers

**Header format:**
```
>gene_id # start # end # strand # ID=...;partial=..;start_type=...;...
```

**Example:**
```text
>gene_12345 # 1000 # 1500 # 1 # ID=1_1;partial=00;start_type=ATG;rbs_motif=AGGAG;rbs_spacer=5-10bp;gc_cont=0.512
ATGAAACGTAAAGCTTAG...
>gene_67890 # 2000 # 2400 # -1 # ID=1_2;partial=00;start_type=ATG;rbs_motif=None;rbs_spacer=None;gc_cont=0.498
ATGGCATTATCCGGTAAG...
```

**Important notes:**
- Start and end are **1-based** positions
- Strand is 1 (forward) or -1 (reverse)
- Sequences are always 5' to 3' in the coding direction
- For reverse genes, the sequence is the reverse complement

**Source:** Generated by Prodigal during gene prediction step in AlleleFlux.

### 5.2 Command-Line Usage

One run of the command is **one subject**: its earlier (ancestral) sample against its later (derived) sample, for every genome with significant sites.

#### Basic Usage

```bash
alleleflux-dnds-from-timepoints \
    --significant_sites results/p_value_summary/pre_post-treatment_control/p_value_summary_two_sample_paired_pre_post-treatment_control.tsv \
    --test-type two_sample_paired_tTest \
    --p_value_column q_value \
    --p_value_threshold 0.05 \
    --ancestral_sample_id subj1_pre \
    --derived_sample_id subj1_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir results/allele_freq_cache/ \
    --prodigal_fasta annotations/genes.fna \
    --outdir results/dnds_analysis/pre_post-treatment_control/treatment/subj1 \
    --prefix subj1 \
    --cpus 4
```

#### Parameter Descriptions

**Required Parameters:**

- `--significant_sites`: One or more per-site results TSVs from p_value_summary.py (space-separated). Several tables are united: a site significant in at least one is used, once
- `--ancestral_sample_id`: Sample ID of the subject's earlier sample
- `--derived_sample_id`: Sample ID of the subject's later sample
- `--ancestral_timepoint`, `--derived_timepoint`: The two timepoint labels (they name the cache files)
- `--cache_dir`: The run's `allele_freq_cache/` directory
- `--prodigal_fasta`: Path to Prodigal gene predictions FASTA
- `--outdir`: Output directory for results

**Optional Parameters:**

- `--mag_ids`: Restrict the job to these genomes (space-separated) [default: every genome with a significant site]
- `--p_value_column`: Column for filtering ["min_p_value" or "q_value", default: "q_value"]
  - Use "q_value" for FDR-corrected significance (recommended)
  - Use "min_p_value" for raw p-values
- `--p_value_threshold`: Significance threshold [default: 0.05]
- `--test-type`: Keep only rows of this test, as written in the table's `test_type` column [default: "two_sample_paired_tTest"]
  - Options: "two_sample_unpaired_tTest", "two_sample_unpaired_MannWhitney", "two_sample_paired_tTest", "two_sample_paired_Wilcoxon" (each also with an `_abs` ending), "single_sample_tTest", "single_sample_Wilcoxon", "CMH", "LMM", "LMM_abs"
- `--group-analyzed`: Keep only rows of this group (the table's `group_analyzed` column). Used with within-group tests; a table without the column stops the command
- `--prefix`: Prefix for output filenames [default: "ancestral_dnds"]; the workflow passes the subject ID
- `--cpus`: Number of genomes worked on at the same time [default: all available CPUs]
- `--log-level`: Logging level [default: "INFO"]

#### Advanced Usage Examples

**Example 1: Analyze a single genome with a strict threshold**
```bash
alleleflux-dnds-from-timepoints \
    --significant_sites results/p_value_summary/pre_post-treatment_control/p_value_summary_two_sample_paired_pre_post-treatment_control.tsv \
    --mag_ids MAG_001 \
    --p_value_column q_value \
    --p_value_threshold 0.01 \
    --ancestral_sample_id subj1_pre \
    --derived_sample_id subj1_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir results/allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir results/dnds_strict/subj1 \
    --prefix subj1
```

**Example 2: A within-group test, one group's own sites**
```bash
alleleflux-dnds-from-timepoints \
    --significant_sites results/p_value_summary/pre_post-treatment_control/p_value_summary_single_sample_pre_post-treatment_control.tsv \
    --test-type single_sample_tTest \
    --group-analyzed treatment \
    --ancestral_sample_id subj1_pre \
    --derived_sample_id subj1_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir results/allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir results/dnds_analysis/pre_post/treatment/subj1 \
    --prefix subj1
```

**Example 3: A group shared by two comparisons (its sites are united)**
```bash
alleleflux-dnds-from-timepoints \
    --significant_sites \
        results/p_value_summary/pre_post-fat_control/p_value_summary_single_sample_pre_post-fat_control.tsv \
        results/p_value_summary/pre_post-lean_control/p_value_summary_single_sample_pre_post-lean_control.tsv \
    --test-type single_sample_tTest \
    --group-analyzed control \
    --ancestral_sample_id subj7_pre \
    --derived_sample_id subj7_post \
    --ancestral_timepoint pre \
    --derived_timepoint post \
    --cache_dir results/allele_freq_cache/ \
    --prodigal_fasta genes.fna \
    --outdir results/dnds_analysis/pre_post/control/subj7 \
    --prefix subj7 \
    --cpus 16
```

### 5.3 Output Files

The job writes one status table into `--outdir` and one sub-folder per genome. In the file names below, `{prefix}` inside a genome's folder is `{--prefix}_{mag_id}_{test type}_{p-value column}`, for example `subj1_MAG_001_single_sample_tTest_q_value`. All tables are plain TSV (not gzipped).

```text
{outdir}/
├── {--prefix}_genome_status.tsv
├── no_eligible_mags                 # empty marker; only when no genome had a significant site
└── {mag_id}/
    ├── {prefix}_ancestral_orfs.ffn
    ├── {prefix}_codon_events_ng86.tsv
    ├── {prefix}_gene_summary_ng86.tsv
    ├── {prefix}_mag_summary_ng86.tsv
    └── {prefix}_global_dnds_ng86_summary.tsv
```

A genome that was examined but has no changed codon has only the ancestral-sequence file; the four tables are written only when at least one codon changed. A genome whose sample is not in the cache has no folder.

#### Genome Status File

**Filename:** `{--prefix}_genome_status.tsv`

**Content:** One row per genome with at least one significant site for the job

**Columns:**
- `mag_id`: Genome
- `n_significant_sites`: Significant sites of the job in this genome
- `status`: `analysed` (both samples are in the genome's cache and the sites were examined) or `sample_not_in_cache` (the earlier or the later sample did not pass QC for this genome)
- `n_codon_events`: Codons whose majority base changed (0 = examined, nothing changed)

**Example:**
```text
mag_id	n_significant_sites	status	n_codon_events
MAG_001	89	sample_not_in_cache	0
MAG_002	157	analysed	0
MAG_003	256	analysed	17
```

**Use cases:**
- Tell "examined, nothing changed" apart from "could not be examined": without this table both look like a missing result

#### Codon Events File (NG86)

**Filename:** `{prefix}_codon_events_ng86.tsv`

**Content:** One row per changed codon, with NG86 path-averaged fractional counts

**Columns:**
- Position information: `mag_id`, `contig`, `contig_position` (comma-separated if k>1), `gene_id`, `gene_position` (comma-separated if k>1), `codon_start_index`, `codon_position` (0, 1 or 2; comma-separated if k>1), `strand`
- Alleles: `ancestral_allele`, `derived_allele` (comma-separated if k>1)
- Codons and amino acids: `ancestral_codon`, `derived_codon`, `ancestral_aa`, `derived_aa`, `mutation_type` (`S` when the amino acid is unchanged, `NS` otherwise)
- NG86 metrics: `k` (number of positions changed), `frac_S` (fractional synonymous count), `frac_NS` (fractional non-synonymous count), `num_valid_paths`
- Potential sites of the codon: `potential_S_codon`, `potential_NS_codon`
- Potential sites of the whole gene: `potential_S_sites_gene`, `potential_NS_sites_gene`
- Validity: `is_valid` (False when every path hits a stop codon; such codons are left out of all sums)

**Example (selected columns):**
```text
contig_position	gene_id	codon_position	ancestral_allele	derived_allele	ancestral_codon	derived_codon	ancestral_aa	derived_aa	mutation_type	k	frac_S	frac_NS	num_valid_paths	potential_S_codon	potential_NS_codon
1745	gene_12345	2	G	A	CAG	CAA	Q	Q	S	1	1.0	0.0	1	0.33	2.67
59774	gene_12399	1	G	T	TCT	TAT	S	Y	NS	1	0.0	1.0	1	1.0	2.0
11973,11975	gene_67890	0,2	G,G	T,C	GCG	TCC	A	S	NS	2	1.0	1.0	2	1.0	2.0
```

**Use cases:**
- Identify codons with multiple position changes (k>1)
- Verify NG86 path averaging calculations
- Understand fractional S/NS counts
- Map mutations to protein structure

#### Gene Summary File (NG86)

**Filename:** `{prefix}_gene_summary_ng86.tsv`

**Content:** One row per gene with a changed codon; ratios from fractional counts over the whole gene's potential sites

**Columns:**
- `mag_id`: MAG identifier
- `gene_id`: Gene identifier
- `total_frac_s`: Sum of fractional synonymous counts (`Σ frac_S`)
- `total_frac_ns`: Sum of fractional non-synonymous counts (`Σ frac_NS`)
- `num_codon_events`: Changed codons in the gene
- `potential_S_sites_gene`: Potential synonymous sites of the whole gene
- `potential_NS_sites_gene`: Potential non-synonymous sites of the whole gene
- `dN`: `total_frac_ns / potential_NS_sites_gene`
- `dS`: `total_frac_s / potential_S_sites_gene`
- `dN_dS_ratio`: Gene-level dN/dS ratio (empty when `dS` is 0)

**Example:**
```text
mag_id	gene_id	total_frac_s	total_frac_ns	num_codon_events	potential_S_sites_gene	potential_NS_sites_gene	dN	dS	dN_dS_ratio
MAG_001	gene_12345	1.0	0.0	1	348.0	975.0	0.0	0.00287	0.0
MAG_001	gene_67890	0.0	1.0	1	227.67	621.33	0.00161	0.0
```

**Note:** `total_frac_s` and `total_frac_ns` may be non-integer values due to path averaging. With one or two codon events per gene, which is common, the ratio is 0, empty or very large.

**Use cases:**
- Count, across subjects, the genes that keep changing
- Compare selection patterns across genes that have enough events

#### MAG Summary File (NG86)

**Filename:** `{prefix}_mag_summary_ng86.tsv`

**Content:** One row: the genome's **whole-gene** ratio. Observed counts are summed over all changed codons; potential sites are summed over every codon of the genes that have a changed codon

**Columns:**
- `mag_id`: MAG identifier
- `total_frac_ns`: Sum of fractional non-synonymous counts across all genes
- `total_frac_s`: Sum of fractional synonymous counts across all genes
- `num_genes`: Genes with a changed codon
- `potential_NS_sites`: Sum of potential non-synonymous sites across those genes
- `potential_S_sites`: Sum of potential synonymous sites across those genes
- `dN`: Overall non-synonymous rate
- `dS`: Overall synonymous rate
- `dN_dS_ratio`: MAG-level dN/dS ratio

**Example:**
```text
mag_id	total_frac_ns	total_frac_s	num_genes	potential_NS_sites	potential_S_sites	dN	dS	dN_dS_ratio
MAG_001	5.0	12.0	12	14346.67	4781.33	0.000349	0.00251	0.1389
```

**Use cases:**
- The per-subject, per-genome ratio that the roll-up's `dnds_mouse_genome_*.tsv` and `dnds_genome_*.tsv` report

#### Global dN/dS Summary File (NG86)

**Filename:** `{prefix}_global_dnds_ng86_summary.tsv`

**Content:** The genome's **global** ratio: the same observed counts as the MAG summary, divided by the potential sites of the changed codons only (each codon once), with the k-value distribution

**Format:**
```text
Metric	Value
Total Unique Codons Analyzed	17.0
Codons with k=1 (single change)	17.0
Codons with k=2 (two changes)	0.0
Codons with k=3 (three changes)	0.0
Invalid Codons (all paths hit stops)	0.0
Total Potential Non-Synonymous Sites (ns)	37.0
Total Potential Synonymous Sites (s)	14.0
Observed Non-Synonymous Substitutions (NS)	5.0
Observed Synonymous Substitutions (S)	12.0
pNS (NS / ns)	0.1351
pS (S / s)	0.8571
Global dN/dS (pNS/pS)	0.1577
```

**Important:**
- This example and the MAG summary example above describe the same subject and genome: 5 non-synonymous and 12 synonymous events give 0.139 over the whole genes and 0.158 over the changed codons. The two ratios differ only in the yardstick
- `pNS` and `pS` here are not proportions and can exceed 1, because the yardstick is the changed codons only
- Fractional counts reflect NG86 path averaging; each codon is counted once

**Use cases:**
- A ratio that does not depend on the length of the genes hit
- Understanding the distribution of k-values (single vs. multi-position changes)
- The roll-up's `dnds_mouse_genome_global_*.tsv` is built from this file

#### Reconstructed Ancestral Sequences File

**Filename:** `{prefix}_ancestral_orfs.ffn`

**Format:** FASTA

**Content:** The genes with significant sites, rebuilt from the earlier sample's majority bases. Record names are the gene names with an `ancestral_` prefix; the rest of the Prodigal header is kept

**Example:**
```text
>ancestral_gene_12345 # 1000 # 1500 # 1 # ID=1_1;partial=00;start_type=ATG;rbs_motif=AGGAG;rbs_spacer=5-10bp;gc_cont=0.512
ATGAAACGTAAAGCTTAGGCATTACCGGTAAGTCATAA
>ancestral_gene_67890 # 2000 # 2400 # -1 # ID=1_2;partial=00;start_type=ATG;rbs_motif=None;rbs_spacer=None;gc_cont=0.498
ATGGCATTATCCGGTAAGTTAACGGTAAG
```

**Use cases:**
- Further downstream analysis (e.g., protein modeling)
- Validation of reconstruction accuracy
- Input for other evolutionary analysis tools

#### Cell Tables (from `alleleflux-dnds-rollup`)

In the workflow a second command, `alleleflux-dnds-rollup`, gathers all subjects of a cell (a scope and a group) into four tables next to the subject folders: `dnds_mouse_genome_*.tsv`, `dnds_mouse_gene_*.tsv`, `dnds_genome_*.tsv` and `dnds_mouse_genome_global_*.tsv`. Their columns are listed in the [Output Files Reference](../reference/outputs.md#cell-tables-roll-up).

### 5.4 Interpreting Results

#### Understanding dN/dS Values

The dN/dS ratio provides insight into the selective pressures acting on protein-coding genes:

**dN/dS < 1: Purifying (Negative) Selection**
- Most non-synonymous mutations are deleterious
- Natural selection removes them from the population
- Indicates functional constraint
- Example: dN/dS = 0.2 means NS mutations occur at 20% the rate of S mutations

**dN/dS ≈ 1: Neutral Evolution**
- Non-synonymous and synonymous mutations occur at similar rates
- Mutations are neither beneficial nor harmful
- May indicate non-functional sequence regions
- Range typically 0.8 - 1.2 considered neutral

**dN/dS > 1: Positive (Adaptive) Selection**
- Non-synonymous mutations are favored
- Natural selection promotes amino acid changes
- Indicates active adaptation
- Example: dN/dS = 2.0 means NS mutations occur at twice the rate of S mutations

#### Understanding Fractional Counts (NG86)

**What are fractional counts?**

Fractional S/NS counts arise from NG86 path averaging when k > 1 (multiple positions changed in a codon):
- **k=1**: Counts are always integers (0 or 1 per position)
- **k=2**: Counts can be 0.0, 0.5, 1.0, 1.5, or 2.0 (averaging over 2 pathways)
- **k=3**: Counts can range from 0.0 to 3.0 in increments of 1/6 (averaging over 6 pathways)

**Example interpretation:**

If a codon event shows `frac_S = 1.5` and `frac_NS = 0.5`:
- This is a k=2 change (two positions)
- Pathway 1: 2 synonymous, 0 non-synonymous
- Pathway 2: 1 synonymous, 1 non-synonymous
- Average: (2+1)/2 = 1.5 S, (0+1)/2 = 0.5 NS

**Why this matters:**

- Traditional per-site methods would count each position separately, ignoring path dependency
- NG86 recognizes that the order of mutations affects their classification
- Fractional counts represent the expected classification averaged over all possible orders
- More accurate for codons where multiple positions change

**In practice:**

- Most codon events (k=1) will have integer counts
- Fractional counts indicate multi-position changes requiring careful interpretation
- Global dN/dS properly sums these fractional values
- Gene-level summaries aggregate fractional counts across codons

#### Understanding k-Values

**k = number of positions that differ between ancestral and derived codons**

**k=1 (Single-position changes):**
- Most common scenario
- Straightforward interpretation
- No path dependency
- Direct S vs NS classification

**k=2 (Two-position changes):**
- Less common but biologically relevant
- Could indicate:
  - Two independent mutations close in time
  - Compensatory mutations
  - Rapid evolution
- NG86 averages over 2! = 2 pathways
- Classification depends on mutation order

**k=3 (Three-position changes):**
- Rare but possible scenarios:
  - Very rapid evolution
  - Recombination events
  - Long time intervals between samples
  - Multiple selective sweeps
- NG86 averages over 3! = 6 pathways
- Complex path dependencies

**Biological interpretation:**

- High proportion of k>1 events may indicate:
  - Strong selective pressure (multiple compensatory changes)
  - Long time intervals between timepoints
  - Possible recombination
  - Multiple sweeps at nearby positions

- Check k-value distribution in global summary:
  ```text
  Number of codon events (k=1)	150
  Number of codon events (k=2)	12
  Number of codon events (k=3)	2
  ```

- If k>1 events are common (>20%), consider:
  - Shortening time intervals between samples
  - Checking for recombination
  - Examining spatial distribution of k>1 events

#### Statistical Significance

**Important considerations:**

1. **Sample size matters:** Low numbers of substitutions can produce unreliable ratios
   - Look for genes with at least 10-20 total substitutions for robust estimates
   - Small sample sizes can produce extreme ratios due to stochastic effects

2. **Zero denominators:** If pS = 0, dN/dS is undefined (reported as NaN)
   - This can occur by chance in small datasets
   - May indicate very strong purifying selection on synonymous sites (rare)

3. **Multiple testing:** When examining many genes, apply multiple testing correction
   - Use FDR correction for declaring genes under selection
   - Consider the biological context

#### Biological Interpretation

**Purifying selection (dN/dS < 1):**
- Expected for most genes, especially housekeeping genes
- Lower values indicate stronger constraint
- Core metabolic genes typically show dN/dS < 0.3

**Genes under positive selection (dN/dS > 1):**
- Often involved in host-pathogen interactions
- Immune system genes
- Surface proteins
- Environmental adaptation genes

**Context-dependent interpretation:**
- Consider the biological role of the gene
- Compare to neutral expectation for the organism
- Look at spatial distribution of substitutions (clustered vs. distributed)

### 5.5 Common Use Cases

The examples read the cell tables written by `alleleflux-dnds-rollup` (one set per scope and group). Keep cells separate: a different group or timepoint pair is a different table.

#### Use Case 1: Genes That Keep Changing

**Goal:** Find genes with protein-changing events in many subjects of a cell

**Approach:**
1. Read the cell's `dnds_mouse_gene_*.tsv`
2. Count, per gene, the subjects and replicates with a changed codon and sum the fractional counts
3. Investigate biological function using gene annotations

**Example R code for post-processing:**
```r
library(tidyverse)

# One cell's gene table: subject x genome x gene (names read as text)
genes <- read_tsv(
  "dnds_analysis/pre_post/treatment/dnds_mouse_gene_pre_post_treatment.tsv",
  col_types = cols(subjectID = "c", replicate = "c", mag_id = "c", gene_id = "c")
)

# Per gene: how many subjects and replicates, and the summed counts
genes %>%
  group_by(mag_id, gene_id) %>%
  summarize(n_subjects = n_distinct(subjectID),
            n_replicates = n_distinct(replicate),
            total_ns = sum(total_frac_ns),
            total_s = sum(total_frac_s),
            .groups = "drop") %>%
  arrange(desc(n_subjects)) %>%
  print(n = 20)
```

A single gene's `dN_dS_ratio` rests on very few events (often one), so counts across subjects are the safer reading.

#### Use Case 2: Comparing Genomes Within a Cell

**Goal:** Compare the per-subject ratios of different genomes in one group and timepoint pair

**Approach:**
1. Read the cell's `dnds_genome_*.tsv` (one row per genome)
2. Keep genomes where enough subjects have a defined ratio
3. Compare `median_dN_dS` across genomes

**Example:**
```r
library(tidyverse)

genomes <- read_tsv(
  "dnds_analysis/pre_post/treatment/dnds_genome_pre_post_treatment.tsv",
  col_types = cols(mag_id = "c")
)

genomes %>%
  filter(n_mice_ratio_defined >= 5) %>%   # subjects with at least one synonymous change
  select(mag_id, n_mice_examined, n_mice_with_changes,
         n_mice_ratio_defined, median_dN_dS, min_dN_dS, max_dN_dS) %>%
  arrange(median_dN_dS)
```

The median leans low: a subject with non-synonymous but no synonymous change has no ratio and drops out, while a subject with synonymous but no non-synonymous change stays in at 0. Compare `n_mice_with_changes` with `n_mice_ratio_defined`.

#### Use Case 3: Several Timepoint Pairs

**Goal:** Track selection patterns over multiple timepoints

**Approach:**
1. List each pair in the config's `timepoints_combinations` (for example T0→T1, T1→T2, T2→T3)
2. The workflow makes one cell per pair and group; read each cell's tables separately
3. Compare a genome's or gene's numbers across the pairs

**Example:**
```bash
ls dnds_analysis/
# T0_T1/  T1_T2/  T2_T3/          (within-group test: one folder per timepoint pair)

head dnds_analysis/T0_T1/treatment/dnds_genome_T0_T1_treatment.tsv
head dnds_analysis/T1_T2/treatment/dnds_genome_T1_T2_treatment.tsv
```

### 5.6 Potential Pitfalls and Limitations

#### Low Coverage Regions

**Problem:** Low sequencing coverage can lead to:
- Inaccurate allele frequency estimates
- Incorrect identification of major alleles
- False positive or false negative substitutions

**Solution:**
- Use AlleleFlux's quality filters before dN/dS analysis
- Ensure adequate coverage (typically ≥10× minimum)
- Consider coverage information when interpreting results

#### Multiple Substitutions in Same Codon

**Current behavior (NG86):** 
- Multiple positions changing in the same codon are handled as a single codon-level event
- NG86 path averaging properly accounts for all k! mutational pathways
- Fractional S/NS counts reflect averaged classifications across pathways
- Stop codon pathways are automatically excluded

**What this means:**
- If positions 0 and 1 of a codon both change, reported as one k=2 event
- Fractional counts (e.g., 1.5 NS, 0.5 S) represent pathway averaging
- No need for manual interpretation of multiple adjacent sites

**Check for such cases:**
- Look at `k` column in codon events file
- k=1: Single position changed
- k=2: Two positions changed (2 pathways averaged)
- k=3: Three positions changed (6 pathways averaged)

**Interpretation:**
- High k-values may indicate:
  - Strong selection pressure (compensatory mutations)
  - Longer time intervals
  - Rapid evolution
  - Possible recombination

**Note:** This represents a **breaking change** from the previous per-site implementation. The old version reported each position separately with integer counts; the new version reports codon-level events with fractional counts and proper NG86 path averaging.

#### Stop Codons

**Problem:** Mutations creating or removing stop codons are special cases

**Handled by the script:**
- Stop codons are represented as "*" in translations
- Changes
 to/from stop codons are classified as non-synonymous
- May indicate pseudogenization or reading frame errors

**Recommendation:**
- Review genes with stop codon mutations manually
- Consider filtering out premature stop codons if they indicate sequencing/assembly errors

#### Partial Codons at Gene Boundaries

**Problem:** Genes whose length is not a multiple of 3 have incomplete codons

**Handled by the script:**
- Partial codons are automatically skipped with a warning
- Only complete 3-base codons are analyzed
- Logged warnings indicate affected genes

**Impact:**
- Minimal effect on most analyses
- May slightly reduce potential site counts for very short genes

#### Recombination and Horizontal Gene Transfer

**Problem:** The Nei-Gojobori method assumes vertical inheritance

**Limitation:**
- Recombination can violate assumptions about independent sites
- Horizontal gene transfer creates complex evolutionary histories
- May lead to misleading dN/dS interpretations

**Recommendation:**
- Consider recombination detection tools for genes with unusual patterns
- Be cautious with genes known to undergo frequent HGT
- Interpret results in the context of known biology

#### Sample Size Considerations

**Guideline for minimum data requirements:**

- **Per gene:** At least 5-10 substitutions for reliable estimates
- **For global dN/dS:** At least 50-100 total substitutions across genes
- **Coverage:** Minimum 10× coverage recommended, 20× preferred

**Warning signs of insufficient data:**
- Extreme dN/dS values (>10 or <0.01)
- Many genes with dN/dS = NaN (due to pS = 0)
- High variance between replicate analyses

#### Time Between Samples

**Consideration:** The timespan between ancestral and derived samples affects:

- Number of substitutions observed (longer time = more substitutions)
- Multiple hits at the same site (saturation effects)
- Reliability of ancestral state reconstruction

**Recommendations:**
- Ideal timespan: Sufficient for mutations to accumulate but not so long that multiple substitutions occur at the same site
- For bacterial evolution experiments: Several hundred to thousand generations
- Very short timespans may yield too few substitutions for robust analysis
- Very long timespans may violate single-substitution assumptions

---

## 6. Integration with AlleleFlux Workflow

### Workflow Position

The dN/dS analysis runs **after** the core AlleleFlux statistical analysis:

```
AlleleFlux Workflow:
1. MAG profiling and quality control
2. Allele-frequency cache
3. Statistical significance testing
4. p_value_summary.py ← Generates the significant sites
5. dnds_from_timepoints.py ← This script, one job per subject of a cell
6. dnds_rollup.py ← One job per cell: four tables
7. Interpretation and visualization
```

### Required Upstream Steps

Before running dN/dS analysis, ensure these steps are complete:

1. **MAG Profiling:** [`profile_mags.py`](../../../alleleflux/scripts/analysis/profile_mags.py)
2. **Quality Control:** [`quality_control.py`](../../../alleleflux/scripts/preprocessing/quality_control.py)
3. **Allele-Frequency Cache:** `alleleflux-cache-allele-freq` for the two timepoints
4. **Statistical Testing:** Various test scripts (e.g., [`two_sample_paired.py`](../../../alleleflux/scripts/statistics/two_sample_paired.py))
5. **P-value Summary:** [`p_value_summary.py`](../../../alleleflux/scripts/summary/p_value_summary.py)

### Cells

The workflow splits dN/dS into **cells**: a scope plus one group. The scope follows the test chosen in `dnds.dn_ds_test_type`:

| Kind of test | Scope | Folder of a cell |
|--------------|-------|------------------|
| Within-group (`single_sample_*`, `lmm_across_time`, `cmh_across_time`) | the timepoint pair | `dnds_analysis/{earlier}_{later}/{group}/` |
| Between-group (`two_sample_*`, `lmm`, `cmh`) | the comparison | `dnds_analysis/{earlier}_{later}-{groupA}_{groupB}/{group}/` |

With a within-group test, the job is given `--group-analyzed {group}` and every results table of the timepoint pair that lists the group, so a group shared by several comparisons is analysed once at the union of its sites. A cell exists when at least one genome is eligible for the test in that group and at least one subject of the group is sampled at both timepoints.

### The Two Rules

Both rules live in `rules/dnds_analysis.smk`.

**`dnds_from_timepoints`** (one job per subject of a cell) runs:

```bash
alleleflux-dnds-from-timepoints \
    --significant_sites {the cell's results table(s)} \
    --p_value_column {dnds.p_value_column} \
    --p_value_threshold {statistics.p_value_threshold} \
    --test-type {the test's word in the results table} \
    [--group-analyzed {group}] \
    --ancestral_sample_id {subject's earlier sample} \
    --derived_sample_id {subject's later sample} \
    --cache_dir {run}/allele_freq_cache \
    --ancestral_timepoint {earlier} \
    --derived_timepoint {later} \
    --prodigal_fasta {input.prodigal_path} \
    --outdir {run}/dnds_analysis/{scope}/{group}/{subject} \
    --prefix {subject} \
    --cpus {threads}
```

**`dnds_rollup`** (one job per cell, after all of its subjects) runs `alleleflux-dnds-rollup` on the cell's folder and writes the four cell tables. When `analysis.use_strain_turnover` is on, the strain-turnover tables are an input of this rule, so they are made first, and each per-subject row gets the subject's strain-background word.

Resources for both rules can be set under `resources_override` in the config (`dnds_from_timepoints`, `dnds_rollup`).

---

## 7. Performance and Optimization

### Computational Complexity

**Time complexity:**
- Pre-computation of codon cache: O(1) - done once at startup
- Per-gene potential sites: O(L) where L = gene length
- Substitution analysis: O(S) where S = number of significant sites
- Reading the two samples: grows with the size of the genome's cache files, which hold every sample of a timepoint

**Memory usage:**
- The whole Prodigal gene file, loaded once per job
- Per genome being worked on: the subject's two samples and the reconstructed sequences of the genes with significant sites

### Parallelization Strategy

The workflow runs **one job per subject**. Inside a job, the script uses **multiprocessing at the genome level:**

```python
# Each genome is processed independently; the gene file and the site lists
# are handed to each worker once, when it starts
with mp.Pool(processes=num_cpus, initializer=_init_worker, initargs=(...)) as pool:
    statuses = list(pool.imap_unordered(_process_mag_in_worker, mag_ids))
```

**Recommendations:**
- `--cpus` above the number of genomes with significant sites brings nothing (the script caps it there)
- Each worker holds one genome's data, so memory grows with `--cpus`

### Optimization Tips

1. **Pre-filter significant sites:** More stringent thresholds reduce the number of genomes and genes to work on
2. **Restrict genomes:** `--mag_ids` limits a hand-run job to the genomes of interest
3. **Monitor memory:** Large gene files and large cache files need more RAM per job

---

## 8. Troubleshooting

### Common Errors and Solutions

#### Error: "Column(s) [...] not found in the results table"

**Cause:** A results table from p_value_summary.py lacks a column the job needs

**Solution:**
- Verify the table contains: `mag_id`, `contig`, `position`, `gene_id`, your chosen p-value column, `test_type`, and `group_analyzed` when `--group-analyzed` is given
- Check that p_value_summary.py ran successfully
- Ensure you're specifying the correct `--p_value_column`

#### Output: only a status table and a `no_eligible_mags` marker

**Cause:** No genome has a significant site for this job (test, group and threshold)

**Solution:**
- This is a valid result, not an error
- Check `--test-type` and `--group-analyzed` against the words used in the table's `test_type` and `group_analyzed` columns

#### Status: `sample_not_in_cache`

**Cause:** The earlier or the later sample has no rows in the genome's allele-frequency cache: it did not pass QC for that genome

**Solution:**
- Nothing to fix; the genome cannot be examined for this subject
- Check that sample IDs and timepoint labels match the sample sheet exactly (case-sensitive) if every genome shows this status

#### Status: `analysed` with 0 codon events

**Cause:** The sites were examined and the subject's majority base did not change at any of them

**Solution:**
- This is a valid result: sites significant for a group as a whole do not flip the majority in every subject

#### Warning: "Reference base mismatch"

**Cause:** The reference base stored in the allele-frequency cache differs from the base in the Prodigal gene sequence at that position

**Possible reasons:**
- Different reference assemblies used
- Strand orientation issues
- Data processing errors

**Solution:**
- The script goes on and uses the cache's reference base as the tie-breaker
- If frequent, verify that the cache and the Prodigal annotations come from the same assembly
- Check for strand annotation errors

#### Output: Many genes with an empty dN/dS

**Cause:** No synonymous substitutions observed (dS = 0)

**Solutions:**
- This is expected for genes with very few substitutions (one codon event per gene is common)
- Read counts across subjects (the roll-up's `dnds_mouse_gene_*.tsv`) rather than single ratios
- Focus interpretation on genes and genomes with sufficient substitutions

#### Performance: Script runs slowly

**Solutions:**
- Most of the time goes into reading the subject's two samples out of each genome's cache files, which hold every sample of a timepoint
- Increase `--cpus` (genomes are worked on side by side, up to the number of genomes with significant sites)
- Reduce the number of genomes with significant sites using stricter thresholds, or `--mag_ids`
- Ensure adequate RAM is available (avoid swapping)

### Validation Steps

**To verify correct execution:**

1. **Check log output:**
   - Number of sites loaded and filtered
   - Number of genes reconstructed
   - Number of substitutions identified

2. **Inspect output files:**
   - All expected files are created
   - Files contain data (not empty)
   - Gene and MAG summaries have reasonable values

3. **Sanity checks:**
   - Per codon event: `frac_S + frac_NS = k`, and `potential_S_codon + potential_NS_codon = 3`
   - The MAG summary's `total_frac_s` and `total_frac_ns` equal the global summary's observed counts
   - Per gene: `potential_S_sites_gene + potential_NS_sites_gene` = gene length in bases
   - dN/dS values are within reasonable range (0.01 - 10)

4. **Spot check specific genes:**
   - Manually verify a few substitutions
   - Check codon translations
   - Confirm S vs NS classifications

---

## 9. References and Further Reading

### Primary References

1. **Nei, M., & Gojobori, T. (1986).** Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*, 3(5), 418-426.
   - Original description of the method implemented in this script

2. **Yang, Z., & Nielsen, R. (2000).** Estimating synonymous and nonsynonymous substitution rates under realistic evolutionary models. *Molecular Biology and Evolution*, 17(1), 32-43.
   - Improvements and extensions to dN/dS methods

3. **Kryazhimskiy, S., & Plotkin, J. B. (2008).** The population genetics of dN/dS. *PLoS Genetics*, 4(12), e1000304.
   - Interpretation of dN/dS in population genetics contexts

### Related Tools

- **PAML (Phylogenetic Analysis by Maximum Likelihood):** More sophisticated dN/dS analysis with phylogenetic models
- **HyPhy:** Flexible framework for evolutionary analysis
- **KaKs_Calculator:** Alternative implementation of various dN/dS methods

### AlleleFlux Documentation

- [Getting Started](../getting_started/overview.md)
- [Input Preparation](../usage/input_preparation.md)
- [Interpreting Results](../usage/interpreting_results.md)

---

## 10. Example Analysis Workflow

### Complete Step-by-Step Example

Here's a complete workflow from the config to dN/dS results:

```bash
# Step 1: Switch dN/dS on in the config and choose the test
#   analysis:
#     use_dnds: true
#   dnds:
#     p_value_column: "q_value"
#     dn_ds_test_type: "single_sample_tTest"   # within-group: one cell per timepoint pair and group

# Step 2: Run the AlleleFlux workflow (profiling, QC, cache, statistics,
#         p-value summary, dN/dS per subject, roll-up per cell)
alleleflux run --config config.yml

# The run's output folder: the config's output.root_dir plus "longitudinal"
OUT=results/longitudinal

# Step 3: Examine one cell
ls $OUT/dnds_analysis/pre_post/treatment/
column -t -s $'\t' $OUT/dnds_analysis/pre_post/treatment/dnds_genome_pre_post_treatment.tsv

# Step 4: Examine one subject
cat $OUT/dnds_analysis/pre_post/treatment/subj1/subj1_genome_status.tsv
ls -lh $OUT/dnds_analysis/pre_post/treatment/subj1/MAG_001/

# Step 5: Summarize the cell (example R script)
Rscript analyze_dnds_results.R $OUT/dnds_analysis/pre_post/treatment/
```

### Example R Script for Post-Processing

```r
#!/usr/bin/env Rscript
library(tidyverse)

# One cell's folder, e.g. results/longitudinal/dnds_analysis/pre_post/treatment/
cell_dir <- commandArgs(trailingOnly = TRUE)[1]

# Per-subject, per-genome rows (whole-gene ratio); names read as text.
# The folder also holds dnds_mouse_genome_global_*.tsv: leave that one out.
tables <- list.files(cell_dir, pattern = "^dnds_mouse_genome_", full.names = TRUE)
whole_gene_table <- tables[!grepl("^dnds_mouse_genome_global_", basename(tables))]
subject_genome <- read_tsv(
  whole_gene_table,
  col_types = cols(subjectID = "c", replicate = "c", mag_id = "c")
)

# How many subject-genome pairs were examined, and with what result
cat("=== Status ===\n")
subject_genome %>% count(status) %>% print()

# Summary of the per-subject ratios, per genome
cat("\n=== Per-genome summary ===\n")
subject_genome %>%
  filter(status == "analysed") %>%
  group_by(mag_id) %>%
  summarize(
    n_subjects = n(),
    n_with_changes = sum(n_codon_events > 0),
    n_ratio_defined = sum(!is.na(dN_dS_ratio)),
    median_dnds = median(dN_dS_ratio, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = 50)

# Distribution plot of the per-subject ratios
subject_genome %>%
  filter(!is.na(dN_dS_ratio), dN_dS_ratio > 0) %>%
  ggplot(aes(x = dN_dS_ratio)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  scale_x_log10() +
  labs(title = "Per-subject dN/dS ratios of one cell",
       x = "dN/dS (log scale)",
       y = "Subject-genome pairs") +
  theme_minimal()

ggsave("dnds_distribution.pdf", width = 8, height = 6)
```

---

## Summary

The [`dnds_from_timepoints.py`](../../../alleleflux/scripts/evolution/dnds_from_timepoints.py) script provides a robust implementation of the Nei-Gojobori method for calculating dN/dS ratios from AlleleFlux results. Key features include:

- **Ancestral reconstruction** from one subject's earlier sample (majority base per position)
- **Proper handling of coordinate systems** and strand orientations
- **Anti-double-counting mechanisms** for global dN/dS calculation
- **Comprehensive output** at multiple levels (codon, gene, MAG, global), plus a per-genome status table
- **Parallel processing** of the genomes of a job; one job per subject in the workflow

The script enables researchers to:
- Identify genes under positive selection
- Detect purifying selection on essential genes  
- Compare evolutionary patterns across lineages
- Quantify selection pressures in microbial populations

For questions or issues, please refer to the AlleleFlux repository or contact the development team.