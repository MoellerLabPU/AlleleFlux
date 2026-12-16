# Visualization Guide

This page shows how to plot allele frequencies over time at the significant sites of one MAG (metagenome-assembled genome). You run four commands after a finished AlleleFlux run: prepare the metadata, find the end-point allele at each site, track that allele in every sample, and draw the plots. The score heatmaps and the run report are drawn by the workflow itself; see [Score Figures and Run Report](figures_and_report.md).

:::{note}
The visualization workflow requires completing the main AlleleFlux pipeline first to generate significant sites. Alternatively, you can use the provided example data to learn the workflow.
:::

## The four steps at a glance

```text
1. Prepare Metadata      →  Standardize sample metadata column names
2. Terminal Nucleotide   →  Identify terminal (endpoint) alleles at significant sites
3. Track Alleles         →  Build frequency tables for anchor alleles across samples
4. Plot Trajectories     →  Generate line plots, box plots, and violin plots
```

Each step writes the files the next step reads. Steps 2 and 3 read the per-site allele counts from the run's allele-frequency cache (`{root_dir}/{data_type}/allele_freq_cache/`), the same filtered counts the statistics used.

## Make the plots: a complete example

Using the provided example data:

```bash
# Navigate to example data directory
cd docs/source/examples/example_data_longitudinal

# Run the pipeline once; it writes the allele-frequency cache to output/longitudinal/allele_freq_cache/
alleleflux run --config config_generated_longitudinal.yml

# Step 1: Prepare metadata (already done - metadata provided)
# alleleflux-prepare-metadata ...

# Step 2: Terminal nucleotide analysis
alleleflux-terminal-nucleotide \
    --significant_sites significant_sites/significant_sites.tsv \
    --cache_dir output/longitudinal/allele_freq_cache/ \
    --metadata metadata/sample_metadata.tsv \
    --group treatment \
    --timepoint post \
    --output results/terminal/ \
    --p_value_column q_value \
    --p_value_threshold 0.05

# Step 3: Track alleles
alleleflux-track-alleles \
    --mag-id MAG_001 \
    --anchor-file results/terminal/MAG_001/MAG_001_terminal_nucleotides.tsv \
    --cache-dir output/longitudinal/allele_freq_cache/ \
    --metadata metadata/sample_metadata.tsv \
    --output-dir results/tracking/

# Step 4: Generate plots
alleleflux-plot-trajectories \
    --input_file results/tracking/MAG_001_frequency_table.long.tsv \
    --n_sites_line 10 \
    --plot_types line box \
    --x_order pre post \
    --output_dir plots/MAG_001 \
    --output_format png
```

The plots land in `plots/MAG_001/`. Each step is explained below.

---

## Step 1: Prepare the metadata

**Command:** `alleleflux-prepare-metadata`

This step gives your metadata standard column names, in one file for the plotting steps. To combine several metadata tables into one, run it once per table with the same `--metadata-out`.

```bash
alleleflux-prepare-metadata \
    --metadata-in original_metadata.tsv \
    --metadata-out visualization_metadata.tsv \
    --sample-col sample_id \
    --group-col group \
    --time-col timepoint
```

**What it reads:** your original metadata file (TSV):

| Column | Required | Description |
|--------|----------|-------------|
| `sample_id` | Yes | Unique sample identifier |
| `group` | Yes | Experimental group (e.g., "treatment", "control") |
| `time` | Yes | Timepoint identifier (e.g., "pre", "post", "day1") |
| `subjectID` | Yes | Biological replicate/subject ID for pairing samples |
| `day` | No | Numeric day for continuous time axis |
| `replicate` | No | Replicate identifier within group |

**Options:**

| Argument | Default | Description |
|----------|---------|-------------|
| `--metadata-in` | Required | Input metadata file |
| `--metadata-out` | Required | Output standardized metadata (appends if exists) |
| `--sample-col` | `sample_id` | Column name for sample IDs in input |
| `--group-col` | `group` | Column name for experimental groups |
| `--time-col` | `time` | Column name for timepoints |
| `--subject-col` | `subjectID` | Column name for subject IDs |
| `--day-col` | `day` | Column name for the numeric day (optional column) |
| `--replicate-col` | `replicate` | Column name for replicates (optional column) |

**What it writes:** the standardized metadata (`visualization_metadata.tsv`), with the columns `sample_id`, `group`, `time`, `subjectID`, plus `day` and `replicate` when the input has them.

```text
sample_id    group       time    subjectID
sample1      treatment   pre     subj1
sample2      treatment   post    subj1
sample3      control     pre     subj2
sample4      control     post    subj2
```

---

## Step 2: Find the end-point allele at each site

**Command:** `alleleflux-terminal-nucleotide`

This step finds the "terminal" (end-point) nucleotide at each significant site. It uses two methods:

1. **Mean Frequency Method**: Calculates mean allele frequencies and selects the most frequent allele
2. **Majority Vote Method**: Each sample votes for its dominant allele; the most-voted allele wins

```bash
alleleflux-terminal-nucleotide \
    --significant_sites p_value_summary.tsv \
    --cache_dir output/longitudinal/allele_freq_cache/ \
    --metadata visualization_metadata.tsv \
    --group treatment \
    --timepoint post \
    --output results/terminal/ \
    --p_value_column q_value \
    --p_value_threshold 0.05 \
    --cpus 16
```

**What it reads:** a table of significant sites (TSV):

| Column | Required | Description |
|--------|----------|-------------|
| `mag_id` | Yes | MAG identifier |
| `contig` | Yes | Contig identifier |
| `position` | Yes | 0-based genomic position |
| `gene_id` | Yes | Gene identifier |
| `min_p_value` | Yes* | Minimum p-value (used for filtering) |
| `q_value` | Yes* | FDR-adjusted p-value (used for filtering) |

\* At least one of `min_p_value` or `q_value` is required, depending on the `--p_value_column` setting.

Example `significant_sites.tsv`:

```text
mag_id      contig                  position    gene_id                     test_type               min_p_value    q_value
MAG_001     MAG_001.fa_contig1      120         MAG_001.fa_contig1_gene1    two_sample_paired_tTest 1.5e-06        2.3e-05
MAG_001     MAG_001.fa_contig1      145         MAG_001.fa_contig1_gene1    two_sample_paired_tTest 3.2e-05        1.8e-04
```

**Options:**

| Argument | Default | Description |
|----------|---------|-------------|
| `--significant_sites` | Required | Path to significant sites table |
| `--cache_dir` | Required | The run's `allele_freq_cache/` directory |
| `--metadata` | Required | Standardized metadata file from Step 1 |
| `--group` | Required | Target group for terminal nucleotide calculation |
| `--timepoint` | Required | Target timepoint (typically endpoint) |
| `--output` | Required | Output directory |
| `--p_value_column` | `q_value` | Column for filtering: `min_p_value` or `q_value` |
| `--p_value_threshold` | 0.05 | Maximum p-value to include site |

**What it writes:**

**Per-MAG terminal nucleotides** (`{output}/{mag_id}/{mag_id}_terminal_nucleotides.tsv`):

| Column | Description |
|--------|-------------|
| `contig` | Contig identifier |
| `position` | Genomic position |
| `gene_id` | Gene identifier |
| `terminal_nucleotide_mean_freq` | Terminal allele (mean frequency method) |
| `terminal_nucleotide_majority_vote` | Terminal allele (majority vote method) |
| `min_p_value`, `q_value` | Original significance values |

**Full frequency data** (`{mag_id}_nucleotide_frequencies.tsv.gz`): complete allele frequencies for all samples at each site.

**Summary file** (`terminal_nucleotide_analysis_summary.tsv`): results of all MAGs together.

---

## Step 3: Track the allele in every sample

**Command:** `alleleflux-track-alleles`

This step builds tables that follow the "anchor" allele (the terminal nucleotide from Step 2) across all samples and timepoints. The tables are ready for plotting.

```bash
alleleflux-track-alleles \
    --mag-id MAG_001 \
    --anchor-file results/terminal/MAG_001/MAG_001_terminal_nucleotides.tsv \
    --cache-dir output/longitudinal/allele_freq_cache/ \
    --metadata visualization_metadata.tsv \
    --output-dir results/tracking/ \
    --anchor-column terminal_nucleotide_mean_freq \
    --min-cov-per-site 5 \
    --cpus 16
```

**What it reads:**

- **Anchor file**: the output of Step 2 (terminal nucleotides)
- **Metadata**: the standardized metadata from Step 1 (`sample_id`, `group`, `time`, `subjectID`; optional `day`, `replicate`)
- **Cache**: the run's `allele_freq_cache/` directory

**Options:**

| Argument | Default | Description |
|----------|---------|-------------|
| `--mag-id` | Required | MAG identifier to process |
| `--anchor-file` | Required | Terminal nucleotides file from Step 2 |
| `--cache-dir` | Required | The run's `allele_freq_cache/` directory |
| `--metadata` | Required | Standardized metadata from Step 1 |
| `--output-dir` | Required | Output directory |
| `--anchor-column` | `terminal_nucleotide_mean_freq` | Which anchor method to use |
| `--min-cov-per-site` | 0 | Minimum coverage required (sites below excluded) |

**What it writes:**

**Wide-format frequency table** (`{mag_id}_frequency_table.tsv`): sites as rows, samples as columns.

```text
contig    position    gene_id    anchor_allele    sample1_pre    sample1_post    sample2_pre    sample2_post
contig1   120         gene1      A                0.92           0.45            0.88           0.42
contig1   145         gene1      G                0.85           0.72            0.91           0.68
```

**Long-format frequency table** (`{mag_id}_frequency_table.long.tsv`): one row per site and sample, the tidy format for R/ggplot2.

```text
contig    position    gene_id    anchor_allele    sample_id    frequency    group       time    subjectID
contig1   120         gene1      A                sample1      0.92         treatment   pre     subj1
contig1   120         gene1      A                sample1      0.45         treatment   post    subj1
contig1   120         gene1      A                sample2      0.88         control     pre     subj2
```

---

## Step 4: Plot the trajectories

**Command:** `alleleflux-plot-trajectories`

This step draws how allele frequencies change. Three plot types are available:

- **Line Plots**: Track individual site trajectories over time
- **Box Plots**: Show distribution of frequencies at each timepoint
- **Violin Plots**: Show frequency distributions with density

```bash
alleleflux-plot-trajectories \
    --input_file results/tracking/MAG_001_frequency_table.long.tsv \
    --value_col q_value \
    --n_sites_line 20 \
    --n_sites_dist all \
    --x_col time \
    --x_order pre post \
    --plot_types line box violin \
    --per_site \
    --n_sites_per_site 10 \
    --output_dir plots/MAG_001 \
    --output_format pdf \
    --group_by_replicate
```

**What it reads:** the long-format frequency table from Step 3, with these columns:

| Column | Description |
|--------|-------------|
| `contig`, `position`, `anchor_allele` | Site identification |
| `frequency` | Allele frequency value (0-1) |
| `group` | Experimental group |
| `subjectID` | Subject/replicate identifier |
| `time` or `day` | Temporal information for x-axis |

**Options:**

| Argument | Default | Description |
|----------|---------|-------------|
| `--input_file` | Required | Long-format frequency table from Step 3 |
| `--value_col` | `min_p_value` | Column for ranking sites: `min_p_value`, `q_value` |
| `--n_sites_line` | 10 | Number of top sites for line plots (or "all") |
| `--n_sites_dist` | all | Number of sites for box/violin plots |
| `--x_col` | `time` | X-axis column: `time` or `day` |
| `--x_order` | None | Custom x-axis order (space-separated) |
| `--plot_types` | `line` | Plot types: `line`, `box`, `violin` |
| `--per_site` | False | Generate individual plots per site |
| `--n_sites_per_site` | None | Number of sites for per-site plots |
| `--output_dir` | `./plots` | Output directory |
| `--output_format` | `png` | Format: `png`, `pdf`, `svg` |
| `--group_by_replicate` | False | Aggregate trajectories by replicate |

Grouping days into bins and line styling: see [More plotting options](#more-plotting-options).

**What it writes:**

Combined plots:

- `{mag_id}_line_plot.{format}` - Line trajectories for top N sites
- `{mag_id}_box_plot.{format}` - Box plots across timepoints
- `{mag_id}_violin_plot.{format}` - Violin plots with density

Per-site plots (with `--per_site`):

- `per_site/{contig}_{position}_{gene}_line.{format}`
- `per_site/{contig}_{position}_{gene}_by_replicate.{format}`

---

## What the plots show

**Line Plot** (`MAG_001_line_plot.png`):

Allele frequency over time at the top significant sites. Each line is one site. The x-axis shows the timepoints and the y-axis the anchor allele frequency (0-1). Different colors may represent different genes or groups.

:::{note}
**To generate example plots:**

Run the complete workflow above with the example data, then find plots in the `plots/` directory. For publication-quality figures, use `--output_format pdf` or `--output_format svg`.
:::

**Box Plot** (`MAG_001_box_plot.png`):

The spread of allele frequencies at each timepoint, over all significant sites. Useful for seeing the overall shift in allele frequency.

**Violin Plot** (`MAG_001_violin_plot.png`):

Like the box plot, but shows the full shape of the distribution. Helpful for spotting two peaks (bimodal patterns) or skewed distributions.

---

## Troubleshooting

**No sites pass the p-value threshold:**

- Lower `--p_value_threshold` (e.g., 0.1)
- Check if `--p_value_column` matches your data (`q_value` vs `min_p_value`)

**Empty frequency tables:**

- Ensure `--cache_dir` / `--cache-dir` points at the run's `allele_freq_cache/` directory (it holds one folder per timepoint)
- Verify the `sample_id` values in `--metadata` match the samples of the run
- Check `--min-cov-per-site` isn't too stringent

**Missing timepoints in plots:**

- Verify `--x_order` matches values in your `time` column exactly
- Check metadata has samples at all specified timepoints

**Memory errors with large datasets:**

- Process one MAG at a time
- Reduce `--cpus` to limit parallel processing

---

## See Also

- [CLI Reference](../reference/cli_reference.md) - Complete CLI documentation
- [Output Files Reference](../reference/outputs.md) - Output file specifications
- [Tutorial](../examples/tutorial.md) - Full workflow tutorial

## Details

### More plotting options

These flags go on the `alleleflux-plot-trajectories` command of Step 4.

**Day Binning** (for continuous time data):

```bash
--x_col day --bin_width_days 7 --min_samples_per_bin 3
```

**Custom Styling:**

```bash
--line_alpha 0.6 --output_format svg
```

### Make the images for this documentation

To generate the example plots shown in this documentation:

1. Run the example workflow above
2. Screenshots will be in `plots/MAG_001/`

For generating documentation images:

```bash
# Generate high-resolution PNG for documentation
alleleflux-plot-trajectories \
    --input_file results/tracking/MAG_001_frequency_table.long.tsv \
    --plot_types line box violin \
    --x_order pre post \
    --output_dir docs/source/_static/images/visualization_examples \
    --output_format png
```
