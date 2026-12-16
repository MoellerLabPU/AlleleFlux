# AlleleFlux Documentation

```{image} https://readthedocs.org/projects/alleleflux/badge/?version=latest
:alt: Documentation Status
:target: https://alleleflux.readthedocs.io/en/latest/?badge=latest
```
```{image} https://deepwiki.com/badge.svg
:alt: Ask DeepWiki
:target: https://deepwiki.com/MoellerLabPU/AlleleFlux
```

:::{admonition} 💬 Ask questions with AI
:class: tip

Prefer chatting over browsing? Ask any question about AlleleFlux — installation, configuration, pipeline internals, or interpreting results — on **[DeepWiki](https://deepwiki.com/MoellerLabPU/AlleleFlux)**. It indexes this repository and the documentation, and cites sources.

Using another assistant? This whole documentation is also published as one plain-text file, **[llms-full.txt](https://alleleflux.readthedocs.io/en/latest/llms-full.txt)** (with a short page index, [llms.txt](https://alleleflux.readthedocs.io/en/latest/llms.txt)). Give the link to the assistant of your choice and ask your question. From an editor or coding assistant that supports MCP connectors, DeepWiki's free connector (`https://mcp.deepwiki.com/mcp`) answers questions about this repository directly.
:::

## Find what you need

| I want to ... | Go to |
|---|---|
| Install AlleleFlux | [Installation](getting_started/installation.md) |
| Run it on my data for the first time | [Quickstart](getting_started/quickstart.md) |
| Try it on the bundled example data | [Tutorial](examples/tutorial.md) |
| Prepare my input files | [Input Preparation](usage/input_preparation.md) |
| Run on my computer or on a SLURM cluster | [Running the Workflow](usage/running_workflow.md) |
| Understand the result tables | [Interpreting Results](usage/interpreting_results.md) |
| Look up a config option | [Configuration Reference](reference/configuration.md) |
| Look up a command or one of its flags | [CLI Reference](reference/cli_reference.md) |
| Look up an output file or one of its columns | [Output Files Reference](reference/outputs.md) |
| Fix something that went wrong | [FAQ & Troubleshooting](reference/faq.md) |
| Know how it works inside | the pages under **Under the Hood** in the sidebar |

## Overview

Microbial communities are continually exposed to dynamic environmental conditions, which can drive rapid genetic adaptations. Monitoring changes in allele frequencies can provide critical insights into the selective pressures and evolutionary mechanisms shaping microbial communities, but quantifying and comparing allele-frequency shifts in the microbiota has remained challenging due to a lack of bioinformatics tools designed for longitudinal shotgun (meta)genomic datasets.

To address this, we developed **AlleleFlux**, a bioinformatic tool that analyzes site-specific allele frequency fluctuations and dN/dS ratios in microbial genomes across multiple timepoints and groups. AlleleFlux tests for deterministic allele frequency changes using three key statistics:

1. A **parallelism score** that tests for parallel changes in allele frequencies over time across replicates within groups.
2. A **divergence score** that quantifies the degree of allele-frequency divergence between groups.
3. A **dN/dS ratio** that calculates the ratio of non-synonymous to synonymous substitutions, providing insights into selective pressures acting on genes.

These scores enable direct comparisons of evolutionary dynamics across different taxa, genomes, and even genes. By comparing scores across the genome, AlleleFlux can identify genes exhibiting exceptionally high parallelism or divergence, indicative of strong selection. Hence, AlleleFlux provides a robust framework for understanding the genomics of adaptation in microbes and the selective forces shaping their genetic diversity.

```{toctree}
:caption: Getting Started
:maxdepth: 1

getting_started/overview.md
getting_started/installation.md
getting_started/quickstart.md
```

```{toctree}
:caption: User Guide
:maxdepth: 1

usage/input_preparation.md
usage/running_workflow.md
usage/interpreting_results.md
usage/figures_and_report.md
usage/visualization_guide.md
```

```{toctree}
:caption: Optional Analyses
:maxdepth: 1

usage/dnds_analysis.md
usage/strain_turnover_analysis.md
usage/gene_de_novo_analysis.md
usage/artifact_reuse_and_null_runs.md
```

```{toctree}
:caption: Examples
:maxdepth: 1

examples/tutorial.md
examples/use_cases.md
```

```{toctree}
:caption: Reference
:maxdepth: 1

reference/cli_reference.md
reference/configuration.md
reference/inputs.md
reference/outputs.md
reference/statistical_tests.md
reference/faq.md
reference/changelog.md
```

```{toctree}
:caption: Under the Hood
:maxdepth: 1

usage/allele_freq_cache_architecture.md
scripts/dnds_from_timepoints.md
usage/regional_contrast_analysis.md
```

# Indices and tables

- {ref}`genindex`
- {ref}`modindex`
- {ref}`search`
