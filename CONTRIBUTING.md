# Contributing to AlleleFlux

Thank you for your interest in contributing to AlleleFlux! This document provides guidelines for contributing to the project.

## Getting Started

### Development Environment Setup

1. **Clone the repository:**
   ```bash
   git clone https://github.com/MoellerLabPU/AlleleFlux.git
   cd AlleleFlux
   ```

2. **Create a conda environment:**
   ```bash
   conda env create -f environment.yml    # or: mamba env create -f environment.yml
   conda activate alleleflux
   ```

3. **Install in development mode, with the test tools:**
   ```bash
   pip install -e ".[test]"
   ```

4. **Verify installation:**
   ```bash
   alleleflux --help
   ```

## Project Structure

```
AlleleFlux/
├── alleleflux/
│   ├── __init__.py
│   ├── cli.py                  # Main CLI (alleleflux command)
│   ├── workflow.py             # Snakemake orchestration
│   ├── scripts/
│   │   ├── analysis/           # Core analysis tools
│   │   ├── preprocessing/      # Data preparation
│   │   ├── statistics/         # Statistical tests
│   │   ├── evolution/          # dN/dS analysis
│   │   ├── accessory/          # Helper tools
│   │   ├── visualization/      # Plotting tools
│   │   └── utilities/          # Shared functions
│   └── smk_workflow/           # Snakemake workflow
│       ├── alleleflux_pipeline/
│       │   ├── Snakefile
│       │   ├── rules/          # Rule definitions
│       │   └── shared/         # Common functions
│       ├── config.template.yml
│       └── slurm_profile/
├── docs/                       # Sphinx documentation
├── tests/                      # Test suite
├── pyproject.toml
├── environment.yml
└── CHANGELOG.md
```

## Contributing Guidelines

### Code Style

- Follow PEP 8 style guidelines
- Use type hints for function parameters and return values
- Add docstrings to all public functions and classes
- Use `logging` instead of `print()` for output — see [Code Style](#code-style-guide) below for details

### CLI Script Template

All CLI scripts should follow this structure:

```python
#!/usr/bin/env python3
"""Brief description of the script."""

import argparse
import logging
import multiprocessing
from pathlib import Path

from alleleflux.scripts.utilities.logging_config import setup_logging

logger = logging.getLogger(__name__)


def main():
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Script description",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    # Add arguments...
    args = parser.parse_args()
    
    # Implementation...


if __name__ == "__main__":
    main()
```

**Running jobs in parallel.** Use the shared pool, `WorkerPool`
(`alleleflux/scripts/utilities/worker_pool.py`), never `multiprocessing.Pool`:
it stops the step with an error when a worker is killed (for example for
memory) instead of waiting forever, and it starts workers the same way on
every Python version. A test fails if a script creates its own pool.

```python
from alleleflux.scripts.utilities.worker_pool import WorkerPool

with WorkerPool(processes=args.cpus) as pool:      # create it before any progress bar
    for result in pool.imap_unordered(process_one, items):
        ...
```

### Adding a New CLI Command

1. Create your script in the appropriate subdirectory under `alleleflux/scripts/`
2. Add the entry point to `pyproject.toml`:
   ```toml
   [project.scripts]
   alleleflux-your-command = "alleleflux.scripts.category.your_script:main"
   ```
3. Reinstall: `pip install -e .`
4. Add one line for it to `ALLELEFLUX_TOOLS` in `alleleflux/cli.py` (what `alleleflux tools` prints) and to the test commands in `conda-recipe/meta.yaml`
5. Add a section for it in `docs/source/reference/cli_reference.md`

`tests/docs/test_docs_match_cli.py` checks steps 4 and 5: it fails when an
installed tool is missing from `alleleflux tools`, and when the docs show a
command or a flag that does not exist.

## Code Style Guide

### Logging

Always use the `logging` module — never use `print()` for status output. Call `setup_logging()` exactly once in each script's `main()` function:

```python
from alleleflux.scripts.utilities.logging_config import setup_logging

setup_logging()  # Call ONCE in main()
logger = logging.getLogger(__name__)
```

Do not reconfigure logging after `setup_logging()` — it handles all setup centrally. The configured format is:

```
[%(asctime)s %(levelname)s] %(name)s: %(message)s
```

### File Paths

Use `pathlib.Path` for all file operations instead of string concatenation or `os.path.join()`:

```python
from pathlib import Path

output_dir = Path(args.output_dir)
output_file = output_dir / f"{mag_id}_results.tsv"

if not output_file.exists():
    logger.warning(f"File not found: {output_file}")
```

### Argument Parsing

Use `argparse` with `ArgumentDefaultsHelpFormatter` so that default values are automatically shown in `--help` output:

```python
parser = argparse.ArgumentParser(
    description="Script description",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter
)
```

### Memory Optimization

Use categorical dtypes for grouping columns and explicit dtypes when reading data:

```python
# Categorical dtypes for low-cardinality columns
df["group"] = df["group"].astype("category")
df["time"] = df["time"].astype("category")

# Explicit dtype specifications when reading
dtype = {
    "contig": str,
    "position": int,
    "total_coverage": float,
    **{nuc: "int32" for nuc in ["A", "C", "G", "T"]}
}
df = pd.read_csv(file, sep="\t", dtype=dtype)
```

## Testing

### Test Directory Structure

`tests/` mirrors `alleleflux/scripts/`: the tests for
`alleleflux/scripts/statistics/LMM.py` are in `tests/statistics/test_LMM.py`.
Three folders are different:

| Folder | What it checks |
|---|---|
| `tests/regression/` | Runs the bundled example data through the whole pipeline; compares every output with a stored copy (the "golden") and checks facts planted in the data. See `tests/regression/README.md`. |
| `tests/docs/` | The docs only name commands, flags and config forms that exist. |
| `tests/*.py` (top level) | Workflow-level checks: targets, config validation, rule files. |

### Running Tests

```bash
# Run all tests
pytest tests/

# Run all tests with verbose output and short tracebacks
pytest tests/ -v --tb=short

# Run tests for a specific module
pytest tests/statistics/

# Run a single test file
pytest tests/statistics/test_LMM.py

# Run a specific test function
pytest tests/statistics/test_LMM.py::test_function_name

# Run with coverage report
pytest tests/ --cov=alleleflux --cov-report=html

# Everything except the slow end-to-end regression
pytest tests/ -m "not regression"

# The end-to-end regression (about four minutes per dataset)
pytest tests/regression/ --regression-scenario all
```

**Test in a freshly built environment before a release.** No dependency has
a version cap, so the automatic tests on GitHub (and every new user) get the
newest pandas, Python, scipy and Snakemake. An environment built months ago
can pass while a fresh install fails. Build a second one from the same file
and run the tests there too:

```bash
conda env create -n alleleflux-latest -f environment.yml
conda run -n alleleflux-latest pip install pytest pytest-cov
conda run -n alleleflux-latest python -m pytest tests/ -m "not regression"
conda run -n alleleflux-latest python -m pytest tests/regression/ --regression-scenario all
```

The stored golden outputs come from such a fresh environment.

### Adding Tests for New Features

When adding a new script or feature, create a corresponding test file:

1. Create a test file in the matching subdirectory under `tests/`. For example, if you add `alleleflux/scripts/analysis/new_feature.py`, create `tests/analysis/test_new_feature.py`.
2. Ensure the subdirectory has an `__init__.py` file.
3. Name test functions with the `test_` prefix so pytest discovers them.
4. Place test fixtures (mock data files) in a `mock_data/` subdirectory alongside the tests.
5. Test edge cases: empty DataFrames, single-sample groups, missing files, zero coverage positions, and NaN handling.

Example test structure:

```python
import pytest
import pandas as pd
from pathlib import Path
from alleleflux.scripts.analysis.new_feature import process_data

def test_process_data_basic():
    """Test basic processing with valid input."""
    df = pd.DataFrame({"contig": ["c1"], "position": [100], "A": [10], "C": [5], "G": [3], "T": [2]})
    result = process_data(df)
    assert not result.empty
    assert "score" in result.columns

def test_process_data_empty():
    """Test that empty input is handled gracefully."""
    df = pd.DataFrame()
    result = process_data(df)
    assert result is None or result.empty
```

## Documentation

Documentation is built with [Sphinx](https://www.sphinx-doc.org/) using the [Furo](https://pradyunsg.me/furo/) theme and is hosted on [ReadTheDocs](https://alleleflux.readthedocs.io/).

### Building Docs Locally

```bash
cd docs
pip install -r requirements.txt    # once
make html
# Open build/html/index.html in a browser
```

The build also writes `llms.txt` and `llms-full.txt` (the docs as plain text,
for AI assistants) into `build/html/`.

For live-reloading during development:

```bash
cd docs
make livehtml
```

### File Format

Documentation pages use **MyST Markdown** (`.md`), not reStructuredText (`.rst`). The MyST parser is configured in `docs/source/conf.py` with these extensions enabled:

- `colon_fence` — allows `::: directive` syntax
- `deflist` — enables definition lists

### How to Write a Page

- **Simple first.** Open with a few plain sentences: what the page is for and the usual way to do the thing. Then the common case, as short steps or one small example a reader can copy.
- **Details go last.** How something is implemented, performance notes, formulas and edge cases belong under a `## Details` heading at the end of the page, or on a page in the **Under the Hood** group of the sidebar. Do not put them in the middle of the user's path.
- **Headings are for finding things.** Name what the reader wants to do ("Run on a SLURM cluster"), not what the section is about.
- **Only what is true now.** Every command, flag, config key and file name must exist in the code; `tests/docs/` checks commands, flags and the form of group pairs.
- **Made-up example values** (`MAG_001`, `treatment`/`control`, `pre`/`post`): no real study, sample or cluster names, no personal paths.

### Adding New Documentation Pages

1. Create a new `.md` file in the appropriate subdirectory under `docs/source/` (e.g., `docs/source/usage/new_guide.md`).
2. Add the file to the relevant `toctree` directive in `docs/source/index.md`. The sidebar groups are Getting Started, User Guide, Optional Analyses, Examples, Reference and Under the Hood:
   ````markdown
   ```{toctree}
   :caption: User Guide
   :maxdepth: 1

   usage/existing_page.md
   usage/new_guide.md
   ```
   ````
3. Use MyST Markdown syntax for directives and cross-references. For example:
   ````markdown
   ```{note}
   This is an admonition.
   ```
   ````
4. Add docstrings to new Python functions — Sphinx `autodoc` will pick them up automatically.

### ReadTheDocs Deployment

The documentation is automatically built and deployed on ReadTheDocs when changes are pushed. Configuration is in `.readthedocs.yaml` at the repository root. No manual deployment is needed.

## Snakemake Rules

The Snakemake workflow lives in `alleleflux/smk_workflow/alleleflux_pipeline/`. Rules are organized into individual `.smk` files under the `rules/` directory, with shared helper functions in `shared/common.smk`.

### Existing Rule Files

```
alleleflux/smk_workflow/
├── config.template.yml         # the config template users start from
├── slurm_profile_native/       # SLURM profile, native executor plugin (preferred)
├── slurm_profile/              # SLURM profile, cluster-generic executor (fallback)
├── visualization/              # a second, separate workflow (trajectory plots)
└── alleleflux_pipeline/
    ├── Snakefile               # Main entry point, includes all rules
    ├── shared/
    │   ├── common.smk          # Config parsing, wildcards, resource helpers
    │   └── dynamic_targets.smk # Which outputs a run asks for
    └── rules/
        ├── profiling.smk  metadata.smk  quality_control.smk  eligibility.smk
        ├── allele_analysis.smk  preprocessing_eligibility.smk
        ├── significance_between_groups.smk  significance_within_group.smk
        ├── p_value_summary.smk  scoring.smk  gene_analysis.smk  figures.smk
        ├── dnds_analysis.smk  pairwise_ani.smk  strain_turnover.smk
        ├── baseline_presence.smk  gene_de_novo.smk
        ├── permute_metadata.smk
        └── regional_contrast.smk   # experimental
```

### Adding a New Rule

1. **Create a rule file** in `alleleflux/smk_workflow/alleleflux_pipeline/rules/`.
   A rule calls an `alleleflux-*` command (not Python directly) and takes its
   CPUs, memory and time from the helpers in `shared/common.smk`:

   ```python
   # rules/your_analysis.smk

   rule your_analysis:
       input:
           qc=os.path.join(OUTDIR, "QC", "QC_{timepoint}", "{mag}_QC.tsv"),
       output:
           results=os.path.join(OUTDIR, "your_analysis", "{timepoint}", "{mag}_results.tsv.gz"),
       params:
           extra_param=config["analysis"]["your_param"],
       threads: get_threads("your_analysis")
       resources:
           mem_mb=get_mem_mb("your_analysis"),
           time=get_time("your_analysis"),        # read by the cluster-generic executor
           runtime=get_runtime("your_analysis"),  # read by the native SLURM executor
       shell:
           """
           alleleflux-your-command \
               --qc_file {input.qc} \
               --output {output.results} \
               --cpus {threads} \
               --param {params.extra_param}
           """
   ```

   Declare both `time` and `runtime`: each SLURM profile reads one of them.
   Every `params:` entry must be used in `shell:`, and every flag in `shell:`
   must exist in the command. End the file with a newline (a test checks it).

2. **Include the rule file** in the main `Snakefile`:

   ```python
   include: "rules/your_analysis.smk"
   ```

3. **Resources.** A rule needs no entry of its own: the helpers fall back to
   the run-wide values in the config's `resources:` section
   (`threads_per_job`, `mem_per_job`, `time`). If the rule needs something
   different, add a commented example under `resources_override:` in
   `alleleflux/smk_workflow/config.template.yml`, keyed by the name passed to
   the helpers:

   ```yaml
   resources_override:
     your_analysis:
       threads_per_job: 4
       mem_per_job: "8G"
       time: "01:00:00"
   ```

   A new config key also goes into the template (with a comment saying what it
   does) and into `docs/source/reference/configuration.md`.

4. **Wire up targets** — if the rule should run as part of the standard pipeline, add its output to the appropriate target list in `shared/dynamic_targets.smk` or the `rule all` definition.

5. **Use wildcard constraints** — if your rule introduces new wildcards, add constraints in `shared/common.smk` to prevent ambiguous matches.

6. **Use helper functions** from `shared/common.smk` for dynamic input resolution:
   - `get_sample_info()` — retrieve sample metadata
   - `get_eligible_mags(tp, gr, test_type)` (in `shared/dynamic_targets.smk`) — the MAGs that passed the eligibility table for a comparison and test
   - `get_mags_by_preprocessing_eligibility(...)` — the MAGs that also passed the preprocessing step
   - `parse_metadata_for_timepoint_pairs()` — parse timepoint/group combinations from config

## Pull Request Process

1. **Create a feature branch:**
   ```bash
   git checkout -b feature/your-feature-name
   ```

2. **Make your changes** following the guidelines above

3. **Run tests** to ensure nothing is broken:
   ```bash
   pytest tests/
   ```

4. **Commit with clear messages:**
   ```bash
   git commit -m "Add feature: brief description"
   ```

5. **Push and create a pull request:**
   ```bash
   git push origin feature/your-feature-name
   ```

6. **In the PR description:**
   - Describe what the changes do
   - Reference any related issues
   - Note any breaking changes

## Reporting Issues

When reporting bugs, please include:

- AlleleFlux version (`alleleflux --version`)
- Python version (`python --version`)
- Operating system
- Steps to reproduce the issue
- Error messages (full traceback)
- Minimal example data if applicable

## Questions?

- Check the [documentation](https://alleleflux.readthedocs.io/)
- Open a [GitHub issue](https://github.com/MoellerLabPU/AlleleFlux/issues)
- Ask on [DeepWiki](https://deepwiki.com/MoellerLabPU/AlleleFlux)

Thank you for contributing!
