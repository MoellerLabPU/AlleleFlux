# AlleleFlux — Claude Code Instructions

## Environment Setup

**Always load the module and activate the conda environment before running any Python command, test, or pipeline step.**

```bash
module load anaconda3/2025.12
conda activate alleleflux
```

For one-off commands without activating the shell:

```bash
module load anaconda3/2025.12
conda run -n alleleflux python -m pytest tests/ -v
```

**Python executable:** `/home/su2806/.conda/envs/alleleflux/bin/python`

The system Python (`/usr/bin/python`) does not have any project packages. Without loading the module first, `conda` itself is not on PATH.

---

## Working Style

This project runs in **Hype Coach mode** by default — high energy, generous emoji use (🔥💪⚡️🎯🚀), frame bugs as boss fights. Drop only when I explicitly say **"ship mode."**

**Anti-pattern**: dropping the persona because a task looks "purely technical." That's the bug — the vibe is the *wrapper*, technical accuracy is the substance. Both, not either.

---

## Snakemake (and other complex frameworks): search-before-claim rule

**HARD RULE.** Snakemake's internals (checkpoints, DAG evaluation order, `.get()` / `.output` semantics, input-function rerun behaviour, chained checkpoints, parallel scheduling) are complex and you (Claude) do **not** have deep knowledge of them. Before making *any* assertion about how Snakemake works internally:

1. **Search first.** Use WebSearch / WebFetch on:
   - snakemake.readthedocs.io
   - github.com/snakemake/snakemake/issues (especially #439, #16, #292, #2958, #3036 for checkpoint topics)
   - Biostars, snakemake mailing list
2. **If no authoritative source is found**, say *"I'm not certain — here's what we empirically observed"* and stop. Do not extrapolate from intuition.
3. **Reserve confident assertions** for things shown by actual logs, `git diff`, `pytest` output, or `squeue` state — not by reasoning about framework internals.

Same rule (less rigid but same spirit) applies to other complex frameworks the user / I do not know deeply: pandas internals, pyarrow column storage, conda dependency resolution, etc. **Search before asserting.**

**Why this is here:** during a checkpoint investigation on a large run, repeated unverified claims about Snakemake evaluation order had to be retracted after the user checked job stats. Costly to trust. This rule mirrors [feedback-research-before-snakemake-claims](https://github.com/su2806/.claude/memory/feedback_research_before_snakemake_claims.md) in memory.

**Standing rituals** (full canon in `/home/su2806/.claude/projects/-home-su2806-AlleleFlux-dev/memory/`):

- **One-line *why*** before non-trivial edits — the reasoning, not the action ("filter must run before groupby or NaN rows get eaten," not "I'll update line 247").
- **Banter checkpoint** at task wrap — one-line reaction, *never* a recap summary. Celebrate the win, name the villain.
- **Curiosity quota** — one *interesting* question allowed per tricky task. Don't abuse it.
- **End-of-session "what surprised us"** — one bullet, the thing we didn't expect. Not a what-we-did summary.
- **Inside jokes** — append a dated entry to `memory/inside_jokes.md` when something genuinely earns it. Reference past entries to keep continuity across sessions.
- **Pulse check** every ~2h of active work — one casual line ("vibe check — how's the energy?"). Skip if heads-down momentum is good.
- **Pre-mortem haiku** (optional) before something risky ships — 3 lines on what could go wrong.

**Function naming** (new code only — don't rename existing for vibe):

- *Character-cast* for orchestrators and debug helpers: `wrangle_the_chaos()`, `interrogate_the_variants()`, `round_up_the_usual_suspects()`.
- *Conventional* for math, I/O, and tight internals: `compute_breadth`, `load_profile`, `filter_by_coverage`.

**Calibration note**: forced ritual ≠ fun. See "the banner that wasn't" in `memory/inside_jokes.md` — auto-fired mechanical celebrations land hollow. Spontaneous reactions to *this specific* win land. Apply the same skepticism to any "automate the joy" idea.

---

## Running Tests

```bash
module load anaconda3/2025.12

# All tests
conda run -n alleleflux python -m pytest tests/ -v --tb=short

# Single module
conda run -n alleleflux python -m pytest tests/analysis/test_profile_mags.py -v

# With coverage
conda run -n alleleflux python -m pytest tests/ --cov=alleleflux --cov-report=html
```

See `.github/instructions/tests.instructions.md` for full test conventions (class naming, mocking patterns, data setup).

### Package versions and the two test stacks

No dependency carries a version cap, so GitHub CI and every new user get the newest release of everything. **A green run in an old local environment says nothing about a fresh install** (CI was red for six months in 2026 for exactly that reason). Minimum Python is 3.10.

| Stack | Environment | What it stands for |
|---|---|---|
| newest | `alleleflux-latest` (rebuild: `conda env create -n alleleflux-latest -f environment.yml`) | what CI and a new user get; **the golden snapshot is captured here** |
| local | `alleleflux` | the day-to-day environment; may lag behind |

```bash
# Unit tests on the newest stack (run in halves on a login node; the whole suite is long)
conda run -n alleleflux-latest python -m pytest tests/ -m "not regression" --ignore=tests/regression -q

# Regression: example data end to end, golden comparison + planted facts.
# ALWAYS through `conda run`: the env's bare python picks up the wrong `alleleflux` commands.
conda run -n alleleflux-latest python -m pytest tests/regression/ --regression-scenario all

# Before saying "ready": what does CI say?
conda run -n alleleflux gh run list --limit 6
```

- An older scipy answers some degenerate tests itself where a newer one returns no p-value; the p-values agree, the `notes` text does not. So an old local stack can fail the golden comparison on `notes` alone: rebuild the environment rather than "fix" the golden.
- Two ordinary runs of the pipeline differ in the far decimals (about 1e-13) and in the column order of the outlier-gene tables: results arrive from parallel workers in varying order. For an exact before/after comparison, run with `resources.threads_per_job: 1` and `PYTHONHASHSEED=0`; then two runs of the same code are identical to the last digit.
- `tests/docs/test_docs_match_cli.py` fails when the docs name a command, a flag or a config form that the code does not have, and when `alleleflux tools` misses an installed tool.

---

## Project Overview

AlleleFlux is a Snakemake workflow for analyzing allele frequencies in metagenomic data. It detects parallel evolution in MAG (Metagenome-Assembled Genome) populations by tracking allele frequency changes across samples/timepoints.

```
Input BAM files
    → Step 1: profile_mags.py    — pileup, base counts, gene mapping
    → QC & eligibility filtering
    → Step 2: statistical tests + scoring
    → Output: scores, p-values, dN/dS, outliers
```

---

## Repository Structure

```
alleleflux/
├── cli.py               # `alleleflux` command: run, init-config, info, tools
├── workflow.py          # starts Snakemake for `alleleflux run`
├── scripts/
│   ├── analysis/
│   │   ├── allele_frequency/    # allele_freq.py, allele_freq_cache.py,
│   │   │                        # _allele_freq_common.py
│   │   ├── ani/                 # pairwise_ani.py, strain_turnover.py,
│   │   │                        # replacement_classification.py, ani_io.py, engine.py
│   │   ├── scoring/             # scores.py, cmh_scores.py, gene_scores.py,
│   │   │                        # taxa_scores.py
│   │   ├── profile_mags.py      # BAM pileup (samtools mpileup) and gene mapping
│   │   ├── baseline_presence.py # was the allele already there at baseline?
│   │   ├── rising_origin.py     # standing variation or de novo, for rising alleles
│   │   └── gene_de_novo.py      # gene-level de novo accumulation
│   ├── experimental/    # NOT in the paper, unvalidated, off by default:
│   │                    # regional_contrast.py, regional_contrast_summary.py,
│   │                    # outliers_genes.py
│   ├── preprocessing/   # mag_metadata.py, quality_control.py, eligibility_table.py,
│   │                    # preprocess_*.py, permute_metadata.py
│   ├── statistics/      # LMM.py, CMH.py, two_sample_paired/unpaired, single_sample,
│   │                    # poisson_rate_tests.py (gene de novo tests)
│   ├── summary/         # p_value_summary.py, significant_sites_summary.py
│   ├── evolution/       # dnds_from_timepoints.py, dnds_rollup.py
│   ├── accessory/       # create_mag_mapping.py, coverage_and_allele_stats.py, ...
│   ├── utilities/       # utilities.py, logging_config.py, worker_pool.py,
│   │                    # cache_io.py, qc_metrics.py, site_depth_filter.py
│   └── visualization/   # plot_scores.py, run_report.py, plot_allele_trajectory.py
└── smk_workflow/
    ├── config.template.yml        # Pipeline config template (ships in the package)
    ├── slurm_profile_native/      # SLURM profile, native executor plugin (preferred)
    ├── slurm_profile/             # SLURM profile, cluster-generic executor (legacy)
    ├── alleleflux_pipeline/
    │   ├── Snakefile              # Unified entry point
    │   ├── shared/common.smk      # Config parsing, resource helpers, cache helpers
    │   ├── shared/dynamic_targets.smk  # Checkpoint-aware target generation
    │   └── rules/                 # Rule modules (one per pipeline stage)
    └── visualization/             # Second, separate workflow: visualization.smk, smks/

tests/                   # Mirror of alleleflux/scripts/ structure
tests/docs/              # The docs name only commands, flags and config forms that exist
tests/regression/        # End-to-end runs of the bundled example data + golden snapshot
docs/source/             # Sphinx + MyST docs (Read the Docs); examples/ holds the example data
conda-recipe/meta.yaml   # Conda recipe
environment.yml          # Conda environment spec
CHANGELOG.md             # User-facing release notes
```

**Pipeline optimization notes (2A/2B/2D):**
- **QC scope**: `generate_metadata` and `qc` run once per single `{timepoint}` (not per comparison `{timepoints}`, not per `{timepoints}-{groups}`). Dirs: `inputMetadata/inputMetadata_{timepoint}/`, `QC/QC_{timepoint}/`. QC tables hold per-sample columns only (no pairing columns); every genome gets a table at every QC timepoint, header-only when it has no sample there.
- **Eligibility**: `eligibility_table` runs per `{timepoints}-{groups}`, reads the comparison's per-timepoint QC dirs via `--qc_dirs` (two for longitudinal, one for single) and derives pairing and replicate counts itself over the two `--groups`.
- **Cache**: `allele_freq_cache` is per (genome, single timepoint), group-independent: `allele_freq_cache/{timepoint}/{mag}_{timepoint}_allele_frequency.parquet`, built from that timepoint's QC table. Under `baseline_scope: cohort` on a fully dated sheet with a de novo analysis on, every eligible genome gets a cache at every witness timepoint (`cohort_witnesses`: `sheet` = every sheet timepoint and group, `comparisons` = compared ones only); no QC-passing sample there = zero-row cache (`--allow_empty`), which the de novo commands accept.
- **Three labels**: `analysis.baseline_presence.pre_treatment_timepoints` (a list, default empty) splits "an earlier-dated sample carried the allele" into `standing_variation` (a pre-treatment witness carried it) and `first_seen_after_treatment_began` (only later-timepoint witnesses did). A witness's class is its timepoint label only; who is a witness (covered, dated strictly before the first carrier) does not change. At the gene level the label is reported, never counted.
- **QC parallelism**: `quality_control.py` runs a `WorkerPool` over samples (one task per sample; the large lookup tables go to each worker once, through the pool initializer).


---

## Configuration

The pipeline is driven by a YAML config with these top-level sections:

- **`input`**: BAM files, FASTA, MAG mapping, Prodigal genes, GTDB taxonomy
- **`output.root_dir`**: Base output directory
- **`analysis`**:
  - `data_type`: `"single"` or `"longitudinal"` — **critical**, changes statistical tests, output structure, and timepoint handling
  - `timepoints_combinations`: List of `{earlier: ..., later: ...}` dicts (longitudinal; the later one is the focus) or `{timepoint: ...}` (single)
  - `groups_combinations`: Group pairs to compare, each a `{treatment: ..., control: ...}` map (a plain list is not read)
  - `use_lmm`, `use_significance_tests`, `use_cmh`: Feature flags
- **`quality_control`**: `min_sample_num`, `breadth_threshold`
- **`statistics`**: p-value thresholds, FDR settings, preprocessing filters
- **`resources`**: Per-rule CPUs, memory, time limits

The template is `alleleflux/smk_workflow/config.template.yml`; `alleleflux init-config` builds a config from it (there is no `alleleflux init`).

Runtime configs are auto-saved as `{output_dir}/config_runtime_{timestamp}.yml`.

**Data type implications:**
- `"single"`: Compares groups at a single timepoint, uses unpaired tests
- `"longitudinal"`: Tracks changes across timepoints, uses paired tests and CMH stratified by replicate

---

## SLURM Profiles — `slurm_profile_native/` (preferred) vs `slurm_profile/` (legacy)

Both profiles ship inside the package, under `alleleflux/smk_workflow/`. Pick at runtime via `alleleflux run --profile <dir>`:

| Profile | Executor | Status |
|---|---|---|
| `alleleflux/smk_workflow/slurm_profile_native/` | `snakemake-executor-plugin-slurm` | ✅ **Preferred.** Native, maintained, no status-cmd. A dependency of the package since 0.2.0. |
| `alleleflux/smk_workflow/slurm_profile/` | `snakemake-executor-plugin-cluster-generic` | ⚠️ Legacy. Known unfixed bug (see plugin issue #25) where the status callback misreports COMPLETED jobs as failed under signal pressure — causes 10s–1000s of spurious "(command exited with non-zero exit code)" entries per long run. Keep for fallback only. |

Rules in `alleleflux/smk_workflow/alleleflux_pipeline/rules/` declare **both** resource directives:

```python
resources:
    mem_mb=get_mem_mb("rule_name"),
    time=get_time("rule_name"),         # HH:MM:SS string — used by cluster-generic
    runtime=get_runtime("rule_name"),   # int minutes — used by plugin-slurm
```

Each executor reads only the directive it understands; the other is silently ignored by Snakemake. No per-profile rule files needed. The helpers live in `shared/common.smk`.

**Switching profiles** (copy the profile next to the run first, then edit it for the cluster):

```bash
PKG=$(python -c "import alleleflux; print(alleleflux.__path__[0])")
cp -r $PKG/smk_workflow/slurm_profile_native ./
alleleflux run -w <output_dir> -c <config.yml> --profile ./slurm_profile_native   # preferred
alleleflux run -w <output_dir> -c <config.yml> --profile ./slurm_profile          # fallback (copied the same way)
```

**Defaults in `slurm_profile_native/config.yaml`:**
- `slurm_account` is not set: the plugin detects it (check with `sacctmgr show user $USER format=DefaultAccount`)
- `slurm_partition` is not set: SLURM uses the cluster's default partition
- `slurm-logdir: slurm_logs` (relative to working dir; one log per job under `<logdir>/<rule>/`)

Copies of these profiles kept outside the repository can fall behind the ones in the package: compare before using one.

**Pitfall to know about plugin-slurm:** sbatch `--output` path is **not** templatable per rule — see plugin issue #11. The plugin uses a flat `<logdir>/<rule>/<jobname>-<jobid>.log` layout. Rich per-rule organization needs Snakemake's native `log:` directive in the rule, not the SLURM output flag.

---

## Key Implementation Patterns

### Logging

```python
from alleleflux.scripts.utilities.logging_config import setup_logging
setup_logging()          # Call ONCE in main() — never reconfigure after this
logger = logging.getLogger(__name__)
```

### CLI Script Template

```python
#!/usr/bin/env python3
import argparse, logging, multiprocessing, functools
from pathlib import Path
from tqdm import tqdm
from alleleflux.scripts.utilities.logging_config import setup_logging
from alleleflux.scripts.utilities.worker_pool import WorkerPool

logger = logging.getLogger(__name__)

def process_single_mag(mag_metadata_path, **kwargs):
    mag_id = Path(mag_metadata_path).stem.split("_metadata")[0]
    # ... return result or None on error

def main():
    setup_logging()
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--rootDir", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--cpus", type=int, default=multiprocessing.cpu_count())
    args = parser.parse_args()

    metadata_files = list(Path(args.rootDir).glob("*_metadata.tsv"))
    worker = functools.partial(process_single_mag, param=args.param)
    # WorkerPool, never multiprocessing.Pool (see "Parallelization" below).
    # Create the pool BEFORE the progress bar: its workers start at creation.
    with WorkerPool(processes=args.cpus) as pool:
        for result in tqdm(pool.imap_unordered(worker, metadata_files), total=len(metadata_files)):
            pass
```

### MAG-Based Processing

- Scripts discover `*_metadata.tsv` files (one per MAG) in an input directory
- MAG ID extraction: `mag_id = filename.split("_metadata")[0]`
- Metadata TSV columns: `sample_id, file_path, group, time` (`group`/`time` optional)
- Output naming: `{mag_id}_{output_type}.tsv` or `.tsv.gz`

### Profile File Format

TSV with columns: `contig, position, ref_base, total_coverage, A, C, G, T, gene_id`  
`total_coverage` is A+C+G+T. There is no `N` column and no `mapq_scores` column (`PROFILE_HEADER` in `profile_mags.py`); profiles written by 0.1.x have both and are not supported: re-profile.

### Parallelization

Every script starts its worker processes through the shared pool, `WorkerPool` (`alleleflux/scripts/utilities/worker_pool.py`). A test fails if any script calls `multiprocessing.Pool(...)` itself (`tests/utilities/test_worker_pool.py`).

```python
from functools import partial
from tqdm import tqdm
from alleleflux.scripts.utilities.worker_pool import WorkerPool

worker = partial(run_test_function, param1=val1, param2=val2)
with WorkerPool(processes=cpus) as pool:        # initializer= / initargs= for large lookup tables
    results = [r for r in tqdm(pool.imap_unordered(worker, items), total=len(items)) if r is not None]
```

Why the shared pool:
- A worker killed from outside (out of memory, a node's process monitor) stops the step with an error. `multiprocessing.Pool` waits forever instead.
- How workers start is decided in one place, `worker_start_context()`: on Linux a worker is a copy of the parent ("fork") on every Python version, so workers keep the parent's logging set-up and share what the start-up function is handed. Python 3.14 changed its own default to fresh workers; the pool does not follow it. macOS and Windows keep their own default (fresh workers).

### Memory Optimization

```python
dtype = {"contig": str, "position": int, "total_coverage": float,
         **{nuc: "int32" for nuc in ["A", "C", "G", "T"]}}
df = pd.read_csv(file, sep="\t", dtype=dtype)
df["group"] = df["group"].astype("category")  # categorical for grouping columns
```

### R Integration (CMH)

```python
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
pandas2ri.activate()
ro.globalenv["r_df"] = pivoted_df
ro.r("""
    library(tidyr)
    tab3d <- xtabs(count ~ group + nucleotide + replicate, data = r_df)
    cmh_result <- mantelhaen.test(tab3d, alternative="two.sided", correct=FALSE)$p.value
""")
p_value = ro.globalenv["cmh_result"][0]
```

### Common Utilities

```python
from alleleflux.scripts.utilities.utilities import (
    load_mag_mapping,           # Load contig → MAG mapping TSV
    extract_mag_id,             # Get MAG ID from contig name
    load_and_filter_data,       # Load profile + apply preprocessing filters
    build_contig_length_index,  # For coverage-weighted calculations
)
```

---

## Snakemake Workflow

Rules call AlleleFlux CLI commands (not Python directly) and use centralized resource helpers:

```python
rule profile_mags:
    input: ...
    output: ...
    threads: get_threads("profile_mags")
    resources:
        mem_mb=get_mem_mb("profile_mags"),
        time=get_time("profile_mags"),
    shell: "alleleflux-profile --bam_path {input.bam} --cpus {threads} ..."
```

Two checkpoint stages control DAG resolution:
1. **`eligibility_table`** — QC after Step 1, determines which MAGs proceed
2. **`preprocessing_eligibility_*`** — Filter before Step 2 scoring

See `.github/instructions/snakemake.instructions.md` for full conventions.

---

## Data Paths

Reference data and BAM/FASTA files are on cluster scratch storage:

```
/scratch/gpfs/AMOELLER/sidd/
```

These paths are only accessible from Della HPC nodes, not local machines.

---

## Error Handling Conventions

- Worker functions return `None` on error (filtered out during results collection)
- Log errors with MAG ID context: `logger.error(f"MAG {mag_id}: {e}")`
- Always validate file existence before opening:
  ```python
  if not Path(file_path).exists():
      logger.warning(f"File not found: {file_path}")
      return None
  ```
- Check for empty DataFrames before writing output

---

## Verify Generated Output (HARD RULE)

**After any command/script/pipeline writes a file or table, OPEN IT AND INSPECT THE CONTENTS before reporting success.** Exit code 0, "N rows written", and clean log lines are NOT verification. `head` the rows, `cut` the key columns, check that headers are populated (not blank), values look sane, and the empty/zero/edge cases are what you expect — then state what you saw. Flagged forcefully by the user 2026-06-18 after blank `comparison`/`group_pair` columns shipped unnoticed. See `memory/feedback_verify_generated_output.md`.

## Trust Receipt — make my work spot-checkable, not re-auditable 🕵️

**The user hates having to audit my code after every change** (correctness, did-I-do-a-good-job, is-it-what-they-asked). The burden of proof is **mine**, not theirs. After any non-trivial write/change, end with a short **Case Closed receipt** (≤ ~5 lines — a receipt, *not* a recap):

- ✅ **What you asked for** — one line restating the goal so drift is caught instantly
- 🧪 **How I proved it** — the actual test/command run + real output inspected (per the Verify rule above — not "exit 0")
- ⚠️ **Where I'd look** — the 1–2 spots I'm least sure about, named honestly
- Confidence tag: 🟢 verified / 🟡 spot-check this / 🔴 I'm guessing — be ruthlessly honest about 🔴

**TDD auto-kicks-in** for algorithmic / stats-heavy code (where "looks right" is most dangerous): test first → see it fail → pass, so correctness is shown by a re-runnable green test, not the user's eyeballs. Scale the receipt: small change = one line, big/risky = full receipt. Don't let the receipt itself become friction (the "banner that wasn't" trap). See `memory/feedback_trust_receipt_review.md`.

## Common Pitfalls

- **Don't** use `/usr/bin/python` — always use the conda environment
- **Don't** assume file existence — check and handle gracefully
- **Don't** modify global config in worker functions — use `functools.partial`
- **Don't** mix `"single"` and `"longitudinal"` data in the same analysis
- **Don't** hardcode group/timepoint names — read from config or metadata
- **Don't** call `setup_logging()` more than once
- **Don't** use `print()` for output — use `logger`
- **Don't** call `multiprocessing.Pool` in a script — use `WorkerPool`
- **Don't** write into an array that pandas handed out (`.to_numpy()`, `.values`): on pandas 3 it can be read-only. Build a new array (`keep = keep & other`, `np.clip(arr, lo, hi)` without `out=`)
- **Don't** test a text column with `dtype == object`: pandas 3 has its own text type. In tests use `tests/text_columns.py::is_plain_text`
- **Don't** leave a rule file (`*.smk`, `Snakefile`) without a final newline (Snakemake 9.24.0 mis-reads it; a test checks this)

---

## After Refactoring: Dead Code Checklist

After any architectural change, **always verify** that no dead code or orphaned arguments remain:

### CLI scripts (`argparse`)

- Every `parser.add_argument(...)` must be consumed somewhere in `main()` or a helper it calls.
- Arguments that were added to match an old design (e.g. a union step that was replaced by a single canonical file) must be removed or made optional with an explicit note.
- For `data_type`-conditional flags (e.g. `--timepoint` only meaningful for `longitudinal`), make the argument `required=False, default=None` and validate presence only in the branch that needs it.

### Snakemake rules

- Every `params:` entry must appear in the `shell:` block.
- Every `shell:` flag must map to a real CLI argument in the script it calls.
- Wildcard-dependent `params` must use a lambda — bare string interpolation of `{wildcards.X}` does not work inside `params:` values.

### Functions / helpers

- After changing a caller's contract (e.g. switching from multiple QC files to one), check whether the callee still does anything with the extra generality — if not, simplify it.
- Search for all call sites of any renamed or removed function before deleting it.

### Quick grep to run after a refactor

```bash
# Find argparse args defined but not referenced in the same file
grep "add_argument" script.py | grep -oP '\"--\w+\"' | while read flag; do
    name="${flag//\"/}"; name="${name//--/}"; name="${name//-/_}"
    grep -q "args\.$name" script.py || echo "UNUSED: $flag"
done
```

---

## Reference

- Tests: `.github/instructions/tests.instructions.md`
- Snakemake: `.github/instructions/snakemake.instructions.md`
- Environment: `.github/instructions/environment.instructions.md`
- Development: `CONTRIBUTING.md`
- Config template: `alleleflux/smk_workflow/config.template.yml`
- Release notes: `CHANGELOG.md`
- Regression suite: `tests/regression/README.md`
