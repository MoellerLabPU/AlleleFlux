"""Every Snakemake rule file ends with a newline.

Why this matters.  Snakemake 9.24.0 reads a rule file wrongly when its very
last line is an f-string and no newline follows it: the last character of the
file is cut off, which is the f-string's closing quote, and the workflow stops
before any job runs:

    SyntaxError in file ".../visualization/smks/metadata_prep.smk", line 94:
    unterminated f-string literal

(Seen on 2026-12-15 on a fresh install; fixed upstream in Snakemake 9.25.1.)
A file that ends with a newline is read correctly by every Snakemake version,
so the rule is simply: every rule file ends with one.

    last byte of the file    result
    "\\n"                     fine everywhere
    ")" or '"'               may fail to parse, depending on the Snakemake version
"""

from pathlib import Path

# alleleflux/smk_workflow/: the pipeline, the visualization workflow and the
# accessory workflows all live under it.
WORKFLOW_DIR = Path(__file__).resolve().parents[1] / "alleleflux" / "smk_workflow"


def _rule_files():
    """Every file Snakemake parses as rules: ``*.smk`` and each ``Snakefile``.

    Run folders that Snakemake leaves behind (``.snakemake/``) are skipped.
    """
    files = sorted(WORKFLOW_DIR.rglob("*.smk")) + sorted(
        WORKFLOW_DIR.rglob("Snakefile")
    )
    return [path for path in files if ".snakemake" not in path.parts]


def test_the_rule_files_are_found():
    # Guards the test below against passing on an empty list (a moved folder).
    names = {path.name for path in _rule_files()}
    assert "Snakefile" in names and "common.smk" in names


def test_every_rule_file_ends_with_a_newline():
    without_newline = [
        str(path.relative_to(WORKFLOW_DIR))
        for path in _rule_files()
        if not path.read_bytes().endswith(b"\n")
    ]
    assert without_newline == []
