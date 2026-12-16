"""``alleleflux init-config --template`` prints the config template and nothing else.

Why this matters.  The command exists so a user can save a ready-to-edit
config:

    alleleflux init-config --template > config.yml

Until 0.2.0 the decorative banner (the logo and the version line) was printed
to the same stream as the template, so the saved file began with the logo and
was not valid YAML; ``alleleflux run --config config.yml`` then stopped at the
first step.  The banner is a message, not output, so it belongs on the error
stream:

    stream    before                       now
    stdout    banner + template            template only
    stderr    (nothing)                    banner
"""

import subprocess
import sys
from pathlib import Path

import yaml

TEMPLATE = (
    Path(__file__).resolve().parents[1]
    / "alleleflux"
    / "smk_workflow"
    / "config.template.yml"
)


def _run_cli(*arguments):
    """Run the ``alleleflux`` command in a fresh process; return the finished process.

    The entry function is called through the interpreter that runs the tests,
    so the result does not depend on which ``alleleflux`` is first on PATH.
    """
    code = (
        f"import sys; sys.argv = ['alleleflux', *{list(arguments)!r}]; "
        "from alleleflux.cli import main; main()"
    )
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)


def test_the_printed_template_is_the_template_file_and_nothing_else():
    result = _run_cli("init-config", "--template")
    assert result.returncode == 0, result.stderr
    # Exactly the file's text (the command adds one final line break).
    assert result.stdout.rstrip("\n") == TEMPLATE.read_text().rstrip("\n")
    # ... so what a user saves with ``> config.yml`` is a config, not a logo.
    assert isinstance(yaml.safe_load(result.stdout), dict)


def test_the_banner_is_still_shown_as_a_message():
    result = _run_cli("init-config", "--template")
    assert "Evolution Detection in Metagenomes" in result.stderr
    assert "Evolution Detection in Metagenomes" not in result.stdout
