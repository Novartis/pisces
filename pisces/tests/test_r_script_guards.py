"""Static regression guards for bugs in the R analysis script.

There is no R test harness in CI, so these checks pin the exact regressions
found in make_expression_matrix.R (docopt key mismatch and the empty-index
subsetting that produced a zero-row DESeq2 dataset).
"""

import os

from conftest import REPO_ROOT


def _read(relative_path):
    with open(os.path.join(REPO_ROOT, relative_path)) as handle:
        return handle.read()


def test_quartile_option_uses_docopt_key():
    text = _read(os.path.join('pisces', 'R', 'make_expression_matrix.R'))
    assert 'args[["--quartile-expression"]]' in text
    assert 'args[["quartile-expression"]]' not in text


def test_deseq_subsetting_is_guarded():
    text = _read(os.path.join('pisces', 'R', 'make_expression_matrix.R'))
    assert 'if (length(failing.quartile.filter) > 0)' in text
    assert 'All genes failed the --quartile-expression cutoff' in text


def test_rprofile_does_not_activate_renv_project():
    text = _read(os.path.join('pisces', 'R', '.Rprofile'))
    assert 'source("renv/activate.R")' not in text
