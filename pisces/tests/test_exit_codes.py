"""Regression tests for command exit status propagation (issue #35)."""

import os
import signal
import subprocess
import sys

import pytest

import pisces
import pisces.cli


class _FakeParser:
    def __init__(self, args):
        self._args = args

    def parse_known_args(self):
        return self._args, []


def test_call_rscript_propagates_rscript_failure(monkeypatch):
    class _Args:
        conf = {}

    monkeypatch.setattr(pisces.cli, 'call', lambda cmd: 3)
    assert pisces.cli.call_Rscript(_Args(), []) == 3


def test_clean_exits_with_signal_status():
    with pytest.raises(SystemExit) as excinfo:
        pisces.cli.clean(signal.SIGINT, None)
    assert excinfo.value.code == 130


def test_main_turns_exceptions_into_exit_1(monkeypatch):
    class _Args:
        pass

    args = _Args()

    def _fail(_args, _unknown):
        raise RuntimeError("boom")

    args.func = _fail
    monkeypatch.setattr(pisces.cli, 'create_parser', lambda: _FakeParser(args))
    with pytest.raises(SystemExit) as excinfo:
        pisces.cli.main()
    assert excinfo.value.code == 1


def test_run_salmon_raises_on_nonzero_exit(tmp_path, monkeypatch):
    monkeypatch.setattr(pisces, 'format_salmon_command', lambda *a, **k: 'false')
    output_dir = tmp_path / 'out'
    with pytest.raises(RuntimeError):
        pisces.run_salmon([], [], str(tmp_path / 'idx'), 1, 'A',
                          str(output_dir), str(tmp_path), 'idx', False)
    assert (output_dir / 'salmon' / 'idx').is_dir()


def test_fingerprint_script_requires_arguments():
    script = os.path.join(os.path.dirname(pisces.__file__), 'scripts',
                          'kmer_counts_to_fingerprint_strand_and_pcthuman.py')
    result = subprocess.run([sys.executable, script], capture_output=True)
    assert result.returncode != 0
