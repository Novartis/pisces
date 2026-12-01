"""Tests for job-script generation in ``pisces/submit.py``.

Nothing here executes a generated shell script: no DRMAA, no ``/bin/sh``, no
salmon, no R and no network are required.

No queue submission or shell execution happens in the script-generation
tests; ``submit_local`` is covered with a fake ``Popen``.
"""

import json
import os
import sys

import pandas as pd
import pytest

import pisces.submit

from conftest import make_config


def _write_config(tmp_path):
    config_path = tmp_path / 'config.json'
    config_path.write_text(json.dumps(make_config(tmp_path)))
    return str(config_path)


def _write_metadata(tmp_path, header, rows, name='metadata.csv'):
    metadata_path = tmp_path / name
    metadata_path.write_text(header + '\n' + '\n'.join(rows) + '\n')
    return metadata_path


def _create(tmp_path, dataframe, config, metadata_path, unknown_args=()):
    return list(pisces.submit.create_job_scripts(
        dataframe, config, 48, 14400, str(metadata_path), list(unknown_args),
        str(tmp_path)))


def _read(path):
    with open(path) as handle:
        return handle.read()


def test_create_job_scripts_fastq(tmp_path):
    config = _write_config(tmp_path)
    run1 = str(tmp_path / 'run1')
    run2 = str(tmp_path / 'run2')
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        [
            'S1,%s,a_R1.fastq.gz;b_R1.fastq.gz,a_R2.fastq.gz;b_R2.fastq.gz' % run1,
            'S2,%s,c_R1.fastq.gz,c_R2.fastq.gz' % run2,
        ])
    dataframe = pd.read_csv(metadata_path)
    lock_dir = tmp_path / '.pisces'
    # Regression check: the lock directory is created by create_job_scripts.
    assert not lock_dir.exists()

    results = _create(tmp_path, dataframe, config, metadata_path)

    assert lock_dir.is_dir()
    # create_job_scripts() yields one entry per sample; the summarize script is
    # written but not yielded.
    assert len(results) == 2

    expected = [
        ('S1', ['a_R1.fastq.gz', 'b_R1.fastq.gz'],
         ['a_R2.fastq.gz', 'b_R2.fastq.gz'], run1),
        ('S2', ['c_R1.fastq.gz'], ['c_R2.fastq.gz'], run2),
    ]
    for (script_path, run_args, run_unknown_args), (name, fq1, fq2, out) in \
            zip(results, expected):
        assert os.path.basename(script_path) == 'pisces_%s.sh' % name
        assert os.path.isfile(script_path)
        assert os.access(script_path, os.X_OK)
        script = _read(script_path)
        assert script.startswith('#!/bin/sh')
        # The run command and its critical arguments must be present.
        assert ' run ' in script
        assert '--config %s' % config in script
        assert '-fq1 ' + ' '.join(fq1) in script
        assert '-fq2 ' + ' '.join(fq2) in script
        assert '-o %s' % out in script
        assert '-n %s' % name in script
        # ... and the yielded run namespace must have parsed them correctly.
        assert run_args.name == name
        assert run_args.fq1 == fq1
        assert run_args.fq2 == fq2
        assert run_args.out == out
        assert run_unknown_args == []

    summarize_path = lock_dir / 'pisces_summarize.sh'
    assert summarize_path.is_file()
    assert os.access(summarize_path, os.X_OK)
    summarize = _read(summarize_path)
    assert summarize.startswith('#!/bin/sh')
    assert 'summarize-expression' in summarize
    assert 'summarize-qc' in summarize
    # Both summarize commands consume the same metadata table.
    assert summarize.count('-m %s' % metadata_path) == 2
    assert summarize.index('summarize-expression') < summarize.index(
        'summarize-qc')


def test_create_job_scripts_sra(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,SRA',
        ['S1,%s,SRR5024105;SRR5024106' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)

    results = _create(tmp_path, dataframe, config, metadata_path)

    assert len(results) == 1
    script_path, run_args, run_unknown_args = results[0]
    script = _read(script_path)
    assert ' run ' in script
    assert ' -sra ' in script
    assert '-sra SRR5024105 SRR5024106' in script
    assert '-fq1' not in script
    assert '-fq2' not in script
    assert '-n S1' in script
    assert run_args.name == 'S1'
    assert run_args.sra == ['SRR5024105', 'SRR5024106']
    assert run_args.fq1 is None
    assert run_args.fq2 is None
    assert run_unknown_args == []


def test_create_job_scripts_fastq2_without_fastq1_raises(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,,a_R2.fastq.gz' % (tmp_path / 'run1')])
    # keep_default_na=False keeps the blank Fastq1 cell as '' (falsy); with the
    # pandas defaults it becomes NaN, which is truthy (see below).
    dataframe = pd.read_csv(metadata_path, keep_default_na=False)

    with pytest.raises(RuntimeError) as excinfo:
        _create(tmp_path, dataframe, config, metadata_path)

    message = str(excinfo.value)
    assert 'Fastq1' in message
    assert str(metadata_path) in message


def test_fastq2_without_fastq1_with_default_na_handling(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,,a_R2.fastq.gz' % (tmp_path / 'run1')])
    # This is how submit_local()/submit_drmaa() read the metadata file.
    dataframe = pd.read_csv(metadata_path)

    with pytest.raises(RuntimeError):
        _create(tmp_path, dataframe, config, metadata_path)


def test_create_job_scripts_sra_with_fastq1_raises(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,SRA',
        ['S1,%s,a_R1.fastq.gz,SRR5024105' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)

    with pytest.raises(RuntimeError):
        _create(tmp_path, dataframe, config, metadata_path)


def test_create_job_scripts_does_not_depend_on_sys_argv(tmp_path, monkeypatch):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)
    monkeypatch.setattr(sys, 'argv', ['pytest', 'pisces/tests', '-q'])

    results = _create(tmp_path, dataframe, config, metadata_path)

    assert len(results) == 1


def test_create_job_scripts_passes_unknown_args_through(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)

    results = _create(tmp_path, dataframe, config, metadata_path,
                      unknown_args=['-p', '4'])

    script_path, run_args, run_unknown_args = results[0]
    script = _read(script_path)
    assert ' run ' in script
    assert '-p 4' in script
    # '-p' is a known 'pisces run' option, so it is parsed rather than unknown.
    assert run_args.threads == 4
    assert run_unknown_args == []


def test_submit_local_runs_sample_and_summarize_scripts(tmp_path, monkeypatch):
    """submit_local() runs every generated script through /bin/sh."""
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])

    calls = []

    class FakePopen:
        def __init__(self, args):
            calls.append(args)

        def wait(self):
            return 0

    monkeypatch.setattr(pisces.submit, 'Popen', FakePopen)

    pisces.submit.submit_local(
        str(metadata_path), config, 48, 14400, [], working_dir=str(tmp_path))

    lock_dir = tmp_path / '.pisces'
    assert (lock_dir / 'env.sh').is_file()
    assert len(calls) == 2
    assert calls[0] == ['/bin/sh', str(lock_dir / 'pisces_S1.sh')]
    assert calls[1] == ['/bin/sh', str(lock_dir / 'pisces_summarize.sh')]


def test_submit_local_dry_run_does_not_execute(tmp_path, monkeypatch):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])

    calls = []

    class FakePopen:
        def __init__(self, args):
            calls.append(args)

        def wait(self):
            return 0

    monkeypatch.setattr(pisces.submit, 'Popen', FakePopen)
    pisces.submit.submit_local(
        str(metadata_path), config, 48, 14400, [], dry_run=True,
        working_dir=str(tmp_path))
    assert calls == []


def test_generated_scripts_are_posix_shell(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)
    results = _create(tmp_path, dataframe, config, metadata_path)
    script = _read(results[0][0])
    assert '. ' in script and 'env.sh' in script
    assert 'source ' not in script


def test_submit_local_accepts_open_metadata_handle(tmp_path, monkeypatch):
    """argparse gives submit_local an open file handle; the script must use its path."""
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])

    class FakePopen:
        def __init__(self, args):
            pass

        def wait(self):
            return 0

    monkeypatch.setattr(pisces.submit, 'Popen', FakePopen)
    handle = open(metadata_path)
    try:
        pisces.submit.submit_local(
            handle, config, 48, 14400, [], working_dir=str(tmp_path))
    finally:
        handle.close()

    summarize = (tmp_path / '.pisces' / 'pisces_summarize.sh').read_text()
    assert '-m %s' % metadata_path in summarize
    assert 'TextIOWrapper' not in summarize


def test_create_job_scripts_forwards_salmon_args(tmp_path):
    config = _write_config(tmp_path)
    metadata_path = _write_metadata(
        tmp_path,
        'SampleID,Directory,Fastq1,Fastq2',
        ['S1,%s,a_R1.fastq.gz,a_R2.fastq.gz' % (tmp_path / 'run1')])
    dataframe = pd.read_csv(metadata_path)

    results = _create(tmp_path, dataframe, config, metadata_path,
                      unknown_args=['-s', '--numBootstraps 20',
                                    '--no-gc-bias'])
    script_path, run_args, run_unknown_args = results[0]
    script = _read(script_path)
    assert '--numBootstraps 20' in script
    assert run_args.salmon_args == '--numBootstraps 20'
    assert run_args.no_gc_bias is True
    assert run_unknown_args == []
