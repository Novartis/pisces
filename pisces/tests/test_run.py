"""Orchestration tests for pisces.run.run().

The run() entry point is exercised end-to-end in-process: genotyping, salmon,
fastqp and SRA download are replaced with tiny recorders/fakes, and no external
tool is ever started.
"""

import logging
import os
from types import SimpleNamespace

import pytest

import pisces
import pisces.run as run_module

from conftest import make_config, make_run_args


# ---------------------------------------------------------------------------
# Fixtures / helpers
# ---------------------------------------------------------------------------

@pytest.fixture(autouse=True)
def _restore_root_logging():
    """run() mutates the root logger; undo that between tests."""
    root = logging.getLogger()
    original_handlers = list(root.handlers)
    original_level = root.level
    yield
    for handler in list(root.handlers):
        if handler not in original_handlers:
            handler.close()
            root.removeHandler(handler)
    root.level = original_level


def _fastqs(tmp_path, paired=True):
    fq1 = [str(tmp_path / 'reads' / 'tumor_S1_R1_001.fastq.gz')]
    if paired:
        fq2 = [str(tmp_path / 'reads' / 'tumor_S1_R2_001.fastq.gz')]
    else:
        fq2 = []
    return fq1, fq2


def _install_fakes(monkeypatch, tmp_path, strand=99.0, species=0.0,
                   fp_error=None, paired=True, **overrides):
    """Patch the tools run() invokes and return args plus captured calls."""
    fq1, fq2 = _fastqs(tmp_path, paired=paired)
    overrides.setdefault('fq1', fq1)
    overrides.setdefault('fq2', fq2)
    # Most tests want to observe the libtype/index passed to salmon.
    overrides.setdefault('no_salmon', False)

    fingerprint_calls = []
    salmon_calls = []

    def fake_fingerprint(args, fastq_1, fastq_2, data_dir, output_dir,
                         sample_name):
        fingerprint_calls.append(SimpleNamespace(
            args=args, fastq_1=fastq_1, fastq_2=fastq_2, data_dir=data_dir,
            output_dir=output_dir, sample_name=sample_name))
        if fp_error is not None:
            raise fp_error
        return (strand, species)

    def fake_run_salmon(fastq_1, fastq_2, index_dir_path, threads, libtype,
                        output_dir, data_dir, index_name, make_bam,
                        salmon_args=None, seq_bias=True, gc_bias=True,
                        dump_eq=True):
        salmon_calls.append(SimpleNamespace(
            fastq_1=fastq_1, fastq_2=fastq_2, index_dir_path=index_dir_path,
            threads=threads, libtype=libtype, output_dir=output_dir,
            data_dir=data_dir, index_name=index_name, make_bam=make_bam,
            salmon_args=salmon_args, seq_bias=seq_bias, gc_bias=gc_bias,
            dump_eq=dump_eq))

    monkeypatch.setattr(pisces, 'fingerprint_sample', fake_fingerprint)
    monkeypatch.setattr(pisces, 'run_salmon', fake_run_salmon)
    args = make_run_args(tmp_path, **overrides)
    return args, fingerprint_calls, salmon_calls


@pytest.fixture
def fake_process(monkeypatch):
    """Stand-in for multiprocessing.Process that never forks."""

    class FakeProcess:
        instances = []
        fail_first = False

        def __init__(self, target=None, args=None, **kwargs):
            self.target = target
            self.args = args
            self.started = False
            self.exitcode = 0
            FakeProcess.instances.append(self)

        def start(self):
            self.started = True
            if FakeProcess.fail_first and len(FakeProcess.instances) == 1:
                self.exitcode = 1

        def join(self):
            pass

    monkeypatch.setattr(run_module, 'Process', FakeProcess)
    return FakeProcess


def _expected_index_dir(conf, sample_type, index_name):
    return os.path.join(conf[sample_type]['index_dir'], sample_type,
                        index_name, 'salmon')


# ---------------------------------------------------------------------------
# Output directory handling
# ---------------------------------------------------------------------------

def test_creates_output_directory_when_missing(monkeypatch, tmp_path):
    args, fingerprint_calls, _ = _install_fakes(monkeypatch, tmp_path)
    assert not os.path.exists(args.out)
    assert args.overwrite is False

    run_module.run(args, [])

    assert os.path.isdir(args.out)
    assert fingerprint_calls[0].output_dir == os.path.abspath(args.out)


def test_existing_output_directory_raises_without_overwrite(monkeypatch,
                                                            tmp_path):
    args, fingerprint_calls, _ = _install_fakes(monkeypatch, tmp_path)
    os.makedirs(args.out)

    with pytest.raises(IOError, match='already exists'):
        run_module.run(args, [])

    # The check happens before any tool is invoked.
    assert fingerprint_calls == []


def test_existing_output_directory_proceeds_with_overwrite(monkeypatch,
                                                           tmp_path):
    args, fingerprint_calls, _ = _install_fakes(
        monkeypatch, tmp_path, overwrite=True)
    os.makedirs(args.out)

    run_module.run(args, [])

    assert os.path.isdir(args.out)
    assert len(fingerprint_calls) == 1


def test_out_none_derives_pisces_directory_from_fastq_dir(monkeypatch,
                                                           tmp_path):
    fq1, fq2 = _fastqs(tmp_path)
    args, fingerprint_calls, _ = _install_fakes(
        monkeypatch, tmp_path, out=None, fq1=fq1, fq2=fq2)

    run_module.run(args, [])

    expected = os.path.join(os.path.dirname(fq1[0]), 'PISCES')
    assert args.out is None
    assert os.path.isdir(expected)
    assert fingerprint_calls[0].output_dir == expected


# ---------------------------------------------------------------------------
# Automatic sample naming
# ---------------------------------------------------------------------------

def test_auto_sample_name_from_fastq_filenames(monkeypatch, tmp_path):
    args, fingerprint_calls, _ = _install_fakes(monkeypatch, tmp_path)
    assert args.name is None
    assert os.path.basename(args.fq1[0]) == 'tumor_S1_R1_001.fastq.gz'

    run_module.run(args, [])

    assert fingerprint_calls[0].sample_name == 'tumor'


# ---------------------------------------------------------------------------
# Library type selection
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('paired,strand,expected_libtype', [
    (True, 99.0, 'ISF'),
    (True, 1.0, 'ISR'),
    (True, 50.0, 'IU'),
    (False, 99.0, 'SF'),
    (False, 1.0, 'SR'),
    (False, 50.0, 'U'),
])
def test_libtype_selection_from_fingerprint(monkeypatch, tmp_path, paired,
                                            strand, expected_libtype):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, strand=strand, species=0.0, paired=paired)

    run_module.run(args, [])

    assert len(salmon_calls) == 1
    assert salmon_calls[0].libtype == expected_libtype


def test_explicit_libtype_overrides_fingerprint(monkeypatch, tmp_path):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, strand=99.0, species=0.0, libtype='ISR')

    run_module.run(args, [])

    assert salmon_calls[0].libtype == 'ISR'


# ---------------------------------------------------------------------------
# Sample type selection
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('species,expected_sample_type', [
    (99.5, 'mouse'),
    (0.5, 'human'),
    (50.0, 'human-mouse'),
])
def test_sample_type_selection_from_fingerprint(monkeypatch, tmp_path,
                                                species, expected_sample_type):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, strand=99.0, species=species)

    run_module.run(args, [])

    assert len(salmon_calls) == 1
    expected = _expected_index_dir(args.conf, expected_sample_type,
                                   'gencode_basic')
    assert salmon_calls[0].index_dir_path == expected
    assert salmon_calls[0].libtype == 'ISF'


def test_mixed_sample_without_human_mouse_config_raises(monkeypatch, tmp_path):
    conf = make_config(tmp_path)
    del conf['human-mouse']
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, strand=99.0, species=50.0, conf=conf)

    with pytest.raises(RuntimeError, match='human-mouse'):
        run_module.run(args, [])

    assert salmon_calls == []


# ---------------------------------------------------------------------------
# Genotyping failure handling
# ---------------------------------------------------------------------------

def test_genotyping_failure_without_overrides_exits_1(monkeypatch, tmp_path):
    args, fingerprint_calls, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, fp_error=RuntimeError('Genotyping failed.'))

    with pytest.raises(SystemExit) as excinfo:
        run_module.run(args, [])

    assert excinfo.value.code == 1
    assert len(fingerprint_calls) == 1
    assert salmon_calls == []


def test_genotyping_failure_with_overrides_proceeds(monkeypatch, tmp_path):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, fp_error=RuntimeError('Genotyping failed.'),
        libtype='SF', sample_type='human')

    run_module.run(args, [])

    assert len(salmon_calls) == 1
    assert salmon_calls[0].libtype == 'SF'
    assert salmon_calls[0].index_dir_path == _expected_index_dir(
        args.conf, 'human', 'gencode_basic')


# ---------------------------------------------------------------------------
# --no-salmon / --no-fastqp / fastqp process orchestration
# ---------------------------------------------------------------------------

def test_no_salmon_skips_run_salmon(monkeypatch, tmp_path):
    args, fingerprint_calls, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, no_salmon=True)

    run_module.run(args, [])

    assert len(fingerprint_calls) == 1
    assert salmon_calls == []


def test_no_fastqp_skips_process(monkeypatch, tmp_path, fake_process):
    args, _, _ = _install_fakes(monkeypatch, tmp_path, no_fastqp=True)

    run_module.run(args, [])

    assert fake_process.instances == []


def test_fastqp_launches_one_process_per_read_file(monkeypatch, tmp_path,
                                                   fake_process):
    fake_qc = lambda *args: None  # noqa: E731
    monkeypatch.setattr(pisces, 'read_level_qc', fake_qc)

    args, fingerprint_calls, _ = _install_fakes(
        monkeypatch, tmp_path, no_fastqp=False)
    run_module.run(args, [])

    output_dir = os.path.abspath(args.out)
    assert len(fake_process.instances) == 2
    first, second = fake_process.instances
    assert first.started and second.started
    assert first.target is fake_qc
    assert second.target is fake_qc
    assert first.args == (args.fq1[0], output_dir, 'tumor_1')
    assert second.args == (args.fq2[0], output_dir, 'tumor_2')


def test_fastqp_nonzero_exit_code_raises(monkeypatch, tmp_path, fake_process):
    monkeypatch.setattr(pisces, 'read_level_qc', lambda *args: None)
    fake_process.fail_first = True

    args, _, _ = _install_fakes(monkeypatch, tmp_path, no_fastqp=False)

    with pytest.raises(RuntimeError, match='first read file'):
        run_module.run(args, [])


# ---------------------------------------------------------------------------
# SRA input
# ---------------------------------------------------------------------------

def test_sra_download_result_is_passed_on(monkeypatch, tmp_path):
    download_calls = []

    def fake_download(accession, output_dir, download_dir):
        download_calls.append((accession, output_dir, download_dir))
        return ('/tmp/a_1.fastq', '/tmp/a_2.fastq')

    monkeypatch.setattr(pisces, 'download_from_sra', fake_download)

    args, fingerprint_calls, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, sra=['SRR1'])
    # Deliberately pass FASTQ args too: the SRA path must ignore them.
    run_module.run(args, [])

    output_dir = os.path.abspath(args.out)
    assert download_calls == [('SRR1', output_dir, output_dir)]
    assert fingerprint_calls[0].fastq_1 == ['/tmp/a_1.fastq']
    assert fingerprint_calls[0].fastq_2 == ['/tmp/a_2.fastq']
    assert salmon_calls[0].fastq_1 == ['/tmp/a_1.fastq']
    assert salmon_calls[0].fastq_2 == ['/tmp/a_2.fastq']
    assert salmon_calls[0].libtype == 'ISF'


# ---------------------------------------------------------------------------
# Explicit sample type / salmon indices
# ---------------------------------------------------------------------------

def test_explicit_sample_type_and_salmon_indices_are_honored(monkeypatch,
                                                             tmp_path):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, strand=99.0, species=0.0,
        sample_type='mouse', salmon_indices=['custom_index'])

    run_module.run(args, [])

    assert len(salmon_calls) == 1
    call = salmon_calls[0]
    assert call.libtype == 'ISF'
    assert call.index_name == 'custom_index'
    assert call.index_dir_path == _expected_index_dir(
        args.conf, 'mouse', 'custom_index')


def test_salmon_args_and_bias_toggles_are_forwarded(monkeypatch, tmp_path):
    args, _, salmon_calls = _install_fakes(
        monkeypatch, tmp_path, salmon_args='--numBootstraps 20',
        no_seq_bias=True, no_gc_bias=True, no_dump_eq=True)
    run_module.run(args, [])
    assert len(salmon_calls) == 1
    call = salmon_calls[0]
    assert call.salmon_args == '--numBootstraps 20'
    assert call.seq_bias is False
    assert call.gc_bias is False
    assert call.dump_eq is False
