"""Unit tests for the helpers in pisces/__init__.py.

Everything here runs in-process: salmon, samtools and fastqp are replaced by
tiny fakes, so no external binaries, R, or network access are required.
"""

import io
import os
import shlex
import tarfile

import pytest

import pisces


# ---------------------------------------------------------------------------
# long_substr
# ---------------------------------------------------------------------------

def test_long_substr_common_prefix_of_read_files():
    substr = pisces.long_substr(['/a/tumor_R1.fq', '/a/tumor_R2.fq'])
    # The longest common substring is the shared path/name prefix; run() then
    # trims it down to the sample name ("tumor", see the next test).
    assert substr == '/a/tumor_R'
    assert 'tumor' in substr


def test_long_substr_empty_and_single_inputs_are_safe():
    assert pisces.long_substr([]) == ''
    assert pisces.long_substr(['only_one.fq']) == ''
    assert pisces.long_substr(['', 'abc']) == ''


def test_long_substr_drives_auto_sample_naming_used_by_run():
    fastqs = (
        '/x/tumor_S1_R1_001.fastq.gz',
        '/x/tumor_S1_R2_001.fastq.gz',
    )
    # This is exactly how pisces.run.run() derives the default sample name.
    sample_name = pisces.long_substr(fastqs).split('/')[-1].split('_')[0]
    assert sample_name == 'tumor'


# ---------------------------------------------------------------------------
# sra_valid_accession
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('accession,expected', [
    ('SRR1234567', True),
    ('SRR0000001', True),
    ('SRR123', False),          # too short
    ('SRR12345678', False),     # too long
    ('ERR1234567', False),      # wrong prefix
    ('srr1234567', False),      # prefix is case sensitive
    ('', False),
])
def test_sra_valid_accession(accession, expected):
    assert pisces.sra_valid_accession(accession) is expected


# ---------------------------------------------------------------------------
# format_salmon_command
# ---------------------------------------------------------------------------

@pytest.fixture
def fake_salmon_binary(monkeypatch):
    """Make find_salmon_binary resolve without a real salmon installation."""
    requested_data_dirs = []

    def fake_find(data_dir):
        requested_data_dirs.append(data_dir)
        return '/opt/salmon'

    monkeypatch.setattr(pisces, 'find_salmon_binary', fake_find)
    return requested_data_dirs


def test_format_salmon_command_paired_end(fake_salmon_binary):
    command = pisces.format_salmon_command(
        'ISF', 4, '/indexes/human', '/out', ['/reads/r1.fq.gz'],
        ['/reads/r2.fq.gz'], '/data', False)
    tokens = shlex.split(command)

    assert tokens == [
        '/opt/salmon', '--no-version-check', 'quant', '-q',
        '--index', '/indexes/human',
        '--libType', 'ISF',
        '--mates1', '/reads/r1.fq.gz',
        '--mates2', '/reads/r2.fq.gz',
        '--output', '/out',
        '--threads', '4',
        '--seqBias', '--gcBias', '--validateMappings', '--dumpEq',
    ]
    assert '--writeMappings' not in tokens
    assert fake_salmon_binary == ['/data']


def test_format_salmon_command_single_end(fake_salmon_binary):
    command = pisces.format_salmon_command(
        'U', 2, '/indexes/mouse', '/out', ['/reads/r1.fq.gz'], None, '/data',
        False)
    tokens = shlex.split(command)

    assert tokens == [
        '/opt/salmon', '--no-version-check', 'quant', '-q',
        '--index', '/indexes/mouse',
        '--libType', 'U',
        '-r', '/reads/r1.fq.gz',
        '--output', '/out',
        '--threads', '2',
        '--seqBias', '--gcBias', '--validateMappings', '--dumpEq',
    ]
    # A single-end library must never be passed the paired-end flags.
    assert '--mates1' not in tokens
    assert '--mates2' not in tokens


def test_format_salmon_command_make_bam_appends_samtools_pipeline(
        fake_salmon_binary):
    command = pisces.format_salmon_command(
        'ISF', 4, '/indexes/human', '/out', ['/reads/r1.fq.gz'],
        ['/reads/r2.fq.gz'], '/data', True)
    tokens = shlex.split(command)

    assert '--writeMappings' in tokens
    pipeline = tokens[tokens.index('--writeMappings'):]
    assert pipeline == [
        '--writeMappings',
        '|', 'samtools', 'view', '-Sb', '-',
        '|', 'samtools', 'sort', '-T', os.path.join('/out', 'sort.tmp'),
        '-o', '-', '>', os.path.join('/out', 'mapped.bam'),
    ]


# ---------------------------------------------------------------------------
# read_level_qc
# ---------------------------------------------------------------------------

def test_read_level_qc_builds_fastqp_arguments(monkeypatch, tmp_path):
    fastqp_cli = pytest.importorskip('fastqp.cli')

    calls = []
    monkeypatch.setattr(fastqp_cli, 'run', lambda arguments: calls.append(arguments))

    output_dir = str(tmp_path / 'out')
    fastq = str(tmp_path / 'tumor_1.fastq.gz')

    pisces.read_level_qc(fastq, output_dir, 'tumor_1')

    # The import inside read_level_qc resolves to the patched attribute, so
    # fastqp's real run() (and therefore real data) is never used.
    assert len(calls) == 1
    arguments = calls[0]

    assert arguments['input'] == fastq
    assert arguments['output'] == os.path.join(output_dir, 'tumor_1_fastqp')
    assert arguments['text'] == os.path.join(output_dir, 'tumor_1_fastqp.txt')
    assert arguments['name'] == 'tumor_1'

    # Defaults that downstream QC reports rely on.
    assert arguments['kmer'] == 5
    assert arguments['median_qual'] == 20
    assert arguments['median-qual'] == 30
    assert arguments['nreads'] == 2000000
    assert arguments['base_probs'] == '0.25,0.25,0.25,0.25,0.1'
    assert arguments['quiet'] is False
    assert arguments['binsize'] is False
    assert arguments['type'] is None
    assert arguments['leftlimit'] == 1
    assert arguments['rightlimit'] == -1
    assert arguments['aligned_only'] is False
    assert arguments['unaligned_only'] is False
    assert arguments['count_duplicates'] is False


# ---------------------------------------------------------------------------
# install_salmon (URL selection + extraction, with an in-memory tarball)
# ---------------------------------------------------------------------------

def _salmon_tarball():
    """Build a tiny .tar.bz2 in memory with a fake salmon binary."""
    buffer = io.BytesIO()
    payload = b'#!/bin/sh\necho fake salmon\n'
    with tarfile.open(fileobj=buffer, mode='w:bz2') as archive:
        info = tarfile.TarInfo('bin/salmon')
        info.size = len(payload)
        archive.addfile(info, io.BytesIO(payload))
    return buffer.getvalue()


class _FakeResponse:
    def __init__(self, content):
        self.content = content

    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        return False


@pytest.mark.parametrize('system,url_fragment', [
    ('Linux', 'linux-64'),
    ('Darwin', 'osx-64'),
])
def test_install_salmon_selects_platform_url(monkeypatch, tmp_path, system,
                                             url_fragment):
    import requests

    content = _salmon_tarball()
    requested = []

    def fake_get(url, allow_redirects=False):
        requested.append((url, allow_redirects))
        return _FakeResponse(content)

    monkeypatch.setattr(requests, 'get', fake_get)
    monkeypatch.setattr(pisces.platform, 'system', lambda: system)
    # Keep rmtree/extractall away from the real bundled redist directory.
    monkeypatch.setattr(pisces, 'find_data_directory', lambda: str(tmp_path))

    pisces.install_salmon()

    assert len(requested) == 1
    url, allow_redirects = requested[0]
    assert url.startswith('https://anaconda.org/bioconda/salmon/')
    assert url_fragment in url
    assert allow_redirects is True

    extracted = tmp_path / 'redist' / 'salmon' / 'bin' / 'salmon'
    assert extracted.read_bytes() == b'#!/bin/sh\necho fake salmon\n'


def test_format_salmon_command_salmon_args_and_bias_toggles(fake_salmon_binary):
    command = pisces.format_salmon_command(
        'ISF', 4, '/indexes/human', '/out', ['/reads/r1.fq.gz'],
        ['/reads/r2.fq.gz'], '/data', False,
        salmon_args='--numBootstraps 20 --fldMean 250',
        seq_bias=False, gc_bias=False, dump_eq=False)
    tokens = shlex.split(command)

    assert '--numBootstraps' in tokens
    assert tokens[tokens.index('--numBootstraps') + 1] == '20'
    assert '--fldMean' in tokens
    assert '--seqBias' not in tokens
    assert '--gcBias' not in tokens
    assert '--dumpEq' not in tokens
    assert '--validateMappings' in tokens


def test_format_salmon_command_salmon_args_accepts_list(fake_salmon_binary):
    command = pisces.format_salmon_command(
        'ISF', 4, '/indexes/human', '/out', ['/reads/r1.fq.gz'],
        ['/reads/r2.fq.gz'], '/data', False,
        salmon_args=['--numGibbsSamples', '20'])
    tokens = shlex.split(command)

    assert tokens[-2:] == ['--numGibbsSamples', '20']
