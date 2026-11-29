"""Shared fixtures/helpers for the PISCES unit and integration tests.

These helpers deliberately use only local files and in-process fakes so the
bulk of the suite can run without salmon, R/Bioconductor, a network connection,
or a DRMAA cluster.
"""

import gzip
import importlib.util
import os
from types import SimpleNamespace

import pytest

import pisces

# Derive paths from the test file location rather than the imported package:
# under tox the installed package lives in site-packages, but the repository
# fixtures (docsource/analysis) must still be found.
TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
PACKAGE_DIR = os.path.dirname(TESTS_DIR)
DATA_DIR = os.path.join(PACKAGE_DIR, 'data')
SCRIPTS_DIR = os.path.join(PACKAGE_DIR, 'scripts')
REPO_ROOT = os.path.dirname(PACKAGE_DIR)
ANALYSIS_DIR = os.path.join(REPO_ROOT, 'docsource', 'analysis')


def load_script(name):
    """Import one of the command-line scripts under pisces/scripts."""
    path = os.path.join(SCRIPTS_DIR, name + '.py')
    spec = importlib.util.spec_from_file_location('pisces_scripts_' + name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def panel_rows():
    with open(os.path.join(DATA_DIR, 'fp_kmers.txt')) as handle:
        return [line.split() for line in handle if line.strip()]


def write_fastq_gz(path, sequences):
    """Write a gzipped FASTQ with the given read sequences."""
    with gzip.open(path, 'wt') as handle:
        for index, sequence in enumerate(sequences):
            handle.write('@read%d\n%s\n+\n%s\n' % (index, sequence, 'I' * len(sequence)))
    return str(path)


def write_vcf(path, records, sample_name='S1', quality=40, filter_value='PASS'):
    """Write a minimal single-sample VCF.

    records is a list of (chrom, pos, ref, alt, genotype) tuples.
    """
    lines = [
        '##fileformat=VCFv4.1',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + sample_name,
    ]
    for chrom, position, ref, alt, genotype in records:
        lines.append('\t'.join([
            str(chrom), str(position), '.', ref, alt, '50', filter_value, '.',
            'GT:GQ', '%s:%d' % (genotype, quality),
        ]))
    with open(path, 'w') as handle:
        handle.write('\n'.join(lines) + '\n')
    return str(path)


def make_config(tmp_path):
    """A config dict shaped like pisces/config.json, pointing at tmp dirs."""
    index_dir = str(tmp_path / 'indexes')
    downloads = str(tmp_path / 'downloads')

    def species(name):
        return {
            'downloads': downloads,
            'index_dir': index_dir,
            'default': 'gencode_basic',
            'index': {'gencode_basic': {'options': {}}},
        }

    return {'human': species('human'),
            'mouse': species('mouse'),
            'human-mouse': species('human-mouse')}


def make_run_args(tmp_path, **overrides):
    """Build an argparse-like namespace for pisces.run.run().

    External tools are not needed: tests monkeypatch fingerprint_sample,
    run_salmon and read_level_qc. Missing FASTQ paths are created as empty
    files because run() derives the output directory from them.
    """
    fq1 = overrides.pop('fq1', [str(tmp_path / 'tumor_S1_R1_001.fastq.gz')])
    fq2 = overrides.pop('fq2', [str(tmp_path / 'tumor_S1_R2_001.fastq.gz')])
    args = SimpleNamespace(
        fq1=fq1,
        fq2=fq2,
        out=overrides.pop('out', str(tmp_path / 'output')),
        overwrite=False,
        debug=False,
        name=overrides.pop('name', None),
        sra=None,
        sra_enc_dir=None,
        no_fastqp=True,
        no_salmon=True,
        no_vcf=True,
        scratch_dir=None,
        sample_type=None,
        libtype=None,
        salmon_indices=None,
        salmon_args=None,
        no_seq_bias=False,
        no_gc_bias=False,
        no_dump_eq=False,
        threads=1,
        make_bam=False,
        config=overrides.pop('config', str(tmp_path / 'config.json')),
        conf=overrides.pop('conf', make_config(tmp_path)),
        func=lambda *args, **kwargs: None,
    )
    for key, value in overrides.items():
        setattr(args, key, value)

    for fastq in list(args.fq1 or []) + list(args.fq2 or []):
        parent = os.path.dirname(os.path.abspath(fastq))
        os.makedirs(parent, exist_ok=True)
        if not os.path.exists(fastq):
            open(fastq, 'w').close()
    return args


@pytest.fixture(autouse=True)
def _isolated_working_directory(tmp_path, monkeypatch):
    """Run each test in a throwaway cwd.

    argparse ``FileType`` defaults (e.g. QC.table.txt) open files relative to
    the cwd when the parser is built, so without this the tests would litter
    the repository root.
    """
    monkeypatch.chdir(tmp_path)


@pytest.fixture
def config(tmp_path):
    return make_config(tmp_path)


@pytest.fixture
def run_args(tmp_path):
    return make_run_args(tmp_path)


@pytest.fixture
def fp_panel():
    return panel_rows()


@pytest.fixture
def analysis_dir():
    return ANALYSIS_DIR


@pytest.fixture
def script_loader():
    return load_script


@pytest.fixture
def make_fastq(tmp_path):
    def _make_fastq(sequences, name='reads.fastq.gz'):
        return write_fastq_gz(tmp_path / name, sequences)
    return _make_fastq


@pytest.fixture
def make_vcf(tmp_path):
    def _make_vcf(records, name='sample.vcf', **kwargs):
        return write_vcf(tmp_path / name, records, **kwargs)
    return _make_vcf
