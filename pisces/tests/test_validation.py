"""Tests for the reduced-manuscript validation harness (no network needed)."""

import gzip
import importlib.util
import math
import os

import pandas as pd

from conftest import REPO_ROOT

VALIDATION_DIR = os.path.join(REPO_ROOT, 'validation')


def _load(name):
    spec = importlib.util.spec_from_file_location(
        'pisces_validation_' + name, os.path.join(VALIDATION_DIR, name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


prepare = _load('prepare_validation')
compare = _load('compare_results')


def test_select_samples_uses_balanced_design(analysis_dir):
    metadata_exp = prepare.read_csv(os.path.join(str(analysis_dir),
                                                 'metadata_exp.csv'))
    metadata_full = prepare.read_csv(os.path.join(str(analysis_dir),
                                                  'metadata.csv'))
    samples = prepare.select_samples(metadata_exp, metadata_full)

    de = [sample for sample in samples if sample['role'] == 'de']
    fingerprint = [sample for sample in samples
                   if sample['role'] == 'fingerprint']
    assert len(de) == 8
    assert len(fingerprint) == 2
    assert {sample['sample_id'] for sample in fingerprint} == {
        'GSM2392582', 'GSM2392583'}
    groups = {}
    for sample in de:
        groups.setdefault((sample['treatment'], sample['genotype']),
                          []).append(sample['sample_id'])
    assert len(groups) == 4
    assert all(len(ids) == 2 for ids in groups.values())
    assert all(sample['sra'].startswith('SRR') for sample in samples)


def test_select_samples_quick_subset(analysis_dir):
    metadata_exp = prepare.read_csv(os.path.join(str(analysis_dir),
                                                 'metadata_exp.csv'))
    metadata_full = prepare.read_csv(os.path.join(str(analysis_dir),
                                                  'metadata.csv'))
    samples = prepare.select_samples(metadata_exp, metadata_full, quick=True)
    assert len(samples) == 6
    assert all(sample['role'] == 'de' for sample in samples)
    assert all(sample['treatment'] == 'Vehicle' for sample in samples)
    assert {sample['genotype'] for sample in samples} == {
        'Wildtype', 'D538G', 'Y537S'}

    small = prepare.select_samples(metadata_exp, metadata_full, quick=True,
                                   quick_count=2)
    assert len(small) == 4
    assert {sample['genotype'] for sample in small} == {'Wildtype', 'D538G'}


def test_parse_ena_fastqs():
    tsv = (
        'run_accession\tfastq_ftp\tfastq_bytes\tlibrary_layout\n'
        'SRR1\tftp.ebi.ac.uk/a_1.fastq.gz;ftp.ebi.ac.uk/a_2.fastq.gz\t'
        '100;200\tPAIRED\n')
    urls, sizes, layout = prepare.parse_ena_fastqs(tsv)
    assert urls == ['https://ftp.ebi.ac.uk/a_1.fastq.gz',
                    'https://ftp.ebi.ac.uk/a_2.fastq.gz']
    assert sizes == [100, 200]
    assert layout == 'PAIRED'


def test_write_outputs_writes_pipeline_inputs(tmp_path):
    samples = [
        {'sample_id': 'GSM1', 'sra': 'SRR1', 'role': 'de',
         'treatment': 'Vehicle', 'genotype': 'Wildtype',
         'fastq1': 'https://example/1_1.fastq.gz',
         'fastq2': 'https://example/1_2.fastq.gz', 'bytes1': 1, 'bytes2': 2},
        {'sample_id': 'GSM2', 'sra': 'SRR2', 'role': 'fingerprint',
         'treatment': 'Vehicle', 'genotype': 'Wildtype',
         'fastq1': 'https://example/2_1.fastq.gz',
         'fastq2': 'https://example/2_2.fastq.gz', 'bytes1': 1, 'bytes2': 2},
    ]
    work = tmp_path / 'work'
    prepare.write_outputs(samples, str(work), '/manuscript', '/work')

    assert (work / 'samples.tsv').is_file()
    metadata = pd.read_csv(work / 'metadata_de.csv')
    assert list(metadata.columns) == ['Directory', 'SRA', 'SampleID',
                                      'Treatment', 'Genotype']
    assert len(metadata) == 1
    assert metadata.loc[0, 'Directory'] == '/work/runs/GSM1'
    assert (work / 'metadata_qc.csv').read_text().count('\n') == 3
    contrasts = (work / 'contrasts_de.csv').read_text().strip()
    assert contrasts == 'Genotype,D538G,Wildtype'
    import json
    with open(work / 'config.json') as handle:
        config = json.load(handle)
    assert config['human']['index_dir'] == '/work/index'
    assert config['human']['index']['gencode_basic']['options']['-k'] == 31


def _write_fingerprint(path, rows):
    lines = ['Sample1\tSample2\tp_same']
    lines += ['%s.%s\t%s.%s\t%0.1f' % (first, first, second, second, score)
              for first, second, score in rows]
    with open(path, 'w') as handle:
        handle.write('\n'.join(lines) + '\n')


def test_compare_fingerprints_detects_clustering(tmp_path, monkeypatch):
    mcf7 = ['GSM1', 'GSM2']
    t47d = ['GSM3']
    manuscript = tmp_path / 'manuscript.txt'
    _write_fingerprint(manuscript, [
        ('GSM1', 'GSM2', 50.0), ('GSM1', 'GSM3', -160.0),
        ('GSM2', 'GSM3', -150.0), ('GSM1', 'GSM1', 70.0),
    ])
    generated = tmp_path / 'fingerprint.txt'
    _write_fingerprint(generated, [
        ('GSM1', 'GSM2', 48.0), ('GSM1', 'GSM3', -155.0),
        ('GSM2', 'GSM3', -145.0), ('GSM2', 'GSM2', 65.0),
    ])

    monkeypatch.setattr(compare, 'FINGERPRINT_MIN_OVERLAP', 3)
    metrics = compare.compare_fingerprints(str(generated), str(manuscript),
                                           mcf7, t47d)
    assert metrics['overlapping_pairs'] == 3
    assert metrics['rank_correlation'] > 0.9
    assert metrics['separation'] > 100
    assert metrics['pass'] is True


def test_compare_de_correlates_with_published_table(tmp_path):
    published = tmp_path / 'published.csv'
    published.write_text(
        'Gene name (ENSEMBL),Hugo,Fold Change,Adjusted p-value\n'
        'ENSG1,A,2.0,0.001\nENSG2,B,0.5,0.02\n'
        'ENSG3,C,1.0,0.5\nENSG4,D,4.0,0.0001\n')
    generated = tmp_path / 'tidy.txt'
    rows = [
        ('D538G vs Wildtype', 'ENSG1.1', math.log2(2.0)),
        ('D538G vs Wildtype', 'ENSG2.2', math.log2(0.5)),
        ('D538G vs Wildtype', 'ENSG3.3', 0.0),
        ('D538G vs Wildtype', 'ENSG4.4', math.log2(4.0)),
    ]
    header = 'Contrast\tgene_id\tlog10p\tlog2fc\tbaseMean\tlog2fcSE\tstat\n'
    body = ''.join('%s\t%s\t%f\t%f\t1\t0.1\t1\n' % (contrast, gene, 1.0, log2fc)
                   for contrast, gene, log2fc in rows)
    generated.write_text(header + body)

    metrics = compare.compare_de(str(generated), str(published))
    assert metrics['merged_genes'] == 4
    assert metrics['rank_correlation_significant'] > 0.9
    assert metrics['sign_concordance'] == 1.0


def test_compare_de_returns_fail_for_no_overlap(tmp_path):
    published = tmp_path / 'published.csv'
    published.write_text(
        'Gene name (ENSEMBL),Hugo,Fold Change,Adjusted p-value\n'
        'ENSGX,A,2.0,0.001\n')
    generated = tmp_path / 'tidy.txt'
    generated.write_text(
        'Contrast\tgene_id\tlog10p\tlog2fc\tbaseMean\tlog2fcSE\tstat\n'
        'D538G vs Wildtype\tENSGY.1\t1.0\t1.0\t1\t0.1\t1\n')

    metrics = compare.compare_de(str(generated), str(published))
    assert metrics['merged_genes'] == 0
    assert metrics['pass'] is False


def test_download_split_range():
    download = _load('download_fastq')
    assert download.split_range(10, 4) == [(0, 2), (3, 5), (6, 8), (9, 9)]
    assert download.split_range(10, 2) == [(0, 4), (5, 9)]
    assert download.split_range(3, 4) == [(0, 0), (1, 1), (2, 2)]
    assert download.split_range(10, 1) == [(0, 9)]


def test_trim_fastq_keeps_complete_records(tmp_path):
    trim = _load('trim_fastq')
    source = tmp_path / 'in.fastq.gz'
    with gzip.open(source, 'wt') as handle:
        for index in range(3):
            handle.write('@read%d\nACGT\n+\nIIII\n' % index)
    output = tmp_path / 'out.fastq.gz'

    written, truncated = trim.trim(str(source), str(output), 2)
    assert written == 2
    assert truncated is False
    assert len(gzip.open(output, 'rt').read().splitlines()) == 8


def test_trim_fastq_handles_truncated_gzip(tmp_path):
    trim = _load('trim_fastq')
    source = tmp_path / 'full.fastq.gz'
    with gzip.open(source, 'wt') as handle:
        for index in range(10):
            handle.write('@read%d\nACGTACGTACGT\n+\nIIIIIIIIIIII\n' % index)
    raw = source.read_bytes()
    truncated_path = tmp_path / 'truncated.fastq.gz'
    truncated_path.write_bytes(raw[:len(raw) // 2])

    output = tmp_path / 'out.fastq.gz'
    written, truncated = trim.trim(str(truncated_path), str(output), 10)
    assert 0 < written < 10
    assert truncated is True


def test_r_dependencies_are_installed_not_hydrated():
    with open(os.path.join(REPO_ROOT, 'pisces', 'R',
                           'set_up_dependencies.R')) as handle:
        text = handle.read()
    assert 'renv::install(packages)' in text
    assert 'renv::hydrate(packages' not in text


def test_r_script_does_not_activate_stale_renv():
    with open(os.path.join(REPO_ROOT, 'pisces', 'R',
                           'make_expression_matrix.R')) as handle:
        text = handle.read()
    assert 'source("renv/activate.R")' not in text
