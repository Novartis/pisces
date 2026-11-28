"""Integration test for pisces index building using tiny local fixtures.

Only salmon is faked; gffutils, pyfaidx and the annotation/FASTA construction
are exercised for real, so this covers index.py without a pipeline install.
"""

import json
import os
from types import SimpleNamespace

import pisces.index


GTF = """chr1\ttest\tgene\t1\t200\t.\t+\t.\tgene_id "G1"; gene_name "Gene1"; gene_type "protein_coding";
chr1\ttest\ttranscript\t1\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\ttest\texon\t151\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
"""


def _write_fixtures(tmp_path):
    gtf = tmp_path / 'annotation.gtf'
    gtf.write_text(GTF)
    fasta = tmp_path / 'genome.fa'
    fasta.write_text('>chr1\n' + 'ACGT' * 50 + '\n')
    return str(gtf), str(fasta)


def _write_fake_salmon(tmp_path):
    log = tmp_path / 'salmon_invocation.txt'
    script = tmp_path / 'fake_salmon'
    script.write_text('#!/bin/sh\necho "$@" > %s\nexit 0\n' % log)
    os.chmod(str(script), 0o755)
    return str(script), log


def _config(tmp_path, gtf, fasta):
    return {
        'human': {
            'downloads': str(tmp_path / 'downloads'),
            'index_dir': str(tmp_path / 'indexes'),
            'default': 'tiny',
            'index': {
                'tiny': {
                    'gtfs': [gtf],
                    'fastas': [fasta],
                    'extra_fastas': [],
                    'options': {
                        '-k': 7,
                        'infer_features': False,
                        'infer_dialect': True,
                        'gtf_name_tag': 'gene_name',
                        'gtf_type_tag': 'gene_type',
                        'masked': False,
                    },
                }
            },
        }
    }


def _build(tmp_path, monkeypatch, overwrite=False, indices=None):
    gtf, fasta = _write_fixtures(tmp_path)
    salmon_bin, salmon_log = _write_fake_salmon(tmp_path)
    monkeypatch.setattr(pisces.index, 'find_salmon_binary',
                        lambda data_dir: salmon_bin)
    args = SimpleNamespace(
        conf=_config(tmp_path, gtf, fasta),
        indices=indices,
        overwrite=overwrite,
        threads=1,
        debug=False,
    )
    pisces.index.build_index(args, [])
    return tmp_path / 'indexes' / 'human' / 'tiny', salmon_log


def test_build_index_creates_annotation_and_salmon_index(tmp_path, monkeypatch):
    index_dir, salmon_log = _build(tmp_path, monkeypatch)

    assert (index_dir / 'salmon').is_dir()
    assert (index_dir / 'transcripts').is_dir()

    annotation = index_dir / 'genome.fa_gene_annotation.txt'
    assert annotation.exists()
    rows = [line.rstrip('\n').split('\t') for line in annotation.read_text().splitlines()]
    assert len(rows) == 1
    gene_id, biotype, symbol, chrom, start, stop, length, frac_masked = rows[0]
    assert gene_id == 'G1'
    assert biotype == 'protein_coding'
    assert symbol == 'Gene1'
    assert chrom == 'chr1'
    assert (start, stop) == ('1', '200')
    assert length == '150'  # two exons: 100 + 50
    assert float(frac_masked) == 0.0

    gene2tx = index_dir / 'genome.fa_transcripts_to_genes.txt'
    assert gene2tx.read_text().split('\n')[0] == 'T1\tG1'

    transcripts = (index_dir / 'transcripts' / 'transcripts.fa').read_text()
    assert '>T1' in transcripts
    assert '>intronic_G1' in transcripts
    assert '>intergene_chr1_' in transcripts

    invocation = salmon_log.read_text()
    assert 'index' in invocation
    assert '-k 7' in invocation
    assert str(index_dir / 'salmon') in invocation


def test_build_index_overwrites_existing(tmp_path, monkeypatch):
    index_dir, _ = _build(tmp_path, monkeypatch)
    annotation = index_dir / 'genome.fa_gene_annotation.txt'
    original = annotation.read_text()
    annotation.write_text('stale\n')

    _build(tmp_path, monkeypatch, overwrite=True)
    assert annotation.read_text() == original


def test_build_index_skips_existing_without_overwrite(tmp_path, monkeypatch):
    index_dir, _ = _build(tmp_path, monkeypatch)
    annotation = index_dir / 'genome.fa_gene_annotation.txt'
    annotation.write_text('unchanged\n')

    _build(tmp_path, monkeypatch, overwrite=False)
    assert annotation.read_text() == 'unchanged\n'


def test_build_index_honours_index_filter(tmp_path, monkeypatch):
    gtf, fasta = _write_fixtures(tmp_path)
    salmon_bin, _ = _write_fake_salmon(tmp_path)
    monkeypatch.setattr(pisces.index, 'find_salmon_binary',
                        lambda data_dir: salmon_bin)
    args = SimpleNamespace(
        conf=_config(tmp_path, gtf, fasta),
        indices='some_other_index',
        overwrite=False,
        threads=1,
        debug=False,
    )
    pisces.index.build_index(args, [])
    assert not (tmp_path / 'indexes' / 'human' / 'tiny').exists()
