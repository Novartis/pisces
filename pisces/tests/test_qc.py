"""Tests for QC aggregation in ``pisces/qc.py``.

``qc_table()`` only walks directories for per-sample fingerprint/contamination
files and then shells out to the bundled pure-python
``create_sample_sets_stripped.py`` helper.  No salmon, R, DRMAA or network is
involved.
"""

import csv
import logging
from types import SimpleNamespace

import pytest

import pisces.qc


# Eight shared autosomal SNPs with GT:GQ calls.  Both fake samples are given
# identical calls so the crosscheck helper emits pair rows even for a small
# overlap; PISCES passes a hugely permissive score cutoff (-99999999).
RECORDS = [
    ('1', 100000, 'A', 'G', '0/1'),
    ('1', 200000, 'C', 'T', '0/0'),
    ('1', 300000, 'G', 'A', '1/1'),
    ('2', 400000, 'T', 'C', '0/1'),
    ('2', 500000, 'A', 'C', '0/0'),
    ('3', 600000, 'C', 'G', '1/1'),
    ('3', 700000, 'G', 'T', '0/1'),
    ('4', 800000, 'T', 'A', '0/0'),
]


def _make_run_dir(tmp_path, make_vcf, name, index, pct=True):
    run_dir = tmp_path / name
    run_dir.mkdir()
    make_vcf(RECORDS,
             name='%s/S%d.fastq_fingerprint.vcf' % (name, index),
             sample_name='S%d' % index)
    if pct:
        (run_dir / ('S%d.pct_human_mouse' % index)).write_text(
            'total\t0.99\t0.01\n')
    return run_dir


def _write_metadata(tmp_path, directories, name='metadata.csv'):
    metadata_path = tmp_path / name
    with open(metadata_path, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['Directory', 'SampleID'])
        for index, directory in enumerate(directories):
            writer.writerow([directory, 'Sample%d' % (index + 1)])
    return metadata_path


def _args(metadata_path, fingerprint=None, directories=()):
    return SimpleNamespace(
        metadata=open(metadata_path),
        directories=list(directories),
        fingerprint=fingerprint,
        tab=None,
        tall=None,
    )


def _call(args):
    try:
        with pytest.warns(DeprecationWarning):
            return pisces.qc.qc_table(args, [])
    finally:
        args.metadata.close()


def test_qc_table_writes_fingerprint_file(tmp_path, make_vcf):
    run1 = _make_run_dir(tmp_path, make_vcf, 'run1', 1)
    run2 = _make_run_dir(tmp_path, make_vcf, 'run2', 2)
    metadata_path = _write_metadata(tmp_path, [run1, run2])
    fingerprint = tmp_path / 'fingerprint.txt'

    _call(_args(metadata_path, fingerprint=str(fingerprint)))

    assert fingerprint.is_file()
    lines = fingerprint.read_text().splitlines()
    assert lines, 'fingerprint file should at least contain a header'
    header = lines[0].split('\t')
    assert header[:3] == ['Sample1', 'Sample2', 'p_same']
    # The helper emits one row per (ordered) pair member, so two samples with
    # eight overlapping SNPs must produce at least one comparison row.
    assert len(lines) > 1
    assert all(len(line.split('\t')) == 12 for line in lines[1:])
    body = '\n'.join(lines[1:])
    assert 'Sample1' in body
    assert 'Sample2' in body


def test_qc_table_with_no_samples_writes_nothing(tmp_path, caplog):
    empty_dir = tmp_path / 'empty'
    empty_dir.mkdir()
    metadata_path = _write_metadata(tmp_path, [empty_dir])
    fingerprint = tmp_path / 'fingerprint.txt'

    with caplog.at_level(logging.INFO):
        result = _call(_args(metadata_path))

    assert result is None
    assert not fingerprint.exists()
    assert 'Found 0 samples' in caplog.text


def test_qc_table_with_no_samples_and_fingerprint_requested_raises(
        tmp_path):
    empty_dir = tmp_path / 'empty'
    empty_dir.mkdir()
    metadata_path = _write_metadata(tmp_path, [empty_dir])
    fingerprint = tmp_path / 'fingerprint.txt'

    # Observed behaviour: with no VCFs to compare, the crosscheck helper exits
    # non-zero ("at least one vcf file is required") and qc_table() re-raises.
    with pytest.raises(RuntimeError, match='Fingerprinting failed'):
        _call(_args(metadata_path, fingerprint=str(fingerprint)))

    assert not fingerprint.exists()


def test_qc_table_skips_directory_with_vcf_but_no_pct_file(tmp_path, make_vcf,
                                                           caplog):
    run_dir = _make_run_dir(tmp_path, make_vcf, 'run1', 1, pct=False)
    metadata_path = _write_metadata(tmp_path, [run_dir])
    fingerprint = tmp_path / 'fingerprint.txt'

    with caplog.at_level(logging.INFO):
        result = _call(_args(metadata_path))

    # A run directory missing pct_human_mouse is ignored rather than raising.
    assert result is None
    assert not fingerprint.exists()
    assert 'Found 0 samples' in caplog.text
