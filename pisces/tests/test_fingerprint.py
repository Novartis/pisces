"""End-to-end tests for pisces.fingerprint_sample() with synthetic FASTQs.

These tests exercise the real zgrep -> k-mer counting -> fingerprint VCF/stats
pipeline, but only need zgrep and a Python interpreter: no salmon, no R and no
network access are involved.
"""

import os
import shutil
from types import SimpleNamespace

import pytest

import pisces

DATA_DIR = pisces.find_data_directory()

needs_zgrep = pytest.mark.skipif(
    shutil.which('zgrep') is None, reason="zgrep is not installed")


def _fingerprint(tmp_path, fastq1, fastq2=None, no_vcf=False, sample='sample'):
    """Run fingerprint_sample() into tmp_path/output and return its results."""
    output_dir = tmp_path / 'output'
    output_dir.mkdir(exist_ok=True)
    args = SimpleNamespace(no_vcf=no_vcf)
    result = pisces.fingerprint_sample(
        args, fastq1, fastq2, DATA_DIR, str(output_dir), sample)
    return result, output_dir


def _vcf_records(path):
    return [line.split('\t') for line in path.read_text().splitlines()
            if line and not line.startswith('#')]


def _stats_lines(path):
    assert path.is_file(), "stats file %s was not written" % path
    return path.read_text().splitlines()


@needs_zgrep
def test_single_end_fingerprint_vcf_and_stats(tmp_path, fp_panel, make_fastq):
    """One read per panel k-mer yields a 50/50 human/mouse, 50/50 strand call."""
    fastq = make_fastq([row[0] for row in fp_panel], name='R1.fastq.gz')

    result, output_dir = _fingerprint(tmp_path, [fastq])

    assert isinstance(result, tuple) and len(result) == 2
    strand, species = result
    assert isinstance(strand, float) and isinstance(species, float)
    assert strand == pytest.approx(50.0, abs=0.1)
    assert species == pytest.approx(50.0, abs=0.1)

    vcf = output_dir / 'sample.fastq_fingerprint.vcf'
    assert vcf.is_file()
    text = vcf.read_text()
    assert '##contig=<ID=1,length=248956422>' in text
    assert '##reference=GRCh38' in text
    records = _vcf_records(vcf)
    assert len(records) == 226
    assert all(len(record) == 10 for record in records)

    stats = _stats_lines(output_dir / 'sample.pct_human_mouse')
    assert 'Human reads: 8' in stats
    assert 'Mouse reads: 8' in stats
    assert 'Percent mouse: 50.00' in stats
    assert 'First read sense: 4' in stats
    assert 'First read antisense: 4' in stats
    assert 'Percent first read sense strand: 50.00' in stats
    assert any('>95% indicates first read is sense strand' in line
               for line in stats)


@needs_zgrep
def test_no_vcf_still_writes_stats_and_returns_values(tmp_path, fp_panel,
                                                     make_fastq):
    """--no-vcf skips the VCF but still reports strand/species percentages."""
    fastq = make_fastq([row[0] for row in fp_panel], name='R1.fastq.gz')

    strand, species = _fingerprint(tmp_path, [fastq], no_vcf=True)[0]

    assert strand == pytest.approx(50.0, abs=0.1)
    assert species == pytest.approx(50.0, abs=0.1)
    output_dir = tmp_path / 'output'
    assert not (output_dir / 'sample.fastq_fingerprint.vcf').exists()
    stats = _stats_lines(output_dir / 'sample.pct_human_mouse')
    assert 'Percent mouse: 50.00' in stats
    assert 'Percent first read sense strand: 50.00' in stats


@needs_zgrep
def test_paired_end_fingerprint(tmp_path, fp_panel, make_fastq):
    """Splitting the panel reads across R1/R2 still gives the 50/50 call."""
    sequences = [row[0] for row in fp_panel]
    fastq1 = make_fastq(sequences[0::2], name='R1.fastq.gz')
    fastq2 = make_fastq(sequences[1::2], name='R2.fastq.gz')

    strand, species = _fingerprint(tmp_path, [fastq1], [fastq2])[0]

    assert strand == pytest.approx(50.0, abs=0.1)
    assert species == pytest.approx(50.0, abs=0.1)
    output_dir = tmp_path / 'output'
    assert (output_dir / 'sample.fastq_fingerprint.vcf').is_file()
    assert (output_dir / 'sample.fastq1_kmers.txt').is_file()
    assert (output_dir / 'sample.fastq2_kmers.txt').is_file()
    stats = _stats_lines(output_dir / 'sample.pct_human_mouse')
    assert 'Percent mouse: 50.00' in stats
    assert 'Percent first read sense strand: 50.00' in stats


@pytest.mark.skipif(not os.path.exists('/bin/false'),
                    reason="/bin/false is not available")
@needs_zgrep
def test_fingerprint_raises_when_script_fails(tmp_path, fp_panel, make_fastq,
                                              monkeypatch):
    """A failing fingerprint script must surface as RuntimeError, not silently."""
    fastq = make_fastq([row[0] for row in fp_panel], name='R1.fastq.gz')
    output_dir = tmp_path / 'output'
    output_dir.mkdir()
    monkeypatch.setattr(pisces.sys, 'executable', '/bin/false')

    with pytest.raises(RuntimeError, match='Fingerprint generation failed'):
        pisces.fingerprint_sample(
            SimpleNamespace(no_vcf=True), [fastq], None, DATA_DIR,
            str(output_dir), 'sample')
    assert not (output_dir / 'sample.pct_human_mouse').exists()


@needs_zgrep
def test_multiple_lane_fastqs_are_counted(tmp_path, fp_panel, make_fastq):
    """Multiple R1 lane files must be passed to zgrep as separate arguments.

    This is a regression test: the lanes used to be joined with spaces into a
    single argv element, so zgrep failed for multi-lane samples.
    """
    sequences = [row[0] for row in fp_panel]
    middle = len(sequences) // 2
    lane1 = make_fastq(sequences[:middle], name='R1_L001.fastq.gz')
    lane2 = make_fastq(sequences[middle:], name='R1_L002.fastq.gz')

    strand, species = _fingerprint(tmp_path, [lane1, lane2])[0]

    assert strand == pytest.approx(50.0, abs=0.1)
    assert species == pytest.approx(50.0, abs=0.1)
    output_dir = tmp_path / 'output'
    stats = _stats_lines(output_dir / 'sample.pct_human_mouse')
    assert 'Percent mouse: 50.00' in stats
    assert len(_vcf_records(output_dir / 'sample.fastq_fingerprint.vcf')) == 226


@needs_zgrep
def test_no_panel_kmers_raises_clear_error(tmp_path, make_fastq):
    """Input without panel k-mers should fail with an actionable message."""
    fastq = make_fastq(['ACGT' * 5] * 10, name='R1.fastq.gz')

    with pytest.raises(RuntimeError, match='No fingerprint k-mers found'):
        _fingerprint(tmp_path, [fastq])
