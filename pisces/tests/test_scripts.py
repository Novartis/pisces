"""Unit tests for the standalone scripts in pisces/scripts.

The tests import the scripts as modules (via the ``script_loader`` fixture) and
use tiny synthetic VCFs, so no salmon, R, network or reference data is needed.
"""

import io
import os
import subprocess
import sys

import pytest

import pisces

SCRIPTS_DIR = os.path.join(os.path.dirname(pisces.__file__), 'scripts')
FINGERPRINT_NAME = 'kmer_counts_to_fingerprint_strand_and_pcthuman'
FINGERPRINT_SCRIPT = os.path.join(SCRIPTS_DIR, FINGERPRINT_NAME + '.py')
SAMPLE_SETS_NAME = 'create_sample_sets_stripped'
SAMPLE_SETS_SCRIPT = os.path.join(SCRIPTS_DIR, SAMPLE_SETS_NAME + '.py')

VCF_HEADER_TEMPLATE = (
    '##fileformat=VCFv4.1\n'
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n'
)


def _vcf_header(columns):
    return VCF_HEADER_TEMPLATE % '\t'.join(columns)


# ---------------------------------------------------------------------------
# kmer_counts_to_fingerprint_strand_and_pcthuman.py
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('ref,alt,expected', [
    (10, 0, '0/0'),
    (0, 10, '1/1'),
    (10, 10, '0/1'),
])
def test_count2genprob_calls_expected_genotype(script_loader, ref, alt,
                                               expected):
    module = script_loader(FINGERPRINT_NAME)
    assert module.count2genprob(ref, alt)[0] == expected


@pytest.mark.parametrize('ref,alt', [(10, 0), (0, 10), (10, 10), (3, 7),
                                     (0, 1)])
def test_count2genprob_returns_valid_pl_and_quality(script_loader, ref, alt):
    module = script_loader(FINGERPRINT_NAME)
    genotype, quality, pl = module.count2genprob(ref, alt)

    assert genotype in ('0/0', '0/1', '1/1')
    assert isinstance(pl, tuple) and len(pl) == 3
    assert all(value >= 0 for value in pl)
    # PL values are normalised so the most likely genotype has PL 0
    assert min(pl) == pytest.approx(0.0)
    assert quality >= 0


def test_fingerprint_script_requires_counts_option():
    """--fp-kmers alone is not enough; the counts file is also required."""
    result = subprocess.run([
        sys.executable, FINGERPRINT_SCRIPT,
        '--fp-kmers', os.path.join(pisces.find_data_directory(), 'data',
                                   'fp_kmers.txt'),
    ], capture_output=True, text=True)
    assert result.returncode == 2
    assert 'required options' in result.stderr


# ---------------------------------------------------------------------------
# create_sample_sets_stripped.py: header parsing
# ---------------------------------------------------------------------------

def test_getinfo_maps_vcf_columns_to_sample_names(script_loader):
    module = script_loader(SAMPLE_SETS_NAME)
    vcf = io.StringIO(_vcf_header(['S1', 'S2', 'S3']))
    assert module.getInfo(vcf) == {9: 'S1', 10: 'S2', 11: 'S3'}


def test_getinfo_appends_vcf_name_suffix(script_loader):
    module = script_loader(SAMPLE_SETS_NAME)
    vcf = io.StringIO(_vcf_header(['S1', 'S2']))
    assert module.getInfo(vcf, vcfname='v1') == {
        9: 'S1.v1',
        10: 'S2.v1',
    }


def test_getinfo_renames_duplicate_sample_names(script_loader):
    module = script_loader(SAMPLE_SETS_NAME)

    assert module.getInfo(io.StringIO(_vcf_header(['S1', 'S1']))) == {
        9: 'S1',
        10: 'S1.2',
    }
    # the rename happens before the vcf-name suffix is appended
    assert module.getInfo(
        io.StringIO(_vcf_header(['S1', 'S1'])), vcfname='v1') == {
            9: 'S1.v1',
            10: 'S1.2.v1',
        }


def test_gen2val_contract(script_loader):
    module = script_loader(SAMPLE_SETS_NAME)
    assert module.gen2val('0/0') == 0
    assert module.gen2val('0|0') == 0
    assert module.gen2val('0/1') == 1
    assert module.gen2val('1/0') == 1
    assert module.gen2val('0|1') == 1
    assert module.gen2val('1|0') == 1
    assert module.gen2val('1/1') == 2
    assert module.gen2val('1|1') == 2
    # no-call genotypes are represented by -1 (not None)
    assert module.gen2val('./.') == -1
    assert module.gen2val('not-a-genotype') == -1


# ---------------------------------------------------------------------------
# create_sample_sets_stripped.py: genotype parsing
# ---------------------------------------------------------------------------

# One record with a hard FILTER, one low-quality call, one capped quality and
# one FORMAT without GQ.  The third (LowQual) record must be skipped entirely.
GENOTYPE_RECORDS = '\n'.join([
    '1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/0:40\t0/1:30',
    '2\t200\t.\tC\tT\t50\t.\t.\tGT:GQ\t1/1:40\t./.:10',
    '3\t300\t.\tA\tC\t50\tLowQual\t.\tGT:GQ\t0/0:40\t0/1:30',
    '2\t400\t.\tT\tG\t50\tPASS\t.\tGT:GQ\t0/1:60\t1/1:5',
    '1\t600\t.\tG\tC\t50\tPASS\t.\tGT\t0/0\t1/1',
]) + '\n'


def _parse_genotypes(script_loader):
    module = script_loader(SAMPLE_SETS_NAME)
    vcf = io.StringIO(_vcf_header(['S1', 'S2']) + GENOTYPE_RECORDS)
    samples = module.getInfo(vcf)
    return module, module.getGenotypeData(
        vcf, samples, defaultQuality=20, maxQuality=40, minQuality=13,
        forceDefaultQuality=False)


def test_getgenotypedata_samples_and_snps(script_loader):
    _module, genotypes = _parse_genotypes(script_loader)

    assert genotypes.samps == ['S1', 'S2']
    assert genotypes.snps == {
        ('1', '100', 'A', 'G'),
        ('2', '200', 'C', 'T'),
        ('2', '400', 'T', 'G'),
        ('1', '600', 'G', 'C'),
    }


def test_getgenotypedata_genotype_values_and_qualities(script_loader):
    _module, genotypes = _parse_genotypes(script_loader)

    snp = ('1', '100', 'A', 'G')
    assert genotypes.get('S1', snp).genotype == 0
    assert genotypes.get('S2', snp).genotype == 1
    assert genotypes.get('S1', snp).quality == 40
    assert genotypes.get('S2', snp).quality == 30

    # '.' is an accepted FILTER value; a quality above maxQuality is capped
    capped = ('2', '400', 'T', 'G')
    assert genotypes.get('S1', capped).genotype == 1
    assert genotypes.get('S1', capped).quality == 40

    # a genotype below minQuality becomes a no-call, keeping its raw quality
    no_call = ('2', '200', 'C', 'T')
    assert genotypes.get('S2', no_call).genotype == -1
    assert genotypes.get('S2', no_call).quality == 10

    # without a GQ field the default quality is used
    default_quality = ('1', '600', 'G', 'C')
    assert genotypes.get('S1', default_quality).genotype == 0
    assert genotypes.get('S1', default_quality).quality == 20
    assert genotypes.get('S2', default_quality).genotype == 2


# ---------------------------------------------------------------------------
# create_sample_sets_stripped.py: end-to-end pairs output
# ---------------------------------------------------------------------------

SAMPLE_SET_RECORDS = [
    ('1', 100, 'A', 'G', '0/0'),
    ('1', 200, 'C', 'T', '0/1'),
    ('1', 300, 'A', 'C', '1/1'),
    ('1', 400, 'A', 'T', '0/1'),
    ('2', 100, 'G', 'A', '0/0'),
    ('2', 200, 'T', 'C', '1/1'),
    ('2', 300, 'G', 'T', '0/0'),
    ('2', 400, 'C', 'G', '0/1'),
]
OPPOSITE_GENOTYPES = {'0/0': '1/1', '0/1': '0/1', '1/1': '0/0'}
PAIRS_HEADER = 'Sample1\tSample2\tp_same'


def _run_pairs(vcf1, name1, vcf2, name2, out_path):
    return subprocess.run([
        sys.executable, SAMPLE_SETS_SCRIPT,
        '--pairs-out', str(out_path),
        '--pairs-out-cutoff', '-99999999',
        vcf1 + ',' + name1,
        vcf2 + ',' + name2,
    ], capture_output=True, text=True)


def _cross_pair_scores(pairs_path):
    """Scores for rows comparing the 'one' VCF sample with the 'two' one."""
    scores = []
    lines = pairs_path.read_text().splitlines()
    for line in lines[1:]:
        fields = line.split('\t')
        if {fields[0], fields[1]} == {'S1.one', 'S1.two'}:
            scores.append(float(fields[2]))
    return scores


def test_create_sample_sets_pairs_output_identical_vcfs(tmp_path, make_vcf):
    vcf1 = make_vcf(SAMPLE_SET_RECORDS, name='v1.vcf')
    vcf2 = make_vcf(SAMPLE_SET_RECORDS, name='v2.vcf')
    out_path = tmp_path / 'pairs.tsv'

    result = _run_pairs(vcf1, 'one', vcf2, 'two', out_path)

    assert result.returncode == 0, result.stderr
    assert out_path.is_file()
    lines = out_path.read_text().splitlines()
    assert lines[0].startswith(PAIRS_HEADER)
    body = [line.split('\t') for line in lines[1:]]
    assert body
    assert any(fields[0] == 'S1.one' for fields in body)
    assert any(fields[1] == 'S1.two' for fields in body)

    scores = _cross_pair_scores(out_path)
    assert scores
    assert all(score > 0 for score in scores)


def test_create_sample_sets_opposite_genotypes_score_lower(tmp_path,
                                                           make_vcf):
    vcf1 = make_vcf(SAMPLE_SET_RECORDS, name='v1.vcf')
    same_vcf = make_vcf(SAMPLE_SET_RECORDS, name='same.vcf')
    opposite_records = [
        (chrom, position, ref, alt, OPPOSITE_GENOTYPES[genotype])
        for chrom, position, ref, alt, genotype in SAMPLE_SET_RECORDS
    ]
    opposite_vcf = make_vcf(opposite_records, name='opposite.vcf')

    same_out = tmp_path / 'pairs_same.tsv'
    opposite_out = tmp_path / 'pairs_opposite.tsv'
    same_result = _run_pairs(vcf1, 'one', same_vcf, 'two', same_out)
    opposite_result = _run_pairs(vcf1, 'one', opposite_vcf, 'two',
                                 opposite_out)

    assert same_result.returncode == 0, same_result.stderr
    assert opposite_result.returncode == 0, opposite_result.stderr

    same_scores = _cross_pair_scores(same_out)
    opposite_scores = _cross_pair_scores(opposite_out)
    assert same_scores and opposite_scores
    assert max(same_scores) > 0
    assert max(opposite_scores) < 0
    assert max(opposite_scores) < min(same_scores)


def test_fingerprint_script_explains_empty_counts(tmp_path):
    """A counts file without panel kmers exits with a clear diagnostic."""
    counts = tmp_path / 'counts.txt'
    counts.write_text('ACGTACGTACGTACGTACGTA\n')
    stats = tmp_path / 'stats.txt'

    result = subprocess.run([
        sys.executable, FINGERPRINT_SCRIPT,
        '--fp-kmers', os.path.join(os.path.dirname(pisces.__file__), 'data',
                                   'fp_kmers.txt'),
        '--counts1', str(counts),
        '--stats', str(stats),
    ], capture_output=True, text=True)

    assert result.returncode == 2
    assert 'No human/mouse fingerprint kmers' in result.stderr


def test_self_pairs_are_not_duplicated(tmp_path, make_vcf):
    """A single VCF must emit one self-pair row, not the same row twice."""
    vcf = make_vcf(SAMPLE_SET_RECORDS, name='v1.vcf')
    out_path = tmp_path / 'pairs.tsv'

    result = subprocess.run([
        sys.executable, SAMPLE_SETS_SCRIPT,
        '--pairs-out', str(out_path),
        '--pairs-out-cutoff', '-99999999',
        vcf + ',one',
    ], capture_output=True, text=True)

    assert result.returncode == 0, result.stderr
    body = [line.split('\t') for line in out_path.read_text().splitlines()[1:]]
    self_rows = [fields for fields in body if fields[0] == fields[1]]
    assert len(self_rows) == 1
