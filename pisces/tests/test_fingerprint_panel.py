"""Regression tests for the hg38 fingerprint k-mer panel (issue #39)."""

import os
import subprocess
import sys

import pisces

HG38_LENGTHS = {
    '1': 248956422, '2': 242193529, '3': 198295559, '4': 190214555,
    '5': 181538259, '6': 170805979, '7': 159345973, '8': 145138636,
    '9': 138394717, '10': 133797422, '11': 135086622, '12': 133275309,
    '13': 114364328, '14': 107043718, '15': 101991189, '16': 90338345,
    '17': 83257441, '18': 80373285, '19': 58617616, '20': 64444167,
    '21': 46709983, '22': 50818468, 'X': 156040895, 'Y': 57227415,
    'MT': 16569,
}


def _data_path(name):
    return os.path.join(os.path.dirname(pisces.__file__), 'data', name)


def _panel_rows():
    with open(_data_path('fp_kmers.txt')) as fh:
        return [line.split() for line in fh if line.strip()]


def test_panel_is_hg38_and_well_formed():
    rows = _panel_rows()
    assert rows and all(len(row) == 5 for row in rows)
    assert not any(row[2].startswith('chr') for row in rows)

    snp_rows = [row for row in rows if row[4] in 'ACGT']
    assert len(snp_rows) == 226 * 4

    for row in snp_rows:
        contig, position = row[2], int(row[3])
        assert contig in HG38_LENGTHS
        assert 1 <= position <= HG38_LENGTHS[contig]

    with open(_data_path('fp_kmers_col1.txt')) as fh:
        col1 = [line.rstrip('\n') for line in fh if line.strip()]
    assert col1 == [row[0] for row in rows]


def test_vcf_uses_hg38_header_and_coordinates(tmp_path):
    rows = _panel_rows()
    counts = tmp_path / 'counts1.txt'
    counts.write_text('\n'.join(row[0] for row in rows) + '\n')
    vcf = tmp_path / 'fingerprint.vcf'
    stats = tmp_path / 'stats.txt'
    script = os.path.join(os.path.dirname(pisces.__file__), 'scripts',
                          'kmer_counts_to_fingerprint_strand_and_pcthuman.py')

    result = subprocess.run([
        sys.executable, script,
        '--fp-kmers', _data_path('fp_kmers.txt'),
        '--counts1', str(counts),
        '--stats', str(stats),
        '--out-vcf', str(vcf),
        '--sample-name', 'test',
    ], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr

    text = vcf.read_text()
    assert '##contig=<ID=1,length=248956422>' in text
    assert 'GRCh37' not in text
    assert 'hg19' not in text

    records = [line.split('\t') for line in text.splitlines()
               if line and not line.startswith('#')]
    assert len(records) == 226
    keys = [(int(fields[0]), int(fields[1])) for fields in records]
    assert keys == sorted(keys)
    for fields in records:
        assert int(fields[1]) <= HG38_LENGTHS[fields[0]]
    # the two loci whose hg38 reference base is the panel's ALT allele were
    # swapped so that the k-mer pair matching hg38 is emitted as REF
    assert any(fields[0] == '19' and fields[1] == '44477158'
               and fields[3] == 'C' for fields in records)
    assert any(fields[0] == '8' and fields[1] == '142658233'
               and fields[3] == 'T' for fields in records)
