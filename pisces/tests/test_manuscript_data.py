"""Validate the manuscript's SRP093386 test-experiment fixtures.

These are consistency checks on the files shipped under ``docsource/analysis``
(used to regenerate the manuscript figures); no pipeline, salmon, R, DRMAA or
network access is required.
"""

import csv
import json
import os
import shlex

import pytest

from conftest import ANALYSIS_DIR

if not os.path.isdir(ANALYSIS_DIR):
    pytest.skip('docsource/analysis is not available',
                allow_module_level=True)

# The four gencode indices reproduced by the manuscript experiment script.
GENCODE_INDICES = {
    'gencode_basic',
    'gencode_basic_nomask',
    'gencode_basic_exonic',
    'gencode_basic_exonic_nomask',
}


def _path(analysis_dir, name):
    return os.path.join(str(analysis_dir), name)


def _read_csv(analysis_dir, name):
    with open(_path(analysis_dir, name), newline='') as handle:
        return list(csv.DictReader(handle))


def _read_contrasts(analysis_dir):
    # contrasts.csv has no header: covariate name, experimental value, control.
    with open(_path(analysis_dir, 'contrasts.csv'), newline='') as handle:
        return [row for row in csv.reader(handle) if row]


def _expand(token, script_dir):
    return token.replace('${SCRIPT_DIR}', script_dir).replace(
        '$SCRIPT_DIR', script_dir)


def _pisces_commands(script_path):
    """Return (script_dir, [tokenised pisces command lines])."""
    script_dir = os.path.dirname(os.path.abspath(script_path))
    commands = []
    with open(script_path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            tokens = shlex.split(line)
            if tokens and os.path.basename(tokens[0]) == 'pisces':
                commands.append(tokens)
    return script_dir, commands


def _option_values(tokens, option):
    values = []
    index = 1
    while index < len(tokens):
        if tokens[index] == option:
            index += 1
            while index < len(tokens) and not tokens[index].startswith('-'):
                values.append(tokens[index])
                index += 1
        else:
            index += 1
    return values


def test_srp093386_script_is_consistent(analysis_dir):
    script_path = _path(analysis_dir, 'SRP093386.sh')
    script_dir, commands = _pisces_commands(script_path)

    assert commands, 'expected pisces commands in %s' % script_path
    config_file = os.path.join(script_dir, 'config.json')
    assert os.path.isfile(config_file)
    with open(config_file) as handle:
        config = json.load(handle)
    known_indices = set(config['human']['index'])

    index_arguments = []
    for tokens in commands:
        assert '--config' in tokens
        # Take exactly the next token: the config path is followed by a
        # subcommand name, which must not be mistaken for another config value.
        config_values = [tokens[tokens.index('--config') + 1]]
        assert config_values, 'pisces command without --config: %s' % tokens
        for value in config_values:
            resolved = os.path.realpath(_expand(value, script_dir))
            assert resolved == os.path.realpath(config_file)
            assert os.path.isfile(resolved)

        for option in ('-m', '-f'):
            for value in _option_values(tokens, option):
                resolved = _expand(value, script_dir)
                assert os.path.isfile(resolved), (
                    '%s argument does not exist: %s' % (option, resolved))

        for value in _option_values(tokens, '-i'):
            assert value in known_indices, (
                'unknown human index %r in %s' % (value, script_path))
            index_arguments.append(value)

    # The script reproduces the experiment for all four gencode variants and
    # uses both metadata_exp.csv and contrasts.csv.
    assert GENCODE_INDICES <= set(index_arguments)
    referenced = set()
    for tokens in commands:
        for option in ('-m', '-f'):
            referenced.update(os.path.basename(_expand(value, script_dir))
                              for value in _option_values(tokens, option))
    assert 'metadata_exp.csv' in referenced
    assert 'contrasts.csv' in referenced


def test_metadata_exp_is_a_complete_balanced_design(analysis_dir):
    rows = _read_csv(analysis_dir, 'metadata_exp.csv')
    with open(_path(analysis_dir, 'metadata_exp.csv'), newline='') as handle:
        columns = next(csv.reader(handle))

    required = {'Directory', 'SRA', 'SampleID', 'Treatment', 'Genotype'}
    assert required <= set(columns)
    assert len(rows) == 24
    assert len({row['SampleID'] for row in rows}) == len(rows)

    combinations = {}
    for row in rows:
        key = (row['Treatment'], row['Genotype'])
        combinations[key] = combinations.get(key, 0) + 1
    assert set(combinations) == {
        ('Vehicle', 'Wildtype'), ('Vehicle', 'Y537S'), ('Vehicle', 'D538G'),
        ('Estrogen', 'Wildtype'), ('Estrogen', 'Y537S'), ('Estrogen', 'D538G'),
    }
    assert set(combinations.values()) == {4}
    assert {row['CellLine'] for row in rows} == {'MCF7'}

    # Every experimental/control value used by the contrasts is present.
    for factor, experimental, control in _read_contrasts(analysis_dir):
        values = {row[factor] for row in rows}
        assert experimental in values
        assert control in values


def test_metadata_exp_rows_are_in_full_metadata(analysis_dir):
    rows = _read_csv(analysis_dir, 'metadata_exp.csv')
    full_rows = _read_csv(analysis_dir, 'metadata.csv')

    directories = {row['Directory'] for row in full_rows}
    accessions = {row['SRA'] for row in full_rows}
    samples = {row['SampleID'] for row in full_rows}

    for row in rows:
        assert row['Directory'] in directories
        assert row['SRA'] in accessions
        assert row['SampleID'] in samples


def test_contrasts_file_matches_metadata_columns(analysis_dir):
    metadata = _read_csv(analysis_dir, 'metadata_exp.csv')
    contrasts = _read_contrasts(analysis_dir)

    assert len(contrasts) >= 3
    assert all(len(row) == 3 for row in contrasts)
    factors = {row[0] for row in contrasts}
    assert factors == {'Treatment', 'Genotype'}

    for factor, experimental, control in contrasts:
        values = {row[factor] for row in metadata}
        assert experimental in values
        assert control in values


def test_fingerprint_table_is_picard_style_and_covers_samples(analysis_dir):
    rows = _read_csv(analysis_dir, 'metadata_exp.csv')
    expected_samples = {row['SampleID'] for row in rows}

    with open(_path(analysis_dir, 'fingerprint.txt')) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        assert header[:3] == ['Sample1', 'Sample2', 'p_same']
        for column in ('Model1', 'Model2', 'psame', 'pdiff',
                       'nummatch', 'nummismatch'):
            assert column in header

        observed = set()
        header_columns = len(header)
        row_count = 0
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            assert len(fields) == header_columns
            row_count += 1
            observed.update(fields[0].split('.'))

    assert row_count > 10000
    assert expected_samples <= observed


@pytest.mark.parametrize('table', [
    'bahreini_tableS4_MCF7_D538GvsWT.csv',
    'bahreini_tableS4_MCF7_Y537SvsWT.csv',
])
def test_de_tables_are_well_formed(analysis_dir, table):
    with open(_path(analysis_dir, table), newline='') as handle:
        rows = list(csv.DictReader(handle))

    assert list(rows[0]) == [
        'Gene name (ENSEMBL)', 'Hugo', 'Fold Change', 'Adjusted p-value']
    assert len(rows) > 1000
    assert all(row['Gene name (ENSEMBL)'].startswith('ENSG') for row in rows)


def test_manuscript_mentions_the_226_snp_panel(analysis_dir):
    manuscript = os.path.join(str(analysis_dir), os.pardir, 'manuscript.rst')
    with open(os.path.abspath(manuscript)) as handle:
        text = handle.read()

    assert '226' in text
    assert 'minor-allele frequency' in text

    # The k-mer panel regression test covers the 226 x 4 k-mers; no need to
    # duplicate its data checks here.
    panel_test = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'test_fingerprint_panel.py')
    with open(panel_test) as handle:
        panel_source = handle.read()
    assert '226' in panel_source
