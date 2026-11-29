"""Tests for CLI construction, configuration handling, and argument parsing."""

import json

import pytest

from pisces.cli import create_parser, default_species_index


def test_defaults_config():
    parser = create_parser(['index'])
    args, _ = parser.parse_known_args(['index'])
    assert {'human', 'mouse', 'human-mouse'} <= set(args.conf)
    assert args.conf['human']['default'] == 'gencode_basic'


def test_config_paths_expand_environment(tmp_path, monkeypatch):
    monkeypatch.setenv('HOME', '/fake/home')
    config = {
        'human': {
            'downloads': '$HOME/downloads',
            'index_dir': '${HOME}/indexes',
            'default': 'tiny',
            'index': {'tiny': {}},
        }
    }
    config_file = tmp_path / 'config.json'
    config_file.write_text(json.dumps(config))

    parser = create_parser(['--config', str(config_file), 'index'])
    args, _ = parser.parse_known_args(['--config', str(config_file), 'index'])
    assert args.conf['human']['downloads'] == '/fake/home/downloads'
    assert args.conf['human']['index_dir'] == '/fake/home/indexes'


def test_default_species_index():
    conf = {'human': {'default': 'a'}, 'mouse': {'default': 'b'}}
    assert default_species_index(conf) == {'human': 'a', 'mouse': 'b'}


@pytest.mark.parametrize('argv,expected', [
    (['index'], 'index'),
    (['index', '--threads', '2', '--overwrite', '-i', 'gencode_basic'], 'index'),
    (['summarize-qc'], 'summarize-qc'),
    (['summarize-expression'], 'summarize-expression'),
    (['run', '-fq1', '/tmp/a_R1.fastq.gz'], 'run'),
])
def test_subcommands_parse(argv, expected):
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.subparser_name == expected


def test_submit_parses(tmp_path):
    metadata = tmp_path / 'metadata.csv'
    metadata.write_text('SampleID,Directory,Fastq1\n')
    argv = ['submit', '-m', str(metadata)]
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.subparser_name == 'submit'


def test_run_accepts_all_libtypes():
    accepted = ('IU', 'ISF', 'ISR', 'A', 'SF', 'SR', 'U')
    for libtype in accepted:
        argv = ['run', '-fq1', '/tmp/a.fastq.gz', '-l', libtype]
        parser = create_parser(argv)
        args, _ = parser.parse_known_args(argv)
        assert args.libtype == libtype


def test_invalid_libtype_rejected():
    with pytest.raises(SystemExit) as excinfo:
        create_parser(['run', '-fq1', '/tmp/a.fastq.gz', '-l', 'nonsense'])
    assert excinfo.value.code == 2


def test_invalid_sample_type_rejected():
    with pytest.raises(SystemExit) as excinfo:
        create_parser(['run', '-fq1', '/tmp/a.fastq.gz', '-t', 'nonsense'])
    assert excinfo.value.code == 2


def test_sample_type_validated_against_config():
    for sample_type in ('human', 'mouse', 'human-mouse'):
        argv = ['run', '-fq1', '/tmp/a.fastq.gz', '-t', sample_type]
        parser = create_parser(argv)
        args, _ = parser.parse_known_args(argv)
        assert args.sample_type == sample_type


def test_index_options_parse():
    argv = ['index', '-p', '3', '-i', 'gencode_basic', '--overwrite', '--debug']
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.threads == 3
    assert args.indices == 'gencode_basic'
    assert args.overwrite is True
    assert args.debug is True


def test_submit_local_and_dry_run_flags(tmp_path):
    metadata = tmp_path / 'metadata.csv'
    metadata.write_text('SampleID,Directory,Fastq1\n')
    argv = ['submit', '-m', str(metadata), '--local', '--dry-run',
            '--batch', '--runtime', '60', '--max-memory', '4']
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.local is True
    assert args.dry_run is True
    assert args.batch is True
    assert args.runtime == 60
    assert args.max_memory == 4


def test_summarize_expression_passes_unknown_args_through():
    argv = ['summarize-expression', '-n', 'matrix', '-d', '~Treatment']
    parser = create_parser(argv)
    args, unknown = parser.parse_known_args(argv)
    assert args.subparser_name == 'summarize-expression'
    assert unknown == ['-n', 'matrix', '-d', '~Treatment']


def test_version_exits_zero(capsys):
    with pytest.raises(SystemExit) as excinfo:
        create_parser(['--version'])
    assert excinfo.value.code == 0
    assert capsys.readouterr().out.strip() != ''


def test_run_salmon_arguments_and_bias_toggles():
    argv = [
        'run', '-fq1', '/tmp/a.fastq.gz',
        '-s', '--numBootstraps 20 --fldMean 250',
        '--no-seq-bias', '--no-gc-bias', '--no-dump-eq',
    ]
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.salmon_args == '--numBootstraps 20 --fldMean 250'
    assert args.no_seq_bias is True
    assert args.no_gc_bias is True
    assert args.no_dump_eq is True


def test_run_salmon_options_default_off():
    argv = ['run', '-fq1', '/tmp/a.fastq.gz']
    parser = create_parser(argv)
    args, _ = parser.parse_known_args(argv)
    assert args.salmon_args is None
    assert args.no_seq_bias is False
    assert args.no_gc_bias is False
    assert args.no_dump_eq is False
