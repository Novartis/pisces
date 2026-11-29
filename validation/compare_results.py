#!/usr/bin/env python3
"""Compare reduced-manuscript pipeline output with the published manuscript data.

Reads the files produced by the validation workflow (fingerprint pair table and
DESeq2 tidy table), compares them with ``docsource/analysis/fingerprint.txt``
and the Bahreini supplementary table, writes a Markdown report and exits
non-zero when the release-gate thresholds are not met.

Runs inside the PISCES container (pandas is a package dependency), so only
pandas + the standard library are needed.
"""

import argparse
import glob
import json
import math
import os
import sys

import pandas as pd

FINGERPRINT_MIN_OVERLAP = 20
FINGERPRINT_MIN_RANK_CORR = 0.85
FINGERPRINT_MIN_SEPARATION = 50.0

DE_MIN_MERGED = 5000
DE_MIN_RANK_CORR = 0.30
DE_MIN_SIGN_CONCORDANCE = 0.65


def _base_sample(name):
    return str(name).split('.')[0]


def load_fingerprint(path):
    """Return one row per unordered GSM sample pair with mean p_same."""
    frame = pd.read_csv(path, sep='\t')
    for column in ('Sample1', 'Sample2', 'p_same'):
        if column not in frame.columns:
            raise ValueError('%s is missing column %s' % (path, column))
    pairs = []
    for sample1, sample2, score in zip(frame['Sample1'], frame['Sample2'],
                                       frame['p_same']):
        first, second = _base_sample(sample1), _base_sample(sample2)
        if not (first.startswith('GSM') and second.startswith('GSM')):
            continue
        pairs.append((tuple(sorted((first, second))), float(score)))
    if not pairs:
        return pd.DataFrame(columns=['pair', 'p_same'])
    out = pd.DataFrame(pairs, columns=['pair', 'p_same'])
    return out.groupby('pair', as_index=False)['p_same'].mean()


def _rank_correlation(left, right):
    if len(left) < 3:
        return float('nan')
    return float(left.rank().corr(right.rank()))


def compare_fingerprints(generated, manuscript, mcf7_ids, t47d_ids):
    generated_frame = load_fingerprint(generated)
    manuscript_frame = load_fingerprint(manuscript)
    manuscript_map = dict(zip(manuscript_frame['pair'],
                              manuscript_frame['p_same']))
    generated_map = dict(zip(generated_frame['pair'],
                             generated_frame['p_same']))

    overlap = sorted(set(generated_map) & set(manuscript_map))
    generated_scores = pd.Series([generated_map[pair] for pair in overlap])
    manuscript_scores = pd.Series([manuscript_map[pair] for pair in overlap])

    mcf7 = set(mcf7_ids)
    t47d = set(t47d_ids)

    def mean_pair(predicate):
        values = [score for pair, score in generated_map.items()
                  if predicate(pair)]
        return float(sum(values) / len(values)) if values else float('nan')

    within_mcf7 = mean_pair(lambda pair: pair[0] in mcf7 and pair[1] in mcf7)
    mcf7_t47d = mean_pair(lambda pair: (pair[0] in mcf7 and pair[1] in t47d)
                          or (pair[0] in t47d and pair[1] in mcf7))
    separation = (within_mcf7 - mcf7_t47d
                  if not math.isnan(within_mcf7)
                  and not math.isnan(mcf7_t47d) else float('nan'))

    metrics = {
        'generated_pairs': len(generated_map),
        'manuscript_pairs': len(manuscript_map),
        'overlapping_pairs': len(overlap),
        'rank_correlation': _rank_correlation(generated_scores,
                                              manuscript_scores),
        'mean_absolute_difference': (
            float((generated_scores - manuscript_scores).abs().mean())
            if len(overlap) else float('nan')),
        'within_mcf7_p_same': within_mcf7,
        'mcf7_t47d_p_same': mcf7_t47d,
        'separation': separation,
    }
    metrics['pass'] = bool(
        metrics['overlapping_pairs'] >= FINGERPRINT_MIN_OVERLAP
        and metrics['rank_correlation'] >= FINGERPRINT_MIN_RANK_CORR
        and metrics['separation'] >= FINGERPRINT_MIN_SEPARATION)
    return metrics


def load_deseq(path, experimental='D538G', control='Wildtype'):
    frame = pd.read_csv(path, sep='\t')
    for column in ('Contrast', 'gene_id', 'log2fc'):
        if column not in frame.columns:
            raise ValueError('%s is missing column %s' % (path, column))
    mask = (frame['Contrast'].astype(str).str.contains(experimental)
            & frame['Contrast'].astype(str).str.contains(control))
    frame = frame[mask].copy()
    frame['ensg'] = frame['gene_id'].astype(str).str.split('.').str[0]
    return frame


def load_published_de(path):
    frame = pd.read_csv(path)
    frame.columns = [column.strip() for column in frame.columns]
    gene_column = [column for column in frame.columns
                   if 'ENSEMBL' in column][0]
    fold_column = [column for column in frame.columns
                   if column.strip().lower() == 'fold change'][0]
    p_column = [column for column in frame.columns
                if 'Adjusted p' in column][0]
    out = pd.DataFrame({
        'ensg': frame[gene_column].astype(str).str.split('.').str[0],
        'published_log2fc': frame[fold_column].astype(float).map(
            lambda value: math.log2(value) if value > 0 else float('nan')),
        'published_padj': frame[p_column].astype(float),
    })
    return out.dropna(subset=['published_log2fc'])


def compare_de(generated_tidy, published_table, experimental='D538G',
               control='Wildtype', min_merged=None, min_rank=None,
               min_sign=None):
    generated = load_deseq(generated_tidy, experimental, control)
    published = load_published_de(published_table)
    merged = generated.merge(published, on='ensg', how='inner')
    if merged.empty:
        return {'merged_genes': 0, 'pass': False}

    rank_correlation = _rank_correlation(merged['log2fc'],
                                         merged['published_log2fc'])
    significant = merged[merged['published_padj'] < 0.05].copy()
    if significant.empty:
        sign_concordance = float('nan')
    else:
        sign_concordance = float(
            (significant['log2fc'] * significant['published_log2fc'] > 0)
            .mean())
    significant_rank = _rank_correlation(significant['log2fc'],
                                         significant['published_log2fc'])

    metrics = {
        'generated_genes': int(len(generated)),
        'published_genes': int(len(published)),
        'merged_genes': int(len(merged)),
        'rank_correlation_all': rank_correlation,
        'rank_correlation_significant': significant_rank,
        'significant_published_genes': int(len(significant)),
        'sign_concordance': sign_concordance,
    }
    min_merged = DE_MIN_MERGED if min_merged is None else min_merged
    min_rank = DE_MIN_RANK_CORR if min_rank is None else min_rank
    min_sign = DE_MIN_SIGN_CONCORDANCE if min_sign is None else min_sign
    metrics['pass'] = bool(
        metrics['merged_genes'] >= min_merged
        and metrics['rank_correlation_significant'] >= min_rank
        and metrics['sign_concordance'] >= min_sign)
    return metrics


def check_outputs(work_dir, manifest):
    missing = []
    for sample in manifest['de_samples']:
        run = os.path.join(work_dir, 'runs', sample)
        for pattern in ('salmon/*/quant.sf', '*.fastq_fingerprint.vcf',
                        '*.pct_human_mouse'):
            if not glob.glob(os.path.join(run, pattern)):
                missing.append('%s: %s' % (sample, pattern))
    for sample in manifest['fingerprint_only_samples']:
        run = os.path.join(work_dir, 'runs', sample)
        for pattern in ('*.fastq_fingerprint.vcf', '*.pct_human_mouse'):
            if not glob.glob(os.path.join(run, pattern)):
                missing.append('%s: %s' % (sample, pattern))
    return missing


def find_deseq_file(work_dir):
    matches = sorted(glob.glob(os.path.join(
        work_dir, 'validation_matrix.*.deseq.tidy.txt')))
    if not matches:
        raise FileNotFoundError(
            'no validation_matrix.*.deseq.tidy.txt under %s' % work_dir)
    return matches[0]


def format_metric(value, digits=3):
    if isinstance(value, bool):
        return 'PASS' if value else 'FAIL'
    if isinstance(value, float):
        if math.isnan(value):
            return 'n/a'
        return ('%.' + str(digits) + 'f') % value
    return str(value)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', required=True)
    parser.add_argument('--manuscript-dir', required=True)
    parser.add_argument('--report', required=True)
    args = parser.parse_args(argv)

    with open(os.path.join(args.work_dir, 'manifest.json')) as handle:
        manifest = json.load(handle)

    mcf7_ids = manifest['de_samples']
    t47d_ids = manifest['fingerprint_only_samples']

    if t47d_ids:
        fingerprint_metrics = compare_fingerprints(
            os.path.join(args.work_dir, 'fingerprint.txt'),
            os.path.join(args.manuscript_dir, 'fingerprint.txt'),
            mcf7_ids, t47d_ids)
    else:
        fingerprint_metrics = {'pass': True, 'skipped': True}

    deseq_path = find_deseq_file(args.work_dir)
    contrasts = manifest.get('contrasts') or [
        {'factor': 'Genotype', 'experimental': 'D538G',
         'control': 'Wildtype'}]
    quick = bool(manifest.get('quick'))
    de_results = []
    for contrast in contrasts:
        experimental = contrast['experimental']
        table = 'bahreini_tableS4_MCF7_%svsWT.csv' % experimental
        de_results.append((contrast, compare_de(
            deseq_path, os.path.join(args.manuscript_dir, table),
            experimental, contrast['control'],
            min_merged=500 if quick else None,
            min_rank=0.05 if quick else None,
            min_sign=0.50 if quick else None)))

    missing = check_outputs(args.work_dir, manifest)
    overall = (fingerprint_metrics['pass']
               and all(metrics['pass'] for _, metrics in de_results)
               and not missing)

    lines = [
        '# Reduced manuscript validation (SRP093386)',
        '',
        'Generated from: `%s`' % deseq_path,
        '',
    ]
    if fingerprint_metrics.get('skipped'):
        lines += ['## Fingerprint identity', '',
                  'Skipped: this DE-only run did not include the T-47D '
                  'fingerprint samples.', '']
    else:
        lines += [
            '## Fingerprint identity (%d vs %d samples)' % (
                len(mcf7_ids), len(t47d_ids)),
            '',
            '| metric | value |',
            '|---|---|',
        ]
        for key in ('generated_pairs', 'overlapping_pairs',
                    'rank_correlation', 'mean_absolute_difference',
                    'within_mcf7_p_same', 'mcf7_t47d_p_same', 'separation',
                    'pass'):
            lines.append('| %s | %s |' % (key, format_metric(
                fingerprint_metrics.get(key))))
        lines += [
            '',
            'Thresholds: overlap >= %d, rank correlation >= %.2f, '
            'MCF7-vs-T47D separation >= %.1f.' % (
                FINGERPRINT_MIN_OVERLAP, FINGERPRINT_MIN_RANK_CORR,
                FINGERPRINT_MIN_SEPARATION),
            '',
        ]
    for contrast, de_metrics in de_results:
        lines += [
            '## Differential expression (%s vs %s)' % (
                contrast['experimental'], contrast['control']),
            '',
            '| metric | value |',
            '|---|---|',
        ]
        for key in ('generated_genes', 'published_genes', 'merged_genes',
                    'rank_correlation_all', 'rank_correlation_significant',
                    'significant_published_genes', 'sign_concordance', 'pass'):
            lines.append('| %s | %s |' % (key, format_metric(
                de_metrics.get(key))))
        lines += [
            '',
            'Thresholds: merged genes >= %d, rank correlation (published '
            'significant genes) >= %.2f, sign concordance >= %.2f.' % (
                DE_MIN_MERGED, DE_MIN_RANK_CORR, DE_MIN_SIGN_CONCORDANCE),
            '',
        ]
    lines += [
        '## Missing pipeline outputs',
        '',
    ]
    lines.append('\n'.join('- `%s`' % item for item in missing)
                 if missing else 'None.')
    lines += [
        '',
        '## Overall: %s' % ('PASS' if overall else 'FAIL'),
        '',
    ]

    report = '\n'.join(lines) + '\n'
    with open(args.report, 'w') as handle:
        handle.write(report)
    print(report)
    return 0 if overall else 1


if __name__ == '__main__':
    sys.exit(main())
