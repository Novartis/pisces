#!/usr/bin/env python3
"""Prepare a reduced reproduction of the manuscript experiment (SRP093386).

Selects a balanced subset of the MCF7 libraries used in
``docsource/analysis/metadata_exp.csv`` plus two T-47D libraries (used only for
fingerprint discrimination), looks up FASTQ URLs from ENA, and writes the
metadata/config files consumed by the validation workflow.

Only the Python standard library is required, so this runs on a bare runner
before any container is pulled.
"""

import argparse
import csv
import json
import os
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

# 2 replicates for two genotypes x two treatments: enough for the published
# D538G-vs-Wildtype contrast with a treatment term in the design.
DE_GROUPS = {
    ('Vehicle', 'Wildtype'): ['GSM2392606', 'GSM2392607'],
    ('Vehicle', 'D538G'): ['GSM2392614', 'GSM2392615'],
    ('Estrogen', 'Wildtype'): ['GSM2392618', 'GSM2392619'],
    ('Estrogen', 'D538G'): ['GSM2392626', 'GSM2392627'],
}
# Fast mode: vehicle-only, three genotypes, two replicates each. Enough for
# the published D538G/Y537S-vs-Wildtype contrasts and much smaller to download.
QUICK_GROUPS = [
    (('Vehicle', 'Wildtype'), ['GSM2392606', 'GSM2392607']),
    (('Vehicle', 'D538G'), ['GSM2392614', 'GSM2392615']),
    (('Vehicle', 'Y537S'), ['GSM2392610', 'GSM2392611']),
]
# T-47D libraries: same experiment, different cell line, used for fingerprinting
# only (not part of the DE design).
FINGERPRINT_SAMPLES = ['GSM2392582', 'GSM2392583']

GENCODE_GTF = (
    'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/'
    'gencode.v32.basic.annotation.gtf.gz')
HG38_FASTA = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz'

ENA_FIELDS = ['run_accession', 'fastq_ftp', 'fastq_bytes', 'library_layout']


def read_csv(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle))


def select_samples(metadata_exp, metadata_full, quick=False, quick_count=3):
    """Return the DE and fingerprint samples as dicts."""
    exp_by_id = {row['SampleID']: row for row in metadata_exp}
    full_by_id = {row['SampleID']: row for row in metadata_full}

    if quick:
        groups = QUICK_GROUPS[:max(1, quick_count)]
    else:
        groups = list(DE_GROUPS.items())
    samples = []
    for (treatment, genotype), sample_ids in groups:
        for sample_id in sample_ids:
            row = exp_by_id[sample_id]
            samples.append({
                'sample_id': sample_id,
                'sra': row['SRA'].strip(),
                'role': 'de',
                'treatment': treatment,
                'genotype': genotype,
            })
    for sample_id in ([] if quick else FINGERPRINT_SAMPLES):
        row = full_by_id[sample_id]
        samples.append({
            'sample_id': sample_id,
            'sra': row['SRA'].strip(),
            'role': 'fingerprint',
            'treatment': row.get('Treatment', ''),
            'genotype': row.get('Genotype', ''),
        })
    return samples


def parse_ena_fastqs(tsv_text):
    """Parse the ENA filereport TSV into (urls, sizes, layout)."""
    lines = [line for line in tsv_text.strip().splitlines()
             if line and not line.startswith('run_accession')]
    if len(lines) != 1:
        raise RuntimeError('expected one ENA row, got %d' % len(lines))
    fields = lines[0].split('\t')
    if len(fields) < 4:
        raise RuntimeError('unexpected ENA filereport row: %r' % fields)
    ftp = [value for value in fields[1].split(';') if value]
    sizes = [int(value) for value in fields[2].split(';') if value]
    urls = ['https://' + value for value in ftp]
    return urls, sizes, fields[3]


def fetch_ena_fastqs(sra, timeout=90, retries=5):
    url = 'https://www.ebi.ac.uk/ena/portal/api/filereport?' + urlencode({
        'accession': sra,
        'result': 'read_run',
        'fields': ','.join(ENA_FIELDS),
        'format': 'tsv',
    })
    last_error = None
    for attempt in range(retries):
        try:
            with urlopen(url, timeout=timeout) as response:
                text = response.read().decode('utf-8')
            return parse_ena_fastqs(text)
        except Exception as error:
            last_error = error
            print('ENA lookup for %s failed (%s); retrying' % (sra, error),
                  file=sys.stderr)
            import time
            time.sleep(5 * (attempt + 1))
    raise RuntimeError('ENA lookup failed for %s: %s' % (sra, last_error))


def write_outputs(samples, work_dir, manuscript_dir, container_work_dir,
                  quick=False):
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(os.path.join(work_dir, 'runs'), exist_ok=True)

    # samples.tsv: one row per library, including the FASTQ URLs.
    with open(os.path.join(work_dir, 'samples.tsv'), 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow([
            'sample_id', 'sra', 'role', 'treatment', 'genotype',
            'fastq1', 'fastq2', 'bytes1', 'bytes2',
        ])
        for sample in samples:
            writer.writerow([
                sample['sample_id'], sample['sra'], sample['role'],
                sample['treatment'], sample['genotype'],
                sample.get('fastq1', ''), sample.get('fastq2', ''),
                sample.get('bytes1', ''), sample.get('bytes2', ''),
            ])

    de_samples = [sample for sample in samples if sample['role'] == 'de']
    with open(os.path.join(work_dir, 'metadata_de.csv'), 'w',
              newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['Directory', 'SRA', 'SampleID', 'Treatment',
                         'Genotype'])
        for sample in de_samples:
            writer.writerow([
                os.path.join(container_work_dir, 'runs', sample['sample_id']),
                sample['sra'], sample['sample_id'],
                sample['treatment'], sample['genotype'],
            ])

    with open(os.path.join(work_dir, 'metadata_qc.csv'), 'w',
              newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['Directory', 'SampleID'])
        for sample in samples:
            writer.writerow([
                os.path.join(container_work_dir, 'runs', sample['sample_id']),
                sample['sample_id'],
            ])

    # The R script reads contrasts without a header.
    contrasts = [('Genotype', 'D538G', 'Wildtype')]
    if quick and len([s for s in samples if s['genotype'] == 'Y537S']):
        contrasts.append(('Genotype', 'Y537S', 'Wildtype'))
    with open(os.path.join(work_dir, 'contrasts_de.csv'), 'w',
              newline='') as handle:
        writer = csv.writer(handle)
        for contrast in contrasts:
            writer.writerow(contrast)

    config = {
        'human': {
            'downloads': os.path.join(container_work_dir, 'downloads'),
            'index_dir': os.path.join(container_work_dir, 'index'),
            'default': 'gencode_basic',
            'index': {
                'gencode_basic': {
                    'gtfs': [GENCODE_GTF],
                    'fastas': [HG38_FASTA],
                    'extra_fastas': [],
                    'options': {
                        '-k': 31,
                        'infer_features': False,
                        'infer_dialect': True,
                        'gtf_name_tag': 'gene_name',
                        'gtf_type_tag': 'gene_type',
                        # Gene/transcript-only index: intronic/intergenic
                        # transcript models are unnecessary for DE and
                        # fingerprint validation and make the index
                        # genome-scale (hours to build).
                        'unprocessed_transcripts': False,
                        'intergenes': False,
                    },
                }
            },
        }
    }
    with open(os.path.join(work_dir, 'config.json'), 'w') as handle:
        json.dump(config, handle, indent=2)

    manifest = {
        'experiment': 'SRP093386',
        'manuscript_dir': manuscript_dir,
        'quick': quick,
        'de_samples': [sample['sample_id'] for sample in de_samples],
        'fingerprint_only_samples': [sample['sample_id'] for sample in samples
                                     if sample['role'] != 'de'],
        'contrasts': [
            {'factor': factor, 'experimental': experimental,
             'control': control}
            for factor, experimental, control in contrasts
        ],
        'design': '~Genotype' if quick else '~Treatment + Genotype',
    }
    with open(os.path.join(work_dir, 'manifest.json'), 'w') as handle:
        json.dump(manifest, handle, indent=2)
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manuscript-dir', required=True,
                        help='docsource/analysis directory of the repository')
    parser.add_argument('--work-dir', required=True,
                        help='host directory that will be mounted at /work')
    parser.add_argument('--container-work-dir', default='/work',
                        help='mount point of --work-dir inside the container')
    parser.add_argument('--skip-ena', action='store_true',
                        help='do not query ENA (offline/testing)')
    parser.add_argument('--de-only', action='store_true',
                        help='omit the fingerprint-only T-47D samples')
    parser.add_argument('--quick', action='store_true',
                        help='vehicle-only DE subset (fast mode)')
    parser.add_argument('--quick-count', type=int, default=3,
                        help='number of genotype groups in quick mode')
    args = parser.parse_args(argv)

    metadata_exp = read_csv(os.path.join(args.manuscript_dir,
                                         'metadata_exp.csv'))
    metadata_full = read_csv(os.path.join(args.manuscript_dir,
                                          'metadata.csv'))
    samples = select_samples(metadata_exp, metadata_full, quick=args.quick,
                             quick_count=args.quick_count)
    if args.de_only:
        samples = [sample for sample in samples if sample['role'] == 'de']

    if not args.skip_ena:
        for sample in samples:
            urls, sizes, layout = fetch_ena_fastqs(sample['sra'])
            if len(urls) != 2:
                raise RuntimeError('%s is not paired-end: %r' % (
                    sample['sra'], urls))
            sample['fastq1'], sample['fastq2'] = urls
            sample['bytes1'], sample['bytes2'] = sizes
            sample['layout'] = layout

    manifest = write_outputs(samples, args.work_dir, args.manuscript_dir,
                             args.container_work_dir, quick=args.quick)
    print(json.dumps(manifest, indent=2))
    if not args.skip_ena:
        total = sum(sample.get('bytes1', 0) + sample.get('bytes2', 0)
                    for sample in samples)
        print('total FASTQ bytes: %d (%.1f GB)' % (total, total / 1e9))
    return 0


if __name__ == '__main__':
    sys.exit(main())
