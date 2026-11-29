# Reduced manuscript validation

This directory contains the harness for the release gate described in
[`TESTING.md`](../TESTING.md): it re-runs a reduced version of the manuscript
experiment (SRP093386) through the published PISCES container and compares the
results with the manuscript fixtures in `docsource/analysis/`.

The workflow is manual (`.github/workflows/validate-manuscript.yml`) and runs
entirely on a GitHub Actions runner because it needs Docker, R/salmon (in the
image), and fast access to SRA/UCSC/EBI data.

## What it runs

- **8 MCF7 libraries** for differential expression: two replicates for
  `Vehicle`/`Estrogen` × `Wildtype`/`D538G`, so the published
  `D538G vs Wildtype` contrast can be estimated with a treatment term.
- **2 T-47D libraries** (same experiment) used only for the fingerprint test;
  they are run with `--no-salmon` because only the fingerprint VCF matters.
- A single `gencode_basic` GRCh38 **gene/transcript-only** index (GENCODE v32 +
  UCSC hg38; intronic/intergenic models disabled because they are not needed
  for DE/fingerprint checks and make the index genome-scale), cached after the
  first run.
- `summarize-qc -f` to produce a sample identity matrix.
- `summarize-expression` with `~Treatment + Genotype` and the
  `Genotype,D538G,Wildtype` contrast.

## Checks

`compare_results.py` compares against the manuscript files and fails the
workflow when the release-gate thresholds are not met:

- fingerprint pair scores overlap the manuscript's MCF7 pairs with rank
  correlation ≥ 0.85 and the MCF7-vs-T47D separation is ≥ 50 (the manuscript
  shows ~51 for MCF7/MCF7 and ~-161 for MCF7/T-47D);
- the D538G-vs-Wildtype log2 fold changes overlap ≥ 5000 genes with the
  Bahreini supplementary table, rank correlation ≥ 0.30 on the published
  significant genes, and sign concordance ≥ 0.65;
- every sample has a salmon `quant.sf`, fingerprint VCF, and
  `pct_human_mouse` file.

The report is printed to the workflow summary and uploaded as the
`manuscript-validation` artifact together with the fingerprint matrix, DE
table, and TPM matrix.

## Fast mode

For iteration, the workflow accepts `de_only=true` (skip the T-47D fingerprint
samples) plus `max_bytes`/`reads` to download only a leading byte range of each
FASTQ and trim it to N reads. A 250 MB range × 2M reads per file turns the DE
check into a ~40 minute run; use the default full-file, full-sample settings
for the release gate.

## Running it

From the GitHub Actions UI: **Actions → Validate manuscript experiment
(reduced) → Run workflow**. It can also be started with:

```bash
gh workflow run "Validate manuscript experiment (reduced)" \
  --ref <branch>
```

Downloads use `validation/download_fastq.py`, which splits each ENA file into
four concurrent HTTP range requests (a single ENA connection is rate-limited
to ~1.5 MB/s on GitHub runners).

## Running the pieces locally

`prepare_validation.py` needs only the Python standard library; the pipeline
commands need Docker (or a full salmon/R installation):

```bash
python3 validation/prepare_validation.py \
  --manuscript-dir docsource/analysis --work-dir work

docker pull ghcr.io/novartis/pisces:latest
docker run --rm -v "$PWD/work:/work" -w /work \
  ghcr.io/novartis/pisces:latest --config /work/config.json index -p 4
# ... download FASTQs listed in work/samples.tsv and run each sample ...
```
