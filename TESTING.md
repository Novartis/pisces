# Testing PISCES

The suite is organized so that most functionality can be tested **without**
installing salmon or R/Bioconductor and without a full pipeline run. External
programs are either faked in-process or exercised through small local fixtures.

## Running the tests

```bash
pip install -e . pytest
python -m pytest            # fast suite, a few seconds
python -m pytest -q         # same, quiet
tox -e py312                # what CI runs
```

The fast suite needs no network, no salmon, no R, no DRMAA scheduler. It
currently runs ~120 tests in about 2.5 seconds.

## Test layers

| Layer | What it covers | External deps |
|-------|----------------|---------------|
| CLI/config (`test_cli.py`) | every subcommand parses, config paths/`$HOME` expansion, sample-type/libtype validation, pass-through args | none |
| Helpers (`test_utils.py`) | `long_substr` sample naming, SRA accession checks, salmon command construction, fastqp argument wiring | none |
| Orchestration (`test_run.py`) | output-dir rules, auto sample naming, libtype/sample-type selection, genotyping-failure handling, SRA and fastqp paths, salmon index selection | none (all faked) |
| Fingerprinting (`test_fingerprint.py`, `test_fingerprint_panel.py`, `test_scripts.py`) | k-mer counting → VCF/stats from synthetic gzipped FASTQs, hg38 panel invariants, genotype likelihoods, crosscheck pairs | `zgrep` (skipped if absent) |
| Index building (`test_index.py`) | tiny GTF+FASTA → transcripts FASTA, gene/transcript tables, annotation, intron/intergene features, salmon index invocation | salmon faked by a stub script |
| Submission (`test_submit.py`) | metadata → cluster/local job scripts, SRA vs FASTQ validation, arg pass-through | none (scripts not executed) |
| QC aggregation (`test_qc.py`) | run-directory discovery, fingerprint pairs generation | none |
| Manuscript data contract (`test_manuscript_data.py`) | SRP093386 script/config/metadata/contrasts/fingerprint/DE-table consistency | none |

The data-contract test keeps the manuscript's test experiment self-consistent:
every file referenced by `docsource/analysis/SRP093386.sh` exists, every `-i`
index name is defined in `docsource/analysis/config.json`, and
`metadata_exp.csv`, `contrasts.csv`, `fingerprint.txt` and the Bahreini
supplementary tables agree on sample IDs and columns.

## What still needs the real pipeline

These are intentionally excluded from the fast suite:

1. **Real salmon quantification** — needs an index and FASTQs. Covered
   indirectly by command construction and by the faked-salmon index test.
2. **R/Bioconductor summarization** — `summarize-expression` needs tximport,
   edgeR, DESeq2. There is currently no R test harness in CI.
3. **Real `pisces index`** — needs GENCODE GTF/GRCh38 FASTA downloads and a
   real salmon index build (hours).
4. **Docker image behavior** — the GHCR workflow smoke-tests
   `pisces --version` only.

## Release validation with the manuscript experiment (SRP093386)

The manuscript's experiment (`docsource/analysis/`) is the reference dataset.
A runnable harness for the reduced validation is provided in
[`validation/`](validation/README.md) and
[`.github/workflows/validate-manuscript.yml`](.github/workflows/validate-manuscript.yml):
it runs 8 MCF7 libraries (2 replicates for Vehicle/Estrogen × Wildtype/D538G) and
2 T-47D libraries through the published PISCES container, then compares the
fingerprint matrix and D538G-vs-Wildtype DE results against the manuscript
fixtures. It is a manual `workflow_dispatch` job with a cached reference index.

Recommended gate before a release, in increasing cost:

### A. Fast suite (every PR) — implemented
`python -m pytest`; covers data contracts plus unit/integration behavior.

### B. Container smoke test (manual, ~10 min)
Use the published image:

```bash
docker run --rm ghcr.io/novartis/pisces:latest --version
docker run --rm ghcr.io/novartis/pisces:latest summarize-expression -h
```

Then run a tiny two-sample subset through `pisces run` inside the container
(one Vehicle/Wildtype and one Estrogen/Wildtype library from
`metadata_exp.csv`) with a small pre-built index, and check that
`salmon/<index>/quant.sf`, `*.fastq_fingerprint.vcf`, `*.pct_human_mouse`, and
the fastqp outputs are produced. This exercises salmon, the bundled binary,
libtbb, and the fastqp path end to end.

### C. Reduction of the manuscript experiment (manual, ~1 h)
Run `pisces run` on 8–12 MCF7 libraries (two replicates per
Treatment×Genotype combination), then:

```bash
pisces summarize-qc -m metadata_exp.csv -f fingerprint.txt
pisces summarize-expression -m metadata_exp.csv -r Genotype -b Treatment \
    -c Vehicle -d "~Treatment + Genotype" -f contrasts.csv
```

Checks:
- `fingerprint.txt` clusters MCF7 samples together and T47D samples separately
  (compare with `docsource/analysis/fingerprint.txt`, which was produced with
  the same panel).
- DE fold changes for the Y537S/D538G vs Wildtype contrasts correlate with the
  published Bahreini tables (`bahreini_tableS4_MCF7_*.csv`); direction of effect
  for the top published genes should agree.
- QC tables: exonic/intronic/intergenic percentages within the published range.

### D. Full manuscript rerun (release candidate)
Run all 24 experiments from `metadata_exp.csv`, regenerate the four expression
matrices in `SRP093386.sh`, and compare the figures/DE tables qualitatively
against `docsource/analysis/`. This is the only step that requires the full
index suite (`gencode_basic`, `_nomask`, `_exonic`, `_exonic_nomask`) and a
compute cluster.
