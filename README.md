# dindex — a bounded two-group dominance index, developed for marine giant-virus communities

`dindex` computes the **D-index**, a single number that summarises the balance between two groups
of taxa in a sample. It was developed for the two dominant marine giant-virus orders,
*Imitervirales* (**I**) and *Algavirales* (**A**), which together account for most of the
giant-virus PolB coverage detected at SPOT and in Tara Oceans, so that their balance
describes which of the two orders dominates:

$$D = \frac{I - A}{I + A} = \tanh\!\left(\tfrac{1}{2}\ln\frac{I}{A}\right)$$

The second equality holds when **I > 0 and A > 0**. When one group has zero abundance the
right-hand side is understood as a limit (D = −1 or +1), and D is undefined when **I + A = 0**.
The index itself never needs a pseudocount; log-ratio computations in the manuscript use a
pseudocount of 10⁻³ (with 10⁻⁴ and 10⁻² sensitivity checks) only for that log scale.

- **I** is the summed abundance of *Imitervirales* (the "plus" group in the giant-virus study).
- **A** is the summed abundance of *Algavirales* (the "minus" group).

D runs from **−1** (only A detected) through **0** (equal abundance) to **+1** (only I detected).
Because it is a function of the ratio I/A, D is unchanged by sequencing depth, by normalisation
to relative abundance, or by any factor applied equally to both groups.

**Scope.** The arithmetic is not virus-specific: D is a bounded balance between any two groups
measured on the same scale (two clades or ecotypes, warm- versus cold-associated lineages,
copiotrophs versus oligotrophs, two functional gene families), and the input may be read counts,
coverage, TPM, relative abundance or cell counts. Two conditions travel with the index: both groups
must be detectable in the same assay, and their combined share must represent a meaningful part of
the community. D remains a **relative** measure, so it cannot compare absolute abundances across
samples. The validation reported here is the giant-virus application; `docs/METHODS_TEMPLATE.md`
describes how to adapt the index to another pair.

This repository contains (i) the `dindex` implementation used for that application and (ii) the
**analysis code for the accompanying manuscript**:

> Feng, J., Hou, S. *et al.* Recurrent warming-associated shifts in marine giant-virus dominance
> across scales. (in submission).

---

## Reproduction package: data, analysis and figure code for the manuscript

The current release is **dindex 0.1.2** (released 24 November 2026), the reviewer release. It is a
documentation-only update of 0.1.1: the projection model is now described as an ensemble of ridge
regression and a random forest, the PolB catalogues are supplied as Supplementary Data 1 and 1b, and
references to earlier drafts were removed. The built artefacts (wheel, source archive and documentation) are attached to the GitHub release.

This repository is the reproduction package promised by the manuscript's Code availability statement:

> The dindex Python/R toolkit for calculating, quality-controlling and calibrating the D-index for
> user-specified taxon pairs, with tests, worked examples and a reporting checklist, is available at
> https://github.com/Jianyi-Feng/dindex. Code for heatwave and calibration analyses, cross-validation,
> CMIP6 projections, dominance-front analysis and figure generation is available in the same repository,
> with software environments and random seeds.

It therefore contains, next to the toolkit, the study-specific analysis code (`analysis/`), the inputs
those analyses start from (`raw_tables/`), the deposited derived tables (`processed_tables/`, including
Supplementary Data 1–14, Supplementary Tables 1–20 and the per-figure source data) and the production figure
code (`figures/scripts/`, main Figs. 1–5 and Extended Data Figs. 1–9). `docs/REPRODUCING_FIGURES.md` walks
through the full chain raw table -> analysis script -> processed table -> figure and states which archive
provides which raw input; `MANIFEST_sha256.csv` records the size and SHA-256 of every tracked file except itself (219 entries), so a download can be checked row by row.

---

## Repository layout

| Path | Contents |
|---|---|
| `src/dindex/` | Python package: `core.py` (D-index), `calibrate.py` (sensitivity, zero point, seasonal baseline, pair screening), `cli.py` (command line) |
| `R/dindex.R` | Base-R implementation of the same functions |
| `tests/` | `pytest` suite (Python) and `test_dindex.R` (R) |
| `docs/` | Adaptable Methods paragraph (`METHODS_TEMPLATE.md`), reporting checklist, and the end-to-end reproduction guide (`REPRODUCING_FIGURES.md`) |
| `examples/` | Worked SPOT + Tara example and a small toy count table for the CLI |
| `raw_tables/` | **Raw input tables** used by the manuscript analyses (sample-level D values, Tara predictors, CMIP6 latitude–year field, network edge/node lists, rhodopsin metadata) |
| `analysis/` | Analysis scripts, including `Predict_D-index.py` (the final seven-predictor framework; needs optional external inputs, see the file header): SPOT time series, heatwave inference, Tara calibration and validation, CMIP6 projections and dominance fronts, genome tables, pN/pS and the association network |
| `processed_tables/` | **Analysis and figure output tables**: Supplementary Data 1–14 (including the curated gene list, Data 14), Supplementary Tables 1–20, figure source data for main Figs. 1–5 and Extended Data Figs. 1–9, model and statistics tables, genome microdiversity, phylogenies, gridded CMIP6 fields |
| `figures/` | Figure-generation scripts: `figures/scripts/` holds the Nature-spec production scripts for main Figs. 1–5, Extended Data Figs. 1–9 and Supplementary Figs. 1–5; see `figures/README.md` |
| `outputs/` | Created at run time by the analysis and figure scripts (not tracked by git) |
| `RUN.md`, `run_checks.sh` | How to verify and rerun the package on any machine |

## Install

```bash
git clone https://github.com/Jianyi-Feng/dindex.git
cd dindex
pip install -e .                 # from this folder; core needs numpy, pandas, scipy
pip install -e ".[calibrate]"    # adds statsmodels for the calibration helpers
```

For R, run `source("R/dindex.R")`. It uses base R only, with an optional `d_from_phyloseq()` helper.

Requires Python >= 3.9.

## Quick start

### Command line

```bash
# abundance: samples x features (first column = sample IDs); taxonomy: feature ID + one column per rank
dindex compute --abundance counts.tsv --taxonomy taxonomy.tsv --rank genus \
               --plus Prochlorococcus --minus Synechococcus --counts --min-share 0.2 -o D.tsv

dindex calibrate --table D_env.tsv --driver temperature   # sensitivity + temperature at D = 0
dindex baseline  --table D_dates.tsv --date date --baseline-end 2013-12-31 -o residuals.tsv
```

Several labels can be pooled into one side, e.g. `--plus Imitervirales Pimascovirales`.
Use `--features-as rows` when features are rows. Instead of `--counts`, use `--bootstrap 2000`
for coverage or TPM tables.

### Python

```python
import pandas as pd, dindex
from dindex import calibrate

counts = pd.read_csv("counts.tsv", sep="\t", index_col=0)                    # samples x features
tax = pd.read_csv("taxonomy.tsv", sep="\t").set_index("feature")["order"]     # feature -> group
d = dindex.d_from_table(counts, tax, plus="Imitervirales", minus="Algavirales", min_share=0.5)
d[["D", "share", "qc"]]

dindex.d_index(p_abundance, m_abundance)          # vectorised core formula
dindex.d_ci_counts(n_plus_reads, n_minus_reads)   # Beta (Jeffreys) interval for read counts
dindex.d_ci_bootstrap(coverage, tax, "A", "B")    # feature-composition sensitivity interval

calibrate.sensitivity(df, "temperature", covariates=["size_fraction"], cluster="station")
calibrate.zero_point(df, "temperature", group="station")
calibrate.seasonal_baseline(df, "date", baseline_end="2013-12-31")
```

### R

```r
source("R/dindex.R")
d <- d_from_table(counts, taxonomy_vector, plus = "Imitervirales", minus = "Algavirales", min_share = 0.5)
d_ci_counts(d$plus, d$minus)
d_from_phyloseq(ps, rank = "Order", plus = "Imitervirales", minus = "Algavirales")
d_zero_point(df, "temperature", group = "station")
```

The generic command-line and API use the neutral names `plus` (= I) and `minus` (= A).

## What the output columns mean

| Column | Meaning |
|---|---|
| `plus`, `minus`, `total` | Summed abundance of P, of M, and of all features mapped in the taxonomy |
| `D` | The index; `NaN` when P + M = 0 |
| `log_ratio` | ln(P/M); ±inf for zeros unless `--pseudocount` is set. D itself never needs a pseudocount |
| `share` | (P + M)/total: how much of the table the index summarises |
| `qc` | `ok`, `undefined` (P + M = 0), `low_share` or `low_total` |
| `D_lower`, `D_upper` | 95% interval: Beta credible interval for read counts (`--counts`), descriptive feature-composition sensitivity interval otherwise (`--bootstrap`) |
| `n_plus_features`, `n_minus_features` | Number of non-zero features on each side |

## Using D well

1. **Choose the pair before testing it.** A good pair is abundant (high `share`) and responds in
   opposite directions to the gradient of interest. Derive it on one dataset and test it on
   independent data. `calibrate.screen_pairs()` ranks candidate pairs, but screening many pairs
   inflates false positives, so treat its output as hypotheses.
2. **Read D as change against a local baseline.** In the giant-virus study, D's sensitivity to
   temperature was similar across size fractions and between a coastal time series and the open
   ocean. Its zero point was not: D = 0 fell between 10 and 23 °C depending on fraction and system.
3. **Keep the compositional caveats.** D is a relative measure. It does not give absolute abundance,
   and extraction or mapping biases that differ between the two groups change it.
4. **Handle zeros explicitly.** Samples where one group is absent have D = ±1, which is a valid value.
   Samples where both are absent are undefined.
5. **Respect dependence.** Use cluster-robust errors for repeated samples from a station (`cluster=`),
   autocorrelation-robust errors for time series (`hac_lags=`), and year- or event-level inference for
   anomalies from `seasonal_baseline()`.

See `docs/REPORTING_CHECKLIST.md` for a minimum reporting standard and `docs/METHODS_TEMPLATE.md`
for an adaptable Methods paragraph.

## Data

Data availability statements, following the manuscript:

- **Newly generated SPOT metagenomic reads** — NCBI Sequence Read Archive, BioProject
  [`PRJNA1536449`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1536449)
- **Previously released viral metagenomes** — JGI Genome Portal, proposal ID `2799`
- **Previously released 0.2–1.2 µm size-fraction samples** — BioProject
  [`PRJNA814250`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA814250)
- **Nucleocytoviricota and Mirusviricota MAGs** (nucleotide and protein sequences) — figshare,
  [`https://doi.org/10.6084/m9.figshare.34419060.v7`](https://doi.org/10.6084/m9.figshare.34419060.v7)
- **Tara Oceans metagenomes** — ENA `PRJEB1787`, `PRJEB1788`, `PRJEB9740`
- **Tara Oceans 18S V9 OTU table** — Zenodo,
  [`https://doi.org/10.5281/zenodo.3768510`](https://doi.org/10.5281/zenodo.3768510)
- **Companion 16S and 18S rRNA amplicon series** from the same programme are described in our
  previous studies
- **CMIP6 fields** — the four Earth-system models used (CESM2-WACCM, IPSL-CM6A-LR, NorESM2-MM,
  UKESM1-0-LL) are public through the [ESGF archive](https://esgf-node.llnl.gov/)

The observation tables needed to rerun the analyses ship with this repository (`raw_tables/` and
`processed_tables/`), so no extra download is required to get started. The map and projection scripts need six gridded CMIP6 files (`cmip6_grid.npz`,
`cmip6_maps_2deg.npz`, `cmip6_aoa_2deg.npz` listed in
`tools/paths.py`), which are too large to track here; they are in the figshare deposit under
`07_CMIP6_gridded_fields/`. `RUN.md` says which scripts need them.

Run the static input check with:

```bat
python tools\check_data_layout.py
```

It only scans file names and never fails; the full four-step check (inputs, install, tests,
example) is `bash run_checks.sh`.

## Tests

```bash
pip install -e ".[test]"
set PYTHONPATH=src && python -m pytest -q    # Python suite (Windows)
Rscript tests/test_dindex.R             # R checks (needs Rscript)
```

Both suites reproduce the published SPOT D values exactly; the Python suite additionally reproduces the Tara D values.

## Citation

If you use the D-index, please cite the manuscript above and the archived release of this repository.
A `CITATION.cff` file is included; GitHub renders it as "Cite this repository".

## License

MIT — see `LICENSE`.
