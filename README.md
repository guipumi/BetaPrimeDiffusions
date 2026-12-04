# Diffusions on the positive half-line with beta prime invariant law: eigenfunction expansions and martingale estimating functions: code and data

Code and data accompanying the paper

> G. Pumi. *Diffusions on the positive half-line with beta prime invariant law: eigenfunction expansions and martingale estimating functions*. (manuscript)

The paper constructs diffusion processes on (0, ∞) whose invariant law is the beta prime distribution, obtained from Jacobi diffusions through the odds transformation, studies their probabilistic properties, and estimates the parameters of discretely observed data with an optimal martingale estimating function. This repository contains everything needed to reproduce the figures, the Monte Carlo study and the application of the paper.

Archived version: <https://doi.org/10.5281/zenodo.24769071> (Zenodo; this DOI always resolves to the latest version).

## Contents

| Folder | Content | Paper |
|---|---|---|
| `application/fit_bp.R` | Estimation of the beta prime diffusion from a series (martingale estimating function, plug-in and sandwich covariances). Can be used on its own: `Rscript application/fit_bp.R data.csv --col=NAME` or, from R, `source("fit_bp.R"); run_bp(y, Delta = 1)`. | Section 6 |
| `application/goiania/` | Application to the daily mean wind speed at the INMET station A002 (Goiânia, Brazil): script `app_goiania.R`, input series in `data/`, tables and figures in `results/`. | Section 8 and Supplement S3 |
| `MC/` | Monte Carlo study: `mc_bp.R` (simulation and estimation), `mc_summary.R` (tables), `mc_figures.R` (figures); the replications of the three scenarios are in `mc_cen1`, `mc_cen2`, `mc_cen3`. | Section 7 and Supplement S2, S4 |
| `figures/figures.R` | Figures illustrating the theory (drift and diffusion coefficients, transition densities, sample paths). | Supplement S1 |
| `Dados_INMET/` | `preprocess_inmet.py`, which builds the daily series from the raw INMET files (the raw files are **not** included; see `Dados_INMET/README.md`). | Section 8 |
| `reproducibility/` | `run_all.sh` re-runs everything and compares it with the reference results in `reproducibility/reference/`; see `reproducibility/README.md`. | |

## Requirements

R (>= 4.3) with the packages `BTSR`, `ggplot2`, `ggpubr`, `cowplot`; python3 with `numpy` and `pandas` (only to rebuild the daily series from the raw INMET files).

## Quick start

```bash
# application: fit, tests, bootstrap bands, tables and figures of the paper
cd application/goiania && Rscript app_goiania.R

# Monte Carlo summaries from the replications stored in MC/
cd MC && Rscript mc_summary.R mc_cen1 && Rscript mc_figures.R . figures_out

# a quick end-to-end check (a few minutes): everything except the full Monte Carlo
cd reproducibility && bash run_all.sh --skip-data
```

The full Monte Carlo study (5000 replications per scenario and sample size) takes many hours: `bash run_all.sh --full-mc --cores=N`.

## Data

The folder `application/goiania/data/` holds the daily mean wind speed series used in the paper (columns `date`, `wind_speed_daily_mean`, `n_hours`), derived from the hourly records of the automatic station A002 of the Brazilian National Institute of Meteorology (INMET). See `application/goiania/data/README.md` for the provenance, the processing and the terms of use.

## Licenses

* Code: MIT License (file `LICENSE`).
* Derived data (`application/goiania/data/`) and the Monte Carlo results: Creative Commons Attribution 4.0 International (CC BY 4.0), see `LICENSE-DATA.md`. The original hourly records are produced by INMET and are not redistributed here.

## How to cite

Please cite the paper and this repository (see `CITATION.cff`; the DOI of the archived version is given in the paper).

## Authors

Guilherme Pumi, Universidade Federal do Rio Grande do Sul, Brazil.
