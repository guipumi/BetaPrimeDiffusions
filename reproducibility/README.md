# Reproducibility

`run_all.sh` re-runs, with one command, the application, the Monte Carlo check, the summaries and the figures of the paper "Beta prime diffusions". Nothing of the repository is overwritten: everything is written to `output/`, which is then compared with the reference results stored in `reference/`.

```bash
cd reproducibility
bash run_all.sh                 # steps 0-6; quick Monte Carlo check (100 replications per scenario and sample size)
bash run_all.sh --full-mc       # same, plus the complete Monte Carlo (R = 5000; many hours)
bash run_all.sh --skip-data     # skip the rebuild of the daily series from the raw INMET files
```

Options: `--skip-app`, `--mc-reps=N`, `--cores=N`. After an interruption, `--full-mc` skips the (scenario, n) pairs already finished in `output/03b_mc_full`. If the raw INMET archives are not in `../Dados_INMET/`, step 1 is skipped automatically.

Requirements: R >= 4.3 with `BTSR`, `ggplot2`, `ggpubr`, `cowplot`; python3 with `numpy` and `pandas`.

| Step | What is run | What is checked |
|---|---|---|
| 00 | versions of R, python and packages, `RNGkind` | records the environment |
| 01 | `preprocess_inmet.py diario A002` on the raw INMET archives | rebuilt series against the CSV files in `application/goiania/data` |
| 02 | `app_goiania.R` (fit, Domínguez-Lobato tests, bootstrap bands, sensitivity, tables, figures) | against `reference/02_application` |
| 03a | `mc_bp.R` with the seeds of the three scenarios, first N replications per n | replication by replication against `MC/mc_cen*/mc_n*.rds` |
| 03b | (`--full-mc`) complete Monte Carlo | idem, 5000 replications |
| 04 | `mc_summary.R` (tables, QQ plots) and `mc_figures.R` (boxplots, pairs) | against `reference/04_mc_summary` |
| 05 | `figures.R` (figures of the theory) | PDFs for visual inspection |
| 06 | `manifest.csv`: size, md5 and numeric md5 (6 significant digits) of every output file | automatic comparison with `reference/manifest_reference.csv` |

PDF files differ in bytes (creation date) and are compared visually; CSV and tex files are compared numerically. `cairo_fallback.R` makes the figure scripts work on R installations without Cairo support.
