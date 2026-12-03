#!/usr/bin/env bash
## =============================================================================
## run_all.sh -- reproduces everything of the paper "Beta prime diffusions" that
## was NOT originally run on this machine, and records a manifest for comparison.
##
## Usage (from this folder):   bash run_all.sh [options]
##   --skip-data        skip step 1 (rebuild of the daily series from the INMET zips; slowest I/O step)
##   --skip-app         skip step 2 (application: fit, Domínguez-Lobato tests, bootstrap bands, tables, figures)
##   --mc-reps=N        replications per (scenario, n) in the quick MC seed check (default 100)
##   --full-mc          ALSO re-run the complete Monte Carlo (R = 5000, 3 scenarios x 4 sample sizes);
##                      takes many hours; results go to output/03b_mc_full and are compared with the shipped ones
##   --cores=N          cores for the Monte Carlo (default: all but one)
## Everything is written to ./output  (the original files of the project are never overwritten).
## Requirements: R >= 4.3 with BTSR, ggplot2, ggpubr, cowplot; python3 with numpy and pandas.
## =============================================================================
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; MAIN="$(dirname "$HERE")"; OUT="$HERE/output"; LOG="$OUT/logs"
SKIP_DATA=0; SKIP_APP=0; MCREPS=100; FULL=0
CORES=$(Rscript -e 'cat(max(1, parallel::detectCores() - 1))' 2>/dev/null || echo 1)
for a in "$@"; do case $a in
  --skip-data) SKIP_DATA=1;; --skip-app) SKIP_APP=1;; --full-mc) FULL=1;;
  --mc-reps=*) MCREPS=${a#*=};; --cores=*) CORES=${a#*=};;
  *) echo "unknown option $a"; exit 1;; esac; done
mkdir -p "$OUT" "$LOG"; STATUS="$OUT/status.txt"; : > "$STATUS"
step() { # step <name> <command...>
  local n=$1; shift; local t0=$(date +%s)
  echo ">>> $n"; ( "$@" ) > "$LOG/$n.log" 2>&1; local rc=$?
  printf "%-28s exit=%d  time=%ds\n" "$n" $rc $(( $(date +%s) - t0 )) | tee -a "$STATUS"; }

## ---- 0. environment ---------------------------------------------------------
step 00_environment bash -c "uname -a; Rscript --version; python3 --version; Rscript -e 'print(sessionInfo()); print(RNGkind())'; python3 -c 'import numpy,pandas;print(numpy.__version__,pandas.__version__)'"

## ---- 1. daily series rebuilt from the raw INMET zips ---------------------------
if ls "$MAIN"/Dados_INMET/*.zip >/dev/null 2>&1 && [ $SKIP_DATA = 0 ]; then
  rm -rf "$OUT/01_data"; mkdir -p "$OUT/01_data"
  step 01_data bash -c "cd '$OUT/01_data' && cp '$MAIN/Dados_INMET/preprocess_inmet.py' . && for z in '$MAIN'/Dados_INMET/*.zip; do ln -s \"\$z\" .; done && python3 preprocess_inmet.py diario A002 && python3 '$HERE/step01_compare_data.py' '$OUT/01_data/diario/vento_diario_A002.csv' '$MAIN/application/goiania/data' > '$OUT/01_data/compare_data.txt'; cat '$OUT/01_data/compare_data.txt'"
fi

if ! ls "$MAIN"/Dados_INMET/*.zip >/dev/null 2>&1; then echo "NOTE: no INMET zip files in Dados_INMET/ -> step 01 (rebuild of the daily series) skipped; see Dados_INMET/README.md"; fi

## ---- 2. application (full app_goiania.R, nothing truncated) ------------------------
if [ $SKIP_APP = 0 ]; then
  rm -rf "$OUT/02_application"; mkdir -p "$OUT/02_application/data"
  cp "$MAIN/application/goiania/app_goiania.R" "$MAIN/application/fit_bp.R" "$OUT/02_application/"
  cp "$MAIN"/application/goiania/data/*.csv "$OUT/02_application/data/"
  step 02_application bash -c "cd '$OUT/02_application' && Rscript app_goiania.R"
fi

## ---- 3. Monte Carlo: quick seed check (same seeds as the shipped runs; first N replications) -------
rm -rf "$OUT/03a_mc_check"; mkdir -p "$OUT/03a_mc_check"
step 03a_mc_check bash "$HERE/step03_mc.sh" "$OUT/03a_mc_check" "$MCREPS" "$CORES"
step 03a_mc_compare Rscript "$HERE/step03_compare.R" "$OUT/03a_mc_check" "$MAIN/MC" "$MCREPS"

## ---- 3b. Monte Carlo: full rerun (optional) ------------------------------------------------------
if [ $FULL = 1 ]; then
  mkdir -p "$OUT/03b_mc_full"     # finished (scenario, n) files are skipped if you re-run after an interruption
  step 03b_mc_full bash "$HERE/step03_mc.sh" "$OUT/03b_mc_full" 5000 "$CORES"
  step 03b_mc_compare Rscript "$HERE/step03_compare.R" "$OUT/03b_mc_full" "$MAIN/MC" 5000
fi

## ---- 4. MC summaries and figures (from the shipped replications, and from the full rerun if present) -----
rm -rf "$OUT/04_mc_summary"; mkdir -p "$OUT/04_mc_summary"
for k in 1 2 3; do mkdir -p "$OUT/04_mc_summary/mc_cen$k"; cp "$MAIN"/MC/mc_cen$k/mc_n*.rds "$MAIN/MC/mc_cen$k/mc_setup.rds" "$OUT/04_mc_summary/mc_cen$k/"; done
step 04a_mc_summary bash -c "cd '$MAIN/MC' && for k in 1 2 3; do Rscript mc_summary.R '$OUT/04_mc_summary/mc_cen'\$k --fit='$MAIN/application/fit_bp.R'; done"
step 04b_mc_figures env R_PROFILE_USER="$HERE/cairo_fallback.R" Rscript "$MAIN/MC/mc_figures.R" "$OUT/04_mc_summary" "$OUT/04_mc_summary/figures"

## ---- 5. theory figures --------------------------------------------------------------------------
rm -rf "$OUT/05_theory_figures"; mkdir -p "$OUT/05_theory_figures"
step 05_theory_figures bash -c "cd '$OUT/05_theory_figures' && cp '$MAIN/figures/figures.R' . && R_PROFILE_USER='$HERE/cairo_fallback.R' Rscript figures.R"

## ---- 6. manifest -----------------------------------------------------------------------------------
step 06_manifest Rscript "$HERE/step06_manifest.R" "$OUT"
echo; echo "===== STATUS ====="; cat "$STATUS"
echo; echo "Done. Send back (or just tell Claude that it finished): $OUT/manifest.csv, $OUT/status.txt and the folder $OUT"
