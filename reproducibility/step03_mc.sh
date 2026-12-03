#!/usr/bin/env bash
## step03_mc.sh <outdir> <R> <cores> : runs mc_bp.R for the three scenarios of the paper (same seeds as the shipped runs)
OUTD=$1; R=$2; CORES=$3; HERE="$(cd "$(dirname "$0")" && pwd)"; MAIN="$(dirname "$HERE")"; FIT="$MAIN/application/fit_bp.R"
cd "$MAIN/MC" || exit 1
Rscript mc_bp.R --R=$R --n=250,500,1000,1500 --alpha=15.7 --beta=18.3 --sigma=0.214 --m=200 --seed=20241 --cores=$CORES --fit="$FIT" --out="$OUTD/mc_cen1"
Rscript mc_bp.R --R=$R --n=250,500,1000,1500 --alpha=5    --beta=6    --sigma=0.3   --m=200 --seed=20241 --cores=$CORES --fit="$FIT" --out="$OUTD/mc_cen2"
Rscript mc_bp.R --R=$R --n=250,500,1000,1500 --alpha=2    --beta=4    --sigma=0.2   --m=500 --seed=20241 --cores=$CORES --fit="$FIT" --out="$OUTD/mc_cen3"
