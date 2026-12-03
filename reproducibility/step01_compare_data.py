#!/usr/bin/env python3
"""Compare the series rebuilt from the raw INMET zips with the slices shipped in application/goiania/data."""
import sys, pandas as pd
new = pd.read_csv(sys.argv[1]); d = sys.argv[2]
for f in ["2021_2025", "2016_2020", "2001_2025_full"]:
    old = pd.read_csv(f"{d}/goiania_daily_{f}.csv")
    x = new[(new.date >= old.date.iloc[0]) & (new.date <= old.date.iloc[-1])].reset_index(drop=True)
    ok = x.shape == old.shape and (x.date == old.date).all()
    if ok:
        both = x.wind_speed_daily_mean.notna() & old.wind_speed_daily_mean.notna()
        md = (x.wind_speed_daily_mean[both] - old.wind_speed_daily_mean[both]).abs().max()
        print(f"{f}: rows {len(x)} vs {len(old)}; NA pattern equal = {bool((x.wind_speed_daily_mean.isna() == old.wind_speed_daily_mean.isna()).all())}; "
              f"n_hours equal = {bool((x.n_hours == old.n_hours).all())}; max |diff| = {md:.3g}")
    else:
        print(f"{f}: SHAPE/DATES DIFFER: rebuilt {x.shape}, shipped {old.shape}")
