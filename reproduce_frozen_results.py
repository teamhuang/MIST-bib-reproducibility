from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
for rel in [
    "data_frozen/exp_real_external_brca.csv",
    "data_frozen/exp_gse183947_raw_counts.csv",
    "data_frozen/DS2_COVID_n2_detail.csv",
    "analysis/trial_summary.csv",
    "analysis/seqc_recomputed_split_metrics.csv",
]:
    p = root / rel
    if not p.exists():
        print(f"MISSING\t{rel}")
        continue
    d = pd.read_csv(p)
    print(f"{rel}\trows={len(d)}\tcolumns={len(d.columns)}")
    if {"dataset", "method", "rmse", "rho"}.issubset(d.columns):
        print(d.groupby(["dataset", "method"])[["rmse", "rho"]].mean().to_string())
    if {"subset", "method", "rmse", "rho"}.issubset(d.columns):
        print(d.groupby(["subset", "method"])[["rmse", "rho"]].mean().to_string())
