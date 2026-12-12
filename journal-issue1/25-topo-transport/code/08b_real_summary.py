"""Summary of real-data LOSO (results/real_loso_rows.csv, real_pair_summary.csv) -> results/real_summary.csv, real_headline.json"""
import os, json
import numpy as np, pandas as pd
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
d = pd.read_csv(os.path.join(R, "real_loso_rows.csv")); s = pd.read_csv(os.path.join(R, "real_pair_summary.csv"))
rows = []
for pair, g in list(d.groupby("pair")) + [("ALL (pooled rows)", d)]:
    r = dict(pair=pair, n_targets=len(g), coverage_all=g.covered.mean(), mean_z2_all=(g.z**2).mean())
    for m in ("M1", "M2", "M3", "M4"):
        f = g[f"f_{m}"] == 1
        r[f"{m}_n_flagged"] = int(f.sum())
        r[f"{m}_cov_flagged"] = g.covered[f].mean() if f.any() else np.nan
        r[f"{m}_cov_pass"] = g.covered[~f].mean() if (~f).any() else np.nan
        r[f"{m}_z2_flagged"] = (g.z[f]**2).mean() if f.any() else np.nan
        r[f"{m}_z2_pass"] = (g.z[~f]**2).mean() if (~f).any() else np.nan
    rows.append(r)
t = pd.DataFrame(rows); t.to_csv(os.path.join(R, "real_summary.csv"), index=False)
# cluster (pair) bootstrap for pooled M3 difference in coverage and z2 -- 6 pairs only, descriptive
rng = np.random.default_rng(11); pairs = d.pair.unique(); B = []
for _ in range(2000):
    ch = rng.choice(pairs, len(pairs)); g = pd.concat([d[d.pair == p] for p in ch])
    f = g.f_M3 == 1
    if f.any() and (~f).any(): B.append(((g.z[f]**2).mean() - (g.z[~f]**2).mean(), g.covered[f].mean() - g.covered[~f].mean()))
B = np.array(B)
head = dict(n_rows=int(len(d)), grade_counts=d.grade.value_counts().to_dict(), pairs_with_confirmed_hole_full_cloud=s[s.n_h1_confirmed > 0].pair.tolist(),
            loso_folds_with_confirmed_hole=int(d.groupby(["pair", "cluster"]).n_conf_train.first().gt(0).sum()),
            loso_folds=int(d.groupby(["pair", "cluster"]).ngroups), GAP_targets=int((d.grade == "GAP").sum()),
            M3_minus_pass_z2_boot_ci=[float(np.percentile(B[:, 0], 2.5)), float(np.percentile(B[:, 0], 97.5))] if len(B) else None,
            M3_minus_pass_cov_boot_ci=[float(np.percentile(B[:, 1], 2.5)), float(np.percentile(B[:, 1], 97.5))] if len(B) else None, n_boot_ok=int(len(B)))
json.dump(head, open(os.path.join(R, "real_headline.json"), "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(json.dumps(head, indent=1)); print(t.round(3).T.to_string())
