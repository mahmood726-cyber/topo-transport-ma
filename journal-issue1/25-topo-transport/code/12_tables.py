"""Manuscript tables (markdown) from results/*.csv -> results/tables.md. System python."""
import os, numpy as np, pandas as pd
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
det = pd.read_csv(os.path.join(R, "sim_detection.csv")); est = pd.read_csv(os.path.join(R, "sim_estimation.csv"))
agree = pd.read_csv(os.path.join(R, "sim_agreement.csv")); rs = pd.read_csv(os.path.join(R, "real_summary.csv")); ps = pd.read_csv(os.path.join(R, "real_pair_summary.csv"))
L = []
def pct(x): return f"{100*x:.1f}"
# Table 1: detection by scenario
L += ["**Table 1. Proportion of targets flagged (%), by scenario, target type and check (500 replicates per cell; 95% Monte Carlo interval half-width in brackets omitted for space, see `results/sim_detection.csv`).** M1 hull; M2 hull or nearest-neighbour distance (no topology); M3 package certificate (passes only GOLD or SILVER); M4 GAP label alone.", "",
      "| Scenario | k | Target | n targets | M1 | M2 | M3 | M4 |", "|---|---|---|---|---|---|---|---|"]
order = {"HOLE": 0, "GAP0": 1, "OUT": 2, "SAFE": 3}
for (dgm, rho, k), g in det.groupby(["dgm", "rho", "k"], sort=False):
    name = {"blob": "disc", "clusters": "two clusters"}.get(dgm, f"annulus, inner radius {rho}")
    for _, r in g.sort_values("ttype", key=lambda s: s.map(order)).iterrows():
        tt = {"HOLE": "empty centre (unsafe)", "GAP0": "between clusters (unsafe)", "OUT": "outside hull (unsafe)", "SAFE": "safe"}[r.ttype]
        L.append(f"| {name} | {k} | {tt} | {r.n_targets} | " + " | ".join(pct(r[f"{m}_flag"]) for m in ("M1", "M2", "M3", "M4")) + " |")
# Table 2: estimation pooled
e = est.copy(); e["cn"] = e.coverage * e.n; e["bn"] = e.bias * e.n; e["sq"] = e.rmse**2 * e.n
p = e[e.method.isin(["M0", "M3"])].groupby(["gamma", "group", "method", "decision"]).agg(n=("n", "sum"), c=("cn", "sum"), b=("bn", "sum"), s=("sq", "sum")).reset_index()
L += ["", "**Table 2. Transported-estimate performance (pooled over all ten scenario cells and both k).** Bias = mean(estimate - truth); RMSE; coverage of the nominal 95% Wald interval. `no check` = all targets of that type; `M3 passes`/`M3 flagged` split the same targets by the certificate.", "",
      "| Effect surface | Target type | Subset | n | Bias | RMSE | Coverage (%) |", "|---|---|---|---|---|---|---|"]
gname = {0.0: "linear (model correct)", 0.3: "curved (model wrong)"}; grp = {"SAFE": "safe", "UNSAFE:OUT": "outside hull", "UNSAFE:HOLE/GAP0": "empty region inside hull"}
for g in (0.0, 0.3):
    for gk in ("SAFE", "UNSAFE:OUT", "UNSAFE:HOLE/GAP0"):
        for m, dec, lab in (("M0", "all", "no check"), ("M3", "pass", "M3 passes"), ("M3", "flagged", "M3 flagged")):
            r = p[(p.gamma == g) & (p.group == gk) & (p.method == m) & (p.decision == dec)]
            if r.empty: L.append(f"| {gname[g]} | {grp[gk]} | {lab} | 0 | - | - | - |"); continue
            r = r.iloc[0]; L.append(f"| {gname[g]} | {grp[gk]} | {lab} | {int(r.n)} | {r.b/r.n:+.3f} | {np.sqrt(r.s/r.n):.3f} | {pct(r.c/r.n)} |")
# Table 3: real data
L += ["", "**Table 3. Real meta-analyses: modifier-cloud topology and leave-one-study-out (LOSO) behaviour of the checks.** Holes = persistent H1 features on the full cloud (confirmed = bootstrap-gated, 100 resamples). Flagged = targets failing the check. z2 = mean squared standardised prediction error (1 is calibrated).", "",
      "| Dataset : modifier pair | Rows | Studies | Distinct points | H1 features (confirmed) | LOSO targets | Flagged M1 | Flagged M3 | z2 passed M3 | z2 flagged M3 |", "|---|---|---|---|---|---|---|---|---|---|"]
for _, r in rs[~rs.pair.str.startswith("ALL")].iterrows():
    q = ps[ps.pair == r.pair].iloc[0]
    f = lambda v: "-" if pd.isna(v) else f"{v:.2f}"
    L.append(f"| {r.pair} | {q.n_rows} | {q.n_clusters} | {q.n_unique_points} | {q.n_h1} ({q.n_h1_confirmed}) | {r.n_targets} | {r.M1_n_flagged} | {r.M3_n_flagged} | {f(r.M3_z2_pass)} | {f(r.M3_z2_flagged)} |")
a = rs[rs.pair.str.startswith("ALL")].iloc[0]
L.append(f"| All pairs pooled | | | | | {a.n_targets} | {a.M1_n_flagged} | {a.M3_n_flagged} | {a.M3_z2_pass:.2f} | {a.M3_z2_flagged:.2f} |")
open(os.path.join(R, "tables.md"), "w", encoding="utf8").write("\n".join(L) + "\n")
print("\n".join(L))
