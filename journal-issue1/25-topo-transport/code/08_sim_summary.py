"""Summaries of simulation (results/sim/cell_*.csv) -> results/sim_*.csv and sim_headline.json. System python (pandas, numpy)."""
import glob, os, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", "results")
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(R, "sim", "cell_*.csv")))], ignore_index=True)
M = ["M1", "M2", "M3", "M4"]
d["zero"] = 0; d["f_M0"] = 0
def rate_se(df, col):
    # cluster by (cell, rep): per-replicate mean then SE over replicates
    g = df.groupby(["cell", "rep"])[col].mean()
    return g.mean(), g.std(ddof=1) / np.sqrt(len(g)), len(df)
g1 = d[d.gamma == 0.0]  # flags do not depend on gamma
rows = []
for (dgm, rho, k, tt), df in g1.groupby(["dgm", "rho", "k", "ttype"]):
    r = dict(dgm=dgm, rho=rho, k=k, ttype=tt, n_targets=len(df))
    for m in M:
        p, se, _ = rate_se(df, f"f_{m}"); r[f"{m}_flag"] = p; r[f"{m}_se"] = se
    rows.append(r)
det = pd.DataFrame(rows); det.to_csv(os.path.join(R, "sim_detection.csv"), index=False)
# agreement M2 vs M3 and M1 vs M3
agree = g1.groupby(["dgm", "rho", "k"]).apply(lambda x: pd.Series(dict(
    M2_eq_M3=(x.f_M2 == x.f_M3).mean(), M1_eq_M3=(x.f_M1 == x.f_M3).mean(), M3_flag_not_M2=((x.f_M3 == 1) & (x.f_M2 == 0)).mean(),
    M2_flag_not_M3=((x.f_M2 == 1) & (x.f_M3 == 0)).mean(), conf_hole_rate=(x.groupby(["cell", "rep"]).n_conf.first() > 0).mean(),
    GAP_label_rate=(x.grade == "GAP").mean())), include_groups=False).reset_index()
agree.to_csv(os.path.join(R, "sim_agreement.csv"), index=False)
# estimation performance
def perf(df):
    e = df.err.to_numpy(); return pd.Series(dict(n=len(df), bias=e.mean(), rmse=np.sqrt((e**2).mean()), coverage=df.covered.mean(),
                                                 mean_se=df.se.mean()))
est = []
for gamma, dg in d.groupby("gamma"):
    for (dgm, rho, k), dc in dg.groupby(["dgm", "rho", "k"]):
        for grp, sub in (("SAFE", dc[dc.ttype == "SAFE"]), ("UNSAFE:OUT", dc[dc.ttype == "OUT"]),
                         ("UNSAFE:HOLE/GAP0", dc[dc.ttype.isin(["HOLE", "GAP0"])])):
            if not len(sub): continue
            for m in ["M0"] + M:
                for dec, ss in (("all", sub), ("pass", sub[sub[f"f_{m}"] == 0]), ("flagged", sub[sub[f"f_{m}"] == 1])):
                    if m == "M0" and dec != "all": continue
                    if not len(ss): continue
                    r = perf(ss); r = r.to_dict(); r.update(gamma=gamma, dgm=dgm, rho=rho, k=k, group=grp, method=m, decision=dec); est.append(r)
est = pd.DataFrame(est); est.to_csv(os.path.join(R, "sim_estimation.csv"), index=False)
# secondary label: material bias |err| > 0.10 (gamma = 0.3 and 0)
sec = []
for gamma, dg in d.groupby("gamma"):
    for m in M:
        big = dg.err.abs() > 0.10
        sens = dg.loc[big, f"f_{m}"].mean(); spec = 1 - dg.loc[~big, f"f_{m}"].mean()
        sec.append(dict(gamma=gamma, method=m, n_big=int(big.sum()), n_small=int((~big).sum()), P_flag_given_bias_gt_0p1=sens, P_pass_given_bias_le_0p1=spec))
pd.DataFrame(sec).to_csv(os.path.join(R, "sim_secondary_label.csv"), index=False)
# pooled primary Se/Sp over all scenarios by target type
pool = {}
for tt, df in g1.groupby("ttype"):
    pool[tt] = {m: rate_se(df, f"f_{m}")[:2] for m in M}
    pool[tt]["n_targets"] = int(len(df))
head = dict(n_rows=int(len(d)), n_cells=int(d.cell.nunique()), reps_per_cell=int(d.groupby("cell").rep.nunique().max()),
            pooled_flag_rate=pool, grade_counts=d[d.gamma == 0].grade.value_counts().to_dict(),
            hole_targets_gap_label=float((g1[g1.ttype == "HOLE"].grade == "GAP").mean()) if (g1.ttype == "HOLE").any() else None,
            hole_targets_none_label=float((g1[g1.ttype == "HOLE"].grade == "NONE").mean()) if (g1.ttype == "HOLE").any() else None,
            hole_targets_silver_gold=float(g1[g1.ttype == "HOLE"].grade.isin(["SILVER", "GOLD"]).mean()) if (g1.ttype == "HOLE").any() else None,
            M3_vs_M2_discordant=float((g1.f_M3 != g1.f_M2).mean()), M3_flag_while_M2_pass=int(((g1.f_M3 == 1) & (g1.f_M2 == 0)).sum()))
json.dump(head, open(os.path.join(R, "sim_headline.json"), "w"), indent=1, default=float)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(json.dumps(head, indent=1, default=float))
print(det.round(3).to_string()); print(agree.round(3).to_string())
