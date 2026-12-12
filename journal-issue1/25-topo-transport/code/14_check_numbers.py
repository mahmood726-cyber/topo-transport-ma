"""Assert the headline numbers quoted in manuscript.md against the result files. System python. Exit 1 on any mismatch."""
import json, os, glob, re, sys
import numpy as np, pandas as pd
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = os.path.join(P, "results")
md = open(os.path.join(P, "manuscript.md"), encoding="utf8").read()
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(R, "sim", "cell_*.csv")))]); g = d[d.gamma == 0.0]
hv = json.load(open(os.path.join(R, "homology_validation.json"))); eq = json.load(open(os.path.join(R, "equivalence_check.json")))
rh = json.load(open(os.path.join(R, "real_headline.json"))); rs = pd.read_csv(os.path.join(R, "real_summary.csv")); ps = pd.read_csv(os.path.join(R, "real_pair_summary.csv"))
bc = json.load(open(os.path.join(R, "bcg_check.json")))
H = g[g.ttype == "HOLE"]; G0 = g[g.ttype == "GAP0"]; O = g[g.ttype == "OUT"]; S = g[g.ttype == "SAFE"]
checks = [
 ("rows 92,000", len(d) == 92000), ("46,000 targets", len(g) == 46000),
 ("HOLE n 12000", len(H) == 12000), ("HOLE M1 8", H.f_M1.sum() == 8), ("HOLE M3 1469", H.f_M3.sum() == 1469), ("HOLE M2==M3", (H.f_M2 == H.f_M3).all()), ("HOLE M4 108", H.f_M4.sum() == 108),
 ("GAP0 102 of 4000", (len(G0) == 4000 and G0.f_M3.sum() == 102 and G0.f_M1.sum() == 102 and G0.f_M4.sum() == 0)),
 ("OUT 10000 all flagged", len(O) == 10000 and (O.f_M1 == 1).all() and (O.f_M3 == 1).all()),
 ("SAFE hull 36.1", round(100 * S.f_M1.mean(), 1) == 36.1), ("SAFE M3 22.2", round(100 * S.f_M3.mean(), 1) == 22.2), ("SAFE M4 0.005", round(100 * S.f_M4.mean(), 3) == 0.005),
 ("M3 flags none M2 passes", ((g.f_M3 == 1) & (g.f_M2 == 0)).sum() == 0), ("2786 M2 flag M3 pass all GOLD outside hull", (((g.f_M2 == 1) & (g.f_M3 == 0)).sum() == 2786) and g[(g.f_M2 == 1) & (g.f_M3 == 0)].grade.eq("GOLD").all() and g[(g.f_M2 == 1) & (g.f_M3 == 0)].in_hull.eq(0).all()),
 ("GAP label 109", (g.grade == "GAP").sum() == 109),
 ("curved safe coverage 80.0", round(100 * d[(d.gamma == .3) & (d.ttype == "SAFE")].covered.mean(), 1) == 80.0),
 ("curved OUT cov 11.4 bias -0.759", round(100 * d[(d.gamma == .3) & (d.ttype == "OUT")].covered.mean(), 1) == 11.4 and round(d[(d.gamma == .3) & (d.ttype == "OUT")].err.mean(), 3) == -0.759),
 ("curved hole cov 12.6 bias +0.193", (lambda x: round(100 * x.covered.mean(), 1) == 12.6 and round(x.err.mean(), 3) == 0.193)(d[(d.gamma == .3) & d.ttype.isin(["HOLE", "GAP0"])])),
 ("M3 pass/flag hole cov 13.5/3.9, n 14429/1571", (lambda x: (round(100 * x[x.f_M3 == 0].covered.mean(), 1), round(100 * x[x.f_M3 == 1].covered.mean(), 1), (x.f_M3 == 0).sum(), (x.f_M3 == 1).sum()) == (13.5, 3.9, 14429, 1571))(d[(d.gamma == .3) & d.ttype.isin(["HOLE", "GAP0"])])),
 ("linear coverage 93.6-94.0", all(93.5 < 100 * d[(d.gamma == 0) & (d.ttype.isin(t))].covered.mean() < 94.1 for t in (["SAFE"], ["OUT"], ["HOLE", "GAP0"]))),
 ("conf hole 15.2% rho .7 k40", abs(d[(d.dgm == "annulus") & (d.rho == .7) & (d.k == 40) & (d.gamma == 0)].groupby("rep").n_conf.first().gt(0).mean() - 0.152) < 0.0005),
 ("validation 120 clouds 0 mismatch", hv["random_clouds"]["n_clouds"] == 120 and hv["random_clouds"]["n_mismatch_gt_1e-6"] == 0), ("bottleneck 100 pairs diff 0", hv["bottleneck_cross"]["max_abs_diff_vs_persim"] == 0.0),
 ("torus 77 bars 22 long", hv["shapes"]["torus_R3_n300"]["pkg_n_H1_bars"] == 77 and hv["shapes"]["torus_R3_n300"]["pkg_bars_gt_25pct_of_max"] == 22),
 ("equivalence 160/0/0", eq["n_target_cases"] == 160 and eq["n_grade_differences"] == 0 and eq["n_clouds_with_different_confirmed_hole_count"] == 0),
 ("BCG package", abs(bc["pkg_ablat"]["intercept"] - 0.25147) < 1e-5 and abs(bc["pkg_ablat"]["slope"] + 0.02910) < 1e-5 and abs(bc["pkg_ablat"]["tau2"] - 0.07635) < 1e-5),
 ("real 463 targets 175 folds 0 GAP", rh["n_rows"] == 463 and rh["loso_folds"] == 175 and rh["GAP_targets"] == 0 and rh["loso_folds_with_confirmed_hole"] == 15),
 ("real grades", rh["grade_counts"] == {"SILVER": 205, "GOLD": 171, "BRONZE": 81, "NONE": 6}),
 ("real flags 91/87", (lambda a: a.M1_n_flagged == 91 and a.M3_n_flagged == 87 and round(a.M3_z2_flagged, 2) == 1.26 and round(a.M3_z2_pass, 2) == 1.08)(rs[rs.pair.str.startswith("ALL")].iloc[0])),
 ("real boot CIs", round(rh["M3_minus_pass_z2_boot_ci"][0], 2) == -0.22 and round(rh["M3_minus_pass_z2_boot_ci"][1], 2) == 1.13 and round(rh["M3_minus_pass_cov_boot_ci"][0], 2) == -0.13),
 ("one confirmed pair", ps[ps.n_h1_confirmed > 0].pair.tolist() == ["dat.tannersmith2016:aget1xpropmale"] and int(ps[ps.pair == "dat.tannersmith2016:aget1xpropmale"].n_subpop.iloc[0]) == 25),
 ("manuscript has no placeholders {{", "{{" not in md),
]
bad = [n for n, ok in checks if not bool(ok)]
for n, ok in checks: print("OK  " if ok else "FAIL", n)
sys.exit(1 if bad else 0)
