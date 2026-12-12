"""Figures (300 dpi) from results/. System python (matplotlib, pandas). Example clouds use the simulation's own generators (seeded)."""
import os, sys, importlib.util
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", "results"); F = os.path.join(HERE, "..", "figures")
os.makedirs(F, exist_ok=True)
sys.path.insert(0, HERE)
# import the simulation's generators without running anything (3rd-party imports of the sim file need ripser; so re-declare via exec of the needed functions)
src = open(os.path.join(HERE, "03_simulate.py"), encoding="utf8").read()
ns = {"np": np}
exec(src[src.index("def draw_cloud"):src.index("def run_cell")], ns)
C = {"M1": "#0072B2", "M2": "#E69F00", "M3": "#D55E00", "M4": "#009E73"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100})
# ---- Fig 1: designs
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7))
specs = [("blob", 0.0, "Disc (no hole)"), ("annulus", 0.5, "Annulus (hole, inner radius 0.5)"), ("clusters", 0.0, "Two clusters (H0 gap)")]
for a, (dgm, rho, ttl) in zip(ax, specs):
    rng = np.random.default_rng(5); X = ns["draw_cloud"](dgm, rho, 40, rng)
    a.scatter(X[:, 0], X[:, 1], s=10, c="#444444", label="studies")
    tg = ns["draw_targets"](dgm, rho, 40, np.random.default_rng(9))
    for t, lab, x in tg:
        mk = {"SAFE": ("o", "#009E73"), "OUT": ("X", "#D55E00"), "HOLE": ("^", "#CC79A7"), "GAP0": ("^", "#CC79A7")}[t]
        a.scatter(x[0], x[1], marker=mk[0], c=mk[1], s=36, edgecolor="k", linewidth=.4, zorder=3)
    a.set_title(ttl, fontsize=8); a.set_aspect("equal"); a.set_xlim(-2.4, 2.4); a.set_ylim(-2.1, 2.1); a.set_xlabel("modifier 1"); a.set_ylabel("modifier 2" if a is ax[0] else "")
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", c="#444444", label="studies"), Line2D([], [], marker="o", ls="", mfc="#009E73", mec="k", label="safe target"),
     Line2D([], [], marker="X", ls="", mfc="#D55E00", mec="k", label="outside hull"), Line2D([], [], marker="^", ls="", mfc="#CC79A7", mec="k", label="inside hull, empty region")]
fig.legend(handles=h, loc="lower center", ncol=4, fontsize=7, frameon=False); fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(os.path.join(F, "figure1_designs.png"), dpi=300); plt.close(fig)
# ---- Fig 2: detection
det = pd.read_csv(os.path.join(R, "sim_detection.csv"))
def lab(r): return {"blob": "disc", "clusters": "clusters"}.get(r.dgm, f"annulus\nrho={r.rho}")
fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.0), sharey=True)
for a, (tt, ttl) in zip(axs, [("HOLE", "Target in empty centre of annulus"), ("GAP0", "Target between two clusters"), ("SAFE", "Safe target (fresh draw)")]):
    s = det[(det.ttype == tt) & (det.k == 40)].copy()
    s["lab"] = s.apply(lab, axis=1); x = np.arange(len(s))
    for j, m in enumerate(["M1", "M2", "M3", "M4"]):
        a.bar(x + (j - 1.5) * 0.2, s[f"{m}_flag"], 0.2, yerr=1.96 * s[f"{m}_se"], color=C[m], label=m, error_kw=dict(lw=.7))
    a.set_xticks(x); a.set_xticklabels(s.lab, fontsize=7); a.set_title(ttl, fontsize=8); a.set_ylim(0, 1)
axs[0].set_ylabel("proportion flagged (k = 40)")
axs[0].legend(title="check", fontsize=6.5, title_fontsize=7, frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(F, "figure2_detection.png"), dpi=300); plt.close(fig)
# ---- Fig 3: coverage / bias
e = pd.read_csv(os.path.join(R, "sim_estimation.csv"))
e["cn"] = e.coverage * e.n; e["bn"] = e.bias * e.n
def pool(sub): n = sub.n.sum(); return sub.cn.sum() / n, sub.bn.sum() / n, n
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
groups = [("SAFE", "safe"), ("UNSAFE:OUT", "outside hull"), ("UNSAFE:HOLE/GAP0", "empty region\ninside hull")]
seen = set()
for a, g in zip(axs, (0.0, 0.3)):
    for i, (gk, gl) in enumerate(groups):
        base = e[(e.gamma == g) & (e.group == gk) & (e.method == "M0")]
        c0, b0, n0 = pool(base)
        sp = e[(e.gamma == g) & (e.group == gk) & (e.method == "M3") & (e.decision == "pass")]
        sf = e[(e.gamma == g) & (e.group == gk) & (e.method == "M3") & (e.decision == "flagged")]
        for j, (sub, col, nm) in enumerate([(base, "#777777", "no check"), (sp, "#0072B2", "passes M3"), (sf, "#D55E00", "flagged by M3")]):
            if len(sub) == 0 or sub.n.sum() == 0: continue
            c, b, n = pool(sub); a.bar(i + (j - 1) * 0.27, c, 0.27, color=col, label=nm if nm not in seen else None); seen.add(nm)
    a.axhline(0.95, c="k", ls=":", lw=.8); a.set_xticks(range(3)); a.set_xticklabels([x[1] for x in groups], fontsize=7)
    a.set_ylim(0, 1.02); a.set_title("effect surface linear (model correct)" if g == 0 else "effect surface curved (model wrong)", fontsize=8)
axs[0].set_ylabel("95% interval coverage of true effect"); hh, ll = axs[0].get_legend_handles_labels(); fig.legend(hh, ll, loc="lower center", ncol=3, fontsize=7, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(os.path.join(F, "figure3_coverage.png"), dpi=300); plt.close(fig)
# ---- Fig 4: real data
t = pd.read_csv(os.path.join(R, "real_summary.csv")); t = t[~t.pair.str.startswith("ALL")]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0))
y = np.arange(len(t)); nm = [p.replace("dat.", "").replace(":", "\n") for p in t.pair]
axs[0].barh(y - .2, t.M1_n_flagged / t.n_targets, .4, color="#0072B2", label="hull (M1)"); axs[0].barh(y + .2, t.M3_n_flagged / t.n_targets, .4, color="#D55E00", label="certificate (M3)")
axs[0].set_yticks(y); axs[0].set_yticklabels(nm, fontsize=6); axs[0].set_xlabel("proportion of targets flagged"); axs[0].legend(fontsize=6.5, frameon=False); axs[0].invert_yaxis()
axs[1].scatter(t.M3_z2_pass, y - .1, c="#0072B2", label="passed M3", zorder=3); axs[1].scatter(t.M3_z2_flagged, y + .1, c="#D55E00", label="flagged by M3", zorder=3)
axs[1].axvline(1, c="k", ls=":", lw=.8); axs[1].set_yticks(y); axs[1].set_yticklabels([]); axs[1].set_xlabel("mean squared prediction z (1 = calibrated)"); axs[1].legend(fontsize=6.5, frameon=False); axs[1].invert_yaxis()
fig.tight_layout(); fig.savefig(os.path.join(F, "figure4_real.png"), dpi=300); plt.close(fig)
print(os.listdir(F))
