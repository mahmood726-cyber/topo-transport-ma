"""Independent validation of the package's homology engine against ripser (and persim bottleneck).
GUDHI is installed in the scratch venv but BLOCKED by Windows Application Control (DLL load fails); this is recorded.
Run with the scratch venv python:  <venv>/Scripts/python.exe -I 02_validate_homology.py
"""
import sys, json, time, os, io
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from ripser import ripser
from persim import bottleneck as persim_bn
from topotransport.homology import compute_persistence, bottleneck_distance
import importlib
out = {"ripser": __import__("ripser").__version__ if hasattr(__import__("ripser"), "__version__") else "0.6.15",
       "persim": "0.4.3"}
try:
    import gudhi  # noqa
    out["gudhi"] = "imported"
except Exception as e:
    out["gudhi"] = "BLOCKED: " + str(e)[:120]

def rip(X, maxdim=1, thresh=np.inf):
    r = ripser(X, maxdim=maxdim, thresh=thresh)["dgms"]
    h0 = r[0]; h1 = r[1] if len(r) > 1 else np.zeros((0, 2))
    return h0, h1

def sortd(a):
    a = np.asarray(a, float).reshape(-1, 2)
    return a[np.lexsort((a[:, 1], a[:, 0]))] if len(a) else a

res = {"random_clouds": [], "bottleneck_cross": []}
rng = np.random.default_rng(20261209)
max_h0_err = max_h1_err = 0.0
n_mismatch = 0
for n in (8, 12, 16, 20, 30, 40):
    for d in (2, 3):
        for rep in range(10):
            X = rng.normal(size=(n, d))
            pd = compute_persistence(X, max_dim=1)
            h0r, h1r = rip(X)
            a0 = sortd(pd.h0[np.isfinite(pd.h0[:, 1])]); b0 = sortd(h0r[np.isfinite(h0r[:, 1])])
            a1 = sortd(pd.finite(1)); b1 = sortd(h1r[np.isfinite(h1r[:, 1])]) if len(h1r) else h1r
            ok = a0.shape == b0.shape and a1.shape == b1.shape
            e0 = float(np.abs(a0 - b0).max()) if ok and len(a0) else (0.0 if ok else np.inf)
            e1 = float(np.abs(a1 - b1).max()) if ok and len(a1) else (0.0 if ok else np.inf)
            if not ok or e0 > 1e-6 or e1 > 1e-6: n_mismatch += 1
            max_h0_err = max(max_h0_err, e0); max_h1_err = max(max_h1_err, e1)
res["random_clouds"] = {"n_clouds": 6 * 2 * 10, "n_mismatch_gt_1e-6": n_mismatch,
                        "max_abs_diff_H0": max_h0_err, "max_abs_diff_H1": max_h1_err}

# bottleneck implementation cross-check on pairs of H1 diagrams (random clouds, bootstrap pairs)
mx = 0.0; npair = 0
for rep in range(100):
    X = rng.normal(size=(25, 2)); Y = X[rng.integers(0, 25, 25)]
    A = compute_persistence(X, 1).finite(1); B = compute_persistence(Y, 1).finite(1)
    mine = bottleneck_distance(A, B)
    ref = persim_bn(A if len(A) else np.zeros((0, 2)), B if len(B) else np.zeros((0, 2)))
    mx = max(mx, abs(mine - ref)); npair += 1
res["bottleneck_cross"] = {"n_pairs": npair, "max_abs_diff_vs_persim": mx}

def nfeat(h, frac=0.5):
    h = np.asarray(h); h = h[np.isfinite(h[:, 1])] if len(h) else h
    if not len(h): return 0, 0.0
    p = h[:, 1] - h[:, 0]
    return int(np.sum(p > frac * p.max())), float(p.max())

shapes = {}
# unit square corners: H1 = [1, sqrt2]
sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
pd = compute_persistence(sq, 1); shapes["unit_square"] = {"pkg_H1": pd.finite(1).tolist(), "ripser_H1": rip(sq)[1].tolist(), "expected": [1.0, float(np.sqrt(2))]}
# circle, noiseless n=60 and noisy
th = np.linspace(0, 2*np.pi, 60, endpoint=False); C = np.c_[np.cos(th), np.sin(th)]
Cn = C + rng.normal(0, 0.05, C.shape)
for name, X, bexp in (("circle", C, 1), ("noisy_circle", Cn, 1)):
    pd = compute_persistence(X, 1); k_pkg, mp_pkg = nfeat(pd.finite(1)); k_r, mp_r = nfeat(rip(X)[1])
    shapes[name] = {"expected_b1": bexp, "pkg_long_H1": k_pkg, "ripser_long_H1": k_r, "pkg_max_pers": mp_pkg, "ripser_max_pers": mp_r}
# two clusters: H0 should have one long finite bar (b0 = 2 between the within-cluster and between-cluster scales)
T = np.vstack([rng.normal([0, 0], 0.2, (20, 2)), rng.normal([5, 0], 0.2, (20, 2))])
pd = compute_persistence(T, 1); h0 = pd.h0[np.isfinite(pd.h0[:, 1])]
h0r = rip(T)[0]; h0r = h0r[np.isfinite(h0r[:, 1])]
shapes["two_clusters"] = {"expected_b0_between_scales": 2, "pkg_n_H0_bars_death_gt_2": int((h0[:, 1] > 2).sum()), "ripser_n_H0_bars_death_gt_2": int((h0r[:, 1] > 2).sum())}
# annulus (donut)
th = rng.uniform(0, 2*np.pi, 40); r = 4 + rng.normal(0, 0.5, 40); A = np.c_[r*np.cos(th), r*np.sin(th)]
pd = compute_persistence(A, 1); shapes["annulus"] = {"expected_b1": 1, "pkg_long_H1": nfeat(pd.finite(1))[0], "ripser_long_H1": nfeat(rip(A)[1])[0]}
# random torus sample in R^3 (R=2, r=0.7), n=300, edge cap 1.5 (expected two long H1 bars); same sample for both engines
u = rng.uniform(0, 2*np.pi, 300); w = rng.uniform(0, 2*np.pi, 300)
Tt = np.c_[(2 + 0.7*np.cos(w))*np.cos(u), (2 + 0.7*np.cos(w))*np.sin(u), 0.7*np.sin(w)]
cap = 1.5
t0 = time.time(); pd = compute_persistence(Tt, 1, max_edge=cap); t_pkg = time.time() - t0
fin = pd.finite(1); h1r = rip(Tt, 1, thresh=cap)[1]; fin_r = h1r[np.isfinite(h1r[:, 1])]
def nlong(h, frac):
    p = h[:, 1] - h[:, 0]; return int(np.sum(p > frac * p.max()))
a1 = sortd(fin); b1 = sortd(fin_r)
shapes["torus_R3_n300"] = {"expected_b1": 2, "edge_cap": cap, "pkg_n_H1_bars": int(len(a1)), "ripser_n_H1_bars": int(len(b1)),
    "pkg_bars_gt_25pct_of_max": nlong(fin, 0.25), "ripser_bars_gt_25pct_of_max": nlong(fin_r, 0.25),
    "pkg_top3_persistence": sorted((fin[:,1]-fin[:,0]).tolist(), reverse=True)[:3], "ripser_top3_persistence": sorted((fin_r[:,1]-fin_r[:,0]).tolist(), reverse=True)[:3],
    "max_abs_diff_H1": float(np.abs(a1-b1).max()) if a1.shape == b1.shape else None, "pkg_seconds": round(t_pkg, 1)}
res["shapes"] = shapes
out.update(res)
json.dump(out, open(os.path.join(HERE, "..", "results", "homology_validation.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
