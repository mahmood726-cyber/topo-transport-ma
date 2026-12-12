"""Simulation per PLAN.txt (a). Run with scratch-venv python: python -I 03_simulate.py [--reps 500] [--workers 2]
Restartable: each geometry cell writes results/sim/cell_<id>.csv; existing files are skipped. Seeds: SeedSequence([cell_id, rep])."""
import sys, os, time, argparse, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy.stats import norm
from topotransport.transport import fit_meta_regression, transport
import topo_lib as T

OUT = os.path.join(HERE, "..", "results", "sim")
CELLS = []
for k in (20, 40):
    CELLS.append(("blob", 0.0, k)); CELLS.append(("clusters", 0.0, k))
    for rho in (0.3, 0.5, 0.7): CELLS.append(("annulus", rho, k))
GAMMAS = (0.0, 0.30)
TAU_HET = 0.02; N_BOOT = 100

def tau(x, gamma):
    x = np.atleast_2d(x)
    return 0.30 + 0.20 * x[:, 0] - 0.10 * x[:, 1] + gamma * (x[:, 0]**2 + x[:, 1]**2)

def draw_cloud(dgm, rho, k, rng):
    if dgm == "clusters":
        side = rng.integers(0, 2, k); c = np.where(side == 0, -1.0, 1.0)
        th = rng.uniform(0, 2*np.pi, k); r = 0.3*np.sqrt(rng.uniform(0, 1, k))
        return np.c_[c + r*np.cos(th), r*np.sin(th)]
    lo = rho**2 if dgm == "annulus" else 0.0
    th = rng.uniform(0, 2*np.pi, k); r = np.sqrt(rng.uniform(lo, 1.0, k))
    return np.c_[r*np.cos(th), r*np.sin(th)]

def draw_targets(dgm, rho, k, rng):
    t = []  # (type, label, x)
    for _ in range(4): t.append(("SAFE", 0, draw_cloud(dgm, rho, 1, rng)[0]))
    if dgm == "clusters":
        s = rng.choice([-1.0, 1.0]); t.append(("OUT", 1, np.array([2.2*s, 0.0])))
        s = rng.choice([-1.0, 1.0]); t.append(("OUT", 1, np.array([0.0, 1.5*s])))
        for _ in range(4): t.append(("GAP0", 1, np.array([rng.uniform(-.4, .4), rng.uniform(-.2, .2)])))
    else:
        for R in (1.5, 2.0):
            a = rng.uniform(0, 2*np.pi); t.append(("OUT", 1, np.array([R*np.cos(a), R*np.sin(a)])))
        if dgm == "annulus":
            for _ in range(4):
                a = rng.uniform(0, 2*np.pi); r = 0.8*rho*np.sqrt(rng.uniform()); t.append(("HOLE", 1, np.array([r*np.cos(a), r*np.sin(a)])))
    return t

def run_cell(cid, reps):
    dgm, rho, k = CELLS[cid]
    path = os.path.join(OUT, f"cell_{cid:02d}.csv")
    if os.path.exists(path): return path, 0.0
    t0 = time.time(); rows = []
    for rep in range(reps):
        ss = np.random.SeedSequence([cid, rep]); rng = np.random.default_rng(ss)
        X = draw_cloud(dgm, rho, k, rng)
        v = rng.uniform(0.01, 0.05, k); u = rng.normal(0, np.sqrt(TAU_HET), k); e = rng.normal(0, np.sqrt(v))
        tg = draw_targets(dgm, rho, k, rng)
        holes, cq, _ = T.significant_holes(X, n_boot=N_BOOT, seed=int(rng.integers(1, 2**31 - 1)))
        conf = int(sum(h[2] for h in holes)); nh = len(holes)
        sp, rb, tri = T.geometry(X)
        fits = {}
        for g in GAMMAS:
            y = tau(X, g) + u + e
            fits[g] = fit_meta_regression(y, v, modifiers=X, scale="RD")
        for ttype, label, x in tg:
            gr, dnn, inh, topo = T.grade(X, x, sp, rb, tri, conf)
            f_m1 = int(not inh)
            f_m2 = int((not inh) or dnn > rb)
            f_m3 = int(gr not in ("GOLD", "SILVER"))
            f_m4 = int(gr == "GAP")
            for g in GAMMAS:
                tr = transport(fits[g], x)
                truth = float(tau(x, g)[0]); err = tr.estimate - truth
                rows.append(dict(cell=cid, dgm=dgm, rho=rho, k=k, gamma=g, rep=rep, ttype=ttype, unsafe=label,
                                 grade=gr, in_hull=int(inh), d_nn=dnn, r_body=rb, spacing=sp, n_h1=nh, n_conf=conf,
                                 f_M1=f_m1, f_M2=f_m2, f_M3=f_m3, f_M4=f_m4, est=tr.estimate, se=tr.se, truth=truth,
                                 err=err, covered=int(tr.ci[0] <= truth <= tr.ci[1]), tau2=fits[g].tau2))
    pd.DataFrame(rows).to_csv(path + ".tmp", index=False); os.replace(path + ".tmp", path)
    return path, time.time() - t0

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=500); ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--only", type=int, nargs="*")
    a = ap.parse_args(); os.makedirs(OUT, exist_ok=True)
    ids = a.only if a.only else list(range(len(CELLS)))
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run_cell, c, a.reps): c for c in ids}
        for f in futs:
            path, dt = f.result()
            print(f"cell {futs[f]} {CELLS[futs[f]]} done in {dt:.0f}s -> {os.path.basename(path)}", flush=True)
