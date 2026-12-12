"""Real-data analysis per PLAN.txt (b): all pairs of eligible moderators in metadat datasets + BCG worked example.
Leave-one-study-out (all rows of a cluster) prediction and the certificate. Scratch-venv python: python -I 07_real_loso.py [--workers 2]"""
import sys, os, glob, itertools, argparse, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from topotransport.transport import fit_meta_regression, transport
from topotransport.support import count_subpopulations
import topo_lib as T
R = os.path.join(HERE, "..", "results"); N_BOOT = 100

def jobs():
    out = []
    for f in sorted(glob.glob(os.path.join(R, "real", "dat.*.csv"))):
        d = pd.read_csv(f); name = os.path.basename(f)[:-4]
        mods = [c for c in d.columns if c not in ("yi", "vi", "cluster")]
        for a, b in itertools.combinations(mods, 2):
            dd = d[["yi", "vi", "cluster", a, b]].dropna().reset_index(drop=True)
            out.append((f"{name}:{a}x{b}", dd.rename(columns={a: "m1", b: "m2"})))
    bc = pd.read_csv(os.path.join(R, "real", "_bcg_worked.csv"))
    bc = bc.assign(cluster=np.arange(len(bc))).rename(columns={"ablat": "m1", "logbr": "m2"})[["yi", "vi", "cluster", "m1", "m2"]]
    out.append(("bcg_worked:ablatxlogbr", bc))
    return out

def run(job):
    name, d = job
    X = d[["m1", "m2"]].to_numpy(float); y = d.yi.to_numpy(float); v = d.vi.to_numpy(float); cl = d.cluster.to_numpy()
    mu, sd = X.mean(0), X.std(0, ddof=0)
    Xs_full = (X - mu) / sd
    holes, c, _ = T.significant_holes(Xs_full, n_boot=N_BOOT, seed=1)
    summ = dict(pair=name, n_rows=len(d), n_clusters=int(len(np.unique(cl))), n_unique_points=int(len(np.unique(Xs_full, axis=0))),
                n_h1=len(holes), n_h1_confirmed=int(sum(h[2] for h in holes)), c_alpha=c, n_subpop=count_subpopulations(Xs_full),
                max_h1_persistence=float(max([h[1] - h[0] for h in holes], default=0.0)))
    rows = []
    for g in np.unique(cl):
        te = cl == g; tr = ~te
        if tr.sum() < 8: continue
        m, s = X[tr].mean(0), X[tr].std(0, ddof=0)
        s = np.where(s > 0, s, 1.0)
        Xt = (X[tr] - m) / s
        fit = fit_meta_regression(y[tr], v[tr], modifiers=Xt, scale="RD")
        h, _, _ = T.significant_holes(Xt, n_boot=N_BOOT, seed=2)
        conf = int(sum(q[2] for q in h)); sp, rb, tri = T.geometry(Xt)
        for i in np.where(te)[0]:
            x = (X[i] - m) / s
            res = transport(fit, x)
            gr, dnn, inh, topo = T.grade(Xt, x, sp, rb, tri, conf)
            var = res.se**2 + fit.tau2 + v[i]; z = (y[i] - res.estimate) / np.sqrt(var)
            rows.append(dict(pair=name, row=int(i), cluster=g, grade=gr, d_nn=dnn, r_body=rb, in_hull=int(inh), n_conf_train=conf,
                             f_M1=int(not inh), f_M2=int((not inh) or dnn > rb), f_M3=int(gr not in ("GOLD", "SILVER")), f_M4=int(gr == "GAP"),
                             z=float(z), covered=int(abs(z) <= 1.959964), pred=res.estimate, y=y[i]))
    return summ, rows

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2); a = ap.parse_args()
    J = jobs(); print(len(J), "pairs:", [j[0] for j in J], flush=True)
    from concurrent.futures import ProcessPoolExecutor
    S, Rw = [], []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for s, r in ex.map(run, J):
            S.append(s); Rw += r; print("done", s["pair"], flush=True)
    pd.DataFrame(S).to_csv(os.path.join(R, "real_pair_summary.csv"), index=False)
    pd.DataFrame(Rw).to_csv(os.path.join(R, "real_loso_rows.csv"), index=False)
    print(pd.DataFrame(S).to_string())
