"""Check that topo_lib (ripser) reproduces topotransport.certify_support (pure python) on random clouds/targets. Scratch-venv python."""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from topotransport.support import certify_support
import topo_lib as T
rng = np.random.default_rng(777)
n_cases = 0; n_grade_diff = 0; n_conf_diff = 0; max_c = 0.0
for rep in range(40):
    k = int(rng.choice([15, 20, 25]))
    kind = rep % 3
    if kind == 0:
        th = rng.uniform(0, 2*np.pi, k); r = np.sqrt(rng.uniform(0.25, 1, k)); X = np.c_[r*np.cos(th), r*np.sin(th)]
    elif kind == 1:
        th = rng.uniform(0, 2*np.pi, k); r = np.sqrt(rng.uniform(0, 1, k)); X = np.c_[r*np.cos(th), r*np.sin(th)]
    else:
        X = np.vstack([rng.normal([-1, 0], .3, (k//2, 2)), rng.normal([1, 0], .3, (k - k//2, 2))])
    targets = [np.zeros(2), rng.uniform(-1.5, 1.5, 2), np.array([2.0, 0.3]), X[0] + 0.05]
    holes, c, _ = T.significant_holes(X, n_boot=30, seed=5)
    conf = sum(h[2] for h in holes)
    sp, rb, tri = T.geometry(X)
    for x in targets:
        g, *_ = T.grade(X, x, sp, rb, tri, conf)
        cert = certify_support(X, x, n_boot=30, seed=5)
        n_cases += 1
        n_grade_diff += int(g != cert.grade)
        _, cp = None, None
    pk = sum(h.significant for h in cert.holes)
    n_conf_diff += int(pk != conf)
out = {"n_target_cases": n_cases, "n_clouds": 40, "n_grade_differences": n_grade_diff, "n_clouds_with_different_confirmed_hole_count": n_conf_diff}
json.dump(out, open(os.path.join(HERE, "..", "results", "equivalence_check.json"), "w"), indent=1)
print(out)
