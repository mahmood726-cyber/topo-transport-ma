"""Fast re-implementation of the package's certificate using ripser for the persistence step.
Algorithm identical to topotransport.support (bootstrap resample, bottleneck, 95% quantile, persistence > 2c).
Equivalence with the package is checked by 04_equivalence_check.py. Run with the scratch-venv python (ripser, persim)."""
import numpy as np
from ripser import ripser
from persim import bottleneck
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import Delaunay
from scipy.spatial.distance import cdist


def h1_finite(X):
    d = ripser(X, maxdim=1)["dgms"][1]
    d = d[np.isfinite(d[:, 1])] if len(d) else np.zeros((0, 2))
    return d.astype(float)


def significant_holes(cloud, n_boot=100, alpha=0.05, seed=0):
    n = len(cloud)
    obs = h1_finite(cloud)
    if n < 4:
        return [], 0.0, obs
    rng = np.random.default_rng(seed)
    dists = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        bd = h1_finite(cloud[idx])
        dists.append(bottleneck(obs, bd) if (len(obs) or len(bd)) else 0.0)
    c = float(np.quantile(dists, 1 - alpha))
    holes = [(float(b), float(d), bool((d - b) > 2 * c)) for b, d in obs]
    return holes, c, obs


def geometry(cloud):
    n = len(cloud)
    D = cdist(cloud, cloud)
    Dn = D.copy(); np.fill_diagonal(Dn, np.inf)
    nn = Dn.min(axis=1); pos = nn[nn > 0]
    spacing = float(np.median(pos)) if pos.size else 0.0
    r_body = float(minimum_spanning_tree(D).toarray().max())
    try:
        tri = Delaunay(cloud)
    except Exception:
        tri = None
    return spacing, r_body, tri


def grade(cloud, x, spacing, r_body, tri, confirmed):
    d_nn = float(cdist(cloud, np.asarray(x, float).reshape(1, -1)).min())
    in_hull = bool(tri is not None and tri.find_simplex(np.asarray(x, float)) >= 0)
    topo_gap = bool(in_hull and d_nn > r_body and confirmed > 0)
    eps = max(spacing, 1e-9)
    if d_nn <= eps: g = "GOLD"
    elif topo_gap: g = "GAP"
    elif in_hull and d_nn <= r_body: g = "SILVER"
    elif (not in_hull) and d_nn <= r_body: g = "BRONZE"
    else: g = "NONE"
    return g, d_nn, in_hull, topo_gap
