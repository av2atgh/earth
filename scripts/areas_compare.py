"""Are the areas properties of the Earth? Agreement (adjusted mutual information) of the partitions
between seeds, between link distances, and with a plain tiling (Voronoi cells of random nodes)."""
import json, pathlib, sys
import numpy as np
from sklearn.metrics import adjusted_mutual_info_score as ami
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); sys.argv = ["x", "none", "none"]
C = pathlib.Path(__file__).resolve().parents[1] / "data/cache"; z = np.load(C / "nodes.npz")
la, lo = np.radians(z["lat"]), np.radians(z["lon"]); X = np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]; rng = np.random.default_rng(3)
P = {k: np.load(C / f"areas_{k}.npz")["B"] for k in ("150_1", "150_2", "200_1", "200_2", "300_1", "300_2", "random_1", "random_2")}
def level(B, k):                                        # the level with block number nearest k (log scale)
    n = B.max(1) + 1; l = int(np.argmin(np.abs(np.log(n / k)))); return B[l], int(n[l])
def tile(k): return cKDTree(X[rng.choice(len(X), k, replace=False)]).query(X)[1]
out = []
for k in (300, 100, 40, 20, 10):
    r = {"target_blocks": k}
    for n, a, b in (("seeds r=150", "150_1", "150_2"), ("seeds r=200", "200_1", "200_2"), ("seeds r=300", "300_1", "300_2"), ("r=150 v 200", "150_1", "200_1"), ("r=150 v 300", "150_1", "300_1"), ("r=200 v 300", "200_1", "300_1"), ("seeds random sphere", "random_1", "random_2")):
        (x, p), (y, q) = level(P[a], k), level(P[b], k); r[n] = [round(float(ami(x, y)), 2), p, q]
    x, p = level(P["200_1"], k); r["r=200 v tiling"] = round(float(np.mean([ami(x, tile(p)) for _ in range(5)])), 2); r["tiling v tiling"] = round(float(np.mean([ami(tile(p), tile(p)) for _ in range(5)])), 2)
    out.append(r); print(json.dumps(r))
(C.parents[1] / "results/areas_compare.json").write_text(json.dumps(out, indent=1))
