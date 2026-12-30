"""Seismic areas as communities of a proximity network (run with the graph-tool environment).

Nodes: equal-area cells about 50 km wide with at least one reported event before 2014:
ComCat M >= 5 from 1973 and M >= 5.5 from 1900 (all depths), confirmed eruptions since 1900,
tsunami sources since 1900. Links: cell centres closer than r. Communities: nested
degree-corrected block model. Control: the same number of points placed at random on the
sphere, linked at the radius giving the same mean degree.
Usage: areas.py build | areas.py fit R|random SEED
"""
import csv, glob, json, math, pathlib, sys
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]; RAW = ROOT / "data/raw"; CACHE = ROOT / "data/cache"; RE = 6371.0; W = 50.0
NR = int(round(math.pi * RE / W))                       # latitude rows
xyz = lambda la, lo: np.c_[np.cos(np.radians(la)) * np.cos(np.radians(lo)), np.cos(np.radians(la)) * np.sin(np.radians(lo)), np.sin(np.radians(la))]

def cell(la, lo):
    i = np.minimum(((90 - la) / 180 * NR).astype(int), NR - 1); c = 90 - (i + 0.5) * 180 / NR
    n = np.maximum(np.round(2 * math.pi * RE * np.cos(np.radians(c)) / W), 1).astype(int); j = (((lo + 180) % 360) / 360 * n).astype(int) % n
    return i * 10000 + j, c, (j + 0.5) / n * 360 - 180

def build():
    P = []
    for f in glob.glob(str(RAW / "usgs/*.csv")):
        for r in csv.DictReader(open(f, newline="", encoding="utf-8")):
            if r["type"] == "earthquake" and float(r["mag"]) >= 4.95 and int(r["time"][:4]) < 2014: P.append((float(r["latitude"]), float(r["longitude"]), 0))
    vol = {r["Volcano_Number"]: (float(r["Latitude"]), float(r["Longitude"])) for r in csv.DictReader(open(RAW / "volcano/volcanoes.csv", newline="", encoding="utf-8"))}
    for r in csv.DictReader(open(RAW / "volcano/eruptions.csv", newline="", encoding="utf-8")):
        if r["Activity_Type"] == "Confirmed Eruption" and r["StartDateYear"] and 1900 <= int(r["StartDateYear"]) < 2014 and r["Volcano_Number"] in vol: P.append((*vol[r["Volcano_Number"]], 1))
    for r in json.load(open(RAW / "tsunami/tsunamis.json")):
        if 1900 <= r.get("year", 0) < 2014 and r.get("eventValidity", 0) >= 3 and r.get("latitude") is not None: P.append((r["latitude"], r["longitude"], 2))
    P = np.array(P); k, la, lo = cell(P[:, 0], P[:, 1]); u, first, inv = np.unique(k, return_index=True, return_inverse=True)
    n = np.zeros((len(u), 3), int); np.add.at(n, (inv, P[:, 2].astype(int)), 1)
    np.savez(CACHE / "nodes.npz", lat=la[first], lon=lo[first], n=n); print("events", len(P), "nodes", len(u), "with quakes/eruptions/tsunamis", (n > 0).sum(0))

def pairs(X, r):
    from scipy.spatial import cKDTree
    return cKDTree(X).query_pairs(2 * math.sin(r / RE / 2), output_type="ndarray")

def fit(tag, seed):
    import graph_tool.all as gt
    z = np.load(CACHE / "nodes.npz"); X = xyz(z["lat"], z["lon"]); n = len(X)
    if tag == "random":
        k = 2 * len(pairs(X, 150)) / n; rng = np.random.default_rng(99); v = rng.normal(size=(n, 3)); X = v / np.linalg.norm(v, axis=1)[:, None]
        E = pairs(X, 2 * RE * math.asin(math.sqrt(k / n)))
    else: E = pairs(X, float(tag))
    gt.seed_rng(seed); np.random.seed(seed); g = gt.Graph(directed=False); g.add_vertex(n); g.add_edge_list(E)
    cc, h = gt.label_components(g); s = gt.minimize_nested_blockmodel_dl(g); B = [s.project_level(l).get_state().a.copy() for l in range(len(s.levels))]
    B = np.array([np.unique(b, return_inverse=True)[1] for b in B]); q = [int(b.max() + 1) for b in B]
    b = B[0]; size = np.bincount(b); c = np.array([np.bincount(b, X[:, a]) for a in range(3)]).T; c /= np.linalg.norm(c, axis=1)[:, None]
    rad = RE * np.arccos(np.clip((X * c[b]).sum(1), -1, 1)); rg = np.sqrt(np.bincount(b, rad ** 2) / size)
    np.savez_compressed(CACHE / f"areas_{tag}_{seed}.npz", B=B, comp=cc.a)
    print(json.dumps(dict(r=tag, seed=seed, nodes=n, links=len(E), degree=round(2 * len(E) / n, 1), components=len(h), largest=round(float(h.max() / n), 3), blocks=[x for x in q if x > 1],
        median_nodes=int(np.median(size)), median_radius_km=round(float(np.median(rg))), dl_per_link=round(s.entropy() / len(E), 3))), flush=True)

build() if sys.argv[1] == "build" else fit(sys.argv[2], int(sys.argv[3]))
