"""Download the stage-0 catalogues into data/raw (resumable; existing files are kept).

Earthquakes come in half-year pieces with 4 connections. Each piece is checked
against the row count the USGS server reports. Writes data/manifest.json.
Usage: python3 scripts/download.py [--refresh]
"""
import concurrent.futures as cf, datetime as dt, hashlib, json, pathlib, subprocess, sys, time, urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
END = "2026-12-30"                       # exclusive end of the frozen catalogue
USGS = "https://earthquake.usgs.gov/fdsnws/event/1/"
GVP = ("https://webservices.volcano.si.edu/geoserver/GVP-VOTW/ows?service=WFS&version=1.0.0"
       "&request=GetFeature&outputFormat=csv&typeName=GVP-VOTW:")
HAZ = "https://www.ngdc.noaa.gov/hazel/hazard-service/api/v1/"
CMT = "https://www.ldeo.columbia.edu/~gcmt/projects/CMT/catalog/"
PB = "http://peterbird.name/oldFTP/PB2002/"
FILES = {
    "volcano/eruptions.csv": GVP + "Smithsonian_VOTW_Holocene_Eruptions",
    "volcano/volcanoes.csv": GVP + "Smithsonian_VOTW_Holocene_Volcanoes",
    "volcano/eruptions1960.csv": GVP + "E3WebApp_Eruptions1960",
    "lod/eopc04.1962-now": "https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now",
    "lod/eopc01.1900-now.dat": "https://hpiers.obspm.fr/iers/eop/eopc01/eopc01.1900-now.dat",
    "cmt/jan76_dec25.ndk.gz": CMT + "jan76_dec25.ndk.gz",
    "cmt/allorder.ndk_explained": CMT + "allorder.ndk_explained",
    "gear1/GL_HAZTBLT_M5_B2_2013.zip": "http://peterbird.name/oldFTP/GEAR1_forecast/GL_HAZTBLT_M5_B2_2013.zip",
    "gear1/GEAR1_parameters.dat.txt": "http://peterbird.name/oldFTP/GEAR1_forecast/GEAR1_parameters.dat.txt",
    "gear1/GEAR1_for_CSEP.f90.txt": "http://peterbird.name/oldFTP/GEAR1_forecast/GEAR1_for_CSEP.f90.txt",
    # finished GEAR1 grids, exported by the authors from their XML forecast
    **{f"gear1/{n}": "http://peterbird.name/oldFTP/temporary/" + n for n in (
       "GEAR1_5p767_2014plus_from_XML.grd.txt", "GEAR1_7p00_2014plus_from_XML.grd.txt")},
    "gear1/GCMT_shallow_5p767_1977-2013.eqc.txt":
       "http://peterbird.name/oldFTP/SHIFT_GSRM2_forecast/GCMT_shallow_5p767_1977-2013.eqc.txt",
    "iscgem/isc-gem-cat.csv": "http://peterbird.name/oldFTP/Seismicity/isc-gem-cat.csv",
    **{f"lod/{n}": "https://hpiers.obspm.fr/eoppc/series/longterm/" + n for n in (
       "eopc02.1830-now", "eopc02.txt", "hmnao_a_2021.eop", "hmnao_a_2021.txt", "jpl_c.eop", "jpl_c.txt")},
    **{f"plates/{n}": PB + n for n in ("2001GC000252_readme.txt", "PB2002_boundaries.dig.txt",
       "PB2002_plates.dig.txt", "PB2002_orogens.dig.txt", "PB2002_poles.dat.txt", "PB2002_steps.dat.txt")},
}

def get(url, tries=5, timeout=150):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib research download"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            if k == tries - 1:
                raise
            time.sleep(4 * (k + 1))

def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    tmp.write_bytes(data)
    tmp.rename(path)

def plain(name, url):
    p = RAW / name
    if not p.exists():
        if "peterbird.name" in url:      # resets urllib connections; curl, one file at a time
            save(p, subprocess.run(["curl", "-sf", "-m", "300", url], check=True, capture_output=True).stdout)
        else:
            save(p, get(url))
    return name, "ok"

def quakes(name, start, end, mmin):
    p = RAW / "usgs" / name
    if p.exists():
        return name, "ok"
    q = f"starttime={start}&endtime={end}T00:00:00&minmagnitude={mmin}"
    want = int(get(USGS + "count?" + q))
    if want >= 20000:
        raise RuntimeError(f"{want} rows exceeds the server limit; split the interval")
    body = get(USGS + "query?format=csv&orderby=time-asc&" + q)
    got = len(body.decode().strip().split("\n")) - 1
    if got != want:
        raise RuntimeError(f"rows {got} != count {want}")
    save(p, body)
    return name, f"ok {got}"

def tsunamis(kind):
    p = RAW / "tsunami" / f"{kind}.json"
    if not p.exists():
        items, page, pages = [], 1, 1
        while page <= pages:
            d = json.loads(get(f"{HAZ}{kind}/events?itemsPerPage=200&page={page}"))
            items += d["items"]; pages = d["totalPages"]; page += 1
        if len(items) != d["totalItems"]:
            raise RuntimeError(f"{len(items)} != {d['totalItems']}")
        save(p, json.dumps(items).encode())
    return kind, "ok"

def main():
    if "--refresh" in sys.argv:
        sys.exit("Refresh changes the frozen data: move data/raw aside yourself, then rerun.")
    jobs = [(quakes, f"m55_{a}_{b}.csv", f"{a}-01-01", f"{b}-01-01", 5.5)
            for a, b in ((1900, 1940), (1940, 1960), (1960, 1973))]
    for y in range(1973, 2027):
        jobs += [(quakes, f"m4_{y}a.csv", f"{y}-01-01", f"{y}-07-01", 4),
                 (quakes, f"m4_{y}b.csv", f"{y}-07-01", END if y == 2026 else f"{y+1}-01-01", 4)]
    bird = [(plain, n, u) for n, u in FILES.items() if "peterbird.name" in u]
    other = [(plain, n, u) for n, u in FILES.items() if "peterbird.name" not in u] + [(tsunamis, "tsunamis")]
    bad = []
    with cf.ThreadPoolExecutor(4) as a, cf.ThreadPoolExecutor(4) as b, cf.ThreadPoolExecutor(1) as c:
        fut = {a.submit(*j): j for j in jobs} | {b.submit(*j): j for j in other} | {c.submit(*j): j for j in bird}
        for f in cf.as_completed(fut):
            try:
                print(*f.result(), flush=True)
            except Exception as e:
                bad.append(fut[f][1]); print("FAILED", fut[f][1], repr(e), flush=True)
    man = {str(p.relative_to(RAW)): {"bytes": p.stat().st_size,
             "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
           for p in sorted(RAW.rglob("*")) if p.is_file() and not p.name.endswith(".part")}
    (ROOT / "data" / "manifest.json").write_text(json.dumps(
        {"downloaded": dt.date.today().isoformat(), "end": END, "files": man}, indent=1))
    print(f"{len(man)} files, {len(bad)} failed: {bad}")
    sys.exit(bool(bad))

main()
