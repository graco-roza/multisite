# Earth Engine extraction for the Finnish routes (3 km buffers around route centroids). Usage: python 07a_earth_engine_extract.py centroids.csv 2007 2026 ee_routes.csv
# Needs `earthengine-api` and a registered Earth Engine project; edit the project ID below. Outputs are not committed.
import ee, csv, sys, time, warnings; warnings.filterwarnings("ignore")
ee.Initialize(project=__import__("os").environ["EE_PROJECT"])
rows = list(csv.DictReader(open(sys.argv[1])))
years = range(int(sys.argv[2]), int(sys.argv[3]) + 1); out = sys.argv[4]; R = 3000
fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([float(r["lon"]), float(r["lat"])]).buffer(R), {"vakio": int(r["vakio"])}) for r in rows])
lc = ee.ImageCollection("MODIS/061/MCD12Q1").select("LC_Type1"); era = ee.ImageCollection("ECMWF/ERA5_LAND/MONTHLY_AGGR")
groups = {"forest": [1,2,3,4,5,8,9], "open": [6,7,10], "wetland": [11], "crop": [12,14], "urban": [13], "water": [17]}
def reduce(img, scale, reducer=None):
    return img.reduceRegions(collection=fc, reducer=reducer or ee.Reducer.mean(), scale=scale, tileScale=4).getInfo()["features"]
def one(y):
    res = {}
    l = lc.filter(ee.Filter.calendarRange(min(y, 2024), min(y, 2024), "year")).first()
    land = ee.Image.cat([l.remap(g, [1]*len(g), 0).rename(k) for k, g in groups.items()])
    for f in reduce(land, 500): res.setdefault(f["properties"]["vakio"], {}).update({k: f["properties"].get(k) for k in groups})
    e = lambda m1, m2: era.filter(ee.Filter.calendarRange(y, y, "year")).filter(ee.Filter.calendarRange(m1, m2, "month"))
    clim = ee.Image.cat([e(5, 7).select("temperature_2m").mean().subtract(273.15).rename("temp_breed"), e(5, 7).select("total_precipitation_sum").sum().multiply(1000).rename("prec_breed"),
        e(1, 9).select("temperature_2m").mean().subtract(273.15).rename("temp_year"), e(1, 9).select("total_precipitation_sum").sum().multiply(1000).rename("prec_year"),
        e(1, 2).select("temperature_2m").mean().subtract(273.15).rename("temp_dec")])
    clim = clim.unmask(clim.focalMean(20000, "circle", "meters"))
    for f in reduce(clim, 11132): res.setdefault(f["properties"]["vakio"], {}).update({k: f["properties"].get(k) for k in ["temp_breed","prec_breed","temp_year","prec_year","temp_dec"]})
    return res
ghs = ee.ImageCollection("JRC/GHSL/P2023A/GHS_BUILT_S"); pop = ee.ImageCollection("JRC/GHSL/P2023A/GHS_POP")
with open(out.replace(".csv", "_ghsl.csv"), "w", newline="") as gh:
    gw = csv.writer(gh); gw.writerow(["vakio", "epoch", "built_m2", "pop"])
    for ep in range(2000, 2026, 5):
        b = ghs.filter(ee.Filter.eq("system:index", str(ep))).first().select("built_surface").rename("built_m2")
        p = pop.filter(ee.Filter.eq("system:index", str(ep))).first().select("population_count").rename("pop")
        bb = {f["properties"]["vakio"]: f["properties"] for f in reduce(b, 100)}; pp = {f["properties"]["vakio"]: f["properties"] for f in reduce(p, 100, ee.Reducer.sum())}
        for v in bb: gw.writerow([v, ep, bb[v].get("mean"), pp.get(v, {}).get("sum")])
    print("ghsl done", flush=True)
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); cols = list(groups) + ["temp_breed","prec_breed","temp_year","prec_year","temp_dec"]; w.writerow(["vakio","year"] + cols)
    for y in years:
        t = time.time()
        for attempt in range(3):
            try: res = one(y); break
            except Exception as ex: print(y, "retry", str(ex)[:120], flush=True); time.sleep(20); res = None
        if res is None: continue
        for v, d in res.items(): w.writerow([v, y] + [d.get(c) for c in cols])
        fh.flush(); print(y, len(res), round(time.time() - t), "s", flush=True)
