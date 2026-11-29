# MODIS MCD12Q1 land-cover fractions (IGBP groups) within circles of several radii around route centroids, 2007-2026.
# Run: EE_PROJECT=<your project> python 00b_modis_radii.py data/finland_route_centroids.csv modis_radii.csv
# 2026 reuses the 2025 map, the last one available.
import ee, csv, os, sys, time, warnings; warnings.filterwarnings("ignore")
ee.Initialize(project=os.environ["EE_PROJECT"])
rows = list(csv.DictReader(open(sys.argv[1]))); out = sys.argv[2]; radii = [1000, 3000, 10000, 25000]
groups = {"forest": [1, 2, 3, 4, 5, 8, 9], "open": [6, 7, 10], "wetland": [11], "crop": [12, 14], "urban": [13], "water": [17], "barren": [15, 16]}
lc = ee.ImageCollection("MODIS/061/MCD12Q1").select("LC_Type1")
pts = [(int(r["vakio"]), float(r["lon"]), float(r["lat"])) for r in rows]
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["vakio", "year", "radius_m"] + list(groups))
    for R in radii:
        fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([lon, lat]).buffer(R), {"vakio": v}) for v, lon, lat in pts])
        for y in range(2007, 2027):
            t = time.time(); img = lc.filter(ee.Filter.calendarRange(min(y, 2025), min(y, 2025), "year")).first()
            land = ee.Image.cat([img.remap(g, [1] * len(g), 0).rename(k) for k, g in groups.items()])
            for attempt in range(3):
                try: feats = land.reduceRegions(collection=fc, reducer=ee.Reducer.mean(), scale=500, tileScale=8).getInfo()["features"]; break
                except Exception as e: print(R, y, "retry", str(e)[:100], flush=True); time.sleep(20); feats = None
            if feats is None: continue
            for f in feats: w.writerow([f["properties"]["vakio"], y, R] + [f["properties"].get(k) for k in groups])
            fh.flush(); print(R, y, len(feats), round(time.time() - t), "s", flush=True)
