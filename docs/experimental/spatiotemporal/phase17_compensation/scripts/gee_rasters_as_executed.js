// Phase XVI/XVII environmental rasters AS EXECUTED in the Google Earth Engine Code Editor (project registered for non-commercial use), 2026-11-30.
// The Phase XVI repository file gee_rasters.js is the first draft: its land-cover part (MODIS MCD12Q1 at 500 m) failed on reprojection limits and was NOT used.
// Part 1 produced p16_temperature_025deg and p16_precipitation_025deg (after adding setDefaultProjection). Part 2 produced p16d_woody_025deg and p16d_human_025deg (MODIS MCD12C1).

// ---------- Part 1: ERA5-Land annual temperature and precipitation at 0.25 degrees ----------
var proj = ee.Projection('EPSG:4326', [0.25, 0, -180, 0, -0.25, 90]);
var region = ee.Geometry.Rectangle([-180, -90, 180, 90], 'EPSG:4326', false);
var clim = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR');
var years = ee.List.sequence(2001, 2023);
function stack(fn) { return ee.ImageCollection(years.map(function(y) { y = ee.Number(y); return fn(y).set('y', y); })).toBands(); }
function names() { return years.map(function(y) { return ee.String('y').cat(ee.Number(y).format('%d')); }); }
function agg(img, maxPx) { return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: maxPx, bestEffort: true}).reproject(proj); }
function cl(y, band, sum) { var c = clim.filterDate(ee.Date.fromYMD(y, 1, 1), ee.Date.fromYMD(y.add(1), 1, 1)).select(band); var im = sum ? c.sum().multiply(1000) : c.mean().subtract(273.15); return agg(im.setDefaultProjection(clim.first().projection()), 64); }
var out = {
  temperature: stack(function(y) { return cl(y, 'temperature_2m', false); }),           // annual mean of monthly means, degrees C
  precipitation: stack(function(y) { return cl(y, 'total_precipitation_sum', true); })   // annual sum of monthly totals, mm
};
Object.keys(out).forEach(function(k) {
  Export.image.toDrive({image: out[k].rename(names()).float(), description: 'p16_' + k + '_025deg', region: region, crs: 'EPSG:4326', crsTransform: [0.25, 0, -180, 0, -0.25, 90], maxPixels: 1e9, fileFormat: 'GeoTIFF'});
});

// ---------- Part 2: MODIS MCD12C1 (0.05 degree class percentages, IGBP legend, LC_Type1) averaged to 0.25 degrees ----------
// woody = IGBP classes 1-5, 8, 9 (evergreen needleleaf/broadleaf, deciduous needleleaf/broadleaf, mixed forest, woody savanna, savanna)
// human = IGBP classes 12-14 (croplands, urban and built-up, cropland/natural vegetation mosaic). Values are fractions 0-1.
var land = ee.ImageCollection('MODIS/061/MCD12C1');
function frac(y, cls) {
  y = ee.Number(y);
  var im = land.filterDate(ee.Date.fromYMD(y, 1, 1), ee.Date.fromYMD(y.add(1), 1, 1)).first();
  var nm = cls.map(function(k) { return ee.String('Land_Cover_Type_1_Percent_Class_').cat(ee.Number(k).format('%d')); });
  var s = im.select(nm).reduce(ee.Reducer.sum()).divide(100).toFloat();
  return s.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}).reproject(proj).set('y', y);
}
function stackLC(cls) { return ee.ImageCollection(years.map(function(y) { return frac(y, cls); })).toBands().rename(names()); }
var lcOut = {woody: stackLC(ee.List([1, 2, 3, 4, 5, 8, 9])), human: stackLC(ee.List([12, 13, 14]))};
Object.keys(lcOut).forEach(function(k) {
  Export.image.toDrive({image: lcOut[k], description: 'p16d_' + k + '_025deg', region: region, crs: 'EPSG:4326', crsTransform: [0.25, 0, -180, 0, -0.25, 90], maxPixels: 1e9, fileFormat: 'GeoTIFF'});
});
