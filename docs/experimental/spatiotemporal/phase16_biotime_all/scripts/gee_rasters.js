// Phase XVI: global annual rasters at 0.25 degrees, 2001-2023 (23 bands per image, band name y2001..y2023).
// temperature (deg C, annual mean of ERA5-Land monthly), precipitation (mm, annual sum), woody and human (MODIS MCD12Q1 fraction of 500 m pixels in each 0.25 degree cell).
var proj = ee.Projection('EPSG:4326', [0.25, 0, -180, 0, -0.25, 90]);
var region = ee.Geometry.Rectangle([-180, -90, 180, 90], 'EPSG:4326', false);
var clim = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR'), land = ee.ImageCollection('MODIS/061/MCD12Q1');
var years = ee.List.sequence(2001, 2023);
function stack(fn) { return ee.ImageCollection(years.map(function(y) { y = ee.Number(y); return fn(y).set('y', y); })).toBands(); }
function names() { return years.map(function(y) { return ee.String('y').cat(ee.Number(y).format('%d')); }); }
function agg(img, maxPx) { return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: maxPx, bestEffort: true}).reproject(proj); }
function cl(y, band, scale, sum) { var c = clim.filterDate(ee.Date.fromYMD(y, 1, 1), ee.Date.fromYMD(y.add(1), 1, 1)).select(band); var im = sum ? c.sum().multiply(1000) : c.mean().subtract(273.15); return agg(im, 64); }
function lc(y, cls) { var im = land.filterDate(ee.Date.fromYMD(y, 1, 1), ee.Date.fromYMD(y.add(1), 1, 1)).first().select('LC_Type1'); return agg(im.remap(cls, ee.List.repeat(1, cls.length), 0), 4096); }
var out = {
  temperature: stack(function(y) { return cl(y, 'temperature_2m', 0, false); }),
  precipitation: stack(function(y) { return cl(y, 'total_precipitation_sum', 0, true); }),
  woody: stack(function(y) { return lc(y, [1, 2, 3, 4, 5, 8, 9]); }),
  human: stack(function(y) { return lc(y, [12, 13, 14]); })
};
Object.keys(out).forEach(function(k) {
  Export.image.toDrive({image: out[k].rename(names()).float(), description: 'p16_' + k + '_025deg', region: region, crs: 'EPSG:4326', crsTransform: [0.25, 0, -180, 0, -0.25, 90], maxPixels: 1e9, fileFormat: 'GeoTIFF'});
});
