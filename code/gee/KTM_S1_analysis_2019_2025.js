// Copyright (c) 2026 Charan Bhattarai. MIT License.
// =====================================================================
// SENTINEL-1 SAR ANALYSIS, KATHMANDU METROPOLITAN CITY, 2019-2025
//  A. Annual composites (images per year)
//  B. Change vs 2019 and 7-year trend
//  C. Statistics: annual, seasonal, monthly, by land cover
//  D. Surface-water / flood screening (Random Forest on VV, VH)
//     Approach adapted from cordmaur/Sentinel1-Flood-Finder
//     (re-written for GEE; its pre-trained model is NOT used)
// =====================================================================

// ---------------- 0. SETTINGS ----------------
var ktm = ee.FeatureCollection(
  'projects/graphite-bliss-486713-v5/assets/Kathmandu_metro');
var aoi = ktm.geometry();

var YEARS = [2019, 2020, 2021, 2022, 2023, 2024, 2025]; // client list
var BASE_YEAR = 2019;
var CHANGE_DB = 2;        // |change| in VV counted as real change
var RECURRENCE_MAX = 50;  // JRC recurrence (%) above this = usual water
var SLOPE_MAX = 5;        // degrees, for water mapping only
var SHOW_CHARTS = true;   // set false if "Too many concurrent aggregations"

Map.centerObject(ktm, 12);

// ---------------- 1. PRE-PROCESSING ----------------
var raw = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterDate('2019-01-01', '2026-01-01')
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'));

// One relative orbit only: mixing look angles in hills creates false change
var hist = ee.Dictionary(
  raw.filterBounds(aoi).aggregate_histogram('relativeOrbitNumber_start'));
var orbit = ee.Number.parse(hist.keys().sort(hist.values()).get(-1));
print('Images per relative orbit:', hist, 'Orbit used:', orbit);
var track = raw.filter(ee.Filter.eq('relativeOrbitNumber_start', orbit));

// Edge-noise mask + light speckle filter, done in LINEAR power units
function prep(img) {
  var angle = img.select('angle');
  var lin = ee.Image(10).pow(img.select(['VV', 'VH']).divide(10))
    .focalMean(30, 'circle', 'meters')
    .updateMask(angle.gt(31).and(angle.lt(45)));
  return lin.copyProperties(img, ['system:time_start']);
}
var s1 = track.filterBounds(aoi).map(prep);

// Median composite returned in dB; safe if a period has no images
var empty = ee.Image.constant([1, 1]).rename(['VV', 'VH'])
  .toFloat().updateMask(0);
function composite(col) {
  var med = ee.Image(ee.Algorithms.If(col.size().gt(0), col.median(), empty));
  var db = med.log10().multiply(10);
  return db.addBands(
    db.select('VV').subtract(db.select('VH')).rename('VV_minus_VH'));
}

function period(start, months) {
  var s = ee.Date(start);
  return s1.filterDate(s, s.advance(months, 'month'));
}
function meanStats(img, geom) {
  return img.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: geom,
    scale: 10, maxPixels: 1e10, tileScale: 4
  });
}

// ---------------- A. ANNUAL IMAGES ----------------
var annualImg = {};
var rgbVis = {bands: ['VV', 'VH', 'VV_minus_VH'],
              min: [-18, -25, 3], max: [0, -7, 15]};

YEARS.forEach(function (y) {
  var col = period(y + '-01-01', 12);
  annualImg[y] = composite(col).clip(aoi).set('year', y, 'n', col.size());
  print(y + ' image count:', col.size());
  print(ui.Thumbnail({
    image: annualImg[y].visualize(rgbVis),
    params: {region: aoi, dimensions: 450, format: 'png'}
  }));
  Map.addLayer(annualImg[y], rgbVis, 'RGB ' + y, y === 2025);
});

// ---------------- B. CHANGE AND TREND ----------------
var diffVis = {min: -4, max: 4, palette: ['2166ac', 'f7f7f7', 'b2182b']};
var pixelKm2 = ee.Image.pixelArea().divide(1e6);

var changeFeatures = YEARS.slice(1).map(function (y) {
  var d = annualImg[y].select('VV')
    .subtract(annualImg[BASE_YEAR].select('VV')).rename('dVV');
  Map.addLayer(d, diffVis, 'dVV ' + y + ' - ' + BASE_YEAR, false);
  var areas = pixelKm2.updateMask(d.gt(CHANGE_DB)).rename('increase_km2')
    .addBands(pixelKm2.updateMask(d.lt(-CHANGE_DB)).rename('decrease_km2'))
    .reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi,
                   scale: 10, maxPixels: 1e10, tileScale: 4});
  return ee.Feature(null, areas).set('Year', String(y));
});
var changeTable = ee.FeatureCollection(changeFeatures);

var trendCol = ee.ImageCollection(YEARS.map(function (y) {
  return ee.Image.constant(y).toFloat().rename('year')
    .addBands(annualImg[y].select('VV'));
}));
var trend = trendCol.reduce(ee.Reducer.linearFit()).clip(aoi);
Map.addLayer(trend.select('scale'),
  {min: -0.5, max: 0.5, palette: diffVis.palette},
  'VV trend (dB/year)', false);

// ---------------- C. TABLES ----------------
var worldCover = ee.ImageCollection('ESA/WorldCover/v200').first().clip(aoi);
var classes = [['Tree', 10], ['Cropland', 40], ['BuiltUp', 50]];

var annualTable = ee.FeatureCollection(YEARS.map(function (y) {
  var f = ee.Feature(null, meanStats(annualImg[y], aoi))
    .set('Year', String(y), 'Image_Count', annualImg[y].get('n'));
  classes.forEach(function (c) { // fixed 2021 land-cover strata
    var v = meanStats(annualImg[y].select('VV')
      .updateMask(worldCover.eq(c[1])), aoi).get('VV');
    f = f.set('VV_' + c[0], v);
  });
  return f;
}));

// [name, start month, length]; Oct-Dec keeps everything inside one year
var SEASONS = [['1_Winter', 1, 2], ['2_PreMonsoon', 3, 3],
               ['3_Monsoon', 6, 4], ['4_PostMonsoon', 10, 3]];
var seasonal = [], monthly = [];
YEARS.forEach(function (y) {
  SEASONS.forEach(function (s) {
    var col = period(ee.Date.fromYMD(y, s[1], 1), s[2]);
    seasonal.push(ee.Feature(null, meanStats(composite(col), aoi))
      .set('Year', String(y), 'Season', s[0], 'Image_Count', col.size()));
  });
  for (var m = 1; m <= 12; m++) {
    var mc = period(ee.Date.fromYMD(y, m, 1), 1);
    monthly.push(ee.Feature(null, meanStats(composite(mc), aoi))
      .set('Date', y + '-' + (m < 10 ? '0' : '') + m,
           'Image_Count', mc.size()));
  }
});
var seasonalTable = ee.FeatureCollection(seasonal);
var monthlyTable = ee.FeatureCollection(monthly);

function chart(fc, x, ys, title, unit, type) {
  print(ui.Chart.feature.byFeature(fc, x, ys)
    .setChartType(type || 'LineChart')
    .setOptions({title: title, vAxis: {title: unit},
                 hAxis: {title: x}, pointSize: 4}));
}
if (SHOW_CHARTS) {
  chart(annualTable, 'Year', ['VV', 'VH'], 'Annual backscatter', 'dB');
  chart(annualTable, 'Year', ['VV_Tree', 'VV_Cropland', 'VV_BuiltUp'],
        'Annual VV by land cover', 'dB');
  chart(changeTable, 'Year', ['increase_km2', 'decrease_km2'],
        'VV change area vs ' + BASE_YEAR, 'km²', 'ColumnChart');
  chart(monthlyTable, 'Date', ['VV', 'VH'], 'Monthly backscatter', 'dB');
}

// ---------------- D. WATER / FLOOD SCREENING ----------------
// Training region is wider than KMC so it includes real open water
var trainArea = ee.Geometry.Rectangle([84.9, 27.4, 85.6, 27.85]);
var jrc = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var occurrence = jrc.select('occurrence').unmask(0);
var recurrence = jrc.select('recurrence').unmask(0);
var slope = ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003'));
var BANDS = ['VV', 'VH'];

var label = ee.Image(0).where(occurrence.gte(90), 1)
  .updateMask(occurrence.gte(90).or(occurrence.eq(0))).rename('water');
var trainImg = composite(
  track.filterBounds(trainArea).filterDate('2021-01-01', '2022-01-01')
       .map(prep));

var samples = trainImg.select(BANDS).addBands(label)
  .stratifiedSample({
    numPoints: 800, classBand: 'water', region: trainArea,
    scale: 30, seed: 42, tileScale: 8
  }).randomColumn('r', 42);

var rf = ee.Classifier.smileRandomForest(100).train({
  features: samples.filter(ee.Filter.lt('r', 0.7)),
  classProperty: 'water', inputProperties: BANDS
});
var test = samples.filter(ee.Filter.gte('r', 0.7)).classify(rf)
  .errorMatrix('water', 'classification');
print('Agreement with JRC labels (not field accuracy):',
      test, test.accuracy());

function classify(db) { return db.select(BANDS).classify(rf); }

var usable = slope.lte(SLOPE_MAX).and(recurrence.lte(RECURRENCE_MAX));

var floodTable = ee.FeatureCollection(YEARS.map(function (y) {
  // Smooth in the dry season too (runway, roads) = not flood
  var dryWater = classify(composite(period(y + '-01-01', 3)));
  var monsoon = period(y + '-06-01', 4);
  var everWet = ee.Image(ee.Algorithms.If(monsoon.size().gt(0),
    monsoon.map(function (i) {
      return classify(i.log10().multiply(10));
    }).max(),
    ee.Image(0).updateMask(0)));
  var flood = everWet.eq(1).and(dryWater.eq(0)).and(usable)
    .selfMask().clip(aoi);
  Map.addLayer(flood, {palette: ['00ffff']}, 'Candidate flood ' + y, false);
  var a = pixelKm2.updateMask(flood).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi,
    scale: 10, maxPixels: 1e10, tileScale: 4});
  return ee.Feature(null, {Year: String(y), flood_km2: a.get('area')});
}));
if (SHOW_CHARTS) {
  chart(floodTable, 'Year', ['flood_km2'],
        'Monsoon candidate flood area', 'km²', 'ColumnChart');
}

// ---- Event check: 27-28 September 2024 flood ----
var before = period('2024-08-01', 1);
var after = s1.filterDate('2024-09-27', '2024-10-10');
print('Event images after 27 Sep 2024:', after.size(),
  after.aggregate_array('system:time_start').map(function (t) {
    return ee.Date(t).format('YYYY-MM-dd');
  }));
after.size().evaluate(function (n) {
  if (!n) { print('No image on this orbit in the event window.'); return; }
  var first = after.sort('system:time_start').limit(1);
  var newWater = classify(composite(first)).eq(1)
    .and(classify(composite(before)).eq(0))
    .and(usable).selfMask().clip(aoi);
  Map.addLayer(composite(first).select('VV').clip(aoi),
    {min: -20, max: 0}, 'VV after event', false);
  Map.addLayer(newWater, {palette: ['ff00ff']}, 'New water Sep 2024');
});

Map.addLayer(ktm.style({color: 'red', fillColor: '00000000'}), {},
             'Kathmandu Metro');

// ---------------- E. EXPORTS ----------------
[['KTM_S1_Annual', annualTable], ['KTM_S1_Seasonal', seasonalTable],
 ['KTM_S1_Monthly', monthlyTable], ['KTM_S1_Change', changeTable],
 ['KTM_S1_Flood', floodTable]].forEach(function (t) {
  Export.table.toDrive({collection: t[1], description: t[0],
                        fileFormat: 'CSV'});
});

function exportImage(img, name) {
  Export.image.toDrive({
    image: img.toFloat(), description: name, folder: 'KTM_S1',
    region: aoi, scale: 10, crs: 'EPSG:32645', maxPixels: 1e10
  });
}
YEARS.forEach(function (y) { exportImage(annualImg[y], 'KTM_S1_' + y); });
exportImage(trend.select('scale'), 'KTM_S1_VV_trend');
