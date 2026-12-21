// Copyright (c) 2026 Charan Bhattarai. MIT License.
// =====================================================================
// SENTINEL-1 SAR ANALYSIS, KATHMANDU METROPOLITAN CITY, 2019-2025
//  A. Annual composites (images per year)
//  B. Change vs 2019 and 7-year trend
//  C. Statistics: annual, seasonal, monthly, by land cover
//  UI: controls, legends, swipe compare, analysis panel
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
});

// ---------------- B. CHANGE AND TREND ----------------
var diffVis = {min: -4, max: 4, palette: ['2166ac', 'f7f7f7', 'b2182b']};
var pixelKm2 = ee.Image.pixelArea().divide(1e6);

var changeFeatures = YEARS.slice(1).map(function (y) {
  var d = annualImg[y].select('VV')
    .subtract(annualImg[BASE_YEAR].select('VV')).rename('dVV');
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
function classify(db) { return db.select(BANDS).classify(rf); }

var usable = slope.lte(SLOPE_MAX).and(recurrence.lte(RECURRENCE_MAX));

function floodMask(y) {
  var dryWater = classify(composite(period(y + '-01-01', 3)));
  var monsoon = period(y + '-06-01', 4);
  var everWet = ee.Image(ee.Algorithms.If(monsoon.size().gt(0),
    monsoon.map(function (i) {
      return classify(i.log10().multiply(10));
    }).max(),
    ee.Image(0).updateMask(0)));
  return everWet.eq(1).and(dryWater.eq(0)).and(usable).selfMask().clip(aoi);
}
var floodImg = {};
var floodTable = ee.FeatureCollection(YEARS.map(function (y) {
  floodImg[y] = floodMask(y);
  var a = pixelKm2.updateMask(floodImg[y]).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi,
    scale: 10, maxPixels: 1e10, tileScale: 4});
  return ee.Feature(null, {Year: String(y), flood_km2: a.get('area')});
}));

// ---- Event: 27-28 September 2024 flood ----
var before = period('2024-08-01', 1);
var after = s1.filterDate('2024-09-27', '2024-10-10')
  .sort('system:time_start');
var newWater = classify(composite(after.limit(1))).eq(1)
  .and(classify(composite(before)).eq(0))
  .and(usable).selfMask().clip(aoi);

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

// ======================= F. USER INTERFACE =======================
var RGB = {bands: ['VV', 'VH', 'VV_minus_VH'],
           min: [-18, -25, 3], max: [0, -7, 15]};
var VVV = {bands: ['VV'], min: [-20], max: [0]};
var TRENDV = {min: -0.5, max: 0.5, palette: diffVis.palette};
var LAYERS = ['SAR colour composite', 'VV backscatter',
  'Change vs 2019', 'Trend 2019-2025', 'Candidate flood',
  'Flood event Sep 2024'];

var map = ui.Map();
var leftMap = ui.Map();
map.centerObject(ktm, 12);
ui.Map.Linker([leftMap, map]);
map.setControlVisibility({layerList: true, zoomControl: true});
leftMap.setControlVisibility(false);

function text(v, style) { return ui.Label(v, style || {fontSize: '12px'}); }
var H = {fontWeight: 'bold', fontSize: '14px', margin: '10px 8px 4px'};

// ---- Legends ----
var legend = ui.Panel({style: {position: 'bottom-left', padding: '8px'}});
function colorBar(title, vis, lo, mid, hi) {
  legend.add(text(title, {fontWeight: 'bold', fontSize: '12px'}));
  legend.add(ui.Thumbnail({
    image: ee.Image.pixelLonLat().select('longitude'),
    params: {bbox: [0, 0, 1, 0.1], dimensions: '200x12',
             min: 0, max: 1, palette: vis}
  }));
  legend.add(ui.Panel([text(lo), text(mid, {fontSize: '12px',
    stretch: 'horizontal', textAlign: 'center'}), text(hi)],
    ui.Panel.Layout.flow('horizontal'), {width: '216px'}));
}
function swatch(color, name) {
  legend.add(ui.Panel([
    ui.Label('', {backgroundColor: color, padding: '7px', margin: '2px 6px'}),
    text(name)], ui.Panel.Layout.flow('horizontal')));
}
function drawLegend(name) {
  legend.clear();
  if (name === LAYERS[0]) {
    legend.add(text('Typical appearance', {fontWeight: 'bold'}));
    swatch('#e8d870', 'Built-up (strong VV)');
    swatch('#4a9a5a', 'Vegetation (relatively strong VH)');
    swatch('#101040', 'Water or smooth surface');
  } else if (name === LAYERS[1]) {
    colorBar('VV (dB)', ['000000', 'ffffff'], '-20', '-10', '0');
  } else if (name === LAYERS[2]) {
    colorBar('VV change (dB)', diffVis.palette, '-4 lower', '0', '+4 higher');
  } else if (name === LAYERS[3]) {
    colorBar('VV trend (dB/year)', diffVis.palette, '-0.5', '0', '+0.5');
  } else if (name === LAYERS[4]) {
    swatch('#00ffff', 'Water in monsoon, not in dry season');
  } else {
    swatch('#ff00ff', 'New water after 27 Sep 2024');
  }
  swatch('#ff0000', 'Metro boundary (outline)');
}

// ---- Controls ----
var yearSel = ui.Select({
  items: YEARS.map(String), value: '2025', onChange: redraw});
var layerSel = ui.Select({
  items: LAYERS, value: LAYERS[0], onChange: redraw});
var opacity = ui.Slider({min: 0, max: 1, value: 1, step: 0.05,
  style: {stretch: 'horizontal'},
  onChange: function (v) {
    if (map.layers().length() > 1) map.layers().get(0).setOpacity(v);
  }});
var compare = ui.Checkbox({
  label: 'Swipe: 2019 (left) vs selected year', onChange: setLayout});
var status = text('', {color: '#b00020', fontSize: '12px'});
var outline = ktm.style({color: 'red', fillColor: '00000000'});

function redraw() {
  var y = Number(yearSel.getValue()), name = layerSel.getValue();
  var img, vis = {};
  status.setValue('');
  if (name === LAYERS[0]) { img = annualImg[y]; vis = RGB; }
  else if (name === LAYERS[1]) { img = annualImg[y]; vis = VVV; }
  else if (name === LAYERS[2]) {
    img = annualImg[y].select('VV')
      .subtract(annualImg[BASE_YEAR].select('VV'));
    vis = diffVis;
    if (y === BASE_YEAR) status.setValue('2019 is the baseline: no change.');
  }
  else if (name === LAYERS[3]) { img = trend.select('scale'); vis = TRENDV; }
  else if (name === LAYERS[4]) {
    img = floodImg[y]; vis = {palette: ['00ffff']};
  }
  else {
    img = newWater; vis = {palette: ['ff00ff']};
    after.size().evaluate(function (n) {
      if (!n) status.setValue('No image on this orbit in the event window.');
    });
  }
  map.layers().reset([
    ui.Map.Layer(img, vis, name + ' ' + y, true, opacity.getValue()),
    ui.Map.Layer(outline, {}, 'Metro boundary')]);
  // Left side of swipe: same style for 2019 (composite or VV only)
  var lv = name === LAYERS[1] ? VVV : RGB;
  leftMap.layers().reset([
    ui.Map.Layer(annualImg[BASE_YEAR], lv, '2019'),
    ui.Map.Layer(outline, {}, 'Metro boundary')]);
  drawLegend(name);
  analyse(y);
}

// ---- Analysis panel ----
var summary = ui.Panel();
var request = 0;
function fmt(v, d) {
  return (v === null || v === undefined) ? 'n/a' : v.toFixed(d);
}
function analyse(y) {
  var id = ++request;
  summary.clear();
  summary.add(text('Calculating ' + y + '...'));
  var key = String(y);
  var one = function (fc) {
    return fc.filter(ee.Filter.eq('Year', key)).first();
  };
  var req = {
    a: one(annualTable),
    b: annualTable.filter(ee.Filter.eq('Year', '2019')).first(),
    f: one(floodTable)
  };
  if (y !== BASE_YEAR) req.c = one(changeTable);
  ee.Dictionary(req).evaluate(function (r, err) {
    if (id !== request) return; // a newer selection replaced this one
    summary.clear();
    if (err) { summary.add(text('Error: ' + err)); return; }
    var a = r.a.properties, b = r.b.properties;
    var d = a.VV - b.VV;
    var size = Math.abs(d) < 0.5 ? 'little changed' :
               (d > 0 ? 'higher' : 'lower');
    summary.add(text('Images used: ' + a.Image_Count));
    summary.add(text('Mean VV ' + fmt(a.VV, 2) + ' dB, VH ' +
                     fmt(a.VH, 2) + ' dB'));
    summary.add(text('VV vs 2019: ' + fmt(d, 2) + ' dB (' + size + ')'));
    if (r.c) {
      var c = r.c.properties;
      summary.add(text('Area up > 2 dB: ' + fmt(c.increase_km2, 2) +
        ' km². Area down > 2 dB: ' + fmt(c.decrease_km2, 2) + ' km².'));
    }
    summary.add(text('Candidate flood area: ' +
      fmt(r.f.properties.flood_km2, 3) + ' km² (unverified)'));
    summary.add(text('Higher VV can mean new structures, wetter soil or ' +
      'rougher ground. Check optical imagery before naming a cause.',
      {fontSize: '11px', color: '#666'}));
  });
}

function makeChart(fc, x, ys, title, unit, type) {
  return ui.Chart.feature.byFeature(fc, x, ys)
    .setChartType(type || 'LineChart')
    .setOptions({title: title, vAxis: {title: unit}, pointSize: 4,
                 legend: {position: 'bottom'}});
}
var charts = ui.Panel();
var loadCharts = ui.Button('Load charts', function () {
  charts.widgets().reset([
    makeChart(annualTable, 'Year', ['VV', 'VH'], 'Annual backscatter', 'dB'),
    makeChart(annualTable, 'Year',
      ['VV_Tree', 'VV_Cropland', 'VV_BuiltUp'], 'VV by land cover', 'dB'),
    makeChart(changeTable, 'Year', ['increase_km2', 'decrease_km2'],
      'Change area vs 2019', 'km²', 'ColumnChart'),
    makeChart(floodTable, 'Year', ['flood_km2'], 'Candidate flood', 'km²',
      'ColumnChart'),
    makeChart(monthlyTable, 'Date', ['VV', 'VH'], 'Monthly', 'dB')]);
});

var trendLabel = text('Calculating 7-year trend...');
annualTable.aggregate_array('VV').evaluate(function (v, err) {
  if (err || !v || v.length !== YEARS.length) {
    trendLabel.setValue('Trend not available.'); return;
  }
  var mx = 3, my = 0, num = 0, den = 0;
  v.forEach(function (q) { my += q / v.length; });
  v.forEach(function (q, i) {
    num += (i - mx) * (q - my); den += (i - mx) * (i - mx);
  });
  trendLabel.setValue('City-wide VV trend: ' + (num / den).toFixed(3) +
    ' dB/year (7 points, no significance test)');
});

// ---- Layout ----
var controls = ui.Panel([
  text('Kathmandu Metro SAR Explorer',
       {fontWeight: 'bold', fontSize: '18px'}),
  text('Sentinel-1, 2019-2025, descending orbit'),
  text('Year', H), yearSel, text('Layer', H), layerSel,
  text('Opacity', H), opacity, compare, status
], null, {width: '260px', padding: '8px'});

var side = ui.Panel([
  text('Selected year', H), summary,
  text('Whole period', H), trendLabel, loadCharts, charts
], null, {width: '360px', padding: '8px'});

map.add(legend);
var holder = ui.Panel({layout: ui.Panel.Layout.flow('horizontal'),
                       style: {stretch: 'both'}});
function setLayout(swipe) {
  holder.widgets().reset([swipe ?
    ui.SplitPanel({firstPanel: leftMap, secondPanel: map, wipe: true,
                   style: {stretch: 'both'}}) : map]);
}
ui.root.widgets().reset([controls, holder, side]);
ui.root.setLayout(ui.Panel.Layout.flow('horizontal'));
setLayout(false);
redraw();
