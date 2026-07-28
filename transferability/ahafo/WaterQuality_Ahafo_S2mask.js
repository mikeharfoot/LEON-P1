// =================================================================================================
//  WATER QUALITY HOTSPOT WORKFLOW (SENTINEL-2 / GEE) — AHAFO TRANSFER, STATIC S2 WATER MASK VERSION
//  Based on WaterQuality_single_AOI.js (Pilot 1, Jequitinhonha). Two changes from the original:
//    1) AOI (`geometry`) pasted in directly for the Ahafo, Ghana transfer context.
//    2) Section 3.3 water masking replaced: the default JRC Global Surface Water mask was found
//       (empirically, by inspecting a first run's exported water_valid band) to detect ZERO valid
//       water pixels along the Tano River mainstem here -- it only picked up the mine's own water
//       impoundments. Following the same fix validated at the Catoca (Angola) transfer, water masking
//       now uses a static Sentinel-2-derived mask (NDWI/MNDWI thresholds on the baseline median
//       composite) instead of JRC GSW. Everything downstream of section 3.3 is unchanged -- it all
//       still reads from the `stableWaterMask` variable, whichever way it was built.
// =================================================================================================


// =================================================================================================
//  0) MAP VIEW / INPUTS
// =================================================================================================

// (Original script displayed a `table` asset here for context; not available for this transfer, removed.)


// =================================================================================================
//  1) USER PARAMETERS (centralized)
// =================================================================================================

// 1.1 Analysis period (all processing uses these dates)
var startDate = '2018-01-01';
var endDate   = '2025-12-31';

// 1.2 Baseline period (used to compute monthly climatology statistics, AND now also used to build
//     the static water mask below)
var baselineStart = '2018-01-01';
var baselineEnd   = '2022-12-31';

// 1.3 Composite cadence (currently monthly only; variable kept for future extension)
var cadence = 'monthly';

// 1.4 Anomaly & persistence thresholds
var anomalyZThreshold = 2;          // z-score threshold to call an exceedance (monthly anomaly)
var minMonthsPerYearForHotspot = 2; // k-month persistence threshold (annual). At least k months in a year must exceed.
var minContiguousPixels = 6;        // minimum hotspot cluster size in pixels (spatial coherence)
var effectThreshold = 0.40;         //fractional effect size threshold vs baseline (e.g. 0.40 = +40%).

// ---------------------------
// a) Indicator choices
// ---------------------------
var hotspotBand = 'NDTI';      // 'NDTI' or 'NDCI'
var climBand = 'NDTI';         // 'NDTI' or 'NDCI'

// ---------------------------
// b) Visualization parameters (map display only)
// ---------------------------
var vizYear = 2024;  // pick a post-baseline year so there's something to see; change freely
var vizNDTI = {min: -0.2, max: 0.6, palette: ['blue','green','yellow','orange','red']};
var vizNDCI = {min: -0.2, max: 0.6, palette: ['purple','white','green']};
var mapDisplayCRS = 'EPSG:3857';
var mapDisplayScale = 200;

// ---------------------------
// c) Export parameters
// ---------------------------
var exportFolder = 'GEE_exports_S2mask';  // separate folder from the JRC-mask run, so both are kept
var exportScale = 10;
var exportMaxPixels = 1e13;
var doExampleExport = false;


// =================================================================================================
//  AOI — Ahafo, Ghana transfer context
// =================================================================================================
var geometry = ee.Geometry.Rectangle([-2.368071, 6.886098, -2.285056, 7.107863]);
Map.centerObject(geometry, 11);


// =================================================================================================
//  2) SENTINEL-2 BAND DEFINITIONS
// =================================================================================================
var bands = {
  blue:     'B2',
  green:    'B3',
  red:      'B4',
  redEdge:  'B5',
  redEdge2: 'B6',
  redEdge3: 'B7',
  nir:      'B8',
  nirA:     'B8A',
  swir1:    'B11',
  swir2:    'B12',
  scl:      'SCL'
};

var bandNames = [
  bands.blue, bands.green, bands.red,
  bands.redEdge, bands.redEdge2, bands.redEdge3,
  bands.nir, bands.nirA, bands.swir1, bands.swir2
];

// =================================================================================================
//  3) PREPROCESSING FUNCTIONS
// =================================================================================================

// 3.1 Cloud / shadow masking using Sentinel-2 SCL
function maskS2sr(image) {
  var scl = image.select(bands.scl);
  var mask = scl.neq(3)
    .and(scl.neq(8))
    .and(scl.neq(9))
    .and(scl.neq(10))
    .and(scl.neq(11));
  return image.updateMask(mask);
}

// 3.2 Convert scaled SR reflectance (0..10000) to physical reflectance (0..1)
function toReflectance(image) {
  var scaled = image.select(bandNames).divide(10000).rename(bandNames);
  return image.addBands(scaled, null, true);
}

// -------------------------------------------------------------------------------------------------
// 3.3 Water mask -- STATIC SENTINEL-2-DERIVED VERSION (replaces JRC Global Surface Water)
//
//   Why: a first run of the original JRC-GSW-based script over this AOI exported a water_valid
//   band with ZERO valid pixels anywhere along the traced Tano River mainstem -- JRC's stable
//   occurrence>=10% threshold does not detect this river at all here (likely narrow channel width
//   combined with canopy/cloud contamination), while it does pick up the mine's own large, stable
//   water impoundments nearby. This mirrors the water-masking problem already solved for the
//   Catoca (Angola) transfer: replace JRC GSW with a static mask built directly from Sentinel-2.
//
//   Method: build a cloud-masked, reflectance-scaled composite over the BASELINE period only,
//   take its median, compute NDWI and MNDWI from that single composite, and threshold. This one
//   static mask is then applied uniformly to every month in the full analysis period (baseline
//   and post-baseline alike) -- preserving the original design's principle of a single, fixed
//   water mask, just built from a different source.
// -------------------------------------------------------------------------------------------------

var s2ForMask = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(geometry)
  .filterDate(baselineStart, baselineEnd)
  .map(maskS2sr)
  .map(toReflectance);

var baselineCompositeForMask = s2ForMask.median();

var ndwiThreshold = -0.05;   // starting point validated at Catoca -- inspect the mask visually
var mndwiThreshold = -0.05;  // (see Map layer added below) before trusting it for export

var ndwiForMask = baselineCompositeForMask.normalizedDifference([bands.green, bands.nir]).rename('NDWI');
var mndwiForMask = baselineCompositeForMask.normalizedDifference([bands.green, bands.swir1]).rename('MNDWI');

var stableWaterMask = ndwiForMask.gt(ndwiThreshold)
  .or(mndwiForMask.gt(mndwiThreshold))
  .clip(geometry);

// Visual check -- IMPORTANT: inspect this layer against a satellite basemap before running exports.
// You should see the Tano River channel (and the mine's ponds) highlighted, not just the ponds.
Map.addLayer(stableWaterMask, {min: 0, max: 1, palette: ['white', 'blue']}, 'Static S2 Water Mask (NDWI/MNDWI)');

// 3.4 Compute indices used in this workflow
function computeIndices(image) {
  var r = image.select(bands.red);
  var re = image.select(bands.redEdge);

  var ndci = re.subtract(r).divide(re.add(r)).rename('NDCI');
  var ndti = image.select(bands.red).subtract(image.select(bands.green))
                    .divide(image.select(bands.red).add(image.select(bands.green)))
                    .rename('NDTI');

  var rrsRed = r.rename('RRED');

  return image.addBands([ndci, ndti, rrsRed]);
}

// =================================================================================================
//  4) BUILD PREPROCESSED SENTINEL-2 COLLECTION (WATER-ONLY, INDICES ADDED)
// =================================================================================================

var s2Pre = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(geometry)
  .filterDate(startDate, endDate)
  .map(maskS2sr)
  .map(toReflectance)
  .map(function(img){ return img.updateMask(stableWaterMask); })
  .map(computeIndices);

print('S2 preprocessed (with indices) count:');
print(s2Pre.size());

// =================================================================================================
//  5) MONTHLY COMPOSITES (MEDIAN PER MONTH)
// =================================================================================================

function monthlyComposites(collection, startStr, endStr) {
  var start = ee.Date(startStr);
  var end = ee.Date(endStr);
  var nMonths = end.difference(start, 'month').subtract(1);
  var months = ee.List.sequence(0, nMonths);

  return ee.ImageCollection.fromImages(
    months.map(function(m) {
      var startM = start.advance(m, 'month');
      var endM = startM.advance(1, 'month');
      var comp = collection.filterDate(startM, endM)
        .median()
        .set('system:time_start', startM.millis())
        .set('year', startM.get('year'))
        .set('month', startM.get('month'));
      return comp;
    })
  );
}

var monthly = monthlyComposites(s2Pre, startDate, endDate);

function addValidPixelCount(img) {
  var nBands = img.bandNames().size();
  var anyValidMask = ee.Image(ee.Algorithms.If(
    nBands.gt(0),
    img.mask().reduce(ee.Reducer.max()).rename('valid'),
    ee.Image(0).rename('valid').updateMask(ee.Image(0))
  ));
  // Coarsened on purpose: this is only checking whether ANY pixel has valid
  // data that month, not measuring anything quantitative -- doing that check
  // at native 10 m resolution across ~96 months was the likely cause of a
  // "User memory limit exceeded" error. bestEffort lets GEE auto-coarsen
  // further rather than fail outright if this AOI/scale combination is still
  // too heavy.
  var validCount = anyValidMask.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: geometry,
    scale: 40,
    maxPixels: 1e9,
    bestEffort: true
  }).getNumber('valid');
  return img.set('valid_count', validCount);
}

var monthlyWithCounts = monthly.map(addValidPixelCount);
var monthlyValid = monthlyWithCounts.filter(ee.Filter.gt('valid_count', 0));

print('Monthly (raw):');   print(monthly.size());
print('Monthly (valid):'); print(monthlyValid.size());

// =================================================================================================
//  6) QUICK VISUAL CHECKS (OPTIONAL)
// =================================================================================================

var exampleNDTI = ee.Image(monthlyValid.first());
print('Bands on example monthly composite:');
print(exampleNDTI.bandNames());

var hasNDTI = exampleNDTI.bandNames().contains('NDTI');
exampleNDTI = ee.Image(ee.Algorithms.If(hasNDTI, exampleNDTI, computeIndices(exampleNDTI)));

Map.addLayer(
  exampleNDTI.select('NDTI'),
  vizNDTI,
  'Monthly Composite – NDTI (Turbidity Proxy)'
);

// =================================================================================================
//  7) BASELINE CLIMATOLOGY (12 MONTHS, BASELINE PERIOD)
// =================================================================================================

function baselineMonthlyMedian(monthlyCollection, baselineStart, baselineEnd) {
  var base = monthlyCollection.filterDate(baselineStart, baselineEnd);
  var months = ee.List.sequence(1, 12);
  var byMonth = months.map(function(m) {
    var monthImgs = base.filter(ee.Filter.eq('month', m));
    return ee.Algorithms.If(
      monthImgs.size().gt(0),
      monthImgs.median().set('month', m),
      ee.Image(0).updateMask(ee.Image(0)).set('month', m)
    );
  });
  return ee.ImageCollection.fromImages(byMonth);
}

var baseline = baselineMonthlyMedian(monthlyValid, baselineStart, baselineEnd);
print('Baseline months (should be up to 12):'); print(baseline.size());

// =================================================================================================
//  8) ANOMALY COMPUTATION (MONTHLY Z-SCORE)
// =================================================================================================

function computeZscore(img) {
  var month = ee.Number(img.get('month'));
  var bImg  = ee.Image(baseline.filter(ee.Filter.eq('month', month)).first());
  var meanImg = bImg.select(hotspotBand);
  var baseColl = monthlyValid.filterDate(baselineStart, baselineEnd)
                             .filter(ee.Filter.eq('month', month));
  var stdImg = baseColl.select(hotspotBand).reduce(ee.Reducer.stdDev());
  var z = img.select(hotspotBand).subtract(meanImg)
             .divide(stdImg.max(0.0001))
             .rename('z_' + hotspotBand);
  return img.addBands(z);
}

var monthlyZ = monthlyValid.map(computeZscore);

// =================================================================================================
//  9) ANNUAL PERSISTENCE & HOTSPOT GENERATION
// =================================================================================================

function annualHotspot(year) {
  year = ee.Number(year).toInt();
  var ystr = year.format();

  var yearStart = ee.Date.fromYMD(year, 1, 1);
  var yearEnd   = yearStart.advance(1, 'year');

  var monthsInYear = monthlyZ.filterDate(yearStart, yearEnd);

  var exceedColl = monthsInYear.map(function(img) {
    var month = ee.Number(img.get('month'));
    var baseMonthImg = ee.Image(baseline.filter(ee.Filter.eq('month', month)).first());
    var meanImg = baseMonthImg.select(hotspotBand);
    var denom = meanImg.max(1e-6);
    var effect = img.select(hotspotBand).subtract(meanImg)
                    .divide(denom)
                    .rename('effect');
    var exceedZ   = img.select('z_' + hotspotBand).gt(anomalyZThreshold);
    var exceedEff = effect.gt(effectThreshold);
    var exceed = exceedZ.and(exceedEff).rename('exceed');
    var validMask = img.select(hotspotBand).mask();
    return exceed.updateMask(validMask);
  });

  var exceedSum = exceedColl.sum().rename('exceed_count').set('year', year);
  var hotspotBinary = exceedSum.gte(minMonthsPerYearForHotspot).selfMask();
  var conn = hotspotBinary.connectedPixelCount(8, true);
  var hotspotClusters = hotspotBinary.updateMask(conn.gte(minContiguousPixels));
  var hotspotBandName = ee.String('hotspot_').cat(ystr);
  var hotspot = hotspotClusters.rename(hotspotBandName).set('year', year);

  return exceedSum.addBands(hotspot).set('year', year);
}

var startYear = ee.Number(ee.Date(startDate).get('year'));
var endYear   = ee.Number(ee.Date(endDate).advance(-1, 'day').get('year'));
var years     = ee.List.sequence(startYear, endYear);

var annualCollection = ee.ImageCollection.fromImages(
  years.map(function(y) { return annualHotspot(ee.Number(y)); })
);

print('Annual hotspot images:'); print(annualCollection.size());

// =================================================================================================
//  10) OPTIONAL VISUALIZATION OF ONE YEAR HOTSPOT
// =================================================================================================

var exampleMonth = ee.Image(monthlyValid.first());
Map.addLayer(
  exampleMonth.select(hotspotBand),
  hotspotBand === 'NDTI' ? vizNDTI : vizNDCI,
  'Monthly Composite – ' + hotspotBand
);

var exampleHotspot = annualCollection.filter(ee.Filter.eq('year', vizYear)).first();
Map.addLayer(
  exampleHotspot.select('hotspot_' + vizYear)
    .reproject({crs: mapDisplayCRS, scale: mapDisplayScale}),
  {min: 0, max: 1, palette: ['white','red']},
  'Hotspot ' + vizYear + ' (z>' + anomalyZThreshold + ', ≥' + minMonthsPerYearForHotspot + ' months)'
);

// =================================================================================================
//  11) EXPORTS
// =================================================================================================

if (doExampleExport) {
  Export.image.toDrive({
    image: exampleHotspot.select('hotspot_' + vizYear),
    description: 'Hotspot_' + vizYear + '_' + hotspotBand,
    folder: exportFolder,
    region: geometry,
    scale: exportScale,
    maxPixels: exportMaxPixels
  });
}

// EXPORT 1: Baseline climatology as ONE 12-band GeoTIFF (NDTI)
var baselineMed12_NDTI = ee.ImageCollection.fromImages(
  ee.List.sequence(1, 12).map(function(m) {
    m = ee.Number(m);
    var mm = m.format('%02d');
    var monthImgs = monthlyValid
      .filterDate(baselineStart, baselineEnd)
      .filter(ee.Filter.eq('month', m))
      .select([climBand]);
    var med = monthImgs.median().toFloat();
    var emptyMed = ee.Image(0).toFloat().updateMask(ee.Image(0));
    var bandName = ee.String('baseline_median_m').cat(mm);
    var out = ee.Image(ee.Algorithms.If(
      monthImgs.size().gt(0),
      med.rename(bandName),
      emptyMed.rename(bandName)
    ));
    return out;
  })
).toBands();

var cleanedNames = ee.List.sequence(1, 12).map(function(m) {
  m = ee.Number(m);
  return ee.String('baseline_median_m').cat(m.format('%02d'));
});

baselineMed12_NDTI = baselineMed12_NDTI.rename(cleanedNames);

print('Baseline median climatology stack (NDTI) band names:');
print(baselineMed12_NDTI.bandNames());

Export.image.toDrive({
  image: baselineMed12_NDTI,
  description: 'BaselineMedian_12Bands_NDTI_' + baselineStart.slice(0, 4) + '-' + baselineEnd.slice(0, 4) + '_S2mask',
  folder: exportFolder,
  region: geometry,
  scale: exportScale,
  maxPixels: exportMaxPixels
});

// EXPORT 2: Annual exports (per year) as 3-band GeoTIFF
var startYear = parseInt(startDate.slice(0, 4), 10);
var endYear   = parseInt(endDate.slice(0, 4), 10);

function validMaskTo01(img) {
  return img.select(hotspotBand).mask().rename('valid');
}

for (var y = startYear; y <= endYear; y++) {

  var annualImg = ee.Image(
    annualCollection.filter(ee.Filter.eq('year', y)).first()
  );

  var yearStart = ee.Date.fromYMD(y, 1, 1);
  var yearEnd   = yearStart.advance(1, 'year');

  var yearValid = monthlyZ
    .filterDate(yearStart, yearEnd)
    .map(validMaskTo01)
    .max()
    .rename('water_valid_' + y)
    .toByte();

  var exportImg = annualImg
    .select(['exceed_count', 'hotspot_' + y])
    .toByte()
    .addBands(yearValid);

  Export.image.toDrive({
    image: exportImg,
    description: 'AnnualHotspot_ExceedCount_ValidMask_' + y + '_' + hotspotBand + '_S2mask',
    folder: exportFolder,
    region: geometry,
    scale: exportScale,
    maxPixels: exportMaxPixels
  });
}
