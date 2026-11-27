#!/usr/bin/env python3
"""
SAR Avalanche Inventory, Colorado Front Range. Google Earth Engine export script.

Exports per-season anomaly rasters, the summer baseline, and cross-season and terrain
reference rasters to Google Drive. Thresholding, polygonizing and confidence classes
are NOT done here: they are a manual ArcGIS Pro step that produces the *_edit.shp
files read by vectorize.py.

v3 changes (not yet run; the published map comes from the v2 run):
  - terrain flattening uses the per-pixel S1 'angle' band and a corrected sensor azimuth
  - layover/shadow masked by local incidence angle
  - persistence gate (n_hits >= min_hits) instead of a bare per-pixel max
  - slope, water and forest (ESA WorldCover) masks applied in GEE
Outputs are suffixed _v3 so they do not overwrite the v2 rasters.
"""

#
# 1. IMPORTS AND INITIALIZZATION
# 
import ee
import math
import sys

ee.Initialize(project='alec-avalanche')
print(" Initialized (project: alec-avalanche)")

# 
# 2. PARAM section
# 
# (coodrs for central spot. righ now dillion resovoir)
PARAMS = {
    'bbox': [-106.43, 39.41, -105.34, 39.95],

    'seasons': [
        ('21_22', '2021-07-01', '2021-09-30', '2022-01-01', '2022-04-30'),
        ('22_23', '2022-07-01', '2022-09-30', '2023-01-01', '2023-04-30'),
        ('23_24', '2023-07-01', '2023-09-30', '2024-01-01', '2024-04-30'),
    ],

    'orbit_direction': 'DESCENDING',
    'instrument_mode': 'IW',
    'enl': 4.4,                     # Equivalent Number of looks for S1 GRD IW
    'speckle_kernel_radius': 1,     # pixels (1 is 3×3 window)

    # Radar geometry for LIA computation. The incidence angle now comes from the
    # per-pixel Sentinel-1 'angle' band (it was a constant 38 deg in the published run).
    # Azimuth measured from the ground TOWARD the satellite. A descending pass heads
    # ~193 deg and looks right, so the beam travels toward ~283 deg and the sensor sits
    # at ~103 deg. The published run passed 283 here, which mirrors LIA across slopes
    # (sensor-facing slopes got the larger angle).
    'sensor_azimuth_deg': 103.0,

    # Layover/shadow mask: drop pixels whose local incidence angle is outside this range.
    # ponytail: LIA band rule, not a true layover/shadow geometry model; swap for an RTC
    # product (e.g. ASF HyP3 RTC layover-shadow mask) if steep-terrain artefacts remain.
    'lia_min_deg': 20.0,
    'lia_max_deg': 80.0,

    # Channel weights for combined z-score
    'w_vv': 0.45,
    'w_vh': 0.35,
    'w_ratio': 0.20,

    # Persistence: a pixel only scores if combined z >= z_threshold in at least
    # min_hits winter acquisitions. Debris persists across a 12-day revisit; a single
    # noisy or wet-snow scene does not. Replaces the bare per-pixel max.
    'z_threshold': 3.0,
    'min_hits': 2,

    # Static analysis mask. The published run applied slope and water masks by hand in
    # ArcGIS Pro and no forest mask; these apply them in GEE before export.
    'slope_min_deg': 20.0,
    'slope_max_deg': 70.0,
    'water_occurrence_max': 50,     # JRC GSW occurrence, percent
    'mask_forest': True,            # ESA WorldCover v200 class 10 (tree cover)

    # Export settings
    'export_folder': 'avalanche_project',
    'export_crs': 'EPSG:32613',
    'export_scale_m': 20,
}

aoi = ee.Geometry.BBox(*PARAMS['bbox'])
export_tasks = []

print(f" Parameters loaded   {len(PARAMS['seasons'])} seasons")


# 
# 3. STATIC LAYERS
# 
dem = ee.Image('USGS/3DEP/10m').clip(aoi)
slope_deg = ee.Terrain.slope(dem).rename('slope')
aspect_deg = ee.Terrain.aspect(dem).rename('aspect')

###### Local incidence angle from DEM + per-pixel S1 incidence angle
# All math uses single-band images renamed to a common name to avoid
# band-name mismatches in GEE arithmetic.
DEG = math.pi / 180
_s = slope_deg.multiply(DEG).rename('x')     # slope in rad
_a = aspect_deg.multiply(DEG).rename('x')    # aspect in rad
_pa = ee.Image.constant(PARAMS['sensor_azimuth_deg']).multiply(DEG).rename('x')


def local_incidence_deg(angle_deg):
    """Local incidence angle (deg) from DEM slope/aspect and the S1 'angle' band.

    cos(LIA) = cos(slope)*cos(θ) + sin(slope)*sin(θ)*cos(φ_sensor - aspect)
    where θ is the ellipsoid incidence angle of this pixel in this scene.
    """
    te = angle_deg.multiply(DEG).rename('x')
    cos_lia = (
        _s.cos().multiply(te.cos())
        .add(_s.sin().multiply(te.sin()).multiply(_pa.subtract(_a).cos()))
    ).clamp(-1, 1).rename('x')  # clamp to valid acos domain
    return cos_lia.acos().divide(DEG).rename('lia')


#  Static analysis mask: slope range, permanent water, optional forest
slope_ok = slope_deg.gte(PARAMS['slope_min_deg']).And(slope_deg.lte(PARAMS['slope_max_deg']))
not_water = (ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence')
             .unmask(0).lt(PARAMS['water_occurrence_max']))
analysis_mask = slope_ok.And(not_water)
if PARAMS['mask_forest']:
    tree_cover = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map').eq(10)
    analysis_mask = analysis_mask.And(tree_cover.Not())
analysis_mask = analysis_mask.rename('analysis_mask').clip(aoi)

print(" Static layers built")


# 
# 4. PREPROCESSING FUNCTIONS
# 

def load_s1(date_start, date_end):
    """Load S1 GRD IW collection for the study area and date range."""
    col = (ee.ImageCollection('COPERNICUS/S1_GRD')
           .filterBounds(aoi)
           .filterDate(date_start, date_end)
           .filter(ee.Filter.eq('instrumentMode', PARAMS['instrument_mode']))
           .filter(ee.Filter.eq('orbitProperties_pass', PARAMS['orbit_direction']))
           .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
           .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
           .select(['VV', 'VH', 'angle']))
    return col


def lee_filter(image):
    """Lee adaptive speckle filter in the linear power domain.

    Operates ONLY on VV and VH.  Angle band is never touched.
    All intermediate images are renamed to matching band names
    to guarantee GEE arithmetic operates correctly.
    """
    enl = PARAMS['enl']
    r = PARAMS['speckle_kernel_radius']
    kernel = ee.Kernel.square(r, 'pixels')

    # Process each polarization indepentent to avoid any multi-band
    # name-matching issues
    filtered_bands = []
    for pol in ['VV', 'VH']:
        # dB --> linear power
        band_db = image.select(pol).rename('b')
        band_lin = ee.Image(10).rename('b').pow(band_db.divide(10))

        # Local stas
        local_mean = band_lin.reduceNeighborhood(
            reducer=ee.Reducer.mean(), kernel=kernel
        ).rename('b')
        local_var = band_lin.reduceNeighborhood(
            reducer=ee.Reducer.variance(), kernel=kernel
        ).rename('b')

        # Lee weight: k = max(0, 1 - Cu²/Ci²)
        cu_sq = 1.0 / enl   # scalarnoise variance coefficient
        ci_sq = local_var.divide(local_mean.pow(2)).max(1e-10)
        k = ee.Image(1).rename('b').subtract(
            ee.Image(cu_sq).rename('b').divide(ci_sq)
        ).clamp(0, 1)

        # Apply: filtered = mean + k * (pixel - mean)
        filt_lin = local_mean.add(k.multiply(band_lin.subtract(local_mean)))

        # Linear --> dB
        filt_db = filt_lin.max(1e-10).log10().multiply(10).rename(pol)
        filtered_bands.append(filt_db)

    # Reassemble: filtered VV + filtered VH + original angle
    return (filtered_bands[0]
            .addBands(filtered_bands[1])
            .addBands(image.select('angle')))


def terrain_flatten(image):
    """Apply gamma-nought terrain correction and mask layover/shadow.

    γ0_dB = σ0_dB − 10·log10(cos(LIA)), with LIA from this scene's 'angle' band.
    Pixels with LIA outside [lia_min_deg, lia_max_deg] are masked, so they never
    enter the baseline or the winter scores.
    """
    lia = local_incidence_deg(image.select('angle'))
    geom_ok = lia.gte(PARAMS['lia_min_deg']).And(lia.lte(PARAMS['lia_max_deg']))
    # Floor cos(LIA) at 0.05 to avoid log(0); those pixels are masked anyway.
    correction_db = lia.multiply(DEG).cos().max(0.05).log10().multiply(10)
    vv = image.select('VV').subtract(correction_db.rename('VV')).rename('VV')
    vh = image.select('VH').subtract(correction_db.rename('VH')).rename('VH')
    return vv.addBands(vh).updateMask(geom_ok).addBands(image.select('angle'))


def add_ratio(image):
    """Add VV/VH ratio band (dB difference)."""
    ratio = image.select('VV').subtract(image.select('VH')).rename('ratio')
    return image.addBands(ratio)


def preprocess(image):
    """Full preprocessing: speckle filter --> terrain flatten --> add ratio."""
    return add_ratio(terrain_flatten(lee_filter(image)))


print(" Preprocessing functions defined")


# 
# 5. BASELINE computTION
# 

def build_baseline(summer_start, summer_end, label):
    """Build per-pixel temporal median and MAD from summer imagery.

    The temporal median of ~7-9 summer images acts as a multi-temporal
    speckle filter AND a robust central tendency estimator.
    """
    col = load_s1(summer_start, summer_end).map(preprocess)

    # how many images
    count = col.size().getInfo()
    print(f"  {label} summer images: {count}")
    if count == 0:
        print(f"  ⚠ ZERO summer images for {label}! Check date range / filters.")
        sys.exit(1)

    # Process each band independently for clarity
    bands = ['VV', 'VH', 'ratio']
    median = col.select(bands).median()   # per-pixel temporal median
    # median bands: ['VV', 'VH', 'ratio']   median() preserves names

    # MAD = median(|x_i - median|)
    def abs_dev(img):
        return img.select(bands).subtract(median).abs()

    mad = col.map(abs_dev).median()
    # Floor MAD to avoid /0   0.1 dB is well below measurement noise
    mad = mad.max(0.1)

    #  sample baseline values
    sample = median.reduceRegion(
        reducer=ee.Reducer.mean(),
        geometry=aoi, scale=500, maxPixels=1e6, bestEffort=True
    ).getInfo()
    print(f"  {label} baseline mean values: {sample}")

    mad_sample = mad.reduceRegion(
        reducer=ee.Reducer.mean(),
        geometry=aoi, scale=500, maxPixels=1e6, bestEffort=True
    ).getInfo()
    print(f"  {label} MAD mean values: {mad_sample}")

    return {'median': median, 'mad': mad}


print(" Baseline builder defined")


# 
# 6. ANOMALY SCORING / CHANGE DETECTION
# 

def score_winter_image(image, baseline):
    """Score one winter image against the summer baseline.

    For each band: z = (winter - baseline_median) / MAD
    Positive z --> backscatter INCREASED relative to summer.
    The weighted combined z is computed per image, so all channels come from
    the same acquisition.
    """
    bands = ['VV', 'VH', 'ratio']
    diff = image.select(bands).subtract(baseline['median'])
    z = diff.divide(baseline['mad'])
    #  rename all channels to 'z' before arithmetic so ee.Image.add() matches bands
    w_vv, w_vh, w_r = PARAMS['w_vv'], PARAMS['w_vh'], PARAMS['w_ratio']
    combined_z = (
        z.select('VV').rename('z').multiply(w_vv)
        .add(z.select('VH').rename('z').multiply(w_vh))
        .add(z.select('ratio').rename('z').multiply(w_r))
    ).divide(w_vv + w_vh + w_r).rename('combined_z')
    # Also keep raw VV dB change for diagnostics
    vv_db = diff.select('VV').rename('VV_db_change')
    # Acquisition day of year, so the peak can be dated for a CAIC time-window join
    doy = ee.Image.constant(image.date().getRelative('day', 'year')).add(1).toFloat().rename('doy')
    return z.addBands(combined_z).addBands(vv_db).addBands(doy)


def compute_anomaly(winter_start, winter_end, baseline, label):
    """Compute the persistence-gated anomaly across all winter images.

    Returns a multi-band image with:
      combined_z      peak combined z, set to 0 where fewer than min_hits
                      acquisitions reach z_threshold (use this for detection)
      n_hits          number of acquisitions with combined z >= z_threshold
      peak_doy        day of year (1 = Jan 1) of the acquisition with the peak combined z
      combined_z_max  ungated peak combined z (the old max-z behaviour)
      VV_z, VH_z, ratio_z, VV_db_max   per-channel peaks, diagnostics only
    """
    col = load_s1(winter_start, winter_end).map(preprocess)

    #  Diagnostic 
    count = col.size().getInfo()
    print(f"  {label} winter images: {count}")
    if count == 0:
        print(f"  ⚠ ZERO winter images for {label}!")
        sys.exit(1)

    z_col = col.map(lambda img: score_winter_image(img, baseline))

    # Per-channel peaks, kept for diagnostics
    max_vv_z = z_col.select('VV').max().rename('VV_z')
    max_vh_z = z_col.select('VH').max().rename('VH_z')
    max_ratio_z = z_col.select('ratio').max().rename('ratio_z')
    max_vv_db = z_col.select('VV_db_change').max().rename('VV_db_max')

    #  Persistence: count acquisitions above threshold; gate the peak on it
    combined_z_max = z_col.select('combined_z').max().rename('combined_z_max')
    n_hits = (z_col.select('combined_z')
              .map(lambda img: img.gte(PARAMS['z_threshold']))
              .sum().rename('n_hits'))
    combined_z = (combined_z_max
                  .where(n_hits.lt(PARAMS['min_hits']), 0)
                  .rename('combined_z'))
    peak_doy = z_col.select(['combined_z', 'doy']).qualityMosaic('combined_z').select('doy').rename('peak_doy')

    # test sample anomaly values
    sample = combined_z.reduceRegion(
        reducer=ee.Reducer.percentile([5, 50, 95, 99]),
        geometry=aoi, scale=500, maxPixels=5e7, bestEffort=True
    ).getInfo()
    print(f"  {label} combined_z percentiles: {sample}")

    vv_db_sample = max_vv_db.reduceRegion(
        reducer=ee.Reducer.percentile([5, 50, 95, 99]),
        geometry=aoi, scale=500, maxPixels=5e7, bestEffort=True
    ).getInfo()
    print(f"  {label} VV dB change percentiles: {vv_db_sample}")

    # Stack all channels into one multi-band image for export, inside the analysis mask
    result = (combined_z
              .addBands(n_hits)
              .addBands(peak_doy)
              .addBands(combined_z_max)
              .addBands(max_vv_z)
              .addBands(max_vh_z)
              .addBands(max_ratio_z)
              .addBands(max_vv_db))

    return result.updateMask(analysis_mask)


print(" Anomaly scoring defined")


# 
# 7–8. NOT USING ANYMORE!!!!
# 
print(" Thresholding/vectorization SKIPPED   exporting raw anomalies")


# 
# 9. PER-SEASON PROCESSING + CROSS-SEASON
# 

all_combined_z = []  # accumulate for cross-season max

for (label, s_start, s_end, w_start, w_end) in PARAMS['seasons']:
    print(f"\n{'='*60}")
    print(f"  SEASON {label}")
    print(f"{'='*60}")

    #  Baseline 
    baseline = build_baseline(s_start, s_end, label)

    #  Anomaly 
    anomaly = compute_anomaly(w_start, w_end, baseline, label)

    # Extract combined_z for cross-season stacking
    season_cz = anomaly.select('combined_z')
    all_combined_z.append(season_cz)

    #  EXPORTS 

    # (a) Full anomaly stack (combined_z + VV_z + VH_z + ratio_z + VV_db_max)
    task_anom = ee.batch.Export.image.toDrive(
        image=anomaly.toFloat().clip(aoi),
        description=f'anomaly_{label}_v3',
        folder=PARAMS['export_folder'],
        region=aoi,
        scale=PARAMS['export_scale_m'],
        crs=PARAMS['export_crs'],
        maxPixels=1e10,
        fileFormat='GeoTIFF',
        formatOptions={'cloudOptimized': True},
    )
    task_anom.start()
    export_tasks.append(f'anomaly_{label}_v3.tif')

    # (b) Baseline median (VV + VH + ratio)
    task_base = ee.batch.Export.image.toDrive(
        image=baseline['median'].toFloat().clip(aoi),
        description=f'baseline_{label}_v3',
        folder=PARAMS['export_folder'],
        region=aoi,
        scale=PARAMS['export_scale_m'],
        crs=PARAMS['export_crs'],
        maxPixels=1e10,
        fileFormat='GeoTIFF',
        formatOptions={'cloudOptimized': True},
    )
    task_base.start()
    export_tasks.append(f'baseline_{label}_v3.tif')

    # (c) Baseline MADnoise floor)
    task_mad = ee.batch.Export.image.toDrive(
        image=baseline['mad'].toFloat().clip(aoi),
        description=f'mad_{label}_v3',
        folder=PARAMS['export_folder'],
        region=aoi,
        scale=PARAMS['export_scale_m'],
        crs=PARAMS['export_crs'],
        maxPixels=1e10,
        fileFormat='GeoTIFF',
        formatOptions={'cloudOptimized': True},
    )
    task_mad.start()
    export_tasks.append(f'mad_{label}_v3.tif')

    print(f"  --> {label}: 3 exports submitted")


#  CROSS-SEASON: max combined_z across all seasons 
print(f"\n{'='*60}")
print("  CROSS-SEASON")
print(f"{'='*60}")

# Stack and take the max this is a continuous "hotspot intensity" raster.
# Pixels with high values in multiple seasons are best candidates.
cross_max = ee.ImageCollection(all_combined_z).max().rename('max_combined_z')

#  compute mean across seasonshotspot "persistence" indicator
cross_mean = ee.ImageCollection(all_combined_z).mean().rename('mean_combined_z')

#  number of winters with a persistent detection: the direct "lit up in 2+ winters" layer
n_seasons = (ee.ImageCollection([cz.gte(PARAMS['z_threshold']) for cz in all_combined_z])
             .sum().rename('n_seasons'))

# Stack into one export
cross_stack = cross_max.addBands(cross_mean).addBands(n_seasons)

task_cross = ee.batch.Export.image.toDrive(
    image=cross_stack.toFloat().clip(aoi),
    description='cross_season_hotspot_v3',
    folder=PARAMS['export_folder'],
    region=aoi,
    scale=PARAMS['export_scale_m'],
    crs=PARAMS['export_crs'],
    maxPixels=1e10,
    fileFormat='GeoTIFF',
    formatOptions={'cloudOptimized': True},
)
task_cross.start()
export_tasks.append('cross_season_hotspot_v3.tif')

#  Export analysis mask and terrain for reference
# Reference LIA from the mean incidence angle of the first winter's scenes.
# Sanity check for the sensor_azimuth_deg fix: on this descending geometry LIA
# should be LOWER on east-facing slopes than on west-facing ones.
_, _, _, ref_start, ref_end = PARAMS['seasons'][0]
ref_lia = local_incidence_deg(load_s1(ref_start, ref_end).select('angle').mean())
lia_sample = ref_lia.reduceRegion(
    reducer=ee.Reducer.minMax(),
    geometry=aoi, scale=500, maxPixels=1e6, bestEffort=True
).getInfo()
print(f"  Reference LIA range: {lia_sample}")

terrain_stack = (
    dem.rename('elevation')
    .addBands(slope_deg)
    .addBands(aspect_deg)
    .addBands(ref_lia)
    .addBands(analysis_mask)
)

task_terrain = ee.batch.Export.image.toDrive(
    image=terrain_stack.toFloat().clip(aoi),
    description='terrain_reference_v3',
    folder=PARAMS['export_folder'],
    region=aoi,
    scale=PARAMS['export_scale_m'],
    crs=PARAMS['export_crs'],
    maxPixels=1e10,
    fileFormat='GeoTIFF',
    formatOptions={'cloudOptimized': True},
)
task_terrain.start()
export_tasks.append('terrain_reference_v3.tif')

print("  --> Cross-season + terrain exports submitted")


#
# 10. EXPORT sECTUION)
# 


# 
# 11. SUMMARY
# 
print(f"\n{'='*60}")
print("  EXPORT SUMMARY")
print(f"{'='*60}")
print(f"  Folder : Google Drive / {PARAMS['export_folder']}")
print(f"  CRS    : {PARAMS['export_crs']}")
print(f"  Scale  : {PARAMS['export_scale_m']} m")
print(f"  Tasks  : {len(export_tasks)}")
print()
for i, name in enumerate(export_tasks, 1):
    print(f"    {i:2d}. {name}")
print()
print("  Per-season files (×3):")
print("    anomaly_{season}_v3.tif   8-band: combined_z (persistence-gated), n_hits, peak_doy,")
print("                              combined_z_max, VV_z, VH_z, ratio_z, VV_db_max")
print("    baseline_{season}_v3.tif   3-band: VV, VH, ratio (summer median)")
print("    mad_{season}_v3.tif   3-band: VV, VH, ratio (summer MAD)")
print()
print("  Cross-season files:")
print("    cross_season_hotspot_v3.tif   3-band: max_combined_z, mean_combined_z, n_seasons")
print("    terrain_reference_v3.tif   5-band: elevation, slope, aspect, lia, analysis_mask")
print()
print("  Next (manual, ArcGIS Pro):")
print(f"    - combined_z >= {PARAMS['z_threshold']} are candidates (already persistence-gated")
print("      and masked for slope, water, forest and layover/shadow)")
print("    - VV_db_max > ~1.0 dB confirms physical backscatter increase")
print("    - n_seasons >= 2 is the cross-season persistence layer")
print()
print("  Monitor: ee.batch.Task.list()")
print(f"{'='*60}")
print(" Done.\n")


# 
# 12. COHERENCE-BASED DETECTION (FUTURE CHANGES)
# 
########
########  T
#########
# InSAR coherence measures phase correlation between two SAR acquisitions.
# Avalanche debris destroys scattering geometry  sharp coherence drop.
# This is especially powerful for dry continental snowpack where
# backscatter change is subtle but coherence loss is dramatic.
#
# GEE does not expose Sentinel-1 SLC data, so coherence requires
# offline processing:
#
# Workflow:
#   1. Download SLC pairs from ASF DAAC (same relative orbit, 6-12 day baseline)
#   2. Process with SNAP: Read --> Apply-Orbit-File  Back-Geocoding
#      --> Coherence (5×20 window) --> TOPSAR-Deburst  Terrain-Correction (3DEP)
#   3. Compute: coherence_change = summer_mean_coh − winter_coh
#   4. Fuse with backscatter z: combined = 0.5 * backscatter_z + 0.5 * coherence_z
#
# References:
#   Eckerstorfer et al. (2019) Remote Sensing 11(23):2863
#   Leinss et al. (2020) NHESS 20:1783-1803