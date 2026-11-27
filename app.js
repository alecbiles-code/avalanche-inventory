// SAR avalanche inventory web map: MapLibre GL + PMTiles, static, no build step.
// Two vector layers from Tippecanoe: per-winter candidates (all_seasons.pmtiles, layer "avalanches")
// and cross-season persistence polygons (cross_season_hotspot.pmtiles, layer "hotspots").

const STUDY_BBOX = [-106.43, 39.41, -105.34, 39.95]; // PARAMS['bbox'] in scripts/gee_processing.py
const SEASONS = ['2021-2022', '2022-2023', '2023-2024'];
const HIGH = 'higher confidence';
const TERRAIN = {source: 'dem', exaggeration: 1.4};
const MOBILE = matchMedia('(max-width: 640px)');
const REDUCE_MOTION = matchMedia('(prefers-reduced-motion: reduce)').matches;
const SHARED_VIEW = location.hash.length > 1; // read before the map starts writing its own hash

// Hue encodes the layer, fill strength encodes the confidence class. Keep in sync with styles.css.
const LAYERS = {
  hotspot: {source: 'hotspots', url: 'pmtiles://cross_season_hotspot.pmtiles', sourceLayer: 'hotspots',
    color: '#22d3ee', toggle: 'layer-hotspot', label: 'Cross-season persistence'},
  seasonal: {source: 'avalanches', url: 'pmtiles://all_seasons.pmtiles', sourceLayer: 'avalanches',
    color: '#f43f5e', toggle: 'layer-seasonal', label: 'Per-winter candidate'},
};

const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const checked = sel => [...document.querySelectorAll(sel)].filter(i => i.checked).map(i => i.value);
const shortSeason = s => (s && /^\d{4}-\d{4}$/.test(s) ? `${s.slice(0, 4)}-${s.slice(7)}` : s || '-');
const isHigh = f => f.properties.confidence === HIGH;

const protocol = new pmtiles.Protocol();
maplibregl.addProtocol('pmtiles', protocol.tile);

const map = new maplibregl.Map({
  container: 'map',
  hash: true, // shareable view in the URL
  bounds: STUDY_BBOX,
  fitBoundsOptions: {padding: 40},
  maxPitch: 75,
  attributionControl: {compact: true},
  style: {
    version: 8,
    sources: {
      imagery: {type: 'raster', tileSize: 256, maxzoom: 19,
        tiles: ['https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}'],
        attribution: 'Imagery &copy; Esri, Maxar, Earthstar Geographics'},
      labels: {type: 'raster', tileSize: 256, maxzoom: 19,
        tiles: ['https://server.arcgisonline.com/ArcGIS/rest/services/Reference/World_Boundaries_and_Places/MapServer/tile/{z}/{y}/{x}'],
        attribution: 'Labels &copy; Esri'},
      dem: {type: 'raster-dem', tileSize: 256, maxzoom: 15, encoding: 'terrarium',
        tiles: ['https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png'],
        attribution: 'Terrain: AWS Terrain Tiles'},
    },
    layers: [
      {id: 'imagery', type: 'raster', source: 'imagery',
        paint: {'raster-brightness-max': 0.6, 'raster-contrast': 0.1, 'raster-saturation': -0.35}},
      {id: 'labels', type: 'raster', source: 'labels', paint: {'raster-opacity': 0.9}},
    ],
  },
});

map.addControl(new maplibregl.NavigationControl({visualizePitch: true}), 'top-right');
map.addControl(new maplibregl.GeolocateControl({positionOptions: {enableHighAccuracy: true}}), 'top-right');
map.addControl(new maplibregl.ScaleControl({unit: 'metric'}), 'bottom-right');

/** Study-area outline, so empty map edges read as "not analysed" rather than "no avalanches". */
function addStudyArea() {
  const [w, s, e, n] = STUDY_BBOX;
  map.addSource('study-area', {type: 'geojson', data: {type: 'Feature', properties: {},
    geometry: {type: 'LineString', coordinates: [[w, s], [e, s], [e, n], [w, n], [w, s]]}}});
  map.addLayer({id: 'study-area', type: 'line', source: 'study-area',
    paint: {'line-color': '#e2e8f0', 'line-width': 1.2, 'line-opacity': 0.55, 'line-dasharray': [3, 3]}}, 'labels');
}

/** Fill plus outline for one data layer, inserted below the place labels. */
function addDataLayer(key) {
  const L = LAYERS[key];
  const visibility = $(L.toggle).checked ? 'visible' : 'none';
  map.addSource(L.source, {type: 'vector', url: L.url});
  map.addLayer({id: `${key}-fill`, type: 'fill', source: L.source, 'source-layer': L.sourceLayer, layout: {visibility},
    paint: {'fill-color': L.color, 'fill-opacity': ['case', ['==', ['get', 'confidence'], HIGH], 0.72, 0.2]}}, 'labels');
  map.addLayer({id: `${key}-line`, type: 'line', source: L.source, 'source-layer': L.sourceLayer, layout: {visibility},
    paint: {'line-color': L.color, 'line-width': ['interpolate', ['linear'], ['zoom'], 9, 0.3, 14, 1.2],
      'line-opacity': ['case', ['==', ['get', 'confidence'], HIGH], 0.9, 0.55]}}, 'labels');
}

const fillIds = () => Object.keys(LAYERS).filter(k => $(LAYERS[k].toggle).checked).map(k => `${k}-fill`);

function applyFilters() {
  const conf = ['in', ['get', 'confidence'], ['literal', checked('#conf-filter input')]];
  const seasons = ['in', ['get', 'season'], ['literal', checked('#season-filter input')]];
  for (const key of Object.keys(LAYERS)) {
    const filter = key === 'seasonal' ? ['all', conf, seasons] : conf;
    for (const id of [`${key}-fill`, `${key}-line`]) map.setFilter(id, filter);
  }
}

function setLayerVisible(key, on) {
  for (const id of [`${key}-fill`, `${key}-line`]) map.setLayoutProperty(id, 'visibility', on ? 'visible' : 'none');
  if (key === 'seasonal') $('season-filter').disabled = !on;
}

/** Viewport counts from rendered tiles. Polygons split across tiles are de-duplicated by event_id. */
function updateStats() {
  const ids = fillIds();
  const seen = new Map();
  if (ids.length) for (const f of map.queryRenderedFeatures({layers: ids})) seen.set(f.properties.event_id, f);
  const feats = [...seen.values()];
  const high = feats.filter(isHigh).length;
  const km2 = feats.reduce((s, f) => s + (f.properties.Area_m2 || 0), 0) / 1e6;
  $('stat-count').textContent = feats.length.toLocaleString();
  $('stat-area').textContent = km2.toLocaleString(undefined, {maximumFractionDigits: km2 < 10 ? 2 : 1});
  $('stat-high').textContent = feats.length ? `${Math.round((100 * high) / feats.length)}%` : '-';
}

function popupHtml(f) {
  const p = f.properties;
  const key = f.layer.id.replace('-fill', '');
  const kind = key === 'seasonal' ? `${LAYERS.seasonal.label}, winter ${shortSeason(p.season)}` : LAYERS.hotspot.label;
  const ha = Number.isFinite(p.Area_m2) ? (p.Area_m2 / 1e4).toFixed(2) : '-';
  const ll = Number.isFinite(p.centroid_lat) ? `${p.centroid_lat.toFixed(4)}, ${p.centroid_lon.toFixed(4)}` : '-';
  const high = isHigh(f);
  return `<div class="pop">
    <p class="pop-kind" style="--c:${LAYERS[key].color}">${esc(kind)}</p>
    <p class="pop-id">${esc(p.event_id || 'Candidate')}</p>
    <dl>
      <dt>Confidence</dt><dd><span class="badge ${high ? 'high' : 'low'}">${high ? 'Higher' : 'Lower'}</span></dd>
      <dt>Area</dt><dd>${ha} ha</dd>
      <dt>Centroid</dt><dd>${ll}</dd>
    </dl>
    <p class="pop-note">Unvalidated SAR change candidate, not a confirmed avalanche.</p>
  </div>`;
}

const popup = new maplibregl.Popup({maxWidth: '280px', focusAfterOpen: false});

map.on('click', e => {
  const ids = fillIds();
  if (!ids.length) return;
  const pad = MOBILE.matches ? 8 : 3; // fat-finger tolerance on touch screens
  const box = [[e.point.x - pad, e.point.y - pad], [e.point.x + pad, e.point.y + pad]];
  const hits = map.queryRenderedFeatures(box, {layers: ids});
  // Persistence polygons win over per-winter ones when both are under the tap.
  const f = hits.find(h => h.layer.id === 'hotspot-fill') || hits[0];
  if (!f) return popup.remove();
  popup.setLngLat(e.lngLat).setHTML(popupHtml(f)).addTo(map);
  if (MOBILE.matches) map.panTo(e.lngLat); // narrow screens: centre the tap so the popup fits
});

map.on('mousemove', e => {
  const ids = fillIds();
  const over = ids.length && map.queryRenderedFeatures(e.point, {layers: ids}).length;
  map.getCanvas().style.cursor = over ? 'pointer' : '';
});

function set3D(on) {
  map.setTerrain(on ? TERRAIN : null);
  const pitch = on ? (MOBILE.matches ? 45 : 55) : 0;
  const camera = {pitch, bearing: on ? map.getBearing() || -15 : 0};
  REDUCE_MOTION ? map.jumpTo(camera) : map.easeTo({...camera, duration: 1200});
}

function resetView() {
  popup.remove();
  map.fitBounds(STUDY_BBOX, {padding: viewPadding(), pitch: $('view-3d').checked ? map.getPitch() : 0,
    duration: REDUCE_MOTION ? 0 : 1000});
}

/** Keep the study area clear of the mobile bottom sheet. */
function viewPadding() {
  const sheet = MOBILE.matches ? $('panel').offsetHeight : 0;
  return {top: 40, left: 40, right: 40, bottom: 40 + sheet};
}

function wireUi() {
  for (const key of Object.keys(LAYERS)) {
    $(LAYERS[key].toggle).addEventListener('change', e => setLayerVisible(key, e.target.checked));
  }
  for (const input of document.querySelectorAll('#conf-filter input, #season-filter input')) {
    input.addEventListener('change', applyFilters);
  }
  $('view-3d').addEventListener('change', e => set3D(e.target.checked));
  $('reset-view').addEventListener('click', resetView);

  const panel = $('panel');
  const toggle = $('panel-toggle');
  const setOpen = open => { panel.classList.toggle('collapsed', !open); toggle.setAttribute('aria-expanded', String(open)); };
  toggle.addEventListener('click', () => setOpen(panel.classList.contains('collapsed')));
  setOpen(!MOBILE.matches); // the map comes first on a phone

  // Lift MapLibre's bottom controls above the sheet on phones.
  new ResizeObserver(() => {
    document.documentElement.style.setProperty('--sheet-h', MOBILE.matches ? `${panel.offsetHeight}px` : '0px');
  }).observe(panel);

  const about = $('about');
  $('open-about').addEventListener('click', () => about.showModal());
  about.addEventListener('click', e => { if (e.target === about) about.close(); }); // backdrop click
}

function showToast(msg) {
  const t = $('toast');
  t.textContent = msg;
  t.hidden = false;
}

map.on('error', e => {
  if (e.sourceId === 'hotspots' || e.sourceId === 'avalanches') showToast('Some detection tiles failed to load. Reload to retry.');
  console.error(e.error || e);
});

wireUi();

map.on('load', () => {
  // MapLibre opens compact attribution at start; on a phone it covers the map, so start it closed.
  if (MOBILE.matches) document.querySelector('.maplibregl-ctrl-attrib')?.classList.remove('maplibregl-compact-show');
  addStudyArea();
  addDataLayer('seasonal'); // added first so persistence polygons draw on top
  addDataLayer('hotspot');
  applyFilters();
  setLayerVisible('seasonal', $(LAYERS.seasonal.toggle).checked);
  if (SHARED_VIEW) map.setTerrain(TERRAIN); // a shared link keeps its own camera
  else {
    map.fitBounds(STUDY_BBOX, {padding: viewPadding(), animate: false});
    set3D(true);
  }
  map.on('idle', updateStats);
});
