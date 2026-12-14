// Χάρτης OpenLayers: εμφανίζει τα σημεία που μετατράπηκαν, με το ID ως ετικέτα.
(function () {
  var pts = window.MAP_POINTS || [];

  var osm = new ol.layer.Tile({ source: new ol.source.OSM() });
  var sat = new ol.layer.Tile({
    visible: false,
    source: new ol.source.XYZ({
      url: 'https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}',
      attributions: 'Tiles © Esri', maxZoom: 19
    })
  });

  var features = pts.map(function (p) {
    var f = new ol.Feature({ geometry: new ol.geom.Point(ol.proj.fromLonLat([p.lon, p.lat])) });
    f.set('pid', p.id);
    f.set('info', p.info || []);
    return f;
  });
  var source = new ol.source.Vector({ features: features });

  function style(feature) {
    return new ol.style.Style({
      image: new ol.style.Circle({
        radius: 6,
        fill: new ol.style.Fill({ color: '#d9480f' }),
        stroke: new ol.style.Stroke({ color: '#fff', width: 2 })
      }),
      text: new ol.style.Text({
        text: String(feature.get('pid')),
        font: '600 13px system-ui, sans-serif',
        offsetY: -15,
        fill: new ol.style.Fill({ color: '#1d2733' }),
        stroke: new ol.style.Stroke({ color: '#fff', width: 3 })
      })
    });
  }
  var points = new ol.layer.Vector({ source: source, style: style });

  // αναδυόμενο παράθυρο
  var popupEl = document.getElementById('popup');
  var popupClose = document.getElementById('popup-close');
  var popupContent = document.getElementById('popup-content');
  var popup = new ol.Overlay({ element: popupEl, autoPan: { animation: { duration: 200 } } });
  popupClose.onclick = function () { popup.setPosition(undefined); return false; };

  var map = new ol.Map({
    target: 'map',
    layers: [osm, sat, points],
    overlays: [popup],
    controls: ol.control.defaults.defaults().extend([new ol.control.ScaleLine()]),
    view: new ol.View({ center: ol.proj.fromLonLat([23.7, 38.4]), zoom: 6 })
  });

  window.coordsMap = map;

  if (features.length === 1) {
    map.getView().setCenter(features[0].getGeometry().getCoordinates());
    map.getView().setZoom(16);
  } else if (features.length > 1) {
    map.getView().fit(source.getExtent(), { padding: [60, 60, 60, 60], maxZoom: 17 });
  }

  // Δεκαδικές μοίρες -> ΜΛΔ, π.χ. 37 54 25.3944
  function toDMS(deg) {
    var sign = deg < 0 ? '-' : '';
    var t = Math.round(Math.abs(deg) * 3600 * 10000) / 10000;
    var d = Math.floor(t / 3600), m = Math.floor((t - d * 3600) / 60);
    var sec = t - d * 3600 - m * 60;
    return sign + d + ' ' + (m < 10 ? '0' : '') + m + ' ' + (sec < 10 ? '0' : '') + sec.toFixed(4);
  }

  function esc(s) {
    return String(s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; });
  }

  map.on('singleclick', function (evt) {
    var f = map.forEachFeatureAtPixel(evt.pixel, function (x) { return x; });
    if (f) {
      popupContent.innerHTML =
        '<b>' + esc(f.get('pid')) + '</b><br>' + f.get('info').map(esc).join('<br>');
      popup.setPosition(f.getGeometry().getCoordinates());
      return;
    }
    popup.setPosition(undefined);
    // Κλικ στον χάρτη: συμπληρώνει φ, λ στη φόρμα «Ένα σημείο» όταν η είσοδος είναι WGS84 φ,λ
    if (window.CLICK_FILL) {
      var crs = document.getElementById('crs_from'), mode = document.getElementById('mode');
      if (crs && mode && crs.value === 'WGS84' && mode.value === 'geo') {
        var ll = ol.proj.toLonLat(evt.coordinate);
        var box = document.querySelector('.fields[data-mode="geo"]');
        var af = document.getElementById('angfmt');
        var dms = af && af.value === 'dms';
        box.querySelector('input[name="a"]').value = dms ? toDMS(ll[1]) : ll[1].toFixed(8);
        box.querySelector('input[name="b"]').value = dms ? toDMS(ll[0]) : ll[0].toFixed(8);
      }
    }
  });

  map.on('pointermove', function (evt) {
    var ll = ol.proj.toLonLat(evt.coordinate);
    document.getElementById('mousepos').textContent =
      'WGS84 φ ' + ll[1].toFixed(6) + '°  λ ' + ll[0].toFixed(6) + '°';
    map.getTargetElement().style.cursor = map.hasFeatureAtPixel(evt.pixel) ? 'pointer' : '';
  });

  document.getElementById('basemap').onchange = function () {
    osm.setVisible(this.value === 'osm');
    sat.setVisible(this.value === 'sat');
  };
})();
