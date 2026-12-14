"""Απλή εφαρμογή Flask για μετατροπή συντεταγμένων (WGS84 / ΕΓΣΑ87 / ED50),
βασισμένη στους υπολογισμούς του dksurvey."""
import csv
import io

from flask import Flask, Response, render_template, request

from transform import ALLOWED, CRSS, MODES, transform_batch, transform_point

try:  # προαιρετικό: μετατροπή βάσει κωδικών EPSG
    from pyproj import Transformer
    HAS_PYPROJ = True
except ImportError:  # pragma: no cover
    HAS_PYPROJ = False

app = Flask(__name__)

FIELDS = {
    'geo': [('a', 'φ (μοίρες)'), ('b', 'λ (μοίρες)'), ('c', 'h (m)')],
    'utm': [('zone', 'Ζώνη'), ('a', 'E (m)'), ('b', 'N (m)'), ('c', 'h (m)')],
    'egsa': [('a', 'x (m)'), ('b', 'y (m)'), ('c', 'H (m)')],
    'xyz': [('a', 'X (m)'), ('b', 'Y (m)'), ('c', 'Z (m)')],
    'mgrs': [('mgrs', 'MGRS'), ('c', 'h (m)')],
}
BATCH_HINT = {
    'geo': 'ID,φ,λ,h',
    'utm': 'ID,Ζώνη,E,N,h',
    'egsa': 'ID,x,y,H',
    'xyz': 'ID,X,Y,Z',
    'mgrs': 'ID,MGRS,h',
}


def _common(**extra):
    ctx = dict(crss=CRSS, modes=MODES, allowed=ALLOWED, fields=FIELDS,
               batch_hint=BATCH_HINT, has_pyproj=HAS_PYPROJ)
    ctx.update(extra)
    return ctx


@app.route('/', methods=['GET', 'POST'])
def index():
    form = request.form if request.method == 'POST' else {}
    crs_from = form.get('crs_from', 'WGS84')
    crs_to = form.get('crs_to', 'ΕΓΣΑ87')
    mode = form.get('mode', 'geo')
    result = error = None
    if request.method == 'POST':
        try:
            result = transform_point(crs_from, crs_to, mode, form)
        except (ValueError, ZeroDivisionError, KeyError) as exc:
            error = str(exc) if isinstance(exc, ValueError) else 'Μη έγκυρα δεδομένα.'
    points = []
    if result:
        points.append(_map_point(form.get('pid', '').strip() or 'Σημείο', result))
    return render_template('index.html', **_common(
        tab='point', form=form, crs_from=crs_from, crs_to=crs_to, mode=mode,
        result=result, error=error, points=points))


@app.route('/batch', methods=['GET', 'POST'])
def batch():
    form = request.form if request.method == 'POST' else {}
    crs_from = form.get('crs_from', 'WGS84')
    crs_to = form.get('crs_to', 'ΕΓΣΑ87')
    mode = form.get('mode', 'geo')
    text = form.get('points', '')
    upload = request.files.get('file')
    if upload and upload.filename:
        text = upload.read().decode('utf-8-sig', errors='replace')
    rows = error = None
    if request.method == 'POST':
        if mode not in ALLOWED.get(crs_from, []):
            error = f'Η μορφή «{MODES.get(mode, mode)}» δεν υποστηρίζεται για {crs_from}.'
        elif not text.strip():
            error = 'Δώστε σημεία ή ανεβάστε αρχείο.'
        else:
            rows = transform_batch(crs_from, crs_to, mode, text, form.get('angfmt', 'dd'))[:5000]
            if form.get('action') == 'csv':
                return _csv_response(rows, crs_to)
    points = [_map_point(r['id'], r) for r in rows or [] if r['ok']]
    return render_template('index.html', **_common(
        tab='batch', form=form, crs_from=crs_from, crs_to=crs_to, mode=mode,
        text=text, rows=rows, error=error, points=points))


def _csv_response(rows, crs_to):
    cols = ['lat', 'lon', 'lat_dms', 'lon_dms', 'h', 'X', 'Y', 'Z']
    cols += ['x', 'y'] if crs_to == 'ΕΓΣΑ87' else ['zone', 'E', 'N']
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(['ID'] + cols + ['MGRS_WGS84', 'MGRS_ED50', 'σφάλμα'])
    for r in rows:
        if r['ok']:
            t = r['target']
            w.writerow([r['id']] + [_fmt(k, t.get(k, '')) for k in cols]
                       + [r['mgrs']['WGS84'], r['mgrs']['ED50'], ''])
        else:
            w.writerow([r['id']] + [''] * (len(cols) + 2) + [r['error']])
    data = '﻿' + buf.getvalue()  # BOM για σωστά ελληνικά στο Excel
    return Response(data, mimetype='text/csv',
                    headers={'Content-Disposition': 'attachment; filename=metatropi.csv'})


@app.route('/epsg', methods=['GET', 'POST'])
def epsg():
    form = request.form if request.method == 'POST' else {}
    result = error = None
    points = []
    if request.method == 'POST':
        if not HAS_PYPROJ:
            error = 'Η βιβλιοθήκη pyproj δεν είναι εγκατεστημένη.'
        else:
            try:
                src = int(form.get('epsg_from', ''))
                dst = int(form.get('epsg_to', ''))
                a = float(form.get('a', '').replace(',', '.'))
                b = float(form.get('b', '').replace(',', '.'))
                c = float((form.get('c') or '0').replace(',', '.'))
                tr = Transformer.from_crs(src, dst)
                result = tr.transform(a, b, c)
                if any(v != v or abs(v) == float('inf') for v in result):
                    raise ValueError
                lat, lon = Transformer.from_crs(src, 4326).transform(a, b)
                if lat == lat and lon == lon:
                    points = [{'id': 'EPSG', 'lat': lat, 'lon': lon,
                               'info': [f'EPSG:{dst}: {result[0]:.4f}, {result[1]:.4f}, {result[2]:.3f}']}]
            except Exception:
                error = 'Μη έγκυροι κωδικοί EPSG ή συντεταγμένες.'
    return render_template('index.html', **_common(tab='epsg', form=form, result=result, error=error, points=points))


def _map_point(pid, res):
    """Στοιχεία ενός σημείου για τον χάρτη (θέση σε WGS84 + κείμενο αναδυόμενου παραθύρου)."""
    t = res['target']
    lines = [f"{t['crs']}: φ {t['lat']:.8f}°  λ {t['lon']:.8f}°  h {t['h']:.3f}",
             f"ΜΛΔ: φ {t['lat_dms']}  λ {t['lon_dms']}"]
    if 'x' in t:
        lines.append(f"ΤΜ87: x {t['x']:.3f}  y {t['y']:.3f}")
    if 'E' in t:
        lines.append(f"UTM {t['zone']}: E {t['E']:.3f}  N {t['N']:.3f}")
    lines.append(f"MGRS WGS84: {res['mgrs']['WGS84']}")
    lines.append(f"MGRS ED50: {res['mgrs']['ED50']}")
    return {'id': str(pid), 'lat': res['wgs84'][0], 'lon': res['wgs84'][1], 'info': lines}


def _fmt(key, value):
    if isinstance(value, float):
        return f'{value:.8f}' if key in ('lat', 'lon') else f'{value:.3f}'
    return value


app.jinja_env.filters['fmt'] = lambda v, k='': _fmt(k, v)


if __name__ == '__main__':
    app.run(debug=True)
