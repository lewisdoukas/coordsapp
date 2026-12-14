"""Λογική μετατροπής ενός/πολλών σημείων (ροή όπως στο dksurvey, onePointTransform.py),
με τον ακριβή πυρήνα του core.py.

Συστήματα: WGS84, ΕΓΣΑ87, ED50.
Μορφές εισόδου:
    geo  : φ, λ (δεκαδικές μοίρες), h
    utm  : ζώνη (π.χ. 34 ή 34N), E, N        (WGS84 / ED50)
    egsa : x, y, H (ΤΜ87)                     (ΕΓΣΑ87)
    xyz  : X, Y, Z γεωκεντρικές               (όλα)
    mgrs : π.χ. "34S GG 48953 99283"          (WGS84 / ED50)
Κάθε αποτέλεσμα δίνει επιπλέον το MGRS του σημείου σε WGS84 και σε ED50.
"""
import re

import core

CRSS = ['WGS84', 'ΕΓΣΑ87', 'ED50']
MODES = {
    'geo': 'φ, λ, h',
    'utm': 'Ζώνη, E, N (UTM)',
    'egsa': 'x, y, H (ΤΜ87)',
    'xyz': 'X, Y, Z (γεωκεντρικές)',
    'mgrs': 'MGRS',
}
ALLOWED = {
    'WGS84': ['geo', 'utm', 'xyz', 'mgrs'],
    'ED50': ['geo', 'utm', 'xyz', 'mgrs'],
    'ΕΓΣΑ87': ['geo', 'egsa', 'xyz'],
}
ELLIPSOID = {k: v[0] for k, v in core.DATUMS.items()}


def _num(value, name):
    if value is None or str(value).strip() == '':
        raise ValueError(f'Λείπει η τιμή «{name}».')
    try:
        return float(str(value).strip().replace(',', '.'))
    except ValueError:
        raise ValueError(f'Η τιμή «{name}» δεν είναι αριθμός: {value}')


def parse_angle(value, name, fmt='dd'):
    """Γωνία σε δεκαδικές μοίρες (fmt='dd') ή Μοίρες-Λεπτά-Δευτερόλεπτα (fmt='dms').
    ΜΛΔ: 37 54 25.394 · 37°54'25.394" · 37:54:25.394 · 37 54.4232 · με προαιρετικό -, N/S/E/W ή Β/Ν/Α/Δ."""
    if fmt != 'dms':
        return _num(value, name)
    t = str(value or '').strip().upper()
    if not t:
        raise ValueError(f'Λείπει η τιμή «{name}».')
    neg = t.startswith('-') or t[-1:] in ('S', 'W', 'Ν', 'Δ')
    t = t.lstrip('+-').rstrip('NSEWΒΝΑΔ ')
    t = re.sub("[°º˚:'′\"″]", ' ', t).replace(',', '.')
    parts = t.split()
    if not 1 <= len(parts) <= 3:
        raise ValueError(f'Η τιμή «{name}» δεν είναι σε μορφή ΜΛΔ (π.χ. 37 54 25.394).')
    try:
        nums = [float(p) for p in parts]
    except ValueError:
        raise ValueError(f'Η τιμή «{name}» δεν είναι σε μορφή ΜΛΔ (π.χ. 37 54 25.394).')
    nums += [0.0] * (3 - len(nums))
    d, m, sec = nums
    if m < 0 or m >= 60 or sec < 0 or sec >= 60 or d < 0 or (len(parts) > 1 and d != int(d)):
        raise ValueError(f'Μη έγκυρα λεπτά/δευτερόλεπτα στην τιμή «{name}».')
    deg = d + m / 60 + sec / 3600
    return -deg if neg else deg


def to_dms(deg, decimals=4):
    """Δεκαδικές μοίρες -> κείμενο ΜΛΔ, π.χ. 37°54'25.3944\"."""
    sign = '-' if deg < 0 else ''
    total = round(abs(deg) * 3600, decimals)
    d, rem = divmod(total, 3600)
    m, sec = divmod(rem, 60)
    return f"{sign}{int(d)}°{int(m):02d}'{sec:0{3 + decimals}.{decimals}f}\""


def parse_mgrs(text):
    t = re.sub(r'[\s,]+', ' ', str(text).strip().upper())
    m = re.fullmatch(r'(\d{1,2})\s?([C-X])\s?([A-Z]{2})\s?(\d+)\s?(\d+)?', t)
    if not m:
        raise ValueError('Μη έγκυρο MGRS. Παράδειγμα: 34S GG 48953 99284')
    zone, band, sq, e, n = m.groups()
    if n is None:  # ενιαίο κομμάτι ψηφίων, π.χ. 4895399284
        if len(e) % 2:
            raise ValueError('Μη έγκυρο MGRS: άνισος αριθμός ψηφίων E/N.')
        e, n = e[:len(e) // 2], e[len(e) // 2:]
    # συμπλήρωση σε μέτρα (5 ψηφία)
    e = float(e.ljust(5, '0')[:5]) if len(e) < 5 else float(e)
    n = float(n.ljust(5, '0')[:5]) if len(n) < 5 else float(n)
    return f'{int(zone):02d}{band}', sq, e, n


def _zone_number(zone):
    m = re.match(r'\s*(\d{1,2})', str(zone))
    if not m:
        raise ValueError('Μη έγκυρη ζώνη UTM (π.χ. 34 ή 34N).')
    return int(m.group(1))


def to_geographic(crs, mode, v):
    """Μετατρέπει την είσοδο σε (φ, λ, h) στο ίδιο σύστημα."""
    if mode not in ALLOWED[crs]:
        raise ValueError(f'Η μορφή «{MODES[mode]}» δεν υποστηρίζεται για {crs}.')
    ell = ELLIPSOID[crs]
    h = _num(v.get('c') or 0, 'H' if mode == 'egsa' else 'h')
    if mode == 'geo':
        fmt = v.get('angfmt', 'dd')
        lat, lon = parse_angle(v.get('a'), 'φ', fmt), parse_angle(v.get('b'), 'λ', fmt)
        if not (-90 <= lat <= 90 and -180 <= lon <= 180):
            raise ValueError('Τα φ, λ πρέπει να είναι σε δεκαδικές μοίρες.')
    elif mode == 'xyz':
        lat, lon, h = core.xyz_to_geo(_num(v.get('a'), 'X'), _num(v.get('b'), 'Y'), _num(v.get('c'), 'Z'), ell)
    elif mode == 'utm':
        zs = str(v.get('zone', ''))
        zone = _zone_number(zs)
        if not 1 <= zone <= 60:
            raise ValueError('Η ζώνη UTM πρέπει να είναι 1 έως 60.')
        north = not zs.strip().upper().endswith('S')
        lat, lon = core.utm_inverse(_num(v.get('a'), 'E'), _num(v.get('b'), 'N'), zone, north, ell)
    elif mode == 'mgrs':
        gzd, sq, e, n = parse_mgrs(v.get('mgrs', ''))
        lat, lon, *_ = core.from_mgrs(int(gzd[:2]), gzd[2], sq, e, n, ell)
    elif mode == 'egsa':
        lat, lon = core.tm87_inverse(_num(v.get('a'), 'x'), _num(v.get('b'), 'y'))
    return lat, lon, h


def describe(crs, lat, lon, h):
    """Όλες οι μορφές συντεταγμένων ενός σημείου στο σύστημα crs."""
    ell = ELLIPSOID[crs]
    X, Y, Z = core.geo_to_xyz(lat, lon, h, ell)
    r = {'crs': crs, 'lat': lat, 'lon': lon, 'h': h, 'X': X, 'Y': Y, 'Z': Z,
         'lat_dms': to_dms(lat), 'lon_dms': to_dms(lon)}
    if crs == 'ΕΓΣΑ87':
        r['x'], r['y'] = core.tm87_forward(lat, lon)
    else:
        zone, hemi, E, N = core.utm_forward(lat, lon, ell)
        r.update(zone=f'{zone}{hemi}', E=E, N=N)
        r['mgrs'] = _safe_mgrs(lat, lon, ell)
    return r


def _safe_mgrs(lat, lon, ell):
    try:
        return core.to_mgrs(lat, lon, ell)
    except ValueError:
        return ''


def transform_point(crs_from, crs_to, mode, values):
    if crs_from not in CRSS or crs_to not in CRSS:
        raise ValueError('Άγνωστο σύστημα συντεταγμένων.')
    lat, lon, h = to_geographic(crs_from, mode, values)
    source = describe(crs_from, lat, lon, h)
    target = describe(crs_to, *core.datum_shift(lat, lon, h, crs_from, crs_to))
    # MGRS σε WGS84 και ED50, ανεξάρτητα από τα επιλεγμένα συστήματα
    mgrs = {}
    for c in ('WGS84', 'ED50'):
        for side in (source, target):
            if side['crs'] == c:
                mgrs[c] = side['mgrs']
                break
        else:
            p = core.datum_shift(lat, lon, h, crs_from, c)
            mgrs[c] = _safe_mgrs(p[0], p[1], ELLIPSOID[c])
    # θέση σε WGS84 για την απεικόνιση στον χάρτη
    wlat, wlon, _ = core.datum_shift(lat, lon, h, crs_from, 'WGS84')
    return {'source': source, 'target': target, 'mgrs': mgrs, 'wgs84': [wlat, wlon]}


def transform_batch(crs_from, crs_to, mode, text, angfmt='dd'):
    """Γραμμές της μορφής: ID,τιμή1,τιμή2[,τιμή3]  (για MGRS: ID,MGRS[,h]).
    Διαχωριστικό: κόμμα, ερωτηματικό, tab ή κενό."""
    rows = []
    for i, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        dms = mode == 'geo' and angfmt == 'dms'
        parts = [p for p in re.split(r'[;\t,]+|\s{1,}', line) if p != ''] if not (mode == 'mgrs' or dms) \
            else [p.strip() for p in re.split(r'[;\t,]', line)]
        pid = parts[0]
        try:
            if mode == 'mgrs':
                vals = {'mgrs': parts[1], 'c': parts[2] if len(parts) > 2 else 0}
            elif mode == 'utm':
                vals = {'zone': parts[1], 'a': parts[2], 'b': parts[3],
                        'c': parts[4] if len(parts) > 4 else 0}
            else:
                vals = {'a': parts[1], 'b': parts[2], 'c': parts[3] if len(parts) > 3 else 0, 'angfmt': angfmt}
            res = transform_point(crs_from, crs_to, mode, vals)
            rows.append({'id': pid, 'ok': True, **res})
        except (ValueError, IndexError, ZeroDivisionError) as exc:
            msg = str(exc) if isinstance(exc, ValueError) else 'Ελλιπής γραμμή.'
            rows.append({'id': pid, 'ok': False, 'error': f'Γραμμή {i}: {msg}'})
    return rows
