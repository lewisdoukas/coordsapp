"""Ακριβής πυρήνας γεωδαιτικών υπολογισμών (χωρίς εξωτερικές βιβλιοθήκες).

- Ελλειψοειδή: WGS84, GRS80 (ΕΓΣΑ87), International 1924 (ED50).
- Γεωδαιτικές ↔ γεωκεντρικές: κλειστός τύπος / επαναληπτική λύση (ακρίβεια < 0.1 mm).
- Εγκάρσια Μερκατορική (UTM, ΤΜ87): σειρές Krüger 6ης τάξης (Karney 2011),
  ακρίβεια < 1 mm έως και 3.900 km από τον κεντρικό μεσημβρινό.
- Μετασχηματισμοί datum: οι προεπιλεγμένες μετατροπές του EPSG, ίδιες με αυτές του pyproj/PROJ:
    ΕΓΣΑ87 → WGS84: EPSG:1272  (dX,dY,dZ) = (-199.87, 74.79, 246.62) m
    ED50   → WGS84: EPSG:1133  (dX,dY,dZ) = (-87, -98, -121) m
- MGRS: κατά το πρότυπο (τα ψηφία αποκόπτονται, δεν στρογγυλεύονται).
"""
import math

ELLIPSOIDS = {
    'WGS84': (6378137.0, 1 / 298.257223563),
    'GRS80': (6378137.0, 1 / 298.257222101),
    'INTL1924': (6378388.0, 1 / 297.0),
}

# Σύστημα -> (ελλειψοειδές, μετάθεση προς WGS84)
DATUMS = {
    'WGS84': ('WGS84', (0.0, 0.0, 0.0)),
    'ΕΓΣΑ87': ('GRS80', (-199.87, 74.79, 246.62)),
    'ED50': ('INTL1924', (-87.0, -98.0, -121.0)),
}


# ---------------------------------------------------------------- γεωκεντρικές
def geo_to_xyz(lat, lon, h, ell):
    a, f = ELLIPSOIDS[ell]
    e2 = f * (2 - f)
    p, l = math.radians(lat), math.radians(lon)
    n = a / math.sqrt(1 - e2 * math.sin(p) ** 2)
    return ((n + h) * math.cos(p) * math.cos(l),
            (n + h) * math.cos(p) * math.sin(l),
            (n * (1 - e2) + h) * math.sin(p))


def xyz_to_geo(x, y, z, ell):
    a, f = ELLIPSOIDS[ell]
    e2 = f * (2 - f)
    p = math.hypot(x, y)
    lon = math.atan2(y, x)
    lat = math.atan2(z, p * (1 - e2))
    for _ in range(10):
        n = a / math.sqrt(1 - e2 * math.sin(lat) ** 2)
        h = p / math.cos(lat) - n
        new = math.atan2(z, p * (1 - e2 * n / (n + h)))
        if abs(new - lat) < 1e-14:
            lat = new
            break
        lat = new
    n = a / math.sqrt(1 - e2 * math.sin(lat) ** 2)
    if abs(lat) < math.radians(80):
        h = p / math.cos(lat) - n
    else:
        h = z / math.sin(lat) - n * (1 - e2)
    return math.degrees(lat), math.degrees(lon), h


def datum_shift(lat, lon, h, crs_from, crs_to):
    """φ,λ,h από ένα σύστημα σε άλλο, μέσω WGS84 (μετάθεση 3 παραμέτρων EPSG)."""
    if crs_from == crs_to:
        return lat, lon, h
    ell1, d1 = DATUMS[crs_from]
    ell2, d2 = DATUMS[crs_to]
    x, y, z = geo_to_xyz(lat, lon, h, ell1)
    x, y, z = x + d1[0] - d2[0], y + d1[1] - d2[1], z + d1[2] - d2[2]
    return xyz_to_geo(x, y, z, ell2)


# ------------------------------------------------------ Εγκάρσια Μερκατορική
def _tm_consts(ell):
    a, f = ELLIPSOIDS[ell]
    n = f / (2 - f)
    n2, n3, n4, n5, n6 = n**2, n**3, n**4, n**5, n**6
    A = a / (1 + n) * (1 + n2 / 4 + n4 / 64 + n6 / 256)
    alpha = (
        n / 2 - 2 * n2 / 3 + 5 * n3 / 16 + 41 * n4 / 180 - 127 * n5 / 288 + 7891 * n6 / 37800,
        13 * n2 / 48 - 3 * n3 / 5 + 557 * n4 / 1440 + 281 * n5 / 630 - 1983433 * n6 / 1935360,
        61 * n3 / 240 - 103 * n4 / 140 + 15061 * n5 / 26880 + 167603 * n6 / 181440,
        49561 * n4 / 161280 - 179 * n5 / 168 + 6601661 * n6 / 7257600,
        34729 * n5 / 80640 - 3418889 * n6 / 1995840,
        212378941 * n6 / 319334400,
    )
    beta = (
        n / 2 - 2 * n2 / 3 + 37 * n3 / 96 - n4 / 360 - 81 * n5 / 512 + 96199 * n6 / 604800,
        n2 / 48 + n3 / 15 - 437 * n4 / 1440 + 46 * n5 / 105 - 1118711 * n6 / 3870720,
        17 * n3 / 480 - 37 * n4 / 840 - 209 * n5 / 4480 + 5569 * n6 / 90720,
        4397 * n4 / 161280 - 11 * n5 / 504 - 830251 * n6 / 7257600,
        4583 * n5 / 161280 - 108847 * n6 / 3991680,
        20648693 * n6 / 638668800,
    )
    return math.sqrt(f * (2 - f)), A, alpha, beta


def tm_forward(lat, lon, lon0, k0, fe, fn, ell):
    e, A, alpha, _ = _tm_consts(ell)
    p, l = math.radians(lat), math.radians(lon - lon0)
    t = math.sinh(math.atanh(math.sin(p)) - e * math.atanh(e * math.sin(p)))
    xi_ = math.atan2(t, math.cos(l))
    eta_ = math.atanh(math.sin(l) / math.sqrt(1 + t * t))
    xi, eta = xi_, eta_
    for j, al in enumerate(alpha, 1):
        xi += al * math.sin(2 * j * xi_) * math.cosh(2 * j * eta_)
        eta += al * math.cos(2 * j * xi_) * math.sinh(2 * j * eta_)
    return fe + k0 * A * eta, fn + k0 * A * xi


def tm_inverse(E, N, lon0, k0, fe, fn, ell):
    e, A, _, beta = _tm_consts(ell)
    xi = (N - fn) / (k0 * A)
    eta = (E - fe) / (k0 * A)
    xi_, eta_ = xi, eta
    for j, b in enumerate(beta, 1):
        xi_ -= b * math.sin(2 * j * xi) * math.cosh(2 * j * eta)
        eta_ -= b * math.cos(2 * j * xi) * math.sinh(2 * j * eta)
    tau_ = math.sin(xi_) / math.sqrt(math.sinh(eta_) ** 2 + math.cos(xi_) ** 2)
    tau = tau_
    for _ in range(10):  # Newton για τ = tan φ
        sigma = math.sinh(e * math.atanh(e * tau / math.sqrt(1 + tau * tau)))
        ti = tau * math.sqrt(1 + sigma * sigma) - sigma * math.sqrt(1 + tau * tau)
        dt = (tau_ - ti) / math.sqrt(1 + ti * ti) * (1 + (1 - e * e) * tau * tau) / \
            ((1 - e * e) * math.sqrt(1 + tau * tau))
        tau += dt
        if abs(dt) < 1e-14:
            break
    lat = math.degrees(math.atan(tau))
    lon = lon0 + math.degrees(math.atan2(math.sinh(eta_), math.cos(xi_)))
    return lat, lon


# ΤΜ87 (ΕΓΣΑ87 / EPSG:2100)
def tm87_forward(lat, lon):
    return tm_forward(lat, lon, 24.0, 0.9996, 500000.0, 0.0, 'GRS80')


def tm87_inverse(x, y):
    return tm_inverse(x, y, 24.0, 0.9996, 500000.0, 0.0, 'GRS80')


# UTM
def utm_zone(lat, lon):
    z = int((lon + 180) // 6) + 1
    if 56 <= lat < 64 and 3 <= lon < 12:
        z = 32
    if 72 <= lat < 84 and lon >= 0:
        z = {0: 31, 1: 31, 2: 33, 3: 33, 4: 35, 5: 35, 6: 37}.get(int(lon // 9), z) if lon < 42 else z
    return min(max(z, 1), 60)


def utm_forward(lat, lon, ell, zone=None):
    zone = zone or utm_zone(lat, lon)
    E, N = tm_forward(lat, lon, zone * 6 - 183, 0.9996, 500000.0, 0.0, ell)
    if lat < 0:
        N += 10000000.0
    return zone, ('N' if lat >= 0 else 'S'), E, N


def utm_inverse(E, N, zone, north, ell):
    return tm_inverse(E, N if north else N - 10000000.0, zone * 6 - 183, 0.9996, 500000.0, 0.0, ell)


# ---------------------------------------------------------------------- MGRS
BANDS = 'CDEFGHJKLMNPQRSTUVWX'
COLS = ('ABCDEFGH', 'JKLMNPQR', 'STUVWXYZ')
ROWS = 'ABCDEFGHJKLMNPQRSTUV'


def to_mgrs(lat, lon, ell, digits=5):
    if not -80 <= lat < 84:
        raise ValueError('Το MGRS ορίζεται για πλάτη -80° έως 84° (εκτός πόλων).')
    zone, _, E, N = utm_forward(lat, lon, ell)
    band = BANDS[min(int((lat + 80) // 8), 19)]
    col = COLS[(zone - 1) % 3][int(E // 100000) - 1]
    row = ROWS[(int(N // 100000) + (5 if zone % 2 == 0 else 0)) % 20]
    div = 10 ** (5 - digits)
    e = int(math.floor(E % 100000)) // div
    n = int(math.floor(N % 100000)) // div
    return f'{zone:02d}{band} {col}{row} {e:0{digits}d} {n:0{digits}d}'


def from_mgrs(zone, band, sq, e, n, ell):
    """Επιστρέφει (φ, λ, ζώνη, E, N). e, n σε μέτρα μέσα στο τετράγωνο 100 km."""
    band, sq = band.upper(), sq.upper()
    if band not in BANDS or len(sq) != 2:
        raise ValueError('Μη έγκυρο MGRS.')
    cols = COLS[(zone - 1) % 3]
    if sq[0] not in cols or sq[1] not in ROWS:
        raise ValueError('Μη έγκυρο τετράγωνο 100 km στο MGRS.')
    E = (cols.index(sq[0]) + 1) * 100000 + e
    r = (ROWS.index(sq[1]) - (5 if zone % 2 == 0 else 0)) % 20
    north = band >= 'N'
    bmin = -80 + 8 * BANDS.index(band)
    bmax = 84 if band == 'X' else bmin + 8
    for k in range(0, 6):
        N = r * 100000 + n + k * 2000000
        lat, lon = utm_inverse(E, N, zone, north, ell)
        if bmin - 0.5 <= lat < bmax + 0.5:
            return lat, lon, zone, E, N
    raise ValueError('Το MGRS δεν αντιστοιχεί σε έγκυρη θέση (έλεγχος ζώνης/γράμματος).')
