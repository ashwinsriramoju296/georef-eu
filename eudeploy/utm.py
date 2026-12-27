"""WGS84 UTM helpers for georef-eu (MIT upstream: pyproj4/pyproj)."""

import math

A = 6378137.0
F = 1.0 / 298.257223563
K0 = 0.9996
E2 = F * (2.0 - F)
EP2 = E2 / (1.0 - E2)


def zone_for_longitude(lon):
    if lon < -180.0 or lon > 180.0:
        raise ValueError("longitude out of range")
    if lon == 180.0:
        return 60
    return int((lon + 180.0) // 6.0) + 1


def latlon_to_utm(lat, lon):
    """Return (zone, hemisphere, easting, northing) for WGS84 lat/lon in degrees."""
    if not (-80.0 <= lat <= 84.0):
        raise ValueError("latitude out of UTM range")
    zone = zone_for_longitude(lon)
    lon0 = math.radians((zone - 1) * 6 - 180 + 3)
    phi = math.radians(lat)
    lam = math.radians(lon)
    sinp = math.sin(phi)
    cosp = math.cos(phi)
    tanp = math.tan(phi)
    n = A / math.sqrt(1.0 - E2 * sinp * sinp)
    t = tanp * tanp
    c = EP2 * cosp * cosp
    aa = cosp * (lam - lon0)
    m = A * (
        (1.0 - E2 / 4.0 - 3.0 * E2 ** 2 / 64.0 - 5.0 * E2 ** 3 / 256.0) * phi
        - (3.0 * E2 / 8.0 + 3.0 * E2 ** 2 / 32.0 + 45.0 * E2 ** 3 / 1024.0) * math.sin(2.0 * phi)
        + (15.0 * E2 ** 2 / 256.0 + 45.0 * E2 ** 3 / 1024.0) * math.sin(4.0 * phi)
        - (35.0 * E2 ** 3 / 3072.0) * math.sin(6.0 * phi)
    )
    easting = K0 * n * (
        aa
        + (1.0 - t + c) * aa ** 3 / 6.0
        + (5.0 - 18.0 * t + t * t + 72.0 * c - 58.0 * EP2) * aa ** 5 / 120.0
    ) + 500000.0
    northing = K0 * (
        m
        + n * tanp * (
            aa * aa / 2.0
            + (5.0 - t + 9.0 * c + 4.0 * c * c) * aa ** 4 / 24.0
            + (61.0 - 58.0 * t + t * t + 600.0 * c - 330.0 * EP2) * aa ** 6 / 720.0
        )
    )
    if lat < 0.0:
        northing += 10000000.0
    return zone, ("N" if lat >= 0.0 else "S"), easting, northing


def utm_to_latlon(zone, hemisphere, easting, northing):
    """Return (lat, lon) in degrees from UTM coordinates."""
    if not 1 <= zone <= 60:
        raise ValueError("zone must be 1..60")
    if hemisphere not in ("N", "S"):
        raise ValueError("hemisphere must be N or S")
    x = easting - 500000.0
    y = northing - (10000000.0 if hemisphere == "S" else 0.0)
    lon0 = math.radians((zone - 1) * 6 - 180 + 3)
    m = y / K0
    mu = m / (A * (1.0 - E2 / 4.0 - 3.0 * E2 ** 2 / 64.0 - 5.0 * E2 ** 3 / 256.0))
    e1 = (1.0 - math.sqrt(1.0 - E2)) / (1.0 + math.sqrt(1.0 - E2))
    phi1 = (
        mu
        + (3.0 * e1 / 2.0 - 27.0 * e1 ** 3 / 32.0) * math.sin(2.0 * mu)
        + (21.0 * e1 ** 2 / 16.0 - 55.0 * e1 ** 4 / 32.0) * math.sin(4.0 * mu)
        + (151.0 * e1 ** 3 / 96.0) * math.sin(6.0 * mu)
        + (1097.0 * e1 ** 4 / 512.0) * math.sin(8.0 * mu)
    )
    sinp = math.sin(phi1)
    cosp = math.cos(phi1)
    tanp = math.tan(phi1)
    c1 = EP2 * cosp * cosp
    t1 = tanp * tanp
    n1 = A / math.sqrt(1.0 - E2 * sinp * sinp)
    r1 = A * (1.0 - E2) / (1.0 - E2 * sinp * sinp) ** 1.5
    d = x / (n1 * K0)
    lat = phi1 - (n1 * tanp / r1) * (
        d * d / 2.0
        - (5.0 + 3.0 * t1 + 10.0 * c1 - 4.0 * c1 * c1 - 9.0 * EP2) * d ** 4 / 24.0
        + (61.0 + 90.0 * t1 + 298.0 * c1 + 45.0 * t1 * t1 - 252.0 * EP2 - 3.0 * c1 * c1) * d ** 6 / 720.0
    )
    lon = lon0 + (
        d
        - (1.0 + 2.0 * t1 + c1) * d ** 3 / 6.0
        + (5.0 - 2.0 * c1 + 28.0 * t1 - 3.0 * c1 * c1 + 8.0 * EP2 + 24.0 * t1 * t1) * d ** 5 / 120.0
    ) / cosp
    return math.degrees(lat), math.degrees(lon)
