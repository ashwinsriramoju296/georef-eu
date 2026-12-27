import unittest

from eudeploy.utm import latlon_to_utm, utm_to_latlon, zone_for_longitude


class UtmTest(unittest.TestCase):
    def test_kuwait_zone(self):
        self.assertEqual(zone_for_longitude(47.9774), 38)

    def test_bahrain_zone(self):
        self.assertEqual(zone_for_longitude(50.5860), 39)

    def test_monaco_zone(self):
        self.assertEqual(zone_for_longitude(7.4246), 32)

    def test_central_meridian_easting(self):
        zone, hemi, easting, northing = latlon_to_utm(0.0, 51.0)
        self.assertEqual(zone, 39)
        self.assertEqual(hemi, "N")
        self.assertAlmostEqual(easting, 500000.0, places=3)
        self.assertAlmostEqual(northing, 0.0, places=3)

    def test_northern_roundtrip(self):
        for lat, lon in [(29.3759, 47.9774), (26.2285, 50.5860), (43.7384, 7.4246)]:
            z, h, e, n = latlon_to_utm(lat, lon)
            lat2, lon2 = utm_to_latlon(z, h, e, n)
            self.assertAlmostEqual(lat2, lat, places=6)
            self.assertAlmostEqual(lon2, lon, places=6)

    def test_southern_hemisphere_roundtrip(self):
        z, h, e, n = latlon_to_utm(-33.8688, 151.2093)
        self.assertEqual(h, "S")
        self.assertGreater(n, 0.0)
        self.assertLess(n, 10000000.0)
        lat2, lon2 = utm_to_latlon(z, h, e, n)
        self.assertAlmostEqual(lat2, -33.8688, places=6)
        self.assertAlmostEqual(lon2, 151.2093, places=6)


if __name__ == "__main__":
    unittest.main()
