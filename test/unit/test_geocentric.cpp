// geographic <-> geocentric latitude conversion (shared by all solvers)
#include "shared/spherical.hpp"
#include "gravity/transform.hpp"
#include "check.hpp"

int main() {
    const double d2r = M_PI / 180.;

    // equator and sign symmetry
    CHECK(std::fabs(geographic_to_geocentric_lat(0.0)) < 1e-15, "lat 0");
    for (double lat = 5; lat < 85; lat += 5) {
        double a = geographic_to_geocentric_lat(lat * d2r);
        double b = geographic_to_geocentric_lat(-lat * d2r);
        CHECK(std::fabs(a + b) < 1e-14, "odd symmetry at %g", lat);
        // geocentric latitude is smaller in magnitude, by at most ~0.193 deg
        double diff = (lat * d2r - a) / d2r;
        CHECK(diff > 0 && diff < 0.2, "lat %g: geographic-geocentric = %g deg", lat, diff);
    }

    // known value: 45 deg geographic -> 44.8076 deg geocentric (1-e^2 = 0.993277)
    double l45 = geographic_to_geocentric_lat(45 * d2r) / d2r;
    CHECK(std::fabs(l45 - 44.8073) < 2e-3, "45 deg -> %f", l45);

    // monotonic over the whole range, including the near-pole branch
    double prev = -1e9;
    for (double lat = -90; lat <= 90; lat += 0.01) {
        double v = geographic_to_geocentric_lat(lat * d2r);
        CHECK(v > prev, "not monotonic at %g", lat);
        prev = v;
    }

    // round trip with the inverse used by gravity (away from the poles)
    for (double lat = -85; lat <= 85; lat += 0.5) {
        double back = geocen2geogralat(geographic_to_geocentric_lat(lat * d2r));
        CHECK(std::fabs(back / d2r - lat) < 1e-9, "round trip at %g: %g", lat, back / d2r);
    }

    // colatitude helper is consistent with the latitude one
    for (double lat = -80; lat <= 80; lat += 10) {
        float colat = (float)((90 - lat) * d2r);
        double c = geographic_to_geocentric_colat(colat);
        double ref = 0.5 * M_PI - geographic_to_geocentric_lat(0.5 * M_PI - colat);
        CHECK(std::fabs(c - ref) < 1e-6, "colat at %g", lat);
    }
    return test_result("test_geocentric");
}
