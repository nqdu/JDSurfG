// unit tests for src/shared smoothing and topography interpolation
//  1. smooth_pde_irregular keeps a constant field constant (grid units and km)
//  2. a spike stays finite, positive, is spread out, and its mass is
//     approximately conserved
//  3. interpolate_topo is exact for a bilinear topography
#include <cstdlib>
#include <cstring>
#include <string>
#include <unistd.h>
#include <vector>
#include "numerical.hpp"
#include "shared/IOFunc.hpp"
#include "shared/smoothing.hpp"
#include "check.hpp"

// irregular depth, shape (nx+2,ny+2,nz+1), column-major; layer thickness
// grows with depth and the surface has some topography
static std::vector<float> make_depth(int nx, int ny, int nz) {
    std::vector<float> dep((nx + 2) * (ny + 2) * (nz + 1));
    for (int k = 0; k <= nz; k++)
    for (int j = 0; j < ny + 2; j++)
    for (int i = 0; i < nx + 2; i++) {
        float top = -0.5f * std::sin(0.4f * i) * std::cos(0.3f * j);
        dep[i + (nx + 2) * (j + (ny + 2) * k)] = top + 2.0f * k + 0.1f * k * k;
    }
    return dep;
}

static void test_constant(bool in_km) {
    int nx = 14, ny = 12, nz = 10;
    std::vector<float> dep = make_depth(nx, ny, nz);
    std::vector<float> g(nx * ny * nz, 3.5f);
    float sh = in_km ? 60.0f : 2.0f, sv = in_km ? 3.0f : 1.0f;
    smooth_pde_irregular(g.data(), nx, ny, nz, dep.data(), 35.0f, 100.0f,
                         0.25f, 0.25f, sh, sv, in_km);
    double maxerr = 0;
    for (float v : g) maxerr = std::fmax(maxerr, std::fabs(v - 3.5));
    printf("constant field (%s): max deviation %.2e\n", in_km ? "km" : "grid", maxerr);
    CHECK(maxerr < 1e-4, "constant field (%s) changed by %g", in_km ? "km" : "grid", maxerr);
}

static void test_spike(bool in_km) {
    int nx = 21, ny = 21, nz = 15;
    std::vector<float> dep((nx + 2) * (ny + 2) * (nz + 1));
    for (int k = 0; k <= nz; k++)
        for (int ij = 0; ij < (nx + 2) * (ny + 2); ij++)
            dep[ij + (nx + 2) * (ny + 2) * k] = 2.0f * k;
    std::vector<float> g(nx * ny * nz, 0.0f);
    int ic = nx / 2, jc = ny / 2, kc = nz / 2;
    g[ic + nx * (jc + ny * kc)] = 1.0f;

    float sh = in_km ? 50.0f : 1.5f, sv = in_km ? 3.0f : 1.0f;
    smooth_pde_irregular(g.data(), nx, ny, nz, dep.data(), 35.0f, 100.0f,
                         0.25f, 0.25f, sh, sv, in_km);
    double sum = 0, gmin = 1e30, gmax = -1e30;
    bool finite = true;
    for (float v : g) {
        finite &= std::isfinite(v);
        sum += v;
        gmin = std::fmin(gmin, v);
        gmax = std::fmax(gmax, v);
    }
    float peak = g[ic + nx * (jc + ny * kc)];
    printf("spike (%s): sum %.4f, peak %.4f, min %.2e\n", in_km ? "km" : "grid", sum, peak, gmin);
    const char *tag = in_km ? "km" : "grid";
    CHECK(finite, "spike (%s): non-finite values", tag);
    CHECK(peak == gmax, "spike (%s): maximum moved away from the spike", tag);
    CHECK(peak < 0.5f && peak > 0.0f, "spike (%s): peak %g not reduced", tag, peak);
    // high-order stencils undershoot slightly next to a delta function
    CHECK(gmin > -1e-2 * peak, "spike (%s): undershoot %g", tag, gmin);
    CHECK(std::fabs(sum - 1.0) < 0.05, "spike (%s): mass %g not conserved", tag, sum);

    // symmetric in latitude about the spike (vertical/longitude symmetry is
    // broken by the spherical geometry only weakly)
    double asym = 0;
    for (int d = 1; d <= 3; d++) {
        float a = g[(ic - d) + nx * (jc + ny * kc)], b = g[(ic + d) + nx * (jc + ny * kc)];
        float c = g[ic + nx * ((jc - d) + ny * kc)], e = g[ic + nx * ((jc + d) + ny * kc)];
        asym = std::fmax(asym, std::fabs(c - e) / peak);
        if (!in_km) asym = std::fmax(asym, std::fabs(a - b) / peak);
    }
    CHECK(asym < 1e-4, "spike (%s): asymmetric, %g", tag, asym);
}

static void test_topo() {
    // topography file: header nx ny / lat0 lon0 / dlat dlon, values with
    // latitude fastest; latitude decreases from lat0
    int ntx = 11, nty = 13;
    float lat0 = 40.0f, lon0 = 100.0f, dlat = 0.5f, dlon = 0.5f;
    auto topo = [](double lat, double lon) {   // km, bilinear in (lat,lon)
        return 0.5 + 0.1 * (lat - 37.0) - 0.05 * (lon - 102.0) +
               0.02 * (lat - 37.0) * (lon - 102.0);
    };
    char fname[] = "topo_test_XXXXXX";
    int fd = mkstemp(fname);
    CHECK(fd >= 0, "cannot create temporary file");
    if (fd < 0) return;
    FILE *fp = fdopen(fd, "w");
    fprintf(fp, "%d %d\n%g %g\n%g %g\n", ntx, nty, lat0, lon0, dlat, dlon);
    for (int j = 0; j < nty; j++)
        for (int i = 0; i < ntx; i++)
            fprintf(fp, "%.8f\n", topo(lat0 - i * dlat, lon0 + j * dlon));
    fclose(fp);

    // model grid inside the topography grid, not aligned with it
    int nx = 7, ny = 9, nz = 4;
    fvec lat(nx), lon(ny);
    for (int i = 0; i < nx; i++) lat[i] = 39.3f - 0.61f * i;
    for (int j = 0; j < ny; j++) lon[j] = 100.2f + 0.63f * j;
    fmat3 depth(nx, ny, nz);
    for (int k = 0; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) depth(i, j, k) = 5.0f * k;

    interpolate_topo(fname, lat, lon, depth);
    unlink(fname);

    double maxerr = 0;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++)
            maxerr = std::fmax(maxerr, std::fabs(depth(i, j, 0) + topo(lat[i], lon[j])));
    printf("topography: max interpolation error %.2e km\n", maxerr);
    CHECK(maxerr < 1e-4, "bilinear topography not reproduced, error %g km", maxerr);
    CHECK(depth(0, 0, 1) == 5.0f, "deeper layers modified");
}

int main() {
    test_constant(false);
    test_constant(true);
    test_spike(false);
    test_spike(true);
    test_topo();
    return test_result("test_smoothing");
}
