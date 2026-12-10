// FMST fast marching: constant-velocity travel times vs great-circle
// distance, Frechet kernel consistency, and thread safety
#include "SWD/fmst.hpp"
#include "shared/spherical.hpp"
#include "check.hpp"
#include <vector>
#include <random>
#include <cstring>

int main() {
    const int nx = 33, ny = 36;
    const float lat0 = 35.3f, lon0 = 99.7f, d = 0.3f, vel = 3.2f;
    const double d2r = M_PI / 180.;
    std::vector<double> v(nx * ny, vel);

    std::mt19937 gen(7);
    std::uniform_real_distribution<double> U(0, 1);
    auto rnd = [&](float &cx, float &cz) {   // interior point, colat/lon in rad
        double la = lat0 - d * (2.0 + U(gen) * (nx - 5));
        double lo = lon0 + d * (2.0 + U(gen) * (ny - 5));
        cx = (float)((90 - la) * d2r);
        cz = (float)(lo * d2r);
    };

    const int nsrc = 6, nr = 12;
    std::vector<float> sx(nsrc), sz(nsrc), rx(nsrc * nr), rz(nsrc * nr);
    for (int s = 0; s < nsrc; s++) {
        rnd(sx[s], sz[s]);
        for (int i = 0; i < nr; i++) rnd(rx[s * nr + i], rz[s * nr + i]);
    }

    std::vector<float> tser(nsrc * nr), tray(nsrc * nr), fser((size_t)nsrc * nr * nx * ny);
    double maxerr = 0, sumerr = 0;
    int ncmp = 0;
    for (int s = 0; s < nsrc; s++) {
        fmst::FMST fm(nx, ny, lat0, lon0, d, d);
        fm.run(v.data(), sx[s], sz[s], &rx[s * nr], &rz[s * nr], nr, &tser[s * nr]);
        fm.reset(v.data());
        for (int i = 0; i < nr; i++) {
            float *fdm = &fser[((size_t)s * nr + i) * nx * ny];
            tray[s * nr + i] = fm.raypath(sx[s], sz[s], rx[s * nr + i], rz[s * nr + i], fdm);
            double dist = delsph(sx[s], sz[s], rx[s * nr + i], rz[s * nr + i]);
            if (dist < 100) continue;
            double t = dist / vel;
            double e = reldiff(tser[s * nr + i], t);
            maxerr = std::fmax(maxerr, e); sumerr += e; ncmp++;
            // ray-integrated time agrees with the eikonal time
            CHECK(reldiff(tray[s * nr + i], tser[s * nr + i]) < 1e-2, "ray vs eikonal time %g %g",
                  tray[s * nr + i], tser[s * nr + i]);
            // Frechet kernel w.r.t. velocity: sum_k fdm_k * v_k = -t for a
            // constant model (t is homogeneous of degree -1 in velocity).
            // The FMST kernel (as in the original Fortran) misses about one
            // fine propagation cell (~4 km) of path next to the source, so
            // check that the missing path length is below two fine cells.
            double s1 = 0;
            for (int k = 0; k < nx * ny; k++) s1 += fdm[k] * v[k];
            double missing_km = (tray[s * nr + i] + s1) * vel;
            double cell_km = d / 8 * d2r * 6371.0;
            CHECK(missing_km > -0.1 && missing_km < 2 * cell_km,
                  "kernel misses %.2f km of path (cell %.2f km)", missing_km, cell_km);
        }
    }
    CHECK(ncmp > 30, "only %d receivers compared", ncmp);
    CHECK(maxerr < 1e-2, "max travel time error %g", maxerr);
    CHECK(sumerr / ncmp < 2e-3, "mean travel time error %g", sumerr / ncmp);

    // thread safety: one object per thread gives identical results
    std::vector<float> tpar(nsrc * nr), fpar(fser.size());
#pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < nsrc; s++) {
        fmst::FMST fm(nx, ny, lat0, lon0, d, d);
        std::vector<float> tt(nr);
        fm.run(v.data(), sx[s], sz[s], &rx[s * nr], &rz[s * nr], nr, tt.data());
        fm.reset(v.data());
        for (int i = 0; i < nr; i++)
            tpar[s * nr + i] = fm.raypath(sx[s], sz[s], rx[s * nr + i], rz[s * nr + i],
                                          &fpar[((size_t)s * nr + i) * nx * ny]);
    }
    CHECK(std::memcmp(tpar.data(), tray.data(), sizeof(float) * tpar.size()) == 0, "parallel times differ");
    CHECK(std::memcmp(fpar.data(), fser.data(), sizeof(float) * fpar.size()) == 0, "parallel kernels differ");

    printf("constant velocity: max rel error %.2e, mean %.2e (%d receivers)\n", maxerr, sumerr / ncmp, ncmp);
    return test_result("test_fmst");
}
