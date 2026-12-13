// dispersion (surfdisp96) and eigenfunction/kernel (slegn96, sregn96) ports,
// checked against analytic solutions and finite differences
#include "SWD/swd.hpp"
#include "check.hpp"
#include <vector>
#include <cstring>

typedef std::vector<float> fv;

static double phase(const fv &h, const fv &a, const fv &b, const fv &r,
                    int iwave, int mode, int igr, double T, int sph = 0) {
    double c = 0;
    int ierr;
    surfdisp96_cpp(h.data(), a.data(), b.data(), r.data(), (int)h.size(), sph,
                   iwave, mode, igr, 1, &T, &c, &ierr);
    return c;
}

// bisection on a continuous function with a sign change in [lo,hi]
template <class F> static double bisect(F f, double lo, double hi) {
    double flo = f(lo);
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi), fm = f(mid);
        if ((fm < 0) == (flo < 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    return 0.5 * (lo + hi);
}

int main() {
    // ---- 1. Rayleigh wave on a homogeneous halfspace: c = analytic root
    {
        double vp = 6.0, vs = 3.5;
        fv h = {10, 0}, a = {(float)vp, (float)vp}, b = {(float)vs, (float)vs}, r = {2.7f, 2.7f};
        double g = vs / vp;
        auto f = [g](double k) {
            return std::pow(2 - k * k, 2) - 4 * std::sqrt(1 - g * g * k * k) * std::sqrt(1 - k * k);
        };
        double cr = vs * bisect(f, 0.80, 0.99);
        for (double T : {2.0, 10.0, 50.0}) {
            double c = phase(h, a, b, r, 2, 1, 0, T);
            CHECK(reldiff(c, cr) < 2e-5, "Rayleigh halfspace T=%g: c=%.7f analytic=%.7f", T, c, cr);
        }
    }

    // ---- 2. Love waves in a layer over a halfspace: analytic dispersion
    //         tan(w h s1) = mu2 s2 / (mu1 s1), fundamental and first overtone
    {
        double H = 30, b1 = 3.5, r1 = 2.7, b2 = 4.5, r2 = 3.3;
        fv h = {(float)H, 0}, a = {6.0f, 7.8f}, b = {(float)b1, (float)b2}, r = {(float)r1, (float)r2};
        double mu1 = r1 * b1 * b1, mu2 = r2 * b2 * b2;
        int nlove = 0;
        for (int mode = 1; mode <= 2; mode++) {
            for (double T : {5.0, 15.0, 40.0}) {
                double w = 2 * M_PI / T;
                // root in branch w*h*s1 in [(mode-1)pi, (mode-1/2)pi)
                auto F = [&](double c) {
                    double s1 = std::sqrt(1 / (b1 * b1) - 1 / (c * c));
                    double s2 = std::sqrt(1 / (c * c) - 1 / (b2 * b2));
                    return std::sin(w * H * s1) * mu1 * s1 - std::cos(w * H * s1) * mu2 * s2;
                };
                // c such that w*H*s1 = given phase (clipped to b2)
                auto c_of = [&](double phase) {
                    double s1 = phase / (w * H);
                    double inv = 1 / (b1 * b1) - s1 * s1;
                    return inv > 1 / (b2 * b2) ? 1 / std::sqrt(inv) : b2;
                };
                // c increases with the phase w*H*s1
                double clo = c_of((mode - 1) * M_PI + 1e-9);
                double chi = c_of((mode - 0.5) * M_PI - 1e-9);
                if (clo >= b2 * (1 - 1e-9)) continue;  // mode does not exist at T
                chi = std::fmin(chi, b2 * (1 - 1e-12));
                double cref = bisect(F, clo, chi);
                double c = phase(h, a, b, r, 1, mode, 0, T);
                CHECK(reldiff(c, cref) < 2e-5, "Love mode %d T=%g: c=%.7f analytic=%.7f", mode, T, c, cref);
                nlove++;
            }
        }
        CHECK(nlove >= 4, "only %d Love cases compared", nlove);
    }

    // a layered crust/mantle model with a low-velocity zone
    const int n = 12;
    fv h(n), a(n), b(n), r(n);
    for (int i = 0; i < n; i++) {
        h[i] = (i == n - 1) ? 0.0f : 4.0f;
        b[i] = 3.0f + 0.12f * i - (i == 4 ? 0.4f : 0.0f);
        a[i] = 1.75f * b[i];
        r[i] = 0.32f * a[i] + 0.77f;
    }

    for (int sph = 0; sph <= 1; sph++) {
        for (double T : {8.0, 25.0}) {
            // ---- 3. group velocity: energy integrals vs finite differences
            double cp_l = phase(h, a, b, r, 1, 1, 0, T, sph), cg_fd_l = phase(h, a, b, r, 1, 1, 1, T, sph);
            double cp_r = phase(h, a, b, r, 2, 1, 0, T, sph), cg_fd_r = phase(h, a, b, r, 2, 1, 1, T, sph);
            std::vector<double> u(n), s(n), k1(n), k2(n), k3(n), k4(n), u2(n), s2(n);
            double c = cp_l, cg;
            slegn96_cpp(h.data(), b.data(), r.data(), n, &T, &c, &cg, u.data(), s.data(),
                        k1.data(), k2.data(), k3.data(), sph);
            CHECK(reldiff(cg, cg_fd_l) < 2e-3, "Love cg sph=%d T=%g: %g vs fd %g", sph, T, cg, cg_fd_l);
            c = cp_r;
            sregn96_cpp(h.data(), a.data(), b.data(), r.data(), n, &T, &c, &cg, u.data(), u2.data(),
                        s.data(), s2.data(), k1.data(), k2.data(), k3.data(), k4.data(), sph);
            CHECK(reldiff(cg, cg_fd_r) < 2e-3, "Rayleigh cg sph=%d T=%g: %g vs fd %g", sph, T, cg, cg_fd_r);

            if (sph) continue;
            // ---- 4. phase-velocity Vs kernels vs finite differences
            for (int iwave = 1; iwave <= 2; iwave++) {
                double cp = iwave == 1 ? cp_l : cp_r;
                std::vector<double> dcdb(n);
                c = cp;
                if (iwave == 1)
                    slegn96_cpp(h.data(), b.data(), r.data(), n, &T, &c, &cg, u.data(), s.data(),
                                dcdb.data(), k2.data(), k3.data(), 0);
                else
                    sregn96_cpp(h.data(), a.data(), b.data(), r.data(), n, &T, &c, &cg, u.data(),
                                u2.data(), s.data(), s2.data(), k1.data(), dcdb.data(), k3.data(),
                                k4.data(), 0);
                double kmax = 0;
                for (double v : dcdb) kmax = std::fmax(kmax, std::fabs(v));
                for (int i = 0; i < n; i++) {
                    if (std::fabs(dcdb[i]) < 0.1 * kmax) continue;
                    fv bp = b, bm = b;
                    float db = 0.01f * b[i];
                    bp[i] += db; bm[i] -= db;
                    double fd = (phase(h, a, bp, r, iwave, 1, 0, T) - phase(h, a, bm, r, iwave, 1, 0, T)) / (2 * db);
                    CHECK(reldiff(dcdb[i], fd) < 2e-2, "%s dc/dvs layer %d T=%g: %g vs fd %g",
                          iwave == 1 ? "Love" : "Rayleigh", i, T, dcdb[i], fd);
                }
            }
        }
    }

    // ---- 5. thread safety: parallel results identical to serial
    {
        const int nm = 32, nt = 20;
        std::vector<double> T(nt), ser(nm * nt), par(nm * nt);
        for (int i = 0; i < nt; i++) T[i] = 3 + 2.5 * i;
        auto run = [&](int m, double *out) {
            fv bb = b;
            for (int i = 0; i < n; i++) bb[i] *= 1.0f + 0.003f * m;
            fv aa(n);
            for (int i = 0; i < n; i++) aa[i] = 1.75f * bb[i];
            int ierr;
            surfdisp96_cpp(h.data(), aa.data(), bb.data(), r.data(), n, m % 2, 1 + m % 2, 1, (m / 2) % 2,
                           nt, T.data(), out, &ierr);
        };
        for (int m = 0; m < nm; m++) run(m, &ser[m * nt]);
#pragma omp parallel for schedule(dynamic)
        for (int m = 0; m < nm; m++) run(m, &par[m * nt]);
        CHECK(std::memcmp(ser.data(), par.data(), sizeof(double) * nm * nt) == 0, "parallel != serial");
    }
    return test_result("test_dispersion");
}
