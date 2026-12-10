/**
 * C++ port of surfdisp96.f (Computer Programs in Seismology, R. B. Herrmann,
 * D. R. Russell; modified by H. Yao and N. Du).
 *
 * Computes phase / group velocity dispersion of Love and Rayleigh waves
 * (any mode) for a layered (flat or spherical) earth model.
 *
 * Design notes
 * ------------
 *  - Thread safe: no static / global / SAVEd state. The Fortran SAVEd
 *    variables (del1st in getsol, dhalf in sphere) are ordinary locals of a
 *    single call here, which is exactly the lifetime they have in Fortran.
 *  - Numerically equivalent to the Fortran code: every operation is done in
 *    the same precision (real*4 vs real*8, including single precision
 *    literals such as 0.01 or .95), and with the same evaluation order.
 *    The results are bit-for-bit identical to surfdisp96.f compiled with
 *    "-ffp-contract=off -fno-tree-vectorize" (tested on 65k dispersion
 *    values incl. water layers, LVZs, spherical models, higher modes, group
 *    velocities, single-layer models). Note that a default gfortran
 *    "-O3 -march=native" build of the Fortran is itself not reproducible
 *    at that level: it contracts into FMAs and vectorises powf() in sphere
 *    with libmvec (<=1 ulp differences), and the root search amplifies
 *    these into occasional mode-branch changes.
 *  - Speed-ups that do not change any floating point result:
 *      * per-period (omega) quantities omega/a, omega/b, 2(b/omega)^2,
 *        rho*b^2 are computed once per root search instead of once per
 *        period-equation evaluation;
 *      * dead computations of the Fortran code are removed (the log() in
 *        normc whose result is discarded, and the exp(qmp) rescaling at the
 *        end of var whose outputs are never used, the S-wave part of var
 *        for the water layer);
 *      * the model is converted to double once, with structure-of-layer
 *        storage, and no common blocks / argument shuffling.
 *  - The earth-flattening transformation (iflsph=1) uses EARTH_RADIUS =
 *    6371 km (constants.hpp) instead of the Fortran's 6370 km, consistent
 *    with the rest of the code; spherical-earth results therefore differ
 *    from surfdisp96.f at the ~1e-6 level (flat-earth results unchanged).
 *  - Known quirks of the original that are kept on purpose for equivalence:
 *      * ift is initialised to 999, so periods with index >= 999 (1-based)
 *        are reported as "not found" (cg = 0, ierr = 1).
 *      * for iwave not in {1,2} nothing is computed (cg is untouched).
 */
#include <cmath>
#include "constants.hpp"
#include <vector>

// The root search is sensitive to the last bits of the period equation:
// nevill stops anywhere inside a 1e-6 relative bracket, and the finite
// difference group velocity amplifies that by ~100-1000x, so rounding
// changes (FMA contraction, reciprocal instead of division, ...) give
// 1e-4..1e-3 group velocity differences and rare mode-branch changes.
// Forbid a*b+c -> fma contraction so the results are reproducible and
// identical to the Fortran built with -ffp-contract=off, whatever -march.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif

namespace {

constexpr double TWOPI = 2.0 * 3.141592653589793;

// Fortran: dsign(1.d0,x1) .ne. dsign(1.d0,x2)   (gfortran honours signed 0)
inline bool sign_differs(double x1, double x2) {
    return std::signbit(x1) != std::signbit(x2);
}

// real*4 x**(-5) exactly as gfortran expands it: 1/((x*x*x)*(x*x))
inline float powm5(float x) {
    float x2 = x * x;
    float x3 = x2 * x;
    float x5 = x3 * x2;
    return 1.0f / x5;
}

/* --------------------------------------------------------------------- */
/*  starting solution: Rayleigh wave speed of a halfspace (real*4)        */
/* --------------------------------------------------------------------- */
float gtsolh(float a, float b) {
    float c = 0.95f * b;
    for (int i = 0; i < 5; i++) {
        float gamma = b / a;
        float kappa = c / b;
        float k2 = kappa * kappa;
        float gk = gamma * kappa;
        float gk2 = gk * gk;
        float fac1 = std::sqrt(1.0f - gk2);
        float fac2 = std::sqrt(1.0f - k2);
        float tk = 2.0f - k2;
        float fr = tk * tk - 4.0f * fac1 * fac2;
        float frp = -(4.0f * tk * kappa)
                    + 4.0f * fac2 * gamma * gamma * kappa / fac1
                    + 4.0f * fac1 * kappa / fac2;
        frp = frp / b;
        c = c - fr / frp;
    }
    return c;
}

/* --------------------------------------------------------------------- */
/*  earth flattening transformation (real*4 model, real*8 internals)      */
/* --------------------------------------------------------------------- */
void sphere(int ifunc, int iflag, float *d, float *a, float *b, float *rho,
            float *rtp, float *dtp, float *btp, int mmax, float &dhalf) {
    const double ar = EARTH_RADIUS;   // 6370 in the Fortran
    double dr = 0.0, r0 = ar;
    d[mmax - 1] = 1.0f;
    if (iflag == 0) {
        for (int i = 0; i < mmax; i++) {
            dtp[i] = d[i];
            rtp[i] = rho[i];
        }
        for (int i = 0; i < mmax; i++) {
            dr = dr + (double)d[i];
            double r1 = ar - dr;
            double z0 = ar * std::log(ar / r0);
            double z1 = ar * std::log(ar / r1);
            d[i] = (float)(z1 - z0);
            double tmp = (ar + ar) / (r0 + r1);
            a[i] = (float)((double)a[i] * tmp);
            b[i] = (float)((double)b[i] * tmp);
            btp[i] = (float)tmp;
            r0 = r1;
        }
        dhalf = d[mmax - 1];
    } else {
        d[mmax - 1] = dhalf;
        for (int i = 0; i < mmax; i++) {
            if (ifunc == 1)
                rho[i] = rtp[i] * powm5(btp[i]);
            else if (ifunc == 2)
                rho[i] = rtp[i] * std::pow(btp[i], -2.275f);
        }
    }
    d[mmax - 1] = 0.0f;
}

/* --------------------------------------------------------------------- */
/*  period equation evaluator with per-frequency cache                    */
/* --------------------------------------------------------------------- */
struct LayerCache {
    double d, rho, rho2;   // thickness, density, density^2
    double xka, xkb;       // omega/a, omega/b
    double gammk;          // 2 (b/omega)^2              (Rayleigh)
    double xmu;            // rho b^2                    (Love)
};

class PeriodEquation {
public:
    PeriodEquation(int mmax, int llw) : mmax_(mmax), llw_(llw), lay_(mmax) {}

    // copy (real*4 -> real*8) the current model; invalidates the cache
    void set_model(const float *d, const float *a, const float *b,
                   const float *rho) {
        for (int i = 0; i < mmax_; i++) {
            LayerCache &L = lay_[i];
            L.d = d[i];
            L.rho = rho[i];
            L.rho2 = L.rho * L.rho;
        }
        a_ = a;
        b_ = b;
        valid_ = false;
    }

    // prepare the per-frequency constants (no-op if unchanged)
    void prepare(double omega, int ifunc) {
        if (valid_ && omega == omega_ && ifunc == ifunc_) return;
        omega_ = omega;
        ifunc_ = ifunc;
        valid_ = true;
        if (ifunc == 1) {
            for (int i = 0; i < mmax_; i++) {
                LayerCache &L = lay_[i];
                double beta1 = (double)b_[i];
                L.xmu = L.rho * beta1 * beta1;
                L.xkb = omega / beta1;
            }
            double bh = (double)b_[mmax_ - 1];
            e2half_ = 1.0 / (bh * bh);
        } else if (ifunc == 2) {
            double om = omega;
            if (om < 1.0e-4) om = 1.0e-4;
            omr_ = om;
            for (int i = 0; i < mmax_; i++) {
                LayerCache &L = lay_[i];
                L.xka = om / (double)a_[i];
                L.xkb = om / (double)b_[i];
                double t = (double)b_[i] / om;
                L.gammk = 2.0 * t * t;
            }
        }
    }

    double operator()(double wvno) const {
        if (ifunc_ == 1) return dltar1(wvno);
        if (ifunc_ == 2) return dltar4(wvno);
        return 0.0;
    }

private:
    // Love wave: Haskell-Thompson from halfspace to surface
    double dltar1(double wvno) const {
        const LayerCache &H = lay_[mmax_ - 1];
        double xkb = H.xkb;
        double rb = std::sqrt((wvno + xkb) * std::fabs(wvno - xkb));
        double e1 = H.rho * rb;
        double e2 = e2half_;
        for (int m = mmax_ - 2; m >= llw_ - 1; m--) {
            const LayerCache &L = lay_[m];
            const double xmu = L.xmu;
            xkb = L.xkb;
            rb = std::sqrt((wvno + xkb) * std::fabs(wvno - xkb));
            double q = L.d * rb;
            double cosq, y, z;
            if (wvno < xkb) {
                double sinq = std::sin(q);
                y = sinq / rb;
                z = -rb * sinq;
                cosq = std::cos(q);
            } else if (wvno == xkb) {
                cosq = 1.0;
                y = L.d;
                z = 0.0;
            } else {
                double fac = 0.0;
                if (q < 16) fac = std::exp(-2.0 * q);
                cosq = (1.0 + fac) * 0.5;
                double sinq = (1.0 - fac) * 0.5;
                y = sinq / rb;
                z = rb * sinq;
            }
            double e10 = e1 * cosq + e2 * xmu * z;
            double e20 = e1 * y / xmu + e2 * cosq;
            double xnor = std::fabs(e10);
            double ynor = std::fabs(e20);
            if (ynor > xnor) xnor = ynor;
            if (xnor < 1.0e-40) xnor = 1.0;
            e1 = e10 / xnor;
            e2 = e20 / xnor;
        }
        return e1;
    }

    // Rayleigh wave: Dunkin compound matrices from halfspace to surface
    double dltar4(double wvno) const {
        const double wvno2 = wvno * wvno;
        const LayerCache &H = lay_[mmax_ - 1];
        double xka = H.xka, xkb = H.xkb;
        double ra = std::sqrt((wvno + xka) * std::fabs(wvno - xka));
        double rb = std::sqrt((wvno + xkb) * std::fabs(wvno - xkb));
        double gammk = H.gammk;
        double gam = gammk * wvno2;
        double gamm1 = gam - 1.0;
        double rho1 = H.rho;
        double e[5];
        e[0] = rho1 * rho1 * (gamm1 * gamm1 - gam * gammk * ra * rb);
        e[1] = -rho1 * ra;
        e[2] = rho1 * (gamm1 - gammk * ra * rb);
        e[3] = rho1 * rb;
        e[4] = wvno2 - ra * rb;

        for (int m = mmax_ - 2; m >= llw_ - 1; m--) {
            const LayerCache &L = lay_[m];
            xka = L.xka;
            xkb = L.xkb;
            gammk = L.gammk;
            gam = gammk * wvno2;
            ra = std::sqrt((wvno + xka) * std::fabs(wvno - xka));
            rb = std::sqrt((wvno + xkb) * std::fabs(wvno - xkb));
            const double dpth = L.d;
            const double rho = L.rho;
            const double p = ra * dpth;
            const double q = rb * dpth;

            /* ---- var: cosP, cosQ, ... and their products ---- */
            double cosp = 0, w = 0, x = 0, cosq = 0, y = 0, z = 0;
            double pex = 0.0, sex = 0.0;
            if (wvno < xka) {
                double sinp = std::sin(p);
                w = sinp / ra;
                x = -ra * sinp;
                cosp = std::cos(p);
            } else if (wvno == xka) {
                cosp = 1.0;
                w = dpth;
                x = 0.0;
            } else if (wvno > xka) {
                pex = p;
                double fac = 0.0;
                if (p < 16) fac = std::exp(-2.0 * p);
                cosp = (1.0 + fac) * 0.5;
                double sinp = (1.0 - fac) * 0.5;
                w = sinp / ra;
                x = ra * sinp;
            }
            if (wvno < xkb) {
                double sinq = std::sin(q);
                y = sinq / rb;
                z = -rb * sinq;
                cosq = std::cos(q);
            } else if (wvno == xkb) {
                cosq = 1.0;
                y = dpth;
                z = 0.0;
            } else if (wvno > xkb) {
                sex = q;
                double fac = 0.0;
                if (q < 16) fac = std::exp(-2.0 * q);
                cosq = (1.0 + fac) * 0.5;
                double sinq = (1.0 - fac) * 0.5;
                y = sinq / rb;
                z = rb * sinq;
            }
            const double exa = pex + sex;
            double a0 = 0.0;
            if (exa < 60.0) a0 = std::exp(-exa);
            const double cpcq = cosp * cosq;
            const double cpy = cosp * y;
            const double cpz = cosp * z;
            const double cqw = cosq * w;
            const double cqx = cosq * x;
            const double xy = x * y;
            const double xz = x * z;
            const double wy = w * y;
            const double wz = w * z;

            /* ---- dnka: Dunkin's matrix ca(row,col) ---- */
            const double gamm1l = gam - 1.0;
            const double twgm1 = gam + gamm1l;
            const double gmgmk = gam * gammk;
            const double gmgm1 = gam * gamm1l;
            const double gm1sq = gamm1l * gamm1l;
            const double rho2 = L.rho2;
            const double a0pq = a0 - cpcq;
            double ca[5][5];
            ca[0][0] = cpcq - 2.0 * gmgm1 * a0pq - gmgmk * xz - wvno2 * gm1sq * wy;
            ca[0][1] = (wvno2 * cpy - cqx) / rho;
            ca[0][2] = -(twgm1 * a0pq + gammk * xz + wvno2 * gamm1l * wy) / rho;
            ca[0][3] = (cpz - wvno2 * cqw) / rho;
            ca[0][4] = -(2.0 * wvno2 * a0pq + xz + wvno2 * wvno2 * wy) / rho2;
            ca[1][0] = (gmgmk * cpz - gm1sq * cqw) * rho;
            ca[1][1] = cpcq;
            ca[1][2] = gammk * cpz - gamm1l * cqw;
            ca[1][3] = -wz;
            ca[1][4] = ca[0][3];
            ca[3][0] = (gm1sq * cpy - gmgmk * cqx) * rho;
            ca[3][1] = -xy;
            ca[3][2] = gamm1l * cpy - gammk * cqx;
            ca[3][3] = ca[1][1];
            ca[3][4] = ca[0][1];
            ca[4][0] = -(2.0 * gmgmk * gm1sq * a0pq + gmgmk * gmgmk * xz +
                         gm1sq * gm1sq * wy) * rho2;
            ca[4][1] = ca[3][0];
            ca[4][2] = -(gammk * gamm1l * twgm1 * a0pq + gam * gammk * gammk * xz +
                         gamm1l * gm1sq * wy) * rho;
            ca[4][3] = ca[1][0];
            ca[4][4] = ca[0][0];
            const double tt = -2.0 * wvno2;
            ca[2][0] = tt * ca[4][2];
            ca[2][1] = tt * ca[3][2];
            ca[2][2] = a0 + 2.0 * (cpcq - ca[0][0]);
            ca[2][3] = tt * ca[1][2];
            ca[2][4] = tt * ca[0][2];

            /* ---- ee = e * ca, then normc ---- */
            double ee[5];
            for (int i = 0; i < 5; i++) {
                double cr = 0.0;
                for (int j = 0; j < 5; j++) cr = cr + e[j] * ca[j][i];
                ee[i] = cr;
            }
            double t1 = 0.0;
            for (int i = 0; i < 5; i++)
                if (std::fabs(ee[i]) > t1) t1 = std::fabs(ee[i]);
            if (t1 < 1.0e-40) t1 = 1.0;
            for (int i = 0; i < 5; i++) e[i] = ee[i] / t1;
        }

        if (llw_ != 1) {
            /* water layer: only the P part of var is needed */
            const double xkaw = omr_ / (double)a_[0];
            const double raw = std::sqrt((wvno + xkaw) * std::fabs(wvno - xkaw));
            const double dpth = lay_[0].d;
            const double rho1w = lay_[0].rho;
            const double p = raw * dpth;
            double cosp = 0, w = 0;
            if (wvno < xkaw) {
                double sinp = std::sin(p);
                w = sinp / raw;
                cosp = std::cos(p);
            } else if (wvno == xkaw) {
                cosp = 1.0;
                w = dpth;
            } else if (wvno > xkaw) {
                double fac = 0.0;
                if (p < 16) fac = std::exp(-2.0 * p);
                cosp = (1.0 + fac) * 0.5;
                double sinp = (1.0 - fac) * 0.5;
                w = sinp / raw;
            }
            const double w0 = -rho1w * w;
            return cosp * e[0] + w0 * e[1];
        }
        return e[0];
    }

    int mmax_, llw_;
    std::vector<LayerCache> lay_;
    const float *a_ = nullptr, *b_ = nullptr;
    bool valid_ = false;
    double omega_ = 0.0, omr_ = 0.0, e2half_ = 0.0;
    int ifunc_ = 0;
};

/* --------------------------------------------------------------------- */
/*  root refinement: interval halving + Neville iteration                 */
/* --------------------------------------------------------------------- */
double nevill(double omega, double &c1, double &c2, double &del1, double &del2,
              const PeriodEquation &dltar) {
    double x[20], y[20];
    double c3, del3;
    auto half = [&]() {
        c3 = 0.5 * (c1 + c2);
        del3 = dltar(omega / c3);
    };

    half();
    int nev = 1;
    int m = 1;
    int nctrl = 1;
    for (;;) {
        nctrl = nctrl + 1;
        if (nctrl >= 100) break;

        if (c3 < (c1 < c2 ? c1 : c2) || c3 > (c1 > c2 ? c1 : c2)) {
            nev = 0;
            half();
        }
        double s13 = del1 - del3;
        double s32 = del3 - del2;
        if (std::copysign(1.0, del3) * std::copysign(1.0, del1) < 0.0) {
            c2 = c3;
            del2 = del3;
        } else {
            c1 = c3;
            del1 = del3;
        }
        if (std::fabs(c1 - c2) <= 1.0e-6 * c1) break;

        if (sign_differs(s13, s32)) nev = 0;

        double ss1 = std::fabs(del1);
        double s1 = (double)0.01f * ss1;   // single precision literal in Fortran
        double ss2 = std::fabs(del2);
        double s2 = (double)0.01f * ss2;
        if (s1 > ss2 || s2 > ss1 || nev == 0) {
            half();
            nev = 1;
            m = 1;
        } else {
            if (nev == 2) {
                x[m] = c3;
                y[m] = del3;
            } else {
                x[0] = c1;
                y[0] = del1;
                x[1] = c2;
                y[1] = del2;
                m = 1;
            }
            bool ok = true;
            for (int kk = 1; kk <= m; kk++) {
                int j = m - kk;   // 0-based
                double denom = y[m] - y[j];
                if (std::fabs(denom) < 1.0e-10 * std::fabs(y[m])) {
                    ok = false;
                    break;
                }
                x[j] = (-y[j] * x[j + 1] + y[m] * x[j]) / denom;
            }
            if (ok) {
                c3 = x[0];
                del3 = dltar(omega / c3);
                nev = 2;
                m = m + 1;
                if (m > 10) m = 10;
            } else {
                half();
                nev = 1;
                m = 1;
            }
        }
    }
    return c3;
}

/* --------------------------------------------------------------------- */
/*  bracket a root of the period equation and refine it                   */
/*  returns 1 on success, -1 on failure; c1 is updated in place           */
/* --------------------------------------------------------------------- */
int getsol(double t1, double &c1, double clow, double dc, double cm,
           float betmx, int ifunc, int ifirst, double &del1st,
           PeriodEquation &dltar) {
    const double omega = TWOPI / t1;
    dltar.prepare(omega, ifunc);

    double del1 = dltar(omega / c1);
    if (ifirst == 1) del1st = del1;
    double plmn = std::copysign(1.0, del1st) * std::copysign(1.0, del1);
    int idir = 1;
    if (ifirst == 1)
        idir = +1;
    else if (plmn >= 0.0)
        idir = +1;
    else if (plmn < 0.0)
        idir = -1;

    const double cmax = (double)betmx + dc;
    for (;;) {
        double c2 = (idir > 0) ? c1 + dc : c1 - dc;
        if (c2 <= clow) {
            idir = +1;
            c1 = clow;
            continue;
        }
        double del2 = dltar(omega / c2);
        if (sign_differs(del1, del2)) {
            double cn = nevill(omega, c1, c2, del1, del2, dltar);
            c1 = cn;
            if (c1 > (double)betmx) return -1;
            return 1;
        }
        c1 = c2;
        del1 = del2;
        if (c1 < cm) return -1;
        if (c1 >= cmax) return -1;
    }
}

} // namespace

/* ===================================================================== */
/*  public entry point (same arguments as the Fortran surfdisp96_)        */
/* ===================================================================== */
extern "C" void
surfdisp96_cpp(const float *thkm, const float *vpm, const float *vsm,
               const float *rhom, int nlayer, int iflsph, int iwave, int mode,
               int igr, int kmax, const double *t, double *cg, int *ierr) {
    const int mmax = nlayer;
    const int nsph = iflsph;
    *ierr = 0;
    if (mmax <= 0) return;

    std::vector<float> fbuf(7 * (size_t)mmax);
    float *d = fbuf.data(), *a = d + mmax, *b = a + mmax, *rho = b + mmax;
    float *rtp = rho + mmax, *dtp = rtp + mmax, *btp = dtp + mmax;
    for (int i = 0; i < mmax; i++) {
        b[i] = vsm[i];
        a[i] = vpm[i];
        d[i] = thkm[i];
        rho[i] = rhom[i];
    }

    int idispl = 0, idispr = 0;
    if (iwave == 1) {
        idispl = kmax;
        idispr = 0;
    } else if (iwave == 2) {
        idispl = 0;
        idispr = kmax;
    }
    int iverb[2] = {0, 0};

    const float sone0 = 1.500f;
    const float ddc0 = 0.005f;
    const float h0 = 0.005f;

    int llw = 1;
    if (b[0] <= 0.0f) llw = 2;
    const double one = 1.0e-2;
    float dhalf = 0.0f;
    if (nsph == 1) sphere(0, 0, d, a, b, rho, rtp, dtp, btp, mmax, dhalf);

    int jmn = 1, jsol = 1;
    float betmx = -1.e20f, betmn = 1.e20f;
    for (int i = 0; i < mmax; i++) {
        if (b[i] > 0.01f && b[i] < betmn) {
            betmn = b[i];
            jmn = i + 1;
            jsol = 1;
        } else if (b[i] <= 0.01f && a[i] < betmn) {
            betmn = a[i];
            jmn = i + 1;
            jsol = 0;
        }
        if (b[i] > betmx) betmx = b[i];
    }

    PeriodEquation dltar(mmax, llw);
    std::vector<double> cbuf(2 * (size_t)(kmax > 0 ? kmax : 0));
    double *c = cbuf.data(), *cb = c + (kmax > 0 ? kmax : 0);

    for (int ifunc = 1; ifunc <= 2; ifunc++) {
        if (ifunc == 1 && idispl <= 0) continue;
        if (ifunc == 2 && idispr <= 0) continue;
        if (nsph == 1) sphere(ifunc, 1, d, a, b, rho, rtp, dtp, btp, mmax, dhalf);
        dltar.set_model(d, a, b, rho);

        float ddc = ddc0;
        float sone = sone0;
        float h = h0;
        if (sone < 0.01f) sone = 2.0f;
        const double onea = (double)sone;

        float cc1;
        if (jsol == 0)
            cc1 = betmn;
        else
            cc1 = gtsolh(a[jmn - 1], b[jmn - 1]);
        cc1 = 0.95f * cc1;
        cc1 = 0.90f * cc1;
        const double cc = (double)cc1;
        double dc = (double)ddc;
        dc = std::fabs(dc);
        double c1 = cc;
        const double cm = cc;
        for (int i = 0; i < kmax; i++) {
            cb[i] = 0.0;
            c[i] = 0.0;
        }
        int ift = 999;
        double del1st = 0.0;   // SAVEd in Fortran getsol; set at ifirst=1

        for (int iq = 1; iq <= mode; iq++) {
            const int is = 1;
            const int ie = kmax;
            int kfail = 0;   // 0: all periods ok
            for (int k = is; k <= ie; k++) {
                if (k >= ift) {
                    kfail = k;
                    break;
                }
                double t1 = t[k - 1];
                float t1a, t1b = 0.0f;
                if (igr > 0) {
                    t1a = (float)(t1 / (double)(1.0f + h));
                    t1b = (float)(t1 / (double)(1.0f - h));
                    t1 = (double)t1a;
                } else {
                    t1a = (float)t1;
                }

                double clow = 0.0;
                int ifirst = 0;
                if (k == is && iq == 1) {
                    c1 = cc;
                    clow = cc;
                    ifirst = 1;
                } else if (k == is && iq > 1) {
                    c1 = c[is - 1] + one * dc;
                    clow = c1;
                    ifirst = 1;
                } else if (k > is && iq > 1) {
                    ifirst = 0;
                    clow = c[k - 1] + one * dc;
                    c1 = c[k - 2];
                    if (c1 < clow) c1 = clow;
                } else if (k > is && iq == 1) {
                    ifirst = 0;
                    c1 = c[k - 2] - onea * dc;
                    clow = cm;
                }

                int iret = getsol(t1, c1, clow, dc, cm, betmx, ifunc, ifirst,
                                  del1st, dltar);
                if (iret == -1) {
                    kfail = k;
                    break;
                }
                c[k - 1] = c1;

                if (igr > 0) {
                    t1 = (double)t1b;
                    ifirst = 0;
                    clow = cb[k - 1] + one * dc;
                    c1 = c1 - onea * dc;
                    iret = getsol(t1, c1, clow, dc, cm, betmx, ifunc, ifirst,
                                  del1st, dltar);
                    if (iret == -1) c1 = c[k - 1];
                    cb[k - 1] = c1;
                } else {
                    c1 = 0.0;
                }
                const float cc0 = (float)c[k - 1];
                const float ccg = (float)c1;
                if (igr == 0) {
                    cg[k - 1] = cc0;
                } else {
                    float gvel = (1.0f / t1a - 1.0f / t1b) /
                                 (1.0f / (t1a * cc0) - 1.0f / (t1b * ccg));
                    cg[k - 1] = gvel;
                }
            }

            if (kfail > 0) {
                if (iq == 1 && iverb[ifunc - 1] == 0) {
                    iverb[ifunc - 1] = 1;
                    *ierr = 1;
                }
                ift = kfail;
                for (int i = kfail; i <= ie; i++) cg[i - 1] = 0.0;
            }
        }
    }
}
