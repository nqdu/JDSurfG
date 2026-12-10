/**
 * C++ port of sregn96.f90 (Computer Programs in Seismology, R. B. Herrmann,
 * C. Y. Wang, D. R. Russell; Fortran 90 version by N. Du).
 *
 * Rayleigh-wave eigenfunctions (Ur, Uz, Tr, Tz), group velocity and phase /
 * group velocity sensitivity kernels for a layered (flat or spherical) model,
 * for a given (period, phase velocity) pair.
 *
 * Design notes
 * ------------
 *  - Thread safe: the Fortran module (threadprivate) state lives in a Model
 *    (per call) and a Solver workspace (per call), both stored in one Eigen
 *    array each. No static / global state.
 *  - Same algorithm and precision as the Fortran: Dunkin compound matrices
 *    from the halfspace upward, Haskell propagators from the surface
 *    downward, energy integrals from the potential coefficients. Single
 *    precision parts are kept (sngl(rho), sngl(b) and the real*4 products
 *    2*b*b, rho*rho in dnka/hska, the real*4 literals pi = 3.1415926535898,
 *    -2.275 and 1.0e-5).
 *  - Speed-ups (results are equal up to rounding):
 *      * varsv() (vertical wavenumbers, cosh/sinh) is evaluated once per
 *        layer and shared by the up (Dunkin) and down (Haskell) sweeps. It is
 *        specialised to the only two cases that occur (nu = sqrt(real) is
 *        purely real or purely imaginary), so no complex arithmetic and at
 *        most one exp or one sin/cos per wave type;
 *      * evalg() (E, E^-1 matrices) is evaluated once per layer in energy()
 *        instead of six times (once per intijr call), the potential
 *        coefficients and the F/G/H1/H2 functions (complex exps) once per
 *        layer instead of six times, and the six integrals are evaluated as
 *        real parts of quadratic forms e_i^T M e_j;
 *      * dead code removed: uu0, flagr, gammar, wh/hex, the unused gbr/E of
 *        the halfspace call in up(), and the O(n^2) sum() for dc/dh
 *        (replaced by a suffix sum);
 *      * complex arithmetic follows gfortran (no NaN recovery in products,
 *        Smith's algorithm for the division) without libgcc calls.
 *  - sregnpu: the group velocity kernels use the phase velocity kernels at
 *    period t in the first term (as in the fixed sregn96.f90; the original
 *    code used the module arrays, i.e. the kernels at period t2).
 *  - Quirk of the Fortran not reproduced:
 *      * dcdb of fluid layers is never set in the Fortran (whatever is left
 *        in freshly allocated memory); here it is 0.
 */
#include "sregn96.hpp"
#include "constants.hpp"

#include <Eigen/Core>
#include <cmath>

namespace {

// real*4 literals of the Fortran
constexpr double PI_F    = (double)3.1415926535898f;   // pi in sregn96/sregnpu
constexpr double EXP_RHO = (double)(-2.275f);          // density mapping
constexpr double TINY5   = (double)1.0e-5f;            // varsv thresholds
constexpr double AR      = EARTH_RADIUS;                // earth radius

/* --------------------------------------------------------------------- */
/*  minimal complex type with gfortran semantics                          */
/* --------------------------------------------------------------------- */
struct cplx {
    double re, im;
};
inline cplx operator+(cplx a, cplx b) { return {a.re + b.re, a.im + b.im}; }
inline cplx operator-(cplx a, cplx b) { return {a.re - b.re, a.im - b.im}; }
inline cplx operator-(cplx a) { return {-a.re, -a.im}; }
inline cplx operator+(cplx a, double b) { return {a.re + b, a.im}; }
inline cplx operator*(cplx a, cplx b) {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
inline cplx operator*(double s, cplx a) { return {s * a.re, s * a.im}; }
inline cplx operator*(cplx a, double s) { return {a.re * s, a.im * s}; }
inline cplx operator/(cplx a, double s) { return {a.re / s, a.im / s}; }
// Smith's algorithm, as GCC expands complex division for Fortran
inline cplx operator/(cplx a, cplx b) {
    if (std::fabs(b.re) < std::fabs(b.im)) {
        double r = b.re / b.im;
        double d = b.re * r + b.im;
        return {(a.re * r + a.im) / d, (a.im * r - a.re) / d};
    } else {
        double r = b.im / b.re;
        double d = b.im * r + b.re;
        return {(a.im * r + a.re) / d, (a.im - a.re * r) / d};
    }
}
inline cplx operator/(double a, cplx b) { return cplx{a, 0.0} / b; }
inline double cabs_(cplx a) { return std::sqrt(a.re * a.re + a.im * a.im); }
inline cplx cexp_(cplx a) {
    double e = std::exp(a.re);
    if (a.im == 0.0) return {e, 0.0};
    return {e * std::cos(a.im), e * std::sin(a.im)};
}
// sqrt(x + 0i) for real x (cdsqrt(dcmplx(x,0)))
inline cplx csqrt_real(double x) {
    if (x >= 0.0) return {std::sqrt(x), 0.0};
    return {0.0, std::sqrt(-x)};
}

/* --------------------------------------------------------------------- */
/*  functions of the energy integrals                                    */
/* --------------------------------------------------------------------- */
inline cplx ffunc(cplx nub, double dm) {
    if (cabs_(nub) < 1.0e-08) return {dm, 0.0};
    cplx argcd = nub * dm;
    cplx exqq = {0.0, 0.0};
    if (argcd.re < 40.0) exqq = cexp_(-2.0 * argcd);
    return (cplx{1.0, 0.0} - exqq) / (2.0 * nub);
}
inline cplx gfunc(cplx nub, double dm) {
    cplx argcd = nub * dm;
    if (argcd.re < 75.0) return cexp_(-argcd) * dm;
    return {0.0, 0.0};
}
inline cplx h1func(cplx nua, cplx nub, double dm) {
    cplx s = nub + nua;
    if (cabs_(s) < 1.0e-08) return {dm, 0.0};
    cplx argcd = (nua + nub) * dm;
    cplx exqq = {0.0, 0.0};
    if (argcd.re < 40.0) exqq = cexp_(-argcd);
    return (cplx{1.0, 0.0} - exqq) / s;
}
inline cplx h2func(cplx nua, cplx nub, double dm) {
    if (cabs_(nub - nua) < 1.0e-08) return {dm, 0.0};
    cplx argcd = nua * dm;
    cplx exqp = {0.0, 0.0}, exqq = {0.0, 0.0};
    if (argcd.re < 40.0) exqp = cexp_(-argcd);
    argcd = nub * dm;
    if (argcd.re < 40.0) exqq = cexp_(-argcd);
    return (exqq - exqp) / (nua - nub);
}

/* --------------------------------------------------------------------- */
/*  varsv: cosh/sinh terms of one wave type, x = wvno^2 - (omega/v)^2     */
/*  nu = sqrt(x) is purely real (x >= 0) or purely imaginary (x < 0).     */
/* --------------------------------------------------------------------- */
inline void varsv1(double x, double zd, double &cosp, double &rsinp,
                   double &sinpr, double &pex) {
    if (x >= 0.0) {
        double r = std::sqrt(x);
        double pr = r * zd;
        pex = pr;
        double pfac = (pr < 30.0) ? std::exp(-2.0 * pr) : 0.0;
        cosp = 0.5 + pfac * 0.5;
        double sre = 0.5 - pfac * 0.5;
        rsinp = r * sre;
        if (std::fabs(pr) < TINY5 && r < TINY5)
            sinpr = zd;
        else
            sinpr = sre / r;
    } else {
        double s = std::sqrt(-x);
        double pi = s * zd;
        pex = 0.0;
        double c = std::cos(pi), sn = std::sin(pi);
        cosp = c;
        rsinp = -(s * sn);
        if (s < TINY5)
            sinpr = zd;
        else
            sinpr = sn / s;
    }
}

// normalise a vector by its largest absolute element, return log(norm)
template <int N>
inline double normc(double *ee) {
    double t1 = 0.0;
    for (int i = 0; i < N; i++)
        if (std::fabs(ee[i]) > t1) t1 = std::fabs(ee[i]);
    if (t1 < 1.0e-40) t1 = 1.0;
    for (int i = 0; i < N; i++) ee[i] = ee[i] / t1;
    return std::log(t1);
}

/* --------------------------------------------------------------------- */
/*  model (RayleighWaveModel module) -- one per call                      */
/* --------------------------------------------------------------------- */
struct Model {
    enum { ZD, ZA, ZB, ZRHO, XMU, XLAM, VTP, DTP, RTP, RHOF, RHO2F, BB2F, NCOL };
    int n;
    bool allfluid;
    Eigen::ArrayXXd buf;
    Eigen::ArrayXi iwat;
    double *zd, *za, *zb, *zrho, *xmu, *xlam, *vtp, *dtp, *rtp;
    double *rhof;   // sngl(zrho)
    double *rho2f;  // sngl(zrho)**2 in real*4
    double *bb2f;   // 2*sngl(zb)*sngl(zb) in real*4

    Model(const float *thk, const float *vp, const float *vs, const float *rhom,
          int nlayer, int iflsph)
        : n(nlayer), buf(nlayer, NCOL), iwat(nlayer) {
        double *p = buf.data();
        zd = p + ZD * n;     za = p + ZA * n;     zb = p + ZB * n;
        zrho = p + ZRHO * n; xmu = p + XMU * n;   xlam = p + XLAM * n;
        vtp = p + VTP * n;   dtp = p + DTP * n;   rtp = p + RTP * n;
        rhof = p + RHOF * n; rho2f = p + RHO2F * n; bb2f = p + BB2F * n;

        for (int i = 0; i < n; i++) {
            zb[i] = vs[i];
            za[i] = vp[i];
            zrho[i] = rhom[i];
            zd[i] = thk[i];
        }
        allfluid = true;
        for (int i = 0; i < n; i++) {
            if (zb[i] > 0.0) {
                allfluid = false;
                iwat[i] = 0;
            } else {
                iwat[i] = 1;
            }
        }
        if (iflsph > 0) bldsph();

        for (int i = 0; i < n; i++) {
            xmu[i] = zrho[i] * (zb[i] * zb[i]);
            xlam[i] = zrho[i] * (za[i] * za[i]) - 2 * xmu[i];
            float rf = (float)zrho[i], bf = (float)zb[i];
            rhof[i] = rf;
            rho2f[i] = rf * rf;
            bb2f[i] = 2.0f * bf * bf;
        }
    }

    // earth flattening transformation (Rayleigh waves)
    void bldsph() {
        double dr = 0.0, r0 = AR;
        for (int i = 0; i < n; i++) {
            if (i == n - 1)
                dr = dr + 1.0;
            else
                dr = dr + zd[i];
            double r1 = AR - dr;
            double z0 = AR * std::log(AR / r0);
            double z1 = AR * std::log(AR / r1);
            double tmp = (2.0 * AR) / (r0 + r1);
            vtp[i] = tmp;
            rtp[i] = std::pow(tmp, EXP_RHO);
            dtp[i] = AR / r0;
            za[i] = za[i] * tmp;
            zb[i] = zb[i] * tmp;
            zrho[i] = zrho[i] * rtp[i];
            zd[i] = z1 - z0;
            r0 = r1;
        }
        zd[n - 1] = 0.0;
    }
};

/* --------------------------------------------------------------------- */
/*  solver workspace: eigenfunctions and phase velocity kernels for one   */
/*  (omega, wvno)                                                         */
/* --------------------------------------------------------------------- */
struct Solver {
    enum {
        CD0, CD1, CD2, CD3, CD4, VV0, VV1, VV2, VV3, EXE, EXA,
        COSP, RSINP, SINPR, COSSV, RSINSV, SINSVR, PEX, SVEX,
        XA, XB,
        UR, UZ, TZ, TR, DCDA, DCDB, DCDR, DCDH, NCOL
    };
    const Model &md;
    int n;
    Eigen::ArrayXXd buf;
    double *cd[5], *vv[4], *exe, *exa;
    double *cosp, *rsinp, *sinpr, *cossv, *rsinsv, *sinsvr, *pex, *svex;
    double *xa, *xb;  // wvno^2 - (omega/a)^2, wvno^2 - (omega/b)^2
    double *ur, *uz, *tz, *tr, *dcda, *dcdb, *dcdr, *dcdh;
    double ugr;

    explicit Solver(const Model &m) : md(m), n(m.n), buf(m.n, NCOL), ugr(0) {
        double *p = buf.data();
        for (int k = 0; k < 5; k++) cd[k] = p + (CD0 + k) * n;
        for (int k = 0; k < 4; k++) vv[k] = p + (VV0 + k) * n;
        exe = p + EXE * n;      exa = p + EXA * n;
        cosp = p + COSP * n;    rsinp = p + RSINP * n;   sinpr = p + SINPR * n;
        cossv = p + COSSV * n;  rsinsv = p + RSINSV * n; sinsvr = p + SINSVR * n;
        pex = p + PEX * n;      svex = p + SVEX * n;
        xa = p + XA * n;        xb = p + XB * n;
        ur = p + UR * n;        uz = p + UZ * n;  tz = p + TZ * n;  tr = p + TR * n;
        dcda = p + DCDA * n;    dcdb = p + DCDB * n;
        dcdr = p + DCDR * n;    dcdh = p + DCDH * n;
    }

    void solve(double omega, double wvno) {
        layer_terms(omega, wvno);
        double fr;
        up(omega, wvno, fr);
        down(omega, wvno);
        svfunc();
        energy(omega, wvno);
    }

    // per layer vertical wavenumbers and the varsv() terms
    void layer_terms(double omega, double wvno) {
        const double wvno2 = wvno * wvno;
        const int *iwat = md.iwat.data();
        for (int m = 0; m < n; m++) {
            double xka = omega / md.za[m];
            double xkb = (md.zb[m] > 0.0) ? omega / md.zb[m] : 0.0;
            xa[m] = wvno2 - xka * xka;
            xb[m] = wvno2 - xkb * xkb;
            if (m == n - 1) break;
            varsv1(xa[m], md.zd[m], cosp[m], rsinp[m], sinpr[m], pex[m]);
            if (iwat[m] == 1) {
                cossv[m] = 1.0;
                rsinsv[m] = 0.0;
                sinsvr[m] = 0.0;
                svex[m] = 0.0;
            } else {
                varsv1(xb[m], md.zd[m], cossv[m], rsinsv[m], sinsvr[m], svex[m]);
            }
        }
    }

    // Dunkin vectors from the halfspace upward
    void up(double omega, double wvno, double &fr) {
        const double wvno2 = wvno * wvno, om2 = omega * omega;
        const int *iwat = md.iwat.data();
        const int mm = n - 1;

        // halfspace (evalg, jbdry = 0): only Re(gbr) is needed
        {
            cplx ra = csqrt_real(xa[mm]), rb = csqrt_real(xb[mm]);
            double zr = md.zrho[mm];
            double g[5];
            if (iwat[mm] == 0) {
                double gam = md.zb[mm] * wvno / omega;
                gam = 2.0 * (gam * gam);
                double gamm1 = gam - 1.0;
                cplx g1 = (((zr * zr) * om2) * om2) *
                          (-((gam * gam) * ra * rb) + (wvno2 * gamm1) * gamm1);
                cplx g2 = ((-zr) * (wvno2 * ra)) * om2;
                cplx g3 = ((((-zr) * (-(gam * ra * rb) + cplx{wvno2 * gamm1, 0.0})) * om2) * wvno);
                cplx g4 = (zr * (wvno2 * rb)) * om2;
                cplx g5 = wvno2 * (cplx{wvno2, 0.0} - ra * rb);
                cplx den = (((((-zr) * zr) * om2) * om2) * wvno2) * ra * rb;
                g[0] = ((0.25 * g1) / den).re;
                g[1] = ((0.25 * g2) / den).re;
                g[2] = ((0.25 * g3) / den).re;
                g[3] = ((0.25 * g4) / den).re;
                g[4] = ((0.25 * g5) / den).re;
            } else {
                g[0] = g[1] = g[2] = g[3] = g[4] = 0.0;
                if (md.allfluid) {
                    g[0] = (0.5 / ra).re;
                    g[1] = 0.5 / (-zr * om2);
                } else {
                    g[3] = (((0.5 * zr) * om2) / ra).re;
                    g[4] = -0.5;
                }
            }
            for (int k = 0; k < 5; k++) cd[k][mm] = g[k];
            exe[mm] = 0.0;
        }

        double exsum = 0.0;
        for (int m = mm - 1; m >= 0; m--) {
            const double cp = cosp[m], rp = rsinp[m], spr = sinpr[m];
            const double cq = cossv[m], rq = rsinsv[m], sqr = sinsvr[m];
            const double rho = md.rhof[m];
            const double c0 = cd[0][m + 1], c1 = cd[1][m + 1], c2 = cd[2][m + 1],
                         c3 = cd[3][m + 1], c4 = cd[4][m + 1];
            double ee[5];
            if (iwat[m] == 1) {
                // fluid layer: ca has 9 nonzero elements
                double dfac = (pex[m] > 35.0) ? 0.0 : std::exp(-pex[m]);
                double ca12 = -rp / (rho * om2);
                double ca21 = -rho * spr * om2;
                ee[0] = c0 * cp + c1 * ca21;
                ee[1] = c0 * ca12 + c1 * cp;
                ee[2] = c2 * dfac;
                ee[3] = c3 * cp + c4 * ca21;
                ee[4] = c3 * ca12 + c4 * cp;
            } else {
                const double exa_ = pex[m] + svex[m];
                const double rho2 = md.rho2f[m];
                const double a0 = (exa_ < 60.0) ? std::exp(-exa_) : 0.0;
                const double cpcq = cp * cq;
                const double cpy = cp * sqr;
                const double cpz = cp * rq;
                const double cqw = cq * spr;
                const double cqx = cq * rp;
                const double xy = rp * sqr;
                const double xz = rp * rq;
                const double wy = spr * sqr;
                const double wz = spr * rq;
                const double gam = md.bb2f[m] * wvno2 / om2;
                const double gam2 = gam * gam;
                const double gamm1 = gam - 1.;
                const double gamm2 = gamm1 * gamm1;
                const double cqww2 = cqw * wvno2;
                const double cqxw2 = cqx / wvno2;
                const double gg1 = gam * gamm1;
                const double a0c = 2.0 * (a0 - cpcq);
                const double xz2 = xz / wvno2;
                const double gxz2 = gam * xz2;
                const double g2xz2 = gam2 * xz2;
                const double a0cgg1 = a0c * (gam + gamm1);
                const double wy2 = wy * wvno2;
                const double g2wy2 = gamm2 * wy2;
                const double g1wy2 = gamm1 * wy2;
                const double rom2 = rho * om2;

                double temp = a0c * gg1 + g2xz2 + g2wy2;
                const double ca33 = a0 + temp + temp;
                const double ca11 = cpcq - temp;
                const double ca12 = (-cqx + wvno2 * cpy) / rom2;
                temp = 0.5 * a0cgg1 + gxz2 + g1wy2;
                const double ca13 = wvno * temp / rom2;
                const double ca14 = (-cqww2 + cpz) / rom2;
                temp = wvno2 * (a0c + wy2) + xz;
                const double ca15 = -temp / (rho2 * om2 * om2);
                const double ca21 = (-gamm2 * cqw + gam2 * cpz / wvno2) * rho * om2;
                const double ca22 = cpcq;
                const double ca23 = (gamm1 * cqww2 - gam * cpz) / wvno;
                const double ca24 = -wz;
                const double ca25 = ca14;
                temp = 0.5 * a0cgg1 * gg1 + gam2 * gxz2 + gamm2 * g1wy2;
                const double ca31 = -2.0 * temp * rho * om2 / wvno;
                const double ca32 = -wvno * (gam * cqxw2 - gamm1 * cpy) * 2.0;
                const double ca34 = -2.0 * ca23;
                const double ca35 = -2.0 * ca13;
                const double ca41 = (-gam2 * cqxw2 + gamm2 * cpy) * rho * om2;
                const double ca42 = -xy;
                const double ca43 = -ca32 / 2.0;
                const double ca44 = ca22;
                const double ca45 = ca12;
                temp = gamm2 * (a0c * gam2 + g2wy2) + gam2 * g2xz2;
                const double ca51 = -rho2 * om2 * om2 * temp / wvno2;
                const double ca52 = ca41;
                const double ca53 = -ca31 / 2.0;
                const double ca54 = ca21;
                const double ca55 = ca11;

                ee[0] = c0 * ca11 + c1 * ca21 + c2 * ca31 + c3 * ca41 + c4 * ca51;
                ee[1] = c0 * ca12 + c1 * ca22 + c2 * ca32 + c3 * ca42 + c4 * ca52;
                ee[2] = c0 * ca13 + c1 * ca23 + c2 * ca33 + c3 * ca43 + c4 * ca53;
                ee[3] = c0 * ca14 + c1 * ca24 + c2 * ca34 + c3 * ca44 + c4 * ca54;
                ee[4] = c0 * ca15 + c1 * ca25 + c2 * ca35 + c3 * ca45 + c4 * ca55;
            }
            double exn = normc<5>(ee);
            exsum = exsum + pex[m] + svex[m] + exn;
            exe[m] = exsum;
            for (int k = 0; k < 5; k++) cd[k][m] = ee[k];
        }
        fr = cd[0][0];
    }

    // first column of the Haskell propagators from the surface downward
    void down(double omega, double wvno) {
        const double om2 = omega * omega, wvno2 = wvno * wvno;
        const int *iwat = md.iwat.data();
        vv[0][0] = 1.0;
        vv[1][0] = 0.0;
        vv[2][0] = 0.0;
        vv[3][0] = 0.0;
        exa[0] = 0.0;
        double exsum = 0.0;
        for (int m = 0; m < n - 1; m++) {
            const double cp = cosp[m], rp = rsinp[m], spr = sinpr[m];
            const double rho = md.rhof[m];
            const double v0 = vv[0][m], v1 = vv[1][m], v2 = vv[2][m], v3 = vv[3][m];
            double aa0[4];
            if (iwat[m] == 1) {
                double dfac = (pex[m] > 35.0) ? 0.0 : std::exp(-pex[m]);
                double aa23 = -rp / (rho * om2);
                double aa32 = -rho * om2 * spr;
                aa0[0] = dfac * v0;
                aa0[1] = cp * v1 + aa23 * v2;
                aa0[2] = aa32 * v1 + cp * v2;
                aa0[3] = dfac * v3;
            } else {
                const double dfac =
                    ((pex[m] - svex[m]) > 70.0) ? 0.0 : std::exp(svex[m] - pex[m]);
                const double cq = dfac * cossv[m];
                const double rq = dfac * rsinsv[m];
                const double sqr = dfac * sinsvr[m];
                const double gam = md.bb2f[m] * wvno2 / om2;
                const double gamm1 = gam - 1.0;
                const double rom2 = rho * om2;
                const double cpq = cp - cq;
                const double a11 = cq + gam * cpq;
                const double a12 = -wvno * gamm1 * spr + gam * rq / wvno;
                const double a13 = -wvno * cpq / rom2;
                const double a14 = (wvno2 * spr - rq) / rom2;
                const double a21 = gam * rp / wvno - wvno * gamm1 * sqr;
                const double a22 = cp - gam * cpq;
                const double a23 = (-rp + wvno2 * sqr) / rom2;
                const double a24 = -a13;
                const double a31 = rom2 * gam * gamm1 * cpq / wvno;
                const double a32 = rom2 * (-gamm1 * gamm1 * spr + gam * gam * rq / wvno2);
                const double a33 = a22;
                const double a34 = -a12;
                const double a41 = rom2 * (gam * gam * rp / wvno2 - gamm1 * gamm1 * sqr);
                const double a42 = -a31;
                const double a43 = -a21;
                const double a44 = a11;
                aa0[0] = a11 * v0 + a12 * v1 + a13 * v2 + a14 * v3;
                aa0[1] = a21 * v0 + a22 * v1 + a23 * v2 + a24 * v3;
                aa0[2] = a31 * v0 + a32 * v1 + a33 * v2 + a34 * v3;
                aa0[3] = a41 * v0 + a42 * v1 + a43 * v2 + a44 * v3;
            }
            double ex2 = normc<4>(aa0);
            exsum = exsum + pex[m] + ex2;
            exa[m + 1] = exsum;
            for (int k = 0; k < 4; k++) vv[k][m + 1] = aa0[k];
        }
    }

    // combine Haskell (down) and Dunkin (up) vectors into eigenfunctions
    void svfunc() {
        const double f1213 = -cd[1][0];
        ur[0] = cd[2][0] / cd[1][0];
        uz[0] = 1.0;
        tz[0] = 0.0;
        tr[0] = 0.0;
        const double exe1 = exe[0];
        for (int i = 1; i < n; i++) {
            const double cd1 = cd[0][i], cd2 = cd[1][i], cd3 = cd[2][i];
            const double cd4 = -cd[2][i], cd5 = cd[3][i], cd6 = cd[4][i];
            const double tz1 = -vv[3][i], tz2 = -vv[2][i];
            const double tz3 = vv[1][i], tz4 = vv[0][i];
            const double ext = exa[i] + exe[i] - exe1;
            if (ext > -80.0 && ext < 80.0) {
                const double fact = std::exp(ext);
                ur[i] = (tz2 * cd6 - tz3 * cd5 + tz4 * cd4) * fact / f1213;
                uz[i] = (-tz1 * cd6 + tz3 * cd3 - tz4 * cd2) * fact / f1213;
                tz[i] = (tz1 * cd5 - tz2 * cd3 + tz4 * cd1) * fact / f1213;
                tr[i] = (-tz1 * cd4 + tz2 * cd2 - tz3 * cd1) * fact / f1213;
            } else {
                ur[i] = uz[i] = tz[i] = tr[i] = 0.0;
            }
        }
        // fluid layers on top (if not all fluid): Ur = Tr = 0
        if (!md.allfluid) {
            const int *iwat = md.iwat.data();
            for (int i = 0; i < n && iwat[i] > 0; i++) {
                ur[i] = 0.0;
                tr[i] = 0.0;
            }
        }
    }

    // energy integrals, group velocity and phase velocity partials
    void energy(double om, double wvno) {
        const double c = om / wvno;
        const double om2 = om * om, wvno2 = wvno * wvno;
        const int *iwat = md.iwat.data();
        double sumi0 = 0.0, sumi1 = 0.0, sumi2 = 0.0, sumi3 = 0.0;

        for (int m = 0; m < n; m++) {
            const bool half = (m == n - 1);
            const double zr = md.zrho[m], dm = md.zd[m];
            const cplx ra = csqrt_real(xa[m]), rb = csqrt_real(xb[m]);
            const double rom2 = zr * om2;

            if (iwat[m] == 1) {
                // ---- fluid: 2x2 E, E^-1 (evalg)
                const cplx e11 = ra, e12 = -ra;
                const double e21 = -rom2, e22 = -rom2;
                const cplx ei21 = -0.5 / ra;
                const double ei22 = -0.5 / rom2;
                cplx km1pd = ei21 * uz[m] + cplx{ei22 * tz[m], 0.0};
                double INT11, INT22;
                if (!half) {
                    const cplx ei11 = 0.5 / ra;
                    const double ei12 = -0.5 / rom2;
                    cplx kmpu = ei11 * uz[m + 1] + cplx{ei12 * tz[m + 1], 0.0};
                    cplx FA = ffunc(ra, dm), GA = gfunc(ra, dm);
                    cplx M11 = kmpu * kmpu * FA;
                    cplx M12 = kmpu * km1pd * GA;
                    cplx M22 = km1pd * km1pd * FA;
                    INT11 = (e11 * e11 * M11 + (e11 * e12 + e12 * e11) * M12 +
                             e12 * e12 * M22).re;
                    INT22 = (e21 * e21 * M11 + (2.0 * e21 * e22) * M12 +
                             e22 * e22 * M22).re;
                } else {
                    cplx M22 = km1pd * km1pd / (2.0 * ra);
                    INT11 = (e12 * e12 * M22).re;
                    INT22 = (e22 * e22 * M22).re;
                }
                // getmat
                const double ah = md.za[m], av = md.za[m], rho = zr, eta = 1.0;
                const double TA = zr * md.za[m] * md.za[m];
                const double TC = TA, TF = TA;
                const double a12 = -(wvno * wvno - om * om / (ah * ah)) / (rho * om * om);

                const double wro = wvno / (rho * om2);
                const double URUR = INT22 * (wro * wro);
                const double UZUZ = INT11;
                const double URDUZ = -wro * a12 * INT22;
                const double DUZDUZ = a12 * a12 * INT22;
                sumi0 = sumi0 + rho * (URUR + UZUZ);
                sumi1 = sumi1 + TA * URUR;
                sumi2 = sumi2 - TF * URDUZ;
                sumi3 = sumi3 + TC * DUZDUZ;
                const double facah = rho * ah * (URUR - 2. * eta * URDUZ / wvno);
                const double facav = rho * av * DUZDUZ / wvno2;
                dcda[m] = facah + facav;
                dcdb[m] = 0.0;
                const double facr = -0.5 * c * c * (URUR + UZUZ);
                dcdr[m] = 0.5 * (av * facav + ah * facah) / rho + facr;
                ur[m] = -wvno * tz[m] / (rho * om2);
            } else {
                // ---- solid: 4x4 E, E^-1 (evalg)
                double gam = md.zb[m] * wvno / om;
                gam = 2.0 * (gam * gam);
                const double gamm1 = gam - 1.0;
                const double rg1 = rom2 * gamm1;
                const double rgam = rom2 * gam;
                cplx E[4][4];
                E[0][0] = {wvno, 0.0}; E[0][1] = rb;  E[0][2] = {wvno, 0.0}; E[0][3] = -rb;
                E[1][0] = ra;  E[1][1] = {wvno, 0.0}; E[1][2] = -ra; E[1][3] = {wvno, 0.0};
                const cplx e32 = rgam * rb / wvno, e41 = rgam * ra / wvno;
                E[2][0] = {rg1, 0.0}; E[2][1] = e32;  E[2][2] = {rg1, 0.0}; E[2][3] = -e32;
                E[3][0] = e41;  E[3][1] = {rg1, 0.0}; E[3][2] = -e41; E[3][3] = {rg1, 0.0};

                const double hg = 0.5 * gam / wvno;
                const double hr = -0.5 / rom2;
                const cplx i12 = (-0.5 * gamm1) / ra;
                const cplx i14 = (0.5 * wvno) / (rom2 * ra);
                const cplx i21 = (-0.5 * gamm1) / rb;
                const cplx i23 = (0.5 * wvno) / (rom2 * rb);

                // potential coefficients
                const double u0 = ur[m], u1 = uz[m], u2 = tz[m], u3 = tr[m];
                // km1pd = Einv(3,:) . v(m), km1sd = Einv(4,:) . v(m)
                const cplx km1pd = cplx{hg * u0, 0.0} + (-i12) * u1 +
                                   cplx{hr * u2, 0.0} + (-i14) * u3;
                const cplx km1sd = (-i21) * u0 + cplx{hg * u1, 0.0} +
                                   (-i23) * u2 + cplx{hr * u3, 0.0};
                cplx M[4][4];
                if (!half) {
                    const double w0 = ur[m + 1], w1 = uz[m + 1], w2 = tz[m + 1],
                                 w3 = tr[m + 1];
                    const cplx kmpu = cplx{hg * w0, 0.0} + i12 * w1 +
                                      cplx{hr * w2, 0.0} + i14 * w3;
                    const cplx kmsu = i21 * w0 + cplx{hg * w1, 0.0} + i23 * w2 +
                                      cplx{hr * w3, 0.0};
                    const cplx FA = ffunc(ra, dm), GA = gfunc(ra, dm);
                    const cplx FB = ffunc(rb, dm), GB = gfunc(rb, dm);
                    const cplx H1 = h1func(ra, rb, dm), H2 = h2func(ra, rb, dm);
                    M[0][0] = kmpu * kmpu * FA;
                    M[2][2] = km1pd * km1pd * FA;
                    M[1][1] = kmsu * kmsu * FB;
                    M[3][3] = km1sd * km1sd * FB;
                    M[0][1] = M[1][0] = H1 * (kmpu * kmsu);
                    M[2][3] = M[3][2] = H1 * (km1pd * km1sd);
                    M[0][3] = M[3][0] = H2 * (kmpu * km1sd);
                    M[1][2] = M[2][1] = H2 * (km1pd * kmsu);
                    M[0][2] = M[2][0] = GA * (kmpu * km1pd);
                    M[1][3] = M[3][1] = GB * (kmsu * km1sd);
                } else {
                    const cplx z = {0.0, 0.0};
                    for (int k = 0; k < 4; k++)
                        for (int l = 0; l < 4; l++) M[k][l] = z;
                    M[2][2] = km1pd * km1pd / (2.0 * ra);
                    M[2][3] = M[3][2] = km1pd * km1sd / (ra + rb);
                    M[3][3] = km1sd * km1sd / (2.0 * rb);
                }
                // w_j = M e_j ; INT_ij = Re(e_i . w_j)
                cplx w[4][4];
                for (int j = 0; j < 4; j++)
                    for (int k = 0; k < 4; k++)
                        w[j][k] = M[k][0] * E[j][0] + M[k][1] * E[j][1] +
                                  M[k][2] * E[j][2] + M[k][3] * E[j][3];
                auto dotre = [&](int i, int j) {
                    double s = 0.0;
                    for (int k = 0; k < 4; k++)
                        s += E[i][k].re * w[j][k].re - E[i][k].im * w[j][k].im;
                    return s;
                };
                const double INT11 = dotre(0, 0), INT13 = dotre(0, 2);
                const double INT22 = dotre(1, 1), INT24 = dotre(1, 3);
                const double INT33 = dotre(2, 2), INT44 = dotre(3, 3);

                // getmat
                const double ah = md.za[m], av = md.za[m];
                const double bv = md.zb[m];
                const double rho = zr, eta = 1.0;
                const double TL = zr * md.zb[m] * md.zb[m];
                const double TN = TL;
                const double TA = zr * md.za[m] * md.za[m];
                const double TC = TA;
                const double TF = TA - 2. * TN;
                const double a12 = -wvno;
                const double a14 = 1.0 / TL;
                const double a21 = wvno * TF / TC;
                const double a23 = 1.0 / TC;

                const double URUR = INT11;
                const double UZUZ = INT22;
                const double DURDUR =
                    a12 * a12 * INT22 + 2. * a12 * a14 * INT24 + a14 * a14 * INT44;
                const double DUZDUZ =
                    a21 * a21 * INT11 + 2. * a21 * a23 * INT13 + a23 * a23 * INT33;
                const double URDUZ = a21 * INT11 + a23 * INT13;
                const double UZDUR = a12 * INT22 + a14 * INT24;
                sumi0 = sumi0 + rho * (URUR + UZUZ);
                sumi1 = sumi1 + TL * UZUZ + TA * URUR;
                sumi2 = sumi2 + TL * UZDUR - TF * URDUZ;
                sumi3 = sumi3 + TL * DURDUR + TC * DUZDUZ;
                const double facah = rho * ah * (URUR - 2. * eta * URDUZ / wvno);
                const double facav = rho * av * DUZDUZ / wvno2;
                const double facbv = rho * bv *
                    (UZUZ + 2. * UZDUR / wvno + DURDUR / wvno2 + 4. * eta * URDUZ / wvno);
                dcda[m] = facah + facav;
                dcdb[m] = facbv;
                const double facr = -0.5 * c * c * (URUR + UZUZ);
                dcdr[m] = 0.5 * (av * facav + ah * facah + bv * facbv) / rho + facr;
            }
        }
        (void)sumi3;

        ugr = (wvno * sumi1 + sumi2) / (om * sumi0);
        const double are = wvno / (2.0 * om * ugr * sumi0);
        const double fac = are * c / wvno2;
        const double us0 = ugr * sumi0;
        for (int m = 0; m < n; m++) {
            dcda[m] = dcda[m] / us0;
            dcdb[m] = dcdb[m] / us0;
            dcdr[m] = dcdr[m] / us0;
        }
        getdcdh(om2, wvno, wvno2, fac);
    }

    // dc/dh at the layer boundaries (moving boundary m down)
    void getdcdh(double om2, double wvno, double wvno2, double fac) {
        const int *iwat = md.iwat.data();
        const double *xmu = md.xmu, *xlam = md.xlam, *zrho = md.zrho;
        for (int m = 0; m < n; m++) {
            const double tuz = uz[m], ttz = tz[m], ttr = tr[m];
            const double tur = (iwat[m] == 1) ? -wvno * ttz / (zrho[m] * om2) : ur[m];
            double gfac1, gfac2, gfac3, gfac4, gfac5, gfac6;
            if (m == 0) {
                const double drho = zrho[0], dmu = xmu[0], dlm = xlam[0];
                const double dl2mu = dlm + dmu + dmu;
                const double xl2mp = xlam[m] + xmu[m] + xmu[m];
                const double duzdzp = (ttz + wvno * xlam[m] * tur) / xl2mp;
                const double durdzp =
                    (iwat[m] == 1) ? wvno * tuz : (ttr / xmu[m]) - wvno * tuz;
                const double drur2 = tur * tur * drho;
                const double dlur2 = tur * tur * dl2mu;
                gfac1 = om2 * drho * (tuz * tuz);
                gfac2 = om2 * drur2;
                gfac3 = -wvno2 * dmu * (tuz * tuz);
                gfac4 = -wvno2 * dlur2;
                gfac5 = xl2mp * (duzdzp * duzdzp);
                gfac6 = xmu[m] * (durdzp * durdzp);
            } else {
                const double drho = zrho[m] - zrho[m - 1];
                const double dmu = xmu[m] - xmu[m - 1];
                const double dlm = xlam[m] - xlam[m - 1];
                const double dl2mu = dlm + dmu + dmu;
                const double xl2mp = xlam[m] + xmu[m] + xmu[m];
                const double xl2mm = xlam[m - 1] + xmu[m - 1] + xmu[m - 1];
                const double duzdzp = (ttz + wvno * xlam[m] * tur) / xl2mp;
                const double durdzp =
                    (xmu[m] == 0.0) ? wvno * tuz : (ttr / xmu[m]) - wvno * tuz;
                const double durdzm =
                    (xmu[m - 1] == 0.0) ? wvno * tuz : (ttr / xmu[m - 1]) - wvno * tuz;
                double drur2, dlur2, duzdzm;
                if (iwat[m - 1] == 1 && iwat[m] == 0) {
                    const double URB = -wvno * tz[m] / (zrho[m - 1] * om2);
                    drur2 = tur * tur * zrho[m] - URB * URB * zrho[m - 1];
                    dlur2 = tur * tur * xl2mp - URB * URB * xl2mm;
                    duzdzm = (ttz + wvno * xlam[m - 1] * URB) / xlam[m - 1];
                } else if (iwat[m - 1] == 1 && iwat[m] == 1) {
                    const double URB = -wvno * tz[m] / (zrho[m - 1] * om2);
                    drur2 = tur * tur * zrho[m] - URB * URB * zrho[m - 1];
                    dlur2 = tur * tur * xl2mp - URB * URB * xl2mm;
                    duzdzm = (ttz + wvno * xlam[m - 1] * URB) / xl2mm;
                } else {
                    drur2 = tur * tur * drho;
                    dlur2 = tur * tur * dl2mu;
                    duzdzm = (ttz + wvno * xlam[m - 1] * tur) / xl2mm;
                }
                gfac1 = om2 * drho * (tuz * tuz);
                gfac2 = om2 * drur2;
                gfac3 = -wvno2 * dmu * (tuz * tuz);
                gfac4 = -wvno2 * dlur2;
                gfac5 = xl2mp * (duzdzp * duzdzp) - xl2mm * (duzdzm * duzdzm);
                gfac6 = xmu[m] * (durdzp * durdzp) - xmu[m - 1] * (durdzm * durdzm);
            }
            double dfac = fac * (gfac1 + gfac2 + gfac3 + gfac4 + gfac5 + gfac6);
            if (std::fabs(dfac) < 1.0e-38) dfac = 0.0;
            dcdh[m] = dfac;
        }
    }
};

// dc/dz (boundary) -> dc/dthk : x(i) = sum_{k>i} x(k), x(n) = 0
inline void boundary_to_thickness(double *x, int n) {
    double s = 0.0;
    for (int i = n - 1; i >= 0; i--) {
        double xi = x[i];
        x[i] = s;
        s += xi;
    }
}

}  // namespace

/* ===================================================================== */
/*  public entry points (same arguments as the Fortran sregn96_/sregnpu_) */
/* ===================================================================== */
extern "C" void
sregn96_cpp(const float *thk, const float *vp, const float *vs, const float *rhom,
            int nlayer, const double *t, double *cp, double *cg, double *dispu,
            double *dispw, double *stressu, double *stressw, double *dc2da,
            double *dc2db, double *dc2dh, double *dc2dr, int iflsph) {
    if (nlayer <= 0) return;
    const int n = nlayer;
    Model md(thk, vp, vs, rhom, n, iflsph);
    Solver s(md);

    const double twopi = 2.0 * PI_F;
    const double omega = twopi / (*t);
    double c = *cp;
    const double wvno = omega / c;
    s.solve(omega, wvno);
    double ugr = s.ugr;

    if (std::fabs(c) < 1.0e-36) c = 0.0;
    if (std::fabs(ugr) < 1.0e-36) ugr = 0.0;

    double csph = c, usph = ugr;
    if (iflsph > 0) {
        // sprayl
        const double q = c / (2. * AR * omega);
        const double tm = std::sqrt(1. + q * q);
        const double tm3 = tm * tm * tm;
        for (int i = 0; i < n; i++) {
            s.dcda[i] = s.dcda[i] * md.vtp[i] / tm3;
            s.dcdb[i] = s.dcdb[i] * md.vtp[i] / tm3;
            s.dcdh[i] = s.dcdh[i] * md.dtp[i] / tm3;
            s.dcdr[i] = s.dcdr[i] * md.rtp[i] / tm3;
        }
        usph = ugr * tm;
        csph = c / tm;
    }
    boundary_to_thickness(s.dcdh, n);

    for (int i = 0; i < n; i++) {
        dc2da[i] = s.dcda[i];
        dc2db[i] = s.dcdb[i];
        dc2dr[i] = s.dcdr[i];
        dc2dh[i] = s.dcdh[i];
        dispu[i] = s.ur[i];
        dispw[i] = s.uz[i];
        stressu[i] = s.tr[i];
        stressw[i] = s.tz[i];
    }
    *cp = csph;
    *cg = usph;
}

extern "C" void
sregnpu_cpp(const float *thk, const float *vp, const float *vs, const float *rhom,
            int nlayer, const double *t, double *cp, double *cg, double *dispu,
            double *dispw, double *stressu, double *stressw, double *t1,
            double *cp1, double *t2, double *cp2, double *dc2da, double *dc2db,
            double *dc2dh, double *dc2dr, double *du2da, double *du2db,
            double *du2dh, double *du2dr, int iflsph) {
    if (nlayer <= 0) return;
    const int n = nlayer;
    Model md(thk, vp, vs, rhom, n, iflsph);
    Solver s(md);
    Eigen::ArrayXXd k1(n, 4);  // kernels at period t1
    const double twopi = 2.0 * PI_F;

    // period t
    double omega = twopi / (*t);
    s.solve(omega, omega / (*cp));
    *cg = s.ugr;
    for (int i = 0; i < n; i++) {
        dc2da[i] = s.dcda[i];
        dc2db[i] = s.dcdb[i];
        dc2dr[i] = s.dcdr[i];
        dc2dh[i] = s.dcdh[i];
        dispu[i] = s.ur[i];
        dispw[i] = s.uz[i];
        stressu[i] = s.tr[i];
        stressw[i] = s.tz[i];
    }

    // period t1
    omega = twopi / (*t1);
    s.solve(omega, omega / (*cp1));
    for (int i = 0; i < n; i++) {
        k1(i, 0) = s.dcda[i];
        k1(i, 1) = s.dcdb[i];
        k1(i, 2) = s.dcdr[i];
        k1(i, 3) = s.dcdh[i];
    }

    // period t2 (results stay in s)
    omega = twopi / (*t2);
    s.solve(omega, omega / (*cp2));

    // group velocity kernels (flat):
    //   du/dm = U/c (2 - U/c) dc/dm(t) - (U/c)^2 t (dc/dm(t2) - dc/dm(t1)) / (t2 - t1)
    const double uc1 = (*cg) / (*cp);
    const double fa = uc1 * (2.0 - uc1);
    const double fb = uc1 * uc1 * (*t);
    const double dt = (*t2) - (*t1);
    const double *a1 = &k1(0, 0), *b1 = &k1(0, 1), *r1 = &k1(0, 2), *h1 = &k1(0, 3);
    for (int i = 0; i < n; i++) {
        du2da[i] = fa * dc2da[i] - fb * (s.dcda[i] - a1[i]) / dt;
        du2db[i] = fa * dc2db[i] - fb * (s.dcdb[i] - b1[i]) / dt;
        du2dr[i] = fa * dc2dr[i] - fb * (s.dcdr[i] - r1[i]) / dt;
        du2dh[i] = fa * dc2dh[i] - fb * (s.dcdh[i] - h1[i]) / dt;
    }

    if (iflsph > 0) {
        omega = twopi / (*t);
        const double q = (*cp) / (2. * AR * omega);
        const double tm = std::sqrt(1. + q * q);
        const double q1 = 0.5 / (AR * omega);
        const double tm1 = q1 * q1 / tm;
        const double tm3 = tm * tm * tm;
        const double cgcp = (*cg) * (*cp);
        for (int i = 0; i < n; i++) {
            du2da[i] = (tm * du2da[i] + cgcp * dc2da[i] * tm1) * md.vtp[i];
            du2db[i] = (tm * du2db[i] + cgcp * dc2db[i] * tm1) * md.vtp[i];
            du2dr[i] = (tm * du2dr[i] + cgcp * dc2dr[i] * tm1) * md.rtp[i];
            du2dh[i] = (tm * du2dh[i] + cgcp * dc2dh[i] * tm1) * md.dtp[i];
            dc2da[i] = dc2da[i] / tm3 * md.vtp[i];
            dc2db[i] = dc2db[i] / tm3 * md.vtp[i];
            dc2dr[i] = dc2dr[i] / tm3 * md.rtp[i];
            dc2dh[i] = dc2dh[i] / tm3 * md.dtp[i];
        }
        *cp = (*cp) / tm;
        *cg = (*cg) * tm;
    }

    boundary_to_thickness(dc2dh, n);
    boundary_to_thickness(du2dh, n);
}
