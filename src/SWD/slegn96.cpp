/**
 * C++ port of slegn96.f90 (Computer Programs in Seismology, R. B. Herrmann,
 * C. Y. Wang, D. R. Russell; Fortran 90 version by N. Du).
 *
 * Love-wave eigenfunctions, group velocity and phase / group velocity
 * sensitivity kernels for a layered (flat or spherical) earth model.
 *
 * Design notes
 * ------------
 *  - Thread safe: no static / global state. The Fortran module variables of
 *    LoveWaveModel live in a per-call workspace (one Eigen array).
 *  - Same algorithm (Haskell propagator from the bottom up, analytic energy
 *    integrals) and same precision of every variable as the Fortran
 *    (including the single precision value of pi used there). Results agree
 *    with the Fortran to ~1e-12 relative (not bit-for-bit), see the test
 *    harness.
 *  - Speed-ups:
 *      * per layer, the vertical wavenumber and the trigonometric /
 *        exponential functions are evaluated once per frequency and shared by
 *        the propagation (up), the eigenfunction scaling (shfunc) and the
 *        energy integrals (energy); Fortran evaluates them 2-3 times
 *        (sin, cos, cexp, cexp, log, exp per layer), here sincos or exp plus
 *        one exp for the scaling;
 *      * the per-layer normalisation of the propagated eigenfunctions uses
 *        exact powers of two (frexp/ldexp) instead of log(rr) and a division;
 *      * the complex arithmetic of energy() is written out in real
 *        arithmetic (nu is either real or purely imaginary);
 *      * dead computations removed (source/receiver eigenfunctions, flagr,
 *        sumi2, cg at t1/t2, the period equation value);
 *      * the O(n^2) suffix sums for dc/dthk are O(n).
 *  - Quirks of the original that are kept on purpose (outputs identical):
 *      * slegn96_: "stress" returns the displacement eigenfunction (uu), not
 *        the stress (tt). slegnpu_ returns tt.
 *      * pi = 3.1415927410125732 (single precision literal in the Fortran).
 *  - Bug fixed (also fixed in slegn96.f90 / sregn96.f90): slegnpu used the
 *    phase-velocity kernels of period t2 instead of t in the term
 *    uc1*(2-uc1)*dc/dm of the group-velocity kernels (0.1-3% error).
 *  - Fortran undefined behaviour that is NOT reproduced: for water layers
 *    (vs = 0) the Fortran leaves uu, tt and exl uninitialised; here they are
 *    0, so with a water layer on top the displacement is normalised by its
 *    largest absolute value in the solid part. The kernels and group
 *    velocity are independent of that normalisation.
 */
#include "SWD/slegn96.hpp"
#include "constants.hpp"

#include <Eigen/Core>
#include <cmath>

namespace {

// Fortran: real(c_double),PARAMETER :: pi = 3.1415926535898  (real*4 literal)
constexpr double PI_F = static_cast<double>(3.1415926535898f);
constexpr double LN2 = 0.693147180559945309417232121458176568;

// column indices into the per-call workspace
enum Col {
    ZD = 0, ZB, ZRHO, XMU, TN, VS2, INVMU, VTP, DTP, RTP,  // model
    RB, SQ, CQ, EXL,                                        // per frequency
    UU, TT, DCDB, DCDR, DCDH,                               // results at t
    DB1, DR1, DH1, DB2, DR2, DH2,                           // t1, t2 (slegnpu)
    NCOL
};

struct LoveModel {
    int n;
    const double *zd, *zb, *zrho, *xmu, *tn, *vs2, *invmu;
    const int *iwat;
};

struct LoveWork {
    // scratch
    double *rb, *sq, *cq, *exl;
    int *kind;  // 0: c < vs (wvno<xkb), 1: c == vs, 2: c > vs
};

/**
 * copy the model, apply the earth flattening transform (bldsph) if needed and
 * compute the per-layer constants
 * @param wat_eq0 true: water if vs == 0 (slegn96), false: water if !(vs > 0)
 */
void build_model(const float *thk, const float *vs, const float *rhom, int n,
                 int iflsph, bool wat_eq0, Eigen::ArrayXXd &buf,
                 Eigen::ArrayXi &iwat) {
    double *zd = &buf(0, ZD), *zb = &buf(0, ZB), *zrho = &buf(0, ZRHO);
    int *iw = iwat.data();
    for (int i = 0; i < n; i++) {
        zb[i] = vs[i];
        zrho[i] = rhom[i];
        zd[i] = thk[i];
        if (wat_eq0) iw[i] = (zb[i] == 0.0) ? 1 : 0;
        else         iw[i] = (zb[i] > 0.0) ? 0 : 1;
    }
    if (iflsph > 0) {
        double *vtp = &buf(0, VTP), *dtp = &buf(0, DTP), *rtp = &buf(0, RTP);
        const double ar = EARTH_RADIUS;
        double dr = 0.0, r0 = ar;
        zd[n - 1] = 1.0;
        for (int i = 0; i < n; i++) {
            dr += zd[i];
            const double r1 = ar - dr;
            const double z0 = ar * std::log(ar / r0);
            const double z1 = ar * std::log(ar / r1);
            dtp[i] = ar / r0;
            const double tmp = (2.0 * ar) / (r0 + r1);
            vtp[i] = tmp;
            const double t2 = tmp * tmp, t4 = t2 * t2;
            rtp[i] = 1.0 / (t4 * tmp);
            zb[i] = zb[i] * tmp;
            zrho[i] = zrho[i] * rtp[i];
            zd[i] = z1 - z0;
            r0 = r1;
        }
        zd[n - 1] = 0.0;
    }
    double *xmu = &buf(0, XMU), *tn = &buf(0, TN), *vs2 = &buf(0, VS2),
           *invmu = &buf(0, INVMU);
    for (int i = 0; i < n; i++) {
        vs2[i] = zb[i] * zb[i];
        xmu[i] = zrho[i] * vs2[i];
        tn[i] = (zrho[i] * zb[i]) * zb[i];
        invmu[i] = 1.0 / xmu[i];
    }
}

/**
 * shfunc + energy of the Fortran for one (omega, wvno):
 * eigenfunctions uu, tt (normalised so that uu(1) = 1) and flat-earth phase
 * velocity kernels dcdb, dcdr, dcdh (dc/dz form, before the summation to
 * dc/dthk). Returns the group velocity ugr.
 * uu/tt may be nullptr-free scratch; all arrays have length n.
 */
double love_eval(const LoveModel &m, const LoveWork &w, double omega,
                 double wvno, double *uu, double *tt, double *dcdb,
                 double *dcdr, double *dcdh) {
    const int n = m.n;
    const int *iwat = m.iwat;
    const double *zb = m.zb, *zd = m.zd, *xmu = m.xmu, *tn = m.tn;
    double *rb = w.rb, *sq = w.sq, *cq = w.cq, *exl = w.exl;
    int *kind = w.kind;

    // ---- vertical wavenumbers and trig/exp functions (varl) ----------
    for (int k = 0; k < n; k++) {
        if (iwat[k] != 0) continue;
        const double xkb = omega / zb[k];
        const double wvnop = wvno + xkb;
        const double wvnom = std::fabs(wvno - xkb);
        const double r = std::sqrt(wvnop * wvnom);
        rb[k] = r;
        if (k == n - 1) {               // halfspace: only rb is used
            kind[k] = (wvno < xkb) ? 0 : 2;
            continue;
        }
        const double q = r * zd[k];
        if (wvno < xkb) {
            kind[k] = 0;
            double s, c;
            s = std::sin(q);
            c = std::cos(q);
            sq[k] = s;
            cq[k] = c;
        } else if (wvno == xkb) {
            kind[k] = 1;
        } else {
            kind[k] = 2;
            sq[k] = std::exp(-q);       // exp(-q), exp(-2q) = sq^2
        }
    }

    // ---- up: propagate from the halfspace to the surface -------------
    {
        const int k = n - 1;
        uu[k] = 1.0;
        tt[k] = (zb[k] > 0.01) ? -xmu[k] * rb[k] : 0.0;
        exl[k] = 0.0;
    }
    for (int k = n - 2; k >= 0; k--) {
        if (iwat[k] != 0) {
            uu[k] = 0.0; tt[k] = 0.0; exl[k] = 0.0;
            continue;
        }
        const double dpth = zd[k], r = rb[k], mu = tn[k];
        double cosq, yl, zl, eexl = 0.0;
        if (kind[k] == 0) {
            const double s = sq[k];
            yl = s / r;
            zl = -r * s;
            cosq = cq[k];
        } else if (kind[k] == 1) {
            cosq = 1.0;
            yl = dpth;
            zl = 0.0;
        } else {
            const double q = r * dpth;
            eexl = q;
            const double fac = (q < 18.0) ? sq[k] * sq[k] : 0.0;
            cosq = (1.0 + fac) * 0.5;
            const double sinq = (1.0 - fac) * 0.5;
            yl = sinq / r;
            zl = r * sinq;
        }
        const double a12 = -(yl / mu), a21 = -(zl * mu);
        const double u1 = uu[k + 1], t1 = tt[k + 1];
        const double amp0 = cosq * u1 + a12 * t1;
        const double str0 = a21 * u1 + cosq * t1;
        double rr = std::fabs(amp0);
        const double ss = std::fabs(str0);
        if (ss > rr) rr = ss;
        int e = 0;
        if (!(rr < 1.0e-30)) std::frexp(rr, &e);
        // normalise by 2^e (exact) instead of rr; exponent kept in exl
        uu[k] = std::ldexp(amp0, -e);
        tt[k] = std::ldexp(str0, -e);
        exl[k] = e * LN2 + eexl;
    }

    // ---- shfunc: undo the extended floating point, normalise ---------
    {
        double ext = 0.0;
        double umax = uu[0];
        tt[0] = 0.0;
        for (int k = 1; k < n; k++) {
            if (iwat[k] == 0) {
                ext += exl[k - 1];
                const double fact = (ext < 80.0) ? std::exp(-ext) : 0.0;
                uu[k] *= fact;
                tt[k] *= fact;
            } else {
                uu[k] = 0.0;
                tt[k] = 0.0;
            }
            if (std::fabs(uu[k]) > std::fabs(umax)) umax = uu[k];
        }
        if (uu[0] != 0.0) umax = uu[0];
        if (std::fabs(umax) > 0.0) {
            for (int k = 0; k < n; k++) {
                if (iwat[k] == 0) {
                    uu[k] /= umax;
                    tt[k] /= umax;
                }
            }
        }
    }

    // ---- energy integrals and kernels --------------------------------
    const double c = omega / wvno;
    const double omega2 = omega * omega;
    const double wvno2 = wvno * wvno;
    const double hw = 0.5 / wvno;
    const double c3h = 0.5 * c;
    const double cc = c * c;
    double sumi0 = 0.0, sumi1 = 0.0;
    for (int k = 0; k < n; k++) {
        if (iwat[k] != 0) {
            dcdb[k] = 0.0;
            dcdr[k] = 0.0;
            continue;
        }
        const double drho = m.zrho[k];
        double r = rb[k];
        double upup, dupdup;
        if (k == n - 1) {
            if (r < 1.0e-10) r = 1.0e-10;
            upup = (0.5 / r) * uu[k] * uu[k];
            dupdup = (0.5 * r) * uu[k] * uu[k];
        } else {
            const double dpth = zd[k];
            int kd = kind[k];
            double s = sq[k], co = cq[k];
            if (r < 1.0e-10) {          // safety, recompute with clamped rb
                r = 1.0e-10;
                const double q = r * dpth;
                if (kd == 0) { s = std::sin(q); co = std::cos(q); }
                else         { s = std::exp(-q); kd = 2; }
            }
            const double q = r * dpth;
            const double y = 0.5 / (wvno * (xmu[k] * r));
            const double uk = uu[k], uk1 = uu[k + 1];
            const double tk = tt[k], tk1 = tt[k + 1];
            if (kd == 0) {
                // nub = i*rb : kmup = A1 - i B1, km1dn = A0 + i B0
                const double A1 = hw * uk1, B1 = y * tk1;
                const double A0 = hw * uk, B0 = y * tk;
                const double r2 = 2.0 * r;
                const double fr = (2.0 * s * co) / r2;     // sin(2q)/(2rb)
                const double fi = -(2.0 * s * s) / r2;     // -(1-cos2q)/(2rb)
                const double Sr = wvno2 * ((A1 * A1 - B1 * B1) + (A0 * A0 - B0 * B0));
                const double Si = wvno2 * (2.0 * (A0 * B0 - A1 * B1));
                const double f1r = fr * Sr - fi * Si;
                const double gw = 2.0 * wvno2 * dpth;
                const double Gr = gw * co, Gi = -gw * s;
                const double Hr = Gr * A1 + Gi * B1;
                const double Hi = Gi * A1 - Gr * B1;
                const double f2r = Hr * A0 - Hi * B0;
                upup = f1r + f2r;
                dupdup = -(r * r) * (f1r - f2r);
            } else {
                // nub = rb (real)
                const double kmup = hw * uk1 + y * tk1;
                const double km1dn = hw * uk - y * tk;
                double e1 = 0.0, e2 = 0.0;
                if (kd == 2) e1 = s;
                else         e1 = std::exp(-q);   // wvno == xkb (rare)
                if (q < 40.0) e2 = e1 * e1;
                const double f = (1.0 - e2) / (2.0 * r);
                const double g = (q < 75.0) ? dpth * e1 : 0.0;
                const double f1 = f * (wvno2 * (kmup * kmup + km1dn * km1dn));
                const double f2 = g * (2.0 * wvno2) * kmup * km1dn;
                upup = f1 + f2;
                dupdup = (r * r) * (f1 - f2);
            }
        }
        sumi0 += drho * upup;
        sumi1 += tn[k] * upup;
        const double cr = (c * drho) * zb[k];
        dcdb[k] = cr * upup + (cr * dupdup) / wvno2;
        dcdr[k] = c3h * (-(cc * upup) + m.vs2[k] * upup +
                         (m.vs2[k] * dupdup) / wvno2);
    }
    for (int k = 0; k < n; k++) {
        if (iwat[k] == 0) {
            dcdb[k] /= sumi1;
            dcdr[k] /= sumi1;
        }
    }
    const double ugr = sumi1 / (c * sumi0);
    const double ale = 0.5 / sumi1;

    // partial with respect to layer thickness (interface depth)
    const double fac = ale * c / wvno2;
    bool first = true;
    for (int k = 0; k < n; k++) {
        if (iwat[k] != 0) { dcdh[k] = 0.0; continue; }
        double drho, dmu, dvdz;
        if (first) {
            drho = m.zrho[k];
            dmu = xmu[k];
            dvdz = 0.0;
            first = false;
        } else {
            drho = m.zrho[k] - m.zrho[k - 1];
            dmu = xmu[k] - xmu[k - 1];
            dvdz = tt[k] * tt[k] * (m.invmu[k] - m.invmu[k - 1]);
        }
        const double dfac = fac * (uu[k] * uu[k] * (omega2 * drho - wvno2 * dmu) + dvdz);
        dcdh[k] = (std::fabs(dfac) < 1.0e-38) ? 0.0 : dfac;
    }
    return ugr;
}

// out[i] = sum(in[i+1:n]), out[n-1] = 0   (in may alias out)
inline void suffix_sum(const double *in, double *out, int n) {
    double s = 0.0;
    for (int i = n - 1; i >= 0; i--) {
        const double v = in[i];
        out[i] = s;
        s += v;
    }
}

struct Workspace {
    Eigen::ArrayXXd buf;
    Eigen::ArrayXi iwat, kind;
    LoveModel m;
    LoveWork w;
    Workspace(int n) : buf(n, NCOL), iwat(n), kind(n) {}
    void bind(int n) {
        m.n = n;
        m.zd = &buf(0, ZD); m.zb = &buf(0, ZB); m.zrho = &buf(0, ZRHO);
        m.xmu = &buf(0, XMU); m.tn = &buf(0, TN); m.vs2 = &buf(0, VS2);
        m.invmu = &buf(0, INVMU); m.iwat = iwat.data();
        w.rb = &buf(0, RB); w.sq = &buf(0, SQ); w.cq = &buf(0, CQ);
        w.exl = &buf(0, EXL); w.kind = kind.data();
    }
    double *col(int j) { return &buf(0, j); }
};

} // namespace

extern "C" void
slegn96_cpp(const float *thk, const float *vs, const float *rhom, int nlayer,
            const double *t, double *cp, double *cg, double *disp,
            double *stress, double *dc2db, double *dc2dh, double *dc2dr,
            int iflsph) {
    const int n = nlayer;
    Workspace ws(n);
    build_model(thk, vs, rhom, n, iflsph, true, ws.buf, ws.iwat);
    ws.bind(n);

    const double twopi = 2.0 * PI_F;
    const double omega = twopi / *t;
    const double c = *cp;
    const double wvno = omega / c;
    double *uu = ws.col(UU), *tt = ws.col(TT);
    double *dcdb = ws.col(DCDB), *dcdr = ws.col(DCDR), *dcdh = ws.col(DCDH);
    const double ugr = love_eval(ws.m, ws.w, omega, wvno, uu, tt, dcdb, dcdr, dcdh);

    double csph = c, usph = ugr;
    if (iflsph > 0) {   // splove
        const double a = EARTH_RADIUS;
        const double x = 3.0 * c / (2. * a * omega);
        const double tm = std::sqrt(1. + x * x);
        const double tm3 = tm * tm * tm;
        const double *vtp = ws.col(VTP), *dtp = ws.col(DTP), *rtp = ws.col(RTP);
        for (int i = 0; i < n; i++) {
            dcdb[i] = dcdb[i] * vtp[i] / tm3;
            dcdh[i] = dcdh[i] * dtp[i] / tm3;
            dcdr[i] = dcdr[i] * rtp[i] / tm3;
        }
        csph = c / tm;
        usph = ugr * tm;
    }

    suffix_sum(dcdh, dc2dh, n);
    for (int i = 0; i < n; i++) {
        disp[i] = uu[i];
        stress[i] = uu[i];      // sic: Fortran copies uu into stress
        dc2db[i] = dcdb[i];
        dc2dr[i] = dcdr[i];
    }
    *cp = csph;
    *cg = usph;
}

extern "C" void
slegnpu_cpp(float *thk, float *vs, float *rhom, int nlayer, const double *t,
            double *cp, double *cg, double *disp, double *stress, double *t1,
            double *cp1, double *t2, double *cp2, double *dc2db, double *dc2dh,
            double *dc2dr, double *du2db, double *du2dh, double *du2dr,
            int iflsph) {
    const int n = nlayer;
    Workspace ws(n);
    build_model(thk, vs, rhom, n, iflsph, false, ws.buf, ws.iwat);
    ws.bind(n);

    const double twopi = 2.0 * PI_F;

    // period t: eigenfunctions, phase kernels and group velocity
    double omega = twopi / *t;
    double wvno = omega / *cp;
    const double ugr = love_eval(ws.m, ws.w, omega, wvno, disp, stress,
                                 dc2db, dc2dr, dc2dh);
    *cg = ugr;

    double *uu = ws.col(UU), *tt = ws.col(TT);
    double *db1 = ws.col(DB1), *dr1 = ws.col(DR1), *dh1 = ws.col(DH1);
    double *db2 = ws.col(DB2), *dr2 = ws.col(DR2), *dh2 = ws.col(DH2);

    omega = twopi / *t1;
    wvno = omega / *cp1;
    love_eval(ws.m, ws.w, omega, wvno, uu, tt, db1, dr1, dh1);

    omega = twopi / *t2;
    wvno = omega / *cp2;
    love_eval(ws.m, ws.w, omega, wvno, uu, tt, db2, dr2, dh2);

    // du/dm = uc1 (2 - uc1) dc/dm - uc1^2 t d(dc/dm)/dt
    // phase kernels at t (the original Fortran wrongly used those at t2)
    const double *dcdb = dc2db, *dcdr = dc2dr, *dcdh = dc2dh;
    const double uc1 = *cg / *cp;
    const double a = uc1 * (2.0 - uc1);
    const double b = uc1 * uc1 * (*t);
    const double dt = *t2 - *t1;
    for (int i = 0; i < n; i++) {
        du2db[i] = a * dcdb[i] - b * (db2[i] - db1[i]) / dt;
        du2dr[i] = a * dcdr[i] - b * (dr2[i] - dr1[i]) / dt;
        du2dh[i] = a * dcdh[i] - b * (dh2[i] - dh1[i]) / dt;
    }

    if (iflsph > 0) {
        const double ar = EARTH_RADIUS;
        omega = twopi / *t;
        const double x = 3.0 * (*cp) / (2. * ar * omega);
        const double tm = std::sqrt(1. + x * x);
        const double y = 1.5 / (ar * omega);
        const double tm1 = y * y / tm;
        const double tm3 = tm * tm * tm;
        const double cgcp = (*cg) * (*cp);
        const double *vtp = ws.col(VTP), *dtp = ws.col(DTP), *rtp = ws.col(RTP);
        for (int i = 0; i < n; i++) {
            du2db[i] = (tm * du2db[i] + cgcp * dc2db[i] * tm1) * vtp[i];
            du2dr[i] = (tm * du2dr[i] + cgcp * dc2dr[i] * tm1) * rtp[i];
            du2dh[i] = (tm * du2dh[i] + cgcp * dc2dh[i] * tm1) * dtp[i];
            dc2db[i] = dc2db[i] / tm3 * vtp[i];
            dc2dr[i] = dc2dr[i] / tm3 * rtp[i];
            dc2dh[i] = dc2dh[i] / tm3 * dtp[i];
        }
        *cp = *cp / tm;
        *cg = *cg * tm;
    }

    // dc/dz, du/dz -> dc/dthk, du/dthk
    suffix_sum(dc2dh, dc2dh, n);
    suffix_sum(du2dh, du2dh, n);
}
