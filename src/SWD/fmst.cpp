/**
 * @file fmst.cpp
 * @brief C++ port of fmm.f90 / fmst.f90 (2-D spherical fast marching,
 *        source grid refinement, ray tracing and Frechet kernel).
 *
 * Notes on fidelity to the Fortran:
 *  - All arithmetic that is REAL(4) in Fortran is done in float here, with
 *    the same evaluation order.  Built with g++ and the project flags
 *    (-O3 -march=native, default FMA contraction) the results are bit for
 *    bit identical to gfortran's (also with -ffp-contract=off on both
 *    sides); a few expressions are written in a particular order so that
 *    g++ fuses the same multiply-adds as gfortran (see comments).
 *  - The narrow band is an indexed binary min-heap that reproduces the
 *    Fortran addtree/downtree/updtree discipline exactly (strict
 *    comparisons, update = sift-up only), so nodes are frozen in the same
 *    order, including ties.  Keys are cached in the heap for locality.
 *  - Fortran quirks that affect results are preserved (comments "QUIRK").
 *    Out-of-bounds accesses / undefined values of the Fortran are avoided.
 */
#include "fmst.hpp"
#include "constants.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <algorithm>
#include <limits>
#include <cstddef>

// great-circle distance in km, defined in src/shared/spherical.cpp
extern "C" float delsph(float colatrad1,float lonrad1,float colatrad2,
                        float lonrad2);

// GCC-specific per-function optimisation tweaks (ignored elsewhere):
//  FMST_SCALAR   : keep small interpolation sums scalar (no vectorisation)
//                  so that FMA contraction matches gfortran's
#if defined(__GNUC__) && !defined(__clang__) && !defined(__INTEL_COMPILER)
#define FMST_SCALAR  __attribute__((optimize("no-tree-vectorize")))
#else
#define FMST_SCALAR
#endif

namespace fmst {

namespace {

const float pi = 3.1415926535898f;

// cubic B-spline basis values at local coordinate u, same operation order
// as the Fortran expressions (x**3 is expanded by gfortran as (x*x)*x)
inline void bspline_basis(float u,float *b)
{
    float t = 1.0f - u;
    float u2 = u * u, u3 = u2 * u;
    b[0] = (t * t * t) / 6.0f;
    b[1] = (4.0f - 6.0f * u2 + 3.0f * u3) / 6.0f;
    b[2] = (1.0f + 3.0f * u + 3.0f * u2 - 3.0f * u3) / 6.0f;
    b[3] = u3 / 6.0f;
}

// Fortran subroutine bilinear: nv(i,j), i -> x, j -> z.
// Vectorization is disabled so that the accumulation stays a scalar
// (FMA) chain as in gfortran's code; this keeps results bit-identical.
FMST_SCALAR
float bilinear(const float nv[2][2],float dsx,float dsz,
                      float dnx,float dnz)
{
    float biv = 0.0f;
    for(int i = 0; i < 2; i ++) {
    for(int j = 0; j < 2; j ++) {
        float produ = (1.0f - std::abs(((float)i * dnx - dsx) / dnx)) *
                      (1.0f - std::abs(((float)j * dnz - dsz) / dnz));
        biv = biv + nv[i][j] * produ;
    }}
    return biv;
}

[[noreturn]] void outside_error(const char *msg,float x,float z)
{
    float lat = 90.0f - x * 180.0f / pi;
    float lon = z * 180.0f / pi;
    printf("%s (lat,long)= %g %g\n",msg,lat,lon);
    printf("TERMINATING PROGRAM!!!\n");
    fflush(stdout);
    throw std::runtime_error(msg);
}

} // anonymous namespace

/////////////////////////////////////////////////////////////////////////////
// narrow band heap
/////////////////////////////////////////////////////////////////////////////

// addtree: put new node at the bottom and filter it up
void FMST::NarrowBand::push(int id,float t)
{
    n_ += 1;
    if((int)h_.size() <= n_) h_.resize(std::max<size_t>(2 * h_.size(),64));
    Node *h = h_.data();
    int tpc = n_, tpp = tpc / 2;
    while(tpp > 0 && t < h[tpp].t) {
        h[tpc] = h[tpp];
        pos_[h[tpc].id] = tpc;
        tpc = tpp;
        tpp = tpc / 2;
    }
    h[tpc].t = t; h[tpc].id = id;
    pos_[id] = tpc;
}

// downtree: remove the root (caller marks it alive), move last node to the
// root and filter it down
void FMST::NarrowBand::pop()
{
    if(n_ == 1) { n_ = 0; return; }
    Node *h = h_.data();
    const Node last = h[n_];
    n_ -= 1;
    const int ntr = n_;
    int tpp = 1, tpc = 2;
    while(tpc < ntr) {
        // smaller child (right one only if left > right), branch free
        tpc += (int)(h[tpc].t > h[tpc+1].t);
        if(h[tpc].t < last.t) {
            h[tpp] = h[tpc];
            pos_[h[tpp].id] = tpp;
            tpp = tpc;
            tpc = 2 * tpp;
        }
        else {
            tpc = ntr + 1;
        }
    }
    if(tpc == ntr) {
        if(h[tpc].t < last.t) {
            h[tpp] = h[tpc];
            pos_[h[tpp].id] = tpp;
            tpp = tpc;
        }
    }
    h[tpp] = last;
    pos_[last.id] = tpp;
}

// updtree: value of a close node changed, filter it up (only)
void FMST::NarrowBand::update(int id,float t)
{
    Node *h = h_.data();
    int tpc = pos_[id], tpp = tpc / 2;
    while(tpp > 0 && t < h[tpp].t) {
        h[tpc] = h[tpp];
        pos_[h[tpc].id] = tpc;
        tpc = tpp;
        tpp = tpc / 2;
    }
    h[tpc].t = t; h[tpc].id = id;
    pos_[id] = tpc;
}

/////////////////////////////////////////////////////////////////////////////
// init / finalize
/////////////////////////////////////////////////////////////////////////////

FMST::FMST(int nx,int ny,float goxdf,float gozdf,float dvxdf,float dvzdf)
{
    init(nx,ny,goxdf,gozdf,dvxdf,dvzdf);
}

void FMST::init(int nx,int ny,float goxdf,float gozdf,float dvxdf,float dvzdf)
{
    gdx_ = 8; gdz_ = 8;
    asgr_ = 1; sgdl_ = 8; sgs_ = 8;
    earth_ = (float)EARTH_RADIUS;
    nvx_ = nx - 2;
    nvz_ = ny - 2;
    float goxd = goxdf - dvxdf;
    float gozd = gozdf + dvzdf;
    float dvxd = dvxdf, dvzd = dvzdf;

    // degrees -> radians
    dvx_ = dvxd * pi / 180.0f;
    dvz_ = dvzd * pi / 180.0f;
    gox_ = (90.0f - goxd) * pi / 180.0f;
    goz_ = gozd * pi / 180.0f;

    // propagation grid
    nnx_ = (nvx_ - 1) * gdx_ + 1;
    nnz_ = (nvz_ - 1) * gdz_ + 1;
    dnx_ = dvx_ / (float)gdx_;
    dnz_ = dvz_ / (float)gdz_;

    velv_.resize(nvx_ + 2,nvz_ + 2);
    veln_.resize(nnz_,nnx_);
    ttn_.resize(nnz_,nnx_);
    nsts_.resize(nnz_,nnx_);
    risti_.resize(nnx_);
    for(int ix = 0; ix < nnx_; ix ++) {
        risti_[ix] = earth_ * std::sin(gox_ + (float)ix * dnx_);
    }
    rbint_ = 0;
    has_velnew_ = false;
    nnxr_ = nnzr_ = 0;
}

void FMST::finalize()
{
    velv_.resize(0,0); veln_.resize(0,0); ttn_.resize(0,0);
    nsts_.resize(0,0); velnew_.resize(0,0);
    velr_.resize(0,0); ttnr_.resize(0,0); nstsr_.resize(0,0);
    std::vector<float>().swap(risti_);
    std::vector<float>().swap(ristir_);
    std::vector<float>().swap(rgx_);
    std::vector<float>().swap(rgz_);
    band_ = NarrowBand();
    has_velnew_ = false;
}

/////////////////////////////////////////////////////////////////////////////
// B-spline interpolation of the vertex grid onto the propagation grid
/////////////////////////////////////////////////////////////////////////////

void FMST::gridder(const double *pv,fmat &veln)
{
    const int nx = nvx_ + 2, ny = nvz_ + 2;
    // velv(i,j) (Fortran, i->z, j->x) == velv_(j,i)
    velv_ = Eigen::Map<const Eigen::MatrixXd>(pv,nx,ny).cast<float>();
    veln.resize(nnz_,nnx_);

    std::vector<float> ui((gdx_ + 1) * 4), vi((gdz_ + 1) * 4);
    for(int i = 0; i <= gdx_; i ++) {
        float u = (float)gdx_;
        u = (float)i / u;
        bspline_basis(u,&ui[i*4]);
    }
    for(int i = 0; i <= gdz_; i ++) {
        float u = (float)gdz_;
        u = (float)i / u;
        bspline_basis(u,&vi[i*4]);
    }

    const float *V = velv_.data();
    float *out = veln.data();
    std::vector<float> sj((gdx_ + 1) * 4);
    for(int i = 1; i <= nvz_ - 1; i ++) {
        int conz = (i == nvz_ - 1) ? gdz_ + 1 : gdz_;
        for(int j = 1; j <= nvx_ - 1; j ++) {
            int conx = (j == nvx_ - 1) ? gdx_ + 1 : gdx_;

            // inner sums over x, independent of l
            for(int m = 0; m < conx; m ++) {
                for(int i1 = 0; i1 < 4; i1 ++) {
                    const float *col = V + (size_t)(i - 1 + i1) * nx + (j - 1);
                    float sumj = 0.0f;
                    for(int j1 = 0; j1 < 4; j1 ++) {
                        sumj = sumj + ui[m*4+j1] * col[j1];
                    }
                    sj[m*4+i1] = sumj;
                }
            }
            for(int l = 0; l < conz; l ++) {
                int stz = gdz_ * (i - 1) + l;
                for(int m = 0; m < conx; m ++) {
                    int stx = gdx_ * (j - 1) + m;
                    float sumi = 0.0f;
                    for(int i1 = 0; i1 < 4; i1 ++) {
                        sumi = sumi + vi[l*4+i1] * sj[m*4+i1];
                    }
                    out[stz + (size_t)nnz_ * stx] = sumi;
                }
            }
        }
    }
}

// velocity on the refined source grid (only the nodes inside it are visited)
void FMST::bsplrefine()
{
    const int nx = nvx_ + 2;
    const int nrxr = gdx_ * sgdl_, nrzr = gdz_ * sgdl_;
    std::vector<float> ub((nrxr + 1) * 4), vb((nrzr + 1) * 4);
    for(int i = 0; i <= nrzr; i ++) {
        float v = (float)nrzr;
        v = (float)i / v;
        bspline_basis(v,&vb[i*4]);
    }
    for(int j = 0; j <= nrxr; j ++) {
        float u = (float)nrxr;
        u = (float)j / u;
        bspline_basis(u,&ub[j*4]);
    }

    const int origx = (vnl_ - 1) * sgdl_ + 1;
    const int origz = (vnt_ - 1) * sgdl_ + 1;
    const float *V = velv_.data();
    float *out = velr_.data();
    float s[4];
    for(int a = 0; a < nnxr_; a ++) {
        // global refined index st2 = nrxr*(j-1)+l, l in 1..nrxr (+1 at end)
        int st2 = origx + a;
        int j = std::min((st2 - 1) / nrxr + 1,nvx_ - 1);
        int l = st2 - nrxr * (j - 1);
        const float *u = &ub[(l-1)*4];
        for(int b = 0; b < nnzr_; b ++) {
            int st1 = origz + b;
            int i = std::min((st1 - 1) / nrzr + 1,nvz_ - 1);
            int k = st1 - nrzr * (i - 1);
            const float *v = &vb[(k-1)*4];
            for(int i1 = 0; i1 < 4; i1 ++) {
                const float *col = V + (size_t)(i - 1 + i1) * nx + (j - 1);
                float sm = 0.0f;
                for(int j1 = 0; j1 < 4; j1 ++) {
                    sm = sm + u[j1] * col[j1];
                }
                s[i1] = sm;
            }
            // Fortran: sum(i1)=vi*sum(i1); sum(1)+sum(2)+sum(3)+sum(4).
            // gfortran (default -ffp-contract=fast) evaluates this as
            // fma(v4,s4,fma(v3,s3,fma(v2,s2,v1*s1))); the operand order
            // below makes g++ contract it identically (and it is the same
            // sum when contraction is off).
            float acc = v[1] * s[1] + v[0] * s[0];
            acc = acc + v[2] * s[2];
            acc = acc + v[3] * s[3];
            out[b + (size_t)nnzr_ * a] = acc;
        }
    }
}

/////////////////////////////////////////////////////////////////////////////
// fast marching
/////////////////////////////////////////////////////////////////////////////

// mixed-order upwind update (fouds2), 0-based indices.
// Follows the Fortran expression by expression (the z-neighbour switches
// are computed once instead of once per x-neighbour).
void FMST::fouds2(const Grid &g,int iz,int ix) const
{
    const int nnx = g.nnx, nnz = g.nnz;
    const size_t ic = iz + (size_t)nnz * ix;
    const int *ns = g.sts + ic;     // status relative to the node
    float *tc = g.tt + ic;          // times relative to the node

    const float slown = 1.0f / g.vel[ic];
    const float ri = earth_;
    const float risti = g.risti[ix];
    const float dnx = g.dnx, dnz = g.dnz;

    // z-direction neighbours k = iz-1, iz+1 (independent of x neighbour)
    bool validk[2],alivek[2]; int swk[2];
    float tk[2],tk2[2];
    for(int q = 0; q < 2; q ++) {
        const int k = iz - 1 + 2 * q;
        const ptrdiff_t ok = (q == 0) ? -1 : 1;
        validk[q] = (k >= 0 && k < nnz);
        if(!validk[q]) continue;
        const int k2 = k + (int)ok;
        int sw = -1;
        if(k2 >= 0 && k2 < nnz) { if(ns[2*ok] == 0) sw = 0; }
        alivek[q] = ns[ok] == 0;
        tk[q] = tc[ok];
        if(alivek[q] && sw == 0) {
            tk2[q] = tc[2*ok];
            sw = -1;
            if(tk[q] > tk2[q]) sw = 0;
        }
        else {
            sw = -1;
        }
        swk[q] = sw;
    }

    float travm = std::numeric_limits<float>::infinity();
    for(int p = 0; p < 2; p ++) {
        const int j = ix - 1 + 2 * p;
        if(j < 0 || j >= nnx) continue;
        const ptrdiff_t oj = (p == 0) ? -(ptrdiff_t)nnz : (ptrdiff_t)nnz;
        const int j2 = j + (p == 0 ? -1 : 1);
        int swj = -1;
        if(j2 >= 0 && j2 < nnx) { if(ns[2*oj] == 0) swj = 0; }
        const bool alivej = ns[oj] == 0;
        const float tj = tc[oj];
        float tj2 = 0.0f;
        if(alivej && swj == 0) {
            tj2 = tc[2*oj];
            swj = -1;
            if(tj > tj2) swj = 0;
        }
        else {
            swj = -1;
        }

        for(int q = 0; q < 2; q ++) {
            if(!validk[q]) continue;

            // 8 solution options in each quadrant
            bool swsol = false;
            float a,b,c,u,v,em,tref,tdiv;
            if(swj == 0) {
                swsol = true;
                if(swk[q] == 0) {
                    u = 2.0f * ri * dnx;
                    v = 2.0f * risti * dnz;
                    em = 4.0f * tj - tj2 - 4.0f * tk[q];
                    em = em + tk2[q];
                    a = v * v + u * u;
                    b = 2.0f * em * (u * u);
                    c = (u * u) * (em * em - (slown * slown) * (v * v));
                    tref = 4.0f * tj - tj2;
                    tdiv = 3.0f;
                }
                else if(alivek[q]) {
                    u = risti * dnz;
                    v = 2.0f * ri * dnx;
                    em = 3.0f * tk[q] - 4.0f * tj + tj2;
                    a = v * v + 9.0f * (u * u);
                    b = 6.0f * em * (u * u);
                    c = (u * u) * (em * em - (slown * slown) * (v * v));
                    tref = tk[q];
                    tdiv = 1.0f;
                }
                else {
                    u = 2.0f * ri * dnx;
                    a = 1.0f;
                    b = 0.0f;
                    c = -((u * u) * (slown * slown));
                    tref = 4.0f * tj - tj2;
                    tdiv = 3.0f;
                }
            }
            else if(alivej) {
                swsol = true;
                if(swk[q] == 0) {
                    u = ri * dnx;
                    v = 2.0f * risti * dnz;
                    em = 3.0f * tj - 4.0f * tk[q] + tk2[q];
                    a = v * v + 9.0f * (u * u);
                    b = 6.0f * em * (u * u);
                    c = (u * u) * (em * em - (v * v) * (slown * slown));
                    tref = tj;
                    tdiv = 1.0f;
                }
                else if(alivek[q]) {
                    u = ri * dnx;
                    v = risti * dnz;
                    em = tk[q] - tj;
                    a = u * u + v * v;
                    b = -(2.0f * (u * u) * em);
                    c = (u * u) * (em * em - (v * v) * (slown * slown));
                    tref = tj;
                    tdiv = 1.0f;
                }
                else {
                    a = 1.0f;
                    b = 0.0f;
                    c = -((slown * slown) * (ri * ri) * (dnx * dnx));
                    tref = tj;
                    tdiv = 1.0f;
                }
            }
            else {
                if(swk[q] == 0) {
                    swsol = true;
                    u = 2.0f * risti * dnz;
                    a = 1.0f;
                    b = 0.0f;
                    c = -((u * u) * (slown * slown));
                    tref = 4.0f * tk[q] - tk2[q];
                    tdiv = 3.0f;
                }
                else if(alivek[q]) {
                    swsol = true;
                    a = 1.0f;
                    b = 0.0f;
                    c = -((slown * slown) * (risti * risti) * (dnz * dnz));
                    tref = tk[q];
                    tdiv = 1.0f;
                }
            }

            // solution of the quadratic equation
            if(swsol) {
                // b**2-4.0*a*c: gfortran contracts it as fnma(4a,c,b*b);
                // this statement order makes g++ do the same
                float t4ac = 4.0f * a * c;
                float rd1 = b * b;
                rd1 = rd1 - t4ac;
                if(rd1 < 0.0f) rd1 = 0.0f;
                float tdsh = (-b + std::sqrt(rd1)) / (2.0f * a);
                float trav = (tref + tdsh) / tdiv;
                travm = trav < travm ? trav : travm;
            }
        }
    }
    tc[0] = travm;
}

// first-arrival travel-time field on grid g.
// urg = 0 plain, 1 refined source grid (with special exit), 2 restart from
// existing narrow band
void FMST::travel(Grid &g,float scx,float scz,int urg)
{
    const int nnx = g.nnx, nnz = g.nnz;
    int isx = (int)((scx - g.gox) / g.dnx) + 1;
    int isz = (int)((scz - g.goz) / g.dnz) + 1;
    if(isx < 1 || isx > nnx || isz < 1 || isz > nnz) {
        outside_error("Source lies outside bounds of model",scx,scz);
    }
    if(isx == nnx) isx -= 1;
    if(isz == nnz) isz -= 1;

    int *nsts = g.sts;
    float *ttn = g.tt;
    const size_t n = (size_t)nnx * nnz;
    band_.attach(nsts);

    if(urg == 2) {
        for(size_t id = 0; id < n; id ++) {
            if(nsts[id] > 0) band_.push((int)id,ttn[id]);
        }
    }
    else {
        std::fill(nsts,nsts + n,-1);
        float vss[2][2];
        for(int i = 0; i < 2; i ++)
        for(int j = 0; j < 2; j ++)
            vss[i][j] = g.vel[(isz - 1 + j) + (size_t)nnz * (isx - 1 + i)];
        float dsx = (scx - g.gox) - (float)(isx - 1) * g.dnx;
        float dsz = (scz - g.goz) - (float)(isz - 1) * g.dnz;
        float vsrc = bilinear(vss,dsx,dsz,g.dnx,g.dnz);
        for(int i = 0; i < 2; i ++)
        for(int j = 0; j < 2; j ++) {
            float ddx = dsx - (float)i * g.dnx;
            float ddz = dsz - (float)j * g.dnz;
            float ds = std::sqrt(ddx * ddx + ddz * ddz);
            size_t id = (isz - 1 + j) + (size_t)nnz * (isx - 1 + i);
            ttn[id] = 2.0f * ds / (vss[i][j] + vsrc);
            band_.push((int)id,ttn[id]);
        }
    }

    while(!band_.empty()) {
        const int id = band_.top();
        const int ix = id / nnz, iz = id - ix * nnz;   // 0-based

        if(urg == 1) {
            // QUIRK: in the Fortran, nnx/nnz here are those of the refined
            // grid, so the right/bottom tests compare the coarse bounds
            // vnr/vnb with the refined dimensions (i.e. they are always
            // true).  exit_nnx_/exit_nnz_ hold the dimensions to compare
            // with: refined ones (Fortran behaviour) or coarse ones (intent).
            int swrg = 0;
            if(ix == 0       && vnl_ != 1)         swrg = 1;
            if(ix == nnx - 1 && vnr_ != exit_nnx_) swrg = 1;
            if(iz == 0       && vnt_ != 1)         swrg = 1;
            if(iz == nnz - 1 && vnb_ != exit_nnz_) swrg = 1;
            if(swrg) { nsts[id] = 0; break; }
        }

        nsts[id] = 0;
        band_.pop();

        // neighbours varying in x
        for(int i = ix - 1; i <= ix + 1; i += 2) {
            if(i < 0 || i >= nnx) continue;
            const int jd = iz + nnz * i;
            const int s = nsts[jd];
            if(s == -1) {
                fouds2(g,iz,i);
                band_.push(jd,ttn[jd]);
            }
            else if(s > 0) {
                fouds2(g,iz,i);
                band_.update(jd,ttn[jd]);
            }
        }
        // neighbours varying in z
        for(int i = iz - 1; i <= iz + 1; i += 2) {
            if(i < 0 || i >= nnz) continue;
            const int jd = i + nnz * ix;
            const int s = nsts[jd];
            if(s == -1) {
                fouds2(g,i,ix);
                band_.push(jd,ttn[jd]);
            }
            else if(s > 0) {
                fouds2(g,i,ix);
                band_.update(jd,ttn[jd]);
            }
        }
    }
}

/////////////////////////////////////////////////////////////////////////////
// run
/////////////////////////////////////////////////////////////////////////////

// map the refined source grid onto the coarse grid and make the coarse
// narrow band complete. Returns false if far nodes remain but the narrow
// band is empty (the coarse march could not proceed).
bool FMST::map_refined_to_coarse()
{
    int *ns = nsts_.data();
    float *tt = ttn_.data();
    const int *nsr = nstsr_.data();
    const float *ttr = ttnr_.data();
    std::fill(ns,ns + (size_t)nnx_ * nnz_,-1);
    for(int k = 0; k < nnzr_; k += sgdl_) {
        int idm1 = vnt_ - 1 + k / sgdl_;
        for(int l = 0; l < nnxr_; l += sgdl_) {
            int idm2 = vnl_ - 1 + l / sgdl_;
            size_t ic = idm1 + (size_t)nnz_ * idm2;
            size_t ir = k + (size_t)nnzr_ * l;
            ns[ic] = nsr[ir];
            if(ns[ic] >= 0) tt[ic] = ttr[ir];
        }
    }

    // make sure the narrow band is complete: alive nodes next to far nodes
    // become close
    bool nonempty = false, hasfar = false;
    for(int k = 0; k < nnx_; k ++) {
    for(int l = 0; l < nnz_; l ++) {
        size_t id = l + (size_t)nnz_ * k;
        if(ns[id] > 0) nonempty = true;
        if(ns[id] < 0) hasfar = true;
        if(ns[id] != 0) continue;
        if(l - 1 >= 0  && ns[id-1] == -1) ns[id] = 1;
        if(l + 1 < nnz_ && ns[id+1] == -1) ns[id] = 1;
        if(k - 1 >= 0  && ns[id-nnz_] == -1) ns[id] = 1;
        if(k + 1 < nnx_ && ns[id+nnz_] == -1) ns[id] = 1;
        if(ns[id] > 0) nonempty = true;
    }}
    return nonempty || !hasfar;
}

void FMST::run(const double *velf,float srcx,float srcz,
               const float *rcx,const float *rcz,int nr,float *ttime)
{
    gridder(velf,veln_);
    has_velnew_ = false;
    const float x = srcx, z = srcz;

    Grid C;
    C.nnx = nnx_; C.nnz = nnz_;
    C.gox = gox_; C.goz = goz_; C.dnx = dnx_; C.dnz = dnz_;
    C.vel = veln_.data(); C.tt = ttn_.data(); C.sts = nsts_.data();
    C.risti = risti_.data();

    if(asgr_ == 1) {
        // nearest neighbouring node to source
        int isx = (int)((x - gox_) / dnx_) + 1;
        int isz = (int)((z - goz_) / dnz_) + 1;
        if(isx < 1 || isx > nnx_ || isz < 1 || isz > nnz_) {
            outside_error("Source lies outside bounds of model",x,z);
        }
        if(isx == nnx_) isx -= 1;
        if(isz == nnz_) isz -= 1;

        // refined box, sgs nodes around the source
        vnl_ = std::max(isx - sgs_,1);
        vnr_ = std::min(isx + sgs_,nnx_);
        vnt_ = std::max(isz - sgs_,1);
        vnb_ = std::min(isz + sgs_,nnz_);
        nnxr_ = (vnr_ - vnl_) * sgdl_ + 1;
        nnzr_ = (vnb_ - vnt_) * sgdl_ + 1;
        dnxr_ = dvx_ / (float)(gdx_ * sgdl_);
        dnzr_ = dvz_ / (float)(gdz_ * sgdl_);
        goxr_ = gox_ + dnx_ * (float)(vnl_ - 1);
        gozr_ = goz_ + dnz_ * (float)(vnt_ - 1);

        velr_.resize(nnzr_,nnxr_);
        ttnr_.resize(nnzr_,nnxr_);
        nstsr_.resize(nnzr_,nnxr_);
        ristir_.resize(nnxr_);
        for(int ix = 0; ix < nnxr_; ix ++) {
            ristir_[ix] = earth_ * std::sin(goxr_ + (float)ix * dnxr_);
        }
        bsplrefine();

        Grid R;
        R.nnx = nnxr_; R.nnz = nnzr_;
        R.gox = goxr_; R.goz = gozr_; R.dnx = dnxr_; R.dnz = dnzr_;
        R.vel = velr_.data(); R.tt = ttnr_.data(); R.sts = nstsr_.data();
        R.risti = ristir_.data();
        exit_nnx_ = fortran_quirks_ ? nnxr_ : nnx_;
        exit_nnz_ = fortran_quirks_ ? nnzr_ : nnz_;
        travel(R,x,z,1);
        refine_fallback_ = false;
        if(!map_refined_to_coarse() && fortran_quirks_) {
            // The coarse narrow band is empty: the refined march stopped at
            // the model's right/bottom edge (see QUIRK in travel()) before
            // reaching any coarse node.  The Fortran then works on
            // uninitialised memory; redo the refined march with the intended
            // stopping rule instead.
            refine_fallback_ = true;
            exit_nnx_ = nnx_;
            exit_nnz_ = nnz_;
            travel(R,x,z,1);
            map_refined_to_coarse();
        }

        travel(C,x,z,2);
    }
    else {
        travel(C,x,z,0);
    }

    for(int i = 0; i < nr; i ++) {
        ttime[i] = srtimes(x,z,rcx[i],rcz[i]);
    }

    if(rbint_ == 1) {
        printf("Note that at least one two-point ray path\n");
        printf("tracked along the boundary of the model.\n");
        printf("This class of path is unlikely to be\n");
        printf("a true path, and it is STRONGLY RECOMMENDED\n");
        printf("that you adjust the dimensions of your grid\n");
        printf("to prevent this from occurring.\n");
    }
}

// receiver travel time from the coarse travel-time field
float FMST::srtimes(float scx,float scz,float rcx,float rcz) const
{
    const float gox = gox_, goz = goz_, dnx = dnx_, dnz = dnz_;
    int irx = (int)((rcx - gox) / dnx) + 1;
    int irz = (int)((rcz - goz) / dnz) + 1;
    if(irx < 1 || irx > nnx_ || irz < 1 || irz > nnz_) {
        outside_error("Receiver lies outside model",rcx,rcz);
    }
    if(irx == nnx_) irx -= 1;
    if(irz == nnz_) irz -= 1;

    int isx = (int)((scx - gox) / dnx) + 1;
    int isz = (int)((scz - goz) / dnz) + 1;
    float dpl = dnx * earth_;
    float rd1 = dnz * earth_ * std::sin(gox);
    if(rd1 < dpl) dpl = rd1;
    rd1 = dnz * earth_ * std::sin(gox + (float)(nnx_ - 1) * dnx);
    if(rd1 < dpl) dpl = rd1;
    float t1 = (scx - rcx) * earth_;
    float sred = t1 * t1;
    float t2 = (scz - rcz) * earth_ * std::sin(rcx);
    sred = sred + t2 * t2;
    sred = std::sqrt(sred);
    bool sw = sred < dpl;
    if(isx == irx && isz == irz) sw = true;

    const float *veln = veln_.data();
    const int nnz = nnz_;
    float trr;
    if(sw) {
        // QUIRK: Fortran does not clamp isx/isz here and reads one column/row
        // past the grid when the source sits on the last node; the weight of
        // that value is zero, so clamping gives the same result.
        int jsx = std::min(isx,nnx_ - 1), jsz = std::min(isz,nnz_ - 1);
        float vss[2][2];
        for(int k = 0; k < 2; k ++)
        for(int l = 0; l < 2; l ++)
            vss[k][l] = veln[(jsz - 1 + l) + (size_t)nnz * (jsx - 1 + k)];
        float drx = (scx - gox) - (float)(isx - 1) * dnx;
        float drz = (scz - goz) - (float)(isz - 1) * dnz;
        float vels = bilinear(vss,drx,drz,dnx,dnz);
        for(int k = 0; k < 2; k ++)
        for(int l = 0; l < 2; l ++)
            vss[k][l] = veln[(irz - 1 + l) + (size_t)nnz * (irx - 1 + k)];
        drx = (rcx - gox) - (float)(irx - 1) * dnx;
        drz = (rcz - goz) - (float)(irz - 1) * dnz;
        float velr = bilinear(vss,drx,drz,dnx,dnz);
        trr = 2.0f * sred / (vels + velr);
    }
    else {
        const float *ttn = ttn_.data();
        float drx = (rcx - gox) - (float)(irx - 1) * dnx;
        float drz = (rcz - goz) - (float)(irz - 1) * dnz;
        trr = 0.0f;
        for(int k = 0; k < 2; k ++)
        for(int l = 0; l < 2; l ++) {
            float produ = (1.0f - std::abs(((float)l * dnz - drz) / dnz)) *
                          (1.0f - std::abs(((float)k * dnx - drx) / dnx));
            trr = trr + ttn[(irz - 1 + l) + (size_t)nnz * (irx - 1 + k)] * produ;
        }
    }
    return trr;
}

/////////////////////////////////////////////////////////////////////////////
// reset / raypath
/////////////////////////////////////////////////////////////////////////////

void FMST::reset(const double *velin)
{
    gridder(velin,velnew_);
    has_velnew_ = true;
}

// bilinear velocity at (x,z) in coarse cell (ipx,ipz) (1-based), skipping
// nodes beyond the grid, as in fmst_raypath
float FMST::interp_vel(const fmat &v,float x,float z,int ipx,int ipz) const
{
    const float *vel = v.data();
    float drx = (x - gox_) - (float)(ipx - 1) * dnx_;
    float drz = (z - goz_) - (float)(ipz - 1) * dnz_;
    float s = 0.0f;
    for(int l = 0; l < 2; l ++) {
    for(int m = 0; m < 2; m ++) {
        float produ = (1.0f - std::abs(((float)m * dnz_ - drz) / dnz_));
        produ = produ * (1.0f - std::abs(((float)l * dnx_ - drx) / dnx_));
        if(ipz + m <= nnz_ && ipx + l <= nnx_) {
            s = s + vel[(ipz - 1 + m) + (size_t)nnz_ * (ipx - 1 + l)] * produ;
        }
    }}
    return s;
}

float FMST::raypath(float scx,float scz,float rcx,float rcz,float *fdm_out)
{
    const fmat &vnew = has_velnew_ ? velnew_ : veln_;
    const int nx = nvx_ + 2;
    Eigen::Map<fmat> fdm(fdm_out,nvx_ + 2,nvz_ + 2);   // fdm(x,z)
    fdm.setZero();
    float *F = fdm.data();

    const float gox = gox_, goz = goz_, dnx = dnx_, dnz = dnz_;
    const float earth = earth_;
    const int nnx = nnx_, nnz = nnz_;
    const float *ttn = ttn_.data();
    const float *ttnr = ttnr_.data();
    const int *nstsr = nstsr_.data();
    const int nnzr = nnzr_, nnxr = nnxr_;
    auto TTR = [&](int z,int x) { return ttnr[(z - 1) + (size_t)nnzr * (x - 1)]; };
    auto NSR = [&](int z,int x) { return nstsr[(z - 1) + (size_t)nnzr * (x - 1)]; };
    auto TT  = [&](int z,int x) { return ttn[(z - 1) + (size_t)nnz * (x - 1)]; };

    // ray geometry, 1-based as in Fortran
    const long maxrp = (long)nnx * nnz;
    if(rgx_.size() < 1024) { rgx_.resize(1024); rgz_.resize(1024); }
    auto ensure = [&](long j) {
        if((long)rgx_.size() <= j) {
            size_t ns = std::max<size_t>(2 * rgx_.size(),j + 1);
            rgx_.resize(ns); rgz_.resize(ns);
        }
    };

    // source cell
    int isx,isz;
    if(asgr_ == 1) {
        isx = (int)((scx - goxr_) / dnxr_) + 1;
        isz = (int)((scz - gozr_) / dnzr_) + 1;
    }
    else {
        isx = (int)((scx - gox) / dnx) + 1;
        isz = (int)((scz - goz) / dnz) + 1;
    }

    // ray increment = half cell width
    float dpl = dnx * earth;
    float rd1 = dnz * earth * std::sin(gox);
    if(rd1 < dpl) dpl = rd1;
    rd1 = dnz * earth * std::sin(gox + (float)(nnx - 1) * dnx);
    if(rd1 < dpl) dpl = rd1;
    dpl = 0.5f * dpl;

    // locate receiver
    int ipx = (int)((rcx - gox) / dnx) + 1;
    int ipz = (int)((rcz - goz) / dnz) + 1;
    int sw = 0;
    if(ipx < 1 || ipx >= nnx || ipz < 1 || ipz >= nnz) {
        outside_error("rpath Receiver lies outside model",rcx,rcz);
    }

    rgx_[1] = rcx;
    rgz_[1] = rcz;
    long nrp = 0;

    float sred;
    {
        float t1 = (scx - rgx_[1]) * earth;
        sred = t1 * t1;
        float t2 = (scz - rgz_[1]) * earth * std::sin(rgx_[1]);
        sred = sred + t2 * t2;
        sred = std::sqrt(sred);
    }
    if(sred < 2.0f * dpl) {
        rgx_[2] = scx; rgz_[2] = scz;
        nrp = 2; sw = 1;
    }

    int ipxr = 0,ipzr = 0,igref = 0;
    if(asgr_ == 1) {
        ipxr = (int)((rcx - goxr_) / dnxr_) + 1;
        ipzr = (int)((rcz - gozr_) / dnzr_) + 1;
        igref = 1;
        if(ipxr < 1 || ipxr >= nnxr) igref = 0;
        if(ipzr < 1 || ipzr >= nnzr) igref = 0;
        if(igref == 1) {
            if(NSR(ipzr,ipxr) != 0 || NSR(ipzr+1,ipxr) != 0) igref = 0;
            if(NSR(ipzr,ipxr+1) != 0 || NSR(ipzr+1,ipxr+1) != 0) igref = 0;
        }
    }

    if(sw == 0) {
        if(asgr_ == 1) {
            if(igref == 1 && ipxr == isx && ipzr == isz) {
                rgx_[2] = scx; rgz_[2] = scz;
                nrp = 2; sw = 1;
            }
        }
        else {
            if(ipx == isx && ipz == isz) {
                rgx_[2] = scx; rgz_[2] = scz;
                nrp = 2; sw = 1;
            }
        }
    }

    // trace ray from receiver to source
    float vrat[5]; int chp[5];
    float vi[4],wi[4],vio[4],wio[4];
    for(long j = 1; j <= maxrp; j ++) {
        if(sw == 1) break;
        ensure(j + 2);
        float *rgx = rgx_.data(), *rgz = rgz_.data();

        float dtx,dtz;
        if(igref == 1) {
            dtx = TTR(ipzr,ipxr+1) - TTR(ipzr,ipxr);
            dtx = dtx + TTR(ipzr+1,ipxr+1) - TTR(ipzr+1,ipxr);
            dtx = dtx / (2.0f * earth * dnxr_);
            dtz = TTR(ipzr+1,ipxr) - TTR(ipzr,ipxr);
            dtz = dtz + TTR(ipzr+1,ipxr+1) - TTR(ipzr,ipxr+1);
            dtz = dtz / (2.0f * earth * std::sin(rgx[j]) * dnzr_);
        }
        else {
            dtx = TT(ipz,ipx+1) - TT(ipz,ipx);
            dtx = dtx + TT(ipz+1,ipx+1) - TT(ipz+1,ipx);
            dtx = dtx / (2.0f * earth * dnx);
            dtz = TT(ipz+1,ipx) - TT(ipz,ipx);
            dtz = dtz + TT(ipz+1,ipx+1) - TT(ipz,ipx+1);
            dtz = dtz / (2.0f * earth * std::sin(rgx[j]) * dnz);
        }

        // next ray point
        rd1 = std::sqrt(dtx * dtx + dtz * dtz);
        rgx[j+1] = rgx[j] - dpl * dtx / (earth * rd1);
        rgz[j+1] = rgz[j] - dpl * dtz / (earth * std::sin(rgx[j]) * rd1);

        // cell containing the new end point
        int ipxo = ipx, ipzo = ipz;
        if(asgr_ == 1) {
            ipxr = (int)((rgx[j+1] - goxr_) / dnxr_) + 1;
            ipzr = (int)((rgz[j+1] - gozr_) / dnzr_) + 1;
            igref = 1;
            if(ipxr < 1 || ipxr >= nnxr) igref = 0;
            if(ipzr < 1 || ipzr >= nnzr) igref = 0;
            if(igref == 1) {
                if(NSR(ipzr,ipxr) != 0 || NSR(ipzr+1,ipxr) != 0) igref = 0;
                if(NSR(ipzr,ipxr+1) != 0 || NSR(ipzr+1,ipxr+1) != 0) igref = 0;
            }
        }
        else {
            igref = 0;
        }
        ipx = (int)((rgx[j+1] - gox) / dnx) + 1;
        ipz = (int)((rgz[j+1] - goz) / dnz) + 1;

        // proximity of the source
        {
            float t1 = (scx - rgx[j+1]) * earth;
            sred = t1 * t1;
            float t2 = (scz - rgz[j+1]) * earth * std::sin(rgx[j+1]);
            sred = sred + t2 * t2;
            sred = std::sqrt(sred);
        }
        sw = 0;
        if(sred < 2.0f * dpl) {
            rgx[j+2] = scx; rgz[j+2] = scz;
            nrp = j + 2; sw = 1;
        }
        if(sw == 0) {
            if(asgr_ == 1) {
                if(igref == 1 && ipxr == isx && ipzr == isz) {
                    rgx[j+2] = scx; rgz[j+2] = scz;
                    nrp = j + 2; sw = 1;
                }
            }
            else {
                if(ipx == isx && ipz == isz) {
                    rgx[j+2] = scx; rgz[j+2] = scz;
                    nrp = j + 2; sw = 1;
                }
            }
        }

        // keep ray inside the box
        if(ipx < 1) { rgx[j+1] = gox; ipx = 1; rbint_ = 1; }
        if(ipx >= nnx) { rgx[j+1] = gox + (float)(nnx - 1) * dnx; ipx = nnx - 1; rbint_ = 1; }
        if(ipz < 1) { rgz[j+1] = goz; ipz = 1; rbint_ = 1; }
        if(ipz >= nnz) { rgz[j+1] = goz + (float)(nnz - 1) * dnz; ipz = nnz - 1; rbint_ = 1; }

        // Frechet derivatives: B-spline cells of the segment end points
        int ivx  = (ipx - 1) / gdx_ + 1;
        int ivz  = (ipz - 1) / gdz_ + 1;
        int ivxo = (ipxo - 1) / gdx_ + 1;
        int ivzo = (ipzo - 1) / gdz_ + 1;

        // up to two hit points with cell faces
        int nhp = 0;
        if(ivx != ivxo) {
            nhp += 1;
            float xi;
            if(ivx > ivxo) xi = gox + (float)(ivx - 1) * dvx_;
            else           xi = gox + (float)ivx * dvx_;
            vrat[nhp] = (xi - rgx[j]) / (rgx[j+1] - rgx[j]);
            chp[nhp] = 1;
        }
        if(ivz != ivzo) {
            nhp += 1;
            float zi;
            if(ivz > ivzo) zi = goz + (float)(ivz - 1) * dvz_;
            else           zi = goz + (float)ivz * dvz_;
            rd1 = (zi - rgz[j]) / (rgz[j+1] - rgz[j]);
            if(nhp == 1) {
                vrat[nhp] = rd1; chp[nhp] = 2;
            }
            else {
                if(rd1 >= vrat[nhp-1]) {
                    vrat[nhp] = rd1; chp[nhp] = 2;
                }
                else {
                    vrat[nhp] = vrat[nhp-1]; chp[nhp] = chp[nhp-1];
                    vrat[nhp-1] = rd1; chp[nhp-1] = 2;
                }
            }
        }
        nhp += 1;
        vrat[nhp] = 1.0f;
        chp[nhp] = 0;

        // first point
        float vel = interp_vel(vnew,rgx[j],rgz[j],ipxo,ipzo);
        {
            float drx = (rgx[j] - gox) - (float)(ivxo - 1) * dvx_;
            float drz = (rgz[j] - goz) - (float)(ivzo - 1) * dvz_;
            bspline_basis(drx / dvx_,vi);
            bspline_basis(drz / dvz_,wi);
        }
        int ivxt = ivxo, ivzt = ivzo;

        for(int k = 1; k <= nhp; k ++) {
            float velo = vel;
            for(int q = 0; q < 4; q ++) { vio[q] = vi[q]; wio[q] = wi[q]; }
            if(k > 1) {
                if(chp[k-1] == 1) ivxt = ivx;
                else if(chp[k-1] == 2) ivzt = ivz;
            }
            float rigz = rgz[j] + vrat[k] * (rgz[j+1] - rgz[j]);
            float rigx = rgx[j] + vrat[k] * (rgx[j+1] - rgx[j]);
            int ipxt = (int)((rigx - gox) / dnx) + 1;
            int ipzt = (int)((rigz - goz) / dnz) + 1;
            vel = interp_vel(vnew,rigx,rigz,ipxt,ipzt);
            float drx = (rigx - gox) - (float)(ivxt - 1) * dvx_;
            float drz = (rigz - goz) - (float)(ivzt - 1) * dvz_;
            bspline_basis(drx / dvx_,vi);
            bspline_basis(drz / dvz_,wi);

            float dinc;
            if(k == 1) dinc = vrat[k] * dpl;
            else       dinc = (vrat[k] - vrat[k-1]) * dpl;

            const float vel2 = vel * vel, velo2 = velo * velo;
            for(int l = 0; l < 4; l ++) {
                float *col = F + (size_t)(ivzt - 1 + l) * nx + (ivxt - 1);
                for(int m = 0; m < 4; m ++) {
                    float r1 = vi[m] * wi[l] / vel2;
                    float r2 = vio[m] * wio[l] / velo2;
                    r1 = -(r1 + r2) * dinc / 2.0f;
                    col[m] = r1 + col[m];
                }
            }
        }
    }

    // QUIRK: Fortran leaves nrp undefined (garbage) if the ray never reaches
    // the source within maxrp steps (it can get trapped on the model edge);
    // here all traced points are used and ray_converged() returns false.
    ray_converged_ = (nrp != 0);
    if(nrp == 0) nrp = maxrp + 1;

    // travel time along the ray with the reset() model
    const float *rgx = rgx_.data(), *rgz = rgz_.data();
    float tsyn = 0.0f;
    for(long j = 1; j <= nrp - 1; j ++) {
        float dinc = delsph(rgx[j],rgz[j],rgx[j+1],rgz[j+1]);
        int ix0 = (int)((rgx[j] - gox) / dnx) + 1;
        int iz0 = (int)((rgz[j] - goz) / dnz) + 1;
        float velo = interp_vel(vnew,rgx[j],rgz[j],ix0,iz0);
        ix0 = (int)((rgx[j+1] - gox) / dnx) + 1;
        iz0 = (int)((rgz[j+1] - goz) / dnz) + 1;
        float vel = interp_vel(vnew,rgx[j+1],rgz[j+1],ix0,iz0);
        tsyn = tsyn + dinc * 0.5f * (1.0f / vel + 1.0f / velo);
    }

    return tsyn;
}

} // namespace fmst
