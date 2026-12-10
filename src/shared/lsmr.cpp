/**
 * C++ port of src/shared/lsmrModule_csr.f90 :
 *   LSMR (D. C.-L. Fong and M. A. Saunders, 2011) for a single precision
 *   CSR matrix, with damping and local reorthogonalization.
 *
 * All floating point variables are float, exactly as in the Fortran
 * (dp = c_float there). Reductions (dnrm2, dot products) are evaluated
 * sequentially in the same order as the Fortran, and the sparse products
 * use the same summation order as the serial C kernel used by the Fortran,
 * so that the result is reproducible and independent of the thread count.
 */
#include "shared/lsmr.hpp"

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

/* ------------------------------------------------------------------ */
/*                 Fortran-like formatted output helpers               */
/* ------------------------------------------------------------------ */

// right-justify s in a field of width w; '*' fill on overflow (Fortran)
std::string fjust(const std::string &s, int w)
{
    if ((int)s.size() > w) return std::string(w, '*');
    return std::string(w - s.size(), ' ') + s;
}

// Fortran Iw
std::string fI(long v, int w)
{
    return fjust(std::to_string(v), w);
}

// Fortran ESw.d (two-digit exponent is enough for float)
std::string fES(float v, int w, int d)
{
    std::string s;
    if (std::isnan(v)) {
        s = "NaN";
    }
    else if (std::isinf(v)) {
        s = (w >= 9 ? "Infinity" : "Inf");
        if (v < 0) s = "-" + s;
    }
    else {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.*E", d, (double)v);
        s = buf;
    }
    return fjust(s, w);
}

/* ------------------------------------------------------------------ */
/*                  BLAS-1 kernels (same order as Fortran)             */
/* ------------------------------------------------------------------ */

// dnrm2 from lsmrModule_csr.f90 (scaled sum of squares, float)
float dnrm2(int n, const float *x)
{
    if (n < 1) return 0.0f;
    if (n == 1) return std::abs(x[0]);

    float scale = 0.0f, ssq = 1.0f;
    for (int i = 0; i < n; i++) {
        if (x[i] != 0.0f) {
            float absxi = std::abs(x[i]);
            if (scale < absxi) {
                float t = scale / absxi;
                ssq = 1.0f + ssq * (t * t);
                scale = absxi;
            }
            else {
                float t = absxi / scale;
                ssq = ssq + t * t;
            }
        }
    }
    return scale * std::sqrt(ssq);
}

// x = sa * x
void dscal(int n, float sa, float *__restrict x)
{
    for (int i = 0; i < n; i++) x[i] = sa * x[i];
}

// d2norm = sqrt(a**2 + b**2) with precautions to avoid overflow
float d2norm(float a, float b)
{
    float scale = std::abs(a) + std::abs(b);
    if (scale == 0.0f) return 0.0f;
    float as = a / scale, bs = b / scale;
    return scale * std::sqrt(as * as + bs * bs);
}

/* ------------------------------------------------------------------ */
/*                      CSR operator  A  and  A^T                      */
/* ------------------------------------------------------------------ */

// Sparse kernels. They are kept out of line so that the serial and the
// threaded code paths execute the very same machine code (identical rounding
// for any thread count).
//
//  * rows_Ax : y(i) += sum_j a(j)*x(ind(j)), j in row i, natural order.
//    Written like the reference C kernel (parallel.cpp, serial branch), so
//    the compiler treats it the same way (with g++ -O3 -march=native it is an
//    in-order vectorized reduction, bitwise identical to the reference).
//  * cols_ATy: x(c) += sum_j a(j)*y(row(j)) over the transposed matrix, rows
//    in increasing order == the order of the serial scatter loop of the
//    reference. The scatter loop is never vectorized (a*y+x contracted to an
//    fma by default), so vectorization is disabled here to get exactly the
//    same rounding as the scatter loop.
#if defined(__GNUC__) && !defined(__clang__)
#define LSMR_KERNEL __attribute__((noinline))
#define LSMR_KERNEL_NOVEC __attribute__((noinline, optimize("no-tree-vectorize")))
#elif defined(__clang__)
#define LSMR_KERNEL __attribute__((noinline))
#define LSMR_KERNEL_NOVEC __attribute__((noinline))
#else
#define LSMR_KERNEL
#define LSMR_KERNEL_NOVEC
#endif

LSMR_KERNEL void
rows_Ax(int r0, int r1, const int *__restrict indptr,
        const int *__restrict indices, const float *__restrict val,
        const float *__restrict x, float *__restrict y)
{
    for (int i = r0; i < r1; i++) {
        float s = y[i];
        for (int j = indptr[i]; j < indptr[i + 1]; j++) {
            s += val[j] * x[indices[j]];
        }
        y[i] = s;
    }
}

LSMR_KERNEL_NOVEC void
cols_ATy(int c0, int c1, const int *__restrict tptr,
         const int *__restrict tind, const float *__restrict tval,
         const float *__restrict y, float *__restrict x)
{
    for (int c = c0; c < c1; c++) {
        float s = x[c];
        for (int j = tptr[c]; j < tptr[c + 1]; j++) {
            s += tval[j] * y[tind[j]];
        }
        x[c] = s;
    }
}

// serial scatter x(ind(j)) += a(j) * y(i), rows in increasing order
LSMR_KERNEL void
rows_scatter_ATy(int m, const int *__restrict indptr,
                 const int *__restrict indices, const float *__restrict val,
                 const float *__restrict y, float *__restrict x)
{
    for (int i = 0; i < m; i++) {
        const float yi = y[i];
        for (int j = indptr[i]; j < indptr[i + 1]; j++) {
            x[indices[j]] += val[j] * yi;
        }
    }
}

class CsrOperator {
public:
    CsrOperator(int m, int n, const float *val, const int *indices,
                const int *indptr, int nthreads)
        : m_(m), n_(n), val_(val), indices_(indices), indptr_(indptr),
          nt_(std::max(nthreads, 1))
    {
#ifndef _OPENMP
        nt_ = 1;
#endif
        if (m_ <= 0 || n_ <= 0) nt_ = 1;
        const long nnz = (m_ > 0) ? (long)indptr_[m_] - indptr_[0] : 0;
        if (nnz < 4096) nt_ = 1;   // not worth threading
        if (nt_ == 1) return;

        // row blocks balanced by number of nonzeros (for A*x)
        rowPart_.resize(nt_ + 1);
        for (int t = 0; t <= nt_; t++) {
            long target = indptr_[0] + nnz * t / nt_;
            rowPart_[t] = (int)(std::lower_bound(indptr_, indptr_ + m_ + 1,
                                                 target) - indptr_);
        }
        rowPart_[0] = 0; rowPart_[nt_] = m_;

        // transpose (CSC of A == CSR of A^T); within each column the
        // entries keep the original row order -> A^T*y has exactly the
        // same summation order as the serial scatter loop.
        tptr_.setZero(n_ + 1);
        tind_.resize(nnz);
        tval_.resize(nnz);
        int *cnt = tptr_.data();
        for (long j = indptr_[0]; j < indptr_[m_]; j++) cnt[indices_[j] + 1]++;
        for (int c = 0; c < n_; c++) cnt[c + 1] += cnt[c];
        Eigen::VectorXi pos = tptr_.head(n_);
        for (int i = 0; i < m_; i++) {
            for (int j = indptr_[i]; j < indptr_[i + 1]; j++) {
                int p = pos[indices_[j]]++;
                tind_[p] = i;
                tval_[p] = val_[j];
            }
        }

        // column blocks balanced by number of nonzeros (for A^T*y)
        colPart_.resize(nt_ + 1);
        for (int t = 0; t <= nt_; t++) {
            int target = (int)(nnz * t / nt_);
            colPart_[t] = (int)(std::lower_bound(tptr_.data(),
                                tptr_.data() + n_ + 1, target) - tptr_.data());
        }
        colPart_[0] = 0; colPart_[nt_] = n_;
    }

    // y = sa * y + A * x   (Fortran: dscal(m,sa,y); y = y + A*x)
    void aprod1(float sa, const float *__restrict x, float *__restrict y) const
    {
        if (nt_ == 1) {
            dscal(m_, sa, y);
            rows_Ax(0, m_, indptr_, indices_, val_, x, y);
            return;
        }
        #pragma omp parallel num_threads(nt_)
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num(), nthr = omp_get_num_threads();
#else
            const int tid = 0, nthr = 1;
#endif
            // blocks are fixed; works also if the team is smaller than nt_
            for (int t = tid; t < nt_; t += nthr) {
                int r0 = rowPart_[t], r1 = rowPart_[t + 1];
                dscal(r1 - r0, sa, y + r0);
                rows_Ax(r0, r1, indptr_, indices_, val_, x, y);
            }
        }
    }

    // x = sa * x + A^T * y  (Fortran: dscal(n,sa,x); x = x + A'*y)
    void aprod2(float sa, float *__restrict x, const float *__restrict y) const
    {
        if (nt_ == 1) {
            dscal(n_, sa, x);
            rows_scatter_ATy(m_, indptr_, indices_, val_, y, x);
            return;
        }
        #pragma omp parallel num_threads(nt_)
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num(), nthr = omp_get_num_threads();
#else
            const int tid = 0, nthr = 1;
#endif
            for (int t = tid; t < nt_; t += nthr) {
                int c0 = colPart_[t], c1 = colPart_[t + 1];
                dscal(c1 - c0, sa, x + c0);
                cols_ATy(c0, c1, tptr_.data(), tind_.data(), tval_.data(),
                         y, x);
            }
        }
    }

private:
    int m_, n_;
    const float *val_;
    const int *indices_, *indptr_;
    int nt_;
    Eigen::VectorXi rowPart_, colPart_;
    Eigen::VectorXi tptr_, tind_;
    Eigen::VectorXf tval_;
};

const char *const kMsg[8] = {
    "The exact solution is  x = 0                         ",
    "Ax - b is small enough, given atol, btol             ",
    "The least-squares solution is good enough, given atol",
    "The estimate of cond(Abar) has exceeded conlim       ",
    "Ax - b is small enough for this machine              ",
    "The LS solution is good enough for this machine      ",
    "Cond(Abar) seems to be too large for this machine    ",
    "The iteration limit has been reached                 "};

const char *const kEnter = " Enter LSMR.  ";
const char *const kExit  = " Exit  LSMR.  ";

void print_heading(bool damped)
{
    if (damped) {
        std::printf("\n   Itn       x(1)           norm rbar    Abar'rbar"
                    " Compatible    LS    norm Abar cond Abar\n");
    }
    else {
        std::printf("\n   Itn       x(1)            norm r         A'r   "
                    " Compatible    LS      norm A    cond A\n");
    }
}

} // namespace

extern "C" {

void LSMR_csr_cpp(int m, int n, const float *val, const int *indices,
                  const int *indptr, const float *b, float damp, float atol,
                  float btol, float conlim, int itnlim, int localSize, float *x,
                  int *istop, int *itn, float *normA, float *condA,
                  float *normr, float *normAr, float *normx, int verbose,
                  int num_threads)
{
    const float zero = 0.0f, one = 1.0f;
    m = std::max(m, 0);
    n = std::max(n, 0);

    const int localVecs = std::max(0, std::min(localSize, std::min(m, n)));
    const bool show = verbose > 0;
    if (show) {
        std::printf("\n\n%s     Least-squares solution of  Ax = b\n", kEnter);
        std::printf(" The matrix  A  has%s rows   and%s columns\n",
                    fI(m, 7).c_str(), fI(n, 7).c_str());
        std::printf(" damp   =%s\n", fES(damp, 22, 14).c_str());
        std::printf(" atol   =%s%15sconlim =%s\n", fES(atol, 10, 2).c_str(), "",
                    fES(conlim, 10, 2).c_str());
        std::printf(" btol   =%s%15sitnlim =%s\n", fES(btol, 10, 2).c_str(), "",
                    fI(itnlim, 10).c_str());
        std::printf(" localSize (no. of vectors for local reorthogonalization) =%s\n",
                    fI(localVecs, 7).c_str());
    }

    const int pfreq = 20;   // print frequency (for repeating the heading)
    int pcount = 0;         // print counter
    const bool damped = damp > zero;

    CsrOperator A(m, n, val, indices, indptr, num_threads);

    // work vectors
    Eigen::VectorXf u(m), v(n), h(n), hbar(n);
    Eigen::Map<Eigen::VectorXf> xv(x, n);

    // Set up the first vectors u and v for the bidiagonalization.
    // These satisfy  beta*u = b,  alpha*v = A(transpose)*u.
    if (m > 0) std::memcpy(u.data(), b, sizeof(float) * m);
    v.setZero();
    xv.setZero();

    float alpha = zero;
    float beta = dnrm2(m, u.data());
    if (beta > zero) {
        dscal(m, one / beta, u.data());
        A.aprod2(one, v.data(), u.data());   // v = A'*u  (v == 0)
        alpha = dnrm2(n, v.data());
    }
    if (alpha > zero) {
        dscal(n, one / alpha, v.data());
    }

    float normb = beta;
    *normAr = alpha * beta;
    if (*normAr == zero) {
        // Fortran jumps to label 800 here and leaves istop, itn, normA,
        // condA, normr, normx undefined; give them their exact values.
        *istop = 0;
        *itn = 0;
        *normA = alpha;
        *condA = zero;
        *normr = beta;
        *normx = zero;
        if (show) {
            std::printf("\n%s     istop  =%s%15sitn    =%s\n", kExit,
                        fI(*istop, 2).c_str(), "", fI(*itn, 8).c_str());
            std::printf("%s     normA  =%s     condA  =%s\n", kExit,
                        fES(*normA, 12, 5).c_str(), fES(*condA, 12, 5).c_str());
            std::printf("%s     normb  =%s     normx  =%s\n", kExit,
                        fES(normb, 12, 5).c_str(), fES(*normx, 12, 5).c_str());
            std::printf("%s     normr  =%s     normAr =%s\n", kExit,
                        fES(*normr, 12, 5).c_str(), fES(*normAr, 12, 5).c_str());
            std::printf("%s     %s\n", kExit, kMsg[*istop]);
            std::fflush(stdout);
        }
        return;
    }

    // Initialization for local reorthogonalization.
    bool localOrtho = false, localVQueueFull = false;
    int localPointer = 0;          // 0-based index of the last stored vector
    Eigen::MatrixXf localV;
    if (localVecs > 0) {
        localV.resize(n, localVecs);
        localPointer = 0;
        localOrtho = true;
        localVQueueFull = false;
        localV.col(0) = v;
    }

    // Initialize variables for 1st iteration.
    int it = 0;
    float zetabar = alpha * beta;
    float alphabar = alpha;
    float rho = 1, rhobar = 1, cbar = 1, sbar = 0;

    h = v;
    hbar.setZero();

    // Initialize variables for estimation of ||r||.
    float betadd = beta, betad = 0, rhodold = 1, tautildeold = 0,
          thetatilde = 0, zeta = 0, d = 0;

    // Initialize variables for estimation of ||A|| and cond(A).
    float normA2 = alpha * alpha;
    float maxrbar = 0, minrbar = 1e+30f;

    // Items for use in stopping rules.
    int istp = 0;
    float ctol = zero;
    if (conlim > zero) ctol = one / conlim;
    float nrmr = beta, nrmA = 0, cndA = 0, nrmAr = alpha * beta, nrmx = 0;
    float test1, test2, test3, t1, rtol;

    if (show) {
        print_heading(damped);
        test1 = one;
        test2 = alpha / beta;
        std::printf("%s%s%s%s%s%s\n", fI(it, 6).c_str(),
                    fES(n > 0 ? xv[0] : 0.0f, 17, 9).c_str(),
                    fES(nrmr, 17, 9).c_str(), fES(nrmAr, 10, 2).c_str(),
                    fES(test1, 10, 2).c_str(), fES(test2, 10, 2).c_str());
    }

    float *pu = u.data(), *pv = v.data(), *ph = h.data(),
          *phbar = hbar.data(), *px = x;

    //===================================================================
    // Main iteration loop.
    //===================================================================
    while (true) {
        it = it + 1;

        // Perform the next step of the bidiagonalization:
        //     beta*u = A*v  - alpha*u,
        //    alpha*v = A'*u -  beta*v.
        A.aprod1(-alpha, pv, pu);            // u = -alpha*u + A*v
        beta = dnrm2(m, pu);

        if (beta > zero) {
            dscal(m, one / beta, pu);
            if (localOrtho) {
                // Store old v into the circular buffer localV.
                if (localPointer < localVecs - 1) {
                    localPointer = localPointer + 1;
                }
                else {
                    localPointer = 0;
                    localVQueueFull = true;
                }
                localV.col(localPointer) = v;
            }
            A.aprod2(-beta, pv, pu);         // v = -beta*v + A'*u

            if (localOrtho) {
                // Local reorthogonalization of new v.
                int limit = localVQueueFull ? localVecs : localPointer + 1;
                for (int k = 0; k < limit; k++) {
                    const float *lv = localV.col(k).data();
                    float dd = 0.0f;
                    for (int i = 0; i < n; i++) dd += pv[i] * lv[i];
                    for (int i = 0; i < n; i++) pv[i] = pv[i] - dd * lv[i];
                }
            }
            alpha = dnrm2(n, pv);
            if (alpha > zero) {
                dscal(n, one / alpha, pv);
            }
        }

        // At this point, beta = beta_{k+1}, alpha = alpha_{k+1}.

        // Construct rotation Qhat_{k,2k+1}.
        float alphahat = d2norm(alphabar, damp);
        float chat = alphabar / alphahat;
        float shat = damp / alphahat;

        // Use a plane rotation (Q_i) to turn B_i to R_i.
        float rhoold = rho;
        rho = d2norm(alphahat, beta);
        float c = alphahat / rho;
        float s = beta / rho;
        float thetanew = s * alpha;
        alphabar = c * alpha;

        // Use a plane rotation (Qbar_i) to turn R_i^T into R_i^bar.
        float rhobarold = rhobar;
        float zetaold = zeta;
        float thetabar = sbar * rho;
        float rhotemp = cbar * rho;
        rhobar = d2norm(cbar * rho, thetanew);
        cbar = cbar * rho / rhobar;
        sbar = thetanew / rhobar;
        zeta = cbar * zetabar;
        zetabar = -(sbar * zetabar);

        // Update h, h_hat, x.
        {
            const float c1 = thetabar * rho / (rhoold * rhobarold);
            const float c2 = zeta / (rho * rhobar);
            const float c3 = thetanew / rho;
            for (int i = 0; i < n; i++) phbar[i] = ph[i] - c1 * phbar[i];
            for (int i = 0; i < n; i++) px[i] = px[i] + c2 * phbar[i];
            for (int i = 0; i < n; i++) ph[i] = pv[i] - c3 * ph[i];
        }

        // Estimate ||r||.
        // Apply rotation Qhat_{k,2k+1}.
        float betaacute = chat * betadd;
        float betacheck = -(shat * betadd);

        // Apply rotation Q_{k,k+1}.
        float betahat = c * betaacute;
        betadd = -(s * betaacute);

        // Apply rotation Qtilde_{k-1}.
        float thetatildeold = thetatilde;
        float rhotildeold = d2norm(rhodold, thetabar);
        float ctildeold = rhodold / rhotildeold;
        float stildeold = thetabar / rhotildeold;
        thetatilde = stildeold * rhobar;
        rhodold = ctildeold * rhobar;
        betad = -(stildeold * betad) + ctildeold * betahat;

        tautildeold = (zetaold - thetatildeold * tautildeold) / rhotildeold;
        float taud = (zeta - thetatilde * tautildeold) / rhodold;
        d = d + betacheck * betacheck;
        nrmr = std::sqrt(d + (betad - taud) * (betad - taud) + betadd * betadd);

        // Estimate ||A||.
        normA2 = normA2 + beta * beta;
        nrmA = std::sqrt(normA2);
        normA2 = normA2 + alpha * alpha;

        // Estimate cond(A).
        maxrbar = std::max(maxrbar, rhobarold);
        if (it > 1) minrbar = std::min(minrbar, rhobarold);
        cndA = std::max(maxrbar, rhotemp) / std::min(minrbar, rhotemp);

        // Test for convergence.
        nrmAr = std::abs(zetabar);
        nrmx = dnrm2(n, px);

        test1 = nrmr / normb;
        test2 = nrmAr / (nrmA * nrmr);
        test3 = one / cndA;
        t1 = test1 / (one + nrmA * nrmx / normb);
        rtol = btol + atol * nrmA * nrmx / normb;

        if (it >= itnlim) istp = 7;
        if (one + test3 <= one) istp = 6;
        if (one + test2 <= one) istp = 5;
        if (one + t1 <= one) istp = 4;

        if (test3 <= ctol) istp = 3;
        if (test2 <= atol) istp = 2;
        if (test1 <= rtol) istp = 1;

        // See if it is time to print something.
        if (show) {
            bool prnt = false;
            if (n <= 40) prnt = true;
            if (it <= 10) prnt = true;
            if (it >= itnlim - 10) prnt = true;
            if (it % 10 == 0) prnt = true;
            if (test3 <= 1.1f * ctol) prnt = true;
            if (test2 <= 1.1f * atol) prnt = true;
            if (test1 <= 1.1f * rtol) prnt = true;
            if (istp != 0) prnt = true;

            if (prnt) {
                if (pcount >= pfreq) {
                    pcount = 0;
                    print_heading(damped);
                }
                pcount = pcount + 1;
                std::printf("%s%s%s%s%s%s%s%s\n", fI(it, 6).c_str(),
                            fES(n > 0 ? px[0] : 0.0f, 17, 9).c_str(),
                            fES(nrmr, 17, 9).c_str(), fES(nrmAr, 10, 2).c_str(),
                            fES(test1, 10, 2).c_str(), fES(test2, 10, 2).c_str(),
                            fES(nrmA, 10, 2).c_str(), fES(cndA, 10, 2).c_str());
            }
        }

        if (istp != 0) break;
    }

    // Decide if istop = 2 or 3.
    if (damped && istp == 2) istp = 3;

    *istop = istp;
    *itn = it;
    *normA = nrmA;
    *condA = cndA;
    *normr = nrmr;
    *normAr = nrmAr;
    *normx = nrmx;

    if (show) {
        std::printf("\n%s     istop  =%s%15sitn    =%s\n", kExit,
                    fI(istp, 2).c_str(), "", fI(it, 8).c_str());
        std::printf("%s     normA  =%s     condA  =%s\n", kExit,
                    fES(nrmA, 12, 5).c_str(), fES(cndA, 12, 5).c_str());
        std::printf("%s     normb  =%s     normx  =%s\n", kExit,
                    fES(normb, 12, 5).c_str(), fES(nrmx, 12, 5).c_str());
        std::printf("%s     normr  =%s     normAr =%s\n", kExit,
                    fES(nrmr, 12, 5).c_str(), fES(nrmAr, 12, 5).c_str());
        std::printf("%s     %s\n", kExit, kMsg[istp]);
        std::fflush(stdout);
    }
}

} // extern "C"
