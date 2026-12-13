// unit test for the C++ LSMR (LSMR_csr_cpp):
//  1. random sparse overdetermined system: LSMR solution vs dense
//     double-precision least squares (normal equations via Eigen QR)
//  2. damped problem: compare with the dense solution of (A^T A + d^2 I) x = A^T b
//  3. same result (to rounding) with several threads
#include <Eigen/Dense>
#include <cstring>
#include <random>
#include <vector>
#include "shared/lsmr.hpp"
#include "check.hpp"

struct CSR {
    int m, n;
    std::vector<float> val;
    std::vector<int> indices, indptr;
};

static CSR random_csr(int m, int n, int nnz_row, std::mt19937 &gen) {
    CSR A;
    A.m = m; A.n = n;
    A.indptr.push_back(0);
    std::uniform_int_distribution<int> col(0, n - 1);
    std::uniform_real_distribution<float> u(-1.0f, 1.0f);
    for (int i = 0; i < m; i++) {
        // make every column appear (keeps A full column rank)
        std::vector<int> cols = {i % n};
        while ((int)cols.size() < nnz_row) {
            int c = col(gen);
            bool dup = false;
            for (int c1 : cols) dup |= (c1 == c);
            if (!dup) cols.push_back(c);
        }
        for (int c : cols) {
            A.indices.push_back(c);
            A.val.push_back(u(gen) + (c == i % n ? 2.0f : 0.0f));
        }
        A.indptr.push_back((int)A.indices.size());
    }
    return A;
}

static Eigen::MatrixXd dense(const CSR &A) {
    Eigen::MatrixXd D = Eigen::MatrixXd::Zero(A.m, A.n);
    for (int i = 0; i < A.m; i++)
        for (int p = A.indptr[i]; p < A.indptr[i + 1]; p++)
            D(i, A.indices[p]) += A.val[p];
    return D;
}

static std::vector<float> solve(const CSR &A, const std::vector<float> &b,
                                float damp, int nthreads, int *istop_out) {
    std::vector<float> x(A.n);
    int istop, itn;
    float normA, condA, normr, normAr, normx;
    LSMR_csr_cpp(A.m, A.n, A.val.data(), A.indices.data(), A.indptr.data(),
                 b.data(), damp, 1e-7f, 1e-7f, 1e8f, 4 * A.n, 10, x.data(),
                 &istop, &itn, &normA, &condA, &normr, &normAr, &normx, 0,
                 nthreads);
    *istop_out = istop;
    return x;
}

int main() {
    std::mt19937 gen(12345);
    std::normal_distribution<float> nd(0.0f, 1.0f);

    const int m = 400, n = 120;
    CSR A = random_csr(m, n, 8, gen);
    Eigen::MatrixXd D = dense(A);

    // consistent rhs from a known model, plus a little noise
    Eigen::VectorXd xtrue(n);
    for (int j = 0; j < n; j++) xtrue[j] = nd(gen);
    Eigen::VectorXd bd = D * xtrue;
    std::vector<float> b(m);
    for (int i = 0; i < m; i++) b[i] = (float)(bd[i] + 0.01 * nd(gen));
    for (int i = 0; i < m; i++) bd[i] = b[i];

    for (float damp : {0.0f, 0.5f, 2.0f}) {
        // dense reference
        Eigen::MatrixXd N = D.transpose() * D;
        N.diagonal().array() += (double)damp * damp;
        Eigen::VectorXd xref = N.ldlt().solve(D.transpose() * bd);

        int istop;
        std::vector<float> x = solve(A, b, damp, 1, &istop);
        CHECK(istop >= 1 && istop <= 3, "damp %g: istop = %d", damp, istop);
        double err = 0, nrm = 0;
        for (int j = 0; j < n; j++) {
            err += (x[j] - xref[j]) * (x[j] - xref[j]);
            nrm += xref[j] * xref[j];
        }
        double rel = std::sqrt(err / nrm);
        printf("damp %4.1f: ||x - xref|| / ||xref|| = %.2e (istop %d)\n", damp, rel, istop);
        CHECK(rel < 1e-4, "damp %g: relative error %g", damp, rel);

        // multi-threaded products (A^T y uses atomics in myaprod_csr, so
        // only agreement to rounding is expected)
        for (int nt : {2, 3}) {
            int istop2;
            std::vector<float> x2 = solve(A, b, damp, nt, &istop2);
            double d = 0;
            for (int j = 0; j < n; j++) d += (x2[j] - x[j]) * (x2[j] - x[j]);
            d = std::sqrt(d / nrm);
            CHECK(d < 1e-5, "damp %g: %d threads differs from 1 thread by %g", damp, nt, d);
        }
    }

    // zero rhs gives zero solution
    {
        std::vector<float> b0(m, 0.0f);
        int istop;
        std::vector<float> x = solve(A, b0, 0.0f, 1, &istop);
        double s = 0;
        for (float v : x) s += std::fabs(v);
        CHECK(s == 0.0, "zero rhs: |x|_1 = %g", s);
    }

    return test_result("test_lsmr");
}
