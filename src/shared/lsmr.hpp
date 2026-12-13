#ifndef JDSURFG_SHARED_LSMR_H_
#define JDSURFG_SHARED_LSMR_H_

/**
 * C++ port of src/shared/lsmrModule_csr.f90 (LSMR of Fong & Saunders,
 * single precision, CSR matrix, local reorthogonalization).
 *
 * Solves  min || (A; damp*I) x - (b; 0) ||_2   for a CSR matrix A (m x n):
 *   for row i, the column indices of its nonzeros are
 *   indices[indptr[i] : indptr[i+1]] with values val[same range] (0-based).
 *
 * Drop-in replacement for the Fortran routine bound as "LSMR_csr";
 * same argument list (val/indices/indptr/b are only read).
 *
 * @param m,n         rows / columns of A
 * @param val,indices,indptr  CSR arrays of A
 * @param b           rhs, shape(m)
 * @param damp        damping parameter (>= 0)
 * @param atol,btol   stopping tolerances
 * @param conlim      upper limit on cond(Abar)
 * @param itnlim      max # of iterations
 * @param localSize   # of v-vectors kept for local reorthogonalization (0 = off)
 * @param x           solution, shape(n) (output only)
 * @param istop       reason for termination (0..7, see the Fortran header)
 * @param itn         # of iterations performed
 * @param normA,condA,normr,normAr,normx  estimates of ||Abar||_F, cond(Abar),
 *                    ||rbar||, ||Abar' rbar||, ||x||
 * @param verbose     if > 0, print the LSMR log on stdout
 * @param num_threads # of OpenMP threads for the sparse mat-vec products,
 *                    computed by myaprod_csr (shared/parallel.cpp). With
 *                    num_threads > 1, A^T*y uses atomic updates, so results
 *                    may differ in the last bits between runs, and
 *                    myaprod_csr changes omp_set_num_threads while it runs:
 *                    do not call it concurrently from several threads.
 */
extern "C" {
void LSMR_csr_cpp(int m, int n, const float *val, const int *indices,
                  const int *indptr, const float *b, float damp, float atol,
                  float btol, float conlim, int itnlim, int localSize, float *x,
                  int *istop, int *itn, float *normA, float *condA,
                  float *normr, float *normAr, float *normx, int verbose,
                  int num_threads);
}

#endif // end JDSURFG_SHARED_LSMR_H_
