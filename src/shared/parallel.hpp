#ifndef JDSURFG_SHARED_PARALLEL_H_
#define JDSURFG_SHARED_PARALLEL_H_

#include <omp.h>
void allocate_tasks(int ntasks,int nprocs,int myrank, int &start,int &end);

extern "C" {
/**
 * @brief sparse CSR product, mode 1: y = y + A @ x, mode 2: x = x + A.T @ y
 * @param x shape(col)
 * @param y shape(row)
 * @param indices,indptr,data CSR arrays of A (0-based)
 * @param row,col shape of A
 * @param nprocs # of threads used
 */
void myaprod_csr(int mode,float * __restrict x, float * __restrict y,
                 const int *indices,const int *indptr,int row,int col,
                 const float *data,int nprocs);
}

#endif // end JDSURFG_SHARED_PARALLEL_H_
