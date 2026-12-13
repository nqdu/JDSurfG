#ifndef JDSURFG_SWD_SLEGN96_H_
#define JDSURFG_SWD_SLEGN96_H_

/**
 * Thread-safe C++ port of slegn96.f90 (Love-wave eigenfunctions, group
 * velocity and phase/group velocity sensitivity kernels, Computer Programs
 * in Seismology). Same arguments and semantics as slegn96_ / slegnpu_
 * declared in SWD/swd.hpp, see there for the documentation.
 */
extern "C" {

void slegn96_cpp(const float *thk,const float *vs,const float *rhom,int nlayer,
                 const double *t,double *cp,double *cg,double *disp,
                 double *stress,double *dc2db,double *dc2dh,
                 double *dc2dr,int iflsph);

void slegnpu_cpp(float *thk,float *vs,float *rhom,int nlayer,
                 const double *t,double *cp,double *cg,double *disp,
                 double *stress,double *t1,double *cp1,double *t2,double *cp2,
                 double *dc2db,double *dc2dh,double *dc2dr,
                 double *du2db,double *du2dh,double *du2dr,
                 int iflsph);
}

#endif // JDSURFG_SWD_SLEGN96_H_
