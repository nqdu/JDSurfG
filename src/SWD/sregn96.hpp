#ifndef JDSURFG_SWD_SREGN96_H_
#define JDSURFG_SWD_SREGN96_H_

/**
 * Thread-safe C++ port of sregn96.f90 (Rayleigh-wave eigenfunctions, group
 * velocity and phase/group velocity sensitivity kernels, Computer Programs
 * in Seismology). Same arguments and semantics as sregn96_ / sregnpu_
 * declared in SWD/swd.hpp, see there for the documentation.
 */
extern "C" {

void sregn96_cpp(const float *thk,const float *vp,const float *vs,const float *rhom,
                 int nlayer,const double *t,double *cp,double *cg,double *dispu,
                 double *dispw,double *stressu,double *stressw,
                 double *dc2da,double *dc2db,double *dc2dh,
                 double *dc2dr,int iflsph);

void sregnpu_cpp(const float *thk,const float *vp,const float *vs,const float *rhom,
                 int nlayer,const double *t,double *cp,double *cg,double *dispu,
                 double *dispw,double *stressu,double *stressw,
                 double *t1,double *cp1,double *t2,double *cp2,
                 double *dc2da,double *dc2db,double *dc2dh,double *dc2dr,
                 double *du2da,double *du2db,double *du2dh,double *du2dr,
                 int iflsph);
}

#endif // JDSURFG_SWD_SREGN96_H_
