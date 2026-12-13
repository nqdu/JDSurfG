#ifndef JDSURFG_SHARED_SMOOTHING_H_
#define JDSURFG_SHARED_SMOOTHING_H_

void smooth_pde_irregular(
    float* __restrict gradorg,
    int nx,int ny,int nz, const float *depth_ireg,
    float lat0,float lon0,
    float dx,float dy,
    float sigma_h,float sigma_v,
    bool smooth_in_km
);

/**
 * @brief Gaussian smoothing (convolution) of a 3-D array on a regular
 *        lat/lon/depth grid, see smoothing.cpp
 */
void smooth_sph(float* grad,int nx,int ny,int nz,
                float dx,float dy,float dz,
                float lat0,float lon0,float z0,
                float sigma_h,float sigma_v);

/**
 * @brief Gaussian smoothing of a 3-D array on a regular lat/lon/depth grid
 *        by solving the diffusion equation, see smoothing.cpp
 */
void smooth_sph_pde(float* gradin,int nx,int ny,int nz,
                    float dx,float dy,float dz,
                    float lat0,float lon0,float z0,
                    float sigma_h,float sigma_v);

#endif // end JDSURFG_SHARED_SMOOTHING_H_
