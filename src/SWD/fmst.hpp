#ifndef JDSURFG_SWD_FMST_HPP_
#define JDSURFG_SWD_FMST_HPP_

/**
 * @file fmst.hpp
 * @brief C++ port of the 2-D spherical fast-marching surface-wave
 *        tomography kernel (fmm.f90 + fmst.f90, FMST by N. Rawlinson,
 *        modified by H. Fang and N. Du).
 *
 * All state lives in an fmst::FMST object (no globals, no statics), so one
 * object per OpenMP thread is thread safe.  Typical use, replacing the
 * Fortran bind(c) interface fmst_init/run/reset/raypath/finalize:
 *
 *   fmst::FMST fm(nx,ny,lat0,lon0,dlat,dlon);           // fmst_init
 *   fm.run(&vc(0,idx),srcx,srcz,rcx,rcz,nr,ttime);      // fmst_run
 *   fm.reset(&vout(0,idx));                             // fmst_reset
 *   float t = fm.raypath(srcx,srcz,rcx[i],rcz[i],fdm);  // fmst_raypath
 *   // destructor (or fm.finalize())                    // fmst_finalize
 *
 * The object may be reused for any number of run()/reset()/raypath()
 * sequences with the same grid (no need to re-init per source).
 *
 * Arithmetic is single precision exactly where the Fortran uses REAL(4).
 */

#include <Eigen/Core>
#include "constants.hpp"
#include <vector>

namespace fmst {

class FMST {
public:
    typedef Eigen::Matrix<float,Eigen::Dynamic,Eigen::Dynamic> fmat;
    typedef Eigen::Matrix<int,Eigen::Dynamic,Eigen::Dynamic>   imat;

    FMST() = default;

    /**
     * @brief same as init()
     */
    FMST(int nx,int ny,float goxdf,float gozdf,float dvxdf,float dvzdf);

    /**
     * @brief initialize (equivalent to fmst_init)
     * @param nx,ny         grid dimension in lat/lon direction (incl. the
     *                      B-spline boundary layer)
     * @param goxdf,gozdf   upper left grid point lat/lon, in deg
     * @param dvxdf,dvzdf   grid interval in lat/lon, in deg
     */
    void init(int nx,int ny,float goxdf,float gozdf,float dvxdf,float dvzdf);

    /**
     * @brief compute the travel-time field from a source and the travel
     *        times at the receivers (equivalent to fmst_run)
     * @param velf  velocity map, shape(nx,ny), column major (double)
     * @param srcx,srcz source colat/lon, in rad
     * @param rcx,rcz   receiver colat/lon, in rad, shape(nr)
     * @param nr        # of receivers
     * @param ttime     output travel times, shape(nr)
     */
    void run(const double *velf,float srcx,float srcz,
             const float *rcx,const float *rcz,int nr,float *ttime);

    /**
     * @brief set the velocity model used by raypath() to integrate travel
     *        time / Frechet kernel (equivalent to fmst_reset)
     * @param velin velocity map, shape(nx,ny), column major (double)
     */
    void reset(const double *velin);

    /**
     * @brief trace a ray in the travel-time field of the last run(), compute
     *        the Frechet kernel and the travel time integrated along the
     *        ray using the model given to reset() (equivalent to fmst_raypath).
     *        If reset() was not called after the last run(), the run() model
     *        is used.
     * @param scx,scz  source colat/lon, in rad (should be the run() source)
     * @param rcx,rcz  receiver colat/lon, in rad
     * @param fdm      output Frechet kernel, shape(nx,ny), column major
     * @return travel time along the ray
     */
    float raypath(float scx,float scz,float rcx,float rcz,float *fdm);

    /**
     * @brief release all memory (equivalent to fmst_finalize)
     */
    void finalize();

    // ---- read-only access to internal results (coarse propagation grid,
    //      shape(nnz,nnx): row = lon node, col = colat node)
    const fmat &traveltime_field() const { return ttn_; }
    const fmat &velocity_field()   const { return veln_; }
    const fmat &reset_velocity_field() const { return velnew_; }
    // refined source grid of the last run(), shape(nnzr,nnxr)
    const fmat &refined_traveltime_field() const { return ttnr_; }
    const imat &refined_status() const { return nstsr_; }
    const fmat &refined_velocity_field() const { return velr_; }
    int nnx() const { return nnx_; }
    int nnz() const { return nnz_; }

    /**
     * @brief Fortran quirk switch (default true = reproduce fmst.f90).
     *  In fmst.f90 the refined source-grid march stops as soon as it reaches
     *  the right/bottom edge of the refined box even when that edge is the
     *  model boundary (vnr/vnb are compared with the refined dimensions).
     *  With false, the intended test (against the coarse dimensions) is used.
     *  Either way, if the quirk leaves the coarse narrow band empty (Fortran
     *  then reads uninitialised memory), the intended test is used for that
     *  source (see refine_fallback_used()).
     */
    void set_fortran_quirks(bool on) { fortran_quirks_ = on; }
    bool refine_fallback_used() const { return refine_fallback_; }
    bool ray_hit_boundary() const { return rbint_ != 0; }
    // false if the last raypath() did not reach the source within nnx*nnz
    // steps (Fortran then returns an undefined travel time)
    bool ray_converged() const { return ray_converged_; }

private:
    // ---------- narrow band: indexed binary min-heap -----------------------
    // Same tree discipline as the Fortran addtree/downtree/updtree (strict
    // comparisons, sift-up only on update), so the order in which nodes are
    // frozen is identical.  Keys are cached in the heap nodes (contiguous),
    // the heap position of node id is stored in the status array (>0).
    class NarrowBand {
    public:
        void attach(int *pos) { pos_ = pos; n_ = 0; }
        bool empty() const { return n_ == 0; }
        int  top() const { return h_[1].id; }
        void push(int id,float t);
        void pop();
        void update(int id,float t);
    private:
        struct Node { float t; int id; };
        std::vector<Node> h_;   // 1-based
        int n_ = 0;
        int *pos_ = nullptr;
    };

    // a propagation grid (coarse or refined source grid)
    struct Grid {
        int nnx,nnz;
        float gox,goz,dnx,dnz;
        const float *vel;   // (nnz,nnx)
        float *tt;          // (nnz,nnx)
        int *sts;           // (nnz,nnx) -1 far, 0 alive, >0 heap position
        const float *risti; // earth*sin(gox+ix*dnx), size nnx
    };

    void gridder(const double *pv,fmat &veln);
    void bsplrefine();
    void travel(Grid &g,float scx,float scz,int urg);
    void fouds2(const Grid &g,int iz,int ix) const;
    bool map_refined_to_coarse();
    float srtimes(float scx,float scz,float rcx,float rcz) const;
    float interp_vel(const fmat &v,float x,float z,int ipx,int ipz) const;

    // ---- parameters (same names as module globalp)
    int gdx_ = 8, gdz_ = 8, asgr_ = 1, sgdl_ = 8, sgs_ = 8;
    float earth_ = (float)EARTH_RADIUS;
    int nvx_ = 0, nvz_ = 0;          // B-spline vertices
    int nnx_ = 0, nnz_ = 0;          // coarse propagation grid
    float gox_ = 0, goz_ = 0, dnx_ = 0, dnz_ = 0, dvx_ = 0, dvz_ = 0;

    // refined source grid (geometry of last run)
    int vnl_ = 0, vnr_ = 0, vnt_ = 0, vnb_ = 0;  // 1-based coarse bounds
    int nnxr_ = 0, nnzr_ = 0;
    float goxr_ = 0, gozr_ = 0, dnxr_ = 0, dnzr_ = 0;
    int rbint_ = 0;
    int exit_nnx_ = 0, exit_nnz_ = 0;   // dims used by the refined exit test
    bool fortran_quirks_ = true;
    bool refine_fallback_ = false;
    bool ray_converged_ = true;
    bool has_velnew_ = false;

    // ---- arrays (column major)
    fmat velv_;                 // (nvx+2,nvz+2) B-spline vertex values
    fmat veln_, ttn_;           // (nnz,nnx) coarse grid
    imat nsts_;                 // (nnz,nnx)
    fmat velnew_;               // (nnz,nnx) model given to reset()
    fmat velr_, ttnr_;          // (nnzr,nnxr) refined source grid
    imat nstsr_;                // (nnzr,nnxr)
    std::vector<float> risti_, ristir_;
    std::vector<float> rgx_, rgz_;   // ray path work space
    NarrowBand band_;
};

} // namespace fmst

#endif // JDSURFG_SWD_FMST_HPP_
