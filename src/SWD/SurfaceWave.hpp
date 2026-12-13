#ifndef JDSURFG_SWD_SURFACEWAVE_H_
#define JDSURFG_SWD_SURFACEWAVE_H_

#include "numerical.hpp"
#include <string>
#include <vector>

// FMST: fast marching surface wave tomography (C++ port, see SWD/fmst.hpp)
#include "SWD/fmst.hpp"

struct StationPair
{
    std::string wavetype;
    int counter; // data counter
    int period_idx; // which period, 0 for minimum period used and >0 for else
    int mode; // which mode, 0 for fundamental and >=1 for higher modes
    int nr; // no. of receivers

    float srcx,srcz; // source station colat and lon, in rad
    std::vector<float> rcx,rcz;// receiver station coordinates, colat and lon ,in rad
    std::vector<float> dist,obstime; // distance and traveltime

    StationPair(std::string wavetp,int count,int mode,int p_idx,int nrcv,float scx,float scz)
    {
        wavetype = wavetp;
        counter = count;
        period_idx = p_idx;
        nr = nrcv;
        srcx = scx;
        srcz = scz;
        rcx.resize(nr);
        rcz.resize(nr);
        dist.resize(nr);
        obstime.resize(nr);
        this -> mode = mode;
    }

};

class RayTracingFMM
{
public:
    ivec kmaxRc,kmaxRg,kmaxLc,kmaxLg;
    int kmax;
    dmat2 tRc,tRg,tLc,tLg; // period vector for each mode tRc(mode,nt)
    fvec obst,sta_dist; // observations and gc distance in km
    std::vector<StationPair> Pairs;

private:
    // local 1-D model depth
    fmat3 depth;

    // model parameters (geographic, as given in the input files)
    float lon0,lat0; // upper left lon/lat in deg
    float dlon,dlat; // model spacing, in deg

    // geocentric propagation grid used by FMST (built in set_model).
    // Geographic latitudes are converted to geocentric ones; since the
    // converted nodes are not equally spaced, a uniform geocentric grid of
    // nlatc nodes and spacing dlatc (= smallest converted spacing) covering
    // the converted domain (slightly enlarged, centred) is used, and fields
    // are linearly interpolated along latitude:
    //   v_c(k) = (1-wc[k]) * v_g(ic0[k]) + wc[k] * v_g(ic0[k]+1)
    // Longitudes are unchanged.
    int nlatc;
    float lat0c,dlatc; // geocentric upper latitude and spacing, in deg
    std::vector<int> ic0;
    std::vector<float> wc;

public:
    void travel_time(const fmat3 &vs,fvec &data) const;
    int frechet_matrix(const fmat3 &vs,fvec &data,const std::string &outfile) const;
    void compute_grad(const fmat3 &vs,fvec &data,fvec &grad) const;
    void write_syn(const fvec &dsyn, const std::string &outfile) const;
    void set_model(const fmat3 &dep,float goxd,float gozd,float dvxd,float dvzd);
    void read_swd_data(const std::string &datafile);

private:
    void get_2d_map(const fmat3 &vs,dmat2 &vc,dmat2 &vout) const;
    void get_1d_kernel(const fmat3 &vs,dmat2 &vc,dmat2 &vout,dmat3 &kernel ) const;
    int get_period_index(int idx,int mode,const std::string &wavetp) const ;

    // geographic -> geocentric helpers for FMST
    void map_to_geocentric(const double *vg,int ny,std::vector<double> &vc) const;
    void kernel_to_geographic(const float *fdmc,int ny,float *fdmg) const;
    void pair_to_geocentric(const StationPair &p,float &scx,std::vector<float> &rcx) const;
};

#endif // end JDSURFG_SWD_SURFACEWAVE_H_
