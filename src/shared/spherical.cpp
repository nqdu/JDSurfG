#include <cmath>
#include "constants.hpp"

/**
 * \brief compute great-circle distance in km between two points
 * \param colatrad1,lonrad1 colat and lon of point1, in rad
 * \param colatrad2,lonrad2 colat and lon of point2, in rad
 * \return del distance in km
 */
extern "C" float delsph(float colatrad1,float lonrad1,float colatrad2,
             float lonrad2)
{
    float R = (float)EARTH_RADIUS;
    float dlat,dlon,lat1,lat2,a,c;
    float del;
  
    dlat = colatrad2 - colatrad1;
    dlon = lonrad2 - lonrad1;
    lat1 = M_PI * 0.5 - colatrad1;
    lat2 =  M_PI * 0.5 - colatrad2;
    a = sin(dlat * 0.5 ) * sin(dlat * 0.5 ) + sin(dlon * 0.5) 
        * sin(dlon * 0.5) * cos(lat1) * cos(lat2);
    c = 2.0 * atan2(sqrt(a),sqrt(1-a));
    del = R * c;

    return del;
}
/**
 * \brief geographic (geodetic) latitude -> geocentric latitude, in rad
 *  (formula previously in gravity/transform.cpp: geogra2geocenlat)
 */
double geographic_to_geocentric_lat(double hlat)
{
    const double halfpi = 0.5 * M_PI;
    double x;
    if ((halfpi - std::fabs(hlat)) >= 0.05) {   // far away from the pole
        x = std::atan(0.993277 * std::tan(hlat));
    }
    else {                                      // special formula near pole
        if (hlat > 0)
            x = hlat / 0.993277 - 0.010632;
        else
            x = hlat / 0.993277 + 0.010632;
    }
    return x;
}

/**
 * \brief geographic colatitude -> geocentric colatitude, in rad
 */
float geographic_to_geocentric_colat(float colat)
{
    const double halfpi = 0.5 * M_PI;
    return (float)(halfpi - geographic_to_geocentric_lat(halfpi - (double)colat));
}
