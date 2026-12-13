#ifndef JDSURFG_SHARED_SPHERICAL_H_
#define JDSURFG_SHARED_SPHERICAL_H_


// spherical distance
extern "C" {
float delsph(float colatrad1,float lonrad1,float colatrad2,
             float lonrad2);
}


/**
 * \brief geographic (geodetic) latitude -> geocentric latitude
 *  tan(lat_c) = (1-e^2) tan(lat_g), 1-e^2 = 0.993277, with a linearised
 *  form within 0.05 rad of the poles. Used by every solver (gravity,
 *  surface wave) so that both map the geographic input identically.
 * \param hlat geographic latitude, in rad
 * \return geocentric latitude, in rad
 */
double geographic_to_geocentric_lat(double hlat);

/**
 * \brief geographic colatitude -> geocentric colatitude, in rad
 */
float geographic_to_geocentric_colat(float colat);

#endif // end JDSURFG_SHARED_SPHERICAL_H_
