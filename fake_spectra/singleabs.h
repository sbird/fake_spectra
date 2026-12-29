#ifndef SINGLE_ABSORBER_H
#define SINGLE_ABSORBER_H

#include <algorithm>
#include <cmath>
#include <cassert>
#include "Faddeeva.h"
#include "fastvoigt.h"

/* Number of intervals used to integrate the SPH kernel for the column density,
 * and the minimum number used to integrate across a particle for the optical depth.
 * The minimum for the optical depth is doubled for the top hat and voronoi kernels: see absorber_ngrid.*/
#define NGRID 8
/* Maximum number of intervals across a particle for the optical depth, for all kernels.
 * Bounds the cost and the storage for (unphysically) wide and cold particles.*/
#define NGRID_MAX 256
#define TOP_HAT_KERNEL 0
#define SPH_CUBIC_SPLINE 1
#define VORONOI_MESH 2
#define SPH_QUINTIC_SPLINE 3

/* The (unnormalized) cubic kernel from Price 2011: arxiv 1012.1885 , eq. 6
 * We define the support over h < 1, rather than h < 2 used there.
 * This changes the values of the constants, but the kernel value is the same.*/
inline double sph_cubic_kernel(const double q)
{
    const double norm = 32./4/M_PI;
    if (q >= 1)
        return 0;
    if(q<0.5)
        return norm*(1-6*q*q+6*q*q*q);
    else
        return norm*(2*pow(1.- q,3));
}

/* The normalized quintic kernel from Price 2011: arxiv 1012.1885 , eq. 8
 * We define the support over h < 1, rather than h < 3 used there.
 * This changes the values of the constants, but the kernel value is the same.*/
inline double sph_quintic_kernel(const double q)
{
    const double norm = 9./40/M_PI;
    if (q >= 1)
        return 0;
    if(q < (1./3))
        return norm*6*(11-90*q*q+405*q*q*q*q-405*q*q*q*q*q);
    if(q < (2./3) && q >= (1./3))
        return norm*(pow(3.-3*q,5)-6*pow(2.-3*q,5));
    else
        return norm*(243*pow(1.- q,5));
}




/* Compute the Voigt profile, which is the real part of the
 * Faddeeva (complex probability) function of the variable
 * w = u + i a
 * So that F(w) = H(a,u) + i J(a,u) = exp(-w^2) erfc(-iw)
 * Arguments:
 * T0 = vdiff/btherm
 * aa: voigt_fac/btherm
 * (note btherm is sqrt(2k T / M))
 */
inline double profile(const double uu, const double aa)
{
    /*For the small damping parameters we actually see, the expansion in a is
     * accurate to a few times 1e-6 and more than ten times faster.*/
    if (aa <= VOIGT_AMAX)
        return fast_voigt(uu, aa);
    std::complex<double> ww ( uu , aa);
    std::complex<double> result = Faddeeva::w(ww);
    return result.real();
}

/* Find the number of intervals with which to sample the particle in velocity space,
 * when convolving it with the broadening function. The samples must resolve the thermal
 * broadening: if they are spaced much more widely than btherm, a smooth particle
 * is split into a comb of separate narrow lines.
 *
 * The SPH kernels go smoothly to zero at the edge, so a spacing of btherm is enough.
 * The top hat and voronoi kernels have a sharp edge, where the error in the
 * integral is (spacing/btherm)^2, so use twice as many intervals: a spacing of btherm/2
 * and a minimum of 2*NGRID.
 * Either way the error in the optical depth is <~ 1% of the peak, unless
 * the particle is so wide that we reach NGRID_MAX.
 * Arguments:
 * vhigh: half the width of the particle along the sightline in velocity units (km/s)
 * btherm: thermal b parameter: sqrt(2kT/m)
 * kernel: the kernel type
 */
inline int absorber_ngrid(const double vhigh, const double btherm, const int kernel)
{
    double ngrid = std::max(1.*NGRID, ceil(2.*vhigh/btherm));
    if(kernel == TOP_HAT_KERNEL || kernel == VORONOI_MESH)
        ngrid *=2;
    //Limit after doubling, as NGRID_MAX sets the size of the arrays in SingleAbsorber,
    //and before converting to an integer, so that a tiny btherm cannot overflow.
    return static_cast<int>(std::min(ngrid, 1.*NGRID_MAX));
}

class SingleAbsorber
{
    public:

        /*This class evaluates the convolution integral for the optical depth.
         * This is:
         *
         * tau = int_{bin} dv' int_{sph kernel support} dv n(v) Phi(v-v')
         * where n is the local density and Phi is the broadening function.
         *
         * Arguments:
         * btherm: thermal b parameter: sqrt(2kT/m)
         * vel: velocity of particle parallel to sightline
         * vdr2: impact parameter from particle center to sightline in velocity units (km/s)
         * vsmooth: smoothing length in velocity units (km/s)
         * aa: voigt_fac/btherm the parameter for the Voigt profile
         * Check extra carefully whether m_vhigh is real.
         */
        SingleAbsorber(double bth_i, double vdr2_i, double vsm_i, double aa_i, int kernel_i):
            btherm(bth_i), vdr2(vdr2_i), vsmooth(vsm_i), aa(aa_i), kernel(kernel_i),
            m_vhigh((vsmooth*vsmooth > vdr2 ? sqrt(vsmooth*vsmooth-vdr2) : 0))
            {
                /*For the mesh, vdr2 and vsmooth are the lower and upper limits of the segment of the
                 * sightline inside the cell. Only the distance between them matters: the lower limit
                 * is often exactly zero, for a cell which starts at the edge of the box.*/
                if(kernel == VORONOI_MESH)
                    m_vhigh = std::max(0., (vsmooth - vdr2)/2.);
                /*Neither the sample points of the inner integral nor the kernel weight
                 * at each of them depends on the bin, so find them once per particle
                 * instead of once per bin. Because we are integrating over the whole
                 * kernel, the first and last points are at its edge, q = 1.
                 * Points with zero weight are not stored. For the SPH kernels only, this
                 * includes the first and last points.*/
                const int ngrid = absorber_ngrid(m_vhigh, btherm, kernel);
                const double deltav=2.*m_vhigh/ngrid;
                m_npoint = 0;
                for(int i=0; i<=ngrid; ++i)
                {
                    const double vv = i*deltav-m_vhigh;
                    const double q = sqrt(vdr2+vv*vv)/vsmooth;
                    double weight = 3./4./M_PI;
                    if(kernel == SPH_CUBIC_SPLINE)
                        weight = sph_cubic_kernel(q);
                    else if(kernel == SPH_QUINTIC_SPLINE)
                        weight = sph_quintic_kernel(q);
                    else if(kernel == VORONOI_MESH)
                        weight = 1;
                    /* This is the midpoint rule: points at the edges
                     * are down-weighted by a factor of two.*/
                    if(i == 0 || i == ngrid)
                        weight /= 2;
                    if(weight == 0)
                        continue;
                    m_vv[m_npoint] = vv;
                    m_weight[m_npoint] = deltav*weight;
                    m_npoint++;
                }
            };

        /*Find the mean optical depth in the bin, by averaging over the optical depth
         * at different points within it. The relevant scale here is the thermal broadening, b,
         * and we only need to sample once every delta v = b. If b > bin width, no sub-sampling is necessary.
         *
         * In practice b ~ 0.13 sqrt(T/Z) (where Z is the atomic mass of the species)
         * For iron at 10^4 K this gives b ~ 2, and so 1 km/s bins are fine
         * and no subsampling is needed (but we do it a litle just to be sure).
         * The minimal b we should encounter is iron at T = 2000K,
         * which gives b ~ 0.8 and 1 km/s is still probably ok, however we subsample a little anyway.
         * Arguments:
         * vlow, vhigh: integration limits, which should be v_bin - v_particle
         */
        double tau_kern_outer(const double vlow, const double vhigh)
        {
            return tau_kern_outer(vlow, vhigh, aa);
        }

        /*As above, but for a line with a different Voigt parameter, aa_line. Lines of the same species have
         * the same btherm, so they can share the sample points and kernel weights found in the constructor.*/
        double tau_kern_outer(const double vlow, const double vhigh, const double aa_line)
        {
            if(aa_line <= VOIGT_AMAX) {
                const VoigtTerms terms = tau_kern_terms(vlow, vhigh);
                return terms.gauss + aa_line*terms.h1;
            }
            //Only the first entry is used
            return bin_average(vlow, vhigh, [aa_line](const double uu) { return VoigtTerms{profile(uu, aa_line), 0}; }).gauss;
        }

        /*The two terms of the mean optical depth in the bin, which is gauss + aa * h1 for any aa <= VOIGT_AMAX.
         * These are the same for every line of a species, so need only be found once.*/
        VoigtTerms tau_kern_terms(const double vlow, const double vhigh)
        {
            return bin_average(vlow, vhigh, fast_voigt_terms);
        }

    private:
        /*Does the average over the bin described above tau_kern_outer. func(u) is the broadening function.*/
        template <typename Func> inline VoigtTerms bin_average(const double vlow, const double vhigh, const Func& func)
        {
            assert(vhigh >= vlow);
            //If the bin width is less than half
            //the thermal broadening scale,
            //no need to subsample
            if ((vhigh - vlow) < btherm/2.)
            {
              return tau_kern_inner((vhigh+vlow)/2., func);
            }
            const int npoints = 2*ceil((vhigh - vlow)/(btherm/2.)/2)+1.;
            const VoigtTerms first = tau_kern_inner(vlow, func);
            const VoigtTerms last = tau_kern_inner(vhigh, func);
            VoigtTerms total = {(first.gauss + last.gauss)/2., (first.h1 + last.h1)/2.};
            const double deltav=(vhigh-vlow)/(npoints-1);
            for(int i=1; i< npoints-1; ++i)
            {
                const double vv = i*deltav+vlow;
                const VoigtTerms inner = tau_kern_inner(vv, func);
                total.gauss += inner.gauss;
                total.h1 += inner.h1;
            }
            return {total.gauss/(npoints-1), total.h1/(npoints-1)};
        }

        /* This gives us the optical depth at velocity vouter, from a convolution of the density and
         * broadening function.
         * This is:
         *
         * tau(v') = int_{sph kernel support} dv n(v) Phi(v-v')
         * where n is the local density and Phi is the broadening function.
         *
         * (Strictly speaking internally we use v'' = v - v_part and v''' = v' - v_part)
         * Arguments:
         * vdr2: impact parameter from particle center to sightline in velocity units (km/s)
         * vouter: velocity value for the outer integral. This should be v_bin - v_particle.
         * btherm: thermal b parameter: sqrt(2kT/m)
         * vsmooth: smoothing length in velocity units (km/s)
         * func: the broadening function, as a function of (v - v')/btherm
         */
        template <typename Func> inline VoigtTerms tau_kern_inner(const double vouter, const Func& func)
        {
            //The sample points over the kernel support and their weights (which
            //include the integration measure) are precomputed in the constructor:
            //only the broadening function depends on the bin.
            double gauss = 0, h1 = 0;
            const double ibtherm = 1./btherm;
            for(int i=0; i<m_npoint; ++i)
            {
                //The difference between this velocity bin and the particle velocity
                const double T0 = (m_vv[i] - vouter)*ibtherm;
                const VoigtTerms terms = func(T0);
                gauss += m_weight[i]*terms.gauss;
                h1 += m_weight[i]*terms.h1;
            }
            return {gauss, h1};
        }

        const double btherm;
        const double vdr2;
        const double vsmooth;
        const double aa;
        const int kernel;
        double m_vhigh;
        //The sample points of the inner integral, and the kernel weight there
        //multiplied by the integration measure.
        double m_vv[NGRID_MAX+1];
        double m_weight[NGRID_MAX+1];
        int m_npoint;
};

double sph_cubic_kern_frac(double zlow, double zhigh, double smooth, double dr2, double zrange);
#endif

