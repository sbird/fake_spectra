/* Copyright (c) 2013 Simeon Bird <spb@ias.edu>
 *
 * Permission to use, copy, modify, and/or distribute this software for any
 * purpose with or without fee is hereby granted, provided that the above
 * copyright notice and this permission notice appear in all copies.
 *
 * THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
 * WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
 * MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
 * ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
 * WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
 * ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
 * OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE. */

#include "absorption.h"
#include <algorithm>
#include <cmath>
#include "singleabs.h"

/* Physical constants, cgs units */
#define  SIGMA_T 6.652458558e-25 /* Thompson cross-section in cm^2*/
//Note BOLTZMANN is given in cgs units, velocities supplied
//from outside will be here are in km/s
#define  BOLTZMANN  1.3806504e-16  /*  ergs K-1 or cm2 g s-2 K-1 */

#define  LIGHT      2.99792458e10 /*in cm/s*/
// convert energy/unit mass to erg/g
#define  ESCALE 1.0e10
/* Some useful numbers */
#define  GAMMA (5.0/3.0)

/*Conversion factor between internal energy and mu and temperature in K */
#define TSCALE ((GAMMA-1.0) * PROTONMASS * ESCALE / BOLTZMANN)

/*The tabulated Voigt function, built once before main().*/
const VoigtTable voigt_table;

/* Find the integral of the particle density in this pixel by integrating an SPH kernel
 * over the z direction.
 * Arguments:
 * zlow - Lower z limit for the integral (as z distance from particle center).
 * zhigh - Upper z limit for the integral (again as distance from particle center)
 * smooth - smoothing length
 * dr2 - transverse distance from particle to pixel, squared.
 * zrange - sqrt(smooth*smooth - dr2) (so it can be precomputed)
 *
 * If K(q) is the SPH kernel we need
 * int_zlow^zhigh K(q) dz
 *
 * Normalized such that 4 pi int_{q < 1} K(q) q^2 dq = 1
 * where the kernel reaches zero at q = 1, so h is the SmoothingLength in a gadget snapshot.
 * A particle then has mass dens * h^3, so dens must be m / h^3, not the gas density.
 * and q^2 = (b^2 + z^2)/h^2, implying that (since int_{q<1} K(q) q^2 dq = 1/32)
 * we want a normalisation of 32/(4*pi)
 *
 * */
double sph_cubic_kern_frac(double zlow, double zhigh, const double smooth, const double dr2, const double zrange)
{
    //Truncate bin size to support of kernel
    zlow = std::max(zlow, -zrange);
    zhigh = std::min(zhigh, zrange);
    if (zlow > zhigh)
        return 0;
    const double qlow = sqrt(dr2+zlow*zlow)/smooth;
    double total = sph_cubic_kernel(qlow)/2.;
    const double deltaz=(zhigh-zlow)/NGRID;
    for(int i=1; i<NGRID; ++i)
    {
        const double zz = i*deltaz+zlow;
        const double q = sqrt(dr2+zz*zz)/smooth;

        total+=sph_cubic_kernel(q);
    }
    double qhigh = sqrt(dr2+zhigh*zhigh)/smooth;

    total += sph_cubic_kernel(qhigh)/2.;
    return deltaz*total;
}

double sph_quintic_kern_frac(double zlow, double zhigh, const double smooth, const double dr2, const double zrange)
{
    //Truncate bin size to support of kernel
    zlow = std::max(zlow, -zrange);
    zhigh = std::min(zhigh, zrange);
    if (zlow > zhigh)
        return 0;
    const double qlow = sqrt(dr2+zlow*zlow)/smooth;
    double total = sph_quintic_kernel(qlow)/2.;
    const double deltaz=(zhigh-zlow)/NGRID;
    for(int i=1; i<NGRID; ++i)
    {
        const double zz = i*deltaz+zlow;
        const double q = sqrt(dr2+zz*zz)/smooth;

        total+=sph_quintic_kernel(q);
    }
    double qhigh = sqrt(dr2+zhigh*zhigh)/smooth;

    total += sph_quintic_kernel(qhigh)/2.;
    return deltaz*total;
}
/* Find the fraction of the total particle density in this pixel by integrating a top hat kernel
 * over the z direction. This assumes that rho = rho_0, a constant, within the cell.
 * Arguments:
 * zlow - Lower z limit for the integral (as z distance from particle center).
 * zhigh - Upper z limit for the integral (again as distance from particle center)
 * smooth - smoothing length
 * dr2 - transverse distance from particle to pixel, squared.
 * zrange - sqrt(smooth*smooth - dr2) (so it can be precomputed)
 * Normalized the same as the SPH kernel, so that 4 pi int_0^1 K q^2 dq = 1
 * */

double tophat_kern_frac(double zlow, double zhigh, const double smooth, const double dr2, const double zrange)
{
    //Integration limits
    zlow = std::max(zlow, -zrange);
    zhigh = std::min(zhigh, zrange);
    return 3./4./M_PI*std::max(0.,zhigh - zlow);
}

/* Find the fraction of the total particle density in this pixel by integrating from zlow to zhigh over
 * the z direction (see below for meaning). This assumes that rho = rho_0, a constant, within the cell.
 * Arguments:
 * zlow - Lower z limit for the integral (as z distance from the center of the sightline segment which
 * belongs to the gas cell)
 * zhigh - Upper z limit for the integral (again as distance from the center of the sightline segment)
 * smooth - the upper z limit of the sightline segment belonging to the cell (not used in this function)
 * dr2 - the lower z limit of the sightline segment belonging to the cell (not used in this function)
 * zrange - (smooth - dr2) / 2, half the length of the sightline segment (so it can be precomputed)
 * From the definition of column density (integral of number density along line of sight), there should
 * not be any additional normalization factor, because we are working on the mesh directly.
 * */
double arepo_kern_frac(double zlow, double zhigh, const double smooth, const double dr2, const double zrange)
{
    zlow = std::max(zlow, -zrange);
    zhigh = std::min(zhigh, zrange);
    return std::max(0.,zhigh - zlow);
}

kern_frac_func get_kern_frac(const int kernel)
{
    if(kernel == TOP_HAT_KERNEL)
        return tophat_kern_frac;
    else if(kernel == SPH_CUBIC_SPLINE)
        return sph_cubic_kern_frac;
    else if(kernel == VORONOI_MESH)
        return arepo_kern_frac;
    else if(kernel == SPH_QUINTIC_SPLINE)
        return sph_quintic_kern_frac;
    /* Default*/
    return tophat_kern_frac;
}

//Factor of 1e5 in bfac converts from cm/s to km/s
//Factor of 1e5 in voigt_fac converts from cm/s to km/s
LineAbsorption::LineAbsorption(const double lambda, const double gamma, const double fosc, const double amumass, const double velfac_i, const double boxsize, const int kernel_i, const double tautail):
LineAbsorption(1, &lambda, &gamma, &fosc, amumass, velfac_i, boxsize, kernel_i, tautail)
{
}

LineAbsorption::LineAbsorption(const int nlines, const double lambda[], const double gamma[], const double fosc[], const double amumass, const double velfac_i, const double boxsize, const int kernel_i, const double tautail):
tautail(tautail),
bfac( sqrt(2.0*BOLTZMANN/(amumass*PROTONMASS))/1e5 ),
velfac(velfac_i), vbox(boxsize*velfac_i),
kern_frac(get_kern_frac(kernel_i)),
kernel(kernel_i)
{
  for(int l = 0; l < nlines; ++l)
  {
      sigma_a.push_back(sqrt(3.0*M_PI*SIGMA_T/8.0) * lambda[l]  * fosc[l]);
      voigt_fac.push_back(gamma[l]*lambda[l]/(4.*M_PI)/1e5);
  }
}

/* Add the absorption from a particle to the spectrum in the array
 * tau, and the density from the particle to the array colden
 * The slightly C-style interface is so we can easily use the data in python
 */
void LineAbsorption::add_colden_particle(double * colden, const int nbins, const double dr2, const double dens, const double pos, const double smooth)
{
  add_colden_particle(colden, nbins, dr2, &dens, 1, pos, smooth);
}

void LineAbsorption::add_colden_particle(double * colden, const int nbins, const double dr2, const double dens[], const int nfields, const double pos, const double smooth)
{
  double pos1 = pos;
  if(kernel == VORONOI_MESH)
  {
      /*In the case of the arepo mesh, what are inputted into dr2 and smooth are the lower and upper limits
       * of the sightline segment that belongs to the gas cell, respectively.
       * pos1 is the center of this sightline segment.
       * If these values are larger than 2 * boxsize, this particle has no effect on the line.
       * */
      if(dr2 > 2 * vbox / velfac || smooth > 2 * vbox / velfac) return;
      pos1 = (dr2 + smooth) / 2.;
  }
  else
  {
      if (smooth*smooth - dr2 <= 0) return; //If we are outside the kernel, do nothing.
  }
  //z range covered by particle in kpc/h
  double zrange = sqrt(smooth*smooth - dr2);
  if(kernel == VORONOI_MESH) zrange = (smooth - dr2) / 2.;
  //Conversion between units of position to units of the box.
  const double boxtokpc = vbox / nbins / velfac;
  // z is position in units of the box
  const int zlow = floor((pos1 - zrange) / boxtokpc);
  const int zhigh = ceil((pos1 + zrange) / boxtokpc);
  // Compute the column density
  for(int z=zlow; z<=zhigh; z++)
  {
      //Difference between position of bin this edge and particle
      const double plow = (boxtokpc*z - pos1);
      // The index may be periodic wrapped.
      // Index in units of the box
      int j = z % nbins;
      if (j<0)
        j+=nbins;
      /*Factor to convert the quantity found by sph_kern_frac which has units of kpc/h, to a column density,
       * in [dens units] * [h units] (atoms/cm^3 * kpc/h if from python,
       * (1e10 M_sun /h) / (kpc/h)^2 if from C).
       * We compute int_z ρ dz
       */
      //colden in units of [den units]*[h units] * integral in terms of z
      const double frac = kern_frac(plow, plow + boxtokpc, smooth, dr2,zrange);
      for(int k=0; k<nfields; k++)
          colden[j*nfields+k] += dens[k]*frac;
  }
}

void LineAbsorption::add_tau_particle(double * tau, const int nbins, const double dr2, const double dens, const double ppos, const double pvel, const double temp, const double smooth)
{
  add_tau_lines(tau, 0, 1, nbins, dr2, dens, ppos, pvel, temp, smooth);
}

void LineAbsorption::add_tau_particle(double * tau, const long long stride, const int nbins, const double dr2, const double dens, const double ppos, const double pvel, const double temp, const double smooth)
{
  add_tau_lines(tau, stride, sigma_a.size(), nbins, dr2, dens, ppos, pvel, temp, smooth);
}

void LineAbsorption::add_tau_lines(double * tau, const long long stride, const int nlines, const int nbins, const double dr2, const double dens, const double ppos, const double pvel, const double temp, const double smooth)
{
  /* Velocity of particle parallel to los: pos in kpc/h comoving
     to vel in km/s physical. Note that gadget velocities come comoving,
     so we need the sqrt(a) conversion factor.
   */
  double pos1 = ppos;
  /* btherm has the units of velocity: km/s*/
  const double btherm = bfac*sqrt(temp);
  if(kernel == VORONOI_MESH)
  {
      /*In the case of the arepo mesh, what are inputted into dr2 and smooth are the lower and upper limits
       * of the sightline segment that belongs to the gas cell, respectively.
       * pos1 is the center of this sightline segment.
       * */
      if(dr2 > 2 * vbox / velfac || smooth > 2 * vbox / velfac) return;
      pos1 = (dr2 + smooth) / 2.;
  }
  else
  {
      if (smooth*smooth - dr2 <= 0) return; //If we are outside the kernel, do nothing.
  }
  const double vel = velfac * pos1 + pvel;
  // Create absorption object
  double val1 = velfac*dr2;
  if(kernel != VORONOI_MESH) val1 *= velfac;
  SingleAbsorber absorber ( btherm, val1, velfac*smooth, voigt_fac[0]/btherm, kernel);
  // Do the tau integral for each bin
  const double bintov = vbox/nbins;
  // Amplitude factor for the strength of the transition, to be multiplied by sigma_a for each line.
  // sqrt(pi)*c / btherm comes from the profile.
  //Extra factor of 1e5 because LIGHT is in cm/s and btherm is in km/s
  const double amp = 1 / sqrt(M_PI) * (LIGHT/1e5/btherm);
  //Bin nearest the particle
  const int zmax = floor(vel/bintov);
  //The lines which have not yet reached tautail are the first nactive entries.
  //This is on the stack because a small heap array can be placed on the same cache line as sigma_a or voigt_fac,
  //which every thread reads. Writing to it then slows down all the other threads.
  //NSTACK counts atomic lines, not sightlines. It matches the batch size in get_observer_tau: more lines use the heap.
  const int NSTACK = 8;
  int active_stack[NSTACK];
  std::vector<int> active_heap;
  if(nlines > NSTACK)
      active_heap.resize(nlines);
  int * active = nlines > NSTACK ? &active_heap[0] : active_stack;
  //Go from nearest the particle to half a box away, first forwards and then backwards.
  //After that we certainly want to stop as we will have wrapped around.
  //This means that damping wings which span a whole box will be cut off at the edges.
  //For hydrogen spectra.py sets gamma to zero and adds the wings afterwards, so this affects only metals.
  for(int dir = 1; dir >= -1; dir -= 2)
  {
      int nactive = nlines;
      for(int l = 0; l < nlines; ++l)
          active[l] = l;
      int z = (dir > 0 ? zmax : zmax - 1);
      for(int n = 0; n < nbins/2 && nactive > 0; ++n, z += dir)
      {
          const double vlow = z*bintov - vel;
          // Make sure index is properly wrapped
          int j = z % nbins;
          if (j<0)
            j+=nbins;
          //The part of the profile which is the same for each line, found when a line first needs it.
          VoigtTerms terms = {0, 0};
          bool have_terms = false;
          int nkeep = 0;
          for(int k = 0; k < nactive; ++k)
          {
              const int l = active[k];
              const double aa = voigt_fac[l]/btherm;
              double prof;
              if(aa <= VOIGT_AMAX) {
                  if(!have_terms)
                      terms = absorber.tau_kern_terms(vlow, vlow+bintov);
                  have_terms = true;
                  prof = terms.gauss + aa*terms.h1;
              }
              else
                  prof = absorber.tau_kern_outer(vlow, vlow+bintov, aa);
              //dens is in atoms/cm^3, amp*sigma_a is in cm^2. The profile is in velocity units (here km/s),
              //so then we have units of the end of km/s /cm, and need to divide by velfac to get kpc/h/cm
              const double taulast=sigma_a[l]*amp*dens*prof/velfac;
              tau[l*stride+j]+=taulast;
              //Absorption will only decrease as you go further from the particle, so
              //this line is finished once it is small enough.
              if(!(taulast < tautail))
                active[nkeep++] = l;
          }
          nactive = nkeep;
      }
  }
}

/* Compute temperature (in K) from internal energy.
 * uu: internal energy in Gadget units
 * ne: electron abundance
 * xh: hydrogen mass fraction (0.76)
 * Factor to convert U (J/kg) to T (K) : U = N k T / (γ - 1)
 * T = U (γ-1) μ m_P / k_B
 * where k_B is the Boltzmann constant
 * γ is 5/3, the perfect gas constant
 * m_P is the proton mass
 * μ is 1 / (mean no. molecules per unit atomic weight) calculated in loop.
 */
double compute_temp(const double uu, const double ne, const double xh)
{
    /*Mean molecular weight:
     * \mu = 1 / molecules per unit atomic weight
     *     = 1 / (X + Y /4 + E)
     *     where E = Ne * X, and Y = (1-X).
     *     Can neglect metals as they are heavy.
     *     Leading contribution is from electrons, which is already included
     *     [+ Z / (12->16)] from metal species
     *     [+ Z/16*4 ] for OIV from electrons. */
    const double mu = 1.0/(xh*(0.75+ne) + 0.25);
    return uu*mu * TSCALE; /* T in K */
}
