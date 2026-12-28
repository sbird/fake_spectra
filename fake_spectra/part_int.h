#ifndef PART_INT_H
#define PART_INT_H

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

#include "index_table.h"
#include "absorption.h"

/* Class extending LineAbsorption to efficiently loop
 * over all particles, using an index table to find those near each line
 */
class ParticleInterp: public LineAbsorption
{
    public:
        ParticleInterp(const int nbins_i, const int nlines, const double lambda[], const double gamma[], const double fosc[], const double amumass, const double boxsize, const double velfac, const double cofm[], const int axis[], const int NumLos, const int kernel, const double tautail):
        LineAbsorption(nlines, lambda, gamma, fosc, amumass, velfac, boxsize, kernel, tautail),
        nbins(nbins_i),nlines(nlines),nlos(NumLos),kernel(kernel),
        sort_los_table(cofm, axis, NumLos, boxsize)
        {
        }

        /*Interpolate the particles to compute binned optical depth
         * at each bin along the line of sight. This is in redshift space,
         * including peculiar velocities.
         * tau has dimensions (nlines, NumLos, nbins). The lines are all of the same species, and share the kernel evaluations.
         */
        void compute_tau(double * tau, const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart);
        /*Interpolate the particles to compute binned column density
         * at each bin along the line of sight. This is in physical space, not redshift space, ie,
         * peculiar velocities are ignored.
         */
        void compute_colden(double * colden, const double Pos[], const double Dens[], const double h[], const long long npart);
        /*Number of quantities found by compute_weighted_colden*/
        static const int NWEIGHTED = 5;
        /*Interpolate the particles to compute binned column density, and the column density multiplied by each
         * component of the velocity and by the temperature, finding the particles near each line only once.
         * weighted has dimensions (NumLos, nbins, NWEIGHTED), where the last is (1, vx, vy, vz, temp) * column density.
         * Like compute_colden, this is in physical space.
         */
        void compute_weighted_colden(double * weighted, const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart);

    private:
        /*Does the work for compute_colden, and for compute_weighted_colden if weighted is true.
         * Vel and temp are only used if weighted is true.*/
        void interpolate_colden(double * colden, const bool weighted, const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart);
        const int nbins;
        const int nlines;
        const int nlos;
        const int kernel;
        IndexTable sort_los_table;
};

#endif
