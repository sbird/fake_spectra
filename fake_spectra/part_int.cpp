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

#include "part_int.h"
#include "singleabs.h"
#include <vector>

void ParticleInterp::compute_tau(double tau[], const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart)
{
    NearParticles nearby_array;
    if(kernel == VORONOI_MESH)
        nearby_array = sort_los_table.get_near_cells(Pos, h, npart);
    else
        nearby_array = sort_los_table.get_near_particles(Pos, h, npart, Dens);
    //Distance between the spectra of different atomic lines
    const long long stride = (long long) nlos*nbins;
    const long long nsight = nearby_array.nlines();
    //Particles in a file are often clustered in space, so the work per line is very uneven: do not use a static schedule.
    #pragma omp parallel for schedule(dynamic, 16)
    for(long long i = 0; i < nsight; ++i)
    {
        std::vector<double> arr2;
        if(kernel == VORONOI_MESH) arr2 = sort_los_table.assign_cells(i, nearby_array, Pos);
        const int axis = sort_los_table.get_axis(i);
        double * tau_loc = &tau[i*nbins];
        //List of particles near this los
        //Loop over them
        const long long first = nearby_array.offsets[i];
        const long long nnear = nearby_array.size(i);
        for(long long ind = 0; ind < nnear; ++ind)
        {
          const long long ipart = nearby_array.part[first+ind];
          //Often most particles contain none of a metal, and finding their zero absorption is slow.
          //For SPH get_near_particles already left them out. With the voronoi kernel they still own
          //part of the sightline, found by assign_cells, so skip them only here.
          if(Dens[ipart] == 0)
              continue;
          const double dr2 = nearby_array.dr2[first+ind];
          //Particle position parallel to axis
          const double ppos = Pos[3*ipart+axis-1];
          const double pvel = Vel[3*ipart+axis-1];
          if(kernel == VORONOI_MESH)
              add_tau_particle(tau_loc, stride, nbins, arr2[2*ind], Dens[ipart], ppos, pvel, temp[ipart], arr2[2*ind+1]);
          else
              add_tau_particle(tau_loc, stride, nbins, dr2, Dens[ipart], ppos, pvel, temp[ipart], h[ipart]);
        }  /*Loop over list of particles near LOS*/
    } /* Loop over LOS*/
    return;
}

void ParticleInterp::compute_colden(double colden[], const double Pos[], const double Dens[], const double h[], const long long npart)
{
    interpolate_colden(colden, false, Pos, NULL, Dens, NULL, h, npart);
}

void ParticleInterp::compute_weighted_colden(double weighted[], const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart)
{
    interpolate_colden(weighted, true, Pos, Vel, Dens, temp, h, npart);
}

void ParticleInterp::interpolate_colden(double colden[], const bool weighted, const double Pos[], const double Vel[], const double Dens[], const double temp[], const double h[], const long long npart)
{
    const int nfields = weighted ? NWEIGHTED : 1;
    NearParticles nearby_array;
    if(kernel == VORONOI_MESH)
        nearby_array = sort_los_table.get_near_cells(Pos, h, npart);
    else
        nearby_array = sort_los_table.get_near_particles(Pos, h, npart, Dens);
    const long long nsight = nearby_array.nlines();
    //Particles in a file are often clustered in space, so the work per line is very uneven: do not use a static schedule.
    #pragma omp parallel for schedule(dynamic, 16)
    for(long long i = 0; i < nsight; ++i)
    {
        std::vector<double> arr2;
        if(kernel == VORONOI_MESH) arr2 = sort_los_table.assign_cells(i, nearby_array, Pos);
        const int axis = sort_los_table.get_axis(i);
        double * colden_loc = &colden[i*nbins*nfields];
        //List of particles near this los
        //Loop over them
        const long long first = nearby_array.offsets[i];
        const long long nnear = nearby_array.size(i);
        for(long long ind = 0; ind < nnear; ++ind)
        {
          const long long ipart = nearby_array.part[first+ind];
          //As in compute_tau: a particle with none of this species adds nothing.
          if(Dens[ipart] == 0)
              continue;
          const double dr2 = nearby_array.dr2[first+ind];
          //Particle position parallel to axis
          const double ppos = Pos[3*ipart+axis-1];
          double dens[NWEIGHTED] = {Dens[ipart]};
          //Vel and temp may not exist if we only want the column density
          if(weighted) {
              for(int k = 0; k < 3; k++)
                  dens[1+k] = Dens[ipart]*Vel[3*ipart+k];
              dens[4] = Dens[ipart]*temp[ipart];
          }
          if(kernel == VORONOI_MESH)
              add_colden_particle(colden_loc, nbins, arr2[2*ind], dens, nfields, ppos, arr2[2*ind+1]);
          else
              add_colden_particle(colden_loc, nbins, dr2, dens, nfields, ppos, h[ipart]);
        }  /*Loop over list of particles near LOS*/
    } /* Loop over LOS*/
    return;
}
