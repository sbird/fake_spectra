/* Copyright (c) 2013, Simeon Bird <spb@ias.edu>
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
#define BOOST_TEST_DYN_LINK

/** \file
 * Test suite using boost::test*/
#define BOOST_TEST_MODULE FluxExtract
#include "absorption.h"
#include "singleabs.h"
#include "index_table.h"
#include <cstdio>
#include <numeric>
#include <math.h>
#include <set>
#include <boost/test/unit_test.hpp>
#include <boost/test/test_tools.hpp>

#define FLOATS_NEAR_TO(x,y) \
        BOOST_CHECK_MESSAGE( !isinf((x)) && !isinf((y))  && !isnan((x)) && !isnan((y)) \
                && fabs((x) - (y)) <= std::max<double>(fabs(x),fabs(y))/1e5 ,(x)<<" is not close to "<<(y))
//Here we are cool with 1% accuracy.
#define FLOATS_APPROX_NEAR_TO(x,y) \
        BOOST_CHECK_MESSAGE( !isinf((x)) && !isinf((y))  && !isnan((x)) && !isnan((y)) \
                && fabs((x) - (y)) <= std::max<double>(fabs(x),fabs(y))/1e2 ,(x)<<" is not close to "<<(y))

BOOST_AUTO_TEST_CASE(check_sph_kern)
{
    //First check the kernel is working
    const double norm = 32./4/M_PI;
    FLOATS_NEAR_TO(sph_cubic_kernel(1),0);
    FLOATS_NEAR_TO(sph_cubic_kernel(0),norm);
    FLOATS_NEAR_TO(sph_cubic_kernel(0.5),0.25*norm);
    FLOATS_NEAR_TO(sph_cubic_kernel(0.25),0.71875*norm);
    FLOATS_NEAR_TO(sph_cubic_kernel(0.75),0.03125*norm);
}

BOOST_AUTO_TEST_CASE(check_sph_kern_frac)
{
   /* Integrals evaluated with Mathematica
    * If K(q) is the SPH kernel we need
    * int_zlow^zhigh K(q) dz
    *
    * Normalized such that 4 pi int_{q < 1} K(q) q^2 dq = 1
    * and q^2 = (b^2 + z^2)/h^2
    * The full range of the function is:
    * zlow = -1, zhigh = 1, coming to:
    *  2 int_0^1 K(z) dz = 3/(2 pi)
    *  zrange = sqrt(smooth*smooth-dr2)
    */
    //Correction from the normalisation I worked out in mathematica,
    //because the smoothing length definition changed.
    const double corr = 3/(4*M_PI);
    FLOATS_NEAR_TO(sph_cubic_kern_frac(-1,1,1,0,1), 3*2/M_PI);
    //Should be the same with a wide range.
    FLOATS_NEAR_TO(sph_cubic_kern_frac(-3,10,1,0,1), 3*2/M_PI);
    //Small variations
    FLOATS_APPROX_NEAR_TO(sph_cubic_kern_frac(-0.15,-0.1,1,0,1), corr*0.489167);
    //b!=0
    FLOATS_APPROX_NEAR_TO(sph_cubic_kern_frac(0.05,0.1,1,0.4,0.774597), corr*0.051004);
    FLOATS_APPROX_NEAR_TO(sph_cubic_kern_frac(0.15,0.16,1,0.8,0.447214), corr*0.000167423);
    FLOATS_APPROX_NEAR_TO(sph_cubic_kern_frac(-0.05,0.1,1,0.9,0.316228), corr*0.00040101);
    //Test wider range with b!=0
    FLOATS_APPROX_NEAR_TO(sph_cubic_kern_frac(0.3,1,1,0.3,0.83666), corr*0.177801);
    //Check outside of range
    FLOATS_NEAR_TO(sph_cubic_kern_frac(1.5,2,1,0,1), 0);


}


#define TNBINS 2000
BOOST_AUTO_TEST_CASE(check_compute_colden)
{
    //Give it the properties of Lyman alpha, a 10 Mpc box size, and a velfac from z=3.
    double velfac = 414.50523718485636/1e3 * 0.2 / 0.71;
    LineAbsorption test(1215.6701e-10,0.416400,1.00794,velfac, 10000, SPH_CUBIC_SPLINE,1e-5);

    double colden[TNBINS] = {0};
    std::set<int> nonzero;
    /* Various checks on the column density*/
    //Add a particle with some reasonable properties that is exactly on the line of sight
    //halfway along the spectrum
    //Bins are 5kpc wide.
    test.add_colden_particle(colden, TNBINS, 0, 1,5002.5, 1);
    //Column density should be in one bin only
    //and total should be rho h int(-1,1)
    double total = 8*3./(4*M_PI);
    BOOST_CHECK_EQUAL(colden[999],0);
    FLOATS_NEAR_TO(colden[1000],total);
    BOOST_CHECK_EQUAL(colden[1001],0);
    nonzero.insert(1000);
    //Scales correctly with h:
    total /=4;
    //Change particle density with h
    test.add_colden_particle(colden, TNBINS, 0, 1/8.,1002.5, 2);
    BOOST_CHECK_EQUAL(colden[199],0);
    FLOATS_NEAR_TO(colden[200],total);
    BOOST_CHECK_EQUAL(colden[201],0);
    nonzero.insert(200);
    //Scales correctly with M:
    test.add_colden_particle(colden, TNBINS, 0, 10/8.,1012.5, 2);
    BOOST_CHECK_EQUAL(colden[201],0);
    FLOATS_NEAR_TO(colden[202],10*total);
    BOOST_CHECK_EQUAL(colden[203],0);
    nonzero.insert(202);
    //Split evenly over two bins
    test.add_colden_particle(colden, TNBINS, 0, 1/8.,1030, 2);
    BOOST_CHECK_EQUAL(colden[204],0);
    FLOATS_NEAR_TO(colden[205],total/2.);
    FLOATS_NEAR_TO(colden[206],total/2.);
    BOOST_CHECK_EQUAL(colden[207],0);
    nonzero.insert(205);
    nonzero.insert(206);
    //Correct periodic wrapping 
    test.add_colden_particle(colden, TNBINS, 0, 1/8.,10000, 2);
    BOOST_CHECK_EQUAL(colden[1998],0);
    FLOATS_NEAR_TO(colden[1999],total/2.);
    FLOATS_NEAR_TO(colden[0],total/2.);
    BOOST_CHECK_EQUAL(colden[1],0);
    nonzero.insert(1999);
    nonzero.insert(0);
    //Check non-zero offset from line
    test.add_colden_particle(colden, TNBINS, 0.7, 1,4852.5, 1);
    FLOATS_NEAR_TO(colden[969],0);
    FLOATS_APPROX_NEAR_TO(colden[970],0.0451531*3/(4*M_PI));
    BOOST_CHECK_EQUAL(colden[971],0);
    nonzero.insert(970);
    //Offset enough to not add anything
    test.add_colden_particle(colden, TNBINS, 1.0, 1,4802.5, 1);
    FLOATS_NEAR_TO(colden[960],0);

    //Check that all other values are zero still.
    for (int i=0; i<TNBINS;i++)
    {
        if(nonzero.count(i))
            continue;
        BOOST_CHECK_EQUAL(colden[i]+i,i);
    }

}

#define TLOS 25

//Macro to construct a sightline and store it in the next available place in the array
#define SIGHTLINE(a, x, y, z) do{ \
    cofm[3*nextlos]=(x); \
    cofm[3*nextlos+1]=(y); \
    cofm[3*nextlos+2]=(z); \
    axis[nextlos]=(a); \
    nextlos++;\
    } while(0)

//A table of sightlines with various interesting and likely to break
//properties. IndexTable keeps pointers to cofm and axis rather than copying
//them, so the table must not outlive this.
struct TestLines
{
    int nextlos;
    double cofm[TLOS*3];
    int axis[TLOS];

    TestLines(): nextlos(0)
    {
        //Construct a table of sightlines with various interesting and likely to break properties
        //Two sightlines with the same position.
        SIGHTLINE(1,4000,4000,4000);
        SIGHTLINE(1,4000,4000,4000);
        //Then one a little further away
        SIGHTLINE(1,4000,4020,4010);
        //Then one a little further in only one axis
        SIGHTLINE(1,4000,4000,4010);
        //One near the edge of the box
        SIGHTLINE(1,0,0.4,0.1);
        //Other box edge
        SIGHTLINE(1,0,10000-0.4,0.3);
        //One on its own
        SIGHTLINE(1,0,2000,1000);
        //Same but on different axes
        SIGHTLINE(3,1000,2000,500);
        SIGHTLINE(2,1000,2000,500);
        SIGHTLINE(1,1000,2000,500);
        //Fill out the table a bit
        SIGHTLINE(3,3000,5000,550);
        SIGHTLINE(3,8000,5500,9000);
        SIGHTLINE(1,6000,5500,9000);


        assert(nextlos < TLOS);
    }

    IndexTable table()
    {
        return IndexTable(cofm, axis, nextlos, 10000);
    }
};

//Is a particle among those found near a line?
static bool has_particle(const NearParticles& nearby, const int line, const int ipart)
{
    for(long long i = nearby.offsets[line]; i < nearby.offsets[line+1]; i++)
        if(nearby.part[i] == ipart)
            return true;
    return false;
}

//The lines near a single particle, as a map from line index to the squared
//distance from the line, which is what the interpolation is given.
static std::map<int, double> lines_near(IndexTable& tab, const double pos[], const double hh)
{
    const NearParticles nearby = tab.get_near_particles(pos, &hh, 1);
    std::map<int, double> found;
    for(int il = 0; il < nearby.nlines(); il++)
        if(nearby.size(il) > 0)
            found[il] = nearby.dr2[nearby.offsets[il]];
    return found;
}

/* Check the geometry of the search: which lines are near a particle, and
 * how far away they are. The distances matter as much as the identities:
 * the interpolation uses them as the impact parameter. */
BOOST_FIXTURE_TEST_CASE(check_near_lines, TestLines)
{
    IndexTable tab = table();
    //Now start testing.
    double pos[3] = {500,2000,1000};
    std::map<int, double> nearby = lines_near(tab, pos, 1);
    BOOST_CHECK_EQUAL(nearby.size(),1);
    BOOST_CHECK_EQUAL(nearby.begin()->first,6);
    BOOST_CHECK_EQUAL(nearby.begin()->second,0);
    //First coordinate not important
    double poss[3] = {5000,2000,1000};
    nearby = lines_near(tab, poss, 1);
    BOOST_CHECK_EQUAL(nearby.size(),1);
    BOOST_CHECK_EQUAL(nearby.begin()->first,6);
    BOOST_CHECK_EQUAL(nearby.begin()->second,0);
    //Slight offset, still within h
    double pos3[3] = {5010,2010,990};
    nearby = lines_near(tab, pos3, 20);
    BOOST_CHECK_EQUAL(nearby.size(),1);
    BOOST_CHECK_EQUAL(nearby.begin()->first,6);
    BOOST_CHECK_EQUAL(nearby.begin()->second,10*10+10*10.);
    //Slight offset, just outside h
    nearby = lines_near(tab, pos3, 10);
    BOOST_CHECK_EQUAL(nearby.size(),0);

    //Within h in each coordinate separately, but further than h away:
    //the cut is a circle, not a square, and only the distance sees that.
    double pos6[3] = {5000,2008,1008};
    nearby = lines_near(tab, pos6, 10);
    BOOST_CHECK_EQUAL(nearby.size(),0);
    nearby = lines_near(tab, pos6, 12);
    BOOST_CHECK_EQUAL(nearby.size(),1);
    FLOATS_APPROX_NEAR_TO(nearby.at(6),8*8+8*8.);

    //Check duplicates are handled
    double pos2[3] = {4000,4000,4000};
    nearby = lines_near(tab, pos2, 1);
    BOOST_CHECK_EQUAL(nearby.size(),2);
    BOOST_CHECK_EQUAL(nearby.begin()->first,0);
    BOOST_CHECK_EQUAL(nearby.begin()->second,0);
    BOOST_CHECK_EQUAL((++nearby.begin())->first,1);
    BOOST_CHECK_EQUAL((++nearby.begin())->second,0);

    //Check duplicates are handled: wider
    nearby = lines_near(tab, pos2, 25);
    BOOST_CHECK_EQUAL(nearby.size(),4);
    BOOST_CHECK_EQUAL(nearby.at(0),0);
    BOOST_CHECK_EQUAL(nearby.at(1),0);
    BOOST_CHECK_EQUAL(nearby.at(2),20*20+10*10.);
    BOOST_CHECK_EQUAL(nearby.at(3),10*10.);

    //Check periodic wrapping is working
    double pos5[3] = {1000,9999.9,9999.9};
    nearby = lines_near(tab, pos5, 0.6);
    BOOST_CHECK_EQUAL(nearby.size(),2);
    FLOATS_APPROX_NEAR_TO(nearby.at(4),0.5*0.5+0.2*0.2);
    FLOATS_APPROX_NEAR_TO(nearby.at(5),0.3*0.3+0.4*0.4);

    //Check multiple axes
    double pos4[3] = {1000.5,2000,501};
    nearby = lines_near(tab, pos4, 1.5);
    BOOST_CHECK_EQUAL(nearby.size(),3);
    FLOATS_APPROX_NEAR_TO(nearby.at(7),0.25);
    FLOATS_APPROX_NEAR_TO(nearby.at(8),0.25+1);
    FLOATS_APPROX_NEAR_TO(nearby.at(9),1);

}

/* Check the transpose: the particles near each line. */
BOOST_FIXTURE_TEST_CASE(check_index_table, TestLines)
{
    IndexTable tab = table();
    //Now test get_near_particles
    double poses[3*9] = { 500,2000,1000, 5000,2000.0,1000.0, 5010.0,2010,990,
                        4000,4000,4000, 1000,9999.9,9999.9, 1000.5,2000,501,
                        7500,7500,7500, 4008,4008.0,4008.0, 2000.0,9999,9999.8};
    double hh[9] = {1,1,20,25,0.6,1.5,7,10,0.8};
    NearParticles nearby_array = tab.get_near_particles(poses, hh, 9);
    BOOST_CHECK_EQUAL(nearby_array.nlines(), nextlos);
    //Did we pick up the right number of particles in all cases?
    BOOST_CHECK_EQUAL(nearby_array.size(0),1);
    BOOST_CHECK_EQUAL(nearby_array.size(1),1);
    BOOST_CHECK_EQUAL(nearby_array.size(2),1);
    BOOST_CHECK_EQUAL(nearby_array.size(3),2);
    BOOST_CHECK_EQUAL(nearby_array.size(4),1);
    BOOST_CHECK_EQUAL(nearby_array.size(5),2);
    BOOST_CHECK_EQUAL(nearby_array.size(6),3);
    BOOST_CHECK_EQUAL(nearby_array.size(7),1);
    BOOST_CHECK_EQUAL(nearby_array.size(8),1);
    BOOST_CHECK_EQUAL(nearby_array.size(9),1);
    BOOST_CHECK_EQUAL(nearby_array.size(10),0);
    BOOST_CHECK_EQUAL(nearby_array.size(11),0);
    BOOST_CHECK_EQUAL(nearby_array.size(12),0);
    //Check a few values
    BOOST_CHECK_EQUAL(nearby_array.part[nearby_array.offsets[0]],3);
    BOOST_CHECK(has_particle(nearby_array, 3, 3));
    BOOST_CHECK(has_particle(nearby_array, 5, 4));
    BOOST_CHECK(has_particle(nearby_array, 5, 8));
    //The particles of a line come out in increasing index order
    BOOST_CHECK_EQUAL(nearby_array.part[nearby_array.offsets[6]],0);
    BOOST_CHECK_EQUAL(nearby_array.part[nearby_array.offsets[6]+1],1);
    BOOST_CHECK_EQUAL(nearby_array.part[nearby_array.offsets[6]+2],2);
    BOOST_CHECK_EQUAL(nearby_array.part[nearby_array.offsets[8]],5);
}

/* Check that the segment of each line assigned to each cell is the part of the line
 * closest to it, by comparing to a direct search.*/
BOOST_AUTO_TEST_CASE(check_assign_cells)
{
    const double box = 100;
    //Small numbers of particles check the periodic wrapping
    const int nparts[7] = {1, 2, 3, 5, 30, 300, 3000};
    srand48(42);
    for(int trial = 0; trial < 140; trial++) {
        const int npart = nparts[trial % 7];
        std::vector<double> pos(3*npart), hh(npart, box);
        for(int i = 0; i < 3*npart; i++) {
            pos[i] = box*drand48();
            //Put some on a lattice, so that some cells are at the same place along the line,
            //or exactly the same distance from it.
            if(trial % 3 == 0)
                pos[i] = 10*floor(pos[i]/10);
        }
        double cofm[9];
        for(int i = 0; i < 9; i++) {
            if(trial % 2)
                cofm[i] = box*drand48();
            else
                cofm[i] = 10*floor(10*drand48());
        }
        const int axis[3] = {1, 2, 3};
        IndexTable tab(cofm, axis, 3, box);
        const NearParticles near = tab.get_near_particles(&pos[0], &hh[0], npart);
        for(int line = 0; line < 3; line++) {
            BOOST_REQUIRE_EQUAL(near.size(line), npart);
            const std::vector<double> lim = tab.assign_cells(line, near, &pos[0]);
            BOOST_REQUIRE_EQUAL(lim.size(), 2*npart);
            //The segments cover the line once
            double total = 0;
            for(int i = 0; i < npart; i++) {
                if(lim[2*i] > 2*box)
                    continue;
                BOOST_CHECK(lim[2*i] >= 0 && lim[2*i] <= box);
                BOOST_CHECK(lim[2*i+1] >= lim[2*i]);
                total += lim[2*i+1] - lim[2*i];
            }
            FLOATS_NEAR_TO(total, box);
            //and each point is in the segment of the closest cell.
            for(int k = 0; k < 200; k++) {
                const double xx = box*drand48();
                double mindist = 1e30, owndist = 1e30;
                for(int i = 0; i < npart; i++) {
                    double dx = fabs(pos[3*near.part[near.offsets[line]+i]+line] - xx);
                    dx = std::min(dx, box - dx);
                    const double dist = dx*dx + near.dr2[near.offsets[line]+i];
                    mindist = std::min(mindist, dist);
                    if((xx >= lim[2*i] && xx <= lim[2*i+1]) || (xx + box >= lim[2*i] && xx + box <= lim[2*i+1]))
                        owndist = std::min(owndist, dist);
                }
                BOOST_CHECK_SMALL(owndist - mindist, 1e-8);
            }
        }
    }
    //No particles near a line
    const double cofm[3] = {50, 50, 50}, pos[3] = {10, 10, 10}, hh[1] = {1};
    const int axis[1] = {1};
    IndexTable tab(cofm, axis, 1, box);
    BOOST_CHECK(tab.assign_cells(0, tab.get_near_particles(pos, hh, 1), pos).empty());
}

/* Squared distance from the point xx on a line to the cell which owns it, given the segments from assign_cells.*/
static double owner_dist2(const NearParticles& list, const std::vector<double>& segs, const int line, const int axis, const double xx, const double pos[], const double box)
{
    double dist = 1e30;
    for(size_t i = 0; i < segs.size()/2; i++)
        if((xx >= segs[2*i] && xx <= segs[2*i+1]) || (xx + box >= segs[2*i] && xx + box <= segs[2*i+1])) {
            double dx = fabs(pos[3*list.part[list.offsets[line]+i]+axis-1] - xx);
            dx = std::min(dx, box - dx);
            dist = std::min(dist, dx*dx + list.dr2[list.offsets[line]+i]);
        }
    return dist;
}

/* Check that get_near_cells finds every cell which owns part of a line, whatever the smoothing lengths:
 * the segments should be the same as when all the particles are considered.*/
BOOST_AUTO_TEST_CASE(check_near_cells)
{
    const double box = 100;
    const int nparts[6] = {1, 2, 5, 30, 300, 3000};
    const int nline = 60;
    srand48(43);
    for(int trial = 0; trial < 120; trial++) {
        const int npart = nparts[trial % 6];
        std::vector<double> pos(3*npart), hh(npart), all(npart, box);
        for(int i = 0; i < npart; i++) {
            //Half the particles are in a small clump, which may be on the edge of the box
            for(int j = 0; j < 3; j++) {
                if(i % 2)
                    pos[3*i+j] = box*drand48();
                else
                    pos[3*i+j] = fmod(box + (trial % 5)*20 + 5*(drand48()-0.5), box);
                if(trial % 4 == 0)
                    pos[3*i+j] = 10*floor(pos[3*i+j]/10);
            }
            //Most particles are further than a smoothing length from every line
            if(trial % 3)
                hh[i] = 20*drand48()*drand48();
            else
                hh[i] = 1e-3;
        }
        //Each line needs at least one particle within a smoothing length
        hh[0] = box;
        std::vector<double> cofm(3*nline);
        std::vector<int> axis(nline);
        for(int i = 0; i < nline; i++) {
            axis[i] = i % 3 + 1;
            for(int j = 0; j < 3; j++) {
                if(i % 2)
                    cofm[3*i+j] = box*drand48();
                else
                    cofm[3*i+j] = (trial % 5)*20 + 10*(drand48()-0.5);
            }
        }
        IndexTable tab(&cofm[0], &axis[0], nline, box);
        const NearParticles near = tab.get_near_cells(&pos[0], &hh[0], npart);
        const NearParticles every = tab.get_near_particles(&pos[0], &all[0], npart);
        BOOST_REQUIRE_EQUAL(near.nlines(), nline);
        for(int line = 0; line < nline; line++) {
            const std::vector<double> lim = tab.assign_cells(line, near, &pos[0]);
            const std::vector<double> full = tab.assign_cells(line, every, &pos[0]);
            //Length of the line in each particle. Some may be the same distance from all of it, so compare distances below.
            double total = 0;
            for(size_t i = 0; i < lim.size()/2; i++)
                if(lim[2*i] < 2*box)
                    total += lim[2*i+1] - lim[2*i];
            FLOATS_NEAR_TO(total, box);
            for(int k = 0; k < 50; k++) {
                const double xx = box*drand48();
                //Distance from this point to its owner
                const double dist_near = owner_dist2(near, lim, line, axis[line], xx, &pos[0], box);
                const double dist_all = owner_dist2(every, full, line, axis[line], xx, &pos[0], box);
                BOOST_CHECK_SMALL(dist_near - dist_all, 1e-8);
            }
        }
    }
    //Nothing within a smoothing length of the line, and then no particles at all
    const double cofm[3] = {50, 50, 50};
    const int axis[1] = {1};
    IndexTable tab(cofm, axis, 1, box);
    const double pos[3] = {50, 60, 50};
    const double small = 9, large = 11;
    BOOST_CHECK_THROW(tab.get_near_cells(pos, &small, 1), std::invalid_argument);
    BOOST_CHECK_EQUAL(tab.get_near_cells(pos, &large, 1).size(0), 1);
    BOOST_CHECK_THROW(tab.get_near_cells(NULL, NULL, 0), std::invalid_argument);
}

/*Particles with zero density are left out only if we pass the density, and the rest keep their order.*/
BOOST_AUTO_TEST_CASE(check_near_particles_density)
{
    const double cofm[6] = {50, 50, 50, 20, 20, 20};
    const int axis[2] = {1, 3};
    const double pos[12] = {10, 50, 51,  20, 50, 49,  30, 51, 50,  21, 20, 70};
    const double hh[4] = {5, 5, 5, 5};
    const double dens[4] = {1, 0, 2, 0};
    IndexTable tab(cofm, axis, 2, 100);
    const NearParticles all = tab.get_near_particles(pos, hh, 4);
    BOOST_CHECK_EQUAL(all.size(0), 3);
    BOOST_CHECK_EQUAL(all.size(1), 1);
    const NearParticles some = tab.get_near_particles(pos, hh, 4, dens);
    BOOST_REQUIRE_EQUAL(some.size(0), 2);
    BOOST_CHECK_EQUAL(some.size(1), 0);
    BOOST_CHECK_EQUAL(some.part[0], 0);
    BOOST_CHECK_EQUAL(some.part[1], 2);
    BOOST_CHECK_EQUAL(some.dr2[1], all.dr2[2]);
}

BOOST_AUTO_TEST_CASE(check_erfc)
{
    //Mostly between the table points
    for(double uu = -7; uu < 5.9; uu += 0.00317) {
        BOOST_CHECK_SMALL(fast_erfc(uu) - erfc(uu), 1e-10);
        BOOST_CHECK_SMALL(fast_erfc(uu)/erfc(uu) - 1, 1e-7);
    }
    FLOATS_NEAR_TO(fast_erfc(0), 1);
    BOOST_CHECK_EQUAL(fast_erfc(ERFC_UMAX), 0);
    BOOST_CHECK_EQUAL(fast_erfc(1e30), 0);
    BOOST_CHECK_EQUAL(fast_erfc(-1e30), 2);
}

//Mean optical depth in a bin narrow enough to be the value at a point
#define TAU_AT(absorber, vv) ((absorber).tau_kern_outer((vv)-0.01, (vv)+0.01))
BOOST_AUTO_TEST_CASE(check_single_absorber)
{
    //Integrals evaluated numerically as usual with mathematica
    //H at 20000 K.
    double bb = 0.128557*sqrt(2e4/1);
    //Correction from the normalisation I worked out in mathematica,
    //because the smoothing length definition changed.
    const double corr = 3/(4*M_PI);
    //First test not offset. TAU_AT uses a narrow bin, so that this is the value at a point.
    SingleAbsorber sing(bb,0,10, SPH_CUBIC_SPLINE);
    //Absorption at the origin
    FLOATS_NEAR_TO(TAU_AT(sing, 0),corr*78.0495);
    FLOATS_NEAR_TO(TAU_AT(sing, 5),corr*72.6290);
    FLOATS_NEAR_TO(TAU_AT(sing, 10),corr*58.5230);
    FLOATS_NEAR_TO(TAU_AT(sing, 20),corr*24.6686);
    //Try different smoothing length
    SingleAbsorber sing2(bb,0,2, SPH_CUBIC_SPLINE);
    FLOATS_NEAR_TO(TAU_AT(sing2, 5),corr*14.8218);
    //Offset from the sightline
    SingleAbsorber sing3(bb,25,10, SPH_CUBIC_SPLINE);
    FLOATS_APPROX_NEAR_TO(TAU_AT(sing3, 0),corr*18.218);
    FLOATS_APPROX_NEAR_TO(TAU_AT(sing3, 5),corr*16.9436);
    //Check integrating over a range in v
    //Carbon
    bb = 0.128557*sqrt(2e4/16);
    SingleAbsorber sing4(bb,0,5, SPH_CUBIC_SPLINE);
    FLOATS_APPROX_NEAR_TO(sing4.tau_kern_outer(0,10),corr*16.0403);
    FLOATS_APPROX_NEAR_TO(sing4.tau_kern_outer(-5,5),corr*27.1978);
    //A wide bin is the mean of narrow ones
    double total = 0;
    for(int i = 0; i < 1000; ++i)
        total += sing4.tau_kern_outer(-5+0.03*i, -5+0.03*(i+1))/1000;
    FLOATS_NEAR_TO(sing4.tau_kern_outer(-5,25), total);
}

BOOST_AUTO_TEST_CASE(check_absorber_ngrid)
{
    //Narrow particles use the minimum
    BOOST_CHECK_EQUAL(absorber_ngrid(0, 2, SPH_CUBIC_SPLINE), NGRID);
    BOOST_CHECK_EQUAL(absorber_ngrid(8, 2, SPH_CUBIC_SPLINE), NGRID);
    //which is doubled for kernels with a sharp edge
    BOOST_CHECK_EQUAL(absorber_ngrid(4, 2, TOP_HAT_KERNEL), 2*NGRID);
    BOOST_CHECK_EQUAL(absorber_ngrid(4, 2, VORONOI_MESH), 2*NGRID);
    //Wide ones resolve the thermal broadening
    BOOST_CHECK_EQUAL(absorber_ngrid(80, 2, SPH_CUBIC_SPLINE), 80);
    BOOST_CHECK_EQUAL(absorber_ngrid(80, 2, SPH_QUINTIC_SPLINE), 80);
    BOOST_CHECK_EQUAL(absorber_ngrid(80, 2, TOP_HAT_KERNEL), 160);
    BOOST_CHECK_EQUAL(absorber_ngrid(80, 2, VORONOI_MESH), 160);
    //and very wide ones are limited, to the same maximum for all kernels
    BOOST_CHECK_EQUAL(absorber_ngrid(1e4, 1e-10, SPH_CUBIC_SPLINE), NGRID_MAX);
    BOOST_CHECK_EQUAL(absorber_ngrid(1e4, 1e-10, TOP_HAT_KERNEL), NGRID_MAX);
}

/* A uniform particle convolved with a gaussian is a difference of error functions.
 * Check we reproduce this for particles much wider than the thermal broadening.*/
BOOST_AUTO_TEST_CASE(check_wide_absorber)
{
    const double bb = 2.4;
    for(double vhigh = 1; vhigh < 200; vhigh *= 2)
    {
        SingleAbsorber tophat(bb, 0, vhigh, TOP_HAT_KERNEL);
        //The mesh kernel takes the limits of the segment, and has no normalisation
        SingleAbsorber mesh(bb, 10, 10+2*vhigh, VORONOI_MESH);
        //A segment which starts at the edge of the box
        SingleAbsorber edge(bb, 0, 2*vhigh, VORONOI_MESH);
        const double peak = bb*sqrt(M_PI)*erf(vhigh/bb);
        for(double vv = 0; vv < vhigh + 3*bb; vv += 0.1*bb)
        {
            const double exact = bb*sqrt(M_PI)/2*(erf((vhigh-vv)/bb) + erf((vhigh+vv)/bb));
            BOOST_CHECK_SMALL(TAU_AT(tophat, vv)*4*M_PI/3 - exact, 0.0125*peak);
            BOOST_CHECK_SMALL(TAU_AT(mesh, vv) - exact, 0.0125*peak);
            BOOST_CHECK_SMALL(TAU_AT(edge, vv) - exact, 0.0125*peak);
        }
    }
}

#define  BOLTZMANN  1.3806504e-16  /*  ergs K-1 or cm2 g s-2 K-1 */
#define  PROTONMASS  1.67262178e-24 /* 1 a.m.u */
//Little macros to help in the below
#define vbin(bin, pos) (10000*velfac/TNBINS*(bin) - velfac*(pos))
#define SA(bin, pos, dens) (amp*(dens)/bb*sing.tau_kern_outer(vbin((bin),(pos)), vbin((bin+1),(pos)))/velfac)
BOOST_AUTO_TEST_CASE(check_add_tau)
{
    //Give it the properties of Lyman alpha, a 10 Mpc box size, and a velfac from z=3.
    double velfac = 414.50523718485636/1e3 * 0.2 / 0.71;
    LineAbsorption test(1215.6701e-10,0.416400,1.00794,velfac, 10000, SPH_CUBIC_SPLINE,1e-5);
    //Since SingleAbsorber is tested above, use it in this test
    double temp = 2e4;
    double bb  = sqrt(2.0*BOLTZMANN/(PROTONMASS))/1e5*sqrt(temp/1.00794);
    double smooth = 3;
    double amp = 7.57973e-15;
    SingleAbsorber sing(bb,0,velfac*smooth, SPH_CUBIC_SPLINE);
    //Conversion factor from cm to kpc/h at z=3
    double rscale = 3.085678e21*0.25/0.7;
    double tau[TNBINS] = {0};
    /* Various checks on the column density*/
    //Bins are 5kpc (1.5km/s) wide.
    test.add_tau_particle(tau, TNBINS, 0, 1e-3*rscale,5002.5, 0,temp, smooth);
    //Compare resulting tau to explicit calls to SingleAbsorber
    FLOATS_NEAR_TO(tau[999],SA(999,5002.5, 1e-3*rscale));
    FLOATS_NEAR_TO(tau[1000],SA(1000, 5002.5,1e-3*rscale));
    //Symmetric function
    FLOATS_NEAR_TO(tau[1001],tau[999]);
    //Check tail: these bins are about 60 km/s from the particle
    FLOATS_NEAR_TO(tau[900],SA(900,5002.5, 1e-3*rscale));
    FLOATS_NEAR_TO(tau[901],SA(901,5002.5, 1e-3*rscale));
    FLOATS_NEAR_TO(tau[902],SA(902,5002.5, 1e-3*rscale));
    //Reset tau
    memset(tau, 0, TNBINS*sizeof(double));
    //Check peculiar vel dependence: this should just induce an offset
    //3 bins
    double pecvel = 10000/TNBINS*3*velfac;
    test.add_tau_particle(tau, TNBINS, 0, 1e-3*rscale,5002.5,pecvel ,temp, smooth);
    FLOATS_NEAR_TO(tau[1002],SA(999,5002.5, 1e-3*rscale));
    FLOATS_NEAR_TO(tau[1003],SA(1000, 5002.5,1e-3*rscale));
    //Symmetric function
    FLOATS_NEAR_TO(tau[1004],tau[1002]);
    memset(tau, 0, TNBINS*sizeof(double));
    //Offset enough to not add anything
    test.add_tau_particle(tau, TNBINS, 1, 1,5002.5, 0,10000, 1);
    FLOATS_NEAR_TO(tau[1000],0);
    FLOATS_NEAR_TO(tau[1501],0);
}

//Check that if we compute column density and optical depth with the same input, we get a consistent answer.
/*Several lines found together should be the same as each on its own.*/
BOOST_AUTO_TEST_CASE(check_add_tau_lines)
{
    const int nbins = 1000, nlines = 3;
    const double velfac = 0.1, boxsize = 10000;
    //Lyman alpha, Lyman beta and a much weaker line, which stops closer to the particle
    const double lambda[nlines] = {1215.67e-8, 1025.72e-8, 1025.72e-8};
    const double fosc[nlines] = {0.4164, 0.0791, 1e-6};
    //At the lowest temperature the lines are much narrower than a bin
    const double temps[3] = {1e4, 1.5e3, 1};
    const int kernels[4] = {TOP_HAT_KERNEL, SPH_CUBIC_SPLINE, VORONOI_MESH, SPH_QUINTIC_SPLINE};
    for(int kk = 0; kk < 4; ++kk) for(int tt = 0; tt < 3; ++tt)
    {
        const double dr2 = kernels[kk] == VORONOI_MESH ? 40 : 100;
        std::vector<double> together(nlines*nbins, 0.);
        LineAbsorption all(nlines, lambda, fosc, 1., velfac, boxsize, kernels[kk], 1e-7);
        all.add_tau_particle(&together[0], nbins, nbins, dr2, 1e12, 42., 13., temps[tt], 60.);
        for(int l = 0; l < nlines; ++l)
        {
            std::vector<double> single(nbins, 0.);
            LineAbsorption one(lambda[l], fosc[l], 1., velfac, boxsize, kernels[kk], 1e-7);
            one.add_tau_particle(&single[0], nbins, dr2, 1e12, 42., 13., temps[tt], 60.);
            BOOST_CHECK(*std::max_element(single.begin(), single.end()) > 0);
            for(int j = 0; j < nbins; ++j)
                BOOST_CHECK_SMALL(together[l*nbins+j] - single[j], 1e-10*single[j] + 1e-300);
        }
    }
}

BOOST_AUTO_TEST_CASE(check_tau_colden_consistency)
{
    //Give it the properties of Lyman alpha, a 10 Mpc box size, and a velfac from z=3.
    double velfac = 414.50523718485636/1e3 * 0.2 / 0.71;
    LineAbsorption test(1215.6701e-10,0.416400,1.00794,velfac, 10000, SPH_CUBIC_SPLINE,1e-5);
    //Since SingleAbsorber is tested above, use it in this test
    double temp = 2e4;
    double smooth = 3;
    double amp = 7.57973e-15;
    //Conversion factor from cm to kpc/h at z=3
    double rscale = 3.085678e21*0.25/0.7;
    double tau[TNBINS] = {0};
    double colden[TNBINS] = {0};
    //Bins are 5kpc (1.5km/s) wide: add particle to both tau and colden.
    //Check that the ratio between optical depth and column density is correct.
    test.add_tau_particle(tau, TNBINS, 0, 0.1*rscale,5002.5, 0,temp, smooth);
    test.add_colden_particle(colden, TNBINS, 0, 0.1*rscale,5002.5, smooth);
    double scolden = std::accumulate(colden, colden+TNBINS,0.);
    double stau =  std::accumulate(tau, tau+TNBINS,0.);
    FLOATS_NEAR_TO(stau/scolden, amp/velfac/2.81809);
}
