#include "index_table.h"
#include <algorithm>
#include <cmath>
#include <cassert>
#ifdef _OPENMP
#include <omp.h>
#endif

//The thread that is running, and how many of them there could be.
//Compiling without OpenMP leaves one of each.
static inline int this_thread()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

static inline int max_threads()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

static inline int cur_threads()
{
#ifdef _OPENMP
    return omp_get_num_threads();
#else
    return 1;
#endif
}

/* The two coordinates transverse to each (1-indexed) sightline axis. */
static const int PERP[4][2] = {{0,0},{1,2},{0,2},{0,1}};

// Bucket the lines of each axis onto their own mesh.
IndexTable::IndexTable(const double cofm_i[], const int axis_i[], const int NumLos_i, const double box):
  cofm(cofm_i), axis(axis_i), NumLos(NumLos_i), boxsize(box)
{
        std::vector<int> lines[3];
        for(int i=0;i<NumLos;i++){
            assert(axis[i] > 0 && axis[i] < 4);
            lines[axis[i]-1].push_back(i);
        }
        for(int ax = 0; ax < 3; ax++)
            mesh[ax].build(cofm, lines[ax], PERP[ax+1][0], PERP[ax+1][1], boxsize);
        return;
}

/*This function takes a particle list and returns, for each line, the list of
 * particles near it: near is defined as dx^2+dy^2 < h^2.
 * Each thread searches a contiguous chunk of the particles into its own
 * buffer, counting as it goes how many particles it found for each line.
 * Those counts give every thread a place to write in the output, so the
 * particles can be gathered without a lock, and in one pass over them.
 * Each thread searches its chunk in order, and the chunks are handed out
 * in order, so the particles of a line come out sorted by particle index,
 * as they were when each line kept a std::map. */
NearParticles IndexTable::get_near_particles(const double pos[], const double hh[], const long long npart)
{
    const int nthread = max_threads();
    //Particle indices are 64 bit, line indices are bounded by NumLos.
    std::vector<std::vector<long long> > tpart(nthread);
    std::vector<std::vector<int> > tline(nthread);
    std::vector<std::vector<double> > tdr2(nthread);
    //How many particles each thread found for each line.
    std::vector<long long> counts((long long)nthread*NumLos, 0);
    #pragma omp parallel
    {
        const int tid = this_thread();
        std::vector<long long>& mypart = tpart[tid];
        std::vector<int>& myline = tline[tid];
        std::vector<double>& mydr2 = tdr2[tid];
        long long * mycount = &counts[(long long)tid*NumLos];
        /*Most particles reaching here are near one line, so this is about the
         * right size, and saves regrowing the buffers as they fill.*/
        const size_t guess = npart/nthread + 16;
        mypart.reserve(guess);
        myline.reserve(guess);
        mydr2.reserve(guess);
        /* Static schedule hands the chunks out round robin in order of the thread number.
         * So thread t searches the t'th chunk, which is what puts the particles of a line in order.*/
        const int nth = cur_threads();
        const long long chunk = (npart + nth - 1)/nth;
        #pragma omp for schedule(static, chunk)
        for(long long i = 0; i < npart; i++){
            for_each_near_line(&(pos[3*i]), hh[i], [&](const int iproc, const double dr2){
                    mypart.push_back(i);
                    myline.push_back(iproc);
                    mydr2.push_back(dr2);
                    mycount[iproc]++;
                });
        }
    }
    //Where each thread starts writing for each line: line major and thread
    //minor, so that the chunks of a line end up in the order searched.
    NearParticles nearby;
    nearby.offsets.resize(NumLos+1);
    std::vector<long long> start((long long)nthread*NumLos);
    long long total = 0;
    for(int il = 0; il < NumLos; il++){
        nearby.offsets[il] = total;
        for(int it = 0; it < nthread; it++){
            start[(long long)it*NumLos + il] = total;
            total += counts[(long long)it*NumLos + il];
        }
    }
    nearby.offsets[NumLos] = total;
    nearby.part.resize(total);
    nearby.dr2.resize(total);
    //One iteration per buffer, however many threads there turn out to be.
    #pragma omp parallel for schedule(static, 1)
    for(int it = 0; it < nthread; it++){
        long long * where = &start[(long long)it*NumLos];
        const size_t nent = tpart[it].size();
        for(size_t k = 0; k < nent; k++){
            const long long ii = where[tline[it][k]]++;
            nearby.part[ii] = tpart[it][k];
            nearby.dr2[ii] = tdr2[it][k];
        }
    }
    return nearby;
}

/* A cell which may own part of a sightline.*/
struct LineCell
{
    //Position of the cell center along the line, relative to the first cell.
    double x;
    //Squared distance of the cell center from the line.
    double dr2;
    //Index in the list of particles near this line.
    long long ind;
    bool operator<(const LineCell& other) const
    {
        if(x != other.x)
            return x < other.x;
        if(dr2 != other.dr2)
            return dr2 < other.dr2;
        return ind < other.ind;
    }
};

/* Find the segment of a sightline which is inside the Voronoi cell of each particle near it.
 *
 * A point x on the line belongs to the cell whose center minimises the squared distance
 * (x - x_i)^2 + dr2_i. These are parabolas with the same shape, so any two of them cross exactly once,
 * and the segments are the lower envelope of the parabolas. This can be found exactly with one pass
 * over the cells sorted by x_i, keeping a stack of the cells which are on the envelope so far.
 *
 * The box is periodic. The cell with the smallest dr2 always owns the point on the line closest
 * to its center, so cut the line there: we need the envelope between this cell and its own image one box away.
 * Images of the other cells outside this range are always further away than the first cell or its image.
 *
 * Returns the lower and upper limits of the segment for each particle near the line, in elements 2*i and 2*i+1.
 * The lower limit is in [0, boxsize). The upper limit is larger than boxsize if the segment wraps around the box.
 * Both limits are 3*boxsize for a particle which does not own any of the line.*/
std::vector<double> IndexTable::assign_cells(const int line_i, const NearParticles& nearby, const double pos[])
{
    const long long first = nearby.offsets[line_i];
    const long long Ncells = nearby.size(line_i);
    std::vector<double> limits(2*Ncells, 3*boxsize);
    //Nothing is near this line, so there is nothing to assign.
    if(Ncells == 0)
        return limits;
    const int ax = axis[line_i]-1;
    //Find the cell closest to the line
    long long imin = 0;
    for(long long i = 1; i < Ncells; ++i)
        if(nearby.dr2[first+i] < nearby.dr2[first+imin])
            imin = i;
    const double x0 = pos[3*nearby.part[first+imin]+ax];
    //Sort the other cells by their distance along the line from this one.
    std::vector<LineCell> cells;
    cells.reserve(Ncells+1);
    for(long long i = 0; i < Ncells; ++i) {
        if(i == imin)
            continue;
        double x = fmod(pos[3*nearby.part[first+i]+ax] - x0, boxsize);
        if(x < 0)
            x += boxsize;
        //Is further away than the first cell everywhere. The second condition is for roundoff.
        if(x <= 0 || x >= boxsize)
            continue;
        cells.push_back({x, nearby.dr2[first+i], i});
    }
    std::sort(cells.begin(), cells.end());
    //The periodic image of the first cell
    cells.push_back({boxsize, nearby.dr2[first+imin], imin});

    //The envelope so far, and the place where each cell on it takes over from the one before.
    std::vector<LineCell> env;
    std::vector<double> start;
    env.reserve(Ncells+1);
    start.reserve(Ncells+1);
    env.push_back({0, nearby.dr2[first+imin], imin});
    start.push_back(0);
    for(const LineCell& cell : cells) {
        //At the same place as the last cell, but no closer to the line because of the sort order.
        //The last cell considered is always at the back of the envelope.
        if(cell.x == env.back().x)
            continue;
        double cross;
        while(true) {
            const LineCell& last = env.back();
            cross = (last.x + cell.x)/2 + (cell.dr2 - last.dr2)/(cell.x - last.x)/2;
            //The last cell is never the closest: remove it.
            //The first cell is the closest to the line, so it always stays.
            if(env.size() > 1 && cross <= start.back()) {
                env.pop_back();
                start.pop_back();
            }
            else
                break;
        }
        env.push_back(cell);
        start.push_back(cross);
    }
    //The last entry is the image of the first cell, which owns both ends of the range.
    const size_t last = env.size()-1;
    start[0] = start[last] - boxsize;
    for(size_t i = 0; i < last; ++i) {
        double low = x0 + start[i];
        const double shift = boxsize*floor(low/boxsize);
        low -= shift;
        limits[2*env[i].ind] = low;
        limits[2*env[i].ind+1] = low + (start[i+1] - start[i]);
    }
    return limits;
}
