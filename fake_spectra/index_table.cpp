#include "index_table.h"
#include <algorithm>
#include <cmath>
#include <cassert>
#include <stdexcept>
#include <string>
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

/* Move a position to its periodic image in [0, boxsize).*/
static inline double wrap_box(const double x, const double boxsize)
{
    const double wrapped = x - boxsize*floor(x/boxsize);
    //Roundoff can give boxsize for a tiny negative position.
    if(wrapped >= 0 && wrapped < boxsize)
        return wrapped;
    return 0;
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

/* The particles one thread found near the lines, and how many of them there were for each line.*/
struct NearBuffer
{
    std::vector<long long> part;
    std::vector<int> line;
    std::vector<double> dr2;
    long long * counts;

    void add(const long long ipart, const int iproc, const double dist2)
    {
        part.push_back(ipart);
        line.push_back(iproc);
        dr2.push_back(dist2);
        counts[iproc]++;
    }
};

/* Call search(i, buffer) for each particle i, which should add the lines it is near to the buffer,
 * and collect the results into a list of particles for each line.
 * Each thread searches a contiguous chunk of the particles into its own
 * buffer, counting as it goes how many particles it found for each line.
 * Those counts give every thread a place to write in the output, so the
 * particles can be gathered without a lock, and in one pass over them.
 * Each thread searches its chunk in order, and the chunks are handed out
 * in order, so the particles of a line come out sorted by particle index,
 * as they were when each line kept a std::map.
 * nguess is the number of entries to make space for at the start.*/
template<class F> static NearParticles gather_particles(const long long npart, const int NumLos, const long long nguess, F search)
{
    const int nthread = max_threads();
    //Particle indices are 64 bit, line indices are bounded by NumLos.
    std::vector<NearBuffer> buffers(nthread);
    //How many particles each thread found for each line.
    std::vector<long long> counts((long long)nthread*NumLos, 0);
    #pragma omp parallel
    {
        const int tid = this_thread();
        NearBuffer& mybuf = buffers[tid];
        mybuf.counts = &counts[(long long)tid*NumLos];
        //Saves regrowing the buffers as they fill.
        const size_t guess = nguess/nthread + 16;
        mybuf.part.reserve(guess);
        mybuf.line.reserve(guess);
        mybuf.dr2.reserve(guess);
        /* Static schedule hands the chunks out round robin in order of the thread number.
         * So thread t searches the t'th chunk, which is what puts the particles of a line in order.*/
        const int nth = cur_threads();
        const long long chunk = (npart + nth - 1)/nth;
        #pragma omp for schedule(static, chunk)
        for(long long i = 0; i < npart; i++)
            search(i, mybuf);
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
        const NearBuffer& buf = buffers[it];
        const size_t nent = buf.part.size();
        for(size_t k = 0; k < nent; k++){
            const long long ii = where[buf.line[k]]++;
            nearby.part[ii] = buf.part[k];
            nearby.dr2[ii] = buf.dr2[k];
        }
    }
    return nearby;
}

/*This function takes a particle list and returns, for each line, the list of
 * particles near it: near is defined as dx^2+dy^2 < h^2.
 * Particles with zero density add nothing to a spectrum, so are skipped if we are given the density.*/
NearParticles IndexTable::get_near_particles(const double pos[], const double hh[], const long long npart, const double dens[])
{
    //Most particles reaching here are near one line, so npart is about the right size.
    return gather_particles(npart, NumLos, npart, [&](const long long i, NearBuffer& buf){
            if(dens && dens[i] == 0)
                return;
            for_each_near_line(&(pos[3*i]), hh[i], [&](const int iproc, const double dr2){
                    buf.add(i, iproc, dr2);
                });
        });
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

/* Which cell owns each part of a sightline.
 * The line is cut at the center of the first cell, x0, which is the one closest to it. Cell i then owns the
 * part of the line from x0 + start[i] to x0 + start[i+1]. The last entry is the image of the first cell one box away.*/
struct LineEnvelope
{
    double x0;
    std::vector<LineCell> cells;
    std::vector<double> start;
};

/* Find which of some cells owns each part of a sightline, along the axis ax (0-indexed).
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
 * There must be at least one cell.*/
static LineEnvelope find_envelope(const int line_i, const NearParticles& nearby, const double pos[], const int ax, const double boxsize)
{
    const long long first = nearby.offsets[line_i];
    const long long Ncells = nearby.size(line_i);
    LineEnvelope env;
    //Find the cell closest to the line
    long long imin = 0;
    for(long long i = 1; i < Ncells; ++i)
        if(nearby.dr2[first+i] < nearby.dr2[first+imin])
            imin = i;
    env.x0 = pos[3*nearby.part[first+imin]+ax];
    //Sort the other cells by their distance along the line from this one.
    std::vector<LineCell> cells;
    cells.reserve(Ncells+1);
    for(long long i = 0; i < Ncells; ++i) {
        if(i == imin)
            continue;
        double x = fmod(pos[3*nearby.part[first+i]+ax] - env.x0, boxsize);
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
    env.cells.push_back({0, nearby.dr2[first+imin], imin});
    env.start.push_back(0);
    for(const LineCell& cell : cells) {
        //At the same place as the last cell, but no closer to the line because of the sort order.
        //The last cell considered is always at the back of the envelope.
        if(cell.x == env.cells.back().x)
            continue;
        double cross;
        while(true) {
            const LineCell& last = env.cells.back();
            cross = (last.x + cell.x)/2 + (cell.dr2 - last.dr2)/(cell.x - last.x)/2;
            //The last cell is never the closest: remove it.
            //The first cell is the closest to the line, so it always stays.
            if(env.cells.size() > 1 && cross <= env.start.back()) {
                env.cells.pop_back();
                env.start.pop_back();
            }
            else
                break;
        }
        env.cells.push_back(cell);
        env.start.push_back(cross);
    }
    //The image of the first cell owns both ends of the range.
    env.start[0] = env.start.back() - boxsize;
    return env;
}

/* Find the segment of a sightline which is inside the Voronoi cell of each particle in nearby.
 * nearby should come from get_near_cells, so that no cell which owns part of the line is missing.
 *
 * Returns the lower and upper limits of the segment for each particle near the line, in elements 2*i and 2*i+1.
 * The lower limit is in [0, boxsize). The upper limit is larger than boxsize if the segment wraps around the box.
 * Both limits are 3*boxsize for a particle which does not own any of the line.*/
std::vector<double> IndexTable::assign_cells(const int line_i, const NearParticles& nearby, const double pos[])
{
    std::vector<double> limits(2*nearby.size(line_i), 3*boxsize);
    //Nothing is near this line, so there is nothing to assign.
    if(limits.empty())
        return limits;
    const LineEnvelope env = find_envelope(line_i, nearby, pos, axis[line_i]-1, boxsize);
    for(size_t i = 0; i + 1 < env.cells.size(); ++i) {
        const double low = wrap_box(env.x0 + env.start[i], boxsize);
        limits[2*env.cells[i].ind] = low;
        limits[2*env.cells[i].ind+1] = low + (env.start[i+1] - env.start[i]);
    }
    return limits;
}

/* A place where the owner of a sightline changes.*/
struct CellEdge
{
    //Position along the line, in [0, boxsize)
    double x;
    //Squared distance to the two cells which meet here.
    double dist2;
    bool operator<(const CellEdge& other) const
    {
        return x < other.x;
    }
};

/* Is a particle closer to one of the edges on a sightline than the cells which meet there?
 * x is the position of the particle along the line, in [0, boxsize), and dr2 its squared distance from the line.
 * edges is sorted, and max2 is the largest dist2 in it.*/
static bool is_closer(const std::vector<CellEdge>& edges, const double max2, const double x, const double dr2, const double boxsize)
{
    if(dr2 >= max2)
        return false;
    //Only edges within this distance along the line can be closer to the particle.
    const double width = sqrt(max2 - dr2);
    const CellEdge low = {wrap_box(x - width, boxsize), 0};
    size_t ii = std::lower_bound(edges.begin(), edges.end(), low) - edges.begin();
    for(size_t n = 0; n < edges.size(); ++n, ++ii) {
        if(ii >= edges.size())
            ii = 0;
        double ahead = edges[ii].x - low.x;
        if(ahead < 0)
            ahead += boxsize;
        if(ahead > 2*width)
            return false;
        double dx = fabs(edges[ii].x - x);
        if(dx > 0.5*boxsize)
            dx = boxsize - dx;
        if(dx*dx + dr2 < edges[ii].dist2)
            return true;
    }
    return false;
}

/* Find, for each sightline, the particles whose Voronoi cells own part of it. May include some which do not.
 *
 * A point on the line belongs to the closest particle, however far away that is, so it is not enough to take the
 * particles within a smoothing length of the line. A particle at the edge of a dense clump has a small smoothing
 * length, but its cell extends a long way into the diffuse gas outside.
 *
 * So first divide the line between the particles within a smoothing length, and then look for any others which are
 * closer than these. The difference between the squared distances from a point on the line to two particles is linear
 * in the position of the point. Hence the difference between a new particle and the owner of each segment
 * is smallest at one of the ends of the segment, and a particle owns part of the line only if it is closer
 * than the current owner at one of these edges. This also means one extra search is always enough: a particle
 * which is not closer than the first set of owners cannot be closer than the final ones.
 *
 * The smoothing lengths affect only the time taken, not the result. However, every line should have something within
 * a smoothing length, so throws std::invalid_argument if one does not: the snapshot is probably broken.*/
NearParticles IndexTable::get_near_cells(const double pos[], const double hh[], const long long npart)
{
    NearParticles nearby = get_near_particles(pos, hh, npart);
    //Check this here, as an exception cannot leave a parallel region.
    int nempty = 0, empty = 0;
    for(int i = 0; i < NumLos; i++)
        if(nearby.size(i) == 0) {
            if(nempty == 0)
                empty = i;
            nempty++;
        }
    if(nempty > 0)
        throw std::invalid_argument(std::to_string(nempty) + " of " + std::to_string(NumLos) +
            " sightlines have no gas cells within a smoothing length. The first is sightline " + std::to_string(empty) +
            ", along axis " + std::to_string(axis[empty]) + " at (" + std::to_string(cofm[3*empty]) + ", " +
            std::to_string(cofm[3*empty+1]) + ", " + std::to_string(cofm[3*empty+2]) +
            "). Is the snapshot missing some of the gas, or are the units of the positions or smoothing lengths wrong?");

    //Divide each line between these particles. Those which do not own any of it are not needed again.
    std::vector<std::vector<long long> > owner(NumLos);
    std::vector<std::vector<double> > owner_dr2(NumLos);
    std::vector<std::vector<CellEdge> > edges(NumLos);
    std::vector<double> max2(NumLos, 0);
    #pragma omp parallel for schedule(dynamic, 16)
    for(int i = 0; i < NumLos; i++) {
        const LineEnvelope env = find_envelope(i, nearby, pos, axis[i]-1, boxsize);
        for(size_t k = 0; k + 1 < env.cells.size(); ++k) {
            const LineCell& cell = env.cells[k];
            owner[i].push_back(nearby.part[nearby.offsets[i] + cell.ind]);
            owner_dr2[i].push_back(cell.dr2);
            const double dx = env.start[k+1] - cell.x;
            const CellEdge edge = {wrap_box(env.x0 + env.start[k+1], boxsize), dx*dx + cell.dr2};
            edges[i].push_back(edge);
            max2[i] = std::max(max2[i], edge.dist2);
        }
        std::sort(edges[i].begin(), edges[i].end());
    }
    //This can be large, so free it.
    nearby = NearParticles();

    /* The particles we want are closer to the line than sqrt(max2). This can be very different for each line,
     * so group lines for which it is the same within a factor of two, and search for each group separately.
     * Otherwise one line in a void would mean comparing every particle to every line.*/
    const int nlevel = 32;
    std::vector<int> lines[nlevel][3];
    double radius[nlevel] = {0};
    for(int i = 0; i < NumLos; i++) {
        const double rad = sqrt(max2[i]);
        int level = 0;
        while(level < nlevel-1 && rad < ldexp(boxsize, -level-1))
            level++;
        lines[level][axis[i]-1].push_back(i);
        radius[level] = std::max(radius[level], rad);
    }
    std::vector<LineMesh> search;
    std::vector<double> search_radius;
    for(int level = 0; level < nlevel; level++)
        for(int ax = 0; ax < 3; ax++)
            if(!lines[level][ax].empty()) {
                search.push_back(LineMesh());
                search.back().build(cofm, lines[level][ax], PERP[ax+1][0], PERP[ax+1][1], boxsize);
                search_radius.push_back(radius[level]);
            }

    const NearParticles extra = gather_particles(npart, NumLos, 0, [&](const long long i, NearBuffer& buf){
            for(size_t m = 0; m < search.size(); m++)
                search[m].query(&(pos[3*i]), search_radius[m], [&](const int iproc, const double dr2){
                        //Already considered
                        if(dr2 <= hh[i]*hh[i])
                            return;
                        const double x = wrap_box(pos[3*i+axis[iproc]-1], boxsize);
                        if(is_closer(edges[iproc], max2[iproc], x, dr2, boxsize))
                            buf.add(i, iproc, dr2);
                    });
        });

    //Put the two sets together
    NearParticles cells;
    cells.offsets.assign(1, 0);
    for(int i = 0; i < NumLos; i++)
        cells.offsets.push_back(cells.offsets[i] + owner[i].size() + extra.size(i));
    cells.part.resize(cells.offsets[NumLos]);
    cells.dr2.resize(cells.offsets[NumLos]);
    #pragma omp parallel for
    for(int i = 0; i < NumLos; i++) {
        const long long start = cells.offsets[i], middle = start + owner[i].size();
        std::copy(owner[i].begin(), owner[i].end(), cells.part.begin() + start);
        std::copy(owner_dr2[i].begin(), owner_dr2[i].end(), cells.dr2.begin() + start);
        std::copy(extra.part.begin() + extra.offsets[i], extra.part.begin() + extra.offsets[i+1], cells.part.begin() + middle);
        std::copy(extra.dr2.begin() + extra.offsets[i], extra.dr2.begin() + extra.offsets[i+1], cells.dr2.begin() + middle);
    }
    return cells;
}
