#include <Python.h>
#include "numpy/arrayobject.h"
#include "part_int.h"
#include <stdexcept>
#include <algorithm>
#include <vector>

/*Wraps the flux_extractor into a python module called spectra_priv. Don't call this directly, call the python wrapper.*/

/*Check whether the passed array has type typename. Returns 1 if it doesn't, 0 if it does.*/
int check_type(PyArrayObject * arr, int npy_typename)
{
  //PyArray_DescrFromType hands out a new reference, which we own.
  PyArray_Descr * descr = PyArray_DescrFromType(npy_typename);
  const int badtype = !PyArray_EquivTypes(PyArray_DESCR(arr), descr);
  Py_DECREF(descr);
  return badtype;
}

/* Holds the contiguous version of an input array. PyArray_GETCONTIGUOUS takes
 * a reference, and may hand back a fresh array rather than the one passed in,
 * so the reference has to be dropped on every path out of the interpolation,
 * including the error ones. */
class ContiguousArray
{
  public:
    explicit ContiguousArray(PyArrayObject * arr): contig(PyArray_GETCONTIGUOUS(arr)) {}
    ~ContiguousArray()
    {
        Py_XDECREF(contig);
    }
    //The reference is owned by exactly one of these.
    ContiguousArray(const ContiguousArray&) = delete;
    ContiguousArray& operator=(const ContiguousArray&) = delete;
    //False if getting a contiguous copy failed, in which case data() is not usable.
    bool valid() const
    {
        return contig != NULL;
    }
    void * data() const
    {
        return PyArray_DATA(contig);
    }
  private:
    PyArrayObject * contig;
};

/* Holds a property of each atomic line, converted to a contiguous array of doubles
 * from either a number, for a single line, or a one-dimensional array.*/
class LineArray
{
  public:
    explicit LineArray(PyObject * obj): contig((PyArrayObject *) PyArray_ContiguousFromAny(obj, NPY_DOUBLE, 0, 1)) {}
    ~LineArray()
    {
        Py_XDECREF(contig);
    }
    LineArray(const LineArray&) = delete;
    LineArray& operator=(const LineArray&) = delete;
    //False if the conversion failed, in which case a python exception is set.
    bool valid() const
    {
        return contig != NULL;
    }
    bool is_array() const
    {
        return PyArray_NDIM(contig) > 0;
    }
    int size() const
    {
        return PyArray_SIZE(contig);
    }
    const double * data() const
    {
        return (const double *) PyArray_DATA(contig);
    }
  private:
    PyArrayObject * contig;
};


/*****************************************************************************/
/*Interface for SPH interpolation. What is computed depends on the first argument, compute_tau:
 * 0 - column density, with shape (NumLos, nbins). vel and temp are not used.
 * 1 - optical depth, with shape (NumLos, nbins). lambda, gamma and fosc may instead be arrays, for several
 *     lines of the same species. Then the shape is (nlines, NumLos, nbins).
 * 2 - column density multiplied by (1, vx, vy, vz, temp), with shape (NumLos, nbins, 5).*/
extern "C" PyObject * Py_Particle_Interpolation(PyObject *self, PyObject *args)
{
    //Things which should be from input
    int nbins, NumLos, compute_tau, kernel;
    long long Npart;
    //atime is not used, but kept so that the arguments do not change.
    double box100, velfac, amumass, atime, tautail;
    npy_intp size[3];
    //Input variables in np format
    PyArrayObject *pos, *vel, *dens, *temp, *h;
    PyArrayObject *cofm, *axis;
    //Line data: either numbers or arrays
    PyObject *lambda, *gamma, *fosc;

    //Get our input
    if(!PyArg_ParseTuple(args, "iiidddOOOddO!O!O!O!O!O!O!", &compute_tau, &nbins, &kernel, &box100,  &velfac, &atime, &lambda, &gamma, &fosc, &amumass, &tautail, &PyArray_Type, &pos, &PyArray_Type, &vel, &PyArray_Type, &dens, &PyArray_Type, &temp, &PyArray_Type, &h, &PyArray_Type, &axis, &PyArray_Type, &cofm) )
    {
      PyErr_SetString(PyExc_AttributeError, "Incorrect arguments: use compute_tau, nbins, boxsize, velfac, atime, lambda, gamma, fosc, species mass (amu), min. tau,  pos, vel, dens, temp, h, axis, cofm\n");
      return NULL;
    }

    //Check that our input has the right types
    if(check_type(pos, NPY_DOUBLE) || check_type(vel, NPY_DOUBLE) || check_type(dens, NPY_DOUBLE) || check_type(temp, NPY_DOUBLE) || check_type(h, NPY_DOUBLE)){
       PyErr_SetString(PyExc_TypeError, "One of the particle data arrays does not have 64-bit float type\n");
       return NULL;
    }
    if(check_type(cofm,NPY_DOUBLE)){
      PyErr_SetString(PyExc_TypeError, "Sightline positions must have 64-bit float type\n");
      return NULL;
    }
    if(check_type(axis, NPY_INT32)){
      PyErr_SetString(PyExc_TypeError, "Axis must be a 32-bit integer\n");
      return NULL;
    }

    /*Check the shapes before reading any dimension past the first: the
     * interpolation indexes these arrays directly, so one that is too short
     * is an out of bounds read rather than an exception. Note PyArray_DIM
     * itself reads past the shape for an array of too small a rank.*/
    if(PyArray_NDIM(pos) != 2 || PyArray_DIM(pos,1) != 3)
    {
      PyErr_SetString(PyExc_ValueError, "pos must have dimensions (npart,3)\n");
      return NULL;
    }
    if(PyArray_NDIM(cofm) != 2 || PyArray_DIM(cofm,1) != 3)
    {
      PyErr_SetString(PyExc_ValueError, "cofm must have dimensions (np.size(axis),3) \n");
      return NULL;
    }
    if(PyArray_NDIM(dens) != 1 || PyArray_NDIM(h) != 1 || PyArray_NDIM(axis) != 1)
    {
      PyErr_SetString(PyExc_ValueError, "dens, h and axis must be one-dimensional\n");
      return NULL;
    }

    NumLos = PyArray_DIM(cofm,0);
    Npart = PyArray_DIM(pos,0);
    //Malloc stuff
    size[0] = NumLos;
    size[1] = nbins;
    size[2] = ParticleInterp::NWEIGHTED;

    if(compute_tau < 0 || compute_tau > 2)
    {
      PyErr_SetString(PyExc_ValueError, "compute_tau must be 0 (column density), 1 (tau) or 2 (weighted column densities)\n");
      return NULL;
    }

     if(Npart != PyArray_DIM(dens,0) || Npart  != PyArray_DIM(h,0))
    {
      PyErr_SetString(PyExc_ValueError, " Dens, pos and h must have the same length\n");
      return NULL;
    }

    if(NumLos != PyArray_DIM(axis,0))
    {
      PyErr_SetString(PyExc_ValueError, "cofm must have dimensions (np.size(axis),3) \n");
      return NULL;
    }

    /*Vel and temp are indexed with the same particle indices as pos, but only
     * when we are computing tau or weighting by them: the caller is free to pass a dummy for them
     * when all we want is the column density.*/
    if(compute_tau)
    {
        if(PyArray_NDIM(vel) != 2 || PyArray_DIM(vel,0) != Npart || PyArray_DIM(vel,1) != 3)
        {
          PyErr_SetString(PyExc_ValueError, "vel must have dimensions (npart,3) to compute tau or weighted column densities\n");
          return NULL;
        }
        if(PyArray_NDIM(temp) != 1 || PyArray_DIM(temp,0) != Npart)
        {
          PyErr_SetString(PyExc_ValueError, "temp must be the same length as pos to compute tau or weighted column densities\n");
          return NULL;
        }
    }

    //Initialise P from the data in the input numpy arrays.
    //Note: better be sure they are float64 in the calling function.
    //These hold the references taken by PyArray_GETCONTIGUOUS until they go
    //out of scope, so returning early does not leak them.
    ContiguousArray pos_c(pos), dens_c(dens), h_c(h), cofm_c(cofm), axis_c(axis);
    if( !pos_c.valid() || !dens_c.valid() || !h_c.valid() || !cofm_c.valid() || !axis_c.valid() ){
        PyErr_SetString(PyExc_MemoryError, "Getting contiguous copies of input arrays failed\n");
        return NULL;
    }
    double * Pos =(double *) pos_c.data();
    double * Hh= (double *) h_c.data();
    double * Dens =(double *) dens_c.data();

    double * Cofm =(double *) cofm_c.data();
    int32_t * Axis =(int32_t *) axis_c.data();
    //The index table buckets each line by its axis, so an axis outside this
    //range would be an out of bounds access rather than a bad answer.
    for(int i = 0; i < NumLos; i++){
        if(Axis[i] < 1 || Axis[i] > 3){
            PyErr_SetString(PyExc_ValueError, "axis must be 1, 2 or 3\n");
            return NULL;
        }
    }
    LineArray lambda_c(lambda), gamma_c(gamma), fosc_c(fosc);
    if( !lambda_c.valid() || !gamma_c.valid() || !fosc_c.valid() ){
        //The exception was set by numpy
        return NULL;
    }
    const int nlines = lambda_c.size();
    if(nlines < 1 || gamma_c.size() != nlines || fosc_c.size() != nlines){
        PyErr_SetString(PyExc_ValueError, "lambda, gamma and fosc must have the same length, and at least one line\n");
        return NULL;
    }
    ParticleInterp pint(nbins, nlines, lambda_c.data(), gamma_c.data(), fosc_c.data(), amumass, box100, velfac, Cofm, Axis ,NumLos, kernel, tautail);

    PyObject * for_return;
    /* Allocate array space. This is (I hope) contiguous.
     * Note: for an array of shape (a,b), element (i,j) can be accessed as
     * [i*b+j] */
    if (compute_tau){
        ContiguousArray vel_c(vel), temp_c(temp);
        if( !vel_c.valid() || !temp_c.valid() ){
          PyErr_SetString(PyExc_MemoryError, "Getting contiguous copies of Vel and Temp failed\n");
          return NULL;
        }
        double * Vel =(double *) vel_c.data();
        double * Temp =(double *) temp_c.data();

        npy_intp tau_size[3] = {nlines, NumLos, nbins};
        PyArrayObject * tau_out;
        if(compute_tau == 2)
            tau_out = (PyArrayObject *) PyArray_SimpleNew(3, size, NPY_DOUBLE);
        else if(lambda_c.is_array())
            tau_out = (PyArrayObject *) PyArray_SimpleNew(3, tau_size, NPY_DOUBLE);
        else
            tau_out = (PyArrayObject *) PyArray_SimpleNew(2, size, NPY_DOUBLE);
        if ( !tau_out ){
          PyErr_SetString(PyExc_MemoryError, "Could not allocate memory for tau\n");
          return NULL;
        }
        double * tau = (double *) PyArray_DATA(tau_out);
        PyArray_FILLWBYTE(tau_out, 0);
        //Do the work
        try {
            if(compute_tau == 2)
                pint.compute_weighted_colden(tau, Pos, Vel, Dens, Temp, Hh, Npart);
            else
                pint.compute_tau(tau, Pos, Vel, Dens, Temp, Hh, Npart);
        }
        catch(const std::invalid_argument& err) {
            Py_DECREF(tau_out);
            PyErr_SetString(PyExc_ValueError, err.what());
            return NULL;
        }

        //Build a tuple from the interp struct
        for_return = Py_BuildValue("O", tau_out);
        Py_DECREF(tau_out);
    }
    else{
        PyArrayObject * colden_out = (PyArrayObject *) PyArray_SimpleNew(2, size, NPY_DOUBLE);
        if ( !colden_out ){
          PyErr_SetString(PyExc_MemoryError, "Could not allocate memory for colden\n");
          return NULL;
        }
        double * colden = (double *) PyArray_DATA(colden_out);
        //Initialise output arrays to 0.
        PyArray_FILLWBYTE(colden_out, 0);

        //Do the work
        try {
            pint.compute_colden(colden, Pos, Dens, Hh, Npart);
        }
        catch(const std::invalid_argument& err) {
            Py_DECREF(colden_out);
            PyErr_SetString(PyExc_ValueError, err.what());
            return NULL;
        }

        //Build a tuple from the interp struct
        for_return = Py_BuildValue("O", colden_out);
        Py_DECREF(colden_out);
    }

    return for_return;
}

/*Find the particles which are near any of the sightlines, for splitting the work over MPI ranks.
 * With voronoi = 0 these are the particles within a smoothing length of a line, from IndexTable::get_near_particles.
 * With voronoi = 1 they are the particles whose Voronoi cells may own part of a line, from IndexTable::get_near_cells:
 * this raises ValueError if a line has nothing within a smoothing length.
 * Returns a sorted array of the indices of these particles, each once.*/
extern "C" PyObject * Py_Near_Cells(PyObject *self, PyObject *args)
{
    int voronoi;
    double box;
    PyArrayObject *pos, *h, *cofm, *axis;
    if(!PyArg_ParseTuple(args, "diO!O!O!O!", &box, &voronoi, &PyArray_Type, &pos, &PyArray_Type, &h, &PyArray_Type, &axis, &PyArray_Type, &cofm))
    {
      PyErr_SetString(PyExc_AttributeError, "Incorrect arguments: use boxsize, voronoi, pos, h, axis, cofm\n");
      return NULL;
    }
    if(check_type(pos, NPY_DOUBLE) || check_type(h, NPY_DOUBLE) || check_type(cofm, NPY_DOUBLE)){
       PyErr_SetString(PyExc_TypeError, "pos, h and cofm must have 64-bit float type\n");
       return NULL;
    }
    if(check_type(axis, NPY_INT32)){
      PyErr_SetString(PyExc_TypeError, "Axis must be a 32-bit integer\n");
      return NULL;
    }
    if(PyArray_NDIM(pos) != 2 || PyArray_DIM(pos,1) != 3 || PyArray_NDIM(cofm) != 2 || PyArray_DIM(cofm,1) != 3)
    {
      PyErr_SetString(PyExc_ValueError, "pos and cofm must have dimensions (n,3)\n");
      return NULL;
    }
    if(PyArray_NDIM(h) != 1 || PyArray_NDIM(axis) != 1 || PyArray_DIM(h,0) != PyArray_DIM(pos,0) || PyArray_DIM(axis,0) != PyArray_DIM(cofm,0))
    {
      PyErr_SetString(PyExc_ValueError, "h must be as long as pos, and axis as long as cofm\n");
      return NULL;
    }
    const int NumLos = PyArray_DIM(cofm,0);
    const long long Npart = PyArray_DIM(pos,0);
    ContiguousArray pos_c(pos), h_c(h), cofm_c(cofm), axis_c(axis);
    if( !pos_c.valid() || !h_c.valid() || !cofm_c.valid() || !axis_c.valid() ){
        PyErr_SetString(PyExc_MemoryError, "Getting contiguous copies of input arrays failed\n");
        return NULL;
    }
    const int32_t * Axis =(int32_t *) axis_c.data();
    for(int i = 0; i < NumLos; i++){
        if(Axis[i] < 1 || Axis[i] > 3){
            PyErr_SetString(PyExc_ValueError, "axis must be 1, 2 or 3\n");
            return NULL;
        }
    }
    std::vector<long long> found;
    try {
        IndexTable table((double *) cofm_c.data(), Axis, NumLos, box);
        const double * Pos = (double *) pos_c.data();
        const double * Hh = (double *) h_c.data();
        NearParticles nearby = voronoi ? table.get_near_cells(Pos, Hh, Npart) : table.get_near_particles(Pos, Hh, Npart);
        found.swap(nearby.part);
    }
    catch(const std::invalid_argument& err) {
        PyErr_SetString(PyExc_ValueError, err.what());
        return NULL;
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    npy_intp size = found.size();
    PyArrayObject * out = (PyArrayObject *) PyArray_SimpleNew(1, &size, NPY_INT64);
    if ( !out ){
      PyErr_SetString(PyExc_MemoryError, "Could not allocate memory for the particle indices\n");
      return NULL;
    }
    std::copy(found.begin(), found.end(), (int64_t *) PyArray_DATA(out));
    return (PyObject *) out;
}

static PyMethodDef spectrae[] = {
  {"_Particle_Interpolate", Py_Particle_Interpolation, METH_VARARGS,
   "Find absorption (compute_tau = 1), column density (0), or column density multiplied by "
   "(1, vx, vy, vz, temp) (2) by interpolating particles. "
   "For absorption, lambda, gamma and fosc may be arrays, for several lines of the same species: "
   "the result then has shape (nlines, nlos, nbins). "
   "    Arguments: compute_tau nbins, boxsize, velfac, atime, lambda, gamma, fosc, species mass (amu), pos, vel, dens, temp, h, axis, cofm"
   "    "},
  {"_Near_Cells", Py_Near_Cells, METH_VARARGS,
   "Find the sorted indices of the particles near any sightline: within a smoothing length, "
   "or with voronoi set those whose Voronoi cells may own part of a line. "
   "    Arguments: boxsize, voronoi, pos, h, axis, cofm"
   "    "},
  {NULL, NULL, 0, NULL},
};

static struct PyModuleDef moduledef = {
  PyModuleDef_HEAD_INIT,
  "_spectra_priv", /* m_name */
  "C functions for accelerating spectral work",      /* m_doc */
  -1,                  /* m_size */
  spectrae,            /* m_methods */
  NULL,                /* m_reload */
  NULL,                /* m_traverse */
  NULL,                /* m_clear */
  NULL,                /* m_free */
};

PyMODINIT_FUNC
PyInit__spectra_priv(void)
{
    PyObject *m;

    m = PyModule_Create(&moduledef);
    import_array();
    if (m == NULL)
        return NULL;
    return m;
}
