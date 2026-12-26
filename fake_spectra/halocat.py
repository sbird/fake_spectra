# -*- coding: utf-8 -*-
"""Split off module to load halo catalogues and export a list of mass and positions"""

import numpy as np
from . import subfindhdf
from . import unitsystem

def is_masked(halo,sub_mass,sub_cofm, sub_radii, box=None):
    """Find out whether a halo is a mere satellite, and so should be masked: whether it is within the radius of a larger halo.
    Returns False if it is a satellite, and True if it should be kept.
    If box is not None, the positions are periodic with this box size."""
    dist = np.abs(sub_cofm - sub_cofm[halo,:])
    if box is not None:
        dist = np.minimum(dist, box - dist)
    #Note this is the radius of the other halo, not this one.
    near = np.sum(dist**2, axis=1) < sub_radii**2
    return not np.any(sub_mass[near] > sub_mass[halo])

def find_all_halos(num, base, min_mass, units=None):
    """Get a halo catalogue and return its members, filtering out those with masses below min_mass.
    Select halos via their M_200 mass, defined in terms of the critical density.
    Arguments:
        num - snapnumber
        base - simulation directory
        min_mass - minimum mass of halos to use, in internal units (usually 1e10 M_sun/h)
        units - UnitSystem of the simulation. If None, use the default Gadget units.
    Returns:
        ind - list of halo indices used
        sub_mass - halo masses in M_sun /h
        sub_cofm - halo positions, in internal units
        sub_radii - R_Crit200 for halo radii, in internal units"""
    if units is None:
        units = unitsystem.UnitSystem()
    subs=subfindhdf.SubFindHDF5(base, num)
    #Get list of halos resolved, using a mass cut; cuts off at about 2e9 for 512**3 particles.
    ind=np.where(subs.get_grp("Group_M_Crit200") > min_mass)
    #Store the indices of the halos we are using
    #Get particle center of mass, use group catalogue.
    sub_cofm=np.array(subs.get_grp("GroupPos")[ind])
    #halo masses in M_sun/h: use M_200
    sub_mass=np.array(subs.get_grp("Group_M_Crit200")[ind])*(units.UnitMass_in_g/units.SolarMass_in_g)
    #r200 in internal units, usually kpc/h (comoving).
    sub_radii = np.array(subs.get_grp("Group_R_Crit200")[ind])
    del subs

    return (ind, sub_mass,sub_cofm,sub_radii)

def find_wanted_halos(num, base, min_mass, dist=1, units=None, box=None):
    """When handed a halo catalogue, remove from it the halos that are within dist virial radii of other, larger halos.
    Select halos via their M_200 mass, defined in terms of the critical density.
    Arguments:
        num - snapnumber
        base - simulation directory
        min_mass - minimum mass of halos to use, in internal units (usually 1e10 M_sun/h)
        dist - Factor to multiply the virial radius by
        units - UnitSystem of the simulation. If None, use the default Gadget units.
        box - Size of the periodic box, in internal units. If None, the box is not treated as periodic.
    Returns:
        ind - list of halo indices used
        sub_mass - halo masses in M_sun /h
        sub_cofm - halo positions
        sub_radii - dist*R_Crit200 for halo radii"""

    (ind, sub_mass,sub_cofm,sub_radii) = find_all_halos(num, base, min_mass, units=units)
    sub_radii*=dist
    #For each halo
    ind2=np.where([is_masked(ii,sub_mass,sub_cofm,sub_radii,box) for ii in range(0,np.size(sub_mass))])
    ind=(np.ravel(ind)[ind2],)
    sub_mass=sub_mass[ind2]
    sub_cofm=sub_cofm[ind2]
    sub_radii=sub_radii[ind2]
    return (ind, sub_mass,sub_cofm,sub_radii)

