#ifndef REMORA_NONPERIODIC_GEOMETRY_H_
#define REMORA_NONPERIODIC_GEOMETRY_H_

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

/**
 * A copy of geom with no periodic direction, for interpolating coordinates from a coarser
 * level. Coordinates do not wrap, so a periodic copy of the coarse data is wrong for them: a
 * coarse ghost cell that also lies beyond a wall would get a second source, its periodic image,
 * with the winner undefined. A coarse level's coordinate ghost cells across a periodic edge hold
 * their periodic image, a domain width away, so an interpolater must not read them there. Ghost
 * cells inside the domain hold neighbouring valid values (see fill_coordinate_ghost_cells).
 *
 * @param[in   ] geom   the coarse Geometry
 */
inline amrex::Geometry
nonperiodic_geometry (const amrex::Geometry& geom)
{
    return amrex::Geometry(geom.Domain(), geom.ProbDomain(), geom.Coord(),
                           amrex::Array<int,AMREX_SPACEDIM>{AMREX_D_DECL(0,0,0)});
}

/**
 * Fill the ghost cells of a coordinate array: across a periodic edge with the periodic image, and
 * inside the domain from valid cells alone. Along a direction in which the array is nodal, nodes
 * 0 and n of a periodic domain are both valid and a domain width apart. A ghost node on that edge
 * that a neighbouring box holds as a valid node would otherwise also take the periodic image of
 * node n, and that copy may be the one that lands. The second, non-periodic fill gives each ghost
 * cell inside the domain a single source; it leaves ghost cells beyond the domain as they are.
 *
 * @param[inout] mf     coordinate array
 * @param[in   ] geom   its level's Geometry
 */
inline void
fill_coordinate_ghost_cells (amrex::MultiFab& mf, const amrex::Geometry& geom)
{
    mf.FillBoundary(geom.periodicity());
    mf.FillBoundary();
}

#endif
