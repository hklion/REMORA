#ifndef REMORA_SHORTWAVE_H_
#define REMORA_SHORTWAVE_H_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

/** \brief Jerlov (1968) water type, which sets the shortwave absorption profile:
 *  the oceanic types I to III and the coastal types 1C to 7C, as in ROMS */
enum class JerlovType {
    I, IA, IB, II, III, C1, C3, C5, C7
};

/**
 * Two-band shortwave absorption profile of a Jerlov water type: fraction r1 of the light decays
 * over e-folding depth mu1 [m], the rest over mu2 [m].
 */
struct JerlovCoefficients {
    amrex::Real r1;
    amrex::Real mu1;
    amrex::Real mu2;
};

/**
 * Absorption coefficients of a Jerlov water type, from ROMS mod_scalars.F (lmd_r1, lmd_mu1,
 * lmd_mu2). Type 7C has mu1 = 0.00468592 m in ROMS, which looks like a typo; it is kept so
 * results match ROMS.
 *
 * @param[in   ] type  Jerlov water type
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
JerlovCoefficients
jerlov_coefficients (JerlovType type)
{
    using amrex::Real;
    switch (type) {
        case JerlovType::IA:  return {Real(0.62), Real(0.6),        Real(20.0)};
        case JerlovType::IB:  return {Real(0.67), Real(1.0),        Real(17.0)};
        case JerlovType::II:  return {Real(0.77), Real(1.5),        Real(14.0)};
        case JerlovType::III: return {Real(0.78), Real(1.4),        Real(7.9)};
        case JerlovType::C1:  return {Real(0.57), Real(0.42),       Real(5.13)};
        case JerlovType::C3:  return {Real(0.57), Real(0.37),       Real(3.54)};
        case JerlovType::C5:  return {Real(0.57), Real(0.33),       Real(2.34)};
        case JerlovType::C7:  return {Real(0.55), Real(0.00468592), Real(1.51)};
        case JerlovType::I:
        default:              return {Real(0.58), Real(0.35),       Real(23.0)};
    }
}

/**
 * Fraction of the surface shortwave flux that reaches depth below the surface.
 * Corresponds to lmd_swfrac.F.
 *
 * @param[in   ] depth  distance below the free surface [m], zero or positive
 * @param[in   ] c      absorption coefficients of the water type
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
jerlov_shortwave_fraction (amrex::Real depth, const JerlovCoefficients& c)
{
    return c.r1 * std::exp(-depth / c.mu1) + (amrex::Real(1.0) - c.r1) * std::exp(-depth / c.mu2);
}

#endif
