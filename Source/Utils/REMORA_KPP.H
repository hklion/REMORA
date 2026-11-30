#ifndef REMORA_KPP_H_
#define REMORA_KPP_H_

#include "REMORA_Constants.H"

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

/**
 * Parameters and pointwise formulas of the Large, McWilliams and Doney (1994) K-profile
 * parameterization (KPP) of vertical mixing, as ROMS implements it in lmd_vmix.F, lmd_skpp.F,
 * lmd_bkpp.F and lmd_swfrac.F. The parameters are those this code reads, with the values and names
 * of ROMS mod_scalars.F, where they are fixed rather than read from the input file. lmd_nuwm and
 * lmd_nuws are left out because ROMS has their use commented out (lmd_vmix.F:347-348); the
 * derived lmd_Cg and Vtc are formed where they are used.
 */
namespace kpp {

// Interior mixing: shear instability, convection and double diffusion (lmd_vmix.F)
constexpr amrex::Real lmd_Ri0    = amrex::Real(0.7);     // critical gradient Richardson number
constexpr amrex::Real lmd_nu0m   = amrex::Real(10.0e-4); // shear viscosity at Ri <= 0 [m2/s]
constexpr amrex::Real lmd_nu0s   = amrex::Real(10.0e-4); // shear diffusivity at Ri <= 0 [m2/s]
constexpr amrex::Real lmd_nu0c   = amrex::Real(0.01);    // convective mixing [m2/s]
constexpr amrex::Real lmd_bvfcon = amrex::Real(-2.0e-5); // N^2 below which convection is full [1/s2]
constexpr amrex::Real lmd_Rrho0  = amrex::Real(1.9);     // density ratio limit for salt fingering
constexpr amrex::Real lmd_nuf    = amrex::Real(10.0e-4); // salt fingering scale diffusivity [m2/s]
constexpr amrex::Real lmd_fdd    = amrex::Real(0.7);     // temperature/salt fingering diffusivity ratio
constexpr amrex::Real lmd_tdd1   = amrex::Real(0.909);   // diffusive convection, temperature
constexpr amrex::Real lmd_tdd2   = amrex::Real(4.6);
constexpr amrex::Real lmd_tdd3   = amrex::Real(0.54);
constexpr amrex::Real lmd_sdd1   = amrex::Real(0.15);    // diffusive convection, salinity
constexpr amrex::Real lmd_sdd2   = amrex::Real(1.85);
constexpr amrex::Real lmd_sdd3   = amrex::Real(0.85);
constexpr amrex::Real lmd_nu     = amrex::Real(1.5e-6);  // molecular viscosity [m2/s]

// Boundary layers (lmd_skpp.F, lmd_bkpp.F)
constexpr amrex::Real lmd_Cstar   = amrex::Real(10.0);   // nonlocal transport coefficient
constexpr amrex::Real lmd_Cv      = amrex::Real(1.25);   // interior to entrainment-depth N ratio
constexpr amrex::Real lmd_Ric     = amrex::Real(0.3);    // critical bulk Richardson number
constexpr amrex::Real lmd_betaT   = amrex::Real(-0.2);   // entrainment to surface buoyancy flux ratio
constexpr amrex::Real lmd_cekman  = amrex::Real(0.7);    // Ekman depth coefficient
constexpr amrex::Real lmd_cmonob  = amrex::Real(1.0);    // Monin-Obukhov depth coefficient
constexpr amrex::Real lmd_epsilon = amrex::Real(0.1);    // surface layer extent, fraction of the layer
// Flux profiles in their 1/3 power law regimes, for momentum (m) and tracers (s), and the
// stability parameter zeta at which those regimes begin
constexpr amrex::Real lmd_am      = amrex::Real(1.257);
constexpr amrex::Real lmd_cm      = amrex::Real(8.36);
constexpr amrex::Real lmd_as      = amrex::Real(-28.86);
constexpr amrex::Real lmd_cs      = amrex::Real(98.96);
constexpr amrex::Real lmd_zetam   = amrex::Real(-0.2);
constexpr amrex::Real lmd_zetas   = amrex::Real(-1.0);

} // namespace kpp

/**
 * Fraction of the surface shortwave flux that reaches depth below the surface, for a Jerlov
 * water type with fraction r1 absorbed over e-folding depth mu1 and the rest over mu2.
 * Corresponds to lmd_swfrac.F.
 *
 * @param[in] depth  distance below the free surface [m], zero or positive
 * @param[in] r1     fraction of the light in the first band
 * @param[in] mu1    e-folding depth of the first band [m]
 * @param[in] mu2    e-folding depth of the second band [m]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
jerlov_shortwave_fraction (amrex::Real depth, amrex::Real r1, amrex::Real mu1, amrex::Real mu2)
{
    return r1 * std::exp(-depth / mu1) + (amrex::Real(1.0) - r1) * std::exp(-depth / mu2);
}

/** Turbulent velocity scales of the KPP boundary layer for momentum (wm) and tracers (ws) [m/s] */
struct KPPVelocityScales {
    amrex::Real wm;
    amrex::Real ws;
};

/**
 * Turbulent velocity scales wm and ws of Large et al. (1994), Eqs. (B1)-(B2), at
 * sigma times the boundary layer depth. ROMS writes this inline in lmd_skpp.F and lmd_bkpp.F.
 * It is stable for a nonnegative buoyancy flux, and uses the 1/3 power law below
 * zeta = lmd_zetam (momentum) or lmd_zetas (tracers).
 *
 * @param[in] sigma  distance from the boundary [m]: sigma*hbl in Large et al. (1994)
 * @param[in] bflux  buoyancy flux driving the layer [m2/s3], negative when destabilizing
 * @param[in] ustar  friction velocity [m/s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
KPPVelocityScales
kpp_velocity_scales (amrex::Real sigma, amrex::Real bflux, amrex::Real ustar)
{
    using amrex::Real;
    using namespace kpp;
    // The offset keeps zetapar finite at zero stress, where the scales are zero under stable
    // forcing and take their free-convection 1/3 law values under unstable forcing
    const Real ustar3 = ustar * ustar * ustar;
    const Real zetahat = vonKar * sigma * bflux;
    const Real zetapar = zetahat / (ustar3 + Real(1.0e-20));
    KPPVelocityScales w;
    if (zetahat >= Real(0.0)) {
        w.wm = vonKar * ustar / (Real(1.0) + Real(5.0) * zetapar);
        w.ws = w.wm;
    } else {
        w.wm = (zetapar > lmd_zetam)
            ? vonKar * ustar * std::pow(Real(1.0) - Real(16.0) * zetapar, Real(0.25))
            : vonKar * std::pow(lmd_am * ustar3 - lmd_cm * zetahat, third);
        w.ws = (zetapar > lmd_zetas)
            ? vonKar * ustar * std::sqrt(Real(1.0) - Real(16.0) * zetapar)
            : vonKar * std::pow(lmd_as * ustar3 - lmd_cs * zetahat, third);
    }
    return w;
}

#endif
