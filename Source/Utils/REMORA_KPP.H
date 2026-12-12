#ifndef REMORA_KPP_H_
#define REMORA_KPP_H_

#include "REMORA_Constants.H"

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

/**
 * Parameters and pointwise formulas of the Large, McWilliams and Doney (1994) K-profile
 * parameterization (KPP) of vertical mixing, as ROMS implements it in lmd_vmix.F, lmd_skpp.F
 * and lmd_bkpp.F. The parameters are those this code reads, with the values and names
 * of ROMS mod_scalars.F, where they are fixed rather than read from the input file.
 */
namespace kpp {

// Flux profiles in their 1/3 power law regimes, for momentum (m) and tracers (s), and the
// stability parameter zeta at which those regimes begin (lmd_skpp.F, lmd_bkpp.F)
constexpr amrex::Real lmd_am      = amrex::Real(1.257);
constexpr amrex::Real lmd_cm      = amrex::Real(8.36);
constexpr amrex::Real lmd_as      = amrex::Real(-28.86);
constexpr amrex::Real lmd_cs      = amrex::Real(98.96);
constexpr amrex::Real lmd_zetam   = amrex::Real(-0.2);
constexpr amrex::Real lmd_zetas   = amrex::Real(-1.0);

// Interior mixing (lmd_vmix.F): shear instability below the gradient Richardson number lmd_Ri0,
// up to lmd_nu0m (viscosity) and lmd_nu0s (diffusivity) [m2/s]; convection up to lmd_nu0c
// [m2/s] where the squared buoyancy frequency is below lmd_bvfcon [1/s2]
constexpr amrex::Real lmd_Ri0     = amrex::Real(0.7);
constexpr amrex::Real lmd_nu0m    = amrex::Real(10.0e-4);
constexpr amrex::Real lmd_nu0s    = amrex::Real(10.0e-4);
constexpr amrex::Real lmd_nu0c    = amrex::Real(0.01);
constexpr amrex::Real lmd_bvfcon  = amrex::Real(-2.0e-5);

// Double diffusion (lmd_vmix.F). Salt fingering: density ratio limit lmd_Rrho0, salt
// diffusivity scale lmd_nuf [m2/s], temperature to salt ratio lmd_fdd. Diffusive convection:
// molecular viscosity lmd_nu [m2/s] and the Marmorino and Caldwell (1976) constants.
constexpr amrex::Real lmd_Rrho0   = amrex::Real(1.9);
constexpr amrex::Real lmd_nuf     = amrex::Real(10.0e-4);
constexpr amrex::Real lmd_fdd     = amrex::Real(0.7);
constexpr amrex::Real lmd_nu      = amrex::Real(1.5e-6);
constexpr amrex::Real lmd_tdd1    = amrex::Real(0.909);
constexpr amrex::Real lmd_tdd2    = amrex::Real(4.6);
constexpr amrex::Real lmd_tdd3    = amrex::Real(0.54);
constexpr amrex::Real lmd_sdd1    = amrex::Real(0.15);
constexpr amrex::Real lmd_sdd2    = amrex::Real(1.85);
constexpr amrex::Real lmd_sdd3    = amrex::Real(0.85);
// Surface boundary layer (lmd_skpp.F): critical bulk Richardson number lmd_Ric, ratio lmd_Cv
// of the interior buoyancy frequency to that at the entrainment depth, ratio lmd_betaT of the
// entrainment flux to the surface buoyancy flux, surface layer extent lmd_epsilon as a fraction
// of the boundary layer, Ekman and Monin-Obukhov depth constants lmd_cekman and lmd_cmonob,
// and nonlocal transport constant lmd_Cstar
constexpr amrex::Real lmd_Ric     = amrex::Real(0.3);
constexpr amrex::Real lmd_Cv      = amrex::Real(1.25);
constexpr amrex::Real lmd_betaT   = amrex::Real(-0.2);
constexpr amrex::Real lmd_epsilon = amrex::Real(0.1);
constexpr amrex::Real lmd_cekman  = amrex::Real(0.7);
constexpr amrex::Real lmd_cmonob  = amrex::Real(1.0);
constexpr amrex::Real lmd_Cstar   = amrex::Real(10.0);

} // namespace kpp

/** Turbulent velocity scales of the KPP boundary layer for momentum (wm) and tracers (ws) [m/s] */
struct KPPVelocityScales {
    amrex::Real wm;
    amrex::Real ws;
};

/**
 * Turbulent velocity scales wm and ws of Large et al. (1994), Eqs. (B1)-(B2), at a distance
 * dist from the boundary. ROMS writes this inline in lmd_skpp.F and lmd_bkpp.F.
 * It is stable for a nonnegative buoyancy flux, and uses the 1/3 power law below
 * zeta = lmd_zetam (momentum) or lmd_zetas (tracers).
 *
 * @param[in   ] dist   distance from the boundary [m]: sigma*hbl in Large et al. (1994), where
 *                      sigma is a fraction of the boundary layer depth hbl. ROMS calls this
 *                      distance sigma.
 * @param[in   ] bflux  buoyancy flux driving the layer [m2/s3], negative when destabilizing
 * @param[in   ] ustar  friction velocity [m/s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
KPPVelocityScales
kpp_velocity_scales (amrex::Real dist, amrex::Real bflux, amrex::Real ustar)
{
    using amrex::Real;
    using namespace kpp;
    // The offset keeps zetapar finite at zero stress, where the scales are zero under stable
    // forcing and take their free-convection 1/3 law values under unstable forcing
    const Real ustar3 = ustar * ustar * ustar;
    const Real zetahat = vonKar * dist * bflux;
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

/** Double-diffusive diffusivities of temperature (nu_ddt) and salinity (nu_dds) [m2/s] */
struct KPPDoubleDiffusion {
    amrex::Real nu_ddt;
    amrex::Real nu_dds;
};

/**
 * Double-diffusive diffusivities of Large et al. (1994) from the density ratio
 * Rrho = alpha*dT/(beta*dS) across a w-level, where dT and dS are the upper minus the lower
 * value. Salt fingering is Rrho > 1 with dS > 0, diffusive convection 0 < Rrho < 1 with dS < 0.
 * Corresponds to the LMD_DDMIX part of lmd_vmix.F.
 *
 * @param[in   ] Rrho  density ratio
 * @param[in   ] ddDS  salinity difference across the w-level, upper minus lower
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
KPPDoubleDiffusion
kpp_double_diffusion (amrex::Real Rrho, amrex::Real ddDS)
{
    using amrex::Real;
    using namespace kpp;
    KPPDoubleDiffusion d{Real(0.0), Real(0.0)};
    if (Rrho > Real(1.0) && ddDS > Real(0.0)) {
        const Real Rrho_lim = amrex::min(Rrho, Real(lmd_Rrho0));
        const Real r = (Rrho_lim - Real(1.0)) / (lmd_Rrho0 - Real(1.0));
        const Real f = Real(1.0) - r * r;
        d.nu_dds = lmd_nuf * f * f * f;
        d.nu_ddt = lmd_fdd * d.nu_dds;
    } else if (Real(0.0) < Rrho && Rrho < Real(1.0) && ddDS < Real(0.0)) {
        d.nu_ddt = lmd_nu * lmd_tdd1
                 * std::exp(lmd_tdd2 * std::exp(-lmd_tdd3 * (Real(1.0) / Rrho - Real(1.0))));
        d.nu_dds = (Rrho < Real(0.5)) ? d.nu_ddt * lmd_sdd1 * Rrho
                                      : d.nu_ddt * (lmd_sdd2 * Rrho - lmd_sdd3);
    }
    return d;
}

#endif
