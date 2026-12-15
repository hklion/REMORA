#ifndef REMORA_KPP_H_
#define REMORA_KPP_H_

#include "REMORA_Constants.H"

#include <AMReX_Algorithm.H>
#include <AMReX_Array4.H>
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

/**
 * Friction velocity [m/s] at a rho point from a kinematic stress at the u and v points around
 * it, zero on land. ROMS writes this inline in lmd_skpp.F and lmd_bkpp.F.
 *
 * @param[in   ] i, j   rho point
 * @param[in   ] ustr   kinematic stress in x at u points [m2/s2]
 * @param[in   ] vstr   kinematic stress in y at v points [m2/s2]
 * @param[in   ] mskr   land/sea mask at rho points
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
kpp_friction_velocity (int i, int j, amrex::Array4<amrex::Real const> const& ustr,
                       amrex::Array4<amrex::Real const> const& vstr,
                       amrex::Array4<amrex::Real const> const& mskr)
{
    using amrex::Real;
    const Real su = Real(0.5) * (ustr(i,j,0) + ustr(i+1,j,0));
    const Real sv = Real(0.5) * (vstr(i,j,0) + vstr(i,j+1,0));
    return std::sqrt(std::sqrt(su * su + sv * sv)) * mskr(i,j,0);
}

/**
 * Vertical derivatives, at the w-levels of a column, of the potential density (dR) and of the
 * velocity components averaged to the rho point (dU, dV), with zero derivatives at the bottom
 * (w-level 0) and the surface (N+1). With splines they come from conservative parabolic
 * splines, using FC as scratch, otherwise from centred differences. Corresponds to the
 * derivatives that lmd_skpp.F and lmd_bkpp.F both compute (RI_SPLINES or not).
 *
 * @param[in   ] i, j     column
 * @param[in   ] N        index of the top cell
 * @param[in   ] splines  use parabolic splines
 * @param[inout] FC       scratch for the splines, at w-levels
 * @param[  out] dR       derivative of the potential density, at w-levels [kg/m4]
 * @param[  out] dU       derivative of the x velocity, at w-levels [1/s]
 * @param[  out] dV       derivative of the y velocity, at w-levels [1/s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
kpp_column_derivatives (int i, int j, int N, bool splines,
                        amrex::Array4<amrex::Real const> const& pden,
                        amrex::Array4<amrex::Real const> const& u,
                        amrex::Array4<amrex::Real const> const& v,
                        amrex::Array4<amrex::Real const> const& Hz,
                        amrex::Array4<amrex::Real const> const& z_r,
                        amrex::Array4<amrex::Real> const& FC,
                        amrex::Array4<amrex::Real> const& dR,
                        amrex::Array4<amrex::Real> const& dU,
                        amrex::Array4<amrex::Real> const& dV)
{
    using amrex::Real;
    if (splines) {
        FC(i,j,0) = Real(0.0);
        dR(i,j,0) = Real(0.0);
        dU(i,j,0) = Real(0.0);
        dV(i,j,0) = Real(0.0);
        for (int k = 1; k <= N; ++k) {
            const Real cff = Real(1.0) / (Real(2.0) * Hz(i,j,k)
                                          + Hz(i,j,k-1) * (Real(2.0) - FC(i,j,k-1)));
            FC(i,j,k) = cff * Hz(i,j,k);
            dR(i,j,k) = cff * (Real(6.0) * (pden(i,j,k) - pden(i,j,k-1))
                               - Hz(i,j,k-1) * dR(i,j,k-1));
            dU(i,j,k) = cff * (Real(3.0) * (u(i  ,j,k) - u(i  ,j,k-1)
                                          + u(i+1,j,k) - u(i+1,j,k-1))
                               - Hz(i,j,k-1) * dU(i,j,k-1));
            dV(i,j,k) = cff * (Real(3.0) * (v(i,j  ,k) - v(i,j  ,k-1)
                                          + v(i,j+1,k) - v(i,j+1,k-1))
                               - Hz(i,j,k-1) * dV(i,j,k-1));
        }
        dR(i,j,N+1) = Real(0.0);
        dU(i,j,N+1) = Real(0.0);
        dV(i,j,N+1) = Real(0.0);
        for (int k = N; k >= 1; --k) {
            dR(i,j,k) -= FC(i,j,k) * dR(i,j,k+1);
            dU(i,j,k) -= FC(i,j,k) * dU(i,j,k+1);
            dV(i,j,k) -= FC(i,j,k) * dV(i,j,k+1);
        }
    } else {
        for (int k = 1; k <= N; ++k) {
            Real cff = Real(1.0) / (z_r(i,j,k) - z_r(i,j,k-1));
            dR(i,j,k) = cff * (pden(i,j,k) - pden(i,j,k-1));
            cff *= Real(0.5);
            dU(i,j,k) = cff * (u(i,j,k) - u(i,j,k-1) + u(i+1,j,k) - u(i+1,j,k-1));
            dV(i,j,k) = cff * (v(i,j,k) - v(i,j,k-1) + v(i,j+1,k) - v(i,j+1,k-1));
        }
        dR(i,j,0) = Real(0.0);
        dU(i,j,0) = Real(0.0);
        dV(i,j,0) = Real(0.0);
        dR(i,j,N+1) = Real(0.0);
        dU(i,j,N+1) = Real(0.0);
        dV(i,j,N+1) = Real(0.0);
    }
}

/**
 * Index ksbl of the w-level at the base of the KPP surface boundary layer: the base lies in the
 * cell below it, the levels above it are in the layer, and it keeps its interior coefficients.
 * It is 0 when the layer reaches the lowest interior w-level, so that every interior level is in
 * the layer. Corresponds to ksbl in lmd_skpp.F.
 *
 * @param[in   ] i, j  column
 * @param[in   ] N     index of the top cell
 * @param[in   ] hsbl  z coordinate of the base of the layer [m]
 * @param[in   ] z_w   z coordinates of the w-levels [m]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int
kpp_surface_layer_index (int i, int j, int N, amrex::Real hsbl,
                         amrex::Array4<amrex::Real const> const& z_w)
{
    if (hsbl <= z_w(i,j,1)) {
        return 0;
    }
    int k = N+1;
    while (z_w(i,j,k-1) >= hsbl) {
        --k;
    }
    return k;
}

/**
 * Derivative dG/dsigma at the edge of a KPP boundary layer (sigma = 1) of the shape function G,
 * for a K-profile that matches the slope of the coefficient there. sigma is the distance from
 * the boundary as a fraction of the layer thickness h, and G(1) = K/(h w). Differentiating gives
 * (dK/dd)/w, where d is the distance from the boundary, plus 5*B*K/ustar^4 under stable forcing,
 * where w falls with distance. As in ROMS, the result is limited to be nonpositive.
 * Corresponds to dGm1dS, dGt1dS and dGs1dS in lmd_skpp.F and lmd_bkpp.F, except that ROMS
 * multiplies the stable term by kappa, and lmd_skpp.F subtracts it; CVMix (cvmix_kpp.F90) adds
 * it without kappa.
 *
 * @param[in   ] K      coefficient at the edge of the layer [m2/s]
 * @param[in   ] dKdd   derivative of the coefficient with distance from the boundary [m/s]
 * @param[in   ] w      velocity scale at the edge of the layer [m/s]
 * @param[in   ] bflux  buoyancy flux at the edge of the layer [m2/s3], positive when stable
 * @param[in   ] ustar  friction velocity [m/s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
kpp_shape_slope (amrex::Real K, amrex::Real dKdd, amrex::Real w, amrex::Real bflux,
                 amrex::Real ustar)
{
    using amrex::Real;
    constexpr Real eps = Real(1.0e-10);
    const Real ustar2 = ustar * ustar;
    const Real f1 = Real(5.0) * amrex::max(Real(0.0), bflux) / (ustar2 * ustar2 + eps);
    return amrex::min(Real(0.0), dKdd / (w + eps) + K * f1);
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
