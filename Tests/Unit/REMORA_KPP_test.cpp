/**
 * Checks the velocity scales of Large et al. (1994), Eqs. (B1)-(B2), in REMORA_KPP.H against
 * closed forms: at stability parameters zeta = kappa*dist*B/ustar^3 picked so each regime gives a
 * simple value, in the free-convection limit of zero stress, and for continuity across the
 * regime boundaries, which Large et al. chose their constants to give. Also checks the
 * double-diffusive diffusivities in each regime against their closed forms, and that the shape
 * function slope at the edge of a boundary layer makes the K-profile match the value and slope
 * of the coefficient there.
 */
#include "REMORA_KPP.H"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

int main ()
{
    using amrex::Real;
    int failures = 0;
    const double eps = std::numeric_limits<Real>::epsilon();

    auto check = [&] (const char* what, double got, double expected, double rtol) {
        if (!(std::abs(got - expected) <= rtol * std::abs(expected))) {
            std::printf("%s: got %.17g, expected %.17g\n", what, got, expected);
            ++failures;
        }
    };

    const double kappa = 0.41;
    const double am = 1.257, cm = 8.36, as = -28.86, cs = 98.96;
    const double ustar = 0.01;
    const double ustar3 = ustar * ustar * ustar;
    const double dist = 5.0;

    // The buoyancy flux that gives stability parameter zeta at this distance and ustar
    auto scales_at_zeta = [&] (double zeta) {
        return kpp_velocity_scales(Real(dist), Real(zeta * ustar3 / (kappa * dist)), Real(ustar));
    };
    const double ku = kappa * ustar;
    const double tol = 256 * eps;

    {
        const auto w = scales_at_zeta(0.0);
        check("neutral wm", w.wm, ku, tol);
        check("neutral ws", w.ws, ku, tol);
    }
    {
        // Stable: kappa*ustar/(1 + 5 zeta)
        const auto w = scales_at_zeta(0.2);
        check("stable wm", w.wm, ku / 2.0, tol);
        check("stable ws", w.ws, ku / 2.0, tol);
    }
    {
        // Unstable, above both 1/3 law limits: (1 - 16 zeta)^(1/4) and ^(1/2), with 1 - 16 zeta = 2
        const auto w = scales_at_zeta(-1.0 / 16.0);
        check("weakly unstable wm", w.wm, ku * std::pow(2.0, 0.25), tol);
        check("weakly unstable ws", w.ws, ku * std::sqrt(2.0), tol);
    }
    {
        // Momentum in its 1/3 law (zeta < -0.2), tracers not yet (zeta > -1)
        const auto w = scales_at_zeta(-0.5);
        check("unstable wm, 1/3 law", w.wm, ku * std::cbrt(am + 0.5 * cm), tol);
        check("unstable ws", w.ws, ku * 3.0, tol);
    }
    {
        // Both in their 1/3 laws
        const auto w = scales_at_zeta(-2.0);
        check("strongly unstable wm", w.wm, ku * std::cbrt(am + 2.0 * cm), tol);
        check("strongly unstable ws", w.ws, ku * std::cbrt(as + 2.0 * cs), tol);
    }
    {
        // Free convection: no stress, so the scales are kappa*(-c*kappa*dist*B)^(1/3)
        const double bflux = -1.0e-7;
        const auto w = kpp_velocity_scales(Real(dist), Real(bflux), Real(0.0));
        check("free convection wm", w.wm, kappa * std::cbrt(-cm * kappa * dist * bflux), tol);
        check("free convection ws", w.ws, kappa * std::cbrt(-cs * kappa * dist * bflux), tol);
    }
    {
        // No stress and stable forcing: no turbulence
        const auto w = kpp_velocity_scales(Real(dist), Real(1.0e-7), Real(0.0));
        if (!(w.wm == Real(0.0) && w.ws == Real(0.0))) {
            std::printf("stable with no stress: got wm %.17g, ws %.17g, expected 0\n",
                        static_cast<double>(w.wm), static_cast<double>(w.ws));
            ++failures;
        }
    }
    {
        // Large et al. (1994) chose am, cm, as and cs so that each profile is continuous, to
        // their three figures, where it switches to the 1/3 law at zeta = -0.2 and -1
        const double d = 1.0e-6;
        check("wm across zeta = -0.2", scales_at_zeta(-0.2 - d).wm, scales_at_zeta(-0.2 + d).wm,
              1.0e-3);
        check("ws across zeta = -1", scales_at_zeta(-1.0 - d).ws, scales_at_zeta(-1.0 + d).ws,
              1.0e-3);
    }

    {
        // Double diffusion, from the formulas of Large et al. (1994) with the constants of ROMS
        // mod_scalars.F. Salt fingering halfway to the density ratio limit 1.9.
        const double nuf = 1.0e-3, fdd = 0.7;
        const auto d = kpp_double_diffusion(Real(1.45), Real(0.1));
        check("salt fingering nu_dds", d.nu_dds, nuf * 0.75 * 0.75 * 0.75, tol);
        check("salt fingering nu_ddt", d.nu_ddt, fdd * nuf * 0.75 * 0.75 * 0.75, tol);
    }
    {
        // Diffusive convection, on both sides of the density ratio 0.5 where the salinity
        // formula changes
        const double nu = 1.5e-6, tdd1 = 0.909, tdd2 = 4.6, tdd3 = 0.54;
        const double sdd1 = 0.15, sdd2 = 1.85, sdd3 = 0.85;
        for (const double R : {0.25, 0.75}) {
            const auto d = kpp_double_diffusion(Real(R), Real(-0.1));
            const double nu_ddt = nu * tdd1 * std::exp(tdd2 * std::exp(-tdd3 * (1.0 / R - 1.0)));
            const double nu_dds = (R < 0.5) ? nu_ddt * sdd1 * R : nu_ddt * (sdd2 * R - sdd3);
            check("diffusive convection nu_ddt", d.nu_ddt, nu_ddt, tol);
            check("diffusive convection nu_dds", d.nu_dds, nu_dds, tol);
        }
    }
    {
        // No double diffusion beyond the salt fingering limit, or where the signs of the density
        // ratio and the salinity difference fit neither regime
        const double args[4][2] = {{3.0, 0.1}, {2.0, -0.1}, {0.5, 0.1}, {-1.0, -0.1}};
        for (const auto& a : args) {
            const auto d = kpp_double_diffusion(Real(a[0]), Real(a[1]));
            if (!(d.nu_ddt == Real(0.0) && d.nu_dds == Real(0.0))) {
                std::printf("double diffusion at Rrho %g, dS %g: got %.17g, %.17g, expected 0\n",
                            a[0], a[1], static_cast<double>(d.nu_ddt),
                            static_cast<double>(d.nu_dds));
                ++failures;
            }
        }
    }

    {
        // The K-profile of lmd_skpp.F and lmd_bkpp.F at distance d from the boundary, in a layer
        // of thickness h, under stable forcing (w evaluated at d itself):
        // K(d) = d w(d) (1 + s G(s)), s = d/h, G = (s-2) + (3-2s) G1 + (s-1) dG1, G1 = K/(h w(h)).
        // At the edge it must take the value and slope of the coefficient it matches. The stress
        // is strong enough that the 1e-10 added to ustar^4 changes the slope by under 1e-4.
        // The buoyancy fluxes give stability parameters 5*kappa*B*h/ustar^3 of 0, 0.8 and 4.
        const double h = 20.0, K = 2.0e-3, dKdd = -2.0e-4, us = 0.05;
        for (const double B : {0.0, 2.5e-6, 1.25e-5}) {
            const double wh = kpp_velocity_scales(Real(h), Real(B), Real(us)).wm;
            const double G1 = K / (h * wh);
            const double dG1 = kpp_shape_slope(Real(K), Real(dKdd), Real(wh), Real(B), Real(us));
            auto profile = [&] (double d) {
                const double s = d / h;
                const double G = (s - 2.0) + (3.0 - 2.0 * s) * G1 + (s - 1.0) * dG1;
                return d * kpp_velocity_scales(Real(d), Real(B), Real(us)).wm * (1.0 + s * G);
            };
            const double e = 1.0e-2;
            check("K-profile value at the edge", profile(h), K, 1.0e-12);
            check("K-profile slope at the edge", (profile(h + e) - profile(h - e)) / (2.0 * e),
                  dKdd, std::max(1.0e-4, 1.0e4 * eps));
        }
        // Limited to nonpositive values, where the coefficient grows steeply into the interior
        if (!(kpp_shape_slope(Real(K), Real(1.0), Real(1.0e-3), Real(0.0), Real(ustar))
              == Real(0.0))) {
            std::printf("shape function slope not limited to nonpositive values\n");
            ++failures;
        }
    }

    if (failures == 0) {
        std::printf("KPP formulas: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
