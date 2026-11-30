/**
 * Checks the pointwise KPP formulas in REMORA_KPP.H against closed forms. The shortwave fraction
 * is the two-band Jerlov profile. The velocity scales of Large et al. (1994), Eqs. (B1)-(B2), are
 * checked at stability parameters zeta = sigma*kappa*B/ustar^3 picked so each regime gives a
 * simple value, in the free-convection limit of zero stress, and for continuity across the
 * regime boundaries, which Large et al. chose their constants to give.
 */
#include "REMORA_KPP.H"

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

    // Jerlov type I (r1 = 0.58, mu1 = 0.35 m, mu2 = 23 m)
    check("shortwave fraction at the surface",
          jerlov_shortwave_fraction(Real(0.0), Real(0.58), Real(0.35), Real(23.0)), 1.0, 4 * eps);
    check("shortwave fraction at 10 m",
          jerlov_shortwave_fraction(Real(10.0), Real(0.58), Real(0.35), Real(23.0)),
          0.58 * std::exp(-10.0 / 0.35) + 0.42 * std::exp(-10.0 / 23.0), 16 * eps);

    const double kappa = 0.41;
    const double am = 1.257, cm = 8.36, as = -28.86, cs = 98.96;
    const double ustar = 0.01;
    const double ustar3 = ustar * ustar * ustar;
    const double sigma = 5.0;

    // The buoyancy flux that gives stability parameter zeta at this sigma and ustar
    auto scales_at_zeta = [&] (double zeta) {
        return kpp_velocity_scales(Real(sigma), Real(zeta * ustar3 / (kappa * sigma)), Real(ustar));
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
        // Free convection: no stress, so the scales are kappa*(-c*kappa*sigma*B)^(1/3)
        const double bflux = -1.0e-7;
        const auto w = kpp_velocity_scales(Real(sigma), Real(bflux), Real(0.0));
        check("free convection wm", w.wm, kappa * std::cbrt(-cm * kappa * sigma * bflux), tol);
        check("free convection ws", w.ws, kappa * std::cbrt(-cs * kappa * sigma * bflux), tol);
    }
    {
        // No stress and stable forcing: no turbulence
        const auto w = kpp_velocity_scales(Real(sigma), Real(1.0e-7), Real(0.0));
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

    if (failures == 0) {
        std::printf("KPP formulas: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
