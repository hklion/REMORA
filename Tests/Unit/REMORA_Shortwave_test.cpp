/**
 * Checks the Jerlov shortwave absorption profile in REMORA_Shortwave.H: the coefficients of every
 * water type against the table in ROMS mod_scalars.F (lmd_r1, lmd_mu1, lmd_mu2), and the fraction
 * of the surface flux reaching a depth against the closed form of the two-band profile.
 */
#include "REMORA_Shortwave.H"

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

    // ROMS mod_scalars.F, in the order of its Jerlov type index 1 to 9
    const JerlovType types[9] = {JerlovType::I, JerlovType::IA, JerlovType::IB, JerlovType::II,
                                 JerlovType::III, JerlovType::C1, JerlovType::C3, JerlovType::C5,
                                 JerlovType::C7};
    const char* names[9] = {"I", "IA", "IB", "II", "III", "1C", "3C", "5C", "7C"};
    const double r1[9]  = {0.58, 0.62, 0.67, 0.77, 0.78, 0.57, 0.57, 0.57, 0.55};
    const double mu1[9] = {0.35, 0.6, 1.0, 1.5, 1.4, 0.42, 0.37, 0.33, 0.00468592};
    const double mu2[9] = {23.0, 20.0, 17.0, 14.0, 7.9, 5.13, 3.54, 2.34, 1.51};

    char what[64];
    for (int n = 0; n < 9; ++n) {
        const JerlovCoefficients c = jerlov_coefficients(types[n]);
        std::snprintf(what, sizeof(what), "type %s r1", names[n]);
        check(what, c.r1, r1[n], eps);
        std::snprintf(what, sizeof(what), "type %s mu1", names[n]);
        check(what, c.mu1, mu1[n], eps);
        std::snprintf(what, sizeof(what), "type %s mu2", names[n]);
        check(what, c.mu2, mu2[n], eps);

        // All the light reaches the surface, and the two bands at 10 m
        std::snprintf(what, sizeof(what), "type %s fraction at the surface", names[n]);
        check(what, jerlov_shortwave_fraction(Real(0.0), c), 1.0, 4 * eps);
        std::snprintf(what, sizeof(what), "type %s fraction at 10 m", names[n]);
        check(what, jerlov_shortwave_fraction(Real(10.0), c),
              r1[n] * std::exp(-10.0 / mu1[n]) + (1.0 - r1[n]) * std::exp(-10.0 / mu2[n]),
              64 * eps);
    }

    if (failures == 0) {
        std::printf("Shortwave profile: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
