#include <algorithm>
#include "excitation/clapper_dynamics.hpp"
#include "excitation/hertz_contact.hpp"
#include "core/bell_material.h"

#include <cmath>
#include <iostream>

int main() {
    using namespace BellOptimizer;
    using namespace BellOptimizer::Excitation;
    ClapperScalingParams scaling;
    BellMaterial material = default_material_preset().material;
    ClapperDynamicsConfig one, small;
    ClapperScalingResult summary;
    if (!makeScaledClapperDynamicsConfig(1.0, 0.0, scaling, material, one, nullptr)) return 1;
    if (!makeScaledClapperDynamicsConfig(0.2, 0.0, scaling, material, small, &summary)) return 2;
    auto close = [](double a, double b, double rel=1e-10) {
        return std::abs(a-b) <= rel * std::max({1.0, std::abs(a), std::abs(b)});
    };
    if (!close(small.mass_kg, 0.04) || !close(small.centre_of_mass_length_m, 0.092) ||
        !close(small.tip_length_m, 0.104) || !close(small.tip_radius_m, 0.007) ||
        !close(small.moment_of_inertia_kg_m2, scaling.reference_moment_of_inertia_kg_m2 * std::pow(0.2, 5.0)) ||
        !close(summary.linear_scale, 0.2) ||
        !close(small.initial_angular_velocity_rad_s, 3.2 / std::sqrt(0.2))) {
        std::cerr << "clapper similarity scaling law mismatch\n";
        return 3;
    }
    if (!(small.hertz_stiffness_n_per_m_1_5 > 0.0) ||
        !close(small.hertz_stiffness_n_per_m_1_5 / one.hertz_stiffness_n_per_m_1_5, std::sqrt(0.2)) ||
        !close(small.integration_step_seconds / one.integration_step_seconds, std::sqrt(0.2)) ||
        !close(small.maximum_duration_seconds / one.maximum_duration_seconds, std::sqrt(0.2)) ||
        !close(one.mass_kg, 5.0) || !close(one.tip_radius_m, 0.035)) return 4;

    // Independent Hertz dimensional check: E is converted from MPa to Pa;
    // k=(4/3)*E_eff*sqrt(R), with units N/m^(3/2).
    const double bellE = material.E * 1.0e6;
    const double tipE = scaling.tip_young_modulus_pa;
    const double effectiveE = 1.0 / ((1.0 - scaling.tip_poisson * scaling.tip_poisson) / tipE +
                                     (1.0 - material.nu * material.nu) / bellE);
    const double expectedHertz = (4.0 / 3.0) * effectiveE * std::sqrt(one.tip_radius_m);
    double sharedHertz = 0.0;
    if (!computeSphericalHertzStiffness(tipE, scaling.tip_poisson, bellE,
                                        material.nu, one.tip_radius_m, sharedHertz) ||
        !close(sharedHertz, expectedHertz) ||
        !close(one.hertz_stiffness_n_per_m_1_5, sharedHertz)) {
        std::cerr << "Hertz stiffness dimensional/unit contract mismatch\n";
        return 6;
    }
    double invalidHertz = 123.0;
    if (computeSphericalHertzStiffness(tipE, 0.5, bellE, material.nu,
                                       one.tip_radius_m, invalidHertz) ||
        invalidHertz != 0.0) {
        std::cerr << "invalid Hertz material parameters were accepted\n";
        return 7;
    }
    if (makeScaledClapperDynamicsConfig(0.01, 0.0, scaling, material, small, nullptr)) {
        std::cerr << "unreasonable scale must be rejected\n";
        return 5;
    }
    std::cout << "clapper_scaling_contract: PASS\n";
    return 0;
}
