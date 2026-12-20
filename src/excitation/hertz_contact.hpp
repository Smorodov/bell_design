#pragma once

#include <cmath>

namespace BellOptimizer::Excitation {

// Effective spherical Hertz coefficient for F = k * delta^(3/2).
// Inputs are Young's moduli in Pa, Poisson ratios (dimensionless), and
// sphere radius in metres. Output k is in N/m^(3/2).
inline bool computeSphericalHertzStiffness(
    double tip_young_modulus_pa, double tip_poisson,
    double bell_young_modulus_pa, double bell_poisson,
    double tip_radius_m, double& stiffness_n_per_m_1_5,
    double* effective_modulus_pa = nullptr) {
    stiffness_n_per_m_1_5 = 0.0;
    if (effective_modulus_pa) *effective_modulus_pa = 0.0;
    const auto valid_poisson = [](double value) {
        return std::isfinite(value) && value > -1.0 && value < 0.5;
    };
    if (!std::isfinite(tip_young_modulus_pa) || tip_young_modulus_pa <= 0.0 ||
        !std::isfinite(bell_young_modulus_pa) || bell_young_modulus_pa <= 0.0 ||
        !valid_poisson(tip_poisson) || !valid_poisson(bell_poisson) ||
        !std::isfinite(tip_radius_m) || tip_radius_m <= 0.0) return false;

    const double compliance =
        (1.0 - tip_poisson * tip_poisson) / tip_young_modulus_pa +
        (1.0 - bell_poisson * bell_poisson) / bell_young_modulus_pa;
    if (!std::isfinite(compliance) || compliance <= 0.0) return false;
    const double effective_modulus = 1.0 / compliance;
    const double value = (4.0 / 3.0) * effective_modulus * std::sqrt(tip_radius_m);
    if (!std::isfinite(value) || value <= 0.0) return false;
    stiffness_n_per_m_1_5 = value;
    if (effective_modulus_pa) *effective_modulus_pa = effective_modulus;
    return true;
}

} // namespace BellOptimizer::Excitation
