#pragma once

#include <cmath>

// Explicit unit conversions shared by the geometry, FEM, acoustics and export
// layers. Geometry input/profile coordinates are millimetres; SI physics uses
// metres. Keep these helpers constexpr and deliberately narrow: they do not
// perform validation or infer a quantity's dimension.
namespace BellOptimizer::Units {

inline constexpr double millimetres_per_metre = 1000.0;
inline constexpr double metres_per_millimetre = 1.0 / millimetres_per_metre;
inline constexpr double pascals_per_megapascal = 1.0e6;
inline constexpr double kilograms_per_tonne = 1000.0;
inline constexpr double cubic_millimetres_per_cubic_metre = 1.0e9;
inline constexpr double kilograms_per_cubic_metre_per_tonne_per_cubic_millimetre =
    kilograms_per_tonne * cubic_millimetres_per_cubic_metre;

constexpr double millimetres_to_metres(double value_mm) noexcept {
    return value_mm * metres_per_millimetre;
}

constexpr double metres_to_millimetres(double value_m) noexcept {
    return value_m * millimetres_per_metre;
}

// BellMaterial's established input units are MPa and tonne/mm^3.
constexpr double megapascals_to_pascals(double value_mpa) noexcept {
    return value_mpa * pascals_per_megapascal;
}

constexpr double tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre(
    double value_tonne_mm3) noexcept {
    return value_tonne_mm3 * kilograms_per_cubic_metre_per_tonne_per_cubic_millimetre;
}

} // namespace BellOptimizer::Units
