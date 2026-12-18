#include "math/units.hpp"

#include <cmath>
#include <iostream>

int main() {
    using BellOptimizer::Units::metres_to_millimetres;
    using BellOptimizer::Units::millimetres_to_metres;
    using BellOptimizer::Units::megapascals_to_pascals;
    using BellOptimizer::Units::tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre;

    const auto close = [](double a, double b) {
        return std::abs(a - b) <= 1.0e-12 * (1.0 + std::abs(b));
    };

    if (!close(millimetres_to_metres(1000.0), 1.0) ||
        !close(millimetres_to_metres(340.4), 0.3404) ||
        !close(metres_to_millimetres(0.3404), 340.4) ||
        !close(metres_to_millimetres(millimetres_to_metres(123.456)), 123.456) ||
        !close(millimetres_to_metres(metres_to_millimetres(0.123456)), 0.123456) ||
        !close(millimetres_to_metres(0.0), 0.0)) {
        std::cerr << "millimetre/metre conversion contract failed\n";
        return 1;
    }

    if (!close(megapascals_to_pascals(11000.0), 1.1e10) ||
        !close(megapascals_to_pascals(1.0), 1.0e6) ||
        !close(tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre(8.6e-9), 8600.0) ||
        !close(tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre(1.0e-9), 1000.0)) {
        std::cerr << "material unit conversion contract failed\n";
        return 1;
    }

    std::cout << "unit conversion contract passed\n";
    return 0;
}
