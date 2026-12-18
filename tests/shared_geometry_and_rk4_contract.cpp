#include "core/bell_geometry_json.hpp"
#include "math/rk4.hpp"
#include "math/singular_values_2x2.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

#ifndef BELL_SOURCE_DIR
#error BELL_SOURCE_DIR must be defined
#endif

int main() {
    try {
        const auto geometry = BellOptimizer::loadBellGeometryJson(
            std::string(BELL_SOURCE_DIR) + "/bells/best_geometry.json");
        if (!geometry.isValid() || geometry.r_knots.size() != 5)
            throw std::runtime_error("canonical geometry loader returned unexpected geometry");

        const auto bad_path = std::filesystem::temp_directory_path() /
                              "belloptimizer-invalid-geometry-contract.json";
        {
            std::ofstream out(bad_path);
            out << R"({"geometry":{"H":1000,"R_mouth":400,"r_knots":[0,0.5,1]}})";
        }
        bool rejected = false;
        try { (void)BellOptimizer::loadBellGeometryJson(bad_path.string()); }
        catch (const std::exception&) { rejected = true; }
        std::error_code ignored;
        std::filesystem::remove(bad_path, ignored);
        if (!rejected) throw std::runtime_error("geometry loader accepted missing required fields");

        std::vector<double> state{1.0};
        for (int i = 0; i < 100; ++i)
            BellOptimizer::Math::rk4Step(state, 0.01,
                [](const std::vector<double>& y) { return std::vector<double>{y[0]}; });
        if (std::abs(state[0] - std::exp(1.0)) > 3e-9)
            throw std::runtime_error("shared RK4 integration accuracy regression");

        const double sigma = BellOptimizer::Math::smallestSingularValue2x2(3.0, 0.0, 0.0, 2.0);
        if (std::abs(sigma - 2.0) > 1e-12)
            throw std::runtime_error("shared 2x2 singular-value calculation regression");
        const double near_equal = BellOptimizer::Math::smallestSingularValue2x2(1.0, 1e-12, -1e-12, 1.0);
        if (std::abs(near_equal - 1.0) > 1e-12)
            throw std::runtime_error("shared 2x2 singular-value near-degenerate regression");

        std::cout << "Shared geometry loader and RK4 contract passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
