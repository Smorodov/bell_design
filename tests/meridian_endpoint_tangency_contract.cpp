#include "core/bell_generator.h"
#include "models/bell_model_profile.hpp"

#include <cmath>
#include <iostream>

int main() {
    BellMaterial material;
    auto provider = BellOptimizer::Models::make_seed_provider("orthodox");
    const auto seeds = provider->make_seeds(material, 5);
    if (seeds.size() != 3) return 1;

    for (std::size_t i = 0; i < seeds.size(); ++i) {
        const auto& g = seeds[i];
        if (g.r_knots.size() != 9) return 2;
        const double cap_ratio = 0.25 * g.H / g.R_mouth;
        if (std::abs(g.r_knots[2] - cap_ratio) > 0.025) {
            std::cerr << "Orthodox crown does not match the spherical-cap prior\n";
            return 3;
        }
        const double upper_slope_ratio = (g.r_knots[1] - g.r_knots[0]) /
                                         (g.r_knots[2] - g.r_knots[1]);
        const double lower_slope_ratio = (g.r_knots.back() - g.r_knots[g.r_knots.size()-2]) /
                                         (g.r_knots[g.r_knots.size()-2] - g.r_knots[g.r_knots.size()-3]);
        if (upper_slope_ratio < 1.15 || lower_slope_ratio < 1.15) return 4;

        BellMeshConfig config;
        config.nNodes = 32;
        BellGenerator generator(material, config);
        generator.setGeometry(g);
        std::string error;
        if (!generator.buildProfilesOnly(&error)) {
            std::cerr << "Orthodox seed " << i << " failed: " << error << "\n";
            return 5;
        }
        const double to_degrees = 180.0 / 3.14159265358979323846;
        const double top_angle = std::atan(1.0 / generator.derivative(0.0)) * to_degrees;
        const double mouth_angle = std::atan(1.0 / generator.derivative(g.H)) * to_degrees;
        if (top_angle > 0.02 || mouth_angle > 0.02) {
            std::cerr << "Endpoint tangent is not horizontal enough: "
                      << top_angle << ", " << mouth_angle << " degrees\n";
            return 6;
        }
    }
    std::cout << "PASS: Orthodox crown prior, lower flare, and horizontal endpoint tangencies.\n";
    return 0;
}
