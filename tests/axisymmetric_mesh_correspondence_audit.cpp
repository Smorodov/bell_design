#include "bell_generator.h"
#include "excitation/meridional_influence.hpp"
#include "fem/cylindrical_global_assembly.hpp"
#include "fem/cylindrical_global_modes.hpp"
#include "fem/internal_modal_solver.hpp"
#include "math/units.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace BellOptimizer;
using namespace BellOptimizer::FEM;

static void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

int main() {
    try {
        BellMaterial material;
        BellGeometry geometry;
        geometry.H = 658.3175709034034;
        geometry.R_mouth = 355.9758748202059;
        geometry.t_top = 22.85675347179014;
        geometry.t_bottom = 46.62524667849419;
        geometry.r_knots = {0.0, 0.130778, 0.216866, 0.45905, 1.0};

        std::cout << std::setprecision(12);
        std::cout << "mesh_nodes,mode,legacy_axisymmetric_hz,vector_fourier_m0_hz,relative_error\n";
        double global_max_error = 0.0;
        std::vector<std::vector<double>> spectra;

        for (int node_count : {11, 15, 31, 51}) {
            BellMeshConfig config;
            config.nNodes = node_count;
            BellGenerator generator(material, config);
            generator.setGeometry(geometry);
            require(generator.validateGeometry().passed && generator.buildMesh(),
                    "production mesh generation failed");

            Excitation::MeridionalInfluence influence;
            ModalProblem problem{generator.getMeshData(), material, ".", "axisymmetric_mesh_audit", &influence};
            InternalModalSolver legacy(true, 8, true);
            ModalData legacy_modes;
            require(legacy.solve(problem, legacy_modes) && legacy_modes.modes.size() >= 8,
                    "legacy axisymmetric solver failed");

            BellMeshData si_mesh = generator.getMeshData();
            for (auto& node : si_mesh.nodes) {
                node.r = Units::millimetres_to_metres(node.r);
                node.z = Units::millimetres_to_metres(node.z);
            }
            const double E_pa = Units::megapascals_to_pascals(material.E);
            const double rho_kg_m3 = Units::tonnes_per_cubic_millimetre_to_kilograms_per_cubic_metre(material.rho);
            const auto system = assemble_cylindrical_global_system(
                si_mesh, E_pa, material.nu, rho_kg_m3, {0}, 32);

            // Match the legacy axisymmetric (r,z) subspace: remove decoupled
            // m=0 circumferential torsion and enforce radial regularity at r=0.
            std::vector<int> fixed;
            for (std::size_t i = 0; i < si_mesh.nodes.size(); ++i) {
                fixed.push_back(static_cast<int>(i * 3u + 1u));
                if (std::abs(si_mesh.nodes[i].r) < 1.0e-12)
                    fixed.push_back(static_cast<int>(i * 3u));
            }
            const auto vector_modes = solve_cylindrical_global_modes(
                system, fixed, 9, 2500, 5.0e-5, true);
            require(vector_modes.frequencies_hz.size() >= 8 &&
                    std::isfinite(vector_modes.relative_residual) &&
                    vector_modes.relative_residual < 1.0e-4,
                    "vector m=0 solver failed or residual too large");

            std::vector<double> spectrum;
            for (std::size_t i = 0; i < 8; ++i) {
                const double a = legacy_modes.modes[i].frequency_hz;
                const double b = vector_modes.frequencies_hz[i];
                const double error = std::abs(a - b) / std::max(std::abs(a), 1.0e-12);
                global_max_error = std::max(global_max_error, error);
                spectrum.push_back(a);
                std::cout << node_count << ',' << (i + 1) << ',' << a << ',' << b << ',' << error << '\n';
            }
            spectra.push_back(std::move(spectrum));
        }

        std::cout << "max_same_mesh_solver_relative_error=" << global_max_error << '\n';
        for (std::size_t mesh = 1; mesh < spectra.size(); ++mesh) {
            double max_change = 0.0;
            for (std::size_t mode = 0; mode < 8; ++mode) {
                const double rel = std::abs(spectra[mesh][mode] - spectra[mesh - 1][mode]) /
                    std::max(std::abs(spectra[mesh][mode]), 1.0e-12);
                max_change = std::max(max_change, rel);
            }
            std::cout << "mesh_refinement_max_frequency_change_" << (mesh == 1 ? "11_to_15" : "15_to_31")
                      << '=' << max_change << '\n';
        }
        require(global_max_error < 1.0e-6,
                "legacy and vector-Fourier m=0 formulations do not agree on identical meshes");
        std::cout << "axisymmetric_mesh_correspondence_audit: PASS\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "axisymmetric_mesh_correspondence_audit: FAIL: " << e.what() << '\n';
        return 1;
    }
}
