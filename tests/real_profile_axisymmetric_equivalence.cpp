#include "bell_generator.h"
#include "fem/internal_modal_solver.hpp"
#include "fem/cylindrical_bell_model.hpp"
#include "fem/cylindrical_modal_evaluator.hpp"
#include "excitation/meridional_influence.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace BellOptimizer;

int main(int argc, char** argv) {
    const int nNodes = argc > 1 ? std::stoi(argv[1]) : 15;
    BellGeometry g;
    g.H = 658.3175709034034;
    g.R_mouth = 355.9758748202059;
    g.t_top = 22.85675347179014;
    g.t_bottom = 46.62524667849419;
    g.r_knots = {0.0, 0.130778, 0.216866, 0.45905, 1.0};
    g.ellipticity = 1.0;
    BellMaterial mat;
    BellMeshConfig meshCfg; meshCfg.nNodes = nNodes; meshCfg.thicknessLayers = 1;
    BellGenerator generator(mat, meshCfg); generator.setGeometry(g);
    if (!generator.validateGeometry().passed || !generator.buildMesh()) return 2;
    const auto& mesh = generator.getMeshData();

    Excitation::MeridionalInfluence influenceProvider;
    ModalData axis;
    InternalModalSolver axisSolver(true, 8, true);
    ModalProblem problem{mesh, mat, ".", "real_profile_axisym", &influenceProvider};
    if (!axisSolver.solve(problem, axis) || axis.modes.size() < 8) return 3;

    const auto model = FEM::make_cylindrical_bell_model(g, mat, meshCfg);
    ModalInfluence influence;
    influence.radial.assign(model.mesh_si.nodes.size(), 1.0);
    influence.axial.assign(model.mesh_si.nodes.size(), 0.0);
    FEM::CylindricalModalEvaluationConfig cfg;
    cfg.harmonics = {0}; cfg.angular_samples = 32; cfg.requested_modes = 18;
    cfg.max_iterations = 2000; cfg.tolerance = 1.0e-8; cfg.minimum_frequency_hz = 1.0;
    ModalData vector;
    if (!FEM::evaluate_cylindrical_bell_modes(model, influence, cfg, vector) || vector.modes.size() < 8) return 4;

    std::cout << std::setprecision(10);
    std::cout << "profile= bells/best_geometry.json; nNodes=" << nNodes
              << "; mesh_nodes=" << mesh.nodes.size() << "; elements=" << mesh.elements.size()
              << "; meridional_modes=" << axis.modes.size()
              << "; vector_m0_modes=" << vector.modes.size() << "\n";
    std::cout << "meridional_index,meridional_hz,matched_vector_index,vector_m0_hz,relative_difference_percent\n";
    double maxRel = 0.0;
    for (std::size_t i=0; i<8; ++i) {
        std::size_t best = 0; double bestRel = 1e100;
        for (std::size_t j=0; j<vector.modes.size(); ++j) {
            const double a=axis.modes[i].frequency_hz, b=vector.modes[j].frequency_hz;
            const double rel=std::abs(a-b)/std::max(std::abs(a),std::abs(b));
            if (rel < bestRel) { bestRel=rel; best=j; }
        }
        maxRel=std::max(maxRel,bestRel);
        std::cout << i+1 << ',' << axis.modes[i].frequency_hz << ',' << best+1 << ','
                  << vector.modes[best].frequency_hz << ',' << bestRel*100.0 << '\n';
    }
    std::cout << "max_nearest_frequency_difference_percent=" << maxRel*100.0 << '\n';
    return 0;
}
