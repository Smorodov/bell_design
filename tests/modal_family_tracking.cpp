#include "modal_tracking.hpp"

#include <cmath>
#include <iostream>

using namespace BellOptimizer;

static ModalMode makeMode(int number, double frequency,
                          std::initializer_list<double> radial,
                          std::initializer_list<double> axial) {
    ModalMode m;
    m.mode_number = number;
    m.frequency_hz = frequency;
    m.outer_surface_radial.assign(radial.begin(), radial.end());
    m.outer_surface_axial.assign(axial.begin(), axial.end());
    return m;
}

int main() {
    ModalData reference;
    reference.modes.push_back(makeMode(1, 100.0, {1, 0, -1}, {0, 1, 0}));
    reference.modes.push_back(makeMode(2, 150.0, {0, 1, 0}, {1, 0, -1}));
    reference.modes.push_back(makeMode(3, 210.0, {1, -1, 1}, {0, 0, 0}));

    // Deliberately swap the first two frequency ranks. Eigenvector signs are
    // also reversed; identity must follow shape, not sign or frequency order.
    ModalData candidate;
    candidate.modes.push_back(makeMode(2, 145.0, {0, -1, 0}, {-1, 0, 1}));
    candidate.modes.push_back(makeMode(1, 155.0, {-1, 0, 1}, {0, -1, 0}));
    candidate.modes.push_back(makeMode(3, 205.0, {-1, 1, -1}, {0, 0, 0}));

    const auto report = trackModalFamilies(reference, candidate);
    if (!report.used_shape_tracking || report.matched_modes != 3) return 1;
    if (candidate.modes[0].mode_number != 1 ||
        candidate.modes[1].mode_number != 2 ||
        candidate.modes[2].mode_number != 3) return 2;
    if (report.minimum_similarity < 0.999 || report.mean_similarity < 0.999) return 3;
    if (report.ambiguous) return 4;

    // A two-dimensional eigenspace must be invariant to an arbitrary
    // orthogonal rotation of its basis (the common near-degenerate case).
    const std::vector<std::vector<double>> basis{{1,0,0,0}, {0,1,0,0}};
    const double c = std::cos(0.731), sn = std::sin(0.731);
    const std::vector<std::vector<double>> rotated{{c,sn,0,0}, {-sn,c,0,0}};
    const double subspace = boundaryTraceSubspaceSimilarity(basis, rotated);
    if (subspace < 0.999999) return 5;
    const std::vector<std::vector<double>> unrelated{{0,0,1,0}, {0,0,0,1}};
    if (boundaryTraceSubspaceSimilarity(basis, unrelated) > 1e-8) return 6;
    if (boundaryTraceSubspaceSimilarity(basis, {{1,0,0,0},{2,0,0,0}}) >= 0.0) return 7;

    // A near-degenerate pair with rotated individual eigenvectors is not
    // identifiable mode-by-mode. The tracker must report ambiguity and must
    // not commit an arbitrary shape-based permutation over solver frequency rank.
    ModalData close_reference;
    close_reference.modes.push_back(makeMode(11, 100.0, {1, 0}, {0, 1}));
    close_reference.modes.push_back(makeMode(12, 100.5, {0, 1}, {1, 0}));
    const double c45 = std::sqrt(0.5);
    ModalData close_candidate;
    close_candidate.modes.push_back(makeMode(22, 100.2, {c45, c45}, {c45, -c45}));
    close_candidate.modes.push_back(makeMode(21, 100.3, {c45, -c45}, {c45, c45}));
    const int original_first = close_candidate.modes[0].mode_number;
    const int original_second = close_candidate.modes[1].mode_number;
    const auto close_report = trackModalFamilies(close_reference, close_candidate);
    if (!close_report.used_shape_tracking || !close_report.ambiguous) return 8;
    if (close_candidate.modes[0].mode_number != original_first ||
        close_candidate.modes[1].mode_number != original_second) return 9;

    std::cout << "modal_family_tracking: PASS"
              << " min_similarity=" << report.minimum_similarity
              << " mean_similarity=" << report.mean_similarity
              << " subspace_similarity=" << subspace << "\n";
    return 0;
}
