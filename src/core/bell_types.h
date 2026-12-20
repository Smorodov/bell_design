// bell_types.h
#ifndef BELL_TYPES_H
#define BELL_TYPES_H

#include <vector>
#include <string>
#include <cmath>
#include <cstdint>
#include <cstddef>

// ============================================================
// КОНСТАНТЫ (вынесенные магические числа)
// ============================================================
namespace BellConstants {
    const double ERROR_INVALID = 1e9;
    const double ERROR_THRESHOLD_VALID = 1e8;
    
    const double MIN_FREQ_HZ = 1.0;
    const double MIN_SCALE_FACTOR = 0.05;
    const double MAX_SCALE_FACTOR = 20.0;
    
    const double MIN_H = 200.0;
    const double MAX_H = 4000.0;
    const double MIN_RMOUTH_RATIO = 0.4;
    const double MAX_RMOUTH_RATIO = 0.8;
    const double MIN_TTOP_RATIO = 0.005;
    const double MAX_TTOP_RATIO = 0.03;
    const double MIN_TBOTTOM_RATIO = 0.02;
    const double MAX_TBOTTOM_RATIO = 0.09;
    const double MIN_TTOP_ABS = 2.0;
    const double MAX_TTOP_ABS = 60.0;
    const double MIN_TBOTTOM_ABS = 10.0;
    const double MAX_TBOTTOM_ABS = 160.0;

    // Preliminary manufacturability gates. These are deliberately coarse: they
    // reject obviously pathological shapes but do not attempt to simulate
    // mold filling, feeding, solidification or foundry process details.
    const double MAX_CAST_THICKNESS_RATIO = 8.0;
    const double MAX_CAST_THICKNESS_GRADIENT = 0.10;
    const double MAX_AESTHETIC_SLOPE_CHANGE = 0.20;
    
    const double MAX_SLOPE_ANGLE_DEG = 45.0;
    inline double getMaxSlope() {
        const double PI = 3.14159265358979323846264338328;
        return std::tan(MAX_SLOPE_ANGLE_DEG * PI / 180.0);
    }
    
    const double DIAMETER_RATIO_MIN = 0.7;
    const double DIAMETER_RATIO_MAX = 1.3;
    
    const double REFERENCE_FREQ_HZ = 440.0;
    
    const double ADAPTIVE_RADIUS_MIN = 0.03;
    const double ADAPTIVE_RADIUS_MAX = 0.25;
    const double ADAPTIVE_RADIUS_ERROR_SCALE = 1.0;
    
    const double MUTATION_RADIUS_KNOTS = 0.15;
    const double MUTATION_RADIUS_RATIO = 0.05;
    const double MUTATION_RADIUS_H = 0.05;
    const double MUTATION_RADIUS_RMOUTH = 0.05;
    const double MUTATION_RADIUS_TTOP = 0.005;
    const double MUTATION_RADIUS_TBOTTOM = 0.01;
    
    const double KNOT_FRACTION_MIN_BASE = 0.05;
    const double KNOT_FRACTION_MAX_BASE = 0.15;
    const double KNOT_FRACTION_STEP = 0.25;
    const double KNOT_FRACTION_STEP_MAX = 0.28;
    
    const double SIGMOID_K_ANGLE = 2.0;
    const double SIGMOID_ANGLE_WEIGHT = 0.5;
    const double SIGMOID_K_PROPORTION = 2.0;
    const double SIGMOID_PROPORTION_WEIGHT = 0.5;
}

// ============================================================
// ПАРАМЕТРЫ ГЕОМЕТРИИ
// ============================================================
struct BellGeometry {
    double H = 1000.0;
    double R_mouth = 400.0;
    double t_top = 10.0;
    double t_bottom = 60.0;
    std::vector<double> r_knots;
    // Physical cross-section flattening q=b/a. q=1 is circular; q<1 is elliptical.
    // Kept after r_knots so existing aggregate initializers retain their field order.
    double ellipticity = 1.0;
    
    void scale(double factor) {
        H *= factor;
        R_mouth *= factor;
        t_top *= factor;
        t_bottom *= factor;
        // r_knots остаются нормированными
    }
    
    bool isValid() const {
        if (!std::isfinite(H) || H <= 0.0) return false;
        if (!std::isfinite(R_mouth) || R_mouth <= 0.0) return false;
        if (!std::isfinite(t_top) || t_top <= 0.0) return false;
        if (!std::isfinite(t_bottom) || t_bottom <= 0.0) return false;
        if (!std::isfinite(ellipticity) || ellipticity < 0.70 || ellipticity > 1.0) return false;
        if (r_knots.size() < 3) return false;
        for (double r : r_knots) {
            if (!std::isfinite(r) || r < 0.0 || r > 1.0) return false;
        }
        return true;
    }
    
    size_t numKnots() const { return r_knots.size(); }
    
    double getKnotZ(size_t i) const {
        if (r_knots.empty()) return 0.0;
        return i * H / (r_knots.size() - 1);
    }
};

// ============================================================
// ПАРАМЕТРЫ МАТЕРИАЛА
// ============================================================
struct BellMaterial {
    double E = 1.1e4;   // Young's modulus, MPa
    double nu = 0.34;   // Poisson ratio, dimensionless
    double rho = 8.6e-9; // Density, tonne/mm^3
};

// ============================================================
// КОНФИГУРАЦИЯ СЕТКИ
// ============================================================
struct BellMeshConfig {
    int nNodes = 15;
    // Number of Q4 elements through the wall thickness. One preserves the
    // historical single-layer mesh; larger values refine the volume mesh.
    int thicknessLayers = 1;
};

// ============================================================
// ТОЧКИ И УЗЛЫ
// ============================================================
struct Point2D {
    double r = 0.0;
    double z = 0.0;
};

struct Node {
    int id = 0;
    double r = 0.0;
    double z = 0.0;
};

struct Element {
    int n1 = 0, n2 = 0, n3 = 0, n4 = 0;
};

// ============================================================
// РЕЗУЛЬТАТЫ ПОСТРОЕНИЯ СЕТКИ
// ============================================================
struct BellMeshData {
    std::vector<Node> nodes;
    std::vector<Element> elements;
    std::vector<Point2D> outer_profile;
    std::vector<Point2D> inner_profile;
    // Zero-based positions in nodes; explicit because multilayer meshes place
    // intermediate rows between the two physical boundary surfaces.
    std::vector<std::size_t> outer_boundary_node_indices;
    std::vector<std::size_t> inner_boundary_node_indices;
    double total_arc_length = 0.0;
    double min_thickness = 0.0;
    double max_thickness = 0.0;
    
    void clear() {
        nodes.clear();
        elements.clear();
        outer_profile.clear();
        inner_profile.clear();
        outer_boundary_node_indices.clear();
        inner_boundary_node_indices.clear();
        total_arc_length = 0.0;
        min_thickness = 0.0;
        max_thickness = 0.0;
    }
};

// ============================================================
// РЕЗУЛЬТАТЫ ГЕОМЕТРИЧЕСКОЙ ПРОВЕРКИ
// ============================================================
struct GeometryValidationResult {
    bool passed = true;
    std::string reason = "";
    double penalty_value = 0.0;
    double max_slope_angle = 0.0;
    double min_thickness = 0.0;
    double max_thickness = 0.0;
    double thickness_ratio = 0.0;
    double max_thickness_gradient = 0.0;
    double max_slope_change = 0.0;
};

// ============================================================
// ЦЕЛЕВЫЕ ПАРАМЕТРЫ
// Current defaults remain the historical reference profile; Chinese-bell
// canonical targets are documented separately and are not silently substituted.
// ============================================================
struct FrequencyTarget {
    std::size_t mode_index = 0;
    double ratio = 1.0;
    double weight = 1.0;
    std::string label;
};

struct AmplitudeTarget {
    std::size_t mode_index = 0;
    std::size_t reference_mode_index = 0;
    double ratio = 1.0;
    double weight = 1.0;
    std::string label;
};

struct TargetData {
    // Descriptive metadata only; it never selects a scoring formula.
    std::string profile_id;
    std::string display_name;

    // Absolute-frequency anchor: selected grouped/sorted mode is scaled to this Hz.
    std::size_t frequency_reference_mode_index = 1;
    double prime_freq_target = 440.0;

    // Generic variable-length targets. In clapper_acoustic mode selectors address
    // degeneracy-grouped modal slots; in frequency mode they address sorted modes.
    std::vector<FrequencyTarget> frequency_targets;
    std::vector<AmplitudeTarget> amplitude_targets;
};

// ============================================================
// ПАРАМЕТРЫ ЭВОЛЮЦИИ
// ============================================================
struct ClapperScalingParams {
    // SI units throughout: metres, kilograms, kg*m^2, seconds, rad/s, pascals,
    // radians. Dimensionally similar reference design. These are demonstrator
    // values, not calibrated measurements; dimensions derive from bell height.
    double reference_bell_height_m = 1.0;
    double reference_mass_kg = 5.0;
    double reference_moment_of_inertia_kg_m2 = 1.058;
    double reference_com_length_m = 0.46;
    double reference_tip_length_m = 0.52;
    double reference_tip_radius_m = 0.035;
    double reference_pivot_below_top_m = 0.07;
    double reference_initial_angular_velocity_rad_s = 3.2;
    double initial_angle_rad = 0.0;
    double reference_integration_step_s = 2.0e-6;
    double reference_maximum_duration_s = 0.25;
    double tip_young_modulus_pa = 2.0e11;
    double tip_poisson = 0.29;
    double strike_azimuth_rad = 0.0;
    double listener_polar_rad = 0.5235987755982988;
    double listener_azimuth_rad = 0.0;
};

struct EvolutionParams {
    int population_size = 20;
    int generations = 10;
    int num_elite = 5;
    double mutation_probability = 0.1;
    double mutation_strength = 0.05;
    int num_knots = 7;
    // Reproducible runs are important for production validation.
    std::uint64_t seed = 0;
    bool deterministic = false;
    // Keep false for circular bells: q is pinned to 1 and excluded from search.
    bool optimize_ellipticity = false;
    // When enabled together with optimize_ellipticity, evaluate q<1 through
    // the direct vector cylindrical FEM path. The default remains false until
    // the Chinese-bell objective is finalized.
    bool use_direct_elliptical_fem = false;
    // Opt-in side-channel validation for circular candidates. Runs direct
    // cylindrical FEM + modal-family/strike analysis without affecting fitness.
    bool enable_round_fem_diagnostics = false;
    // Experimental coarse-to-fine path for circular round bells. Stage 1 evaluates
    // the full population with the internal solver; Stage 2 re-evaluates the
    // best N candidates with the direct cylindrical FEM (m=0). Disabled by default.
    bool enable_round_two_stage_optimization = false;
    int round_two_stage_shortlist_size = 4;
    // Absolute synthesis band coverage for the final physical-size m=0 spectrum.
    double round_synthesis_max_frequency_hz = 20000.0;
    int round_synthesis_max_modes = 96;
    std::string round_fem_diagnostics_csv = "round_fem_diagnostics.csv";
    double ellipticity_min = 0.70;
    double ellipticity_max = 1.00;
    // "frequency_profile" preserves the established production objective.
    // "clapper_acoustic" opts into final-geometry FEM + physical clapper scoring.
    std::string objective_model = "frequency_profile";
    // Optional soft penalty for acoustic modal groups not explicitly named by
    // the target profile. The protected set is derived dynamically from every
    // selector in TargetData; no fixed number/prefix of target modes is assumed.
    bool unwanted_mode_suppression_enabled = false;
    double unwanted_mode_suppression_weight = 0.25;
    double unwanted_mode_relative_threshold = 0.05;
    ClapperScalingParams clapper;
};

#endif // BELL_TYPES_H