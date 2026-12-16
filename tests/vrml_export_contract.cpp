#include "../src/export/vrml_exporter.hpp"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

int main() {
    BellGeometry g;
    g.H = 658.3175709034034;
    g.R_mouth = 355.9758748202059;
    g.r_knots = {0.0, 0.130778, 0.216866, 0.45905, 1.0};
    g.t_bottom = 46.62524667849419;
    g.t_top = 22.85675347179014;
    bell::export3d::VrmlExportOptions options;
    options.max_polygons = 10000;
    options.profile_samples = 256;
    options.radial_segments = 128;
    bell::export3d::VrmlExportReport report;
    std::string error;
    const std::string path = "vrml_export_contract.wrl";
    if (!bell::export3d::export_vrml2(g, path, options, report, error)) {
        std::cerr << error << '\n'; return 1;
    }
    if (report.polygons == 0 || report.polygons > options.max_polygons ||
        report.vertices == 0 || report.profile_samples < 8 || report.radial_segments < 8) return 2;
    std::ifstream in(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(in)), {});
    if (contents.rfind("#VRML V2.0 utf8", 0) != 0 ||
        contents.find("coordIndex [") == std::string::npos ||
        contents.find("# polygons=" + std::to_string(report.polygons)) == std::string::npos) return 3;
    std::remove(path.c_str());

    g.ellipticity = 0.82;
    options.max_polygons = 200000;
    options.profile_samples = 80;
    options.radial_segments = 48;
    if (!bell::export3d::export_vrml2(g, path, options, report, error)) {
        std::cerr << error << '\n'; return 4;
    }
    if (report.ellipticity != 0.82 || report.polygons > options.max_polygons) return 5;
    std::remove(path.c_str());
    std::cout << "VRML export contract passed\n";
    return 0;
}
