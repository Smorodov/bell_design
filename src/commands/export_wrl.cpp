#include "export_wrl.hpp"
#include "../core/simple_json.hpp"
#include "../core/bell_geometry_json.hpp"
#include "../export/vrml_exporter.hpp"
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {

}

int command_export_wrl(int argc, char* argv[]) {
    std::string input = "best_geometry.json", output = "bell.wrl";
    bell::export3d::VrmlExportOptions options;
    bool input_set = false;
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&](const char* option) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(std::string(option) + " requires a value");
                return argv[++i];
            };
            if (a == "--help" || a == "-h") {
                std::cout << "Usage: bell export-wrl [geometry.json] [--output bell.wrl] [--max-polygons 200000]\n"
                             "       [--profile-samples 256] [--radial-segments 128]\n"
                             "Exports a closed VRML 2.0 bell shell; coordinates are written in meters.\n"
                             "The final polygon count is automatically kept within --max-polygons.\n";
                return 0;
            } else if (a == "--output") output = value("--output");
            else if (a.rfind("--output=", 0) == 0) output = a.substr(9);
            else if (a == "--max-polygons") options.max_polygons = std::stoull(value("--max-polygons"));
            else if (a.rfind("--max-polygons=", 0) == 0) options.max_polygons = std::stoull(a.substr(15));
            else if (a == "--profile-samples") options.profile_samples = std::stoi(value("--profile-samples"));
            else if (a.rfind("--profile-samples=", 0) == 0) options.profile_samples = std::stoi(a.substr(18));
            else if (a == "--radial-segments") options.radial_segments = std::stoi(value("--radial-segments"));
            else if (a.rfind("--radial-segments=", 0) == 0) options.radial_segments = std::stoi(a.substr(17));
            else if (a == "--workdir") { (void)value("--workdir"); }
            else if (a.rfind("--workdir=", 0) == 0) { /* applied by main before dispatch */ }
            else if (!a.empty() && a[0] == '-') throw std::runtime_error("unknown option: " + a);
            else if (!input_set) { input = a; input_set = true; }
            else throw std::runtime_error("unexpected argument: " + a);
        }
        const auto geometry = BellOptimizer::loadBellGeometryJson(input);
        bell::export3d::VrmlExportReport report;
        std::string error;
        if (!bell::export3d::export_vrml2(geometry, output, options, report, error)) {
            std::cerr << "WRL export failed: " << error << "\n";
            return 1;
        }
        std::cout << "Created " << output << "\n"
                  << "Polygons: " << report.polygons << " / " << options.max_polygons << "\n"
                  << "Vertices: " << report.vertices << "\n"
                  << "Profile samples: " << report.profile_samples << "\n"
                  << "Radial segments: " << report.radial_segments << "\n"
                  << "Ellipticity q=b/a: " << report.ellipticity << "\n"
                  << "Units: meters\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "export-wrl error: " << e.what() << "\n";
        return 2;
    }
}
