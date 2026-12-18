#include "vrml_exporter.hpp"

#include "../core/bell_generator.h"
#include "../math/units.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <unordered_map>
#include <vector>

namespace bell::export3d {
namespace {

struct V3 {
    double x;
    double y;
    double z;
};

using Face = std::vector<std::size_t>;

std::uint64_t edge_key(std::size_t a, std::size_t b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(a) << 32) |
           static_cast<std::uint64_t>(b);
}

bool closed_two_manifold(const std::vector<Face>& faces, std::string& error) {
    std::unordered_map<std::uint64_t, unsigned int> incidence;
    std::unordered_map<std::uint64_t, int> directions;

    for (const auto& face : faces) {
        if (face.size() < 3) {
            error = "Face with fewer than three vertices";
            return false;
        }
        for (std::size_t i = 0; i < face.size(); ++i) {
            const auto a = face[i];
            const auto b = face[(i + 1) % face.size()];
            if (a == b) {
                error = "Degenerate edge";
                return false;
            }
            const auto key = edge_key(a, b);
            ++incidence[key];
            directions[key] += (a < b ? 1 : -1);
        }
    }

    for (const auto& edge : incidence) {
        if (edge.second != 2) {
            error = "Mesh is not closed: an edge does not have exactly two incident faces";
            return false;
        }
        if (directions[edge.first] != 0) {
            error = "Inconsistent face winding across a shared edge";
            return false;
        }
    }
    return true;
}

bool has_nonzero_face_areas(const std::vector<V3>& vertices,
                            const std::vector<Face>& faces) {
    for (const auto& face : faces) {
        const auto& a = vertices[face[0]];
        for (std::size_t i = 1; i + 1 < face.size(); ++i) {
            const auto& b = vertices[face[i]];
            const auto& c = vertices[face[i + 1]];
            const double ux = b.x - a.x;
            const double uy = b.y - a.y;
            const double uz = b.z - a.z;
            const double vx = c.x - a.x;
            const double vy = c.y - a.y;
            const double vz = c.z - a.z;
            const double cx = uy * vz - uz * vy;
            const double cy = uz * vx - ux * vz;
            const double cz = ux * vy - uy * vx;
            if (cx * cx + cy * cy + cz * cz < 1e-24) return false;
        }
    }
    return true;
}

} // namespace

bool export_vrml2(const BellGeometry& geometry,
                  const std::string& filename,
                  const VrmlExportOptions& options,
                  VrmlExportReport& report,
                  std::string& error) {
    report = {};
    if (!geometry.isValid()) {
        error = "Invalid bell geometry";
        return false;
    }
    if (options.max_polygons < 120 || options.max_polygons > 200000) {
        error = "--max-polygons must be between 120 and 200000";
        return false;
    }
    if (options.profile_samples < 8 || options.radial_segments < 8) {
        error = "Profile samples and radial segments must be at least 8";
        return false;
    }

    int samples = std::min(options.profile_samples, 2000);
    int radial = std::min(options.radial_segments, 2048);
    // Two revolved walls plus the mouth rim: (2*N - 1) * S polygons.
    while (static_cast<std::uint64_t>(2 * samples - 1) * radial >
           options.max_polygons) {
        if (radial >= samples && radial > 8) {
            radial = std::max(8, radial / 2);
        } else if (samples > 8) {
            samples = std::max(8, samples / 2);
        } else {
            error = "Polygon budget is too small for a usable mesh";
            return false;
        }
    }

    BellMaterial material;
    BellMeshConfig config;
    config.nNodes = samples;
    BellGenerator generator(material, config);
    generator.setGeometry(geometry);
    std::string profile_error;
    if (!generator.buildProfilesOnly(&profile_error)) {
        error = "Bell profiles cannot be generated: " + profile_error;
        return false;
    }

    const auto& outer = generator.getOuterProfile();
    const auto& inner = generator.getInnerProfile();
    if (outer.size() != static_cast<std::size_t>(samples) ||
        inner.size() != outer.size()) {
        error = "Incomplete meridional profile";
        return false;
    }

    const std::size_t segment_count = static_cast<std::size_t>(radial);
    const double q = geometry.ellipticity;
    std::vector<V3> vertices;
    std::vector<Face> faces;
    vertices.reserve(2 + 2 * (outer.size() - 1) * segment_count);
    faces.reserve(static_cast<std::size_t>(2 * samples - 1) * segment_count);

    const auto add_ring = [&](const Point2D& point) {
        std::vector<std::size_t> ids;
        ids.reserve(segment_count);
        for (std::size_t j = 0; j < segment_count; ++j) {
            const double angle = 2.0 * 3.14159265358979323846 *
                                 static_cast<double>(j) / segment_count;
            vertices.push_back({BellOptimizer::Units::millimetres_to_metres(point.r * std::cos(angle)),
                                BellOptimizer::Units::millimetres_to_metres(point.r * std::sin(angle) * q),
                                BellOptimizer::Units::millimetres_to_metres(point.z)});
            ids.push_back(vertices.size() - 1);
        }
        return ids;
    };

    // Single axis vertices avoid degenerate zero-radius rings at the crown.
    vertices.push_back({0.0, 0.0, BellOptimizer::Units::millimetres_to_metres(outer.front().z)});
    const std::size_t outer_axis = 0;
    std::vector<std::vector<std::size_t>> outer_rings;
    for (std::size_t i = 1; i < outer.size(); ++i) {
        outer_rings.push_back(add_ring(outer[i]));
    }

    vertices.push_back({0.0, 0.0, BellOptimizer::Units::millimetres_to_metres(inner.front().z)});
    const std::size_t inner_axis = vertices.size() - 1;
    std::vector<std::vector<std::size_t>> inner_rings;
    for (std::size_t i = 1; i < inner.size(); ++i) {
        inner_rings.push_back(add_ring(inner[i]));
    }

    // Outer wall: triangle fan at the crown, followed by quads.
    for (std::size_t j = 0; j < segment_count; ++j) {
        faces.push_back({outer_axis, outer_rings.front()[(j + 1) % segment_count],
                         outer_rings.front()[j]});
    }
    for (std::size_t k = 0; k + 1 < outer_rings.size(); ++k) {
        for (std::size_t j = 0; j < segment_count; ++j) {
            const auto next = (j + 1) % segment_count;
            faces.push_back({outer_rings[k][j], outer_rings[k][next],
                             outer_rings[k + 1][next], outer_rings[k + 1][j]});
        }
    }

    // Inner wall uses the opposite winding.
    for (std::size_t j = 0; j < segment_count; ++j) {
        faces.push_back({inner_axis, inner_rings.front()[j],
                         inner_rings.front()[(j + 1) % segment_count]});
    }
    for (std::size_t k = 0; k + 1 < inner_rings.size(); ++k) {
        for (std::size_t j = 0; j < segment_count; ++j) {
            const auto next = (j + 1) % segment_count;
            faces.push_back({inner_rings[k][j], inner_rings[k + 1][j],
                             inner_rings[k + 1][next], inner_rings[k][next]});
        }
    }

    // Join the outer and inner profiles around the open mouth.
    const auto& outer_mouth = outer_rings.back();
    const auto& inner_mouth = inner_rings.back();
    for (std::size_t j = 0; j < segment_count; ++j) {
        const auto next = (j + 1) % segment_count;
        faces.push_back({outer_mouth[j], outer_mouth[next],
                         inner_mouth[next], inner_mouth[j]});
    }

    if (faces.size() > options.max_polygons) {
        error = "Internal polygon-budget calculation failed";
        return false;
    }
    if (!closed_two_manifold(faces, error)) return false;
    if (!has_nonzero_face_areas(vertices, faces)) {
        error = "Degenerate zero-area polygon detected";
        return false;
    }
    for (const auto& vertex : vertices) {
        if (!std::isfinite(vertex.x) || !std::isfinite(vertex.y) ||
            !std::isfinite(vertex.z)) {
            error = "Non-finite vertex coordinate";
            return false;
        }
    }

    std::ofstream out(filename, std::ios::binary);
    if (!out) {
        error = "Cannot open output file: " + filename;
        return false;
    }
    out << "#VRML V2.0 utf8\n"
        << "# BellOptimizer closed bell shell; coordinates in meters.\n"
        << "# polygons=" << faces.size() << " vertices=" << vertices.size() << "\n"
        << "Shape {\n"
        << " appearance Appearance { material Material { diffuseColor 0.72 0.68 0.52 "
           "specularColor 0.35 0.35 0.35 shininess 0.35 } }\n"
        << " geometry IndexedFaceSet {\n"
        << "  solid TRUE\n  ccw TRUE\n  convex TRUE\n  creaseAngle 0.65\n"
        << "  coord Coordinate { point [\n" << std::setprecision(12);
    for (const auto& vertex : vertices) {
        out << "   " << vertex.x << ' ' << vertex.y << ' ' << vertex.z << ",\n";
    }
    out << "  ] }\n  coordIndex [\n";
    for (const auto& face : faces) {
        out << "   ";
        for (const auto index : face) out << index << ", ";
        out << "-1,\n";
    }
    out << "  ]\n }\n}\n";
    if (!out.good()) {
        error = "Failed while writing VRML file";
        return false;
    }

    report.vertices = vertices.size();
    report.polygons = faces.size();
    report.profile_samples = samples;
    report.radial_segments = radial;
    report.ellipticity = q;
    return true;
}

} // namespace bell::export3d
