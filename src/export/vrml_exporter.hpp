#pragma once
#include "../core/bell_types.h"
#include <cstddef>
#include <string>
namespace bell::export3d {
struct VrmlExportOptions { std::size_t max_polygons = 200000; int profile_samples = 256; int radial_segments = 128; };
struct VrmlExportReport { std::size_t vertices = 0; std::size_t polygons = 0; int profile_samples = 0; int radial_segments = 0; double ellipticity = 1.0; };
bool export_vrml2(const BellGeometry&, const std::string&, const VrmlExportOptions&, VrmlExportReport&, std::string&);
}
