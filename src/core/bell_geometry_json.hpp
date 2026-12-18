#pragma once

#include "bell_types.h"
#include <string>

namespace BellOptimizer {

// Loads the canonical geometry object used by optimizer outputs and all
// geometry-consuming commands. Lengths are millimetres; r_knots are normalized.
// H, R_mouth, t_top, t_bottom and r_knots are required; ellipticity is optional
// and defaults to the circular profile (1.0) for legacy files.
BellGeometry loadBellGeometryJson(const std::string& filename);

} // namespace BellOptimizer
