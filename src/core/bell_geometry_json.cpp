#include "bell_geometry_json.hpp"
#include "simple_json.hpp"

#include <cmath>
#include <stdexcept>

namespace BellOptimizer {
namespace {

double requiredNumber(const bell::json::Value& object, const char* key) {
    const auto* value = object.find(key);
    if (!value || value->type() != bell::json::Value::Type::Number ||
        !std::isfinite(value->number(0.0))) {
        throw std::runtime_error(std::string("geometry field '") + key + "' must be a finite number");
    }
    return value->number(0.0);
}

} // namespace

BellGeometry loadBellGeometryJson(const std::string& filename) {
    const auto root = bell::json::parse_file(filename);
    const auto* geometry = root.find("geometry");
    if (!geometry || !geometry->is_object())
        throw std::runtime_error("geometry object is missing in '" + filename + "'");

    BellGeometry result;
    result.H = requiredNumber(*geometry, "H");
    result.R_mouth = requiredNumber(*geometry, "R_mouth");
    result.t_top = requiredNumber(*geometry, "t_top");
    result.t_bottom = requiredNumber(*geometry, "t_bottom");
    if (const auto* ellipticity = geometry->find("ellipticity")) {
        if (ellipticity->type() != bell::json::Value::Type::Number ||
            !std::isfinite(ellipticity->number(0.0)))
            throw std::runtime_error("geometry field 'ellipticity' must be a finite number");
        result.ellipticity = ellipticity->number(1.0);
    }

    const auto* knots = geometry->find("r_knots");
    if (!knots || !knots->is_array())
        throw std::runtime_error("geometry field 'r_knots' must be an array");
    result.r_knots.reserve(knots->array().size());
    for (std::size_t i = 0; i < knots->array().size(); ++i) {
        const auto& value = knots->array()[i];
        if (value.type() != bell::json::Value::Type::Number ||
            !std::isfinite(value.number(0.0)))
            throw std::runtime_error("geometry r_knots[" + std::to_string(i) + "] must be a finite number");
        result.r_knots.push_back(value.number(0.0));
    }

    if (!result.isValid())
        throw std::runtime_error("geometry values in '" + filename + "' failed validation");
    return result;
}

} // namespace BellOptimizer
