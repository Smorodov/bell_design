#pragma once

#include "simple_json.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace bell::config {

// Shared version contract for all project JSON configuration documents.
// Each document family owns its version number and payload schema.
inline int require_schema_version(const bell::json::Value& root,
                                  int expected_version,
                                  const std::string& document_kind) {
    if (!root.is_object())
        throw std::runtime_error(document_kind + " root must be a JSON object");
    const auto* value = root.find("schema_version");
    if (!value || value->type() != bell::json::Value::Type::Number ||
        !std::isfinite(value->number(0.0)))
        throw std::runtime_error(document_kind + " requires an integer schema_version");
    const double raw = value->number(0.0);
    if (raw < 1.0 || std::floor(raw) != raw || raw > 2147483647.0)
        throw std::runtime_error(document_kind + " schema_version must be a positive integer");
    const int actual = static_cast<int>(raw);
    if (actual != expected_version)
        throw std::runtime_error(document_kind + " schema_version " + std::to_string(actual) +
                                 " is unsupported; expected " + std::to_string(expected_version));
    return actual;
}

} // namespace bell::config
