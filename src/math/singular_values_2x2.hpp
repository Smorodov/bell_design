#pragma once

#include <algorithm>
#include <cmath>

namespace BellOptimizer::Math {

// Smallest singular value of a real 2x2 matrix. Scaling the matrix before
// forming C^T*C avoids overflow; |det(C)|/sigma_max avoids cancellation when
// the two singular values are nearly equal.
inline double smallestSingularValue2x2(double a, double b, double c, double d) {
    if (!std::isfinite(a) || !std::isfinite(b) ||
        !std::isfinite(c) || !std::isfinite(d)) return 0.0;
    const double scale = std::max({std::abs(a), std::abs(b), std::abs(c), std::abs(d)});
    if (!(scale > 0.0) || !std::isfinite(scale)) return 0.0;
    a /= scale; b /= scale; c /= scale; d /= scale;
    const double col0 = std::hypot(a, c);
    const double col1 = std::hypot(b, d);
    const double cross = a * b + c * d;
    const double trace = col0 * col0 + col1 * col1;
    const double gap = std::hypot(col0 * col0 - col1 * col1, 2.0 * cross);
    const double determinant = a * d - b * c;
    const double lambda_max = 0.5 * (trace + gap);
    if (!(lambda_max > 0.0) || !std::isfinite(lambda_max)) return 0.0;
    const double result = scale * (std::abs(determinant) / std::sqrt(lambda_max));
    return std::isfinite(result) ? result : 0.0;
}

} // namespace BellOptimizer::Math
