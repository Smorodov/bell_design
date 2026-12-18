#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace BellOptimizer::Math {

// Shared classical fourth-order Runge-Kutta step for vector-valued ODE systems.
// The derivative callable must return a vector with the same dimension as state.
template <class Derivative>
void rk4Step(std::vector<double>& state, double step, Derivative&& derivative) {
    const auto scaled = [](const std::vector<double>& value,
                           const std::vector<double>& slope, double factor) {
        if (value.size() != slope.size())
            throw std::logic_error("RK4 derivative dimension mismatch");
        std::vector<double> result(value.size());
        for (std::size_t i = 0; i < value.size(); ++i)
            result[i] = value[i] + factor * slope[i];
        return result;
    };

    const auto k1 = derivative(state);
    const auto k2 = derivative(scaled(state, k1, 0.5 * step));
    const auto k3 = derivative(scaled(state, k2, 0.5 * step));
    const auto k4 = derivative(scaled(state, k3, step));
    if (k1.size() != state.size() || k2.size() != state.size() ||
        k3.size() != state.size() || k4.size() != state.size())
        throw std::logic_error("RK4 derivative dimension mismatch");

    for (std::size_t i = 0; i < state.size(); ++i)
        state[i] += (step / 6.0) *
                    (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

} // namespace BellOptimizer::Math
