#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace BellMath {

// Cubic spline with natural and clamped endpoint conditions.
class CubicSpline {
public:
    bool build(const std::vector<double>& x, const std::vector<double>& y) {
        monotone_ = false;
        return build_impl(x, y, 0.0, 0.0, false);
    }

    // Clamped cubic spline. Endpoint slopes are dy/dx and are used to impose
    // near-horizontal tangency of the meridian in (radius,height) coordinates.
    bool build_clamped(const std::vector<double>& x, const std::vector<double>& y,
                       double first_slope, double last_slope) {
        if (!std::isfinite(first_slope) || !std::isfinite(last_slope)) return false;
        monotone_ = false;
        return build_impl(x, y, first_slope, last_slope, true);
    }

    // Shape-preserving cubic Hermite interpolation with exact zero endpoint
    // slopes. Unlike a global cubic spline, it cannot fold between monotone
    // data points; this is the preferred inverse meridian representation.
    bool build_monotone_clamped(const std::vector<double>& x, const std::vector<double>& y) {
        if (x.size() < 3 || x.size() != y.size()) return false;
        for (size_t i = 1; i < x.size(); ++i)
            if (!(x[i] > x[i-1]) || !(y[i] > y[i-1])) return false;
        x_ = x; y_ = y;
        const size_t n = x.size();
        slopes_.assign(n, 0.0);
        std::vector<double> h(n-1), d(n-1);
        for (size_t i=0;i+1<n;++i) { h[i]=x_[i+1]-x_[i]; d[i]=(y_[i+1]-y_[i])/h[i]; }
        for (size_t i=1;i+1<n;++i) {
            if (d[i-1] <= 0.0 || d[i] <= 0.0) slopes_[i]=0.0;
            else {
                const double w1=2.0*h[i]+h[i-1];
                const double w2=h[i]+2.0*h[i-1];
                slopes_[i]=(w1+w2)/(w1/d[i-1]+w2/d[i]);
            }
        }
        second_.clear();
        monotone_=true; built_=true;
        return true;
    }

    bool valid() const noexcept { return built_; }
    void clear() { x_.clear(); y_.clear(); second_.clear(); slopes_.clear(); built_ = false; monotone_=false; }

    double value(double x) const { return evaluate(x, false); }
    double derivative(double x) const { return evaluate(x, true); }

private:
    bool build_impl(const std::vector<double>& x, const std::vector<double>& y,
                    double first_slope, double last_slope, bool clamped) {
        if (x.size() < 3 || x.size() != y.size()) return false;
        for (size_t i = 1; i < x.size(); ++i) if (!(x[i] > x[i - 1])) return false;
        x_ = x; y_ = y;
        const size_t n = x.size();
        second_.assign(n, 0.0);
        std::vector<double> u(n, 0.0);
        if (clamped) {
            const double h = x_[1] - x_[0];
            const double secant = (y_[1] - y_[0]) / h;
            second_[0] = -0.5;
            u[0] = (3.0 / h) * (secant - first_slope);
        }
        for (size_t i = 1; i + 1 < n; ++i) {
            const double h0 = x_[i] - x_[i - 1];
            const double h1 = x_[i + 1] - x_[i];
            const double sig = h0 / (h0 + h1);
            const double p = sig * second_[i - 1] + 2.0;
            second_[i] = (sig - 1.0) / p;
            const double d = (y_[i + 1] - y_[i]) / h1 - (y_[i] - y_[i - 1]) / h0;
            u[i] = (6.0 * d / (h0 + h1) - sig * u[i - 1]) / p;
        }
        if (clamped) {
            const double h = x_[n - 1] - x_[n - 2];
            const double secant = (y_[n - 1] - y_[n - 2]) / h;
            const double qn = 0.5;
            const double un = (3.0 / h) * (last_slope - secant);
            second_[n - 1] = (un - qn * u[n - 2]) / (qn * second_[n - 2] + 1.0);
        }
        for (size_t k = n - 1; k-- > 0;)
            second_[k] = second_[k] * second_[k + 1] + u[k];
        built_ = true;
        return true;
    }

    double evaluate(double x, bool deriv) const {
        if (!built_) return 0.0;
        if (x <= x_.front()) x = x_.front();
        if (x >= x_.back()) x = x_.back();
        auto it = std::upper_bound(x_.begin(), x_.end(), x);
        size_t k = (it == x_.begin()) ? 0 : static_cast<size_t>(it - x_.begin() - 1);
        if (k + 1 >= x_.size()) k = x_.size() - 2;
        const double h = x_[k + 1] - x_[k];
        const double a = (x_[k + 1] - x) / h;
        const double b = (x - x_[k]) / h;
        if (monotone_) {
            const double t = b, t2 = t*t, t3 = t2*t;
            if (!deriv) {
                return (2*t3-3*t2+1)*y_[k] + (t3-2*t2+t)*h*slopes_[k] +
                       (-2*t3+3*t2)*y_[k+1] + (t3-t2)*h*slopes_[k+1];
            }
            return ((6*t2-6*t)*y_[k] + (3*t2-4*t+1)*h*slopes_[k] +
                    (-6*t2+6*t)*y_[k+1] + (3*t2-2*t)*h*slopes_[k+1]) / h;
        }
        if (!deriv) {
            return a * y_[k] + b * y_[k + 1] +
                   ((a*a*a - a) * second_[k] + (b*b*b - b) * second_[k + 1]) * h*h / 6.0;
        }
        return (y_[k + 1] - y_[k]) / h +
               ((-3.0*a*a + 1.0) * second_[k] + (3.0*b*b - 1.0) * second_[k + 1]) * h / 6.0;
    }
    std::vector<double> x_, y_, second_, slopes_;
    bool built_ = false;
    bool monotone_ = false;
};

template<class F>
inline double adaptive_simpson_impl(const F& f, double a, double b,
                                    double fa, double fb, double fm,
                                    double whole, double tol, int depth) {
    const double m = 0.5 * (a + b);
    const double lm = 0.5 * (a + m);
    const double rm = 0.5 * (m + b);
    const double flm = f(lm), frm = f(rm);
    const double left = (m - a) * (fa + 4.0 * flm + fm) / 6.0;
    const double right = (b - m) * (fm + 4.0 * frm + fb) / 6.0;
    const double delta = left + right - whole;
    if (depth <= 0 || std::abs(delta) <= 15.0 * tol)
        return left + right + delta / 15.0;
    return adaptive_simpson_impl(f, a, m, fa, fm, flm, left, tol * 0.5, depth - 1) +
           adaptive_simpson_impl(f, m, b, fm, fb, frm, right, tol * 0.5, depth - 1);
}

template<class F>
double adaptive_simpson(F f, double a, double b, double tolerance = 1e-8, int max_depth = 18) {
    if (a == b) return 0.0;
    if (b < a) return -adaptive_simpson(f, b, a, tolerance, max_depth);
    const double m = 0.5 * (a + b);
    const double fa = f(a), fb = f(b), fm = f(m);
    const double whole = (b - a) * (fa + 4.0 * fm + fb) / 6.0;
    return adaptive_simpson_impl(f, a, b, fa, fb, fm, whole, tolerance, max_depth);
}

} // namespace BellMath
