#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace dpd::numerics {
// Shape-preserving piecewise cubic Hermite interpolation (PCHIP).
// Nonuniform grid; no overshoot of monotone segments. Endpoint extrapolation
// is deliberately absent. Construction allocates; evaluation does not.
class Pchip {
public:
  struct Value {
    double value, derivative;
  };
  Pchip() = default;
  Pchip(std::vector<double> x, std::vector<double> y)
      : x_(std::move(x)), y_(std::move(y)) {
    const auto n = x_.size();
    if (n < 2 || y_.size() != n)
      throw std::invalid_argument("PCHIP dimensions");
    std::vector<double> h(n - 1), delta(n - 1);
    slope_.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      if (!std::isfinite(x_[i]) || !std::isfinite(y_[i]))
        throw std::invalid_argument("PCHIP nonfinite input");
      if (i) {
        h[i - 1] = x_[i] - x_[i - 1];
        if (!(h[i - 1] > 0))
          throw std::invalid_argument("PCHIP grid must increase");
        delta[i - 1] = (y_[i] - y_[i - 1]) / h[i - 1];
      }
    }
    if (n == 2) {
      slope_[0] = slope_[1] = delta[0];
      return;
    }
    auto endpoint = [](double h0, double h1, double d0, double d1) {
      double m = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
      if (m * d0 <= 0)
        return 0.0;
      if (d0 * d1 < 0 && std::abs(m) > 3 * std::abs(d0))
        m = 3 * d0;
      return m;
    };
    slope_[0] = endpoint(h[0], h[1], delta[0], delta[1]);
    slope_[n - 1] = endpoint(h[n - 2], h[n - 3], delta[n - 2], delta[n - 3]);
    for (std::size_t i = 1; i + 1 < n; ++i) {
      if (delta[i - 1] * delta[i] <= 0)
        slope_[i] = 0;
      else {
        const double w1 = 2 * h[i] + h[i - 1], w2 = h[i] + 2 * h[i - 1];
        slope_[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
      }
    }
  }
  Value evaluate(double x) const {
    if (x_.size() < 2 || !std::isfinite(x) || x < x_.front() || x > x_.back())
      throw std::out_of_range("PCHIP outside grid");
    const auto it = std::upper_bound(x_.begin(), x_.end(), x);
    const auto i = it == x_.end()
                       ? x_.size() - 2
                       : static_cast<std::size_t>(it - x_.begin() - 1);
    const double h = x_[i + 1] - x_[i], d = (y_[i + 1] - y_[i]) / h;
    const double c = (3 * d - 2 * slope_[i] - slope_[i + 1]) / h,
                 e = (slope_[i] + slope_[i + 1] - 2 * d) / (h * h),
                 s = x - x_[i];
    return {y_[i] + s * (slope_[i] + s * (c + s * e)),
            slope_[i] + s * (2 * c + 3 * s * e)};
  }

private:
  std::vector<double> x_, y_, slope_;
};
} // namespace dpd::numerics
