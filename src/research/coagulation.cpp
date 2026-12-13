#include "dpd/research/coagulation.hpp"
#include "dpd/dust/constants.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dpd::research {
namespace {
double dot(Vec3 a, Vec3 b) {
  double s = 0;
  for (int k = 0; k < 3; ++k)
    s += a[k] * b[k];
  return s;
}
Vec3 cross(Vec3 a, Vec3 b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
void positive(double x) {
  if (!(x > 0) || !std::isfinite(x))
    throw std::invalid_argument("expected finite positive value");
}
} // namespace
DipolePair dipole_pair(Vec3 r, Vec3 m1, Vec3 m2) {
  const double d = std::sqrt(dot(r, r));
  positive(d);
  for (int k = 0; k < 3; ++k)
    if (!std::isfinite(m1[k]) || !std::isfinite(m2[k]))
      throw std::invalid_argument("invalid moment");
  Vec3 n = r;
  for (auto &x : n)
    x /= d;
  const double a = dot(m1, n), b = dot(m2, n), c = dot(m1, m2), d3 = d * d * d;
  DipolePair o{};
  o.energy_erg = (c - 3 * a * b) / d3;
  Vec3 B1{}, B2{};
  for (int k = 0; k < 3; ++k) {
    o.force_dyn[k] =
        3 / (d3 * d) * (a * m2[k] + b * m1[k] + (c - 5 * a * b) * n[k]);
    B1[k] = (3 * b * n[k] - m2[k]) / d3;
    B2[k] = (3 * a * n[k] - m1[k]) / d3;
  }
  o.torque1_erg = cross(m1, B1);
  o.torque2_erg = cross(m2, B2);
  return o;
}
double MagneticMaterial::moment(double a, double B) const {
  positive(a);
  if (!std::isfinite(B) || !std::isfinite(fraction) || fraction < 0 ||
      fraction > 1 || !std::isfinite(susceptibility_cgs) ||
      susceptibility_cgs < 0 || !std::isfinite(remanence_emu_cm3) ||
      remanence_emu_cm3 < 0 || !std::isfinite(saturation_emu_cm3) ||
      saturation_emu_cm3 < 0)
    throw std::invalid_argument("invalid magnetic material");
  const double volume = 4 * dust::cgs::pi * a * a * a / 3 * fraction;
  // Spherical demagnetization correction: M=chi B_ext/(1+4pi chi/3).
  const double M = susceptibility_cgs * std::abs(B) /
                   (1 + 4 * dust::cgs::pi * susceptibility_cgs / 3);
  switch (model) {
  case MomentModel::Nonmagnetic:
    return 0;
  case MomentModel::Permanent:
    return volume * remanence_emu_cm3;
  case MomentModel::Linear:
    if (saturation_emu_cm3 > 0 && M > saturation_emu_cm3)
      throw std::domain_error("linear moment exceeds saturation");
    return volume * M;
  case MomentModel::Saturating:
    positive(saturation_emu_cm3);
    return volume * saturation_emu_cm3 * std::tanh(M / saturation_emu_cm3);
  }
  throw std::invalid_argument("invalid moment model");
}
double MagneticMaterial::external_energy_erg(double a, double B) const {
  const double mu = moment(a, B), field = std::abs(B);
  if (model == MomentModel::Linear)
    return -0.5 * mu * field;
  if (model == MomentModel::Saturating) {
    const double effective =
        susceptibility_cgs / (1 + 4 * dust::cgs::pi * susceptibility_cgs / 3);
    if (effective == 0)
      return 0;
    const double x = effective * field / saturation_emu_cm3;
    const double logcosh =
        x < 1e-3 ? x * x * (0.5 - x * x / 12)
                 : x + std::log1p(std::exp(-2 * x)) - std::log(2.0);
    const double volume = 4 * dust::cgs::pi * a * a * a / 3 * fraction;
    return -volume * saturation_emu_cm3 * saturation_emu_cm3 / effective *
           logcosh;
  }
  return -mu * field;
}
double focused_kernel(double a, double b, double m, double n, double mu1,
                      double mu2, double v, double stick, double bounce) {
  positive(a);
  positive(b);
  positive(m);
  positive(n);
  positive(v);
  positive(bounce);
  if (!(stick >= 0 && stick <= 1) || !(mu1 >= 0 && mu2 >= 0) ||
      !std::isfinite(mu1 + mu2))
    throw std::invalid_argument("invalid collision parameters");
  const double R = a + b, reduced = m * n / (m + n), C = 2 * mu1 * mu2;
  // v is speed at infinity; do not add magnetic acceleration again.
  const double contact_v = std::sqrt(v * v + 2 * C / (reduced * R * R * R));
  if (contact_v > bounce)
    return 0;
  const double at_contact = R * R + 2 * C / (reduced * v * v * R);
  const double critical_r = C > 0 ? std::cbrt(C / (reduced * v * v)) : 0;
  const double b2 = critical_r > R ? 3 * critical_r * critical_r : at_contact;
  return dust::cgs::pi * b2 * v * stick;
}
double Population::total_mass() const {
  double s = overflow_mass_gcc;
  for (std::size_t i = 0; i < mass_g.size(); ++i)
    s += mass_g[i] * number_cm3.at(i);
  return s;
}
void coagulate(Population &p, const Kernel &kernel, double duration,
               double fraction) {
  if (!(duration >= 0) || !std::isfinite(duration) ||
      !(fraction > 0 && fraction <= 0.5))
    throw std::invalid_argument("invalid coagulation step");
  const auto n = p.mass_g.size();
  if (n < 2 || p.number_cm3.size() != n)
    throw std::invalid_argument("population dimensions");
  positive(p.mass_g[0]);
  for (std::size_t i = 0; i < n; ++i) {
    positive(p.mass_g[i]);
    if (i && !(p.mass_g[i] > p.mass_g[i - 1]))
      throw std::invalid_argument("mass grid must increase");
    if (!(p.number_cm3[i] >= 0) || !std::isfinite(p.number_cm3[i]))
      throw std::invalid_argument("invalid population");
  }
  std::vector<double> K(n * n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = i; j < n; ++j) {
      const double k = kernel(i, j);
      if (!(k >= 0) || !std::isfinite(k))
        throw std::invalid_argument("invalid kernel");
      K[i * n + j] = K[j * n + i] = k;
    }
  // Cache fixed-pivot destinations and net reactant stoichiometry.
  struct Pair {
    std::size_t i, j, lo, hi;
    double wlo, whi, si, sj;
  };
  std::vector<Pair> pairs;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = i; j < n; ++j) {
      const double mass = p.mass_g[i] + p.mass_g[j];
      std::size_t lo = n, hi = n;
      double wl = 0, wh = 0;
      if (mass <= p.mass_g.back()) {
        hi = static_cast<std::size_t>(
            std::lower_bound(p.mass_g.begin(), p.mass_g.end(), mass) -
            p.mass_g.begin());
        if (p.mass_g[hi] == mass) {
          lo = hi;
          wl = 1;
        } else {
          lo = hi - 1;
          wh = (mass - p.mass_g[lo]) / (p.mass_g[hi] - p.mass_g[lo]);
          wl = 1 - wh;
        }
      }
      const double wi = (lo == i ? wl : 0) + (hi == i ? wh : 0);
      const double wj = (lo == j ? wl : 0) + (hi == j ? wh : 0);
      pairs.push_back({i, j, lo, hi, wl, wh, i == j ? 2 - wi : 1 - wi, 1 - wj});
    }
  double t = 0;
  std::size_t steps = 0;
  while (t < duration) {
    if (++steps > 10000000)
      throw std::runtime_error("coagulation step budget exceeded");
    double count = 0, collisions = 0;
    for (std::size_t i = 0; i < n; ++i) {
      count += p.number_cm3[i];
      double rate = 0;
      for (std::size_t j = 0; j < n; ++j)
        rate += K[i * n + j] * p.number_cm3[j];
      collisions += p.number_cm3[i] * rate;
    }
    // Mean collision frequency bounds the global step; individual stiff
    // pair reactions are integrated analytically, preserving positivity.
    const double dt =
        std::min(duration - t,
                 collisions > 0 ? fraction * count / collisions : duration - t);
    if (!(t + dt > t))
      throw std::runtime_error("coagulation time resolution lost");
    auto react = [&](const Pair &pair) {
      const auto [i, j, lo, hi, wl, wh, si, sj] = pair;
      const double ni = p.number_cm3[i], nj = p.number_cm3[j], k = K[i * n + j];
      if (ni == 0 || nj == 0 || k == 0)
        return;
      double events = 0;
      if (i == j) {
        const double u = 0.5 * si * k * ni * dt;
        events = ni / si * (u / (1 + u));
      } else if (sj == 0) {
        // Rounded product mass can coincide with the large reactant pivot.
        // It then acts catalytically in the represented fixed-pivot system.
        events = ni / si * (-std::expm1(-k * si * nj * dt));
      } else if (si == 0) {
        events = nj / sj * (-std::expm1(-k * sj * ni * dt));
      } else {
        const double a = std::max(ni / si, nj / sj),
                     b = std::min(ni / si, nj / sj), d = a - b;
        if (d < 1e-8 * a) {
          // Continuous equal-abundance limit, avoiding cancellation.
          const double u = k * si * sj * b * dt;
          events = b * u / (1 + u);
        } else {
          const double e = -std::expm1(-k * si * sj * d * dt);
          events = b * (a * e) / (d + b * e);
        }
      }
      p.number_cm3[i] = ni - si * events;
      if (i != j)
        p.number_cm3[j] = nj - sj * events;
      if (lo == n)
        p.overflow_mass_gcc += events * (p.mass_g[i] + p.mass_g[j]);
      else {
        if (lo != i && lo != j)
          p.number_cm3[lo] += wl * events;
        if (wh > 0 && hi != i && hi != j)
          p.number_cm3[hi] += wh * events;
      }
    };
    // Alternate ordering to reduce systematic directional splitting bias.
    if (steps % 2)
      for (const auto &pair : pairs)
        react(pair);
    else
      for (auto it = pairs.rbegin(); it != pairs.rend(); ++it)
        react(*it);
    for (double value : p.number_cm3)
      if (!(value >= 0) || !std::isfinite(value))
        throw std::runtime_error("population positivity failure");
    t += dt;
  }
}
} // namespace dpd::research
