#include "dpd/research/transport.hpp"
#include "dpd/dust/constants.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
namespace dpd::research {
namespace {
void pos(double v) {
  if (!(v > 0) || !std::isfinite(v))
    throw std::invalid_argument("transport needs positive finite input");
}
double bernoulli(double x) {
  if (std::abs(x) < 1e-5)
    return 1 - x / 2 + x * x / 12;
  if (x > 700)
    return 0;
  return x / std::expm1(x);
}
double relaxed_velocity(double old, double eq, double h, double tau) {
  const double x = h / tau;
  return x > 0.5 ? eq + (old - eq) * std::exp(-x)
                 : old + (eq - old) * (-std::expm1(-x));
}
double relaxed_displacement(double old, double eq, double h, double tau) {
  const double x = h / tau;
  const double phi = x < 1e-3
                         ? x * (0.5 - x * (1.0 / 6 - x * (1.0 / 24 - x / 120)))
                         : 1 - (-std::expm1(-x)) / x;
  return old * h + (eq - old) * h * phi;
}
void valid(const GasState &s) {
  pos(s.rho_gcc);
  pos(s.temperature_K);
  for (int k = 0; k < 3; ++k)
    if (!std::isfinite(s.velocity_cms[k]) || !std::isfinite(s.B_G[k]))
      throw std::invalid_argument("nonfinite gas field");
}
} // namespace
std::vector<double> vertical_density(const dust::VerticalDiffusion &s,
                                     const std::vector<double> &z,
                                     std::vector<double> n, double duration,
                                     double dt) {
  pos(dt);
  if (z.size() < 3 || n.size() != z.size() || !(duration >= 0) ||
      !std::isfinite(duration))
    throw std::invalid_argument("vertical grid/time");
  const auto N = z.size();
  const double dz = z[1] - z[0];
  pos(dz);
  std::vector<double> left(N - 1), right(N - 1), diag(N), upper(N), lower(N),
      rhs(N);
  for (std::size_t i = 0; i < N; ++i) {
    if (!std::isfinite(z[i]) || !(n[i] >= 0) || !std::isfinite(n[i]))
      throw std::invalid_argument("invalid density/grid");
    if (i && std::abs((z[i] - z[i - 1]) / dz - 1) > 1e-8)
      throw std::invalid_argument("vertical grid must be uniform");
    if (i + 1 < N) {
      const double mid = (z[i] + z[i + 1]) / 2, D = s.D(mid);
      const double Pe =
          (s.settling_velocity(mid) / D - mid / (s.H() * s.H())) * dz;
      left[i] = D / dz * bernoulli(-Pe);
      right[i] = D / dz * bernoulli(Pe);
    }
  }
  double t = 0;
  while (t < duration) {
    const double h = std::min(dt, duration - t);
    if (!(t + h > t))
      throw std::runtime_error("vertical time resolution lost");
    for (std::size_t i = 0; i < N; ++i) {
      diag[i] = 1;
      lower[i] = upper[i] = 0;
      rhs[i] = n[i];
      if (i) {
        diag[i] += h / dz * right[i - 1];
        lower[i] = -h / dz * left[i - 1];
      }
      if (i + 1 < N) {
        diag[i] += h / dz * left[i];
        upper[i] = -h / dz * right[i];
      }
    }
    for (std::size_t i = 1; i < N; ++i) {
      const double w = lower[i] / diag[i - 1];
      diag[i] -= w * upper[i - 1];
      rhs[i] -= w * rhs[i - 1];
    }
    n[N - 1] = rhs[N - 1] / diag[N - 1];
    for (std::size_t i = N - 1; i-- > 0;)
      n[i] = (rhs[i] - upper[i] * n[i + 1]) / diag[i];
    for (double v : n)
      if (!(v >= 0) || !std::isfinite(v))
        throw std::runtime_error("vertical positivity failure");
    t += h;
  }
  return n;
}
GasState DiskField::sample(Vec3 p, double t) const {
  using namespace dust::cgs;
  if (!std::isfinite(t))
    throw std::invalid_argument("invalid field time");
  const double R = std::hypot(p[0], p[1]), r = R / au;
  pos(R);
  const auto l = disk_.local(r, p[2] / au);
  const double phi =
      std::sqrt(GM_sun * disk_.params().mstar / R * (1 - l.beta));
  const double c = p[0] / R, s = p[1] / R;
  GasState g{l.rho,
             l.T,
             {l.ur * c - phi * s, l.ur * s + phi * c, 0},
             {disk_.Br(r) * c, disk_.Br(r) * s, disk_.Bz(r)}};
  valid(g);
  return g;
}
void SnapshotField::validate() const {
  for (const auto *axis : {&x_cm, &y_cm, &z_cm, &times_s}) {
    if (axis->empty() || (axis != &times_s && axis->size() < 2))
      throw std::invalid_argument("snapshot axes too short");
    for (std::size_t i = 0; i < axis->size(); ++i)
      if (!std::isfinite((*axis)[i]) || (i && !((*axis)[i] > (*axis)[i - 1])))
        throw std::invalid_argument("snapshot axes must strictly increase");
  }
  if (states.size() != x_cm.size() * y_cm.size() * z_cm.size() * times_s.size())
    throw std::invalid_argument("snapshot shape mismatch");
  for (const auto &s : states)
    valid(s);
}
GasState SnapshotField::sample(Vec3 p, double t) const {
  // Call validate once after constructing/loading; sample does not scan arrays.
  const std::array<const std::vector<double> *, 4> axes{&x_cm, &y_cm, &z_cm,
                                                        &times_s};
  std::array<std::size_t, 4> lo{}, hi{};
  std::array<double, 4> w{};
  for (int k = 0; k < 4; ++k) {
    const auto &a = *axes[k];
    if (a.empty() || (k < 3 && a.size() < 2))
      throw std::invalid_argument("uninitialized snapshot field");
    double q = k < 3 ? p[k] : t;
    if (!std::isfinite(q))
      throw std::invalid_argument("nonfinite sample coordinate");
    if (k < 3 && periodic[k]) {
      const double L = a.back() - a.front();
      q = a.front() + std::fmod(std::fmod(q - a.front(), L) + L, L);
    }
    if (k == 3 && a.size() == 1) {
      lo[k] = hi[k] = 0;
      continue;
    }
    if (q < a.front() || q > a.back()) {
      if (k == 3)
        throw std::domain_error("snapshot time outside sequence");
      throw std::out_of_range("position outside snapshot");
    }
    const auto it = std::upper_bound(a.begin(), a.end(), q);
    hi[k] =
        it == a.end() ? a.size() - 1 : static_cast<std::size_t>(it - a.begin());
    lo[k] = hi[k] - 1;
    w[k] = (q - a[lo[k]]) / (a[hi[k]] - a[lo[k]]);
  }
  GasState out{};
  for (int mask = 0; mask < 16; ++mask) {
    std::array<std::size_t, 4> index{};
    double weight = 1;
    for (int k = 0; k < 4; ++k) {
      const bool high = (mask & (1 << k)) != 0;
      index[k] = high ? hi[k] : lo[k];
      weight *= high ? w[k] : 1 - w[k];
    }
    if (weight == 0)
      continue;
    const auto flat =
        ((index[3] * z_cm.size() + index[2]) * y_cm.size() + index[1]) *
            x_cm.size() +
        index[0];
    if (flat >= states.size())
      throw std::invalid_argument("snapshot shape mismatch during sampling");
    const auto &s = states[flat];
    out.rho_gcc += weight * s.rho_gcc;
    out.temperature_K += weight * s.temperature_K;
    for (int k = 0; k < 3; ++k) {
      out.velocity_cms[k] += weight * s.velocity_cms[k];
      out.B_G[k] += weight * s.B_G[k];
    }
  }
  valid(out);
  return out;
}
SnapshotField SnapshotField::load(const std::string &path) {
  std::ifstream f(path);
  std::string magic;
  std::size_t nx = 0, ny = 0, nz = 0, nt = 0;
  if (!(f >> magic >> nx >> ny >> nz >> nt) ||
      magic != "DPD_CARTESIAN_CGS_V1" || nx < 2 || ny < 2 || nz < 2 || nt < 1 ||
      nx > 10000 || ny > 10000 || nz > 10000 || nt > 10000 ||
      static_cast<double>(nx) * static_cast<double>(ny) *
              static_cast<double>(nz) * static_cast<double>(nt) >
          1e7)
    throw std::invalid_argument("invalid Cartesian CGS snapshot header");
  SnapshotField out;
  out.x_cm.resize(nx);
  out.y_cm.resize(ny);
  out.z_cm.resize(nz);
  out.times_s.resize(nt);
  for (auto *axis : {&out.x_cm, &out.y_cm, &out.z_cm, &out.times_s})
    for (auto &v : *axis)
      if (!(f >> v))
        throw std::invalid_argument("short snapshot axis");
  out.states.resize(nx * ny * nz * nt);
  for (auto &s : out.states) {
    if (!(f >> s.rho_gcc >> s.temperature_K))
      throw std::invalid_argument("short snapshot state");
    for (auto &v : s.velocity_cms)
      if (!(f >> v))
        throw std::invalid_argument("short snapshot velocity");
    for (auto &v : s.B_G)
      if (!(f >> v))
        throw std::invalid_argument("short snapshot field");
  }
  std::string extra;
  if (f >> extra)
    throw std::invalid_argument("extra snapshot data");
  out.validate();
  return out;
}
EnsembleBudget transport(std::vector<Particle> &particles,
                         const GasField &field, double t0, double end,
                         double dt, Vec3 acc) {
  using namespace dust::cgs;
  pos(dt);
  if (!std::isfinite(t0) || !std::isfinite(end) || end < t0)
    throw std::invalid_argument("invalid transport times");
  for (double a : acc)
    if (!std::isfinite(a))
      throw std::invalid_argument("invalid acceleration");
  for (const auto &p : particles) {
    pos(p.radius_cm);
    pos(p.density_gcc);
    pos(p.weight_g);
    for (int k = 0; k < 3; ++k)
      if (!std::isfinite(p.position_cm[k]) || !std::isfinite(p.velocity_cms[k]))
        throw std::invalid_argument("invalid particle");
  }
  if (const auto *snapshots = dynamic_cast<const SnapshotField *>(&field)) {
    snapshots->validate();
    if (snapshots->times_s.size() > 1 &&
        (t0 < snapshots->times_s.front() || end > snapshots->times_s.back()))
      throw std::domain_error("transport interval outside snapshot times");
  }
  EnsembleBudget out;
  double t = t0;
  while (t < end) {
    const double h = std::min(dt, end - t);
    if (!(t + h > t))
      throw std::runtime_error("particle time resolution lost");
    for (auto &p : particles)
      if (p.active) {
        try {
          // Midpoint predictor includes exact initial local drag relaxation.
          const auto g0 = field.sample(p.position_cm, t);
          valid(g0);
          const double tau0 =
              p.density_gcc * p.radius_cm /
              (g0.rho_gcc *
               std::sqrt(8 * k_B * g0.temperature_K / (pi * 2.3 * m_p)));
          const double mean_free_path = 2.3 * m_p / (g0.rho_gcc * 2e-15);
          if (p.radius_cm >= 1.5 * mean_free_path)
            throw std::domain_error(
                "snapshot transport requires Epstein grain size");
          double relative2 = 0;
          for (int k = 0; k < 3; ++k)
            relative2 += std::pow(p.velocity_cms[k] - g0.velocity_cms[k], 2);
          if (relative2 > k_B * g0.temperature_K / (2.3 * m_p))
            throw std::domain_error(
                "snapshot transport requires subsonic drift");
          Vec3 mid{};
          for (int k = 0; k < 3; ++k) {
            const double eq = g0.velocity_cms[k] + tau0 * acc[k];
            mid[k] = p.position_cm[k] +
                     relaxed_displacement(p.velocity_cms[k], eq, h / 2, tau0);
          }
          const auto g = field.sample(mid, t + h / 2);
          valid(g);
          const double tau = p.density_gcc * p.radius_cm /
                             (g.rho_gcc * std::sqrt(8 * k_B * g.temperature_K /
                                                    (pi * 2.3 * m_p)));
          for (int k = 0; k < 3; ++k) {
            const double eq = g.velocity_cms[k] + tau * acc[k],
                         old = p.velocity_cms[k];
            p.velocity_cms[k] = relaxed_velocity(old, eq, h, tau);
            p.position_cm[k] += relaxed_displacement(old, eq, h, tau);
            if (!std::isfinite(p.velocity_cms[k]) ||
                !std::isfinite(p.position_cm[k]))
              throw std::runtime_error("nonfinite particle update");
          }
          (void)field.sample(p.position_cm, t + h);
        } catch (const std::out_of_range &) {
          p.active = false;
        }
      }
    t += h;
    ++out.steps;
  }
  for (const auto &p : particles)
    (p.active ? out.active_mass_g : out.escaped_mass_g) += p.weight_g;
  return out;
}
} // namespace dpd::research
