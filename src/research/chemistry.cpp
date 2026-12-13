#include "dpd/research/chemistry.hpp"
#include "dpd/dust/constants.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
namespace dpd::research {
namespace {
void pos(double v) {
  if (!(v > 0) || !std::isfinite(v))
    throw std::invalid_argument("chemistry needs finite positive inputs");
}
} // namespace
ChemistryState chemical_equilibrium(const ChemistryInput &p) {
  using namespace dust::cgs;
  pos(p.neutral_cm3);
  pos(p.temperature_K);
  pos(p.ionization_s);
  pos(p.recombination_cm3_s);
  pos(p.ion_mass_amu);
  const double S = p.neutral_cm3 * p.ionization_s,
               alpha = p.recombination_cm3_s;
  const double ve = std::sqrt(8 * k_B * p.temperature_K / (pi * m_e));
  const double vi =
      std::sqrt(8 * k_B * p.temperature_K / (pi * p.ion_mass_amu * amu));
  double cap = 0, area = 0;
  for (auto g : p.grains) {
    pos(g.radius_cm);
    pos(g.density_gcc);
    if (!(g.number_cm3 >= 0) || !std::isfinite(g.number_cm3))
      throw std::invalid_argument("negative grain density");
    cap += g.number_cm3 * g.radius_cm * k_B * p.temperature_K / (e_esu * e_esu);
    area += g.number_cm3 * pi * g.radius_cm * g.radius_cm;
  }
  auto state = [&](double x) {
    const double Q = cap * x, Ke = area * ve * std::exp(-x),
                 Ki = area * vi * (1 + x);
    const double L = alpha * Q + Ke;
    const double ne = 2 * S / (L + std::hypot(L, 2 * std::sqrt(alpha * S)));
    const double ni = ne + Q;
    return std::array<double, 4>{ne, ni, ne * Ke - ni * Ki, Ke};
  };
  ChemistryState o;
  if (area == 0) {
    o.electrons_cm3 = o.ions_cm3 = std::sqrt(S / alpha);
    o.charge_number.assign(p.grains.size(), 0);
    return o;
  }
  double lo = 0, hi = 1;
  while (ve * std::exp(-hi) > vi * (1 + hi))
    hi *= 2;
  for (int k = 0; k < 100; ++k) {
    const double mid = (lo + hi) / 2;
    if (state(mid)[2] > 0)
      lo = mid;
    else
      hi = mid;
    o.iterations = k + 1;
  }
  const double x = (lo + hi) / 2;
  const auto s = state(x);
  o.electrons_cm3 = s[0];
  o.ions_cm3 = s[1];
  o.potential = -x;
  double charge = o.ions_cm3 - o.electrons_cm3;
  for (auto g : p.grains) {
    const double Z = -x * g.radius_cm * k_B * p.temperature_K / (e_esu * e_esu);
    o.charge_number.push_back(Z);
    charge += Z * g.number_cm3;
  }
  o.neutrality_relative = std::abs(charge) / o.ions_cm3;
  o.balance_relative = std::max(
      std::abs(s[2]) / S, std::abs(alpha * s[0] * s[1] + s[0] * s[3] - S) / S);
  if (!std::isfinite(o.balance_relative) || o.balance_relative > 1e-8 ||
      o.neutrality_relative > 1e-8)
    throw std::runtime_error("chemical equilibrium residual failed");
  return o;
}
std::vector<ChargedSpecies> chemical_species(const ChemistryInput &p,
                                             const ChemistryState &s) {
  using namespace dust::cgs;
  // Electron rate: 8.28e-10 sqrt(T) cm^3/s; molecular ion: 1.6e-9 cm^3/s
  // times neutral/(ion+neutral) mass factor. Grain rate: Epstein momentum drag.
  std::vector<ChargedSpecies> out{
      {s.electrons_cm3, -1, m_e,
       p.neutral_cm3 * 8.28e-10 * std::sqrt(p.temperature_K)},
      {s.ions_cm3, 1, p.ion_mass_amu * amu,
       p.neutral_cm3 * 1.6e-9 * 2.3 / (p.ion_mass_amu + 2.3)}};
  for (std::size_t i = 0; i < p.grains.size(); ++i) {
    auto g = p.grains[i];
    const double mass =
        4 * pi * g.radius_cm * g.radius_cm * g.radius_cm * g.density_gcc / 3;
    const double rho = p.neutral_cm3 * 2.3 * amu;
    const double nu = rho *
                      std::sqrt(8 * k_B * p.temperature_K / (pi * 2.3 * amu)) /
                      (g.density_gcc * g.radius_cm);
    out.push_back({g.number_cm3, s.charge_number.at(i), mass, nu});
  }
  return out;
}
Diffusivities diffusivities(const std::vector<ChargedSpecies> &sp, double B) {
  using namespace dust::cgs;
  if (!(B >= 0) || !std::isfinite(B))
    throw std::invalid_argument("B must be finite magnitude");
  double O = 0, P = 0, H = 0, mean_real = 0, mean_imag = 0, variance = 0;
  for (auto s : sp) {
    pos(s.mass_g);
    pos(s.collision_s);
    if (!(s.number_cm3 >= 0) || !std::isfinite(s.number_cm3) ||
        !std::isfinite(s.charge_number))
      throw std::invalid_argument("invalid charged species");
    const double q = s.charge_number * e_esu,
                 b = q * B / (s.mass_g * c_light * s.collision_s);
    const double sig = s.number_cm3 * q * q / (s.mass_g * s.collision_s);
    if (!std::isfinite(b) || !std::isfinite(sig))
      throw std::domain_error("conductivity input scale overflow");
    const double inv = std::abs(b) > 1 ? 1 / b : 0;
    const double real =
        std::abs(b) > 1 ? inv * inv / (1 + inv * inv) : 1 / (1 + b * b);
    const double imag =
        std::abs(b) > 1 ? -inv / (1 + inv * inv) : -b / (1 + b * b);
    const double total = O + sig;
    if (sig > 0) {
      const double dr = real - mean_real, di = imag - mean_imag;
      variance += O * (sig / total) * (dr * dr + di * di);
      mean_real += sig / total * dr;
      mean_imag += sig / total * di;
    }
    O = total;
    P += sig * real;
    H += sig * imag;
  }
  pos(O);
  pos(P);
  const double fac = c_light * c_light / (4 * pi), den = H * H + P * P;
  // Weighted complex variance: O*P-(P^2+H^2)=O*variance.
  // This avoids subtracting nearly identical resistivities at small B.
  const double amb = fac * variance / den;
  if (amb < 0 || !std::isfinite(amb))
    throw std::runtime_error("invalid conductivity tensor");
  return {fac / O, fac * H / den, amb};
}
void ohmic_diffuse(std::vector<double> &B, const std::vector<double> &eta,
                   double dx, double duration) {
  pos(dx);
  if (B.size() < 3 || eta.size() != B.size() || !(duration >= 0) ||
      !std::isfinite(duration))
    throw std::invalid_argument("diffusion dimensions/time");
  double maxeta = 0;
  for (std::size_t i = 0; i < B.size(); ++i) {
    if (!std::isfinite(B[i]) || !(eta[i] >= 0) || !std::isfinite(eta[i]))
      throw std::invalid_argument("invalid diffusion state");
    maxeta = std::max(maxeta, eta[i]);
  }
  if (maxeta == 0)
    return;
  std::vector<double> flux(B.size()), next(B.size());
  double t = 0;
  while (t < duration) {
    const double dt = std::min(duration - t, 0.45 * dx * dx / maxeta);
    if (!(t + dt > t))
      throw std::runtime_error("diffusion time resolution lost");
    for (std::size_t i = 0; i < B.size(); ++i) {
      const auto j = (i + 1) % B.size();
      flux[i] = 0.5 * (eta[i] + eta[j]) * (B[j] - B[i]) / dx;
    }
    for (std::size_t i = 0; i < B.size(); ++i)
      next[i] =
          B[i] + dt / dx * (flux[i] - flux[(i + B.size() - 1) % B.size()]);
    B.swap(next);
    t += dt;
  }
}
} // namespace dpd::research
