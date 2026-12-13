#include "dpd/dust/constants.hpp"
#include "dpd/dust/traps.hpp"
#include "dpd/research/chemistry.hpp"
#include "dpd/research/coagulation.hpp"
#include "dpd/research/transport.hpp"
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>
using namespace dpd;
using namespace dpd::research;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("CGS permanent dipoles have signed energies forces and torques",
          "[research][dipole]") {
  const auto aligned = dipole_pair({0, 0, 2}, {0, 0, 3}, {0, 0, 5});
  CHECK_THAT(aligned.energy_erg, WithinRel(-30.0 / 8, 1e-14));
  CHECK_THAT(aligned.force_dyn[2], WithinRel(-90.0 / 16, 1e-14));
  CHECK(dipole_pair({0, 0, 2}, {3, 0, 0}, {5, 0, 0}).force_dyn[2] > 0);
  const Vec3 r{2, 3, 4}, a{0.3, 0.7, 0.2}, b{-0.1, 0.5, 0.8};
  const auto pair = dipole_pair(r, a, b);
  const auto swapped = dipole_pair({-2, -3, -4}, b, a);
  CHECK_THAT(pair.energy_erg, WithinRel(swapped.energy_erg, 1e-14));
  for (int k = 0; k < 3; ++k) {
    auto plus = r, minus = r;
    plus[k] += 1e-5;
    minus[k] -= 1e-5;
    const double force = -(dipole_pair(plus, a, b).energy_erg -
                           dipole_pair(minus, a, b).energy_erg) /
                         2e-5;
    CHECK_THAT(pair.force_dyn[k], WithinRel(force, 1e-8));
    CHECK_THAT(pair.force_dyn[k], WithinAbs(-swapped.force_dyn[k], 1e-15));
  }
  CHECK(dipole_pair({0, 0, 1}, {0, 0, 0}, b).energy_erg == 0);
  CHECK_THROWS(dipole_pair({0, 0, 0}, a, b));
}
TEST_CASE("material limits and central magnetic focusing",
          "[research][dipole]") {
  MagneticMaterial material{MomentModel::Nonmagnetic, 1, 1, 100, 1000};
  CHECK(material.moment(1, 10) == 0);
  material.model = MomentModel::Linear;
  CHECK_THAT(material.moment(1, 2),
             WithinRel(2 * material.moment(1, 1), 1e-14));
  material.model = MomentModel::Saturating;
  CHECK(material.moment(1, 1e9) <= 4 * dust::cgs::pi / 3 * 1000);
  CHECK_THAT(focused_kernel(1, 2, 3, 4, 0, 0, 5),
             WithinRel(dust::cgs::pi * 9 * 5, 1e-14));
  CHECK(focused_kernel(1, 2, 3, 4, 1, 2, 5) >
        focused_kernel(1, 2, 3, 4, 0, 0, 5));
  CHECK_THAT(focused_kernel(1, 2, 3, 4, 1, 2, 5),
             WithinRel(focused_kernel(2, 1, 4, 3, 2, 1, 5), 1e-14));
  CHECK(focused_kernel(1, 2, 3, 4, 1, 2, 5, 1, 4) == 0);
  // Critical centrifugal barrier r_c=(C/(mu v^2))^(1/3), b_c^2=3 r_c^2.
  CHECK_THAT(focused_kernel(1, 1, 2, 2, 100, 100, 1),
             WithinRel(dust::cgs::pi * 3 * std::pow(20000.0, 2.0 / 3), 1e-14));
}
namespace {
Population population(double q, std::size_t bins) {
  Population p;
  p.mass_g.resize(bins);
  p.number_cm3.assign(bins, 0);
  p.number_cm3[0] = 1;
  for (std::size_t i = 0; i < bins; ++i)
    p.mass_g[i] = std::pow(q, static_cast<double>(i));
  return p;
}
} // namespace
TEST_CASE(
    "fixed pivot coagulation conserves mass and constant kernel number law",
    "[research][coagulation]") {
  const auto K = [](std::size_t, std::size_t) { return 1.0; };
  for (double q : {2.0, 1.5, 1.25}) {
    auto p = population(q, 100);
    coagulate(p, K, 2, 0.002);
    CHECK_THAT(p.total_mass(), WithinRel(1, 2e-13));
    const double n =
        std::accumulate(p.number_cm3.begin(), p.number_cm3.end(), 0.0);
    CHECK_THAT(n, WithinAbs(0.5, 0.0006)); // exact N=N0/(1+KN0 t/2)
    for (double v : p.number_cm3)
      CHECK(v >= 0);
  }
  auto p = population(2, 3);
  coagulate(p, K, 10);
  CHECK(p.overflow_mass_gcc > 0);
  CHECK_THAT(p.total_mass(), WithinRel(1, 2e-13));
  const auto before = p.number_cm3;
  coagulate(p, [](std::size_t, std::size_t) { return 0.0; }, 10);
  CHECK(p.number_cm3 == before);
}
TEST_CASE("coagulation time and mass grid refinement converge to constant "
          "kernel distribution",
          "[research][convergence]") {
  auto error = [](double q, double step) {
    auto p = population(q, 100);
    coagulate(p, [](std::size_t, std::size_t) { return 1.0; }, 1, step);
    double m2 = 0;
    for (std::size_t i = 0; i < p.mass_g.size(); ++i)
      m2 += p.number_cm3[i] * p.mass_g[i] * p.mass_g[i];
    return std::abs(m2 - 2); // exact dM2/dt=K M1^2, M2(0)=1
  };
  CHECK(error(1.25, 0.001) < error(2, 0.001));
  auto nerror = [](double fraction) {
    auto p = population(2, 50);
    coagulate(p, [](std::size_t, std::size_t) { return 1.0; }, 1, fraction);
    return std::abs(
        std::accumulate(p.number_cm3.begin(), p.number_cm3.end(), 0.0) -
        2.0 / 3);
  };
  CHECK(nerror(0.005) < nerror(0.05) / 5);
}
TEST_CASE(
    "depleted mean charge chemistry balances ions electrons and grain currents",
    "[research][chemistry]") {
  ChemistryInput in;
  const auto free = chemical_equilibrium(in);
  CHECK_THAT(free.electrons_cm3,
             WithinRel(std::sqrt(in.neutral_cm3 * in.ionization_s /
                                 in.recombination_cm3_s),
                       1e-14));
  double previous = free.electrons_cm3;
  for (double nd : {0.01, 1.0, 100.0}) {
    in.grains = {{1e-5, nd, 3}, {2e-5, nd / 8, 3}};
    const auto s = chemical_equilibrium(in);
    CHECK(s.electrons_cm3 > 0);
    CHECK(s.ions_cm3 > s.electrons_cm3);
    CHECK(s.electrons_cm3 < previous);
    CHECK(s.potential < 0);
    CHECK(s.neutrality_relative < 1e-12);
    CHECK(s.balance_relative < 1e-12);
    previous = s.electrons_cm3;
  }
  in.grains[0].number_cm3 = -1;
  CHECK_THROWS(chemical_equilibrium(in));
  ChemistryInput large;
  large.grains = {{1e-3, 1e-12 / (4 * dust::cgs::pi * 3 * 1e-9 / 3), 3}};
  const auto charged = chemical_equilibrium(large);
  CHECK(std::abs(charged.charge_number[0]) > 100);
  CHECK(charged.electrons_cm3 < free.electrons_cm3);
  CHECK(charged.balance_relative < 1e-12);
}
TEST_CASE("conductivity tensor has analytic Ohmic and Hall limits",
          "[research][chemistry]") {
  using namespace dust::cgs;
  const std::vector<ChargedSpecies> species{{1, -1, m_e, 10},
                                            {1, 1, 29 * amu, 1}};
  const auto zero = diffusivities(species, 0);
  const double sigma = e_esu * e_esu * (1 / (m_e * 10) + 1 / (29 * amu));
  CHECK_THAT(zero.ohmic_cm2_s,
             WithinRel(c_light * c_light / (4 * pi * sigma), 1e-14));
  CHECK(zero.hall_cm2_s == 0);
  CHECK_THAT(zero.ambipolar_cm2_s, WithinAbs(0, 1e-10));
  const auto finite = diffusivities(species, 1e-5);
  CHECK(finite.hall_cm2_s > 0);
  CHECK(finite.ambipolar_cm2_s > 0);
  CHECK_THAT(finite.ohmic_cm2_s, WithinRel(zero.ohmic_cm2_s, 1e-14));
  CHECK(diffusivities(species, 1e-12).ambipolar_cm2_s <
        finite.ambipolar_cm2_s * 1e-10);
}
TEST_CASE(
    "periodic Ohmic diffusion converges to Fourier decay and dissipates energy",
    "[research][diffusion]") {
  auto error = [](std::size_t N) {
    using namespace dust::cgs;
    const double dx = 2 * pi / static_cast<double>(N);
    std::vector<double> b(N), eta(N, 0.3);
    for (std::size_t i = 0; i < N; ++i)
      b[i] = 1 + std::sin((static_cast<double>(i) + 0.5) * dx);
    ohmic_diffuse(b, eta, dx, 0.5);
    double err = 0, mean = 0, energy = 0;
    for (std::size_t i = 0; i < N; ++i) {
      const double exact =
          1 + std::exp(-0.15) * std::sin((static_cast<double>(i) + 0.5) * dx);
      err += std::pow(b[i] - exact, 2) / static_cast<double>(N);
      mean += b[i] / static_cast<double>(N);
      energy += b[i] * b[i] / static_cast<double>(N);
    }
    CHECK_THAT(mean, WithinAbs(1, 1e-13));
    CHECK(energy < 1.5);
    return std::sqrt(err);
  };
  CHECK(error(64) < error(32) / 3.5);
  std::vector<double> uniform(16, 1), eta(16);
  for (std::size_t i = 0; i < 16; ++i)
    eta[i] = static_cast<double>(i);
  ohmic_diffuse(uniform, eta, 1, 1);
  for (double v : uniform)
    CHECK(v == 1);
}
TEST_CASE(
    "finite volume settling independently agrees with stationary quadrature",
    "[research][settling]") {
  dust::DiskParams disk;
  dust::GrainParams grain;
  dust::DustModel m(disk, grain);
  dust::VerticalDiffusion s(m, 100, 0.01, 1e-4);
  const double Hd = s.stationary_Hd();
  auto error = [&](std::size_t N) {
    const double L = 6 * Hd, dz = 2 * L / static_cast<double>(N);
    std::vector<double> z(N), p(N, 1 / (2 * L));
    for (std::size_t i = 0; i < N; ++i)
      z[i] = -L + (static_cast<double>(i) + 0.5) * dz;
    p = vertical_density(s, z, p, 15 * s.relaxation_time(),
                         0.05 * s.relaxation_time());
    double mass = 0, second = 0;
    for (std::size_t i = 0; i < N; ++i) {
      CHECK(p[i] >= 0);
      mass += p[i] * dz;
      second += p[i] * dz * z[i] * z[i];
    }
    CHECK_THAT(mass, WithinAbs(1, 1e-12));
    return std::abs(std::sqrt(second) - Hd);
  };
  CHECK(error(160) < error(40) / 8);
  CHECK(error(160) / Hd < 0.001);
}
namespace {
SnapshotField affine_field() {
  SnapshotField f;
  f.x_cm = {0, 1};
  f.y_cm = {0, 1};
  f.z_cm = {0, 1};
  f.times_s = {0, 2};
  for (double t : f.times_s)
    for (double z : f.z_cm)
      for (double y : f.y_cm)
        for (double x : f.x_cm)
          f.states.push_back({1e-12 * (1 + x + 2 * y + 3 * z + 4 * t),
                              100,
                              {x + t, y, z},
                              {0, 0, 1}});
  f.validate();
  return f;
}
} // namespace
TEST_CASE("Cartesian snapshots interpolate affine space and time and reject "
          "invalid domains",
          "[research][snapshots]") {
  auto f = affine_field();
  const auto s = f.sample({0.3, 0.2, 0.1}, 0.5);
  CHECK_THAT(s.rho_gcc, WithinRel(4e-12, 1e-14));
  CHECK_THAT(s.velocity_cms[0], WithinRel(0.8, 1e-14));
  CHECK_THROWS_AS(f.sample({2, 0, 0}, 1), std::out_of_range);
  CHECK_THROWS_AS(f.sample({0, 0, 0}, 3), std::domain_error);
  f.periodic[0] = true;
  CHECK_THAT(f.sample({2.3, 0.2, 0.1}, 0.5).rho_gcc, WithinRel(4e-12, 1e-14));
  f.times_s = {2, 1};
  CHECK_THROWS(f.validate());
}
TEST_CASE("ensemble exact drag relaxation and active plus boundary mass budget",
          "[research][ensemble]") {
  struct Uniform final : GasField {
    GasState sample(Vec3, double) const override {
      return {1e-12, 100, {10, 0, 0}, {0, 0, 0}};
    }
  } field;
  using namespace dust::cgs;
  const double a = 1e-3,
               tau = 3 * a /
                     (1e-12 * std::sqrt(8 * k_B * 100 / (pi * 2.3 * m_p)));
  std::vector<Particle> p{{{0, 0, 0}, {0, 0, 0}, a, 3, 2}};
  const auto budget = transport(p, field, 0, 2 * tau, tau / 3);
  CHECK_THAT(p[0].velocity_cms[0], WithinRel(10 * (1 - std::exp(-2)), 1e-13));
  CHECK_THAT(p[0].position_cm[0],
             WithinRel(10 * tau * (1 + std::exp(-2)), 1e-13));
  CHECK(budget.active_mass_g == 2);
  CHECK(budget.escaped_mass_g == 0);
  auto f = affine_field();
  p = {{{0.9, 0.5, 0.5}, {10, 0, 0}, 1, 3, 7}};
  const auto escaped = transport(p, f, 0, 0.5, 0.01);
  CHECK(escaped.active_mass_g + escaped.escaped_mass_g == 7);
  CHECK(escaped.escaped_mass_g == 7);
}
TEST_CASE("CSV profile ingestion validates schema physical values and explicit "
          "boundaries",
          "[research][profiles]") {
  const auto path =
      std::filesystem::temp_directory_path() / "dpd_research_profile_test.csv";
  {
    std::ofstream f(path);
    f << "# synthetic "
         "fixture\nr_au,T_K,rho_gcc,ur_cms,H_au,Bz_G,Br_G\n1,100,1e-10,0,0.03,"
         "0,0\n2,50,1e-11,0,0.05,0,0\n4,25,1e-12,0,0.1,0,0\n";
  }
  auto t = dust::load_profile_table(path.string());
  CHECK(t.provenance.find("synthetic") != std::string::npos);
  dust::DiskParams p;
  p.model = dust::DiskModel::Tabulated;
  p.table = t;
  p.reject_extrapolation = true;
  const dust::Disk d(p);
  CHECK_THROWS(d.temperature(0.5));
  CHECK(d.temperature(1.5) <= 100);
  CHECK(d.temperature(1.5) >= 50);
  p.table.Br_G.pop_back();
  CHECK_THROWS(dust::Disk(p));
  {
    std::ofstream f(path);
    f << "r_au,T_K,rho_gcc,ur_cms,H_au,unexpected\n1,100,1,0,1,2\n";
  }
  CHECK_THROWS(dust::load_profile_table(path.string()));
  std::filesystem::remove(path);
}

TEST_CASE("induced external energy has half factor and derivative equals minus "
          "moment",
          "[research][dipole]") {
  MagneticMaterial m{MomentModel::Linear, 0.2, 1, 100, 1000};
  CHECK_THAT(m.external_energy_erg(1, 2), WithinRel(-m.moment(1, 2), 1e-14));
  for (auto model :
       {MomentModel::Linear, MomentModel::Permanent, MomentModel::Saturating}) {
    m.model = model;
    const double derivative =
        (m.external_energy_erg(1, 2.001) - m.external_energy_erg(1, 1.999)) /
        0.002;
    CHECK_THAT(-derivative, WithinRel(m.moment(1, 2), 1e-6));
  }
}
TEST_CASE(
    "snapshot and particle time refinements converge to driven drag reference",
    "[research][convergence][snapshots]") {
  // u(t)=sin(t), tau=0.2, v(0)=0: exact forced linear drag.
  using namespace dust::cgs;
  const double rho = 1e-12, T = 100, tau = 0.2;
  const double radius =
      tau * rho * std::sqrt(8 * k_B * T / (pi * 2.3 * m_p)) / 3;
  const double exact =
      (std::sin(1.0) - tau * std::cos(1.0) + tau * std::exp(-1 / tau)) /
      (1 + tau * tau);
  auto error = [&](int intervals, double step) {
    SnapshotField f;
    f.x_cm = {-10, 10};
    f.y_cm = {-10, 10};
    f.z_cm = {-10, 10};
    for (int j = 0; j <= intervals; ++j) {
      const double t = static_cast<double>(j) / intervals;
      f.times_s.push_back(t);
      for (int i = 0; i < 8; ++i)
        f.states.push_back({rho, T, {std::sin(t), 0, 0}, {0, 0, 0}});
    }
    f.validate();
    std::vector<Particle> p{{{0, 0, 0}, {0, 0, 0}, radius, 3, 1}};
    (void)transport(p, f, 0, 1, step);
    return std::abs(p[0].velocity_cms[0] - exact);
  };
  CHECK(error(40, 0.001) < error(10, 0.001) / 10);
  CHECK(error(1000, 0.01) < error(1000, 0.04) / 10);
}

#include "dpd/research/observations.hpp"
TEST_CASE(
    "observational upper limits remain bounds and propagate model uncertainty",
    "[research][observations]") {
  HeightConstraint o{
      "Oph 163131", "doi:10.3847/1538-4357/ac5fae", "inferred dust height", 100,
      0.5,          ConstraintKind::Upper};
  CHECK(bound_compatibility(o, 0.4, 0) == 1);
  CHECK(bound_compatibility(o, 0.6, 0) == 0);
  CHECK_THAT(bound_compatibility(o, 0.5, 0.1), WithinAbs(0.5, 1e-15));
  CHECK_THAT(bound_compatibility(o, 0.4, 0.1),
             WithinAbs(0.8413447460685429, 1e-14));
  o.kind = ConstraintKind::Lower;
  CHECK_THAT(bound_compatibility(o, 0.4, 0.1),
             WithinAbs(0.1586552539314571, 1e-14));
  o.kind = ConstraintKind::Measurement;
  CHECK_THROWS(bound_compatibility(o, 0.4, 0.1));
}

#include "dpd/numerics/pchip.hpp"
TEST_CASE("PCHIP preserves monotonicity and returns consistent derivatives",
          "[research][interpolation]") {
  const numerics::Pchip interp({0, 1, 2, 4}, {0, 1, 1.1, 5});
  double previous = -1;
  for (int i = 0; i <= 400; ++i) {
    const double x = static_cast<double>(i) / 100;
    const auto v = interp.evaluate(x);
    CHECK(v.value >= previous);
    previous = v.value;
  }
  for (double x : {0.3, 1.7, 3.2}) {
    const double h = 1e-5, fd = (interp.evaluate(x + h).value -
                                 interp.evaluate(x - h).value) /
                                (2 * h);
    CHECK_THAT(interp.evaluate(x).derivative, WithinRel(fd, 1e-8));
  }
  CHECK_THROWS(interp.evaluate(-1));
}
TEST_CASE(
    "cubic imported pressure and drift refinement preserve physical extrema",
    "[research][profiles][convergence]") {
  using namespace dust::cgs;
  auto make = [](int N) {
    dust::DiskParams p;
    p.model = dust::DiskModel::Tabulated;
    p.profile_cubic = true;
    p.reject_extrapolation = true;
    // Synthetic isothermal log pressure parabola, maximum at r=10 au.
    for (int i = 0; i <= N; ++i) {
      const double r = 5 * std::pow(4.0, static_cast<double>(i) / N),
                   q = std::log(r / 10);
      p.table.r_au.push_back(r);
      p.table.T_K.push_back(100);
      p.table.rho_gcc.push_back(1e-11 * std::exp(-q * q));
      p.table.H_au.push_back(0.3);
      p.table.ur_cms.push_back(-10);
    }
    return p;
  };
  auto p = make(40);
  dust::Disk disk(p);
  CHECK_THAT(disk.beta(10), WithinAbs(0, 1e-15));
  CHECK(disk.beta(9) < 0);
  CHECK(disk.beta(11) > 0);
  const double r = 9.3, h = 1e-5;
  const double dlnP = (std::log(disk.pressure_mid(r + h)) -
                       std::log(disk.pressure_mid(r - h))) /
                      (2 * h) * r;
  CHECK_THAT(
      disk.beta(r),
      WithinRel(-k_B * 100 / (2.3 * m_p) * dlnP / (GM_sun / (r * au)), 1e-7));
  dust::GrainParams g;
  const auto coarse = dust::drift_zeros(dust::DustModel(p, g), 1, 6, 18);
  const auto fine = dust::drift_zeros(dust::DustModel(make(160), g), 1, 6, 18);
  REQUIRE(coarse.size() == 1);
  REQUIRE(fine.size() == 1);
  CHECK(coarse[0].stable);
  CHECK(fine[0].stable);
  CHECK(std::abs(coarse[0].r_au - fine[0].r_au) < 0.02);
  // Reversing Br alone changes stress sign, reversing both B components does
  // not.
  p.model = dust::DiskModel::SelfConsistent;
  p.field.B0_G = 0.1;
  p.field.br_over_bz = 0.5;
  const double plus = dust::Disk(p).beta(10);
  p.field.br_over_bz = -0.5;
  const double minus = dust::Disk(p).beta(10);
  p.magnetic_tension = false;
  const double base = dust::Disk(p).beta(10);
  CHECK_THAT(plus - base, WithinRel(base - minus, 1e-12));
}

TEST_CASE(
    "transient finite volume settling agrees with independently sampled SDE",
    "[research][settling]") {
  dust::DiskParams disk;
  dust::GrainParams grain;
  const dust::DustModel model(disk, grain);
  const dust::VerticalDiffusion system(model, 100, 0.01, 1e-4);
  const double relax = system.relaxation_time(), L = 6 * system.stationary_Hd();
  const std::size_t N = 201;
  const double dz = 2 * L / static_cast<double>(N);
  std::vector<double> z(N), p(N, 0);
  for (std::size_t i = 0; i < N; ++i)
    z[i] = -L + (static_cast<double>(i) + 0.5) * dz;
  p[N / 2] = 1 / dz;
  p = vertical_density(system, z, p, 2 * relax, 0.005 * relax);
  double second = 0;
  for (std::size_t i = 0; i < N; ++i)
    second += z[i] * z[i] * p[i] * dz;
  dust::DiffusionRunConfig cfg;
  cfg.r_au = 100;
  cfg.a_cm = 0.01;
  cfg.alpha_turb = 1e-4;
  cfg.n_paths = 10000;
  cfg.seed = 4821;
  cfg.t_end_relax = 2;
  cfg.dt_relax = 0.005;
  const auto result = dust::run_vertical_diffusion(disk, grain, cfg);
  REQUIRE(ode::is_success(result.status));
  double m2 = 0, m4 = 0;
  for (double v : result.z_final_au) {
    m2 += v * v / 10000;
    m4 += v * v * v * v / 10000;
  }
  const double sigma = std::sqrt((m4 - m2 * m2) / 10000);
  CHECK(std::abs(m2 - second) < 4 * sigma + 0.01 * second);
}
