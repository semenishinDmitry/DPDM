// Independent audit regressions: demonstrate defects before their correction.
#include "dpd/dust/constants.hpp"
#include "dpd/dust/traps.hpp"
#include "dpd/research/chemistry.hpp"
#include "dpd/research/coagulation.hpp"
#include "dpd/research/transport.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
using namespace dpd;
using namespace dpd::research;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

TEST_CASE("audit: weak-field ambipolar coefficient retains its quadratic limit",
          "[audit][chemistry]") {
  using namespace dust::cgs;
  const std::vector<ChargedSpecies> sp{{1, -1, m_e, 10}, {1, 1, 29 * amu, 1}};
  const double B = 1e-18;
  const auto d = diffusivities(sp, B);
  const double be = e_esu * B / (m_e * c_light * 10),
               bi = e_esu * B / (29 * amu * c_light);
  CHECK_THAT(d.ambipolar_cm2_s, WithinRel(d.ohmic_cm2_s * be * bi, 1e-12));
  CHECK_THAT(d.hall_cm2_s, WithinRel(d.ohmic_cm2_s * (be - bi), 1e-12));
}
TEST_CASE("audit: stiff drag retains a small nonzero terminal velocity",
          "[audit][transport]") {
  using namespace dust::cgs;
  struct Field final : GasField {
    GasState sample(Vec3, double) const override {
      return {1e-12, 100, {1e-20, 0, 0}, {0, 0, 0}};
    }
  } field;
  const double tau = 0.01, a = tau * 1e-12 *
                               std::sqrt(8 * k_B * 100 / (pi * 2.3 * m_p)) / 3;
  std::vector<Particle> p{{{0, 0, 0}, {10, 0, 0}, a, 3, 1}};
  (void)transport(p, field, 0, 1, 1);
  CHECK_THAT(p[0].velocity_cms[0], WithinRel(1e-20, 1e-12));
}
TEST_CASE("audit: weak drag displacement avoids cancellation",
          "[audit][transport]") {
  using namespace dust::cgs;
  struct Field final : GasField {
    GasState sample(Vec3, double) const override {
      return {1e-12, 100, {1, 0, 0}, {0, 0, 0}};
    }
  } field;
  const double tau = 100,
               a = tau * 1e-12 * std::sqrt(8 * k_B * 100 / (pi * 2.3 * m_p)) /
                   3,
               h = 1e-8;
  std::vector<Particle> p{{{0, 0, 0}, {0, 0, 0}, a, 3, 1}};
  (void)transport(p, field, 0, h, h);
  CHECK_THAT(p[0].position_cm[0],
             WithinRel(h * h / (2 * tau) * (1 - h / (3 * tau)), 1e-12));
}
TEST_CASE("audit: malformed snapshot is not counted as escaped dust",
          "[audit][transport]") {
  SnapshotField f;
  f.x_cm = {0, 1};
  f.y_cm = {0, 1};
  f.z_cm = {0, 1};
  f.times_s = {0};
  f.states.assign(7, GasState{1e-12, 100, {0, 0, 0}, {0, 0, 0}});
  std::vector<Particle> p{{{0.5, 0.5, 0.5}, {0, 0, 0}, 1e-3, 3, 1}};
  CHECK_THROWS_AS(transport(p, f, 0, 1, 1), std::invalid_argument);
  CHECK(p[0].active);
}
TEST_CASE("audit: wide mass ranges permit a catalytic large bin",
          "[audit][coagulation]") {
  Population p{{1, 1e20, 2e20}, {1, 1, 0}, 0};
  const auto K = [](std::size_t i, std::size_t j) {
    return (i == 0 && j == 1) || (i == 1 && j == 0) ? 1.0 : 0.0;
  };
  REQUIRE_NOTHROW(coagulate(p, K, 1, 0.01));
  CHECK_THAT(p.number_cm3[0], WithinRel(std::exp(-1.0), 1e-12));
}
TEST_CASE("audit: a single SDE output has nonzero measured height and "
          "independent-path error",
          "[audit][settling]") {
  dust::DiffusionRunConfig c;
  c.n_paths = 1000;
  c.n_out = 1;
  c.seed = 17;
  const auto r = dust::run_vertical_diffusion({}, {}, c);
  REQUIRE(ode::is_success(r.status));
  double mean = 0;
  for (double z : r.z_final_au)
    mean += z * z / 1000;
  double var = 0;
  for (double z : r.z_final_au)
    var += std::pow(z * z - mean, 2) / (1000 * 999);
  CHECK_THAT(r.Hd_simulated_au, WithinRel(std::sqrt(mean), 1e-12));
  CHECK_THAT(r.Hd_stat_error_au,
             WithinRel(std::sqrt(var) / (2 * std::sqrt(mean)), 1e-12));
}
TEST_CASE(
    "audit: neutral stationary-drift formula rejects active Lorentz dynamics",
    "[audit][traps]") {
  dust::DiskParams d;
  d.field.B0_G = 1;
  dust::GrainParams g;
  g.charge = dust::ChargeModel::OML;
  CHECK_THROWS_AS(dust::stationary_vr_cms(dust::DustModel(d, g), 10, 1e-4),
                  std::invalid_argument);
}
TEST_CASE("audit: permanent dipole orbital and spin torques balance",
          "[audit][dipoles]") {
  const Vec3 r{2, 3, 4};
  const auto p = dipole_pair(r, {0.3, 0.7, 0.2}, {-0.1, 0.5, 0.8});
  const Vec3 orbital{r[1] * p.force_dyn[2] - r[2] * p.force_dyn[1],
                     r[2] * p.force_dyn[0] - r[0] * p.force_dyn[2],
                     r[0] * p.force_dyn[1] - r[1] * p.force_dyn[0]};
  for (int k = 0; k < 3; ++k)
    CHECK_THAT(orbital[k] + p.torque1_erg[k] + p.torque2_erg[k],
               WithinAbs(0, 1e-15));
}

TEST_CASE(
    "audit: SDE reports unrepresentable time increments instead of hanging",
    "[audit][sde]") {
  struct Constant final : ode::SdeSystem {
    ode::Index size() const override { return 1; }
    void drift(double, std::span<const double>,
               std::span<double> f) const override {
      f[0] = 0;
    }
    void diffusion(double, std::span<const double>,
                   std::span<double> g) const override {
      g[0] = 0;
    }
  } system;
  ode::SdeOptions o;
  o.n_paths = 1;
  o.threads = 1;
  o.dt = 1;
  o.t_out = {std::nextafter(1e20, INFINITY)};
  const auto result = ode::simulate(system, 1e20, std::vector<double>{0}, o);
  CHECK(result.status == ode::Status::TimeResolutionLost);
  CHECK(result.n_failed_paths == 1);
}
TEST_CASE(
    "audit: uniform acceleration has exact drag velocity and displacement",
    "[audit][transport]") {
  using namespace dust::cgs;
  struct Uniform final : GasField {
    GasState sample(Vec3, double) const override {
      return {1e-12, 100, {0, 0, 0}, {0, 0, 0}};
    }
  } field;
  const double tau = .2, a = tau * 1e-12 *
                             std::sqrt(8 * k_B * 100 / (pi * 2.3 * m_p)) / 3;
  std::vector<Particle> p{{{0, 0, 0}, {0, 0, 0}, a, 3, 1}};
  (void)transport(p, field, 0, 1, .1, {2, 0, 0});
  CHECK_THAT(p[0].velocity_cms[0], WithinRel(.4 * (1 - std::exp(-5)), 1e-12));
  CHECK_THAT(p[0].position_cm[0],
             WithinRel(.4 * (1 - .2 * (1 - std::exp(-5))), 1e-12));
}

TEST_CASE("audit: cached fixed-radius drag matches the full disk query", "[audit][settling]") {
    const dust::DustModel m({},{});
    for(double size:{.001,1.,100.}) {
        const dust::VerticalDiffusion d(m,10,size,1e-4);
        for(double z:{0.,d.H(),2*d.H()}) {
            const double expected=m.drag(10,z,size).tau/m.units().t0_s*m.v_kepler(10)/10;
            CHECK_THAT(d.St(z),WithinRel(expected,1e-13));
        }
    }
}

TEST_CASE("audit: stationary quadrature resolves an arbitrarily thin valid layer", "[audit][settling]") {
    const dust::DustModel model({},{});
    const double alpha=1e-14;
    const dust::VerticalDiffusion d(model,100,.01,alpha);
    const double s=d.St(0),reference=d.H()*std::sqrt(alpha/(alpha+s*(1+s*s)));
    CHECK(d.stationary_Hd()>0);
    CHECK_THAT(d.stationary_Hd(),WithinRel(reference,1e-8));
}
