#include "dpd/research/experiments.hpp"
#include "dpd/dust/config.hpp"
#include "dpd/dust/constants.hpp"
#include "dpd/dust/run.hpp"
#include "dpd/dust/traps.hpp"
#include "dpd/research/chemistry.hpp"
#include "dpd/research/observations.hpp"
#include "dpd/research/transport.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <toml++/toml.hpp>

namespace dpd::research {
namespace {
namespace fs = std::filesystem;
using namespace dust::cgs;
std::ofstream output(const fs::path &p) {
  std::ofstream f(p);
  if (!f)
    throw std::runtime_error("cannot write " + p.string());
  f << std::setprecision(17);
  f.exceptions(std::ios::badbit | std::ios::failbit);
  return f;
}
std::string quoted(const std::string &s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\')
      o += '\\';
    if (c == '\n')
      o += "\\n";
    else if (c == '\r')
      o += "\\r";
    else
      o += c;
  }
  return o + '"';
}
struct Config {
  toml::table t;
  double number(const char *key, double fallback) const {
    const auto n = t["parameters"][key];
    if (!n)
      return fallback;
    const auto v = n.value<double>();
    if (!v || !std::isfinite(*v))
      throw std::invalid_argument(std::string("invalid parameter ") + key);
    return *v;
  }
  std::size_t count(const char *key, std::size_t fallback) const {
    const double v = number(key, static_cast<double>(fallback));
    if (v < 1 || v > 1e7 || std::floor(v) != v)
      throw std::invalid_argument(std::string("invalid count ") + key);
    return static_cast<std::size_t>(v);
  }
};
void validate_config(const Config &c, const std::string &module) {
  const std::map<std::string, std::vector<std::string>> allowed{
      {"traps", {"field_G", "br_over_bz", "r_min_au", "r_max_au", "seed"}},
      {"settling",
       {"r_au", "a_cm", "rho1_gcc", "cells", "paths", "seed", "dt_relax"}},
      {"coagulation",
       {"a_cm", "solid_density_gcc", "dust_density_gcc", "bins", "bin_ratio",
        "speed_cms", "field_G", "susceptibility_cgs", "saturation_emu_cm3",
        "remanence_emu_cm3", "moment_model", "bounce_above_cms", "duration_s",
        "outputs", "seed"}},
      {"snapshots",
       {"particles", "a_cm", "duration_s", "dt_s", "outputs", "seed"}},
      {"feedback",
       {"a_cm",
        "solid_density_gcc",
        "dust_density_gcc",
        "bins",
        "bin_ratio",
        "speed_cms",
        "field_G",
        "susceptibility_cgs",
        "saturation_emu_cm3",
        "remanence_emu_cm3",
        "moment_model",
        "bounce_above_cms",
        "duration_s",
        "outputs",
        "seed",
        "neutral_cm3",
        "temperature_K",
        "ionization_s",
        "length_cm",
        "cells",
        "magnetic_fraction"}}};
  for (const auto &[key, node] : c.t) {
    (void)node;
    if (key != "experiment" && key != "parameters")
      throw std::invalid_argument("unknown research section " +
                                  std::string(key.str()));
  }
  if (const auto *params = c.t["parameters"].as_table())
    for (const auto &[key, node] : *params) {
      (void)node;
      const auto &keys = allowed.at(module);
      if (std::find(keys.begin(), keys.end(), key.str()) == keys.end())
        throw std::invalid_argument("unknown research parameter " +
                                    std::string(key.str()));
    }
  if (const auto *experiment = c.t["experiment"].as_table())
    for (const auto &[key, node] : *experiment) {
      (void)node;
      if (key != "module" &&
          !((module == "traps" || module == "settling") &&
            key == "disk_config") &&
          !(module == "snapshots" && key == "snapshot_file"))
        throw std::invalid_argument("unknown experiment option " +
                                    std::string(key.str()));
    }
}
using Summary = std::map<std::string, double>;
void traps(const Config &c, const fs::path &root, const fs::path &dest,
           Summary &summary) {
  const auto path = c.t["experiment"]["disk_config"].value<std::string>();
  if (!path)
    throw std::invalid_argument("traps requires experiment.disk_config");
  const auto cfg = dust::load_config((root / *path).string());
  auto f = output(dest / "diagnostics.csv");
  f << "field_G,a_cm,r_au,stable,slope_cms_per_au,local_relaxation_yr\n";
  auto trajectory = output(dest / "trajectories.csv");
  trajectory << "field_G,a_cm,time_yr,r_au\n";
  auto captures = output(dest / "capture.csv");
  captures << "field_G,a_cm,initial_r_au,final_r_au,trapped\n";
  std::size_t stable = 0, captured = 0, total = 0;
  for (double field :
       {0.0, c.number("field_G", 0.5), 2 * c.number("field_G", 0.5)}) {
    auto d = cfg.disk;
    d.field.B0_G = field;
    d.field.br_over_bz = c.number("br_over_bz", 0.5);
    for (double a : {0.01, 0.1, 1.0, 10.0}) {
      const dust::DustModel m(d, cfg.grain);
      const auto zeros = dust::drift_zeros(m, a, c.number("r_min_au", 5),
                                           c.number("r_max_au", 20));
      if (a == 1.0)
        for (double initial : {8.0, 15.0}) {
          auto trial = cfg;
          trial.disk = d;
          trial.grain.a_init_cm = a;
          trial.grain.coagulation = false;
          trial.grain.sedimentation = false;
          trial.r_init_au = initial;
          const auto result = dust::run(trial, {}, true);
          if (!ode::is_success(result.summary.status))
            throw std::runtime_error("trap trajectory failed: " +
                                     result.summary.message);
          ++total;
          const double final_r =
              result.diag.empty() ? initial : result.diag.back().r_au;
          bool at_stable = false;
          for (auto equilibrium : zeros)
            if (equilibrium.stable &&
                std::abs(final_r / equilibrium.r_au - 1) < 0.01)
              at_stable = true;
          const bool capture = result.summary.trapped && at_stable;
          captured += capture ? 1u : 0u;
          captures << field << ',' << a << ',' << initial << ',' << final_r
                   << ',' << capture << '\n';
          if (initial == 15)
            for (const auto &point : result.diag)
              trajectory << field << ',' << a << ',' << point.t_yr << ','
                         << point.r_au << '\n';
        }
      for (auto z : zeros) {
        const double h = z.r_au * 1e-5;
        const double slope = (dust::stationary_vr_cms(m, z.r_au + h, a) -
                              dust::stationary_vr_cms(m, z.r_au - h, a)) /
                             (2 * h);
        f << field << ',' << a << ',' << z.r_au << ',' << z.stable << ','
          << slope << ',' << au / std::abs(slope) / year << '\n';
        stable += z.stable ? 1u : 0u;
      }
    }
  }
  // Preserve exact disk configuration and imported source as provenance.
  auto saved = output(dest / "disk_config.toml");
  saved << dust::to_toml(cfg);
  if (!cfg.disk.table_source.empty())
    fs::copy_file(cfg.disk.table_source, dest / "input_profile.csv");
  summary["capture_fraction_grid"] =
      static_cast<double>(captured) / static_cast<double>(total);
  summary["stable_equilibria"] = static_cast<double>(stable);
}
void settling(const Config &c, const fs::path &root, const fs::path &dest,
              Summary &summary) {
  dust::DiskParams d;
  dust::GrainParams g;
  const auto disk_config =
      c.t["experiment"]["disk_config"].value<std::string>();
  if (disk_config) {
    if (c.t["parameters"]["rho1_gcc"])
      throw std::invalid_argument("rho1_gcc cannot override an imported "
                                  "settling disk; edit its profile");
    d = dust::load_config((root / *disk_config).string()).disk;
    if (!d.table_source.empty())
      fs::copy_file(d.table_source, dest / "input_profile.csv");
  } else
    d.rho1 = c.number("rho1_gcc", 2.5e-10);
  const double r = c.number("r_au", 100), a = c.number("a_cm", 0.01);
  const HeightConstraint obs{"Oph 163131",
                             "https://doi.org/10.3847/1538-4357/ac5fae",
                             "radiative-transfer inferred dust height",
                             100,
                             0.5,
                             ConstraintKind::Upper};
  auto f = output(dest / "diagnostics.csv");
  f << "alpha_diffusion,a_cm,gas_density_factor,T_gas_K,H_g_au,H_exact_au,H_fv_"
       "au,H_"
       "sde_au,sde_sigma_au,published_upper_au,bound_compatibility\n";
  auto profiles = output(dest / "vertical_profiles.csv");
  profiles << "alpha_diffusion,z_au,density_fv_per_au,density_exact_per_au\n";
  double worst = 0;
  for (double factor : {0.5, 1.0, 2.0})
    for (double size_factor : {0.3, 1.0, 3.0})
      for (double alpha : {1e-5, 1e-4, 1e-3}) {
        auto disk = d;
        if (disk.model == dust::DiskModel::Tabulated) {
          for (auto &rho : disk.table.rho_gcc)
            rho *= factor;
          for (auto &sigma : disk.table.Sigma_gcm2)
            sigma *= factor;
        } else
          disk.rho1 *= factor;
        const dust::DustModel m(disk, g);
        const double grain_size = a * size_factor;
        dust::VerticalDiffusion sys(m, r, grain_size, alpha);
        if (sys.St(0) > 0.3)
          throw std::domain_error(
              "settling example requires terminal St_mid <= 0.3");
        const double Hd = sys.stationary_Hd();
        const auto N = c.count("cells", 201);
        if (N < 5)
          throw std::invalid_argument("too few cells");
        const double L = std::min(3 * sys.H(), 7 * Hd),
                     dz = 2 * L / static_cast<double>(N);
        std::vector<double> z(N), n(N);
        double norm = 0;
        for (std::size_t i = 0; i < N; ++i) {
          z[i] = -L + (static_cast<double>(i) + 0.5) * dz;
          n[i] = std::exp(-0.5 * std::pow(z[i] / (2 * Hd), 2));
          norm += n[i] * dz;
        }
        for (auto &v : n)
          v /= norm;
        const double relax = sys.relaxation_time();
        n = vertical_density(sys, z, n, 10 * relax, 0.05 * relax);
        double second = 0, mass = 0;
        const auto exact = sys.stationary_density(z);
        for (std::size_t i = 0; i < N; ++i) {
          second += z[i] * z[i] * n[i] * dz;
          mass += n[i] * dz;
          if (factor == 1 && size_factor == 1)
            profiles << alpha << ',' << z[i] << ',' << n[i] << ',' << exact[i]
                     << '\n';
        }
        worst = std::max(worst, std::abs(mass - 1));
        dust::DiffusionRunConfig dc;
        dc.r_au = r;
        dc.a_cm = grain_size;
        dc.alpha_turb = alpha;
        dc.n_paths = c.count("paths", 2000);
        dc.seed = c.count("seed", 1);
        dc.dt_relax = c.number("dt_relax", 0.01);
        const auto s = dust::run_vertical_diffusion(disk, g, dc);
        if (!ode::is_success(s.status))
          throw std::runtime_error(s.message);
        f << alpha << ',' << grain_size << ',' << factor << ','
          << m.disk().temperature(r) << ',' << sys.H() << ',' << Hd << ','
          << std::sqrt(second / mass) << ',' << s.Hd_simulated_au << ','
          << s.Hd_stat_error_au << ",0.5,"
          << bound_compatibility(obs, s.Hd_simulated_au, s.Hd_stat_error_au)
          << '\n';
      }
  summary["max_fv_mass_error"] = worst;
  auto observation_file = output(dest / "observation.json");
  observation_file
      << "{\"object\":\"Oph "
         "163131\",\"radius_au\":100,\"dust_height_au\":0.5,\"constraint\":"
         "\"upper_limit\",\"uncertainty_au\":null,\"provenance\":\"https://"
         "doi.org/10.3847/1538-4357/ac5fae\",\"interpretation\":\"published "
         "radiative-transfer-inferred millimeter dust height; no direct image "
         "fitting or Gaussian likelihood for this upper limit\"}\n";
  if (std::abs(r - 100) > 1e-8)
    throw std::invalid_argument(
        "Oph comparison restricted to approximately 100 au");
}
Population initial_population(const Config &c) {
  Population p;
  const auto N = c.count("bins", 40);
  if (N < 4 || N > 512)
    throw std::invalid_argument("bins must be 4..512");
  const double a = c.number("a_cm", 1e-5),
               density = c.number("solid_density_gcc", 3),
               ratio = c.number("bin_ratio", 2);
  if (!(a > 0 && density > 0 && ratio > 1))
    throw std::invalid_argument("invalid population grid");
  const double m0 = 4 * pi * density * a * a * a / 3;
  p.mass_g.resize(N);
  p.number_cm3.assign(N, 0);
  for (std::size_t i = 0; i < N; ++i)
    p.mass_g[i] = m0 * std::pow(ratio, static_cast<double>(i));
  const double rho = c.number("dust_density_gcc", 1e-12);
  if (!(rho > 0))
    throw std::invalid_argument("positive dust density required");
  p.number_cm3[0] = rho / m0;
  return p;
}
Kernel collision_kernel(const Config &c, const Population &p, double fraction) {
  const double density = c.number("solid_density_gcc", 3),
               v = c.number("speed_cms", 10), B = c.number("field_G", 0.1);
  // External-field-induced moment, frozen during a pair encounter. The central
  // focusing experiment assumes locked head-to-tail orientation, not mutual
  // induction.
  const auto selection =
      c.t["parameters"]["moment_model"].value_or(std::string("linear"));
  if (selection != "linear" && selection != "permanent" &&
      selection != "saturating")
    throw std::invalid_argument("unknown moment model");
  const auto model = selection == "linear"      ? MomentModel::Linear
                     : selection == "permanent" ? MomentModel::Permanent
                                                : MomentModel::Saturating;
  MagneticMaterial mat{model, fraction, c.number("susceptibility_cgs", 1),
                       c.number("remanence_emu_cm3", 100),
                       c.number("saturation_emu_cm3", 1700)};
  std::vector<double> a(p.mass_g.size()), mu(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) {
    a[i] = std::cbrt(3 * p.mass_g[i] / (4 * pi * density));
    mu[i] = mat.moment(a[i], B);
  }
  return [a, mu, mass = p.mass_g, v,
          bounce = c.number("bounce_above_cms", 1e6)](std::size_t i,
                                                      std::size_t j) {
    return focused_kernel(a[i], a[j], mass[i], mass[j], mu[i], mu[j], v, 1,
                          bounce);
  };
}
void coagulation(const Config &c, const fs::path &dest, Summary &summary) {
  auto f = output(dest / "diagnostics.csv");
  f << "magnetic_fraction,time_s,number_cm3,mean_mass_g,total_mass_gcc,"
       "overflow_mass_gcc\n";
  auto distribution = output(dest / "populations.csv");
  distribution << "magnetic_fraction,mass_g,number_cm3\n";
  double err = 0;
  for (double fraction : {0.0, 0.01, 0.1}) {
    auto p = initial_population(c);
    const double mass = p.total_mass();
    const auto K = collision_kernel(c, p, fraction);
    const double end = c.number("duration_s", 1e7);
    const auto steps = c.count("outputs", 40);
    for (std::size_t k = 0; k <= steps; ++k) {
      if (k)
        coagulate(p, K, end / static_cast<double>(steps));
      const double N =
          std::accumulate(p.number_cm3.begin(), p.number_cm3.end(), 0.0);
      f << fraction << ','
        << end * static_cast<double>(k) / static_cast<double>(steps) << ',' << N
        << ',' << (p.total_mass() - p.overflow_mass_gcc) / N << ','
        << p.total_mass() << ',' << p.overflow_mass_gcc << '\n';
    }
    for (std::size_t i = 0; i < p.mass_g.size(); ++i)
      distribution << fraction << ',' << p.mass_g[i] << ',' << p.number_cm3[i]
                   << '\n';
    err = std::max(err, std::abs(p.total_mass() / mass - 1));
  }
  summary["max_relative_mass_error"] = err;
}
void snapshots(const Config &c, const fs::path &root, const fs::path &dest,
               Summary &summary) {
  SnapshotField field;
  const auto source = c.t["experiment"]["snapshot_file"].value<std::string>();
  const double end = c.number("duration_s", 1e7);
  if (source) {
    fs::copy_file(root / *source, dest / "snapshots.txt");
    field = SnapshotField::load((dest / "snapshots.txt").string());
  } else {
    // Explicitly synthetic compressive gas flow and translating density peak.
    const double L = 1e12;
    field.x_cm.resize(65);
    for (std::size_t i = 0; i < 65; ++i)
      field.x_cm[i] = -L + 2 * L * static_cast<double>(i) / 64;
    field.y_cm = {-L, L};
    field.z_cm = {-L, L};
    field.times_s = {0, end / 2, end};
    for (double t : field.times_s)
      for (double z : field.z_cm)
        for (double y : field.y_cm)
          for (double x : field.x_cm) {
            (void)y;
            (void)z;
            const double center = 1e4 * t, q = (x - center) / 2e11;
            field.states.push_back({1e-12 * (1 + std::exp(-q * q / 2)),
                                    100,
                                    {1e4 - 3e4 * std::tanh(q), 0, 0},
                                    {0, 0, 0.01}});
          }
    field.validate();
    auto file = output(dest / "snapshots.txt");
    file << "DPD_CARTESIAN_CGS_V1 65 2 2 3\n";
    for (auto *axis : {&field.x_cm, &field.y_cm, &field.z_cm, &field.times_s}) {
      for (double v : *axis)
        file << v << ' ';
      file << '\n';
    }
    for (auto s : field.states)
      file << s.rho_gcc << ' ' << s.temperature_K << ' ' << s.velocity_cms[0]
           << ' ' << s.velocity_cms[1] << ' ' << s.velocity_cms[2] << ' '
           << s.B_G[0] << ' ' << s.B_G[1] << ' ' << s.B_G[2] << '\n';
  }
  const auto N = c.count("particles", 300);
  std::vector<Particle> particles(N);
  for (std::size_t i = 0; i < N; ++i) {
    particles[i].position_cm = {
        (field.x_cm.front() + (field.x_cm.back() - field.x_cm.front()) *
                                  (static_cast<double>(i) + 0.5) /
                                  static_cast<double>(N)),
        0, 0};
    particles[i].radius_cm =
        c.number("a_cm", 1e-3) * std::pow(10.0, static_cast<double>(i % 3));
    particles[i].velocity_cms =
        field.sample(particles[i].position_cm, 0).velocity_cms;
  }
  auto f = output(dest / "diagnostics.csv");
  f << "time_s,particle,x_cm,a_cm,weight_g,active\n";
  const auto outputs = c.count("outputs", 40);
  EnsembleBudget b;
  for (std::size_t k = 0; k <= outputs; ++k) {
    const double t =
        end * static_cast<double>(k) / static_cast<double>(outputs);
    if (k)
      b = transport(particles, field,
                    end * static_cast<double>(k - 1) /
                        static_cast<double>(outputs),
                    t, c.number("dt_s", 1e4));
    for (std::size_t i = 0; i < N; ++i)
      f << t << ',' << i << ',' << particles[i].position_cm[0] << ','
        << particles[i].radius_cm << ',' << particles[i].weight_g << ','
        << particles[i].active << '\n';
  }
  summary["active_mass_g"] = b.active_mass_g;
  summary["escaped_mass_g"] = b.escaped_mass_g;
  summary["relative_mass_error"] = std::abs(
      (b.active_mass_g + b.escaped_mass_g) / static_cast<double>(N) - 1);
}
void feedback(const Config &c, const fs::path &dest, Summary &summary) {
  auto p = initial_population(c);
  const double density = c.number("solid_density_gcc", 3),
               end = c.number("duration_s", 1e7),
               L = c.number("length_cm", 1e14);
  const auto N = c.count("cells", 64), outputs = c.count("outputs", 40);
  if (N < 4)
    throw std::invalid_argument("too few magnetic cells");
  const double dx = L / static_cast<double>(N), B0 = c.number("field_G", 0.01);
  std::vector<double> B(N), fixed(N);
  for (std::size_t i = 0; i < N; ++i)
    B[i] = B0 * std::sin(2 * pi * (static_cast<double>(i) + 0.5) /
                         static_cast<double>(N));
  fixed = B;
  double eta_initial = 0;
  auto f = output(dest / "diagnostics.csv");
  f << "time_s,surface_area_cm_inv,electron_cm3,ion_cm3,eta_O_cm2_s,eta_H_cm2_"
       "s,eta_A_cm2_s,B_rms_G,B_fixed_rms_G,neutrality_relative,balance_"
       "relative,overflow_fraction,min_abs_mean_charge,discrete_charge_"
       "required\n";
  for (std::size_t k = 0; k <= outputs; ++k) {
    const double h = end / static_cast<double>(outputs);
    if (k) {
      double rms = 0;
      for (double v : B)
        rms += v * v / static_cast<double>(N);
      auto updated = c;
      updated.t["parameters"].as_table()->insert_or_assign("field_G",
                                                           std::sqrt(rms));
      const auto K =
          collision_kernel(updated, p, c.number("magnetic_fraction", 0.1));
      coagulate(p, K, h);
    }
    ChemistryInput in;
    in.neutral_cm3 = c.number("neutral_cm3", 1e12);
    in.temperature_K = c.number("temperature_K", 100);
    in.ionization_s = c.number("ionization_s", 1e-17);
    double area = 0;
    for (std::size_t i = 0; i < p.mass_g.size(); ++i) {
      const double a = std::cbrt(3 * p.mass_g[i] / (4 * pi * density));
      in.grains.push_back({a, p.number_cm3[i], density});
      area += 4 * pi * a * a * p.number_cm3[i];
    }
    if (p.overflow_mass_gcc / p.total_mass() > 1e-5)
      throw std::runtime_error("chemistry requires larger population grid: "
                               "overflow surface area unknown");
    const auto chem = chemical_equilibrium(in);
    double min_charge = 1e99;
    for (std::size_t i = 0; i < in.grains.size(); ++i)
      if (in.grains[i].number_cm3 > 0)
        min_charge = std::min(min_charge, std::abs(chem.charge_number[i]));
    const auto sp = chemical_species(in, chem);
    double Brms = 0, Frms = 0;
    if (k == 0)
      eta_initial = diffusivities(sp, 0).ohmic_cm2_s;
    if (k) {
      // Ohmic coefficient is independent of B in this chemistry; update
      // chemistry after each population step (first-order operator split).
      const double eta = diffusivities(sp, 0).ohmic_cm2_s;
      ohmic_diffuse(B, std::vector<double>(N, eta), dx, h);
      ohmic_diffuse(fixed, std::vector<double>(N, eta_initial), dx, h);
    }
    for (std::size_t i = 0; i < N; ++i) {
      Brms += B[i] * B[i] / static_cast<double>(N);
      Frms += fixed[i] * fixed[i] / static_cast<double>(N);
    }
    const auto eta = diffusivities(sp, std::sqrt(Brms));
    f << static_cast<double>(k) * h << ',' << area << ',' << chem.electrons_cm3
      << ',' << chem.ions_cm3 << ',' << eta.ohmic_cm2_s << ',' << eta.hall_cm2_s
      << ',' << eta.ambipolar_cm2_s << ',' << std::sqrt(Brms) << ','
      << std::sqrt(Frms) << ',' << chem.neutrality_relative << ','
      << chem.balance_relative << ',' << p.overflow_mass_gcc / p.total_mass()
      << ',' << min_charge << ',' << (min_charge < 1) << '\n';
    summary["final_electron_cm3"] = chem.electrons_cm3;
    summary["final_B_rms_G"] = std::sqrt(Brms);
    summary["discrete_charge_required"] = min_charge < 1 ? 1 : 0;
  }
}
} // namespace
void run_experiment(const std::string &path, const std::string &directory) {
  const Config c{toml::parse_file(path)};
  const auto module = c.t["experiment"]["module"].value<std::string>();
  if (!module || (*module != "traps" && *module != "settling" &&
                  *module != "coagulation" && *module != "snapshots" &&
                  *module != "feedback"))
    throw std::invalid_argument("unknown research experiment module");
  validate_config(c, *module);
  const fs::path dest(directory), root = fs::absolute(path).parent_path();
  if (!dest.parent_path().empty())
    fs::create_directories(dest.parent_path());
  if (!fs::create_directory(dest))
    throw std::runtime_error("results directory exists; choose a new path");
  fs::create_directory(dest / "figures");
  fs::copy_file(path, dest / "config.toml");
  Summary summary;
  const auto start = std::chrono::steady_clock::now();
  auto metadata = output(dest / "metadata.json");
  std::ostringstream effective;
  effective << c.t;
  metadata << "{\"solver\":\"dustppd research-v1\",\"module\":"
           << quoted(*module)
           << ",\"configuration_toml\":" << quoted(effective.str())
           << ",\"numerics\":{\"coagulation_mean_collision_fraction\":0.05,"
              "\"chemistry_residual_tolerance\":1e-8,\"chemistry_bisections\":"
              "100,\"ohmic_cfl\":0.45,\"vertical_dt_relax\":0.05,\"vertical_"
              "duration_relax\":10},\"git_revision\":"
           << quoted(DPD_GIT_REVISION)
           << ",\"units\":\"Gaussian CGS; disk and vertical coordinates in au, "
              "vertical time in code t0\",\"seed\":"
           << c.count("seed", 1)
           << ",\"limitations\":\"reduced models; synthetic gas fields; no "
              "radiative transfer, gas momentum feedback, fragmentation or "
              "complete MHD; see "
              "docs/research/models.md\",\"references\":[\"https://doi.org/"
              "10.3847/1538-4357/ac5fae\",\"https://arxiv.org/abs/"
              "1603.03326\",\"https://arxiv.org/abs/1107.2935\"]}\n";
  try {
    if (*module == "traps")
      traps(c, root, dest, summary);
    else if (*module == "settling")
      settling(c, root, dest, summary);
    else if (*module == "coagulation")
      coagulation(c, dest, summary);
    else if (*module == "snapshots")
      snapshots(c, root, dest, summary);
    else
      feedback(c, dest, summary);
    summary["wall_time_s"] =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
    auto f = output(dest / "summary.json");
    f << "{\"status\":\"success\"";
    for (const auto &[key, value] : summary) {
      if (!std::isfinite(value))
        throw std::runtime_error("nonfinite summary");
      f << ',' << quoted(key) << ':' << value;
    }
    f << "}\n";
  } catch (const std::exception &e) {
    auto f = output(dest / "summary.json");
    f << "{\"status\":\"failed\",\"error\":" << quoted(e.what()) << "}\n";
    throw;
  }
}
} // namespace dpd::research
