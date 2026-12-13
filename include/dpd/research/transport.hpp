#pragma once
#include "dpd/dust/diffusion.hpp"
#include "dpd/research/coagulation.hpp"
#include <string>

namespace dpd::research {
// Conservative backward-Euler Scharfetter-Gummel finite volumes, uniform cell
// centers, reflecting/zero-flux faces. Physical drift excludes Ito D'.
std::vector<double> vertical_density(const dust::VerticalDiffusion &model,
                                     const std::vector<double> &centers_au,
                                     std::vector<double> density_per_au,
                                     double duration_code, double dt_code);
struct GasState {
  double rho_gcc = 0, temperature_K = 0;
  Vec3 velocity_cms{}, B_G{};
};
class GasField {
public:
  virtual ~GasField() = default;
  virtual GasState sample(Vec3 position_cm, double time_s) const = 0;
};
// Cartesian positions, cylindrical Disk velocities transformed to Cartesian.
class DiskField final : public GasField {
public:
  explicit DiskField(dust::DiskParams params) : disk_(params) {}
  GasState sample(Vec3 position_cm, double time_s) const override;

private:
  dust::Disk disk_;
};
class SnapshotField final : public GasField {
public:
  std::vector<double> x_cm, y_cm, z_cm, times_s;
  // time-major, then z,y,x (x fastest).
  std::vector<GasState> states;
  std::array<bool, 3> periodic{false, false, false};
  void validate() const;
  GasState sample(Vec3 position_cm, double time_s) const override;
  static SnapshotField load(const std::string &path);
};
struct Particle {
  Vec3 position_cm{}, velocity_cms{};
  double radius_cm = 0, density_gcc = 3, weight_g = 1;
  bool active = true;
};
struct EnsembleBudget {
  double active_mass_g = 0, escaped_mass_g = 0;
  std::size_t steps = 0;
};
// Epstein subsonic drag in a prescribed Cartesian field. Exact frozen-state
// drag/position update with midpoint field sampling; optional fixed
// acceleration. Spatial exits absorb mass. Invalid fields and temporal exits
// remain errors.
EnsembleBudget transport(std::vector<Particle> &particles,
                         const GasField &field, double t0_s, double end_s,
                         double dt_s, Vec3 acceleration_cms2 = {0, 0, 0});
} // namespace dpd::research
