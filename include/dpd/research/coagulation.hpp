#pragma once
#include <array>
#include <functional>
#include <vector>

namespace dpd::research {
using Vec3 = std::array<double, 3>;
struct DipolePair {
  double energy_erg;
  Vec3 force_dyn, torque1_erg, torque2_erg;
};
// Gaussian CGS: moments in emu, separation in cm. Force is on grain 2;
// displacement points from grain 1 to grain 2. Permanent point dipoles only.
DipolePair dipole_pair(Vec3 displacement_cm, Vec3 moment1_emu,
                       Vec3 moment2_emu);
enum class MomentModel { Nonmagnetic, Linear, Permanent, Saturating };
struct MagneticMaterial {
  MomentModel model = MomentModel::Nonmagnetic;
  double fraction = 0, susceptibility_cgs = 0, remanence_emu_cm3 = 0,
         saturation_emu_cm3 = 0;
  double moment(double radius_cm, double field_G) const;
  // Energy in a uniform external field (aligned moment). Includes the 1/2
  // factor for reversible linear induction. Not a mutual-induction pair model.
  double external_energy_erg(double radius_cm, double field_G) const;
};
// Central, locked head-to-tail U=-C/r^3 approximation; includes centrifugal
// barrier as well as contact. Not an orientation-averaged Hubbard kernel.
double focused_kernel(double a1_cm, double a2_cm, double m1_g, double m2_g,
                      double moment1_emu, double moment2_emu, double speed_cms,
                      double sticking = 1, double bounce_above_cms = 1e99);
struct Population {
  std::vector<double> mass_g, number_cm3;
  double overflow_mass_gcc = 0; // products above the grid, retained in budget
  double total_mass() const;
};
using Kernel = std::function<double(std::size_t, std::size_t)>;
// Conservative fixed-pivot transfers, exact pair reaction subflows; first-order
// splitting with global mean-collision-frequency step control.
// Bins describe number density, not density per log mass.
void coagulate(Population &p, const Kernel &kernel, double duration_s,
               double max_collision_fraction = 0.05);
} // namespace dpd::research
