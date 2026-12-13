#pragma once
#include <vector>
namespace dpd::research {
struct GrainSpecies {
  double radius_cm, number_cm3, density_gcc = 3;
};
struct ChemistryInput {
  double neutral_cm3 = 1e12, temperature_K = 100, ionization_s = 1e-17;
  double recombination_cm3_s = 3e-6, ion_mass_amu = 29;
  std::vector<GrainSpecies> grains;
};
struct ChemistryState {
  double electrons_cm3 = 0, ions_cm3 = 0, potential = 0;
  std::vector<double> charge_number;
  double neutrality_relative = 0, balance_relative = 0;
  int iterations = 0;
};
// Thermal OML collection, equal temperatures, unit sticking, one singly charged
// positive ion, common negative mean surface potential. Gaussian CGS.
ChemistryState chemical_equilibrium(const ChemistryInput &in);
struct ChargedSpecies {
  double number_cm3, charge_number, mass_g, collision_s;
};
struct Diffusivities {
  double ohmic_cm2_s, hall_cm2_s, ambipolar_cm2_s;
};
// B is nonnegative magnitude. Hall sign is in eta_H, direction in b=B/|B|.
Diffusivities diffusivities(const std::vector<ChargedSpecies> &species,
                            double B_G);
// Collision rates are explicit inputs to the general conductivity API. This
// convenience adapter uses documented approximate neutral momentum-transfer
// rates.
std::vector<ChargedSpecies> chemical_species(const ChemistryInput &,
                                             const ChemistryState &);
// Periodic 1D transverse B_y(x): dB_y/dt=d/dx(eta_O dB_y/dx).
// Explicit conservative face fluxes, stability subcycling, CGS. No gas
// momentum.
void ohmic_diffuse(std::vector<double> &B_G,
                   const std::vector<double> &eta_cm2_s, double dx_cm,
                   double duration_s);
} // namespace dpd::research
