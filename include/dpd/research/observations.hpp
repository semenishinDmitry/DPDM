#pragma once
#include <cmath>
#include <stdexcept>
#include <string>
namespace dpd::research {
enum class ConstraintKind { Upper, Lower, Measurement };
struct HeightConstraint {
  std::string object, reference, interpretation;
  double radius_au, height_au;
  ConstraintKind kind;
  // Zero means no numerical uncertainty was published/adopted; an upper bound
  // remains a bound, never a measured Gaussian height.
  double sigma_au = 0;
};
// Probability that a Gaussian model prediction satisfies a published bound,
// propagating independent prediction and optional bound uncertainties. This is
// a compatibility diagnostic, not a likelihood for the original ALMA images.
inline double bound_compatibility(const HeightConstraint &observation,
                                  double predicted_au,
                                  double prediction_sigma_au) {
  if (observation.kind == ConstraintKind::Measurement)
    throw std::invalid_argument("bound diagnostic requires a limit");
  if (!(observation.height_au > 0) || !(observation.radius_au > 0) ||
      !(predicted_au >= 0) || !(observation.sigma_au >= 0) ||
      !(prediction_sigma_au >= 0) ||
      !std::isfinite(observation.height_au + observation.radius_au +
                     predicted_au + observation.sigma_au + prediction_sigma_au))
    throw std::invalid_argument("invalid observational comparison");
  const double sigma = std::hypot(observation.sigma_au, prediction_sigma_au);
  double z = observation.height_au - predicted_au;
  if (observation.kind == ConstraintKind::Lower)
    z = -z;
  return sigma > 0 ? 0.5 * std::erfc(-z / (std::sqrt(2.0) * sigma))
                   : (z >= 0 ? 1.0 : 0.0);
}
} // namespace dpd::research
