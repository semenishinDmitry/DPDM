#pragma once
#include <string>
namespace dpd::research {
// Run a configured reduced research model into a new, non-existing directory.
void run_experiment(const std::string &config_path,
                    const std::string &output_directory);
} // namespace dpd::research
