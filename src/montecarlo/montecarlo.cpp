// The estimates of nimblecas.montecarlo that nimblecas.statbase computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.montecarlo;

import std;
import nimblecas.core;
import nimblecas.statbase;

namespace nimblecas {

auto sample_mean(std::span<const double> data) -> Result<double> { return real_mean(data); }
auto sample_variance(std::span<const double> data, bool sample) -> Result<double> { return real_variance(data, sample ? 1 : 0); }

}  // namespace nimblecas
