// The estimates of nimblecas.mcmc that nimblecas.statbase computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mcmc;

import std;
import nimblecas.core;
import nimblecas.statbase;

namespace nimblecas {

auto chain_mean(std::span<const double> chain) -> Result<double> { return real_mean(chain); }
auto chain_variance(std::span<const double> chain) -> Result<double> { return real_variance(chain, 0); }

}  // namespace nimblecas
