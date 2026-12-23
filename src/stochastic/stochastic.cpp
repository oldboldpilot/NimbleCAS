// Functions of nimblecas.stochastic that other modules compute.
// @author Olumuyiwa Oluwasanmi

module nimblecas.stochastic;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.semigroup;

namespace nimblecas {

auto markov_resolvent(const Matrix& q, const Rational& s) -> Result<Matrix> { return resolvent(q, s); }

}  // namespace nimblecas
