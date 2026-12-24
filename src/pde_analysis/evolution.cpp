// Implementation of nimblecas.pde_analysis.evolution.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_analysis.evolution;

import std;
import nimblecas.core;
import nimblecas.operator_theory;
import nimblecas.pde_analysis;
import nimblecas.ratpoly;

namespace nimblecas {

auto evolution_symbol(const Pde& pde) -> Result<OperatorSymbol> { return evolution_operator(pde).transform(RationalPoly::from_coeffs).and_then(symbol_of_operator); }

}  // namespace nimblecas
