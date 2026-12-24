// Evolution equations as operators of nimblecas.operator_theory.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.pde_analysis.evolution;

import std;
import nimblecas.core;
import nimblecas.operator_theory;
import nimblecas.pde_analysis;

export namespace nimblecas {

// The operator P of a linear equation u_t = P(d/dx) u with rational constants in the variables (x, t), as its
// Fourier symbol; classify_symbol then decides whether the initial value problem on the line is well posed in L^2.
[[nodiscard]] auto evolution_symbol(const Pde& pde) -> Result<OperatorSymbol>;

}  // namespace nimblecas
