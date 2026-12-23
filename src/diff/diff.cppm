// NimbleCAS symbolic differentiation (ROADMAP 7.19).
// @author Olumuyiwa Oluwasanmi
//
// differentiate(u, x) applies d/dx structurally (sum, product/Leibniz, general
// power, and chain rules) and returns the automatically-simplified result. The
// derivatives of known elementary functions come from a small table; an unknown or
// multi-argument function yields an unevaluated Derivative(u, x) placeholder so the
// operation is total (Rule 32 — no exceptions).

export module nimblecas.diff;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

[[nodiscard]] auto differentiate(const Expr& u, std::string_view var) -> Result<Expr>;

}  // namespace nimblecas
