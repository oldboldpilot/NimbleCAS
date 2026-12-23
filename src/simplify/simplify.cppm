// NimbleCAS automatic simplification (Cohen ASAE).
// @author Olumuyiwa Oluwasanmi
//
// simplify(u) transforms an expression into an Automatically Simplified Algebraic
// Expression: constants are folded with exact (overflow-checked) rational
// arithmetic, algebraic identities are applied (u+0->u, u*1->u, u*0->0, u^0->1,
// u^1->u, ...), nested sums/products are flattened, operands are put in a canonical
// order (so x+y and y+x agree), and like terms / like bases are combined
// (n*x + m*x -> (n+m)*x, x^a * x^b -> x^(a+b)).
//
// Numeric domain: integers and exact rationals are folded precisely with overflow
// detection (returning MathError::overflow); any double constant degrades that
// group to double arithmetic. Undefined forms (0^0, 0^negative) return a MathError
// via the railway model (Rule 32).

export module nimblecas.simplify;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

[[nodiscard]] auto simplify(const Expr& u) -> Result<Expr>;

}  // namespace nimblecas
