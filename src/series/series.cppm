// NimbleCAS Taylor series expansion (ROADMAP 7.3).
// @author Olumuyiwa Oluwasanmi
//
// taylor_coefficients(f, var, point, order) returns the Taylor coefficients
// c_0..c_order of f about `point`, where c_k = f^{(k)}(point) / k!. The k-th
// coefficient is obtained by repeatedly differentiating (reusing the diff engine),
// substituting the expansion point for the variable, and dividing by the running
// factorial k!; each coefficient is automatically simplified. k! is accumulated in an
// int64 with overflow detection (MathError::overflow) so a large order fails cleanly
// rather than wrapping (Rule 32). taylor_polynomial assembles the truncated series
// sum_{k=0}^{order} c_k (var - point)^k and simplifies it.

export module nimblecas.series;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

export namespace nimblecas {

// The highest order expanded, and the largest derivative (in expression nodes) differentiated
// again: beyond either, MathError::not_implemented.
inline constexpr std::int64_t kMaxTaylorOrder = 10'000;
inline constexpr std::size_t kMaxDerivativeSize = 1500;

// Taylor coefficients c_0..c_order about `point` (c_k = f^{(k)}(point)/k!), each
// automatically simplified. A negative order is a domain_error; an order large enough
// to overflow int64 k! is an overflow error. Any error from differentiate/simplify/
// rational construction is propagated along the railway.
[[nodiscard]] auto taylor_coefficients(const Expr& f, std::string_view var, const Expr& point,
                                       std::int64_t order) -> Result<std::vector<Expr>>;

// Truncated Taylor polynomial sum_{k=0}^{order} c_k (var - point)^k, simplified.
[[nodiscard]] auto taylor_polynomial(const Expr& f, std::string_view var, const Expr& point,
                                     std::int64_t order) -> Result<Expr>;

}  // namespace nimblecas
