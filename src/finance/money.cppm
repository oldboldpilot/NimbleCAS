// Exact results of nimblecas.finance as amounts of money.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.finance.money;

import std;
import nimblecas.core;
import nimblecas.bigdecimal;
import nimblecas.bigrational;

export namespace nimblecas::finance {

// The amount with `scale` digits after the point; an error of the amount is passed on. overflow for a scale that does not fit
// 32 bits. to_money(problem.solve_fv(), 2, Rounding::half_even) is a future value in cents.
[[nodiscard]] auto to_money(const Result<BigRational>& amount, std::int32_t scale, Rounding mode) -> Result<BigDecimal>;

}  // namespace nimblecas::finance
