// Implementation of nimblecas.finance.money.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finance.money;

import std;
import nimblecas.core;
import nimblecas.bigdecimal;
import nimblecas.bigrational;

namespace nimblecas::finance {

auto to_money(const Result<BigRational>& amount, std::int32_t scale, Rounding mode) -> Result<BigDecimal> {
    return amount.transform([&](const BigRational& r) { return BigDecimal::from_bigrational(r, scale, mode); });
}

}  // namespace nimblecas::finance
