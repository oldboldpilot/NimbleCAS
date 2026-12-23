// The return of nimblecas.bondstrat that nimblecas.mmstrat computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bondstrat;

import std;
import nimblecas.core;
import nimblecas.mmstrat;

namespace nimblecas::bondstrat {

auto carry_roll_return(double price_now, double price_rolled, double coupon_income) -> Result<double> {
    return mmstrat::holding_period_return(price_now, price_rolled, coupon_income);
}

}  // namespace nimblecas::bondstrat
