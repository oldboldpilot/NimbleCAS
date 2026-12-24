// Implementation of nimblecas.mmstrat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mmstrat;

import std;
import nimblecas.core;

namespace nimblecas::mmstrat {

namespace {
// A value that is not a number comes from inputs outside the formula; an infinite one from a
// result too large for a double.
[[nodiscard]] auto finite_result(double value) -> Result<double> {
    if (std::isnan(value)) { return make_error<double>(MathError::domain_error); }
    if (std::isinf(value)) { return make_error<double>(MathError::overflow); }
    return value;
}

[[nodiscard]] auto all_finite(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
}  // namespace

auto repo_interest(double principal, double repo_rate, double days, double basis) -> Result<double> {
    if (!(basis > 0.0) || !(days >= 0.0) || !all_finite({principal, repo_rate, days, basis})) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result(principal * repo_rate * days / basis);
}

auto repo_repayment(double principal, double repo_rate, double days, double basis) -> Result<double> {
    return repo_interest(principal, repo_rate, days, basis)
        .and_then([principal](double i) { return finite_result(principal + i); });
}

auto discount_price(double face, double discount_rate, double days, double basis) -> Result<double> {
    if (!(face > 0.0) || !(basis > 0.0) || !(days >= 0.0) ||
        !all_finite({face, discount_rate, days, basis})) {
        return make_error<double>(MathError::domain_error);
    }
    const double left = 1.0 - discount_rate * days / basis;
    if (left < 0.0) { return make_error<double>(MathError::domain_error); }  // a price below zero
    return finite_result(face * left);
}

auto discount_rate_from_price(double face, double price, double days, double basis) -> Result<double> {
    if (!(face > 0.0) || !(days > 0.0) || !(basis > 0.0) || !all_finite({face, price, days, basis})) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result((face - price) / face * (basis / days));
}

auto bond_equivalent_yield(double discount_rate, double days) -> Result<double> {
    if (!(days > 0.0) || !all_finite({discount_rate, days})) {
        return make_error<double>(MathError::domain_error);
    }
    const double denom = 360.0 - discount_rate * days;
    if (denom == 0.0) { return make_error<double>(MathError::division_by_zero); }
    if (denom < 0.0) { return make_error<double>(MathError::domain_error); }  // price below zero
    return finite_result((365.0 * discount_rate) / denom);
}

auto holding_period_return(double begin_price, double end_price, double income) -> Result<double> {
    if (!(begin_price > 0.0) || !all_finite({begin_price, end_price, income})) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result((end_price - begin_price + income) / begin_price);
}

auto deposit_strip_effective_rate(std::span<const double> rates, std::span<const double> accruals)
    -> Result<double> {
    if (rates.empty() || rates.size() != accruals.size()) {
        return make_error<double>(MathError::domain_error);
    }
    double growth = 1.0;
    double total = 0.0;
    for (std::size_t i = 0; i < rates.size(); ++i) {
        const double factor = 1.0 + rates[i] * accruals[i];
        // A deposit cannot lose more than its principal, and a period has a length.
        if (!(factor >= 0.0) || !(accruals[i] >= 0.0)) {
            return make_error<double>(MathError::domain_error);
        }
        growth *= factor;
        total += accruals[i];
    }
    if (total <= 0.0) { return make_error<double>(MathError::domain_error); }
    return finite_result(std::pow(growth, 1.0 / total) - 1.0);
}

}  // namespace nimblecas::mmstrat
