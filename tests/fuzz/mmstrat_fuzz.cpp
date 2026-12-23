// Fuzz tests for nimblecas.mmstrat.
// @author Olumuyiwa Oluwasanmi
//
// Each quote converted and converted back, and a strip against compounding it by hand.

import std;
import nimblecas.core;
import nimblecas.mmstrat;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::mmstrat;

namespace {

[[nodiscard]] auto close(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b));
}

auto quotes(double face, double r, double days) -> fuzz::Verdict {
    const double rate_ = r / 1000.0;
    const auto price = discount_price(face, rate_, days);
    const bool gone = rate_ * days / 360.0 > 1.0;
    if (gone || !price) {
        return gone && !price ? fuzz::pass() : fuzz::Verdict{"price below zero"};
    }
    const auto back = discount_rate_from_price(face, *price, days);
    const auto repo = repo_repayment(*price, rate_, days);
    const auto interest = repo_interest(*price, rate_, days);
    if (!back || !close(*back, rate_) || !repo || !interest ||
        !close(*repo, *price * (1.0 + rate_ * days / 360.0)) ||
        !close(*interest, *repo - *price)) {
        return "discount or repo";
    }
    const auto yield = bond_equivalent_yield(rate_, days);
    const auto held = holding_period_return(*price, face, 0.0);
    if (*price <= 1e-9 * face) {
        return fuzz::pass();
    }
    // The bill bought at its price and held returns the yield over actual/365.
    return yield && held && close(*yield * days / 365.0, *held)
               ? fuzz::pass()
               : fuzz::Verdict{"bond equivalent yield"};
}

auto strip(const std::vector<double>& quoted, double accrual) -> fuzz::Verdict {
    std::vector<double> rates;
    for (const double q : quoted) {
        rates.push_back(q / 1000.0);
    }
    const std::vector<double> periods(rates.size(), accrual / 100.0);
    const auto r = deposit_strip_effective_rate(rates, periods);
    if (!r) {
        return "no rate";
    }
    double grown = 1.0;
    double years = 0.0;
    for (const double x : rates) {
        grown *= 1.0 + x * accrual / 100.0;
        years += accrual / 100.0;
    }
    return close(std::pow(1.0 + *r, years), grown) ? fuzz::pass()
                                                    : fuzz::Verdict{"not the same growth"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto any = fuzz::one_of(std::vector<double>{
        -inf, inf, nan, -1e300, 1e300, -100.0, -1.0, -0.5, 0.0, 1e-300, 0.05, 0.5, 1.0, 2.0,
        90.0, 100.0, 360.0, 1000.0});
    const auto plain = fuzz::mapped(fuzz::integers(1, 400),
                                    [](std::int64_t v) { return static_cast<double>(v) / 4.0; });
    const auto lists = fuzz::vectors_of(any, 0, 3);

    return fuzz::Suite("fuzz: nimblecas.mmstrat", 1000)
        .function("repo_interest",
                  [](double a, double b, double c, double d) { return repo_interest(a, b, c, d); },
                  any, any, any, any)
        .function("repo_repayment",
                  [](double a, double b, double c, double d) {
                      return repo_repayment(a, b, c, d);
                  },
                  any, any, any, any)
        .function("discount_price",
                  [](double a, double b, double c, double d) {
                      return discount_price(a, b, c, d);
                  },
                  any, any, any, any)
        .function("discount_rate_from_price",
                  [](double a, double b, double c, double d) {
                      return discount_rate_from_price(a, b, c, d);
                  },
                  any, any, any, any)
        .function("bond_equivalent_yield",
                  [](double a, double b) { return bond_equivalent_yield(a, b); }, any, any)
        .function("holding_period_return",
                  [](double a, double b, double c) { return holding_period_return(a, b, c); }, any,
                  any, any)
        .function("deposit_strip_effective_rate",
                  [](const std::vector<double>& a, const std::vector<double>& b) {
                      return deposit_strip_effective_rate(a, b);
                  },
                  lists, lists)
        .law("quotes", quotes, plain, plain, plain)
        .law("strip", strip, fuzz::vectors_of(plain, 1, 8), plain)
        .run();
}
