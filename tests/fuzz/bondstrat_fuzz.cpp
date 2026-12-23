// Fuzz tests for nimblecas.bondstrat.
// @author Olumuyiwa Oluwasanmi
//
// Weights against the two equations they solve, and the hedge against its price change.

import std;
import nimblecas.core;
import nimblecas.bondstrat;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::bondstrat;

namespace {

[[nodiscard]] auto close(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b));
}

auto weights(double lo, double gap, double aim) -> fuzz::Verdict {
    const double hi = lo + gap;
    const std::array<double, 2> d{lo, hi};
    const auto a = barbell_weights(aim, lo, hi);
    const auto b = butterfly_weights(lo, aim, hi);
    if (!a || !b) {
        return "no weights";
    }
    const std::vector<double> w{a->at(0), a->at(1)};
    const std::vector<double> u{b->at(0), b->at(1)};
    const auto x = weighted_average(w, d);
    const auto y = weighted_average(u, d);
    return close(w.at(0) + w.at(1), 1.0) && close(u.at(0) + u.at(1), 1.0) && x && y &&
                   close(*x, aim) && close(*y, aim)
               ? fuzz::pass()
               : fuzz::Verdict{"the weights do not give the duration"};
}

auto hedge(double da, double pa, double db, double pb, double dy) -> fuzz::Verdict {
    const auto h = duration_hedge_ratio(da, pa, db, pb);
    if (!h || !close(*h * db * pb, da * pa)) {
        return "hedge";
    }
    const double move = dy / 1000.0;
    const double pnl = duration_convexity_pnl(da, pb, move);
    const double straight = duration_convexity_pnl(da, 0.0, move);
    const auto ret = carry_roll_return(pa, pb, db);
    return close(straight, -da * move) && close(pnl - straight, 0.5 * pb * move * move) && ret &&
                   close(*ret * pa + pa, pb + db)
               ? fuzz::pass()
               : fuzz::Verdict{"returns"};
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

    return fuzz::Suite("fuzz: nimblecas.bondstrat", 1000)
        .function("weighted_average",
                  [](const std::vector<double>& a, const std::vector<double>& b) {
                      return weighted_average(a, b);
                  },
                  lists, lists)
        .function("barbell_weights",
                  [](double a, double b, double c) { return barbell_weights(a, b, c); }, any, any,
                  any)
        .function("duration_hedge_ratio",
                  [](double a, double b, double c, double d) {
                      return duration_hedge_ratio(a, b, c, d);
                  },
                  any, any, any, any)
        .function("butterfly_weights",
                  [](double a, double b, double c) { return butterfly_weights(a, b, c); }, any,
                  any, any)
        .function("carry_roll_return",
                  [](double a, double b, double c) { return carry_roll_return(a, b, c); }, any,
                  any, any)
        .function("duration_convexity_pnl",
                  [](double a, double b, double c) { return duration_convexity_pnl(a, b, c); },
                  plain, plain, plain)
        .law("weights", weights, plain, plain, plain)
        .law("hedge", hedge, plain, plain, plain, plain, plain)
        .run();
}
