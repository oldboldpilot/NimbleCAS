// Fuzz tests for nimblecas.dde.
// @author Olumuyiwa Oluwasanmi
//
// For u'(t) = a u(t - tau) with the history c the method of steps has a closed form,
// u(t) = c sum_{k=0}^{n+1} a^k (t - (k - 1) tau)^k / k! on [n tau, (n + 1) tau], which the
// pieces must give exactly while their order holds its degree.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;
import nimblecas.dde;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

[[nodiscard]] auto delayed(const Rational& a) -> DdeOperator {
    return [a](const PowerSeries&, const PowerSeries& ud, const PowerSeries&) {
        return ud.scale(a);
    };
}

// The closed form at t = (n + part) tau; empty when a term leaves 64 bits.
[[nodiscard]] auto closed(const Rational& a, const Rational& c, const Rational& tau,
                          std::int64_t n, const Rational& t) -> Result<Rational> {
    Result<Rational> sum = Rational::from_int(1);
    for (std::int64_t k = 1; k <= n + 1; ++k) {
        const auto shift = Rational::from_int(k - 1).multiply(tau);
        auto term = shift.and_then([&](const Rational& s) { return t.subtract(s); })
                        .and_then([&](const Rational& x) {
                            Result<Rational> power = Rational::from_int(1);
                            for (std::int64_t i = 1; power && i <= k; ++i) {
                                power = power->multiply(x)
                                            .and_then([&](const Rational& p) {
                                                return p.multiply(a);
                                            })
                                            .and_then([&](const Rational& p) {
                                                return p.divide(Rational::from_int(i));
                                            });
                            }
                            return power;
                        });
        if (!term) {
            return term;
        }
        sum = sum.and_then([&](const Rational& s) { return s.add(*term); });
    }
    return sum.and_then([&](const Rational& s) { return s.multiply(c); });
}

auto steps(std::int64_t a, std::int64_t c, std::int64_t delay, std::int64_t intervals,
           std::int64_t which, std::int64_t part) -> fuzz::Verdict {
    const Rational factor = Rational::from_int(a);
    const Rational start = Rational::from_int(c);
    const Rational tau = Rational::make(delay, 2).value_or(Rational::from_int(1));
    const auto order = static_cast<std::size_t>(intervals) + 1;  // no slack: every sweep counts
    const auto history = PowerSeries::constant(start, order);
    if (!history) {
        return "no history";
    }
    const auto solved = solve_method_of_steps(delayed(factor), *history, tau,
                                              static_cast<std::size_t>(intervals), order);
    if (!solved) {
        return fuzz::skip();
    }
    const std::int64_t n = which % intervals;
    const auto t = Rational::make(4 * n + part, 4).and_then(
        [&](const Rational& q) { return q.multiply(tau); });
    if (!t) {
        return fuzz::skip();
    }
    const auto got = evaluate(*solved, *t);
    const auto want = closed(factor, start, tau, n, *t);
    if (!got || !want) {
        return fuzz::skip();
    }
    if (!(*got == *want)) {
        return std::format("{} and not {}", got->to_string(), want->to_string());
    }
    return fuzz::pass();
}

// With b u(t) in the equation the pieces depend on every sweep: they satisfy it term by term
// up to their order and join up.
auto equation(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t order) -> fuzz::Verdict {
    const Rational of_delayed = Rational::from_int(a);
    const Rational of_current = Rational::from_int(b);
    const auto n = static_cast<std::size_t>(order);
    const auto history = PowerSeries::constant(Rational::from_int(c), n);
    if (!history) {
        return "no history";
    }
    const DdeOperator f = [&](const PowerSeries& u, const PowerSeries& ud, const PowerSeries&) {
        return u.scale(of_current).and_then([&](const PowerSeries& x) {
            return ud.scale(of_delayed).and_then(
                [&](const PowerSeries& y) { return x.add(y); });
        });
    };
    const Rational tau = Rational::from_int(1);
    const auto solved = solve_method_of_steps(f, *history, tau, 3, n);
    if (!solved) {
        return fuzz::skip();
    }
    PowerSeries previous = *history;
    for (const PowerSeries& piece : solved->pieces) {
        const auto carried = evaluate_series(previous, tau);
        if (!carried) {
            return fuzz::skip();
        }
        if (!(piece.coefficient(0) == *carried)) {
            return "the pieces do not join";
        }
        for (std::size_t i = 0; i + 1 < n; ++i) {
            const auto left = piece.coefficient(i + 1).multiply(
                Rational::from_int(static_cast<std::int64_t>(i) + 1));
            const auto right = piece.coefficient(i).multiply(of_current).and_then(
                [&](const Rational& x) {
                    return previous.coefficient(i).multiply(of_delayed).and_then(
                        [&](const Rational& y) { return x.add(y); });
                });
            if (!left || !right) {
                return fuzz::skip();
            }
            if (!(*left == *right)) {
                return std::format("coefficient {} does not satisfy the equation", i);
            }
        }
        previous = piece;
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto wild = fuzz::one_of(std::vector<std::int64_t>{least, -most, -3, -1, 0, 1, 2, 5,
                                                             1000000007, most});
    const auto rationals = fuzz::mapped(wild, [](std::int64_t v) { return Rational::from_int(v); });
    const auto lengths = fuzz::one_of(std::vector<std::int64_t>{0, 1, 2, 3, 8, 16});
    const auto series = fuzz::mapped(
        fuzz::vectors_of(wild, 1, 5), [](const std::vector<std::int64_t>& v) {
            std::vector<Rational> c;
            for (const std::int64_t x : v) {
                c.push_back(Rational::from_int(x));
            }
            return c;
        });
    const auto made = [](const std::vector<Rational>& c) { return PowerSeries::from_coeffs(c, c.size()); };
    // Counts no solver can reach, among small ones: all of them must be answered at once.
    const auto counts = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 3, 6, 1000, 100'001, std::size_t{1} << 40,
        std::numeric_limits<std::size_t>::max()});
    const auto solutions = fuzz::mapped(
        fuzz::vectors_of(wild, 0, 4), [](const std::vector<std::int64_t>& v) {
            DdeSolution s{.pieces = {}, .tau = Rational::from_int(v.empty() ? 1 : v.front())};
            const auto pieces = try_transform(v, [](std::int64_t x) { return PowerSeries::constant(Rational::from_int(x), 3); });
            return pieces.transform([&](const auto& all) {
                s.pieces = all;
                return s;
            });
        });

    return fuzz::Suite("fuzz: nimblecas.dde", 300)
        .function("evaluate_series",
                  [made](const std::vector<Rational>& c, const Rational& s) { return made(c).and_then([&](const PowerSeries& p) { return evaluate_series(p, s); }); },
                  series, rationals)
        .function("solve_method_of_steps",
                  [made](const std::vector<Rational>& c, const Rational& tau, std::size_t intervals,
                     std::size_t order) {
                      return made(c)
                          .and_then([&](const PowerSeries& h) { return solve_method_of_steps(delayed(Rational::from_int(-1)), h, tau, intervals, order); })
                          .transform([](const DdeSolution& s) { return s.pieces.size(); });
                  },
                  series, rationals, counts, counts)
        .function("evaluate",
                  [](const Result<DdeSolution>& solution, const Rational& t) { return solution.and_then([&](const DdeSolution& s) { return evaluate(s, t); }); },
                  solutions, rationals)
        .law("steps", steps, fuzz::integers(-3, 3), fuzz::integers(-4, 4), fuzz::integers(1, 6),
             fuzz::integers(1, 6), fuzz::integers(0, 5), fuzz::integers(0, 4))
        .law("equation", equation, fuzz::integers(-3, 3), fuzz::integers(-3, 3),
             fuzz::integers(-4, 4), fuzz::integers(1, 6))
        .run();
}
