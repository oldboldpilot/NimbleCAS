// Fuzz tests for nimblecas.ode.
// @author Olumuyiwa Oluwasanmi
//
// Linear systems are held to the coefficient recurrence c_{k+1} = A c_k / (k + 1), and the
// evaluation to the sum of the powers.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.ode;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Series = std::vector<PowerSeries>;

[[nodiscard]] auto rationals(const Ints& v) -> std::vector<Rational> {
    std::vector<Rational> out;
    for (const std::int64_t x : v) {
        out.push_back(Rational::from_int(x));
    }
    return out;
}

// f_i(u) = sum_j a[i][j] u_j with a taken cyclically from v.
[[nodiscard]] auto linear(Ints v) -> SystemOperator {
    return [v](const Series& u) -> Result<Series> {
        Series out;
        std::size_t at = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            auto row = PowerSeries::zero(u.front().order());
            for (std::size_t j = 0; j < u.size(); ++j, ++at) {
                const std::int64_t a = v.empty() ? 1 : v.at(at % v.size());
                auto term = PowerSeries::constant(Rational::from_int(a), u.front().order())
                                .and_then([&](const PowerSeries& c) { return c.multiply(u.at(j)); });
                if (!term) {
                    return std::unexpected(term.error());
                }
                row = row.and_then([&](const PowerSeries& r) { return r.add(*term); });
            }
            if (!row) {
                return std::unexpected(row.error());
            }
            out.push_back(*row);
        }
        return out;
    };
}

auto system_law(const Ints& a, const Ints& start, std::int64_t order) -> fuzz::Verdict {
    const auto n = start.size();
    const auto terms = static_cast<std::size_t>(order);
    const auto got = solve_first_order_system(linear(a), rationals(start), terms);
    if (n == 0 || !got) {
        return fuzz::skip();
    }
    // k! times the k-th coefficient is A^k u0, all integers.
    Ints power = start;
    std::int64_t factorial = 1;
    for (std::size_t k = 0; k < terms; ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            const auto want = Rational::make(power.at(i), factorial);
            if (!want || got->at(i).coefficient(k) != *want) {
                return std::format("component {} coefficient {}", i, k);
            }
        }
        Ints next(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                next.at(i) += (a.empty() ? 1 : a.at((i * n + j) % a.size())) * power.at(j);
            }
        }
        power = next;
        factorial *= static_cast<std::int64_t>(k + 1);
    }
    return fuzz::pass();
}

// u'' = p u + q u'.
auto higher_law(std::int64_t p, std::int64_t q, std::int64_t u0, std::int64_t v0,
                std::int64_t order) -> fuzz::Verdict {
    const HigherOrderOperator f = [p, q](const Series& y) -> Result<PowerSeries> {
        const std::size_t n = y.front().order();
        auto left = PowerSeries::constant(Rational::from_int(p), n).and_then(
            [&](const PowerSeries& c) { return c.multiply(y.at(0)); });
        auto right = PowerSeries::constant(Rational::from_int(q), n).and_then(
            [&](const PowerSeries& c) { return c.multiply(y.at(1)); });
        return left && right ? left->add(*right)
                             : Result<PowerSeries>{std::unexpected(MathError::overflow)};
    };
    const auto terms = static_cast<std::size_t>(order);
    const auto got = solve_higher_order(f, {Rational::from_int(u0), Rational::from_int(v0)}, terms);
    if (!got) {
        return fuzz::skip();
    }
    std::int64_t now = u0;
    std::int64_t next = v0;
    std::int64_t factorial = 1;
    for (std::size_t k = 0; k < terms; ++k) {
        const auto want = Rational::make(now, factorial);
        if (!want || got->coefficient(k) != *want) {
            return std::format("coefficient {}", k);
        }
        const std::int64_t after = p * now + q * next;
        now = next;
        next = after;
        factorial *= static_cast<std::int64_t>(k + 1);
    }
    return fuzz::pass();
}

auto value_law(const Ints& c, std::int64_t x) -> fuzz::Verdict {
    if (c.empty()) {
        return fuzz::skip();
    }
    const auto series = PowerSeries::from_coeffs(rationals(c), c.size());
    if (!series) {
        return "no series";
    }
    std::int64_t sum = 0;
    std::int64_t power = 1;
    for (const std::int64_t a : c) {
        sum += a * power;
        power *= x;
    }
    const auto got = evaluate(*series, Rational::from_int(x));
    return got && *got == Rational::from_int(sum) ? fuzz::pass()
                                                  : fuzz::Verdict{"not the sum of the powers"};
}

}  // namespace

auto main() -> int {
    const auto orders = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 5, 9, 4097, 1U << 22U, std::numeric_limits<std::size_t>::max()});
    const auto starts = fuzz::vectors_of(fuzz::integers(-3, 3), 0, 3);
    const auto entries = fuzz::vectors_of(fuzz::integers(-3, 3), 0, 9);

    const auto wild = fuzz::mixed(
        fuzz::integers(-100, 100),
        fuzz::one_of(Ints{std::numeric_limits<std::int64_t>::min(),
                          std::numeric_limits<std::int64_t>::max()}),
        0.2);
    return fuzz::Suite("fuzz: nimblecas.ode", 300)
        .function("solve_first_order_system",
                  [](const Ints& a, const Ints& u0, std::size_t order) {
                      return solve_first_order_system(linear(a), rationals(u0), order)
                          .transform([](const Series& s) { return s.size(); });
                  },
                  entries, starts, orders)
        .function("solve_higher_order",
                  [](const Ints& u0, std::size_t order) {
                      const HigherOrderOperator f = [](const Series& y) -> Result<PowerSeries> {
                          return y.front();
                      };
                      return solve_higher_order(f, rationals(u0), order)
                          .transform([](const PowerSeries& s) { return s.order(); });
                  },
                  starts, orders)
        .function("evaluate",
                  [](std::int64_t c, std::int64_t x) {
                      return PowerSeries::from_coeffs({Rational::from_int(c), Rational::from_int(c),
                                                       Rational::from_int(1)},
                                                      3)
                          .and_then([x](const PowerSeries& s) {
                              return evaluate(s, Rational::from_int(x));
                          })
                          .transform([](const Rational& r) { return r.numerator(); });
                  },
                  wild, wild)
        .law("linear_system", system_law, entries, starts, fuzz::integers(1, 9))
        .law("second_order", higher_law, fuzz::integers(-4, 4), fuzz::integers(-4, 4),
             fuzz::integers(-4, 4), fuzz::integers(-4, 4), fuzz::integers(1, 9))
        .law("value", value_law, fuzz::vectors_of(fuzz::integers(-9, 9), 1, 10),
             fuzz::integers(-7, 7))
        .run();
}
