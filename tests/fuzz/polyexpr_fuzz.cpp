// Fuzz tests for nimblecas.polyexpr.
// @author Olumuyiwa Oluwasanmi
//
// A polynomial must survive the trip through an expression, a common factor must divide the
// gcd, and the square-free factors must multiply back to the input.

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.symbolic;
import nimblecas.polyexpr;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;

// Value at x of the coefficients c_0, c_1, ...
[[nodiscard]] auto at(std::span<const std::int64_t> c, std::int64_t x) -> std::int64_t {
    std::int64_t acc = 0;
    for (const std::int64_t v : std::views::reverse(c)) {
        acc = acc * x + v;
    }
    return acc;
}

[[nodiscard]] auto written(const Ints& c) -> Expr {
    std::vector<Expr> terms{Expr::integer(0)};
    for (std::size_t p = 0; p < c.size(); ++p) {
        terms.push_back(Expr::product(
            {Expr::integer(c.at(p)),
             Expr::power(Expr::symbol("x"), Expr::integer(static_cast<std::int64_t>(p)))}));
    }
    return Expr::sum(std::move(terms));
}

auto round_trip(const Ints& c, std::int64_t k) -> fuzz::Verdict {
    const auto p = to_polynomial(Expr::power(written(c), Expr::integer(k)), "x");
    if (!p) {
        return "refused";
    }
    for (const std::int64_t x : {-2, -1, 0, 1, 3}) {
        std::int64_t want = 1;
        for (std::int64_t i = 0; i < k; ++i) {
            want *= at(c, x);
        }
        if (at(p->coefficients(), x) != want) {
            return std::format("value at {}", x);
        }
    }
    const auto again = to_polynomial(from_polynomial(*p, "x"), "x");
    return again && again->is_equal(*p) ? fuzz::pass() : fuzz::Verdict{"changed on the way back"};
}

auto common_factor(const Ints& a, const Ints& b, std::int64_t root) -> fuzz::Verdict {
    const Expr shared = written({-root, 1});
    const auto got = polynomial_gcd(Expr::product({shared, written(a)}),
                                    Expr::product({shared, written(b)}), "x");
    if (!got) {
        return fuzz::skip();
    }
    const auto g = to_polynomial(*got, "x");
    if (!g) {
        return "the gcd is no polynomial";
    }
    if (g->is_zero()) {
        const auto pa = to_polynomial(written(a), "x");
        const auto pb = to_polynomial(written(b), "x");
        return pa && pb && pa->is_zero() && pb->is_zero() ? fuzz::pass()
                                                          : fuzz::Verdict{"zero gcd"};
    }
    return at(g->coefficients(), root) == 0 ? fuzz::pass()
                                            : fuzz::Verdict{"the shared factor is missing"};
}

auto factors(std::int64_t r, std::int64_t s, std::int64_t i, std::int64_t j,
             std::int64_t scale) -> fuzz::Verdict {
    const Expr u = Expr::product({Expr::integer(scale),
                                  Expr::power(written({-r, 1}), Expr::integer(i)),
                                  Expr::power(written({-s, 1}), Expr::integer(j))});
    const auto got = square_free_factor(u, "x");
    if (!got) {
        return fuzz::skip();
    }
    for (const std::int64_t x : {-5, 2, 7}) {
        std::int64_t whole = 1;
        for (const auto& [factor, multiplicity] : *got) {
            const auto p = to_polynomial(factor, "x");
            if (!p || multiplicity < 1) {
                return "bad factor";
            }
            for (std::int64_t k = 0; k < multiplicity; ++k) {
                whole *= at(p->coefficients(), x);
            }
        }
        // The content of u may be left out of the factors.
        std::int64_t want = scale;
        for (std::int64_t k = 0; k < i; ++k) {
            want *= x - r;
        }
        for (std::int64_t k = 0; k < j; ++k) {
            want *= x - s;
        }
        if (whole != want && whole * scale != want) {
            return std::format("at {}: {} and {}", x, whole, want);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto wild = fuzz::one_of(
        Ints{least, -2, -1, 0, 1, 2, 63, 64, 10000, 10001, 1'000'000'000, most});
    const auto powers = fuzz::mapped(fuzz::vectors_of(wild, 3, 3), [](const Ints& v) {
        const Expr base = Expr::sum(
            {Expr::integer(v.at(0)),
             Expr::power(Expr::symbol("x"), Expr::integer(std::abs(v.at(1) % 3)))});
        return Expr::power(base, Expr::integer(v.at(2)));
    });
    const auto any = fuzz::mixed(fuzz::Arbitrary<Expr>::make(), powers, 0.4);
    const auto names = fuzz::one_of(std::vector<std::string>{"", "x", "y"});
    const auto small = fuzz::vectors_of(fuzz::integers(-4, 4), 0, 4);

    return fuzz::Suite("fuzz: nimblecas.polyexpr", 400)
        .function("to_polynomial",
                  [](const Expr& e, const std::string& v) {
                      return to_polynomial(e, v).transform(
                          [](const Polynomial& p) { return p.degree(); });
                  },
                  any, names)
        .function("from_polynomial",
                  [](const Ints& c, const std::string& v) {
                      return from_polynomial(Polynomial(c), v).to_string();
                  },
                  fuzz::vectors_of(wild, 0, 5), names)
        .function("polynomial_gcd",
                  [](const Expr& a, const Expr& b, const std::string& v) {
                      return polynomial_gcd(a, b, v).transform(
                          [](const Expr& e) { return e.to_string(); });
                  },
                  powers, powers, names)
        .function("square_free_factor",
                  [](const Expr& e, const std::string& v) {
                      return square_free_factor(e, v).transform(
                          [](const auto& f) { return f.size(); });
                  },
                  powers, names)
        .law("round_trip", round_trip, small, fuzz::integers(0, 4))
        .law("common_factor", common_factor, small, small, fuzz::integers(-3, 3))
        .law("factors", factors, fuzz::integers(-3, 3), fuzz::integers(-3, 3),
             fuzz::integers(0, 3), fuzz::integers(0, 3), fuzz::integers(1, 5))
        .run();
}
