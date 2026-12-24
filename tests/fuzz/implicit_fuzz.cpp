// Fuzz tests for nimblecas.implicit (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are substitution of the series back into the equation, by the test's own
// evaluation of the polynomial, and composition of series.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.implicit;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

struct Term {
    std::int64_t c;
    std::array<std::int64_t, 3> e;
};

auto polynomials(std::size_t variables) -> fuzz::Domain<std::vector<Term>> {
    return fuzz::vectors_of(
        fuzz::Domain<Term>{[variables](fuzz::Source& s) {
            Term t{static_cast<std::int64_t>(s.below(9)) - 4, {0, 0, 0}};
            for (auto& e : t.e | std::views::take(variables)) {
                e = static_cast<std::int64_t>(s.below(3));
            }
            return t;
        }},
        1, 5);
}

auto to_expr(const std::vector<Term>& terms, std::span<const std::string> names) -> Expr {
    std::vector<Expr> sum;
    for (const auto& t : terms) {
        std::vector<Expr> factors{Expr::integer(t.c)};
        auto e = t.e.begin();
        for (const auto& name : names) {
            factors.push_back(Expr::symbol(name).pow(Expr::integer(*e++)));
        }
        sum.push_back(Expr::product(std::move(factors)));
    }
    return Expr::sum(std::move(sum));
}

auto value(const std::vector<Term>& terms, std::span<const BigRational> at) -> BigRational {
    BigRational total;
    for (const auto& t : terms) {
        auto product = q(t.c);
        auto e = t.e.begin();
        for (const auto& v : at) {
            product = product.multiply(v.pow(*e++).value_or(BigRational::from_int(-987654321)));
        }
        total = total.add(product);
    }
    return total;
}

auto series_value(const std::vector<Term>& terms, std::span<const BigPowerSeries> at)
    -> Result<BigPowerSeries> {
    const auto order = at.front().order();
    auto total = BigPowerSeries::zero(order);
        for (const auto& t : terms) {
            auto product = BigPowerSeries::constant(q(t.c), order);
            auto e = t.e.begin();
            for (const auto& v : at) {
                for (std::int64_t i = 0; i < *e; ++i) {
                    product = product * v;
                }
                ++e;
            }
            total = total + product;
        }
        return total;
}

auto is_zero(const BigPowerSeries& s) -> bool {
    return std::ranges::all_of(s.coefficients(), [](const BigRational& c) { return c.is_zero(); });
}

// F = P - P(x0, y0), so (x0, y0) is on the curve.
auto through(std::vector<Term> p, std::span<const BigRational> at) -> std::vector<Term> {
    const auto shift = value(p, at);
    const auto text = shift.to_string();
    std::int64_t c = 0;
    static_cast<void>(parse_number(text, c));
    p.push_back({-c, {0, 0, 0}});
    return p;
}

const std::vector<std::string> xy{"x", "y"};
const std::vector<std::string> xuv{"x", "u", "v"};

auto series_solves(const std::vector<Term>& p, std::int64_t x0, std::int64_t y0,
                   std::int64_t order) -> fuzz::Verdict {
    const std::array at{q(x0), q(y0)};
    const auto terms = through(p, at);
    const auto y = implicit_series(to_expr(terms, xy), "x", "y", q(x0), q(y0),
                                   static_cast<std::size_t>(order));
    if (!y) {
        // Refused exactly at a singular point.
        auto slope = BigRational{};
        for (const auto& t : terms) {
            if (t.e.at(1) > 0) {
                const auto pow_result = q(x0).pow(t.e.at(0));
                const auto pow_result_2 = q(y0).pow(t.e.at(1) - 1);
                if (!pow_result || !pow_result_2) { return "pow gives an error"; }
                slope = slope.add(q(t.c * t.e.at(1))
                                      .multiply(*pow_result)
                                      .multiply(*pow_result_2));
            }
        }
        return holds(y == std::unexpected(MathError::domain_error) && slope.is_zero(),
                     std::format("refused: {}", to_expr(terms, xy).to_string()));
    }
    const auto x = BigPowerSeries::from_coeffs({q(x0), q(1)},
                                               static_cast<std::size_t>(order));
    if (!x) { return "from_coeffs gives an error"; }
    const std::array values{*x, *y};
    return series_value(terms, values).transform([&](const auto& value) -> fuzz::Verdict { return holds(y->coefficient(0) == q(y0) && is_zero(value),
                 y->to_string()); }).value_or(fuzz::Verdict{"series_value gives an error"});
}

// Two independent routes: differentiating the equation, and solving it as a series.
auto derivative_matches_series(const std::vector<Term>& p, std::int64_t x0, std::int64_t y0,
                               std::int64_t order) -> fuzz::Verdict {
    const std::array at{q(x0), q(y0)};
    const auto f = to_expr(through(p, at), xy);
    const auto n = static_cast<std::size_t>(order);
    const auto y = implicit_series(f, "x", "y", q(x0), q(y0), n + 1);
    if (!y) {
        return fuzz::skip();
    }
    const auto d = implicit_derivative(f, "x", "y", n);
    if (!d) {
        // overflow, and the size budget of the expression, are documented refusals.
        return d == std::unexpected(MathError::overflow) || d == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{"derivative refused"};
    }
    const std::unordered_map<std::string, double> point{{"x", static_cast<double>(x0)},
                                                        {"y", static_cast<double>(y0)}};
    const auto v = eval_double(*d, point);
    double want = y->coefficient(n).to_double();
    for (std::size_t i = 2; i <= n; ++i) {
        want *= static_cast<double>(i);
    }
    return holds(v && std::abs(*v - want) <= 1e-6 * (1.0 + std::abs(want)),
                 std::format("{} is not {}: {}", v.value_or(0), want, f.to_string()));
}

auto system_solves(const std::vector<Term>& p, const std::vector<Term>& r, std::int64_t x0,
                   std::int64_t u0, std::int64_t v0, std::int64_t order) -> fuzz::Verdict {
    const std::array at{q(x0), q(u0), q(v0)};
    const auto f = through(p, at);
    const auto g = through(r, at);
    const auto s = implicit_series_system({to_expr(f, xuv), to_expr(g, xuv)},
                                          {q(x0), q(u0), q(v0)}, static_cast<std::size_t>(order));
    if (!s) {
        return s == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto x = BigPowerSeries::from_coeffs({q(x0), q(1)},
                                               static_cast<std::size_t>(order));
    if (!x) { return "from_coeffs gives an error"; }
    const std::array values{*x, s->u, s->v};
    return zip_results(series_value(f, values), series_value(g, values)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(is_zero(first) && is_zero(second),
                 "does not solve the system"); })).value_or(fuzz::Verdict{"series_value gives an error"});
}

auto series_of(std::vector<std::int64_t> c, std::int64_t first) -> Result<BigPowerSeries> {
    std::vector<BigRational> out{q(first)};
    for (const auto v : c) {
        out.push_back(q(v));
    }
    const auto n = out.size();
    return BigPowerSeries::from_coeffs(std::move(out), n);
}

auto lagrange_solves(const std::vector<std::int64_t>& tail, std::int64_t phi0,
                     const std::vector<std::int64_t>& h_tail, std::int64_t h0) -> fuzz::Verdict {
    const auto phi = series_of(tail, phi0);
    const auto h = series_of(h_tail, h0);
    if (!phi || !h) { return "series_of gives an error"; }
    const auto identity = BigPowerSeries::variable(phi->order() + 1);
    const auto w = identity ? lagrange_inversion(*phi, *identity)
                            : make_error<BigPowerSeries>(MathError::domain_error);
    if (phi0 == 0) {
        return holds(!w, "accepted phi(0) = 0");
    }
    if (!w) {
        return std::string{"refused"};
    }
    // w = x phi(w), at the order of w.
    const auto c = phi->coefficients();
    const auto longer = BigPowerSeries::from_coeffs({c.begin(), c.end()}, w->order());
    if (!longer) { return "from_coeffs gives an error"; }
    const auto right = longer->compose(*w).and_then([&](const auto& value) { return identity->multiply(value); });
    if (!right) { return "compose gives an error"; }
    if (!right->is_equal(*w)) {
        return std::format("w != x phi(w): {}", w->to_string());
    }
    const auto composed = lagrange_inversion(*phi, *h);
    if (!composed) {
        return std::string{"refused H"};
    }
    const auto n = composed->order();
    const auto hc = h->coefficients();
    const auto wc = w->coefficients();
    const auto from_coeffs_result = BigPowerSeries::from_coeffs({hc.begin(), hc.end()}, n);
    const auto from_coeffs_result_2 = BigPowerSeries::from_coeffs({wc.begin(), wc.end()}, n);
    if (!from_coeffs_result || !from_coeffs_result_2) { return "from_coeffs gives an error"; }
    const auto direct = from_coeffs_result->compose(*from_coeffs_result_2);
    return holds(direct && direct->is_equal(*composed), composed->to_string());
}

// Any expression, any point and any order.
auto any_series(std::size_t order) -> fuzz::Domain<std::vector<BigRational>> {
    return {[order, c = fuzz::big_rationals(3)](fuzz::Source& s) {
        std::vector<BigRational> out(1 + s.below(order));
        std::ranges::generate(out, [&] { return s.chance(0.3) ? BigRational{} : c.draw(s); });
        return out;
    }};
}

// Mostly polynomials without a constant term, so that the origin is on the curve; the rest are
// arbitrary expressions.
auto curves() -> fuzz::Domain<Expr> {
    return {[terms = polynomials(2), other = fuzz::expressions(3)](fuzz::Source& s) {
        if (s.chance(0.3)) {
            return other.draw(s);
        }
        auto p = terms.draw(s);
        std::erase_if(p, [](const Term& t) { return t.e == std::array<std::int64_t, 3>{}; });
        p.push_back({1 + static_cast<std::int64_t>(s.below(3)), {0, 1, 0}});
        return to_expr(p, std::vector<std::string>{"x", "y"});
    }};
}

// The second equation of a system, in the second unknown z.
auto system_curves() -> fuzz::Domain<Expr> {
    return {[terms = polynomials(2)](fuzz::Source& s) {
        auto p = terms.draw(s);
        std::erase_if(p, [](const Term& t) { return t.e == std::array<std::int64_t, 3>{}; });
        p.push_back({1 + static_cast<std::int64_t>(s.below(3)), {0, 1, 0}});
        return to_expr(p, std::vector<std::string>{"x", "z"});
    }};
}

}  // namespace

auto main() -> int {
    const auto point = fuzz::integers(-2, 2);
    const auto expr = fuzz::expressions(3);
    const auto value = fuzz::big_rationals(4);
    const auto origin = fuzz::mixed(fuzz::one_of(std::vector{BigRational{}}), value, 0.2);
    // Small orders, and now and then one at the limits.
    const auto orders = fuzz::mixed(fuzz::integers(-1, 16), fuzz::integers(17, 140), 0.1);
    const auto series = fuzz::mixed(any_series(12), any_series(40), 0.1);
    const auto tail = fuzz::vectors_of(fuzz::integers(-5, 5), 0, 8);
    return fuzz::Suite("fuzz: nimblecas.implicit", 200)
        .function("implicit_derivative",
                  [](const Expr& f, std::int64_t order) {
                      return implicit_derivative(f, "x", "y", static_cast<std::size_t>(order));
                  },
                  expr, fuzz::integers(-1, 9))
        .function("implicit_series",
                  [](const Expr& f, const BigRational& x0, std::int64_t order) {
                      return implicit_series(f, "x", "y", x0, BigRational{},
                                             static_cast<std::size_t>(order));
                  },
                  curves(), origin, orders)
        .function("implicit_series_system",
                  [](const Expr& f, const Expr& g, const BigRational& x0, std::int64_t order) {
                      return implicit_series_system({f, g, "x", "y", "z"},
                                                    {x0, BigRational{}, BigRational{}},
                                                    static_cast<std::size_t>(order));
                  },
                  curves(), system_curves(), origin, orders)
        .function("lagrange_inversion",
                  [](const std::vector<BigRational>& a, const std::vector<BigRational>& b) {
                      return zip_results(BigPowerSeries::from_coeffs(a, a.size()), BigPowerSeries::from_coeffs(b, b.size()))
                          .and_then(unpacked([](const BigPowerSeries& x, const BigPowerSeries& y) { return lagrange_inversion(x, y); }));
                  },
                  series, series)
        .law("implicit_series_solves", series_solves, polynomials(2), point, point,
             fuzz::integers(1, 9))
        .law("implicit_derivative_matches_series", derivative_matches_series, polynomials(2), point,
             point, fuzz::integers(1, 4))
        .law("implicit_series_system_solves", system_solves, polynomials(3), polynomials(3), point,
             point, point, fuzz::integers(1, 6))
        .law("lagrange_inversion_solves", lagrange_solves, tail, fuzz::integers(-3, 3), tail,
             fuzz::integers(-3, 3))
        .run();
}
