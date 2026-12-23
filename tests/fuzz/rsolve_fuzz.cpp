// Fuzz tests for nimblecas.rsolve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is direct iteration of the recurrence, which is exact.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.matrix;
import nimblecas.ratpoly;
import nimblecas.rsolve;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto close(double a, double b) -> bool { return std::abs(a - b) <= 1e-6 * (1.0 + std::abs(b)); }

// ---- domains -------------------------------------------------------------------------------

auto small_polys(std::size_t max_size) -> fuzz::Domain<BigRationalPoly> {
    return fuzz::mapped(fuzz::vectors_of(fuzz::small_rationals(4), 0, max_size),
                        [](const std::vector<Rational>& c) {
                            return BigRationalPoly::from_ratpoly(RationalPoly::from_coeffs(c));
                        });
}

// Monic factors of degree 1 and 2, so the roots are rational, surds or complex pairs.
auto split_polys() -> fuzz::Domain<BigRationalPoly> {
    const auto factor = fuzz::mapped(
        fuzz::vectors_of(fuzz::small_rationals(3), 1, 2), [](std::vector<Rational> c) {
            c.push_back(Rational::from_int(1));
            return BigRationalPoly::from_ratpoly(RationalPoly::from_coeffs(c));
        });
    return fuzz::mapped(fuzz::vectors_of(factor, 1, 3),
                        [](const std::vector<BigRationalPoly>& factors) {
                            auto p = BigRationalPoly::constant(q(1));
                            for (const auto& f : factors) {
                                p = p.multiply(f);
                            }
                            return p;
                        });
}

auto forcings() -> fuzz::Domain<std::vector<ForcingTerm>> {
    const auto bases = fuzz::small_rationals(3);
    return fuzz::vectors_of(
        fuzz::Domain<ForcingTerm>{[polys = small_polys(3), bases](fuzz::Source& s) {
            const auto p = polys.draw(s);
            const auto b = BigRationalPoly::from_ratpoly(
                               RationalPoly::constant(bases.draw(s)))
                               .coefficient(0);
            return ForcingTerm{p, b};
        }},
        0, 2);
}

auto recurrences() -> fuzz::Domain<LinearRecurrence> {
    return {[chi = split_polys(), values = fuzz::small_rationals(5),
             forcing = forcings()](fuzz::Source& s) {
        const auto p = chi.draw(s);
        LinearRecurrence r;
        for (const auto& c : p.coefficients() | std::views::reverse | std::views::drop(1)) {
            r.coefficients.push_back(c.negate());
            r.initial.push_back(BigRationalPoly::from_ratpoly(
                                    RationalPoly::constant(values.draw(s)))
                                    .coefficient(0));
        }
        r.forcing = forcing.draw(s);
        return r;
    }};
}

auto describe(const LinearRecurrence& r) -> std::string {
    std::string out = "c =";
    for (const auto& c : r.coefficients) {
        out += " " + c.to_string();
    }
    out += ", a =";
    for (const auto& a : r.initial) {
        out += " " + a.to_string();
    }
    for (const auto& f : r.forcing) {
        out += std::format(", ({}) ({})^n", f.polynomial.to_string("n"), f.base.to_string());
    }
    return out;
}

// Recurrences with nothing arranged: wrong sizes, large constants, any forcing.
auto any_recurrences() -> fuzz::Domain<LinearRecurrence> {
    return {[values = fuzz::mixed(fuzz::big_rationals(2), fuzz::big_rationals(30), 0.1),
             forcing = forcings()](fuzz::Source& s) {
        LinearRecurrence r;
        const auto order = s.below(7);
        for (std::uint64_t i = 0; i < order; ++i) {
            r.coefficients.push_back(values.draw(s));
            r.initial.push_back(values.draw(s));
        }
        if (s.chance(0.1)) {
            r.initial.push_back(values.draw(s));
        }
        r.forcing = forcing.draw(s);
        return r;
    }};
}

auto first_order_recurrences() -> fuzz::Domain<FirstOrderRecurrence> {
    return {[p = fuzz::Arbitrary<BigRationalPoly>::make(), small = small_polys(3),
             value = fuzz::big_rationals(6),
             start = fuzz::Arbitrary<std::int64_t>::make()](fuzz::Source& s) {
        const auto draw = [&] { return s.chance(0.2) ? p.draw(s) : small.draw(s); };
        return FirstOrderRecurrence{draw(),     draw(),
                                    draw(),     draw(),
                                    s.chance(0.1) ? start.draw(s) : 1, value.draw(s)};
    }};
}

// ---- laws ----------------------------------------------------------------------------------

auto nth_term_matches_iteration(const LinearRecurrence& r, std::int64_t n) -> fuzz::Verdict {
    const auto terms = linear_iterate(r, n + 1);
    const auto term = linear_nth_term(r, n);
    if (!terms || !term) {
        return fuzz::Verdict{std::format("refused: {}", describe(r))};
    }
    return holds(*term == terms->back(), describe(r));
}

auto closed_form_matches_iteration(const LinearRecurrence& r, std::int64_t n) -> fuzz::Verdict {
    const auto closed = solve_linear_recurrence(r);
    if (!closed) {
        return fuzz::Verdict{std::format("{}: {}", to_string_view(closed.error()), describe(r))};
    }
    const auto at = closed->valid_from + n;
    const auto value = closed->value(at);
    const auto terms = linear_iterate(r, at + 1);
    return holds(value && terms && *value == terms->back(), describe(r));
}

auto expression_matches_iteration(const LinearRecurrence& r, std::int64_t n) -> fuzz::Verdict {
    const auto closed = solve_linear_recurrence(r);
    if (!closed) {
        return fuzz::skip();
    }
    const auto expression = closed->to_expr("n");
    if (!expression) {
        return fuzz::skip();
    }
    const auto at = closed->valid_from + n;
    const auto value = eval_double(*expression, "n", static_cast<double>(at));
    const auto terms = linear_iterate(r, at + 1);
    if (!value || !terms) {
        return fuzz::Verdict{std::format("not evaluated: {}", expression->to_string())};
    }
    return holds(close(*value, terms->back().to_double()),
                 std::format("{}: {} at {} = {}, not {}", describe(r), expression->to_string(), at,
                             *value, terms->back().to_double()));
}

auto spectral_factors_rebuild(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto factors = spectral_factors(p);
    if (!factors) {
        return fuzz::Verdict{std::string{to_string_view(factors.error())}};
    }
    auto product = BigRationalPoly::constant(p.leading_coefficient());
    for (const auto& f : *factors) {
        const auto factor =
            f.radicand.is_zero()
                ? BigRationalPoly::from_coeffs({f.u.negate(), q(1)})
                : BigRationalPoly::from_coeffs(
                      {f.u.multiply(f.u).subtract(f.v.multiply(f.v).multiply(f.radicand)),
                       f.u.multiply(q(-2)), q(1)});
        if (!f.radicand.is_zero() && f.v.sign() <= 0) {
            return std::string{"v is not positive"};
        }
        for (std::size_t i = 0; i < f.multiplicity; ++i) {
            product = product.multiply(factor);
        }
    }
    return holds(product.is_equal(p), product.to_string());
}

auto rational_expr_value(const BigRational& v) -> fuzz::Verdict {
    const auto e = rational_expr(v);
    if (!e) {
        return fuzz::skip();
    }
    const auto x = eval_double(*e, "n", 0.0);
    return holds(x && close(*x, v.to_double()), e->to_string());
}

// The value of an expression holding Sum and Product over an integer index.
auto evaluate(const Expr& e) -> std::optional<double> {
    return std::visit(
        [&e]<typename T>(const T& node) -> std::optional<double> {
            if constexpr (std::is_same_v<T, AddNode> || std::is_same_v<T, MulNode>) {
                constexpr bool add = std::is_same_v<T, AddNode>;
                double total = add ? 0.0 : 1.0;
                const auto& parts = [&]() -> const std::vector<Expr>& {
                    if constexpr (add) {
                        return node.terms;
                    } else {
                        return node.factors;
                    }
                }();
                for (const auto& part : parts) {
                    const auto v = evaluate(part);
                    if (!v) {
                        return std::nullopt;
                    }
                    total = add ? total + *v : total * *v;
                }
                return total;
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                const bool sum = node.name == "Sum";
                const auto low = evaluate(node.args.at(2));
                const auto high = evaluate(node.args.at(3));
                if (!low || !high) {
                    return std::nullopt;
                }
                double total = sum ? 0.0 : 1.0;
                for (auto i = std::llround(*low); i <= std::llround(*high); ++i) {
                    const auto v = evaluate(substitute(node.args.at(0), node.args.at(1),
                                                       Expr::integer(i)));
                    if (!v) {
                        return std::nullopt;
                    }
                    total = sum ? total + *v : total * *v;
                }
                return total;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto base = evaluate(node.base);
                const auto exponent = evaluate(node.exponent);
                if (!base || !exponent) {
                    return std::nullopt;
                }
                return std::pow(*base, *exponent);
            } else {
                const auto v = eval_double(e, "n", 0.0);
                return v ? std::optional{*v} : std::nullopt;
            }
        },
        e.node().value);
}

auto first_order_law(const BigRationalPoly& p, const BigRationalPoly& d, const BigRationalPoly& r,
                     std::int64_t start, std::int64_t steps) -> fuzz::Verdict {
    const auto one = BigRationalPoly::constant(q(1));
    const auto s = solve_first_order({p, d, r, one, start, q(3)});
    if (!s) {
        return s == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto at = start + steps;
    const auto a = s->term(at);
    const auto next = s->term(at + 1);
    const auto pv = p.evaluate(q(at));
    const auto dv = d.evaluate(q(at));
    const auto rv = r.evaluate(q(at));
    if (!a || !next || !pv || !dv || !rv) {
        return std::string{"not evaluated"};
    }
    const auto ratio = pv->divide(*dv);
    if (!ratio || *next != ratio->multiply(*a).add(*rv)) {
        return std::string{"term does not satisfy the recurrence"};
    }
    const auto closed =
        evaluate(substitute(s->closed, Expr::symbol("n"), Expr::integer(at)));
    return holds(closed && close(*closed, a->to_double()),
                 std::format("{} is not {}", closed.value_or(0), a->to_double()));
}

auto system_law(const Matrix& a, const std::vector<Rational>& b, const std::vector<Rational>& x0,
                std::int64_t n) -> fuzz::Verdict {
    const auto big = BigMatrix::from_matrix(a);
    if (!big) {
        return fuzz::skip();
    }
    const auto widen = [&a](const std::vector<Rational>& v) {
        const auto p = BigRationalPoly::from_ratpoly(RationalPoly::from_coeffs(v));
        std::vector<BigRational> out;
        for (std::size_t i = 0; i < a.rows(); ++i) {
            out.push_back(p.coefficient(i));
        }
        return out;
    };
    const auto add = widen(b);
    auto x = widen(x0);
    const auto result = linear_system_term(*big, add, x, n);
    for (std::int64_t step = 0; step < n; ++step) {
        std::vector<BigRational> next = add;
        std::size_t i = 0;
        for (auto& value : next) {
            std::size_t j = 0;
            for (const auto& old : x) {
                value = value.add(big->at(i, j++).multiply(old));
            }
            ++i;
        }
        x = std::move(next);
    }
    return holds(result && *result == x, "disagrees with iteration");
}

auto master_law(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t k) -> fuzz::Verdict {
    const auto r = master_theorem(q(a), q(b), q(c), k);
    const double critical = std::log(static_cast<double>(a)) / std::log(static_cast<double>(b));
    const bool equal = std::abs(critical - static_cast<double>(c)) < 1e-9;
    if (!r) {
        return holds(equal && k < 0 && r == std::unexpected(MathError::not_implemented), "refused");
    }
    const double n = 1e6;
    const double log_n = std::log(n);
    double expected = std::pow(n, critical);
    if (equal) {
        expected = std::pow(n, static_cast<double>(c)) * std::pow(log_n, static_cast<double>(k + 1));
    } else if (static_cast<double>(c) > critical) {
        expected = std::pow(n, static_cast<double>(c)) * std::pow(log_n, static_cast<double>(k));
    }
    const auto value = eval_double(r->theta, "n", n);
    return holds(value && std::abs(*value - expected) <= 1e-8 * expected, r->theta.to_string());
}

// y(n+1) num(n)/den(n) - y(n) = 1 at integers away from the poles.
auto telescopes(const GosperResult& r, const BigRationalPoly& num, const BigRationalPoly& den)
    -> bool {
    for (std::int64_t n = 20; n < 26; ++n) {
        const auto value = [](const BigRationalPoly& p, std::int64_t at) {
            return p.evaluate(q(at)).value_or(BigRational{});
        };
        const auto y = value(r.y_num, n).divide(value(r.y_den, n));
        const auto next = value(r.y_num, n + 1).divide(value(r.y_den, n + 1));
        const auto ratio = value(num, n).divide(value(den, n));
        if (!y || !next || !ratio) {
            continue;
        }
        if (next->multiply(*ratio).subtract(*y) != q(1)) {
            return false;
        }
    }
    return true;
}

auto gosper_is_sound(const BigRationalPoly& num, const BigRationalPoly& den) -> fuzz::Verdict {
    if (num.is_zero() || den.is_zero()) {
        return holds(!gosper(num, den), "accepted zero");
    }
    const auto r = gosper(num, den);
    if (!r) {
        return fuzz::Verdict{std::string{to_string_view(r.error())}};
    }
    return holds(!r->summable || telescopes(*r, num, den), "does not telescope");
}

// Completeness: t(n) = T(n+1) - T(n) for T(n+1)/T(n) = a/b has t(n+1)/t(n) =
// a(n) (a(n+1) - b(n+1)) / (b(n+1) (a(n) - b(n))), so it must be found summable.
auto gosper_is_complete(const BigRationalPoly& a, const BigRationalPoly& b) -> fuzz::Verdict {
    if (a.is_zero() || b.is_zero() || a.is_equal(b)) {
        return fuzz::skip();
    }
    const auto next = [](const BigRationalPoly& p) {
        const auto step = BigRationalPoly::from_coeffs({q(1), q(1)});
        BigRationalPoly out;
        for (const auto& c : p.coefficients() | std::views::reverse) {
            out = out.multiply(step).add(BigRationalPoly::constant(c));
        }
        return out;
    };
    const auto difference = next(a).subtract(next(b));
    if (difference.is_zero()) {
        return fuzz::skip();
    }
    const auto num = a.multiply(difference);
    const auto den = next(b).multiply(a.subtract(b));
    const auto r = gosper(num, den);
    if (!r) {
        return fuzz::Verdict{std::string{to_string_view(r.error())}};
    }
    return holds(r->summable && telescopes(*r, num, den), "antidifference not found");
}

// Completeness again, from the answer's side: for any rational y the ratio
// (1 + y(n)) / y(n+1) is that of a term t with antidifference y t.
auto gosper_finds_any_y(const BigRationalPoly& y_num, const BigRationalPoly& y_den)
    -> fuzz::Verdict {
    if (y_num.is_zero() || y_den.is_zero() || y_num.add(y_den).is_zero()) {
        return fuzz::skip();
    }
    const auto next = [](const BigRationalPoly& p) {
        const auto step = BigRationalPoly::from_coeffs({q(1), q(1)});
        BigRationalPoly out;
        for (const auto& c : p.coefficients() | std::views::reverse) {
            out = out.multiply(step).add(BigRationalPoly::constant(c));
        }
        return out;
    };
    const auto num = y_num.add(y_den).multiply(next(y_den));
    const auto den = next(y_num).multiply(y_den);
    const auto r = gosper(num, den);
    if (!r) {
        return r == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::string{to_string_view(r.error())}};
    }
    return holds(r->summable && telescopes(*r, num, den),
                 std::format("y = ({}) / ({}) not found", y_num.to_string("n"),
                             y_den.to_string("n")));
}

// Products of linear factors with small integer and half-integer roots.
auto linear_products() -> fuzz::Domain<BigRationalPoly> {
    return fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(-6, 6), 1, 4), [](const std::vector<std::int64_t>& roots) {
            auto p = BigRationalPoly::constant(q(roots.front() % 2 == 0 ? 1 : 2));
            for (const auto root : roots | std::views::drop(1)) {
                p = p.multiply(BigRationalPoly::from_coeffs({q(root), q(2 - (root & 1))}));
            }
            return p;
        });
}

// Products of n + k + r/p for a large prime p. The other domains have small denominators only, so
// no coefficient there vanishes modulo a prime that a modular step would pick.
auto prime_denominator_products() -> fuzz::Domain<BigRationalPoly> {
    return {[](fuzz::Source& s) {
        constexpr std::array<std::int64_t, 6> primes{998244353,  999999937,  1000000007,
                                                     1000000009, 1000000021, 2147483647};
        const auto p = primes.at(static_cast<std::size_t>(s.below(primes.size())));
        auto out = BigRationalPoly::constant(q(1));
        const auto factors = 1 + s.below(2);
        for (std::uint64_t i = 0; i < factors; ++i) {
            const auto k = static_cast<std::int64_t>(s.below(7)) - 3;
            const auto r = static_cast<std::int64_t>(s.below(3));
            const auto fraction =
                BigRational::make(BigInt::from_i64(r), BigInt::from_i64(p)).value_or(q(0));
            out = out.multiply(BigRationalPoly::from_coeffs({q(k).add(fraction), q(1)}));
        }
        return out;
    }};
}

}  // namespace

auto main() -> int {
    const auto r = recurrences();
    const auto constant = fuzz::big_rationals(4);
    const auto entries = fuzz::vectors_of(fuzz::big_rationals(3), 0, 4);
    const auto any_size = fuzz::mixed(fuzz::integers(-3, 300),
                                      fuzz::Arbitrary<std::int64_t>::make(), 0.2);
    const auto vector = fuzz::vectors_of(fuzz::small_rationals(4), 0, 3);
    return fuzz::Suite("fuzz: nimblecas.rsolve", 300)
        .function("linear_iterate", linear_iterate, any_recurrences(), any_size)
        .function("linear_nth_term", linear_nth_term, any_recurrences(), any_size)
        .function("solve_linear_recurrence", solve_linear_recurrence, any_recurrences())
        .function("spectral_factors", spectral_factors,
                  fuzz::Arbitrary<BigRationalPoly>::make())
        .function("rational_expr", rational_expr, fuzz::big_rationals(30))
        .function("solve_first_order", solve_first_order, first_order_recurrences())
        .function("linear_system_term",
                  [](const BigMatrix& a, const std::vector<BigRational>& b,
                     const std::vector<BigRational>& x0, std::int64_t n) {
                      return linear_system_term(a, b, x0, n);
                  },
                  fuzz::Arbitrary<BigMatrix>::make(), entries, entries, any_size)
        .function("master_theorem", master_theorem, constant, constant, constant,
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("gosper", gosper, fuzz::Arbitrary<BigRationalPoly>::make(),
                  fuzz::Arbitrary<BigRationalPoly>::make())
        .law("linear_nth_term_matches_linear_iterate", nth_term_matches_iteration, r,
             fuzz::integers(0, 60))
        .law("solve_linear_recurrence_value", closed_form_matches_iteration, r,
             fuzz::integers(0, 40))
        .law("to_expr_matches", expression_matches_iteration, r, fuzz::integers(0, 8))
        .law("spectral_factors_rebuild", spectral_factors_rebuild, split_polys())
        .law("rational_expr_value", rational_expr_value, fuzz::big_rationals(12))
        .law("solve_first_order_term", first_order_law, small_polys(3), small_polys(2),
             small_polys(3), fuzz::integers(0, 3), fuzz::integers(0, 6))
        .law("linear_system_term_iterates", system_law,
             fuzz::square_matrices(3, fuzz::small_rationals(4)), vector, vector,
             fuzz::integers(0, 12))
        .law("master_theorem_exponent", master_law, fuzz::integers(1, 16), fuzz::integers(2, 5),
             fuzz::integers(0, 4), fuzz::integers(-2, 3))
        .law("gosper_sound", gosper_is_sound, small_polys(4), small_polys(4))
        .law("gosper_sound_factored", gosper_is_sound, linear_products(), linear_products())
        .law("gosper_complete", gosper_is_complete, linear_products(), linear_products())
        .law("gosper_complete_from_y", gosper_finds_any_y, small_polys(4), small_polys(3))
        .law("gosper_complete_prime_denominators", gosper_finds_any_y,
             prime_denominator_products(), prime_denominator_products())
        .run();
}
