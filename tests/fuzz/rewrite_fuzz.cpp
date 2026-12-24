// Fuzz tests for nimblecas.rewrite (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A rewrite must not change the value of an expression, only its form. Two references are used.
//   * The rational-algebra rewrites (together, cancel, numerator, collect, factor_terms, apart,
//     complete_square, factor_polynomial, simplify_assuming) keep every function application as an
//     opaque atom, so the EXACT value at rational points (nimblecas.fuzz_exact::exact_value, which
//     reads a function as a fixed value of its name and argument) is identical on both sides -- a
//     float-free check with no cancellation.
//   * The function-specific identities (expand_log, expand_power, expand_trig, expand_complex) hold
//     for the ACTUAL functions, which the arbitrary-function model cannot see, so they are checked
//     NUMERICALLY on structured small inputs where the identity applies.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.rewrite;
import nimblecas.evalnum;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// Exact value at several rational points in x and y; both sides defined -> equal exactly. Skips when
// no point leaves both defined (a cancelled pole, say).
auto same_exact(const Expr& a, const Expr& b) -> fuzz::Verdict {
    bool compared = false;
    for (const auto& [xn, xd, yn, yd] : std::initializer_list<std::array<std::int64_t, 4>>{
             {1, 2, 1, 3}, {2, 1, 3, 1}, {5, 3, 7, 2}, {1, 1, 4, 5}, {3, 7, 2, 9}, {4, 1, 1, 6}}) {
        const auto x = BigRational::make(BigInt::from_i64(xn), BigInt::from_i64(xd));
        const auto y = BigRational::make(BigInt::from_i64(yn), BigInt::from_i64(yd));
        if (!x || !y) {
            continue;
        }
        const auto va = fuzz::exact_value(a, *x, *y);
        const auto vb = fuzz::exact_value(b, *x, *y);
        if (va && vb) {
            compared = true;
            if (!(*va == *vb)) {
                return "the value changed";
            }
        }
    }
    return compared ? fuzz::pass() : fuzz::skip();
}

auto exact_preserving(const Result<Expr>& got, const Expr& input) -> fuzz::Verdict {
    return got ? same_exact(input, *got) : fuzz::skip();
}

// Numeric value at small positive real points; used for the function-specific identities.
auto same_numeric(const Expr& a, const Expr& b) -> fuzz::Verdict {
    bool compared = false;
    for (const auto& [x, y] : std::initializer_list<std::pair<double, double>>{
             {0.7, 1.3}, {1.9, 0.4}, {2.6, 3.1}, {0.25, 1.75}}) {
        const std::unordered_map<std::string, double> binds{{"x", x}, {"y", y}};
        const auto va = eval_double(a, binds);
        const auto vb = eval_double(b, binds);
        if (va && vb) {
            compared = true;
            if (std::abs(*va - *vb) > 1e-8 * (1.0 + std::abs(*va) + std::abs(*vb))) {
                return "the value changed";
            }
        }
    }
    return compared ? fuzz::pass() : fuzz::skip();
}

// --- random expression trees for the rational-algebra laws -----------------
auto trees() -> fuzz::Domain<Expr> { return fuzz::expressions(3); }

auto law_together(const Expr& e) -> fuzz::Verdict { return exact_preserving(together(e), e); }
auto law_cancel(const Expr& e) -> fuzz::Verdict { return exact_preserving(cancel(e), e); }
auto law_rational_form(const Expr& e) -> fuzz::Verdict {
    return rational_form(e).transform([&](const RationalForm& f) {
                               return same_exact(e, Expr::product({f.numerator, Expr::power(f.denominator, Expr::integer(-1))}));
                           }).value_or(fuzz::skip());
}
// The two parts are those of rational_form, and their quotient is e.
auto law_parts(const Expr& e) -> fuzz::Verdict {
    const auto parts = zip_results(numerator(e), denominator(e), rational_form(e));
    if (!parts) {
        return holds(!numerator(e) && !denominator(e) && !rational_form(e), "one of the three is refused");
    }
    return parts.transform([&](const auto& all) -> fuzz::Verdict {
        const auto& [top, bottom, form] = all;
        if (!(top == form.numerator) || !(bottom == form.denominator)) {
            return "not the parts of rational_form";
        }
        return same_exact(e, Expr::product({top, Expr::power(bottom, Expr::integer(-1))}));
    }).value_or(fuzz::skip());
}
auto law_factor_terms(const Expr& e) -> fuzz::Verdict { return exact_preserving(factor_terms(e), e); }
// Without assumptions the value stays. With the sign of x and the value of y it stays where they hold, and no
// abs, sign or root of the square of x is left.
auto law_assuming(const Expr& e, bool negative, std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    if (const auto plain = exact_preserving(simplify_assuming(e, {}), e); plain && *plain != fuzz::Suite::kSkipped) {
        return plain;
    }
    const Expr x = Expr::symbol("x");
    const Expr square = Expr::power(x, Expr::integer(2));
    const Expr f = Expr::sum({Expr::product({Expr::integer(a), Expr::apply("abs", {x})}), Expr::product({Expr::integer(b), Expr::apply("sign", {x}), Expr::symbol("y")}),
                              Expr::product({Expr::integer(c), Expr::apply("sqrt", {square})}), Expr::power(Expr::symbol("y"), Expr::integer(2))});
    const std::array facts{Assumption{.symbol = "x", .kind = negative ? AssumptionKind::negative : AssumptionKind::positive},
                           Assumption{.symbol = "y", .kind = AssumptionKind::equal, .value = Expr::integer(3)}};
    return simplify_assuming(f, facts).transform([&](const Expr& g) -> fuzz::Verdict {
        for (const double size : {0.5, 2.25}) {
            const std::unordered_map<std::string, double> at{{"x", negative ? -size : size}, {"y", 3.0}};
            const double want = eval_double(f, at).value_or(std::nan(""));
            if (!(std::abs(eval_double(g, at).value_or(std::nan("")) - want) <= 1e-12 * (1 + std::abs(want)))) {
                return "the value under the assumptions";
            }
        }
        const std::string text = g.to_string();
        return holds(!text.contains("abs") && !text.contains("sign") && !text.contains("sqrt") && !text.contains("y"), "an assumption was not used: " + text);
    }).value_or(fuzz::Verdict{"refused"});
}

// --- polynomials in x and y for the collect / coefficient laws -------------
// A polynomial sum of terms coeff * x^i * y^j with small integer coefficients and exponents.
auto poly_xy(const Codes& codes) -> Expr {
    std::vector<Expr> terms;
    for (std::span<const std::int64_t> rest{codes}; rest.size() >= 3; rest = rest.subspan(3)) {
        const std::int64_t coeff = rest[0] % 7 - 3;
        const auto i = static_cast<std::int64_t>(rest[1] % 3);
        const auto j = static_cast<std::int64_t>(rest[2] % 3);
        if (coeff == 0) {
            continue;
        }
        std::vector<Expr> factors{Expr::integer(coeff)};
        if (i > 0) {
            factors.push_back(Expr::power(Expr::symbol("x"), Expr::integer(i)));
        }
        if (j > 0) {
            factors.push_back(Expr::power(Expr::symbol("y"), Expr::integer(j)));
        }
        terms.push_back(Expr::product(std::move(factors)));
    }
    return terms.empty() ? Expr::integer(0) : Expr::sum(std::move(terms));
}

auto law_collect(const Codes& codes) -> fuzz::Verdict {
    const Expr e = poly_xy(codes);
    const std::array<std::string, 1> vars{"x"};  // y stays in the coefficients
    return exact_preserving(collect(e, vars), e);
}
// The coefficient of one power, against the terms that were put in.
auto law_one_coefficient(const Codes& codes, std::int64_t power) -> fuzz::Verdict {
    Codes chosen;  // the same terms without their power of x
    for (std::span<const std::int64_t> rest{codes}; rest.size() >= 3; rest = rest.subspan(3)) {
        if (rest[1] % 3 == power) {
            chosen.insert(chosen.end(), {rest[0], 0, rest[2]});
        }
    }
    return coefficient(poly_xy(codes), "x", static_cast<std::size_t>(power))
        .transform([&](const Expr& c) { return same_exact(c, poly_xy(chosen)); })
        .value_or(fuzz::Verdict{"refused"});
}
auto law_coefficient(const Codes& codes) -> fuzz::Verdict {
    const Expr e = poly_xy(codes);
    // Sum of coefficient(e, x, k) * x^k reconstructs e.
    auto list = coefficient_list(e, "x");
    if (!list) {
        return fuzz::skip();
    }
    std::vector<Expr> rebuilt;
    for (std::size_t k = 0; k < list->size(); ++k) {
        rebuilt.push_back(k == 0 ? list->at(k)
                                 : Expr::product({list->at(k), Expr::power(Expr::symbol("x"),
                                                                           Expr::integer(static_cast<std::int64_t>(k)))}));
    }
    return same_exact(e, rebuilt.empty() ? Expr::integer(0) : Expr::sum(std::move(rebuilt)));
}

// --- integer quadratics / rational functions in one variable ---------------
auto quadratic(std::int64_t a, std::int64_t b, std::int64_t c) -> Expr {
    const Expr x = Expr::symbol("x");
    return Expr::sum({Expr::product({Expr::integer(a), Expr::power(x, Expr::integer(2))}),
                      Expr::product({Expr::integer(b), x}), Expr::integer(c)});
}
auto law_complete_square(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    if (a == 0) {
        return fuzz::skip();
    }
    const Expr e = quadratic(a, b, c);
    return exact_preserving(complete_square(e, "x"), e);
}
auto law_factor_polynomial(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr e = quadratic(a, b, c);
    return exact_preserving(factor_polynomial(e, "x"), e);
}
auto law_apart(std::int64_t n0, std::int64_t n1, std::int64_t d0, std::int64_t d1, std::int64_t d2)
    -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr num = Expr::sum({Expr::integer(n0), Expr::product({Expr::integer(n1), x})});
    const Expr den = Expr::sum({Expr::integer(d0), Expr::product({Expr::integer(d1), x}),
                                Expr::product({Expr::integer(d2 == 0 ? 1 : d2), Expr::power(x, Expr::integer(2))})});
    const Expr e = Expr::product({num, Expr::power(den, Expr::integer(-1))});
    // A quadratic denominator always decomposes over its irreducible factors (and over the real
    // linear factors when the discriminant is positive): a refusal there is a defect, a wrong
    // decomposition changes the exact value.
    const auto irreducible = apart(e, "x", ApartLevel::irreducible);
    if (!irreducible) {
        return "a quadratic-denominator apart was refused";
    }
    if (const auto v = same_exact(e, *irreducible); v && *v != fuzz::Suite::kSkipped) {
        return v;
    }
    // The real split introduces a square root, which the exact-value model reads as an arbitrary atom;
    // verify it numerically instead.
    const auto real = apart(e, "x", ApartLevel::real);
    return real ? same_numeric(e, *real) : fuzz::Verdict{"a quadratic-denominator real apart was refused"};
}

// --- structured inputs for the function-specific identities ----------------
// log(c * x^i * y^j) with positive c, i, j: expand_log must preserve the value.
auto law_expand_log(std::int64_t c, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    const Expr arg = Expr::product({Expr::integer(1 + (c % 4 + 4) % 4),
                                    Expr::power(Expr::symbol("x"), Expr::integer(1 + i % 3)),
                                    Expr::power(Expr::symbol("y"), Expr::integer(1 + j % 3))});
    const Expr e = Expr::apply("log", {arg});
    return same_numeric(e, expand_log(e).value_or(e));
}
// (x^i * y^j)^k: expand_power must preserve the value.
auto law_expand_power(std::int64_t i, std::int64_t j, std::int64_t k) -> fuzz::Verdict {
    // The product base (x^i y^j)^k exercises (a b)^c, and the bare power (x^i)^k exercises (a^b)^c.
    const Expr product = Expr::product({Expr::power(Expr::symbol("x"), Expr::integer(1 + i % 3)),
                                        Expr::power(Expr::symbol("y"), Expr::integer(1 + j % 3))});
    const Expr tower = Expr::power(Expr::power(Expr::symbol("x"), Expr::integer(1 + i % 3)), Expr::integer(1 + j % 3));
    for (const Expr& base : {product, tower}) {
        const Expr e = Expr::power(base, Expr::integer(1 + k % 4));
        if (const auto verdict = same_numeric(e, expand_power(e).value_or(e)); verdict && *verdict != fuzz::Suite::kSkipped) {
            return verdict;
        }
    }
    return fuzz::pass();
}
// A function of a multiple/sum argument: expand_trig must preserve the value AND leave no multiple or
// compound trig argument behind (only functions of the bare symbols x, y).
auto fully_reduced(const Expr& e) -> bool {
    static const std::set<std::string> trig{"sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch"};
    return std::visit(
        [&]<typename T>(const T& n) -> bool {
            if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::all_of(n.terms, fully_reduced);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::all_of(n.factors, fully_reduced);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return fully_reduced(n.base) && fully_reduced(n.exponent);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (n.args.size() == 1 && trig.contains(n.name) && !get_ref<SymbolNode>(n.args.front().node().value)) {
                    return false;  // a trig function of a multiple or compound argument remains
                }
                return std::ranges::all_of(n.args, fully_reduced);
            } else {
                return true;
            }
        },
        e.node().value);
}
auto law_expand_trig(std::int64_t i, std::int64_t j, std::int64_t which) -> fuzz::Verdict {
    const Expr arg = Expr::sum({Expr::product({Expr::integer(i == 0 ? 25 : i * 3), Expr::symbol("x")}),
                                Expr::product({Expr::integer(1 + (j % 3 + 3) % 3), Expr::symbol("y")})});
    const std::array<std::string, 6> names{"sin", "cos", "tan", "sinh", "cosh", "sec"};
    const Expr e = Expr::apply(names.at(static_cast<std::size_t>((which % 6 + 6) % 6)), {arg});
    const auto got = expand_trig(e);
    if (!got) {
        return "expand_trig refused";
    }
    if (const auto v = same_numeric(e, *got); v && *v != fuzz::Suite::kSkipped) {
        return v;
    }
    return holds(fully_reduced(*got), "a multiple or compound trig argument was left unexpanded");
}
// contract_trig of a polynomial in sin(x), cos(x) preserves the value.
auto law_contract_trig(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr s = Expr::apply("sin", {x});
    const Expr co = Expr::apply("cos", {x});
    // c0 + c1 sin + c2 cos + c3 sin^2 + c4 sin cos  (a small polynomial in sin x, cos x)
    const Expr e = Expr::sum({Expr::integer(1 + a % 3),
                              Expr::product({Expr::integer(b % 3), Expr::power(s, Expr::integer(2))}),
                              Expr::product({Expr::integer(c % 3), s, co})});
    const auto got = contract_trig(e, "x");
    if (!got) {
        return "contract_trig refused a sin/cos polynomial";
    }
    return same_numeric(e, *got);
}
// (x + i y)^k, compared as complex numbers.
auto law_expand_complex(std::int64_t k) -> fuzz::Verdict {
    const Expr base = Expr::sum({Expr::symbol("x"), Expr::product({Expr::symbol("i"), Expr::symbol("y")})});
    const Expr e = Expr::power(base, Expr::integer(1 + (k % 4 + 4) % 4));
    const auto got = expand_complex(e);
    if (!got) {
        return fuzz::skip();
    }
    bool compared = false;
    for (const auto& [x, y] : std::initializer_list<std::pair<double, double>>{{0.7, 1.3}, {1.9, 0.4}, {2.6, 3.1}}) {
        const ComplexBindings binds{{"x", {x, 0.0}}, {"y", {y, 0.0}}, {"i", {0.0, 1.0}}};
        const auto a = eval_complex(e, binds);
        const auto b = eval_complex(*got, binds);
        if (a && b) {
            compared = true;
            if (std::abs(*a - *b) > 1e-8 * (1.0 + std::abs(*a) + std::abs(*b))) {
                return "the value changed";
            }
        }
    }
    return compared ? fuzz::pass() : fuzz::skip();
}

// simplified_size and smaller_form are self-consistent.
auto law_size(const Expr& a, const Expr& b) -> fuzz::Verdict {
    const auto sa = simplified_size(a);
    const auto sb = simplified_size(b);
    const auto smaller = smaller_form(a, b);
    if (!sa || !sb || !smaller) {
        return fuzz::skip();
    }
    const auto chosen = simplified_size(*smaller);
    return holds(chosen && *chosen == std::min(*sa, *sb), "the smaller size");
}

}  // namespace

auto main() -> int {
    const auto codes = [] { return fuzz::vectors_of(fuzz::integers(0, 30), 0, 12); };
    const auto small = fuzz::integers(-4, 4);
    return fuzz::Suite("fuzz: nimblecas.rewrite", 250)
        .function("together", law_together, trees())
        .function("cancel", law_cancel, trees())
        .function("rational_form", law_rational_form, trees())
        .function("numerator", law_parts, trees())
        .function("denominator", law_parts, trees())
        .function("collect", law_collect, codes())
        .function("coefficient_list", law_coefficient, codes())
        .function("coefficient", law_one_coefficient, codes(), fuzz::integers(0, 4))
        .function("factor_terms", law_factor_terms, trees())
        .function("factor_polynomial", law_factor_polynomial, small, small, small)
        .function("complete_square", law_complete_square, small, small, small)
        .function("apart", law_apart, small, small, small, small, small)
        .function("expand_log", law_expand_log, small, small, small)
        .function("expand_power", law_expand_power, small, small, small)
        .function("expand_trig", law_expand_trig, small, small, small)
        .function("contract_trig", law_contract_trig, small, small, small)
        .function("expand_complex", law_expand_complex, small)
        .function("simplify_assuming", law_assuming, trees(), fuzz::one_of(std::vector<bool>{false, true}), small, small, small)
        .function("simplified_size", law_size, trees(), trees())
        .function("smaller_form", law_size, trees(), trees())
        .run();
}
