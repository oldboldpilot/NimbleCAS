// The implementation of nimblecas.rewrite.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rewrite;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.expr_operators;
import nimblecas.mvpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.pfd;
import nimblecas.factor;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

// A literal integer exponent, if e is exactly an integer constant (den 1).
[[nodiscard]] auto integer_value(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return v->get();
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return r->get().second == 1 ? std::optional{r->get().first} : std::nullopt;
    }
    return std::nullopt;
}

// A rational constant, if e is one.
[[nodiscard]] auto rational_value(const Expr& e) -> std::optional<BigRational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto v = get_ref<std::int64_t>(c->get().value)) {
        return BigRational::from_int(v->get());
    }
    if (const auto r = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        return BigRational::make(BigInt::from_i64(r->get().first), BigInt::from_i64(r->get().second))
            .value_or(BigRational{});
    }
    return std::nullopt;  // a double is not an exact rational
}

// The bridge between an Expr and polynomials in its atoms. An atom is a symbol or an opaque
// subexpression (a function application, or a power with a non-integer or symbolic exponent); equal
// atoms get one variable, so the same opaque value cancels against itself.
class Bridge {
public:
    [[nodiscard]] auto name_of(const Expr& e) -> std::string {
        const auto it = std::ranges::find(atoms_, e);
        if (it != atoms_.end()) {
            return variable_name(static_cast<std::size_t>(it - atoms_.begin()));
        }
        atoms_.push_back(e);
        return variable_name(atoms_.size() - 1);
    }

    // e as (numerator, denominator) polynomials in the atoms. not_implemented for a double or a
    // shape past the multiplication budget.
    [[nodiscard]] auto fraction(const Expr& e) -> Result<std::pair<MvPoly, MvPoly>> {
        return std::visit(
            [&]<typename T>(const T& n) -> Result<std::pair<MvPoly, MvPoly>> {
                if constexpr (std::is_same_v<T, ConstantNode>) {
                    const auto value = rational_value(e);
                    return value ? ok(MvPoly::constant(*value)) : refuse();
                } else if constexpr (std::is_same_v<T, SymbolNode>) {
                    return ok(MvPoly::variable(name_of(e)));
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    auto out = std::pair{MvPoly::zero(), MvPoly::one()};
                    for (const Expr& term : n.terms) {
                        auto part = fraction(term);
                        if (!part) {
                            return part;
                        }
                        auto combined = add(out, *part);
                        if (!combined) {
                            return combined;
                        }
                        out = *std::move(combined);
                    }
                    return out;
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    auto out = std::pair{MvPoly::one(), MvPoly::one()};
                    for (const Expr& factor : n.factors) {
                        auto part = fraction(factor);
                        if (!part) {
                            return part;
                        }
                        auto combined = multiply(out, *part);
                        if (!combined) {
                            return combined;
                        }
                        out = *std::move(combined);
                    }
                    return out;
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    return power(e, n);
                } else {
                    return ok(MvPoly::variable(name_of(e)));  // a function application is an atom
                }
            },
            e.node().value);
    }

    // The reduced fraction, with the gcd divided out and a positive leading denominator.
    [[nodiscard]] auto reduce(std::pair<MvPoly, MvPoly> f) const -> Result<std::pair<MvPoly, MvPoly>> {
        const auto& [num, den] = f;
        if (den.is_zero()) {
            return make_error<std::pair<MvPoly, MvPoly>>(MathError::division_by_zero);
        }
        if (num.is_zero()) {
            return std::pair{MvPoly::zero(), MvPoly::one()};
        }
        // A gcd of 0 is never reached (both nonzero); exact_divide by it is therefore exact.
        return mvgcd(num, den).and_then([&](const MvPoly& g) {
            return zip_results(exact_divide(num, g), exact_divide(den, g));
        }).transform([](std::pair<MvPoly, MvPoly> reduced) {
            if (reduced.second.leading_coeff().sign() < 0) {
                reduced.first = -reduced.first;
                reduced.second = -reduced.second;
            }
            return reduced;
        });
    }

    // A polynomial in the atoms back into an Expr. overflow when a coefficient exceeds an Expr.
    [[nodiscard]] auto to_expr(const MvPoly& p) const -> Result<Expr> {
        if (p.is_zero()) {
            return Expr::integer(0);
        }
        std::vector<Expr> terms;
        for (const MvTerm& term : p.terms()) {
            auto coefficient = exact_expr(term.coeff);
            if (!coefficient) {
                return coefficient;
            }
            std::vector<Expr> factors;
            if (!(*coefficient == Expr::integer(1)) || term.mon.is_one()) {
                factors.push_back(*coefficient);
            }
            for (const auto& [variable, power] : term.mon.powers) {
                const Expr atom = atoms_.at(index_of(variable));
                factors.push_back(power == 1 ? atom
                                             : Expr::power(atom, Expr::integer(static_cast<std::int64_t>(power))));
            }
            terms.push_back(factors.size() == 1 ? factors.front() : Expr::product(std::move(factors)));
        }
        return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
    }

private:
    [[nodiscard]] static auto ok(MvPoly p) -> Result<std::pair<MvPoly, MvPoly>> {
        return std::pair{std::move(p), MvPoly::one()};
    }
    [[nodiscard]] static auto refuse() -> Result<std::pair<MvPoly, MvPoly>> {
        return make_error<std::pair<MvPoly, MvPoly>>(MathError::not_implemented);
    }
    [[nodiscard]] static auto variable_name(std::size_t i) -> std::string {
        return std::format("g{}", i);
    }
    [[nodiscard]] static auto index_of(std::string_view name) -> std::size_t {
        std::size_t out = 0;
        std::ignore = parse_number(name.substr(1), out);
        return out;
    }

    [[nodiscard]] auto add(const std::pair<MvPoly, MvPoly>& a, const std::pair<MvPoly, MvPoly>& b) const
        -> Result<std::pair<MvPoly, MvPoly>> {
        // a.num/a.den + b.num/b.den = (a.num b.den + b.num a.den) / (a.den b.den).
        return zip_results(checked_multiply(a.first, b.second), checked_multiply(b.first, a.second),
                           checked_multiply(a.second, b.second))
            .transform([](const auto& parts) {
                const auto& [an, bn, den] = parts;
                return std::pair{an + bn, den};
            });
    }
    [[nodiscard]] auto multiply(const std::pair<MvPoly, MvPoly>& a, const std::pair<MvPoly, MvPoly>& b) const
        -> Result<std::pair<MvPoly, MvPoly>> {
        return zip_results(checked_multiply(a.first, b.first), checked_multiply(a.second, b.second))
            .transform([](const auto& parts) {
                const auto& [num, den] = parts;
                return std::pair{num, den};
            });
    }

    [[nodiscard]] auto power(const Expr& whole, const PowerNode& n) -> Result<std::pair<MvPoly, MvPoly>> {
        const auto k = integer_value(n.exponent);
        if (!k) {
            return ok(MvPoly::variable(name_of(whole)));  // a non-integer or symbolic power is an atom
        }
        auto base = fraction(n.base);
        if (!base) {
            return base;
        }
        const auto magnitude = static_cast<std::size_t>(*k < 0 ? -*k : *k);
        auto top = checked_pow(*k < 0 ? base->second : base->first, magnitude);
        auto bottom = checked_pow(*k < 0 ? base->first : base->second, magnitude);
        return zip_results(std::move(top), std::move(bottom)).transform([](auto parts) {
            auto& [t, b] = parts;
            return std::pair{std::move(t), std::move(b)};
        });
    }

    std::vector<Expr> atoms_;
};

// --- full partial fractions over the irreducible factors of the denominator ---

// A BigRationalPoly rebuilt as an Expr in var.
[[nodiscard]] auto big_ratpoly_expr(const BigRationalPoly& p, std::string_view var) -> Result<Expr> {
    if (p.is_zero()) {
        return Expr::integer(0);
    }
    const Expr x = Expr::symbol(std::string{var});
    const auto coeffs = p.coefficients();
    std::vector<Expr> terms;
    for (std::size_t i = 0; i < coeffs.size(); ++i) {
        if (coeffs[i].is_zero()) {
            continue;
        }
        auto c = exact_expr(coeffs[i]);
        if (!c) {
            return c;
        }
        if (i == 0) {
            terms.push_back(*c);
        } else {
            const Expr monomial = i == 1 ? x : Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)));
            terms.push_back(*c == Expr::integer(1) ? monomial : Expr::product({*c, monomial}));
        }
    }
    return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

// e as a polynomial in var with rational-number coefficients, over the unbounded rationals.
[[nodiscard]] auto big_poly_in(const Expr& e, std::string_view var) -> Result<BigRationalPoly> {
    const std::array variables{std::string{var}};
    return polynomial_terms(e, variables).and_then([](const PolynomialTerms& terms) -> Result<BigRationalPoly> {
        std::vector<BigRational> coeffs;
        for (const auto& [exponents, coefficient] : terms) {
            const auto value = rational_value(coefficient);
            if (!value) {
                return make_error<BigRationalPoly>(MathError::not_implemented);  // a non-numeric coefficient
            }
            const std::size_t degree = exponents.front();
            if (coeffs.size() <= degree) {
                coeffs.resize(degree + 1);
            }
            coeffs.at(degree) = *value;
        }
        return BigRationalPoly::from_coeffs(std::move(coeffs));
    });
}

// Extended Euclid over BigRationalPoly: (g, u, v) with u a + v b == g (g not normalised).
struct BigExtGcd {
    BigRationalPoly g;
    BigRationalPoly u;
    BigRationalPoly v;
};
[[nodiscard]] auto big_ext_gcd(const BigRationalPoly& a, const BigRationalPoly& b) -> Result<BigExtGcd> {
    const BigRationalPoly one = BigRationalPoly::constant(BigRational::from_int(1));
    // State (r0, r1, s0, s1, t0, t1) advanced until r1 == 0; then (g, u, v) = (r0, s0, t0).
    struct State {
        BigExtGcd low;   // (r0, s0, t0)
        BigExtGcd high;  // (r1, s1, t1)
    };
    return try_while(State{.low = {a, one, {}}, .high = {b, {}, one}},
                     [](const State& st) { return !st.high.g.is_zero(); },
                     [](State st) -> Result<State> {
                         return st.low.g.divide(st.high.g).transform([&](BigRatPolyDivMod dm) {
                             const BigRationalPoly q = dm.quotient;
                             return State{.low = st.high,
                                          .high = {std::move(dm.remainder), st.low.u.subtract(q.multiply(st.high.u)),
                                                   st.low.v.subtract(q.multiply(st.high.v))}};
                         });
                     })
        .transform([](State st) { return std::move(st.low); });
}
// a mod m.
[[nodiscard]] auto big_mod(const BigRationalPoly& a, const BigRationalPoly& m) -> Result<BigRationalPoly> {
    return a.divide(m).transform([](BigRatPolyDivMod dm) { return std::move(dm.remainder); });
}
// The inverse of a modulo m (coprime), reduced modulo m.
[[nodiscard]] auto big_mod_inverse(const BigRationalPoly& a, const BigRationalPoly& m) -> Result<BigRationalPoly> {
    return big_ext_gcd(a, m).and_then([&](const BigExtGcd& e) -> Result<BigRationalPoly> {
        const BigRational lead = e.g.leading_coefficient();
        if (e.g.degree() != 0 || lead.is_zero()) {
            return make_error<BigRationalPoly>(MathError::domain_error);  // not coprime
        }
        return lead.reciprocal().and_then([&](const BigRational& inverse) { return big_mod(e.u.scale(inverse), m); });
    });
}

// One summand numerator(var) / base(var)^power as an Expr.
[[nodiscard]] auto apart_term(const BigRationalPoly& numerator, const BigRationalPoly& base, std::int64_t power,
                              std::string_view var) -> Result<Expr> {
    return zip_results(big_ratpoly_expr(numerator, var), big_ratpoly_expr(base, var)).transform([&](const auto& nb) {
        return std::get<0>(nb) * Expr::power(std::get<1>(nb), Expr::integer(-power));
    });
}

// C(x)/(monic quadratic x^2 + p x + q) split over its two linear factors (C = c1 x + c0, deg < 2):
// roots r = (-p +- sqrt(D))/2 for `real` (D = p^2 - 4q > 0), or r = (-p +- i sqrt(-D))/2 for `complex`.
// C/((x-r1)(x-r2)) = (C(r1)/(r1-r2))/(x-r1) + (C(r2)/(r2-r1))/(x-r2).
[[nodiscard]] auto split_quadratic(const BigRationalPoly& c, const BigRational& p, const BigRational& q,
                                   std::string_view var) -> Result<Expr> {
    const Expr x = Expr::symbol(std::string{var});
    const BigRational disc = p.multiply(p).subtract(q.multiply(BigRational::from_int(4)));  // p^2 - 4q
    const bool complex_roots = disc.sign() < 0;  // the root is real when D > 0, complex when D < 0
    const BigRational half = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{});
    return zip_results(exact_expr(p), exact_expr(c.coefficient(0)), exact_expr(c.coefficient(1)), exact_expr(half),
                       exact_expr(complex_roots ? disc.negate() : disc))
        .transform([&](const auto& parts) {
            const auto& [p_e, c0_e, c1_e, half_e, radicand] = parts;
            const Expr root = Expr::apply("sqrt", {radicand});                             // sqrt(|D|)
            const Expr s = complex_roots ? Expr::product({Expr::symbol("i"), root}) : root;  // sqrt(D) or i sqrt(-D)
            const Expr minus_half_p = Expr::integer(-1) * half_e * p_e;                    // -p/2
            const Expr r1 = minus_half_p + half_e * s;                                     // (-p + s)/2
            const Expr r2 = minus_half_p - half_e * s;                                     // (-p - s)/2
            const Expr a1 = (c1_e * r1 + c0_e) * Expr::power(r1 - r2, Expr::integer(-1));  // C(r1)/(r1-r2)
            const Expr a2 = (c1_e * r2 + c0_e) * Expr::power(r2 - r1, Expr::integer(-1));  // C(r2)/(r2-r1)
            return a1 * Expr::power(x - r1, Expr::integer(-1)) + a2 * Expr::power(x - r2, Expr::integer(-1));
        });
}

// The partial-fraction terms contributed by one monic irreducible factor q with multiplicity e:
// A = proper * (P/q^e)^{-1} mod q^e, then the base-q expansion A = sum_k r_k q^k gives r_k / q^{e-k}.
[[nodiscard]] auto terms_of_factor(const BigRationalPoly& proper, const BigRationalPoly& product,
                                   const BigRationalPoly& q, std::int64_t e, ApartLevel level, std::string_view var)
    -> Result<std::vector<Expr>> {
    BigRationalPoly power_qi = BigRationalPoly::constant(BigRational::from_int(1));
    for (std::int64_t k = 0; k < e; ++k) {
        power_qi = power_qi.multiply(q);
    }
    struct State {
        BigRationalPoly rest;
        std::int64_t k;
        std::vector<Expr> terms;
    };
    return product.divide(power_qi)
        .and_then([&](const BigRatPolyDivMod& cofactor) { return big_mod_inverse(cofactor.quotient, power_qi); })
        .and_then([&](const BigRationalPoly& inverse) { return big_mod(proper.multiply(inverse), power_qi); })
        .and_then([&](const BigRationalPoly& numerator_i) {
            return try_while(State{.rest = numerator_i, .k = 0, .terms = {}},
                             [&](const State& st) { return st.k < e && !st.rest.is_zero(); },
                             [&](State st) -> Result<State> {
                                 const std::int64_t power = e - st.k;
                                 if (q.degree() >= 3 && level != ApartLevel::irreducible) {
                                     return make_error<State>(MathError::not_implemented);  // no linear split of a cubic+ factor
                                 }
                                 return st.rest.divide(q).and_then([&](BigRatPolyDivMod dm) -> Result<State> {
                                     if (dm.remainder.is_zero()) {
                                         return State{.rest = std::move(dm.quotient), .k = st.k + 1, .terms = std::move(st.terms)};
                                     }
                                     // Split a quadratic only when the level asks and the roots are of the asked kind:
                                     // `real` needs a positive discriminant, `complex` splits either way.
                                     const BigRational disc = q.coefficient(1).multiply(q.coefficient(1)).subtract(q.coefficient(0).multiply(BigRational::from_int(4)));
                                     const bool split = q.degree() == 2 && power == 1 &&
                                                        (level == ApartLevel::complex || (level == ApartLevel::real && disc.sign() > 0));
                                     return (split ? split_quadratic(dm.remainder, q.coefficient(1), q.coefficient(0), var)
                                                   : apart_term(dm.remainder, q, power, var))
                                         .and_then(simplify)
                                         .transform([&](Expr term) {
                                             st.terms.push_back(std::move(term));
                                             return State{.rest = std::move(dm.quotient), .k = st.k + 1, .terms = std::move(st.terms)};
                                         });
                                 });
                             });
        })
        .transform([](State st) { return std::move(st.terms); });
}

// numerator/denominator (BigRationalPoly) as a partial fraction at the requested level.
[[nodiscard]] auto partial_fractions_over_Q(const BigRationalPoly& numerator, const BigRationalPoly& denominator,
                                            ApartLevel level, std::string_view var) -> Result<Expr> {
    if (denominator.is_zero()) {
        return make_error<Expr>(MathError::division_by_zero);
    }
    const BigRationalPoly one = BigRationalPoly::constant(BigRational::from_int(1));
    struct Factored {
        std::vector<std::pair<BigRationalPoly, std::int64_t>> factors;
        BigRationalPoly product;
    };
    return zip_results(numerator.divide(denominator), denominator.to_ratpoly())  // the int64 factorer
        .and_then([&](const auto& dr) -> Result<std::pair<BigRatPolyDivMod, Factored>> {
            const auto& [divmod, ratpoly] = dr;
            return factor_over_Q_int64(ratpoly)
                .transform_error([](MathError er) { return er == MathError::domain_error ? MathError::not_implemented : er; })
                .and_then([&](const std::vector<std::pair<RationalPoly, std::int64_t>>& parts) {
                    // Monic factors q_i^{e_i}; P = prod of them (the leftover constant folds into the numerator).
                    return try_fold(parts, Factored{.factors = {}, .product = one},
                                    [](Factored acc, const std::pair<RationalPoly, std::int64_t>& fm) -> Result<Factored> {
                                        return BigRationalPoly::from_ratpoly(fm.first).monic().transform([&](BigRationalPoly monic) {
                                            for (std::int64_t k = 0; k < fm.second; ++k) {
                                                acc.product = acc.product.multiply(monic);
                                            }
                                            acc.factors.emplace_back(std::move(monic), fm.second);
                                            return std::move(acc);
                                        });
                                    })
                        .transform([&](Factored fac) { return std::pair{divmod, std::move(fac)}; });
                });
        })
        .and_then([&](const std::pair<BigRatPolyDivMod, Factored>& df) -> Result<Expr> {
            const auto& [divmod, fac] = df;
            // numerator / P with P monic: fold out the leftover constant K = denominator / P.
            return denominator.divide(fac.product)
                .and_then([&](const BigRatPolyDivMod& dm) -> Result<BigRational> {
                    return !dm.remainder.is_zero() || dm.quotient.degree() != 0 ? make_error<BigRational>(MathError::not_implemented)
                                                                                : dm.quotient.coefficient(0).reciprocal();
                })
                .and_then([&](const BigRational& inverse) -> Result<Expr> {
                    const BigRationalPoly proper = divmod.remainder.scale(inverse);
                    const Result<std::vector<Expr>> head =
                        divmod.quotient.is_zero() ? Result<std::vector<Expr>>{std::vector<Expr>{}}
                                                  : big_ratpoly_expr(divmod.quotient, var).transform([](Expr p) { return std::vector<Expr>{std::move(p)}; });
                    return head.and_then([&](std::vector<Expr> start) {
                               return try_fold(fac.factors, std::move(start), [&](std::vector<Expr> out, const auto& qe) -> Result<std::vector<Expr>> {
                                   return terms_of_factor(proper, fac.product, qe.first, qe.second, level, var).transform([&](std::vector<Expr> part) {
                                       out.insert(out.end(), std::make_move_iterator(part.begin()), std::make_move_iterator(part.end()));
                                       return std::move(out);
                                   });
                               });
                           })
                        .transform([](std::vector<Expr> out) {
                            return out.empty() ? Expr::integer(0) : out.size() == 1 ? out.front() : Expr::sum(std::move(out));
                        });
                });
        });
}

// --- contract_trig: linearise a polynomial in sin(var), cos(var) into multiple angles ---

// A trigonometric polynomial in one circular angle: sum of cos[k] * cos(k var) + sin[k] * sin(k var),
// the coefficients Expr free of var. cos(0 var) = 1 holds its constant; sin(0 var) = 0 is never stored.
struct TrigPoly {
    std::map<std::int64_t, Expr> cos_terms;  // k >= 0
    std::map<std::int64_t, Expr> sin_terms;  // k >= 1

    auto add_cos(std::int64_t k, const Expr& c) -> void {
        const std::int64_t key = k < 0 ? -k : k;               // cos(-k x) = cos(k x)
        auto [it, fresh] = cos_terms.try_emplace(key, c);
        if (!fresh) {
            it->second = it->second + c;
        }
    }
    auto add_sin(std::int64_t k, const Expr& c) -> void {
        if (k == 0) {
            return;  // sin(0) = 0
        }
        const Expr signed_c = k < 0 ? Expr::product({Expr::integer(-1), c}) : c;  // sin(-k x) = -sin(k x)
        auto [it, fresh] = sin_terms.try_emplace(k < 0 ? -k : k, signed_c);
        if (!fresh) {
            it->second = it->second + signed_c;
        }
    }
};

[[nodiscard]] auto trig_constant(const Expr& c) -> TrigPoly {
    TrigPoly out;
    out.add_cos(0, c);
    return out;
}
[[nodiscard]] auto trig_add(const TrigPoly& a, const TrigPoly& b) -> TrigPoly {
    TrigPoly out = a;
    for (const auto& [k, v] : b.cos_terms) {
        out.add_cos(k, v);
    }
    for (const auto& [k, v] : b.sin_terms) {
        out.add_sin(k, v);
    }
    return out;
}
// Product-to-sum of two trig polynomials (circular): cos j cos k = (cos(j-k)+cos(j+k))/2, etc.
[[nodiscard]] auto trig_multiply(const TrigPoly& a, const TrigPoly& b) -> TrigPoly {
    const Expr half = Expr::rational(1, 2).value_or(Expr::integer(0));
    TrigPoly out;
    for (const auto& [j, aj] : a.cos_terms) {
        for (const auto& [k, bk] : b.cos_terms) {  // cos j cos k = (cos(j-k)+cos(j+k))/2
            const Expr c = Expr::product({half, aj, bk});
            out.add_cos(j - k, c);
            out.add_cos(j + k, c);
        }
        for (const auto& [k, bk] : b.sin_terms) {  // cos j sin k = (sin(j+k)-sin(j-k))/2
            const Expr c = Expr::product({half, aj, bk});
            out.add_sin(j + k, c);
            out.add_sin(j - k, Expr::product({Expr::integer(-1), c}));
        }
    }
    for (const auto& [j, aj] : a.sin_terms) {
        for (const auto& [k, bk] : b.cos_terms) {  // sin j cos k = (sin(j+k)+sin(j-k))/2
            const Expr c = Expr::product({half, aj, bk});
            out.add_sin(j + k, c);
            out.add_sin(j - k, c);
        }
        for (const auto& [k, bk] : b.sin_terms) {  // sin j sin k = (cos(j-k)-cos(j+k))/2
            const Expr c = Expr::product({half, aj, bk});
            out.add_cos(j - k, c);
            out.add_cos(j + k, Expr::product({Expr::integer(-1), c}));
        }
    }
    return out;
}

// e as a trig polynomial in var, or nothing when it is not a polynomial in a single circular angle.
[[nodiscard]] auto to_trig_poly(const Expr& e, std::string_view var) -> std::optional<TrigPoly> {
    const Expr x = Expr::symbol(std::string{var});
    if (free_of(e, x)) {
        return trig_constant(e);
    }
    // cos(k var) / sin(k var) with k a non-negative integer multiple of var.
    if (const auto call = get_ref<FunctionNode>(e.node().value); call && call->get().args.size() == 1 &&
                                                                  (call->get().name == "cos" || call->get().name == "sin")) {
        const Expr& arg = call->get().args.front();
        // arg must be an integer multiple of x: m * x. m == 1 for x itself.
        std::optional<std::int64_t> m;
        if (arg.is_equivalent_to(x)) {
            m = 1;
        } else if (const auto mul = get_ref<MulNode>(arg.node().value); mul && mul->get().factors.size() == 2) {
            const Expr& a0 = mul->get().factors.front();
            const Expr& a1 = mul->get().factors.back();
            if (a1.is_equivalent_to(x)) {
                m = integer_value(a0);
            } else if (a0.is_equivalent_to(x)) {
                m = integer_value(a1);
            }
        }
        if (!m) {
            return std::nullopt;  // sin/cos of something that is not an integer multiple of var
        }
        TrigPoly out;
        if (call->get().name == "cos") {
            out.add_cos(*m, Expr::integer(1));
        } else {
            out.add_sin(*m, Expr::integer(1));
        }
        return out;
    }
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        TrigPoly out;
        for (const Expr& t : sum->get().terms) {
            auto part = to_trig_poly(t, var);
            if (!part) {
                return std::nullopt;
            }
            out = trig_add(out, *part);
        }
        return out;
    }
    if (const auto mul = get_ref<MulNode>(e.node().value)) {
        TrigPoly out = trig_constant(Expr::integer(1));
        for (const Expr& factor : mul->get().factors) {
            auto part = to_trig_poly(factor, var);
            if (!part) {
                return std::nullopt;
            }
            out = trig_multiply(out, *part);
        }
        return out;
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        const auto n = integer_value(power->get().exponent);
        constexpr std::int64_t kMaxPower = 256;  // a degree-n trig polynomial; bounded so a huge power cannot hang
        if (!n || *n < 0 || *n > kMaxPower) {
            return std::nullopt;  // only a non-negative integer power of a trig polynomial, up to the cap
        }
        auto base = to_trig_poly(power->get().base, var);
        if (!base) {
            return std::nullopt;
        }
        TrigPoly out = trig_constant(Expr::integer(1));
        for (std::int64_t i = 0; i < *n; ++i) {
            out = trig_multiply(out, *base);
        }
        return out;
    }
    return std::nullopt;  // a bare symbol equal to var, or anything else depending on var
}

[[nodiscard]] auto trig_poly_to_expr(const TrigPoly& poly, std::string_view var) -> Expr {
    const Expr x = Expr::symbol(std::string{var});
    const auto angle = [&](std::int64_t k) { return k == 1 ? x : Expr::product({Expr::integer(k), x}); };
    std::vector<Expr> out;
    for (const auto& [k, c] : poly.cos_terms) {
        out.push_back(k == 0 ? c : Expr::product({c, Expr::apply("cos", {angle(k)})}));
    }
    for (const auto& [k, c] : poly.sin_terms) {
        out.push_back(Expr::product({c, Expr::apply("sin", {angle(k)})}));
    }
    return out.empty() ? Expr::integer(0) : out.size() == 1 ? out.front() : Expr::sum(std::move(out));
}

}  // namespace

auto rational_form(const Expr& e) -> Result<RationalForm> {
    Bridge bridge;
    return bridge.fraction(e)
        .and_then([&](std::pair<MvPoly, MvPoly> f) { return bridge.reduce(std::move(f)); })
        .and_then([&](const std::pair<MvPoly, MvPoly>& f) {
            return zip_results(bridge.to_expr(f.first), bridge.to_expr(f.second));
        })
        .and_then([](const auto& parts) {
            return zip_results(simplify(std::get<0>(parts)), simplify(std::get<1>(parts)));
        })
        .transform([](const auto& parts) {
            return RationalForm{.numerator = std::get<0>(parts), .denominator = std::get<1>(parts)};
        });
}

auto together(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) {
        return f.denominator == Expr::integer(1)
                   ? f.numerator
                   : Expr::product({f.numerator, Expr::power(f.denominator, Expr::integer(-1))});
    });
}

auto cancel(const Expr& e) -> Result<Expr> { return together(e); }

auto numerator(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) { return f.numerator; });
}
auto denominator(const Expr& e) -> Result<Expr> {
    return rational_form(e).transform([](const RationalForm& f) { return f.denominator; });
}

namespace {

// A RationalPoly in var, if e is a polynomial in var whose coefficients are rational numbers.
[[nodiscard]] auto rational_poly_in(const Expr& e, std::string_view var) -> Result<RationalPoly> {
    const std::array variables{std::string{var}};
    return polynomial_terms(e, variables).and_then([](const PolynomialTerms& terms) -> Result<RationalPoly> {
        std::vector<Rational> coeffs;
        for (const auto& [exponents, coefficient] : terms) {
            const auto value = rational_value(coefficient);
            if (!value) {
                return make_error<RationalPoly>(MathError::not_implemented);  // a non-numeric coefficient
            }
            const auto num = value->numerator().to_i64();
            const auto den = value->denominator().to_i64();
            if (!num || !den) {
                return make_error<RationalPoly>(MathError::overflow);
            }
            const std::size_t degree = exponents.front();
            if (coeffs.size() <= degree) {
                coeffs.resize(degree + 1, Rational::from_int(0));
            }
            const auto made = Rational::make(*num, *den);
            if (!made) {
                return make_error<RationalPoly>(MathError::overflow);
            }
            coeffs.at(degree) = *made;
        }
        return RationalPoly::from_coeffs(std::move(coeffs));
    });
}

[[nodiscard]] auto rational_to_expr(const Rational& r) -> Expr {
    if (r.denominator() == 1) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator()).value_or(Expr::integer(0));
}

// A RationalPoly rebuilt as an Expr in var (rational coefficients kept exact).
[[nodiscard]] auto ratpoly_to_expr(const RationalPoly& p, std::string_view var) -> Expr {
    if (p.is_zero()) {
        return Expr::integer(0);
    }
    const Expr x = Expr::symbol(std::string{var});
    std::vector<Expr> terms;
    const auto coeffs = p.coefficients();
    for (std::size_t i = 0; i < coeffs.size(); ++i) {
        if (coeffs[i].is_zero()) {
            continue;
        }
        const Expr c = rational_to_expr(coeffs[i]);
        if (i == 0) {
            terms.push_back(c);
        } else {
            const Expr monomial = i == 1 ? x : Expr::power(x, Expr::integer(static_cast<std::int64_t>(i)));
            terms.push_back(c == Expr::integer(1) ? monomial : Expr::product({c, monomial}));
        }
    }
    return terms.empty() ? Expr::integer(0) : terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

}  // namespace

auto apart(const Expr& e, std::string_view var, ApartLevel level) -> Result<Expr> {
    return rational_form(e).and_then([&](const RationalForm& f) {
        return zip_results(big_poly_in(f.numerator, var), big_poly_in(f.denominator, var));
    }).and_then([&](const auto& nd) {
        return partial_fractions_over_Q(std::get<0>(nd), std::get<1>(nd), level, var);
    });
}

namespace {

// e as a polynomial over its atoms (denominator folded in when it is a nonzero constant).
[[nodiscard]] auto polynomial_over_atoms(const Expr& e, Bridge& bridge) -> Result<MvPoly> {
    return bridge.fraction(e).and_then([](const std::pair<MvPoly, MvPoly>& f) -> Result<MvPoly> {
        if (!f.second.is_constant() || f.second.is_zero()) {
            return make_error<MvPoly>(MathError::not_implemented);  // a genuine denominator
        }
        const auto inverse = f.second.constant_value().reciprocal();
        return inverse ? Result<MvPoly>{f.first.scalar_mul(*inverse)} : make_error<MvPoly>(inverse.error());
    });
}

}  // namespace

auto collect(const Expr& e, std::span<const std::string> variables,
             const std::function<Result<Expr>(const Expr&)>& f) -> Result<Expr> {
    return polynomial_terms(e, variables).and_then([&](const PolynomialTerms& terms) -> Result<Expr> {
        std::vector<Expr> out;
        for (const auto& [exponents, coefficient] : terms) {
            auto mapped = f ? f(coefficient) : Result<Expr>{coefficient};
            if (!mapped) {
                return mapped;
            }
            std::vector<Expr> factors{*mapped};
            for (auto&& [name, power] : std::views::zip(variables, exponents)) {
                if (power > 0) {
                    factors.push_back(power == 1 ? Expr::symbol(name)
                                                 : Expr::power(Expr::symbol(name),
                                                               Expr::integer(static_cast<std::int64_t>(power))));
                }
            }
            out.push_back(factors.size() == 1 ? factors.front() : Expr::product(std::move(factors)));
        }
        return simplify(out.empty() ? Expr::integer(0) : out.size() == 1 ? out.front() : Expr::sum(std::move(out)));
    });
}

auto collect(const Expr& e, std::span<const std::string> variables) -> Result<Expr> {
    return collect(e, variables, {});
}

auto coefficient_list(const Expr& e, std::string_view var) -> Result<std::vector<Expr>> {
    const std::array variables{std::string{var}};
    return polynomial_terms(e, variables).and_then([](const PolynomialTerms& terms) -> Result<std::vector<Expr>> {
        std::vector<Expr> out;
        for (const auto& [exponents, coefficient] : terms) {
            const std::size_t degree = exponents.front();
            if (out.size() <= degree) {
                out.resize(degree + 1, Expr::integer(0));
            }
            out.at(degree) = coefficient;
        }
        return out;
    });
}

auto coefficient(const Expr& e, std::string_view var, std::size_t power) -> Result<Expr> {
    return coefficient_list(e, var).transform([&](const std::vector<Expr>& list) {
        return power < list.size() ? list.at(power) : Expr::integer(0);
    });
}

auto factor_polynomial(const Expr& e, std::string_view var) -> Result<Expr> {
    return rational_poly_in(e, var).and_then([&](const RationalPoly& p) -> Result<Expr> {
        if (p.is_zero()) {
            return Expr::integer(0);
        }
        if (p.degree() == 0) {
            return rational_to_expr(p.coefficient(0));
        }
        auto factored = factor_over_Q_int64(p);
        if (!factored) {
            return make_error<Expr>(factored.error() == MathError::domain_error ? MathError::not_implemented
                                                                                : factored.error());
        }
        // factor_over_Q gives primitive factors; the leftover rational scale makes the product equal p.
        Rational product_leading = Rational::from_int(1);
        std::vector<Expr> factors;
        for (const auto& [factor, multiplicity] : *factored) {
            const Expr base = ratpoly_to_expr(factor, var);
            factors.push_back(multiplicity == 1 ? base : Expr::power(base, Expr::integer(multiplicity)));
            for (std::int64_t i = 0; i < multiplicity; ++i) {
                auto scaled = product_leading.multiply(factor.coefficient(static_cast<std::size_t>(factor.degree())));
                if (!scaled) {
                    return make_error<Expr>(MathError::overflow);
                }
                product_leading = *scaled;
            }
        }
        return p.coefficient(static_cast<std::size_t>(p.degree())).divide(product_leading).transform([&](const Rational& scale) {
            if (!(scale == Rational::from_int(1))) {
                factors.insert(factors.begin(), rational_to_expr(scale));
            }
            return factors.size() == 1 ? factors.front() : Expr::product(std::move(factors));
        });
    });
}

auto factor_terms(const Expr& e) -> Result<Expr> {
    if (!get_ref<AddNode>(e.node().value)) {
        return e;  // not a sum
    }
    Bridge bridge;
    return polynomial_over_atoms(e, bridge).and_then([&](const MvPoly& p) -> Result<Expr> {
        if (p.is_zero() || p.terms().size() < 2) {
            return e;
        }
        // The rational content: gcd of the numerators over the lcm of the denominators, signed by
        // the leading coefficient.
        BigInt top;
        BigInt bottom = BigInt::from_i64(1);
        for (const MvTerm& term : p.terms()) {
            top = BigInt::gcd(top, term.coeff.numerator());
            const BigInt shared = BigInt::gcd(bottom, term.coeff.denominator());
            bottom = bottom.divide(shared).value_or(bottom).multiply(term.coeff.denominator());
        }
        auto content = BigRational::make(p.leading_coeff().sign() < 0 ? top.negate() : top, bottom);
        if (!content || content->is_zero()) {
            return e;
        }
        // The lowest power of each variable present in every term.
        Monomial common = p.terms().front().mon;
        for (const MvTerm& term : p.terms()) {
            Monomial next;
            for (const auto& [name, power] : common.powers) {
                if (const std::size_t have = std::min(power, term.mon.degree_in(name)); have > 0) {
                    next.powers.emplace_back(name, have);
                }
            }
            common = std::move(next);
        }
        const MvPoly factor = MvPoly::from_terms({MvTerm{common, *content}});
        return exact_divide(p, factor).and_then([&](const MvPoly& quotient) {
            return zip_results(bridge.to_expr(factor), bridge.to_expr(quotient));
        }).and_then([](const auto& parts) {
            return simplify(Expr::product({std::get<0>(parts), std::get<1>(parts)}));
        });
    });
}

auto complete_square(const Expr& e, std::string_view var) -> Result<Expr> {
    return coefficient_list(e, var).and_then([&](const std::vector<Expr>& c) -> Result<Expr> {
        if (c.size() != 3) {
            return make_error<Expr>(MathError::domain_error);  // not degree exactly 2 in var
        }
        const Expr x = Expr::symbol(std::string{var});
        const Expr a = c.at(2);
        const Expr b = c.at(1);
        const Expr c0 = c.at(0);
        const Expr shift = b / (Expr::integer(2) * a);         // b / (2a)
        const auto tail = simplify(c0 - b * b / (Expr::integer(4) * a));  // c - b^2/(4a)
        if (!tail) {
            return tail;
        }
        const Expr inner = x + shift;
        return Expr::sum({a * Expr::power(inner, Expr::integer(2)), *tail});
    });
}

namespace {

// A unary function application f(arg), if e is exactly that.
[[nodiscard]] auto unary_call(const Expr& e) -> std::optional<std::pair<std::string, Expr>> {
    const auto f = get_ref<FunctionNode>(e.node().value);
    if (f && f->get().args.size() == 1) {
        return std::pair{f->get().name, f->get().args.front()};
    }
    return std::nullopt;
}

// The additive terms of e (the terms of a sum, or {e}).
[[nodiscard]] auto summands(const Expr& e) -> std::vector<Expr> {
    if (const auto a = get_ref<AddNode>(e.node().value)) {
        return a->get().terms;
    }
    return {e};
}

// log(arg) expanded, assuming arg positive: a product splits into a sum, a power multiplies out.
[[nodiscard]] auto log_of(const std::string& name, const Expr& arg) -> Expr {
    const auto call = [&](const Expr& u) { return Expr::apply(name, {u}); };
    if (const auto mul = get_ref<MulNode>(arg.node().value)) {
        std::vector<Expr> out;
        for (const Expr& factor : mul->get().factors) {
            out.push_back(log_of(name, factor));
        }
        return Expr::sum(std::move(out));
    }
    if (const auto power = get_ref<PowerNode>(arg.node().value)) {
        return Expr::product({power->get().exponent, log_of(name, power->get().base)});
    }
    return call(arg);
}

// Full angle expansion for a circular/hyperbolic pair (sin,cos) or (sinh,cosh). `odd` is sin/sinh,
// `even` is cos/cosh; `minus` is -1 for the circular cos(a+b) term and +1 for the hyperbolic one.
struct Pair {
    std::string odd;
    std::string even;
    std::int64_t minus;  // the sign in even(a+b) = even a even b + minus * odd a odd b; sin: -1, sinh: +1
    bool odd_is_odd;     // odd(-u) = -odd(u) for both; even(-u) = even(u) for both
};

[[nodiscard]] auto expand_odd(const Pair& fn, const Expr& e) -> Expr;
[[nodiscard]] auto expand_even(const Pair& fn, const Expr& e) -> Expr;

// e as n*u with n an integer and |n| >= 2 or n == -1, and u the remaining factor(s); nothing otherwise.
[[nodiscard]] auto integer_multiple(const Expr& e) -> std::optional<std::pair<std::int64_t, Expr>> {
    const auto mul = get_ref<MulNode>(e.node().value);
    if (!mul) {
        return std::nullopt;
    }
    std::int64_t coefficient = 1;
    std::vector<Expr> rest;
    for (const Expr& factor : mul->get().factors) {
        if (const auto n = integer_value(factor); n && coefficient == 1 && rest.size() + 1 <= mul->get().factors.size()) {
            coefficient = *n;
        } else {
            rest.push_back(factor);
        }
    }
    // A multiple-angle expansion of sin(n x) unfolds into a degree-|n| polynomial by n-fold recursion;
    // past this cap the function is left unexpanded (still exact), so a huge multiple cannot blow the
    // stack or balloon the result.
    constexpr std::int64_t kMaxMultiple = 64;
    if (rest.empty() || (coefficient != -1 && (coefficient > -2 && coefficient < 2)) ||
        coefficient > kMaxMultiple || coefficient < -kMaxMultiple) {
        return std::nullopt;
    }
    return std::pair{coefficient, rest.size() == 1 ? rest.front() : Expr::product(std::move(rest))};
}

// odd(a+b) = odd a even b + even a odd b; multiple and sign reduced by recursion.
auto expand_odd(const Pair& fn, const Expr& e) -> Expr {
    const std::vector<Expr> terms = summands(e);
    if (terms.size() > 1) {
        const Expr a = terms.front();
        const Expr b = terms.size() == 2 ? terms[1] : Expr::sum(std::vector<Expr>(terms.begin() + 1, terms.end()));
        return Expr::sum({Expr::product({expand_odd(fn, a), expand_even(fn, b)}),
                          Expr::product({expand_even(fn, a), expand_odd(fn, b)})});
    }
    if (const auto m = integer_multiple(e)) {
        const Expr u = m->first < 0 ? Expr::product({Expr::integer(-m->first), m->second}) : m->second;
        const Expr reduced = m->first < 0 ? Expr::product({Expr::integer(-1), expand_odd(fn, u)}) : expand_odd(fn, Expr::sum({Expr::product({Expr::integer(m->first - 1), m->second}), m->second}));
        return reduced;
    }
    return Expr::apply(fn.odd, {e});
}
// even(a+b) = even a even b + minus * odd a odd b.
auto expand_even(const Pair& fn, const Expr& e) -> Expr {
    const std::vector<Expr> terms = summands(e);
    if (terms.size() > 1) {
        const Expr a = terms.front();
        const Expr b = terms.size() == 2 ? terms[1] : Expr::sum(std::vector<Expr>(terms.begin() + 1, terms.end()));
        return Expr::sum({Expr::product({expand_even(fn, a), expand_even(fn, b)}),
                          Expr::product({Expr::integer(fn.minus), expand_odd(fn, a), expand_odd(fn, b)})});
    }
    if (const auto m = integer_multiple(e)) {
        const Expr u = m->first < 0 ? Expr::product({Expr::integer(-m->first), m->second}) : m->second;
        return m->first < 0 ? expand_even(fn, u) : expand_even(fn, Expr::sum({Expr::product({Expr::integer(m->first - 1), m->second}), m->second}));
    }
    return Expr::apply(fn.even, {e});
}

const Pair kCircular{.odd = "sin", .even = "cos", .minus = -1, .odd_is_odd = true};
const Pair kHyperbolic{.odd = "sinh", .even = "cosh", .minus = 1, .odd_is_odd = true};

template <typename Node>
[[nodiscard]] auto rewrite_tree(const Expr& e, const Node& node) -> Result<Expr> {
    return std::visit(
        [&]<typename T>(const T& n) -> Result<Expr> {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return node(e);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return try_transform(n.terms, [&](const Expr& t) { return rewrite_tree(t, node); })
                    .and_then([&](std::vector<Expr> terms) { return node(Expr::sum(std::move(terms))); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return try_transform(n.factors, [&](const Expr& f) { return rewrite_tree(f, node); })
                    .and_then([&](std::vector<Expr> factors) { return node(Expr::product(std::move(factors))); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return zip_results(rewrite_tree(n.base, node), rewrite_tree(n.exponent, node))
                    .and_then([&](const auto& parts) {
                        return node(Expr::power(std::get<0>(parts), std::get<1>(parts)));
                    });
            } else {
                return try_transform(n.args, [&](const Expr& a) { return rewrite_tree(a, node); })
                    .and_then([&](std::vector<Expr> args) { return node(Expr::apply(n.name, std::move(args))); });
            }
        },
        e.node().value);
}

}  // namespace

auto expand_log(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        if (const auto call = unary_call(u); call && (call->first == "ln" || call->first == "log")) {
            return log_of(call->first, call->second);
        }
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_power(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        if (const auto power = get_ref<PowerNode>(u.node().value)) {
            const Expr& base = power->get().base;
            const Expr& exponent = power->get().exponent;
            if (const auto mul = get_ref<MulNode>(base.node().value)) {
                std::vector<Expr> factors;
                for (const Expr& factor : mul->get().factors) {
                    factors.push_back(Expr::power(factor, exponent));
                }
                return Expr::product(std::move(factors));  // (a b)^c = a^c b^c
            }
            if (const auto inner = get_ref<PowerNode>(base.node().value)) {
                return Expr::power(inner->get().base, inner->get().exponent * exponent);  // (a^b)^c = a^(b c)
            }
        }
        if (const auto call = unary_call(u); call && (call->first == "ln" || call->first == "log")) {
            return log_of(call->first, call->second);  // log(a^b) = b log a, log(a b) = ...
        }
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_trig(const Expr& e) -> Result<Expr> {
    const auto node = [](const Expr& u) -> Result<Expr> {
        const auto call = unary_call(u);
        if (!call) {
            return u;
        }
        const Expr& arg = call->second;
        const std::string& name = call->first;
        // Every circular function through (sin, cos) of the argument, every hyperbolic one through
        // (sinh, cosh); the reciprocals and tangents as ratios of those fully expanded forms.
        const auto odd = [&](const Pair& fn) { return expand_odd(fn, arg); };
        const auto even = [&](const Pair& fn) { return expand_even(fn, arg); };
        const auto inverse = [](const Expr& v) { return Expr::power(v, Expr::integer(-1)); };
        if (name == "sin") return odd(kCircular);
        if (name == "cos") return even(kCircular);
        if (name == "tan") return Expr::product({odd(kCircular), inverse(even(kCircular))});
        if (name == "cot") return Expr::product({even(kCircular), inverse(odd(kCircular))});
        if (name == "sec") return inverse(even(kCircular));
        if (name == "csc") return inverse(odd(kCircular));
        if (name == "sinh") return odd(kHyperbolic);
        if (name == "cosh") return even(kHyperbolic);
        if (name == "tanh") return Expr::product({odd(kHyperbolic), inverse(even(kHyperbolic))});
        if (name == "coth") return Expr::product({even(kHyperbolic), inverse(odd(kHyperbolic))});
        if (name == "sech") return inverse(even(kHyperbolic));
        if (name == "csch") return inverse(odd(kHyperbolic));
        return u;
    };
    return rewrite_tree(e, node).and_then(simplify);
}

auto expand_complex(const Expr& e) -> Result<Expr> { return cartesian_form(e); }

auto contract_trig(const Expr& e, std::string_view var) -> Result<Expr> {
    return simplify(e).and_then([&](const Expr& s) -> Result<Expr> {
        const auto poly = to_trig_poly(s, var);
        return poly ? simplify(trig_poly_to_expr(*poly, var)) : make_error<Expr>(MathError::not_implemented);
    });
}

namespace {

// Rewrites that a sign assumption on a symbol licenses.
[[nodiscard]] auto apply_sign(const Expr& e, const std::map<std::string, int>& sign) -> Expr {
    const auto node = [&](const Expr& u) -> Result<Expr> {
        // abs(s) and sign(s) for a signed symbol.
        if (const auto call = unary_call(u)) {
            if (const auto s = get_ref<SymbolNode>(call->second.node().value)) {
                const auto it = sign.find(s->get().name);
                if (it != sign.end()) {
                    if (call->first == "abs") {
                        return it->second > 0 ? call->second : Expr::product({Expr::integer(-1), call->second});
                    }
                    if (call->first == "sign") {
                        return Expr::integer(it->second);
                    }
                }
            }
            // sqrt(s^2) for a signed symbol.
            if (call->first == "sqrt") {
                if (const auto power = get_ref<PowerNode>(call->second.node().value)) {
                    if (const auto s = get_ref<SymbolNode>(power->get().base.node().value);
                        s && power->get().exponent == Expr::integer(2)) {
                        const auto found = sign.find(s->get().name);
                        if (found != sign.end()) {
                            return found->second > 0 ? power->get().base
                                                     : Expr::product({Expr::integer(-1), power->get().base});
                        }
                    }
                }
            }
        }
        // (s^2)^(1/2) for a signed symbol.
        if (const auto power = get_ref<PowerNode>(u.node().value)) {
            const auto half = Expr::rational(1, 2);
            if (const auto inner = get_ref<PowerNode>(power->get().base.node().value);
                inner && half && power->get().exponent == *half && inner->get().exponent == Expr::integer(2)) {
                if (const auto s = get_ref<SymbolNode>(inner->get().base.node().value)) {
                    const auto found = sign.find(s->get().name);
                    if (found != sign.end()) {
                        return found->second > 0 ? inner->get().base
                                                 : Expr::product({Expr::integer(-1), inner->get().base});
                    }
                }
            }
        }
        return u;
    };
    return rewrite_tree(e, node).value_or(e);  // the node never errors
}

}  // namespace

auto simplify_assuming(const Expr& e, std::span<const Assumption> assumptions) -> Result<Expr> {
    Expr current = e;
    std::map<std::string, int> sign;
    for (const Assumption& fact : assumptions) {
        switch (fact.kind) {
            case AssumptionKind::equal:
                current = substitute(current, Expr::symbol(fact.symbol), fact.value);
                break;
            case AssumptionKind::positive:
                sign[fact.symbol] = 1;
                break;
            case AssumptionKind::negative:
                sign[fact.symbol] = -1;
                break;
            case AssumptionKind::nonzero:
                break;  // simplify already folds symbol^0 and symbol/symbol
        }
    }
    return simplify(current).and_then([&](const Expr& simplified) {
        return sign.empty() ? Result<Expr>{simplified} : simplify(apply_sign(simplified, sign));
    });
}

auto simplified_size(const Expr& e) -> Result<std::size_t> {
    return simplify(e).transform([](const Expr& s) { return s.size(); });
}

auto smaller_form(const Expr& a, const Expr& b) -> Result<Expr> {
    return zip_results(simplify(a), simplify(b)).transform([](const auto& parts) {
        const auto& [sa, sb] = parts;
        return sb.size() < sa.size() ? sb : sa;
    });
}

}  // namespace nimblecas
