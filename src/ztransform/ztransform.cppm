// NimbleCAS table-driven symbolic unilateral Z-transform and exact rational inverse.
// @author Olumuyiwa Oluwasanmi
//
// z_transform(f, n, z) computes F(z) = sum_{n=0}^inf f[n] z^{-n} by linearity over
// elementary discrete-time forms in n:
//
//   Z{c}               = c * z / (z - 1)                (c free of n)
//   Z{n}               = z / (z - 1)^2
//   Z{n^2}             = z * (z + 1) / (z - 1)^3
//   Z{a^n}             = z / (z - a)                    (a free of n)
//   Z{n * a^n}         = a * z / (z - a)^2              (a free of n)
//   Z{delta(n - k)}    = z^(-k)                         (integer k >= 0)
//   Z{heaviside(n - k)}= z^(1 - k) / (z - 1)            (integer k >= 0)
//   Z{cos(w * n)}      = z * (z - cos(w)) / (z^2 - 2*z*cos(w) + 1)
//   Z{sin(w * n)}      = z * sin(w) / (z^2 - 2*z*cos(w) + 1)
//
// inverse_ztransform(F, z, n) inverts proper causal rational F(z) over Q by
// partial-fraction decomposing F(z)/z via nimblecas.pfd. Non-rational F,
// improper F (polynomial part in F(z)/z), or irreducible quadratic/higher-degree
// denominator factors return MathError::not_implemented (Rule 32).

export module nimblecas.ztransform;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.ratpoly;
import nimblecas.pfd;

export namespace nimblecas {

// A power of a rational function is expanded up to degree 1000; beyond it, and for a shift of
// dirac or heaviside that leaves 64 bits, the answer is not_implemented.
[[nodiscard]] auto z_transform(const Expr& f, std::string_view n, std::string_view z)
    -> Result<Expr>;

[[nodiscard]] auto inverse_ztransform(const Expr& F, std::string_view z, std::string_view n)
    -> Result<Expr>;

}  // namespace nimblecas

namespace nimblecas {
namespace {

[[nodiscard]] auto zt_integer_value(const Expr& e) -> std::optional<std::int64_t> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) return std::nullopt;
    if (auto i = as<std::int64_t>((*c)->value)) return **i;
    if (auto pr = as<std::pair<std::int64_t, std::int64_t>>((*c)->value)) {
        if ((*pr)->second == 1) return (*pr)->first;
    }
    return std::nullopt;
}

[[nodiscard]] auto zt_rational_to_expr(const Rational& r) -> Result<Expr> {
    if (r.denominator() == 1) return Expr::integer(r.numerator());
    return Expr::rational(r.numerator(), r.denominator());
}

[[nodiscard]] auto zt_linear_coeff(const Expr& arg, const Expr& n) -> std::optional<Expr> {
    if (arg.is_equivalent_to(n)) return Expr::integer(1);
    if (auto mul = as<MulNode>(arg.node().value)) {
        std::vector<Expr> rest;
        bool saw_n = false;
        for (const Expr& factor : (*mul)->factors) {
            if (!saw_n && factor.is_equivalent_to(n)) {
                saw_n = true;
            } else if (free_of(factor, n)) {
                rest.push_back(factor);
            } else {
                return std::nullopt;
            }
        }
        if (!saw_n) return std::nullopt;
        if (rest.empty()) return Expr::integer(1);
        if (rest.size() == 1) return rest.front();
        return Expr::product(std::move(rest));
    }
    return std::nullopt;
}

[[nodiscard]] auto zt_shift(const Expr& arg, const Expr& n) -> std::optional<std::int64_t> {
    if (arg.is_equivalent_to(n)) return 0;
    if (auto add = as<AddNode>(arg.node().value)) {
        bool saw_n = false;
        std::int64_t c = 0;
        for (const Expr& term : (*add)->terms) {
            if (!saw_n && term.is_equivalent_to(n)) {
                saw_n = true;
            } else if (auto v = zt_integer_value(term);
                       v && !__builtin_add_overflow(c, *v, &c)) {
                continue;
            } else {
                return std::nullopt;
            }
        }
        if (saw_n) return c;
    }
    return std::nullopt;
}

[[nodiscard]] auto zt_transform_fn(const FunctionNode& fn, const Expr& n, const Expr& z)
    -> Result<Expr> {
    if (fn.args.size() != 1) return make_error<Expr>(MathError::not_implemented);

    if (fn.name == "dirac" || fn.name == "heaviside") {
        auto c = zt_shift(fn.args.front(), n);
        if (!c || *c > 0 || *c == std::numeric_limits<std::int64_t>::min()) {
            return make_error<Expr>(MathError::not_implemented);
        }
        const std::int64_t k = -(*c);  // arg is n - k with k >= 0
        if (fn.name == "dirac") {
            return (k == 0) ? Expr::integer(1) : Expr::power(z, Expr::integer(-k));
        }
        // Z{u(n - k)} = z^(1 - k) / (z - 1)
        Expr num = (1 - k == 0) ? Expr::integer(1) : Expr::power(z, Expr::integer(1 - k));
        Expr den = Expr::sum({z, Expr::integer(-1)});
        return Expr::product({std::move(num), Expr::power(std::move(den), Expr::integer(-1))});
    }

    auto w = zt_linear_coeff(fn.args.front(), n);
    if (!w) return make_error<Expr>(MathError::not_implemented);

    if (fn.name == "cos" || fn.name == "sin") {
        Expr cos_w = Expr::apply("cos", {*w});
        Expr den = Expr::sum({
            Expr::power(z, Expr::integer(2)),
            Expr::product({Expr::integer(-2), z, cos_w}),
            Expr::integer(1),
        });
        Expr num = (fn.name == "cos")
                       ? Expr::product({z, Expr::sum({z, Expr::product({Expr::integer(-1), cos_w})})})
                       : Expr::product({z, Expr::apply("sin", {*w})});
        return Expr::product({std::move(num), Expr::power(std::move(den), Expr::integer(-1))});
    }

    return make_error<Expr>(MathError::not_implemented);
}

[[nodiscard]] auto zt_transform_impl(const Expr& f, const Expr& n, const Expr& z) -> Result<Expr> {
    if (free_of(f, n)) {
        if (f.is_equivalent_to(Expr::integer(0))) return Expr::integer(0);
        // c * z / (z - 1)
        Expr den = Expr::sum({z, Expr::integer(-1)});
        return Expr::product({f, z, Expr::power(std::move(den), Expr::integer(-1))});
    }

    const ExprNode& node = f.node();
    if (as<SymbolNode>(node.value)) {
        // n -> z / (z - 1)^2
        Expr den = Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-2));
        return Expr::product({z, std::move(den)});
    }

    if (auto pwr = as<PowerNode>(node.value)) {
        if ((*pwr)->base.is_equivalent_to(n)) {
            if (auto k = zt_integer_value((*pwr)->exponent)) {
                if (*k == 1) {
                    return Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-2))});
                }
                if (*k == 2) {
                    Expr num = Expr::product({z, Expr::sum({z, Expr::integer(1)})});
                    Expr den = Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-3));
                    return Expr::product({std::move(num), std::move(den)});
                }
            }
            return make_error<Expr>(MathError::not_implemented);
        }
        // a^n where a is free of n -> z / (z - a)
        if (free_of((*pwr)->base, n) && (*pwr)->exponent.is_equivalent_to(n)) {
            Expr den = Expr::sum({z, Expr::product({Expr::integer(-1), (*pwr)->base})});
            return Expr::product({z, Expr::power(std::move(den), Expr::integer(-1))});
        }
        return make_error<Expr>(MathError::not_implemented);
    }

    if (auto fn = as<FunctionNode>(node.value)) {
        return zt_transform_fn(**fn, n, z);
    }

    if (auto add = as<AddNode>(node.value)) {
        std::vector<Expr> terms;
        terms.reserve((*add)->terms.size());
        for (const Expr& term : (*add)->terms) {
            auto lt = zt_transform_impl(term, n, z);
            if (!lt) return lt;
            terms.push_back(std::move(*lt));
        }
        return Expr::sum(std::move(terms));
    }

    if (auto mul = as<MulNode>(node.value)) {
        std::vector<Expr> constants;
        std::vector<Expr> variables;
        for (const Expr& factor : (*mul)->factors) {
            if (free_of(factor, n)) {
                constants.push_back(factor);
            } else {
                variables.push_back(factor);
            }
        }
        // Handle n * a^n
        if (variables.size() == 2) {
            Expr a_base = Expr::integer(0);
            bool is_n_an = false;
            for (std::size_t idx = 0; idx < 2; ++idx) {
                const Expr& v0 = variables[idx];
                const Expr& v1 = variables[1 - idx];
                if (v0.is_equivalent_to(n)) {
                    if (auto pwr = as<PowerNode>(v1.node().value)) {
                        if (free_of((*pwr)->base, n) && (*pwr)->exponent.is_equivalent_to(n)) {
                            a_base = (*pwr)->base;
                            is_n_an = true;
                            break;
                        }
                    }
                }
            }
            if (is_n_an) {
                Expr den = Expr::sum({z, Expr::product({Expr::integer(-1), a_base})});
                Expr core = Expr::product({a_base, z, Expr::power(std::move(den), Expr::integer(-2))});
                if (constants.empty()) return core;
                constants.push_back(std::move(core));
                return Expr::product(std::move(constants));
            }
            return make_error<Expr>(MathError::not_implemented);
        }
        if (variables.size() != 1) {
            return make_error<Expr>(MathError::not_implemented);
        }
        auto lg = zt_transform_impl(variables.front(), n, z);
        if (!lg) return lg;
        if (constants.empty()) return lg;
        constants.push_back(std::move(*lg));
        return Expr::product(std::move(constants));
    }

    return make_error<Expr>(MathError::not_implemented);
}

[[nodiscard]] auto zt_poly_pow(const RationalPoly& b, std::int64_t n) -> Result<RationalPoly> {
    RationalPoly acc = RationalPoly::constant(Rational::from_int(1));
    for (std::int64_t k = 0; k < n; ++k) {
        auto next = acc.multiply(b);
        if (!next) return next;
        acc = std::move(*next);
    }
    return acc;
}

// The highest degree a ratio is expanded to.
constexpr std::int64_t kZtMaxDegree = 1000;

struct ZtRatio {
    RationalPoly num;
    RationalPoly den;
};

[[nodiscard]] auto zt_extract_ratio(const Expr& u, std::string_view var) -> Result<ZtRatio> {
    const RationalPoly one = RationalPoly::constant(Rational::from_int(1));
    const ExprNode& node = u.node();

    if (auto c = as<ConstantNode>(node.value)) {
        if (auto i = as<std::int64_t>((*c)->value)) {
            return ZtRatio{.num = RationalPoly::constant(Rational::from_int(**i)), .den = one};
        }
        if (auto pr = as<std::pair<std::int64_t, std::int64_t>>((*c)->value)) {
            auto r = Rational::make((*pr)->first, (*pr)->second);
            if (!r) return make_error<ZtRatio>(r.error());
            return ZtRatio{.num = RationalPoly::constant(*r), .den = one};
        }
        return make_error<ZtRatio>(MathError::not_implemented);
    }

    if (auto sym = as<SymbolNode>(node.value)) {
        if ((*sym)->name == var) {
            return ZtRatio{.num = RationalPoly::monomial(Rational::from_int(1), 1), .den = one};
        }
        return make_error<ZtRatio>(MathError::not_implemented);
    }

    if (auto add = as<AddNode>(node.value)) {
        ZtRatio acc{.num = RationalPoly{}, .den = one};
        for (const Expr& term : (*add)->terms) {
            auto r = zt_extract_ratio(term, var);
            if (!r) return r;
            auto ad = acc.num.multiply(r->den);
            auto bc = r->num.multiply(acc.den);
            auto bd = acc.den.multiply(r->den);
            if (!ad || !bc || !bd) return make_error<ZtRatio>(MathError::overflow);
            auto sum = ad->add(*bc);
            if (!sum) return make_error<ZtRatio>(sum.error());
            acc.num = std::move(*sum);
            acc.den = std::move(*bd);
            if (std::max(acc.num.degree(), acc.den.degree()) > kZtMaxDegree) {
                return make_error<ZtRatio>(MathError::not_implemented);
            }
        }
        return acc;
    }

    if (auto mul = as<MulNode>(node.value)) {
        ZtRatio acc{.num = one, .den = one};
        for (const Expr& factor : (*mul)->factors) {
            auto r = zt_extract_ratio(factor, var);
            if (!r) return r;
            auto nn = acc.num.multiply(r->num);
            auto dd = acc.den.multiply(r->den);
            if (!nn || !dd) return make_error<ZtRatio>(MathError::overflow);
            acc.num = std::move(*nn);
            acc.den = std::move(*dd);
            if (std::max(acc.num.degree(), acc.den.degree()) > kZtMaxDegree) {
                return make_error<ZtRatio>(MathError::not_implemented);
            }
        }
        return acc;
    }

    if (auto pwr = as<PowerNode>(node.value)) {
        auto k = zt_integer_value((*pwr)->exponent);
        if (!k) return make_error<ZtRatio>(MathError::not_implemented);
        auto base = zt_extract_ratio((*pwr)->base, var);
        if (!base) return base;
        if (*k == 0) return ZtRatio{.num = one, .den = one};
        const std::int64_t degree =
            std::max({base->num.degree(), base->den.degree(), std::int64_t{1}});
        if (*k > kZtMaxDegree / degree || *k < -(kZtMaxDegree / degree)) {
            return make_error<ZtRatio>(MathError::not_implemented);
        }
        if (*k > 0) {
            auto np = zt_poly_pow(base->num, *k);
            auto dp = zt_poly_pow(base->den, *k);
            if (!np || !dp) return make_error<ZtRatio>(MathError::overflow);
            return ZtRatio{.num = std::move(*np), .den = std::move(*dp)};
        }
        if (base->num.is_zero()) return make_error<ZtRatio>(MathError::division_by_zero);
        auto np = zt_poly_pow(base->den, -(*k));
        auto dp = zt_poly_pow(base->num, -(*k));
        if (!np || !dp) return make_error<ZtRatio>(MathError::overflow);
        return ZtRatio{.num = std::move(*np), .den = std::move(*dp)};
    }

    return make_error<ZtRatio>(MathError::not_implemented);
}

[[nodiscard]] auto zt_linear_root(const RationalPoly& q) -> std::optional<Rational> {
    if (q.degree() != 1) return std::nullopt;
    auto c0_neg = q.coefficient(0).negate();
    if (!c0_neg) return std::nullopt;
    auto div = c0_neg->divide(q.coefficient(1));
    if (!div) return std::nullopt;
    return *div;
}

[[nodiscard]] auto zt_int_sqrt(std::int64_t n) -> std::optional<std::int64_t> {
    if (n < 0) return std::nullopt;
    const auto approx = static_cast<std::int64_t>(std::llround(std::sqrt(static_cast<double>(n))));
    for (std::int64_t cand = approx > 1 ? approx - 1 : 0; cand <= approx + 1; ++cand) {
        std::int64_t sq = 0;
        if (!__builtin_mul_overflow(cand, cand, &sq) && sq == n) return cand;
    }
    return std::nullopt;
}

[[nodiscard]] auto zt_rat_sqrt(const Rational& w) -> std::optional<Rational> {
    auto sn = zt_int_sqrt(w.numerator());
    auto sd = zt_int_sqrt(w.denominator());
    if (!sn || !sd) return std::nullopt;
    auto r = Rational::make(*sn, *sd);
    return r ? std::optional<Rational>{*r} : std::nullopt;
}

[[nodiscard]] auto zt_invert_linear_pole(const Rational& eff_c, const Rational& pole,
                                         std::int64_t power, const Expr& n) -> Result<Expr> {
    auto c_expr = zt_rational_to_expr(eff_c);
    if (!c_expr) return c_expr;

    if (pole.is_zero()) {
        const std::int64_t shift = power - 1;
        Expr arg = (shift == 0) ? n : Expr::sum({n, Expr::integer(-shift)});
        return Expr::product({*c_expr, Expr::apply("dirac", {std::move(arg)})});
    }

    auto a_expr = zt_rational_to_expr(pole);
    if (!a_expr) return a_expr;

    if (power == 1) {
        Expr an = (pole.numerator() == 1 && pole.denominator() == 1)
                      ? Expr::integer(1)
                      : Expr::power(*a_expr, n);
        return Expr::product({*c_expr, std::move(an)});
    }
    if (power == 2) {
        auto c_over_a = eff_c.divide(pole);
        if (!c_over_a) return make_error<Expr>(c_over_a.error());
        auto ca_expr = zt_rational_to_expr(*c_over_a);
        if (!ca_expr) return ca_expr;
        Expr an = (pole.numerator() == 1 && pole.denominator() == 1)
                      ? Expr::integer(1)
                      : Expr::power(*a_expr, n);
        return Expr::product({*ca_expr, n, std::move(an)});
    }
    return make_error<Expr>(MathError::not_implemented);
}

[[nodiscard]] auto zt_invert_term(const PartialFractionTerm& term, const Expr& n) -> Result<Expr> {
    if (term.factor.degree() == 1) {
        auto pole = zt_linear_root(term.factor);
        if (!pole) return make_error<Expr>(MathError::not_implemented);
        const Rational c = term.numerator.coefficient(0);
        const Rational lc = term.factor.coefficient(1);
        Rational lc_pow = Rational::from_int(1);
        for (std::int64_t p = 0; p < term.power; ++p) {
            auto next = lc_pow.multiply(lc);
            if (!next) return make_error<Expr>(next.error());
            lc_pow = *next;
        }
        auto eff_c = c.divide(lc_pow);
        if (!eff_c) return make_error<Expr>(eff_c.error());
        return zt_invert_linear_pole(*eff_c, *pole, term.power, n);
    }

    // Monic square-free quadratic factor z^2 + b z + c with rational roots (power == 1).
    if (term.factor.degree() == 2 && term.power == 1) {
        const Rational lc = term.factor.coefficient(2);
        auto b_res = term.factor.coefficient(1).divide(lc);
        auto c_res = term.factor.coefficient(0).divide(lc);
        auto k1_res = term.numerator.coefficient(1).divide(lc);
        auto k0_res = term.numerator.coefficient(0).divide(lc);
        if (!b_res || !c_res || !k1_res || !k0_res) {
            return make_error<Expr>(MathError::overflow);
        }
        // disc = b^2 - 4c
        auto b2 = b_res->multiply(*b_res);
        auto c4 = c_res->multiply(Rational::from_int(4));
        if (!b2 || !c4) return make_error<Expr>(MathError::overflow);
        auto disc = b2->subtract(*c4);
        if (!disc) return make_error<Expr>(disc.error());
        auto sq = zt_rat_sqrt(*disc);
        if (!sq) return make_error<Expr>(MathError::not_implemented);

        auto half = Rational::make(1, 2);
        auto r1_n = b_res->negate();
        if (!half || !r1_n) return make_error<Expr>(MathError::overflow);
        auto r1_sum = r1_n->add(*sq);
        auto r2_diff = r1_n->subtract(*sq);
        if (!r1_sum || !r2_diff) return make_error<Expr>(MathError::overflow);
        auto r1 = r1_sum->multiply(*half);
        auto r2 = r2_diff->multiply(*half);
        if (!r1 || !r2) return make_error<Expr>(MathError::overflow);
        auto diff = r1->subtract(*r2);
        if (!diff || diff->is_zero()) return make_error<Expr>(MathError::not_implemented);
        // (k1*z + k0) / ((z - r1)(z - r2)) = A/(z - r1) + B/(z - r2)
        auto num_r1 = k1_res->multiply(*r1);
        auto num_r2 = k1_res->multiply(*r2);
        if (!num_r1 || !num_r2) return make_error<Expr>(MathError::overflow);
        auto vr1 = num_r1->add(*k0_res);
        auto vr2 = num_r2->add(*k0_res);
        if (!vr1 || !vr2) return make_error<Expr>(MathError::overflow);
        auto A = vr1->divide(*diff);
        auto B_neg = vr2->divide(*diff);
        if (!A || !B_neg) return make_error<Expr>(MathError::overflow);
        auto B = B_neg->negate();
        if (!B) return make_error<Expr>(B.error());

        auto t1 = zt_invert_linear_pole(*A, *r1, 1, n);
        auto t2 = zt_invert_linear_pole(*B, *r2, 1, n);
        if (!t1 || !t2) return make_error<Expr>(MathError::not_implemented);
        return Expr::sum({std::move(*t1), std::move(*t2)});
    }

    return make_error<Expr>(MathError::not_implemented);
}

}  // namespace

auto z_transform(const Expr& f, std::string_view n_name, std::string_view z_name) -> Result<Expr> {
    if (n_name.empty() || z_name.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    auto raw = zt_transform_impl(f, Expr::symbol(std::string(n_name)), Expr::symbol(std::string(z_name)));
    if (!raw) return raw;
    return simplify(*raw);
}

auto inverse_ztransform(const Expr& F, std::string_view z_name, std::string_view n_name)
    -> Result<Expr> {
    if (z_name.empty() || n_name.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    const Expr n = Expr::symbol(std::string(n_name));

    auto ratio = zt_extract_ratio(F, z_name);
    if (!ratio) return make_error<Expr>(ratio.error());
    if (ratio->den.is_zero()) return make_error<Expr>(MathError::division_by_zero);

    const RationalPoly z_poly = RationalPoly::monomial(Rational::from_int(1), 1);
    auto den_times_z = ratio->den.multiply(z_poly);
    if (!den_times_z) return make_error<Expr>(den_times_z.error());

    auto pfd = partial_fractions(ratio->num, *den_times_z);
    if (!pfd) return make_error<Expr>(pfd.error());

    if (!pfd->polynomial_part.is_zero()) {
        return make_error<Expr>(MathError::not_implemented);
    }

    if (pfd->terms.empty()) {
        return Expr::integer(0);
    }

    std::vector<Expr> sum_terms;
    sum_terms.reserve(pfd->terms.size());
    for (const auto& t : pfd->terms) {
        auto inv = zt_invert_term(t, n);
        if (!inv) return inv;
        sum_terms.push_back(std::move(*inv));
    }
    return simplify(Expr::sum(std::move(sum_terms)));
}

}  // namespace nimblecas
