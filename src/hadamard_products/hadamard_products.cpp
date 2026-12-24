// The factorization of Hadamard and Weierstrass: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hadamard_products;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bernoulli_polynomials;
import nimblecas.symbolic;
import nimblecas.symconst;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.tensor_algebra;
import nimblecas.complex_expressions;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.entire_growth;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra.zero;

namespace nimblecas {
namespace {

using Coefficients = std::vector<Expr>;

auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
auto over(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(num(0)); }
auto call(std::string_view name, std::vector<Expr> args) -> Expr { return Expr::apply(std::string{name}, std::move(args)); }
auto rational(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto number(const BigRational& q) -> Expr { return exact_expr(q).value_or(num(0)); }

auto whole_number(const Expr& e) -> std::optional<std::int64_t> {
    const auto constant = get_ref<ConstantNode>(e.node().value);
    if (!constant) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(constant->get().value)) {
        return n->get();
    }
    const auto q = get_ref<std::pair<std::int64_t, std::int64_t>>(constant->get().value);
    return q && q->get().second == 1 ? std::optional{q->get().first} : std::nullopt;
}
auto is_zero(const Expr& e) -> Result<bool> {
    return prove_complex_zero(e).and_then([](Proof p) { return p == Proof::undecided ? make_error<bool>(MathError::not_implemented) : Result<bool>{p == Proof::yes}; });
}
// The whole number that e is, by a guess in double precision and a proof; nothing when it is none.
auto proved_whole(const Expr& e) -> Result<std::optional<std::int64_t>> {
    if (const auto n = whole_number(e)) {
        return std::optional{*n};
    }
    return eval_complex(e, {}).transform_error([](MathError) { return MathError::not_implemented; }).and_then([&](std::complex<double> v) -> Result<std::optional<std::int64_t>> {
        const double near = std::round(v.real());
        if (std::abs(v - near) > 1e-6 || std::abs(near) > 1e9) {
            return std::optional<std::int64_t>{};
        }
        const auto n = static_cast<std::int64_t>(near);
        return is_zero(e - num(n)).transform([&](bool yes) { return yes ? std::optional{n} : std::optional<std::int64_t>{}; });
    });
}

// --- Polynomials with expressions as coefficients -----------------------------------------------------

auto product(const Coefficients& a, const Coefficients& b, std::size_t size) -> Coefficients {
    Coefficients out(std::min(size, a.size() + b.size() - 1), num(0));
    for (std::size_t i = 0; i < std::min(a.size(), out.size()); ++i) {
        for (const auto& [to, c] : std::views::zip(std::span{out}.subspan(i), b)) {
            to = to + a[i] * c;
        }
    }
    return out;
}
auto simplified(Coefficients c) -> Result<Coefficients> {
    Result<Coefficients> out = Coefficients{};
    for (const Expr& e : c) {
        out = zip_results(out, simplify(e)).transform([](const auto& p) {
            Coefficients v = std::get<0>(p);
            v.push_back(std::get<1>(p));
            return v;
        });
    }
    return out;
}
// The first index above or at `from` with a coefficient that is not 0.
auto first_nonzero(const Coefficients& c, std::size_t from) -> Result<std::size_t> {
    for (std::size_t k = from; k < c.size(); ++k) {
        const auto zero = is_zero(c[k]);
        if (zero != true) {
            return zero.transform([&](bool) { return k; });
        }
    }
    return make_error<std::size_t>(MathError::domain_error);
}
// a = c z^m p(z) with p(0) = 1.
struct Split {
    Expr lead = num(1);
    std::int64_t power = 0;
    Coefficients rest;
};
auto split(const Coefficients& a, std::size_t from) -> Result<Split> {
    return first_nonzero(a, from).and_then([&](std::size_t m) {
        Coefficients rest;
        for (const Expr& c : a | std::views::drop(static_cast<std::ptrdiff_t>(m))) {
            rest.push_back(c / a[m]);
        }
        rest.front() = num(1);
        return simplified(rest).transform([&](const Coefficients& r) { return Split{a[m], static_cast<std::int64_t>(m), r}; });
    });
}

// --- The Taylor coefficients of the functions ---------------------------------------------------------

// g(b + h) = lead h^order exp(l_1 h + l_2 h^2 + ..), with the l_k up to the genus.
struct Local {
    Expr lead = num(1);
    std::int64_t order = 0;
    Coefficients logarithm;  // from h^1 on
    std::optional<Expr> zero;
    ZeroIndex index = ZeroIndex::all_whole;
    std::optional<std::int64_t> left_out;
};
// The logarithm of 1 + t_1 h + t_2 h^2 + ...
auto logarithm_of(const Coefficients& t) -> Coefficients {
    Coefficients l;
    std::int64_t k = 1;
    for (const Expr& last : t) {
        // k l_k = k t_k - the sum of j l_j t_(k - j)
        Expr sum = num(k) * last;
        std::int64_t j = 1;
        for (const auto& [v, u] : std::views::zip(l, t | std::views::take(k - 1) | std::views::reverse)) {
            sum = sum - num(j) * v * u;
            ++j;
        }
        l.push_back(sum / num(k));
        ++k;
    }
    return l;
}
// From g(b), g'(b), g''(b) / 2, ..: enough of them. The first that is not 0 has the index `order`.
auto from_taylor(const Coefficients& c, std::int64_t order, std::int64_t genus) -> Local {
    Local out;
    out.order = order;
    out.lead = c[static_cast<std::size_t>(order)];
    Coefficients t;
    for (const Expr& e : c | std::views::drop(order + 1) | std::views::take(genus)) {
        t.push_back(e / out.lead);
    }
    out.logarithm = logarithm_of(t);
    return out;
}

// sin, cos, sinh and cosh at b.
auto circular(const EntireFactor& f, const Expr& b, std::int64_t genus) -> Result<Local> {
    const bool hyperbolic = f.function == EntireFunction::sinh || f.function == EntireFunction::cosh;
    const bool odd = f.function == EntireFunction::sine || f.function == EntireFunction::sinh;
    const Expr s = call(hyperbolic ? "sinh" : "sin", {b});
    const Expr c = call(hyperbolic ? "cosh" : "cos", {b});
    // The derivatives have the period 4 (2 for the hyperbolic ones).
    const Expr minus = num(hyperbolic ? 1 : -1);
    const std::array<Expr, 4> cycle = odd ? std::array<Expr, 4>{s, c, minus * s, minus * c} : std::array<Expr, 4>{c, minus * s, minus * c, s};
    const Expr turn = hyperbolic ? Expr::symbol("i") * pi() : pi();
    const Expr n = Expr::symbol("n");
    const Expr shift = odd ? num(0) : over(1, 2);
    // Whether b is a zero.
    return simplify(b / turn - shift).and_then(proved_whole).transform([&](const std::optional<std::int64_t>& at) {
        Coefficients taylor;
        Expr factorial = num(1);
        for (std::int64_t k = 0; k <= genus + 1; ++k) {
            const Expr& value = cycle.at(static_cast<std::size_t>(k % 4));
            const bool zero = at.has_value() && k % 2 == 0;
            taylor.push_back(zero ? num(0) : value / factorial);
            factorial = factorial * num(k + 1);
        }
        Local l = from_taylor(taylor, at ? 1 : 0, genus);
        l.zero = turn * (n + shift);
        l.left_out = at;
        return l;
    });
}

// zeta(k) for k >= 2, by powers of pi for an even k.
auto zeta_value(std::int64_t k) -> Expr {
    if (k % 2 == 1) {
        return call("zeta", {num(k)});
    }
    // (-1)^(k / 2 + 1) B_k (2 pi)^k / (2 k!)
    BigRational q = bernoulli_number(k).value_or(BigRational{}).multiply(rational(k % 4 == 2 ? 1 : -1, 2));
    for (std::int64_t j = 1; j <= k; ++j) {
        q = q.multiply(rational(2, j));
    }
    return number(q) * Expr::power(pi(), num(k));
}
auto reciprocal_gamma_at(const Expr& b, std::int64_t genus) -> Result<Local> {
    return proved_whole(b).and_then([&](const std::optional<std::int64_t>& at) -> Result<Local> {
        Local out;
        out.zero = -Expr::symbol("n");
        out.index = ZeroIndex::from_zero;
        if (!at) {
            out.lead = call("reciprocal_gamma", {b});
            Expr factorial = num(1);
            for (std::int64_t k = 1; k <= genus; ++k) {
                factorial = factorial * num(k);
                out.logarithm.push_back(-(k == 1 ? call("digamma", {b}) : call("polygamma", {num(k - 1), b})) / factorial);
            }
            return out;
        }
        if (*at > 20 || *at < -20) {
            return make_error<Local>(MathError::not_implemented);
        }
        // -log gamma(1 + h) = gamma h - zeta(2) h^2 / 2 + zeta(3) h^3 / 3 - .., and the factors up to b + h.
        const std::int64_t steps = *at >= 1 ? *at - 1 : -*at;
        BigRational lead = rational(1, 1);
        for (std::int64_t j = 1; j <= steps; ++j) {
            lead = lead.multiply(*at >= 1 ? rational(1, j) : rational(-j, 1));
        }
        out.lead = number(lead);
        for (std::int64_t k = 1; k <= genus; ++k) {
            BigRational sum;  // of j^-k
            for (std::int64_t j = 1; j <= steps; ++j) {
                sum = sum.add(rational(1, j).pow(k).value_or(BigRational{}));
            }
            const std::int64_t sign = k % 2 == 1 ? 1 : -1;
            const Expr first = k == 1 ? euler_gamma() : num(sign) * zeta_value(k) / num(k);
            // log(1 - h / j) for the steps down, and -log(1 + h / j) for those up.
            const BigRational factors = sum.multiply(rational(*at >= 1 ? -sign : -1, k));
            out.logarithm.push_back(first + number(factors));
        }
        if (*at <= 0) {
            out.order = 1;
            out.left_out = steps;
        }
        return out;
    });
}

// The others at 0.
auto airy_taylor(bool second, std::int64_t genus) -> Coefficients {
    const auto third = [](std::int64_t n) { return Expr::power(num(3), over(n, 3)); };
    const Expr root = second ? Expr::power(num(3), over(1, 2)) : num(1);
    Coefficients c{root / (third(2) * call("gamma", {over(2, 3)})), num(second ? 1 : -1) * root / (third(1) * call("gamma", {over(1, 3)})), num(0)};
    // y'' = w y
    while (std::ssize(c) <= genus + 1) {
        const std::int64_t k = std::ssize(c);
        c.push_back(*std::prev(c.end(), 3) / num(k * (k - 1)));
    }
    return c;
}
auto bessel_taylor(std::int64_t n, bool modified, std::int64_t genus) -> Result<Coefficients> {
    const std::int64_t v = std::abs(n);
    if (v > 15) {
        return make_error<Coefficients>(MathError::not_implemented);
    }
    BigRational term = rational(!modified && n < 0 && v % 2 == 1 ? -1 : 1, 1);
    for (std::int64_t j = 1; j <= v; ++j) {
        term = term.multiply(rational(1, 2 * j));
    }
    Coefficients c(static_cast<std::size_t>(v), num(0));
    for (std::int64_t k = 0; 2 * k <= genus + 1; ++k) {
        c.push_back(number(term));
        c.push_back(num(0));
        term = term.multiply(rational(modified ? 1 : -1, 4 * (k + 1) * (v + k + 1)));
    }
    return c;
}
auto error_taylor(bool complement, std::int64_t genus) -> Coefficients {
    const Expr root = Expr::power(pi(), over(-1, 2));
    Coefficients c{num(complement ? 1 : 0)};
    BigRational term = rational(complement ? -2 : 2, 1);
    for (std::int64_t k = 0; 2 * k <= genus + 1; ++k) {
        c.push_back(number(term.multiply(rational(1, 2 * k + 1))) * root);
        c.push_back(num(0));
        term = term.multiply(rational(-1, k + 1));
    }
    return c;
}

auto local_of(const EntireFactor& f, std::int64_t genus) -> Result<Local> {
    const Expr& b = f.argument.front();
    switch (f.function) {
        case EntireFunction::sine:
        case EntireFunction::cosine:
        case EntireFunction::sinh:
        case EntireFunction::cosh: return circular(f, b, genus);
        case EntireFunction::reciprocal_gamma: return reciprocal_gamma_at(b, genus);
        default: break;
    }
    return is_zero(b).and_then([&](bool at_zero) -> Result<Local> {
        if (!at_zero) {
            return make_error<Local>(MathError::not_implemented);
        }
        switch (f.function) {
            case EntireFunction::airy_ai: return from_taylor(airy_taylor(false, genus), 0, genus);
            case EntireFunction::airy_bi: return from_taylor(airy_taylor(true, genus), 0, genus);
            case EntireFunction::bessel_j:
            case EntireFunction::bessel_i: {
                const auto n = f.parameters.empty() ? std::nullopt : whole_number(f.parameters.front());
                return n ? bessel_taylor(*n, f.function == EntireFunction::bessel_i, genus).transform([&](const Coefficients& c) { return from_taylor(c, std::abs(*n), genus); }) : make_error<Local>(MathError::not_implemented);
            }
            case EntireFunction::erf: return from_taylor(error_taylor(false, genus), 1, genus);
            case EntireFunction::erfc: return from_taylor(error_taylor(true, genus), 0, genus);
            case EntireFunction::riemann_xi: {
                if (genus != 1) {
                    return make_error<Local>(MathError::not_implemented);
                }
                Local xi;
                xi.lead = over(1, 2);
                xi.logarithm = {call("ln", {num(4) * pi()}) / num(2) - euler_gamma() / num(2) - num(1)};
                return xi;
            }
            default: return make_error<Local>(MathError::not_implemented);
        }
    });
}

// One factor g(w)^k into the result.
auto absorb(HadamardFactorization out, const EntireFactor& f) -> Result<HadamardFactorization> {
    return growth_of_factors({num(1), {num(1)}, {num(0)}, {f}}).and_then([&](const EntireGrowth& growth) {
        const std::int64_t genus = growth.genus.value_or(0);
        // w - b = a z^j (1 + ..), whose other zeros come with each zero of g at b.
        return zip_results(local_of(f, genus), split(f.argument, 1)).and_then([&, genus](const auto& parts) {
            const auto& [local, inner] = parts;
            const auto size = static_cast<std::size_t>(genus) + 1;
            const Expr k = num(f.power);
            Coefficients shifted = f.argument;
            shifted.front() = num(0);
            Coefficients exponent = out.exponent;
            exponent.resize(std::max(exponent.size(), size), num(0));
            Coefficients power{num(1)};
            for (const Expr& l : local.logarithm) {
                power = product(power, shifted, size);
                for (const auto& [to, c] : std::views::zip(exponent, power)) {
                    to = to + k * l * c;
                }
            }
            Coefficients polynomial = out.polynomial;
            for (std::int64_t i = 0; i < local.order * f.power; ++i) {
                polynomial = product(polynomial, inner.rest, 100'000);
            }
            out.multiplicity += local.order * f.power * inner.power;
            out.families.push_back({f, genus, local.zero, local.index, local.left_out});
            return zip_results(simplify(out.constant * Expr::power(local.lead * Expr::power(inner.lead, num(local.order)), k)), simplified(polynomial), simplified(exponent)).transform([&](const auto& v) {
                std::tie(out.constant, out.polynomial, out.exponent) = v;
                return out;
            });
        });
    });
}

}  // namespace

auto hadamard_factorization(const Expr& f, std::string_view var) -> Result<HadamardFactorization> {
    return entire_factors(f, var).and_then([](const EntireFactors& parts) {
        return zip_results(split(parts.polynomial, 0), simplified(parts.exponent)).and_then([&](const auto& p) {
            const auto& [polynomial, exponent] = p;
            HadamardFactorization start;
            start.multiplicity = polynomial.power;
            start.polynomial = polynomial.rest;
            start.exponent = exponent;
            start.exponent.front() = num(0);
            const Expr first = exponent.front() == num(0) ? num(1) : exp_of(exponent.front());
            return simplify(parts.constant * polynomial.lead * first).and_then([&](const Expr& c) {
                start.constant = c;
                return std::ranges::fold_left(parts.functions, Result<HadamardFactorization>{start}, [](const Result<HadamardFactorization>& out, const EntireFactor& g) { return out.and_then([&](const HadamardFactorization& h) { return absorb(h, g); }); });
            });
        });
    });
}

// --- Values -------------------------------------------------------------------------------------------

namespace {

using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::Radius;

auto rough(const balls::Ball& a) -> double {
    return balls::to_bigfloat(a).transform([](const balls::Bounded& b) { return b.middle.to_double(); }).value_or(0.0);
}
auto rough(const ComplexBall& z) -> std::complex<double> { return {rough(z.re), rough(z.im)}; }

auto evaluated(const Coefficients& c, const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall {
    return std::ranges::fold_left(c | std::views::reverse, ComplexBall{}, [&](const ComplexBall& sum, const Expr& e) { return a.add(a.multiply(sum, z), constant_ball(e, a)); });
}
// E_p(u) = (1 - u) exp(u + .. + u^p / p)
auto elementary(const ComplexArithmetic& a, const ComplexBall& u, std::int64_t p) -> ComplexBall {
    ComplexBall sum;
    ComplexBall power = u;
    for (std::int64_t k = 1; k <= p; ++k) {
        sum = a.add(sum, a.divide(power, balls::whole(k)));
        power = a.multiply(power, u);
    }
    return a.multiply(a.subtract(balls::complex_ball(1), u), a.exp(sum));
}

// The product over n >= start of E_p(t / (q + n)), for all n from there on.
auto far_product(const ComplexArithmetic& a, const ComplexBall& t, const ComplexBall& edge, std::int64_t p, double ratio) -> ComplexBall {
    // log E_p(u) = -(the sum of u^k / k for k > p), and the sum of (edge + j)^-k is zeta(k, edge). The ratio |t / edge| is at most 1/2.
    const auto last = p + 2 + static_cast<std::int64_t>(static_cast<double>(a.bits() + 8) / std::max(1.0, -std::log2(ratio)));
    ComplexBall sum;
    ComplexBall power = a.power(t, p + 1);
    for (std::int64_t k = p + 1; k <= last; ++k) {
        sum = a.subtract(sum, a.divide(a.multiply(power, balls::hurwitz_zeta_series(a, balls::complex_ball(k), edge, 0).front()), balls::whole(k)));
        power = a.multiply(power, t);
    }
    // With e = Re edge >= 1: |zeta(k, edge)| <= e^-k (1 + e / (k - 1)) <= 2 e^(1 - k), and the terms fall by 1/2 at least.
    const balls::Arithmetic low{64};
    const balls::Ball e = edge.re;
    const balls::Ball small = low.divide(balls::Ball{BigInt::from_u64(upper_bound(t).m), upper_bound(t).e, {}}, e);
    if (!small.usable() || upper_bound(small).top() > -1) {
        ComplexBall no;
        no.re.lost = true;
        return no;
    }
    const balls::Ball rest = low.multiply(ComplexArithmetic{64}.power(balls::real_ball(small), last + 1).re, balls::scaled(e, 2));
    return a.exp(widened(sum, upper_bound(rest)));
}

auto family_value(const ZeroFamily& f, const ComplexArithmetic& a, const ComplexBall& z) -> ComplexBall {
    // z_n = (w_n - b) / slope = first + n step.
    const auto at = [&](std::int64_t n) {
        const Expr w = substitute_symbols(f.zero.value_or(num(0)), std::array{std::pair{std::string{"n"}, num(n)}});
        return a.divide(a.subtract(constant_ball(w, a), constant_ball(f.factor.argument.front(), a)), constant_ball(f.factor.argument.back(), a));
    };
    const ComplexBall first = at(0);
    const ComplexBall step = a.subtract(at(1), first);
    const ComplexBall t = a.divide(z, step);
    const ComplexBall q = a.divide(first, step);
    if (!t.usable() || !q.usable()) {
        return t.usable() ? q : t;
    }
    const double size = std::abs(rough(t));
    const double start = std::abs(rough(q));
    if (size > 1e4 || start > 1e4) {
        return balls::complex_failure(MathError::not_implemented);
    }
    // Beyond the last n taken one by one |t| is at most a quarter of |q + n|.
    const auto last = static_cast<std::int64_t>(std::ceil(4.0 * size + start + 0.1 * static_cast<double>(a.bits()))) + 4;
    ComplexBall value = balls::complex_ball(1);
    for (std::int64_t n = f.index == ZeroIndex::all_whole ? -last : 0; n <= last; ++n) {
        if (n != f.left_out) {
            value = a.multiply(value, elementary(a, a.divide(t, a.add(q, balls::complex_ball(n))), f.genus));
        }
    }
    value = a.multiply(value, far_product(a, t, a.add(q, balls::complex_ball(last + 1)), f.genus, 0.25));
    if (f.index == ZeroIndex::all_whole) {
        // q - n = -(n - q), and t with it.
        value = a.multiply(value, far_product(a, -t, a.subtract(balls::complex_ball(last + 1), q), f.genus, 0.25));
    }
    return a.power(value, f.factor.power);
}

}  // namespace

auto hadamard_value(const HadamardFactorization& f, const ComplexBall& z, std::int64_t prec) -> Result<balls::ComplexBounded> {
    if (!std::ranges::all_of(f.families, [](const ZeroFamily& g) { return g.zero.has_value() && g.factor.argument.size() == 2 && g.genus <= 1 && g.factor.power >= 1; })) {
        return make_error<balls::ComplexBounded>(MathError::not_implemented);
    }
    return to_precision([&](const ComplexArithmetic& a) {
        ComplexBall value = a.multiply(a.multiply(constant_ball(f.constant, a), a.power(z, f.multiplicity)), a.multiply(evaluated(f.polynomial, a, z), a.exp(evaluated(f.exponent, a, z))));
        for (const ZeroFamily& g : f.families) {
            value = a.multiply(value, family_value(g, a, z));
        }
        return value;
    }, prec);
}

auto constant_ball(const Expr& e, const ComplexArithmetic& a) -> ComplexBall {
    const auto no = [] { return balls::complex_failure(MathError::domain_error); };
    if (const auto constant = get_ref<ConstantNode>(e.node().value)) {
        const auto& v = constant->get().value;
        if (const auto n = get_ref<std::int64_t>(v)) {
            return balls::complex_ball(n->get());
        }
        if (const auto q = get_ref<std::pair<std::int64_t, std::int64_t>>(v)) {
            return balls::real_ball(a.rational(rational(q->get().first, q->get().second)));
        }
        const auto d = get_ref<double>(v);
        return d ? balls::complex_ball({d->get(), 0.0}) : no();
    }
    if (const auto symbol = get_ref<SymbolNode>(e.node().value)) {
        const std::string& name = symbol->get().name;
        if (name == "i") {
            return balls::complex_ball(0, 1);
        }
        const auto& r = a.real();
        return name == "pi"      ? balls::real_ball(r.pi())
               : name == "e"     ? balls::real_ball(r.exp(balls::whole(1)))
               : name == "gamma" ? -balls::polygamma(a, 0, balls::complex_ball(1))
               : name == "phi"   ? balls::real_ball(balls::scaled(r.add(balls::whole(1), r.sqrt(balls::whole(5))), -1))
                                 : no();
    }
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        return std::ranges::fold_left(sum->get().terms, ComplexBall{}, [&](const ComplexBall& v, const Expr& t) { return a.add(v, constant_ball(t, a)); });
    }
    if (const auto factors = get_ref<MulNode>(e.node().value)) {
        return std::ranges::fold_left(factors->get().factors, balls::complex_ball(1), [&](const ComplexBall& v, const Expr& t) { return a.multiply(v, constant_ball(t, a)); });
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        const ComplexBall base = constant_ball(power->get().base, a);
        const auto n = whole_number(power->get().exponent);
        return n && std::abs(*n) <= 1'000'000 ? a.power(base, *n) : a.pow(base, constant_ball(power->get().exponent, a));
    }
    const auto function = get_ref<FunctionNode>(e.node().value);
    if (!function || function->get().args.empty() || function->get().args.size() > 2) {
        return no();
    }
    const std::string& name = function->get().name;
    const auto& args = function->get().args;
    const ComplexBall x = constant_ball(args.back(), a);
    if (args.size() == 2) {
        const auto m = whole_number(args.front());
        return name == "polygamma" && m ? balls::polygamma(a, *m, x) : no();
    }
    const ComplexBall up = a.exp(x);
    const ComplexBall down = a.exp(-x);
    const ComplexBall turn = a.divide(x, a.real().pi());
    const auto half = [&](const ComplexBall& v) { return a.divide(v, balls::whole(2)); };
    return name == "exp"                                 ? up
           : name == "ln" || name == "log"               ? a.log(x)
           : name == "sqrt"                              ? a.sqrt(x)
           : name == "sin"                               ? a.sin_pi(turn)
           : name == "cos"                               ? a.cos_pi(turn)
           : name == "sinh"                              ? half(a.subtract(up, down))
           : name == "cosh"                              ? half(a.add(up, down))
           : name == "gamma"                             ? balls::gamma(a, x)
           : name == "reciprocal_gamma"                  ? balls::reciprocal_gamma(a, x)
           : name == "digamma"                           ? balls::polygamma(a, 0, x)
           : name == "zeta"                              ? balls::zeta(a, x)
                                                         : no();
}

}  // namespace nimblecas
