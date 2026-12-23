// Implementation of nimblecas.askey_scheme.
// @author Olumuyiwa Oluwasanmi

module nimblecas.askey_scheme;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

using Q = BigRational;
using Poly = BigRationalPoly;

auto num(std::int64_t v) -> Q { return Q::from_int(v); }
auto operator+(const Q& a, const Q& b) -> Q { return a.add(b); }
auto operator-(const Q& a, const Q& b) -> Q { return a.subtract(b); }
auto operator*(const Q& a, const Q& b) -> Q { return a.multiply(b); }
auto linear(const Q& constant, const Q& slope) -> Poly { return Poly::from_coeffs({constant, slope}); }
auto half() -> Q { return Q::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(Q{}); }

auto refusal(std::int64_t n) -> std::optional<MathError> {
    return n < 0 ? std::optional{MathError::domain_error} : n > kMaxAskeyOrder ? std::optional{MathError::not_implemented} : std::nullopt;
}

// (a + from) (a + from + 1) .. (a + to - 1)
auto rising(const Q& a, std::int64_t from, std::int64_t to) -> Q {
    Q out = num(1);
    for (std::int64_t k = from; k < to; ++k) {
        out = out * (a + num(k));
    }
    return out;
}

// sum over k <= n of t_k prod_(j < k) factor(j), t_0 = first and t_(k+1) / t_k = top(k) / bottom(k).
template <class Top, class Bottom, class Factor>
auto newton_sum(std::int64_t n, const Q& first, Top top, Bottom bottom, Factor factor) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    Poly sum;
    Poly product = Poly::constant(num(1));
    Q term = first;
    for (std::int64_t k = 0;; ++k) {
        sum = sum.add(product.scale(term));
        if (k == n) {
            return sum;
        }
        const auto ratio = top(k).divide(bottom(k));
        if (!ratio) {
            return make_error<Poly>(MathError::domain_error);
        }
        term = term * *ratio;
        product = product.multiply(factor(k));
    }
}

// lead_k f_(k+1) = (constant_k + slope_k x) f_k - back_k f_(k-1), f_0 = 1.
struct Step {
    Q lead;
    Q constant;
    Q slope;
    Q back;
};
template <class F>
auto recurrence(std::int64_t n, F step) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    Poly before;
    Poly current = Poly::constant(num(1));
    for (std::int64_t k = 0; k < n; ++k) {
        const Step s = step(k);
        const auto inverse = s.lead.reciprocal();
        if (!inverse) {
            return make_error<Poly>(MathError::domain_error);
        }
        before = std::exchange(current, linear(s.constant, s.slope).multiply(current).subtract(before.scale(s.back)).scale(*inverse));
    }
    return current;
}

// f(constant + slope x)
auto substituted(const Poly& f, const Q& constant, const Q& slope) -> Poly {
    Poly out;
    for (const Q& c : f.coefficients() | std::views::reverse) {
        out = out.multiply(linear(constant, slope)).add(Poly::constant(c));
    }
    return out;
}
auto shifted(const Result<Poly>& f) -> Result<Poly> {
    return f.transform([](const Poly& p) { return substituted(p, num(-1), num(2)); });
}

auto operator+(const RationalComplex& a, const RationalComplex& b) -> RationalComplex { return {a.re + b.re, a.im + b.im}; }
auto operator*(const RationalComplex& a, const RationalComplex& b) -> RationalComplex { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
struct ComplexPoly {
    Poly re;
    Poly im;
};
auto multiplied(const ComplexPoly& p, const RationalComplex& c) -> ComplexPoly {
    return {p.re.scale(c.re).subtract(p.im.scale(c.im)), p.re.scale(c.im).add(p.im.scale(c.re))};
}
auto rising(const RationalComplex& a, std::int64_t from, std::int64_t to) -> RationalComplex {
    RationalComplex out{num(1), num(0)};
    for (std::int64_t k = from; k < to; ++k) {
        out = out * (a + RationalComplex{num(k), num(0)});
    }
    return out;
}

// The sum over k of (-n)_k (n + s)_k / k! prod_(j < k) factor(j) prod over the lower parameters of (p + k)_(n - k): a
// hypergeometric sum times the factorials below, which has no denominators.
template <class Factor>
auto symmetric_sum(std::int64_t n, const std::optional<Q>& s, std::span<const Q> lower, Factor factor) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    Poly sum;
    Poly product = Poly::constant(num(1));
    Q term = num(1);
    for (std::int64_t k = 0; k <= n; ++k) {
        const Q weight = std::ranges::fold_left(lower, term, [&](const Q& t, const Q& p) { return t * rising(p, k, n); });
        sum = sum.add(product.scale(weight));
        term = term * num(k - n) * (s ? num(n + k) + *s : num(1)) * num(k + 1).reciprocal().value_or(Q{});
        product = product.multiply(factor(k));
    }
    return sum;
}
// (a + k)^2 + y
auto square_factor(const Q& a) {
    return [a](std::int64_t k) {
        const Q v = a + num(k);
        return linear(v * v, num(1));
    };
}

auto within(std::int64_t n, std::int64_t N) -> std::optional<MathError> {
    return n < 0 || n > N ? std::optional{MathError::domain_error} : std::nullopt;
}

}  // namespace

auto exact_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta) -> Result<BigRationalPoly> {
    // 18.5.7 with (alpha + k + 1)_(n - k) for the quotient of factorials.
    const std::array lower{alpha + num(1)};
    return symmetric_sum(n, alpha + beta + num(1), lower, [](std::int64_t) { return linear(half(), num(0) - half()); }).transform([&](const Poly& p) {
        return p.scale(rising(num(1), 0, n).reciprocal().value_or(Q{}));
    });
}
auto exact_ultraspherical(std::int64_t n, const BigRational& lambda) -> Result<BigRationalPoly> {
    return recurrence(n, [&](std::int64_t k) { return Step{num(k + 1), num(0), num(2) * (num(k) + lambda), num(k - 1) + num(2) * lambda}; });
}
auto exact_laguerre(std::int64_t n, const BigRational& alpha) -> Result<BigRationalPoly> { return associated_laguerre(n, alpha, num(0)); }
auto shifted_chebyshev_t(std::int64_t n) -> Result<BigRationalPoly> {
    return shifted(recurrence(n, [](std::int64_t k) { return Step{num(1), num(0), num(k == 0 ? 1 : 2), num(1)}; }));
}
auto shifted_chebyshev_u(std::int64_t n) -> Result<BigRationalPoly> { return shifted(exact_ultraspherical(n, num(1))); }
auto shifted_legendre(std::int64_t n) -> Result<BigRationalPoly> { return shifted(exact_ultraspherical(n, half())); }

auto hahn_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, std::int64_t N) -> Result<BigRationalPoly> {
    if (const auto e = within(n, N)) {
        return make_error<Poly>(*e);
    }
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(k - n) * (num(n + k + 1) + alpha + beta); },
        [&](std::int64_t k) { return (alpha + num(k + 1)) * num(k - N) * num(k + 1); }, [](std::int64_t k) { return linear(num(k), num(-1)); });
}
auto krawtchouk_polynomial(std::int64_t n, const BigRational& p, std::int64_t N) -> Result<BigRationalPoly> {
    if (const auto e = within(n, N)) {
        return make_error<Poly>(*e);
    }
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(k - n); }, [&](std::int64_t k) { return num(k - N) * num(k + 1) * p; }, [](std::int64_t k) { return linear(num(k), num(-1)); });
}
auto meixner_polynomial(std::int64_t n, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly> {
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(k - n) * (c - num(1)); }, [&](std::int64_t k) { return (beta + num(k)) * num(k + 1) * c; },
        [](std::int64_t k) { return linear(num(k), num(-1)); });
}
auto charlier_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly> {
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(n - k); }, [&](std::int64_t k) { return num(k + 1) * a; }, [](std::int64_t k) { return linear(num(k), num(-1)); });
}
auto continuous_hahn_polynomial(std::int64_t n, const RationalComplex& a, const RationalComplex& b) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    const RationalComplex first{num(2) * a.re, num(0)};
    const RationalComplex second{a.re + b.re, a.im - b.im};
    const Q s = num(2) * (a.re + b.re) - num(1);
    ComplexPoly sum;
    ComplexPoly product{Poly::constant(num(1)), {}};
    Q term = num(1);
    for (std::int64_t k = 0; k <= n; ++k) {
        const RationalComplex weight = RationalComplex{term, num(0)} * rising(first, k, n) * rising(second, k, n);
        const ComplexPoly part = multiplied(product, weight);
        sum = {sum.re.add(part.re), sum.im.add(part.im)};
        term = term * num(k - n) * (num(n + k) + s) * num(k + 1).reciprocal().value_or(Q{});
        // a + k + i x
        const ComplexPoly turned{product.im.negate(), product.re};
        const Poly x = linear(num(0), num(1));
        const ComplexPoly constant = multiplied(product, {a.re + num(k), a.im});
        product = {constant.re.add(turned.re.multiply(x)), constant.im.add(turned.im.multiply(x))};
    }
    // i^n / n!: the other part is 0.
    const Q scale = rising(num(1), 0, n).reciprocal().value_or(Q{});
    const Poly& real = n % 2 == 0 ? sum.re : sum.im;
    return real.scale(n % 4 == 0 || n % 4 == 3 ? scale : num(0) - scale);
}
auto meixner_pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& t) -> Result<BigRationalPoly> {
    // cos = (1 - t^2) / (1 + t^2) and sin = 2 t / (1 + t^2).
    const Q over = (num(1) + t * t).reciprocal().value_or(Q{});
    const Q cosine = (num(1) - t * t) * over;
    const Q sine = num(2) * t * over;
    return recurrence(n, [&](std::int64_t k) { return Step{num(k + 1), num(2) * (num(k) + lambda) * cosine, num(2) * sine, num(k - 1) + num(2) * lambda}; });
}

auto wilson_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c, const BigRational& d) -> Result<BigRationalPoly> {
    const std::array lower{a + b, a + c, a + d};
    return symmetric_sum(n, a + b + c + d - num(1), lower, square_factor(a));
}
auto continuous_dual_hahn_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly> {
    const std::array lower{a + b, a + c};
    return symmetric_sum(n, std::nullopt, lower, square_factor(a));
}
auto racah_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma, const BigRational& delta) -> Result<BigRationalPoly> {
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(k - n) * (num(n + k + 1) + alpha + beta); },
        [&](std::int64_t k) { return (alpha + num(k + 1)) * (beta + delta + num(k + 1)) * (gamma + num(k + 1)) * num(k + 1); },
        [&](std::int64_t k) { return linear(num(k) * (num(k + 1) + gamma + delta), num(-1)); });
}
auto dual_hahn_polynomial(std::int64_t n, const BigRational& gamma, const BigRational& delta, std::int64_t N) -> Result<BigRationalPoly> {
    if (const auto e = within(n, N)) {
        return make_error<Poly>(*e);
    }
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(k - n); }, [&](std::int64_t k) { return (gamma + num(k + 1)) * num(k - N) * num(k + 1); },
        [&](std::int64_t k) { return linear(num(k) * (num(k + 1) + gamma + delta), num(-1)); });
}

auto bessel_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly> {
    return newton_sum(
        n, num(1), [&](std::int64_t k) { return num(n - k) * (num(n + k - 1) + a); }, [](std::int64_t k) { return num(2 * (k + 1)); }, [](std::int64_t) { return linear(num(0), num(1)); });
}
auto pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly> {
    return recurrence(n, [&](std::int64_t k) {
        const Q m = num(k) + c;
        return Step{m + num(1), num(2) * b, num(2) * (m + lambda + a), m + num(2) * lambda - num(1)};
    });
}
auto associated_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly> {
    // 18.9.2 with a common denominator.
    return recurrence(n, [&](std::int64_t k) {
        const Q m = num(k) + c;
        const Q s = alpha + beta;
        const Q twice = num(2) * m + s;
        // At m = 0 both sides have the factor alpha + beta.
        if (m.is_zero()) {
            return Step{num(2), alpha - beta, s + num(2), num(0)};
        }
        return Step{num(2) * (m + num(1)) * (m + s + num(1)) * twice, (twice + num(1)) * (alpha * alpha - beta * beta), twice * (twice + num(1)) * (twice + num(2)), num(2) * (m + alpha) * (m + beta) * (twice + num(2))};
    });
}
auto associated_laguerre(std::int64_t n, const BigRational& alpha, const BigRational& c) -> Result<BigRationalPoly> {
    return recurrence(n, [&](std::int64_t k) {
        const Q m = num(k) + c;
        return Step{m + num(1), num(2) * m + alpha + num(1), num(-1), m + alpha};
    });
}
auto associated_hermite(std::int64_t n, const BigRational& c) -> Result<BigRationalPoly> {
    return recurrence(n, [&](std::int64_t k) { return Step{num(1), num(0), num(2), num(2) * (num(k) + c)}; });
}

auto disk_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha) -> Result<std::vector<BigRational>> {
    if (const auto e = refusal(std::min(m, n))) {
        return make_error<std::vector<Q>>(*e);
    }
    if (std::max(m, n) > kMaxAskeyOrder) {
        return make_error<std::vector<Q>>(MathError::not_implemented);
    }
    const std::int64_t least = std::min(m, n);
    // P_least^(alpha, |m - n|)(2 r^2 - 1) over its value at 1.
    return exact_jacobi(least, alpha, num(std::max(m, n) - least)).and_then([&](const Poly& p) -> Result<std::vector<Q>> {
        const Poly in_square = substituted(p, num(-1), num(2));
        const auto one = in_square.evaluate(num(1)).and_then([](const Q& v) { return v.reciprocal(); });
        if (!one) {
            return make_error<std::vector<Q>>(MathError::domain_error);
        }
        return std::views::iota(std::int64_t{0}, least + 1) | std::views::transform([&](std::int64_t j) { return in_square.coefficient(static_cast<std::size_t>(least - j)) * *one; }) | std::ranges::to<std::vector>();
    });
}
auto triangle_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma) -> Result<std::vector<BigRationalPoly>> {
    if (n < 0 || n > m) {
        return make_error<std::vector<Poly>>(MathError::domain_error);
    }
    if (m > kMaxAskeyOrder) {
        return make_error<std::vector<Poly>>(MathError::not_implemented);
    }
    return exact_jacobi(m - n, alpha, beta + gamma + num(2 * n + 1)).and_then([&](const Poly& outer) {
        const Poly first = substituted(outer, num(-1), num(2));
        return exact_jacobi(n, beta, gamma).transform([&](const Poly& inner) {
            const Poly second = substituted(inner, num(-1), num(2));  // in y / x
            return std::views::iota(std::int64_t{0}, n + 1) | std::views::transform([&](std::int64_t k) { return first.multiply(Poly::monomial(second.coefficient(static_cast<std::size_t>(k)), static_cast<std::size_t>(n - k))); }) |
                   std::ranges::to<std::vector>();
        });
    });
}

}  // namespace nimblecas
