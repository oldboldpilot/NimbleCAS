// Implementation of nimblecas.q_polynomials.
// @author Olumuyiwa Oluwasanmi

module nimblecas.q_polynomials;

import std;
import nimblecas.core;
import nimblecas.railway;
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

auto refusal(std::int64_t n) -> std::optional<MathError> {
    return n < 0 ? std::optional{MathError::domain_error} : n > kMaxQOrder ? std::optional{MathError::not_implemented} : std::nullopt;
}

// q^0 .. q^n.
auto powers(const Q& q, std::int64_t n) -> std::vector<Q> {
    std::vector<Q> p{num(1)};
    for (std::int64_t k = 0; k < n; ++k) {
        p.push_back(p.back() * q);
    }
    return p;
}
auto factorial(const Q& a, const Q& q, std::int64_t n) -> Q {
    Q product = num(1);
    Q x = a;
    for (std::int64_t k = 0; k < n; ++k) {
        product = product * (num(1) - x);
        x = x * q;
    }
    return product;
}

// sum_k t_k prod_{j<k} factor_j(x), with t_0 = 1 and t_(k+1) / t_k = top_k / bottom_k, k = 0 .. n - 1: the
// numerators and denominators are values of functions of q^k. domain_error when a denominator is 0.
template <class Top, class Bottom, class Factor>
auto newton_sum(std::int64_t n, const Q& q, Top top, Bottom bottom, Factor factor) -> Result<Poly> {
    Poly sum;
    Poly product = Poly::constant(num(1));
    Q term = num(1);
    Q power = num(1);
    for (std::int64_t k = 0;; ++k) {
        sum = sum.add(product.scale(term));
        if (k == n) {
            return sum;
        }
        const Q above = top(power);
        if (above.is_zero()) {
            return sum;  // the sum ends here
        }
        const auto ratio = above.divide(bottom(power));
        if (!ratio) {
            return make_error<Poly>(MathError::domain_error);
        }
        term = term * *ratio;
        product = product.multiply(factor(power));
        power = power * q;
    }
}

// f_(k+1) = (alpha_k + beta_k x) f_k - gamma_k f_(k-1), f_0 = 1; the function gives the three numbers.
using Step = std::array<Q, 3>;
template <class F>
auto recurrence(std::int64_t n, F step) -> Result<Poly> {
    Poly before;
    Poly current = Poly::constant(num(1));
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, n)), [&](std::int64_t k) -> Result<void> {
        return step(k).transform([&](const auto& s) {
            const auto& [constant, slope, back] = s;
            before = std::exchange(current, linear(constant, slope).multiply(current).subtract(before.scale(back)));
        });
    }).and_then([&]() -> Result<Poly> { return std::move(current); });
}

// (q; q)_n = 0: the terms of a sum that ends by q^(-n) are then 0 / 0.
auto degenerate(std::int64_t n, const Q& q) -> bool { return (n >= 1 && q == num(1)) || (n >= 2 && q == num(-1)); }

// q^(-n).
auto inverse_power(const Q& q, std::int64_t n) -> Result<Q> { return q.pow(-n); }

}  // namespace

// --- Factorials and sums ----------------------------------------------------------------

auto exact_q_pochhammer(const Q& a, const Q& q, std::int64_t n) -> Result<Q> {
    if (n < -kMaxQOrder || n > kMaxQOrder) {
        return make_error<Q>(MathError::not_implemented);
    }
    if (n >= 0) {
        return factorial(a, q, n);
    }
    return q.pow(n).and_then([&](const Q& p) { return num(1).divide(factorial(a * p, q, -n)); }).transform_error([](MathError) { return MathError::domain_error; });
}

auto gaussian_polynomial(std::int64_t n, std::int64_t k) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    if (k < 0 || k > n) {
        return Poly{};
    }
    // [m + j, j] = [m + j - 1, j - 1] (1 - q^(m+j)) / (1 - q^j) with m = n - k, on the coefficients.
    const auto columns = std::min(k, n - k);
    const auto rows = n - columns;
    std::vector<Q> c{num(1)};
    for (std::int64_t j = 1; j <= columns; ++j) {
        const auto up = static_cast<std::size_t>(rows + j);
        const auto down = static_cast<std::size_t>(j);
        std::vector<Q> next = c;
        next.resize(c.size() + up);
        for (auto [to, from] : std::views::zip(next | std::views::drop(up), c)) {
            to = to - from;
        }
        // Division by 1 - q^j: d_i = c_i + d_(i-j).
        for (std::size_t i = down; i < next.size(); ++i) {
            const std::size_t before = i - down;
            next[i] = next[i] + next[before];
        }
        next.resize(c.size() + up - down);
        c = std::move(next);
    }
    return Poly::from_coeffs(std::move(c));
}

auto q_binomial(std::int64_t n, std::int64_t k, const Q& q) -> Result<Q> {
    return gaussian_polynomial(n, k).and_then([&](const Poly& p) { return p.evaluate(q); });
}

auto exact_basic_hypergeometric(std::int64_t n, std::span<const Q> a, std::span<const Q> b, const Q& q, const Q& z) -> Result<Q> {
    if (const auto e = refusal(n)) {
        return make_error<Q>(*e);
    }
    // The factor (-q^k)^(1 + s - (r + 1)).
    const auto weight = static_cast<std::int64_t>(b.size()) - static_cast<std::int64_t>(a.size());
    if (q.is_zero() || degenerate(n, q)) {
        return make_error<Q>(MathError::domain_error);
    }
    return inverse_power(q, n).and_then([&](const Q& first) -> Result<Q> {
        const auto product = [](std::span<const Q> v, const Q& p) {
            return std::ranges::fold_left(v, num(1), [&](const Q& s, const Q& x) { return s * (num(1) - x * p); });
        };
        return newton_sum(
                   n, q, [&](const Q& p) { return (num(1) - first * p) * product(a, p) * z * p.negate().pow(std::max<std::int64_t>(weight, 0)).value_or(Q{}); },
                   [&](const Q& p) { return (num(1) - p * q) * product(b, p) * p.negate().pow(std::max<std::int64_t>(-weight, 0)).value_or(Q{}); },
                   [](const Q&) { return Poly::constant(num(1)); })
            .transform([](const Poly& p) { return p.coefficient(0); });
    });
}

namespace {

// sum_j (-1)^j q^(j (j-1) / 2) [top, j] [s - j]^m.
auto alternating(std::int64_t m, std::int64_t s, std::int64_t top, const Q& q) -> Result<Q> {
    const auto power = powers(q, s);
    const Q unit = num(1) - q;
    Q sum;
    Q weight = num(1);
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, s + 1)), [&](std::int64_t j) -> Result<void> {
        const auto rest = static_cast<std::size_t>(s - j);
        return zip_results(q_binomial(top, j, q), (num(1) - power[rest]).divide(unit).and_then([&](const Q& v) { return v.pow(m); })).transform([&](const auto& term) {
            const auto& [binomial, bracket] = term;
            sum = sum + weight * binomial * bracket;
            weight = (weight * power[static_cast<std::size_t>(j)]).negate();
        });
    }).and_then([&]() -> Result<Q> { return std::move(sum); });
}
auto pairs(std::int64_t n) -> std::int64_t { return n * (n - 1) / 2; }

}  // namespace

auto q_stirling(std::int64_t m, std::int64_t s, const Q& q) -> Result<Q> {
    if (const auto e = refusal(m).or_else([&] { return refusal(s); })) {
        return make_error<Q>(*e);
    }
    if (q.is_zero() || q == num(1)) {
        return make_error<Q>(MathError::domain_error);
    }
    if (s > m) {
        return Q{};
    }
    return zip_results(alternating(m, s, s, q), (num(1) - q).pow(s), q.pow(pairs(s))).and_then([&](const auto& v) {
        const auto& [sum, unit, power] = v;
        return (sum * unit).divide(factorial(q, q, s) * power).transform_error([](MathError) { return MathError::domain_error; });
    });
}

auto q_euler_number(std::int64_t m, std::int64_t s, const Q& q) -> Result<Q> {
    if (const auto e = refusal(m).or_else([&] { return refusal(s); })) {
        return make_error<Q>(*e);
    }
    if (q.is_zero() || q == num(1) || m == kMaxQOrder) {
        return make_error<Q>(m == kMaxQOrder ? MathError::not_implemented : MathError::domain_error);
    }
    // The binomial (s - m, 2) of a negative number is (m - s)(m - s + 1) / 2.
    return zip_results(alternating(m, s, m + 1, q), q.pow(pairs(s - m) + pairs(s))).transform([](const auto& v) {
        return std::get<0>(v) * std::get<1>(v);
    });
}

auto q_bernoulli_polynomial(std::int64_t n, const Q& q) -> Result<BigRationalPoly> {
    if (const auto e = refusal(n)) {
        return make_error<BigRationalPoly>(*e);
    }
    const Q rest = num(1).subtract(q);
    std::vector<Q> coefficients;
    Q power = q;         // q^(r + 1)
    Q binomial = num(1);  // (-1)^r C(n, r)
    for (std::int64_t r = 0; r <= n; ++r) {
        const auto v = binomial.multiply(num(r + 1)).divide(num(1).subtract(power));
        const auto next = binomial.multiply(num(r - n)).divide(num(r + 1));
        if (q.is_zero() || !v || !next) {
            return make_error<BigRationalPoly>(MathError::domain_error);
        }
        coefficients.push_back(*v);
        binomial = *next;
        power = power.multiply(q);
    }
    return rest.pow(1 - n).transform([&](const Q& scale) { return BigRationalPoly::from_coeffs(std::move(coefficients)).scale(scale); });
}

auto q_derivative(const Poly& f, const Q& q) -> Result<Poly> {
    // [n] = 1 + q + .. + q^(n-1).
    std::vector<Q> c;
    Q bracket;
    for (const Q& v : f.coefficients() | std::views::drop(1)) {
        bracket = bracket * q + num(1);
        c.push_back(v * bracket);
    }
    return Poly::from_coeffs(std::move(c));
}

auto q_antiderivative(const Poly& f, const Q& q) -> Result<Poly> {
    std::vector<Q> c{Q{}};
    Q bracket;
    for (const Q& v : f.coefficients()) {
        bracket = bracket * q + num(1);
        if (v.is_zero()) {
            c.emplace_back();
            continue;
        }
        const auto r = v.divide(bracket);
        if (!r) {
            return make_error<Poly>(MathError::domain_error);
        }
        c.push_back(*r);
    }
    return Poly::from_coeffs(std::move(c));
}

// --- The q-Hahn class ----------------------------------------------------------------------

namespace {

// The order and q != 0, and then f(q^(-n)).
template <class F>
auto with_inverse(std::int64_t n, const Q& q, F f) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    return q.is_zero() ? make_error<Poly>(MathError::domain_error) : inverse_power(q, n).and_then(f);
}
template <class F>
auto with_series(std::int64_t n, const Q& q, F f) -> Result<Poly> {
    return degenerate(n, q) ? make_error<Poly>(MathError::domain_error) : with_inverse(n, q, f);
}

}  // namespace

auto q_hahn(std::int64_t n, const Q& alpha, const Q& beta, std::int64_t N, const Q& q) -> Result<Poly> {
    if (N < n) {
        return make_error<Poly>(MathError::domain_error);
    }
    // q^(-N) = c q.
    return with_series(n, q, [&](const Q&) {
        return N > kMaxQOrder ? make_error<Poly>(MathError::not_implemented)
                              : q.pow(-N - 1).and_then([&](const Q& c) { return big_q_jacobi(n, alpha, beta, c, q); });
    });
}

auto big_q_jacobi(std::int64_t n, const Q& a, const Q& b, const Q& c, const Q& q) -> Result<Poly> {
    return with_series(n, q, [&](const Q& first) {
        return q.pow(n + 1).and_then([&](const Q& last) {
            const Q second = a * b * last;
            return newton_sum(
                n, q, [&](const Q& p) { return (num(1) - first * p) * (num(1) - second * p) * q; },
                [&](const Q& p) { return (num(1) - a * q * p) * (num(1) - c * q * p) * (num(1) - q * p); }, [](const Q& p) { return linear(num(1), p.negate()); });
        });
    });
}

auto little_q_jacobi(std::int64_t n, const Q& a, const Q& b, const Q& q) -> Result<Poly> {
    return with_series(n, q, [&](const Q& first) {
        return q.pow(n + 1).and_then([&](const Q& last) {
            const Q second = a * b * last;
            return newton_sum(
                n, q, [&](const Q& p) { return (num(1) - first * p) * (num(1) - second * p) * q; },
                [&](const Q& p) { return (num(1) - a * q * p) * (num(1) - q * p); }, [](const Q&) { return linear(Q{}, num(1)); });
        });
    });
}

auto q_laguerre(std::int64_t n, const Q& a, const Q& q) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    // (aq; q)_n / (q; q)_n times the series is sum_k [n, k] q^(k^2) a^k (-x)^k (a q^(k+1); q)_(n-k) / (q; q)_n,
    // which has no denominator but (q; q)_n.
    const auto power = powers(q, n + 1);
    std::vector<Q> tails{num(1)};  // (a q^(k+1); q)_(n-k) for k = n, n - 1, .. 0
    for (std::int64_t k = n; k > 0; --k) {
        tails.push_back(tails.back() * (num(1) - a * power[static_cast<std::size_t>(k)]));
    }
    std::ranges::reverse(tails);
    std::vector<Q> c;
    Q weight = num(1);  // (-a)^k q^(k^2)
    for (std::int64_t k = 0; k <= n; ++k) {
        const auto index = static_cast<std::size_t>(k);
        const auto v = q_binomial(n, k, q).and_then([&](const Q& binomial) { return (binomial * weight * tails[index]).divide(factorial(q, q, n)); });
        if (!v) {
            return make_error<Poly>(MathError::domain_error);
        }
        c.push_back(*v);
        weight = (weight * a * power[index] * power[index] * q).negate();
    }
    return Poly::from_coeffs(std::move(c));
}

auto stieltjes_wigert(std::int64_t n, const Q& q) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    const auto power = powers(q, n);
    std::vector<Q> c;
    Q weight = num(1);  // (-1)^k q^(k^2)
    for (std::int64_t k = 0; k <= n; ++k) {
        const auto v = weight.divide(factorial(q, q, k) * factorial(q, q, n - k));
        if (!v) {
            return make_error<Poly>(MathError::domain_error);
        }
        c.push_back(*v);
        const Q& p = power[static_cast<std::size_t>(k)];
        weight = (weight * p * p * q).negate();
    }
    return Poly::from_coeffs(std::move(c));
}

auto discrete_q_hermite_1(std::int64_t n, const Q& q) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    // x h_k = h_(k+1) + q^(k-1) (1 - q^k) h_(k-1).
    const auto power = powers(q, n);
    return recurrence(n, [&](std::int64_t k) -> Result<Step> {
        const auto before = static_cast<std::size_t>(std::max<std::int64_t>(k - 1, 0));
        return Step{Q{}, num(1), power[before] * (num(1) - power[static_cast<std::size_t>(k)])};
    });
}

auto discrete_q_hermite_2(std::int64_t n, const Q& q) -> Result<Poly> {
    return with_inverse(n, q, [&](const Q&) {
        // x h_k = h_(k+1) + q^(1 - 2k) (1 - q^k) h_(k-1).
        return recurrence(n, [&](std::int64_t k) {
            return zip_results(q.pow(1 - 2 * k), q.pow(k)).transform([](const auto& v) {
                return Step{Q{}, num(1), std::get<0>(v) * (num(1) - std::get<1>(v))};
            });
        });
    });
}

// --- The Askey-Wilson class -------------------------------------------------------------------

auto askey_wilson(std::int64_t n, const Q& a, const Q& b, const Q& c, const Q& d, const Q& q) -> Result<Poly> {
    if (a.is_zero()) {
        // The parameters may change places; without any, H_n.
        return !b.is_zero() ? askey_wilson(n, b, a, c, d, q)
               : !c.is_zero() ? askey_wilson(n, c, a, b, d, q)
               : !d.is_zero() ? askey_wilson(n, d, a, b, c, q)
                              : continuous_q_hermite(n, q);
    }
    if (n == 0) {
        return Poly::constant(num(1));
    }
    return with_series(n, q, [&](const Q& first) {
        return zip_results(q.pow(n - 1), a.pow(-n)).and_then([&](const auto& v) -> Result<Poly> {
            const auto& [last, scale] = v;
            const Q second = a * b * c * d * last;
            // (ab q^l, ac q^l, ad q^l; q)_(n-l) for l = n .. 0.
            const auto power = powers(q, n);
            std::vector<Q> tails{num(1)};
            for (std::int64_t l = n - 1; l >= 0; --l) {
                const Q x = a * power[static_cast<std::size_t>(l)];
                tails.push_back(tails.back() * (num(1) - x * b) * (num(1) - x * c) * (num(1) - x * d));
            }
            std::ranges::reverse(tails);
            Poly sum;
            Poly product = Poly::constant(num(1));
            Q term = num(1);
            for (const auto& [tail, p] : std::views::zip(tails, power)) {
                sum = sum.add(product.scale(term * tail));
                product = product.multiply(linear(num(1) + a * a * p * p, num(-2) * a * p));
                term = (term * (num(1) - first * p) * (num(1) - second * p) * q).divide(num(1) - q * p).value_or(Q{});  // not 0 before the end
            }
            return sum.scale(scale);
        });
    });
}

auto al_salam_chihara(std::int64_t n, const Q& a, const Q& b, const Q& q) -> Result<Poly> { return askey_wilson(n, a, b, Q{}, Q{}, q); }

auto continuous_q_ultraspherical(std::int64_t n, const Q& beta, const Q& q) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    // 2x (1 - beta q^k) C_k = (1 - q^(k+1)) C_(k+1) + (1 - beta^2 q^(k-1)) C_(k-1).
    const auto power = powers(q, n + 1);
    return recurrence(n, [&](std::int64_t k) -> Result<Step> {
        const auto i = static_cast<std::size_t>(k);
        const Q bottom = num(1) - power[i] * q;
        const auto before = static_cast<std::size_t>(std::max<std::int64_t>(k - 1, 0));
        const Q back = num(1) - beta * beta * power[before];  // multiplies f_(-1) = 0 for k = 0
        return zip_results((num(2) * (num(1) - beta * power[i])).divide(bottom), back.divide(bottom))
            .transform([](const auto& v) { return Step{Q{}, std::get<0>(v), std::get<1>(v)}; })
            .transform_error([](MathError) { return MathError::domain_error; });
    });
}

auto continuous_q_hermite(std::int64_t n, const Q& q) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    const auto power = powers(q, n);
    return recurrence(n, [&](std::int64_t k) -> Result<Step> { return Step{Q{}, num(2), num(1) - power[static_cast<std::size_t>(k)]}; });
}

auto continuous_q_inverse_hermite(std::int64_t n, const Q& q) -> Result<Poly> {
    return with_inverse(n, q, [&](const Q&) {
        return recurrence(n, [&](std::int64_t k) { return q.pow(-k).transform([](const Q& p) { return Step{Q{}, num(2), p - num(1)}; }); });
    });
}

auto continuous_q_jacobi(std::int64_t n, const Q& a, const Q& b, const Q& r) -> Result<Poly> {
    if (const auto e = refusal(n)) {
        return make_error<Poly>(*e);
    }
    // The Askey-Wilson polynomial with the parameters a, ar, -b, -br: there q^(alpha + 1) = a^2 r, and the
    // other two lower parameters are -ab and -abr. Its factor (ab, ac, ad; q)_n a^(-n) is divided out.
    const Q q = r * r;
    const Q first = a * a * r;
    const Q second = (a * b).negate();
    const Q product = factorial(second, q, n) * factorial(second * r, q, n) * factorial(q, q, n);
    return zip_results(askey_wilson(n, a, a * r, b.negate(), (b * r).negate(), q), a.pow(n))
        .and_then([&](const auto& v) {
            const auto& [p, scale] = v;
            return scale.divide(product).transform([&](const Q& f) { return p.scale(f); });
        })
        .and_then([&](const Poly& p) { return a.is_zero() || first.is_zero() ? make_error<Poly>(MathError::domain_error) : Result<Poly>{p}; })
        .transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
}

auto q_racah(std::int64_t n, const Q& alpha, const Q& beta, const Q& gamma, const Q& delta, const Q& q) -> Result<Poly> {
    return with_series(n, q, [&](const Q& first) {
        return q.pow(n + 1).and_then([&](const Q& last) {
            const Q second = alpha * beta * last;
            const Q both = gamma * delta * q;
            return newton_sum(
                n, q, [&](const Q& p) { return (num(1) - first * p) * (num(1) - second * p) * q; },
                [&](const Q& p) { return (num(1) - alpha * q * p) * (num(1) - beta * delta * q * p) * (num(1) - gamma * q * p) * (num(1) - q * p); },
                [&](const Q& p) { return linear(num(1) + both * p * p, p.negate()); });
        });
    });
}

}  // namespace nimblecas
