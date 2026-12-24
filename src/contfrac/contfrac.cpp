// Continued fractions -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.contfrac;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;

namespace nimblecas {
namespace {

// Exact integer square root: the largest x >= 0 with x*x <= n (n >= 0). Uses a double
// seed then corrects, guarding every square against int64 overflow so it is exact even
// for n near INT64_MAX.
[[nodiscard]] auto isqrt(std::int64_t n) -> std::int64_t {
    if (n < 2) {
        return n;  // isqrt(0)=0, isqrt(1)=1
    }
    // x*x <= n, computed without overflow (overflow => x*x > n).
    const auto sq_le = [](std::int64_t x, std::int64_t bound) -> bool {
        std::int64_t xx = 0;
        return !__builtin_mul_overflow(x, x, &xx) && xx <= bound;
    };
    auto x = static_cast<std::int64_t>(std::sqrt(static_cast<double>(n)));
    while (x > 0 && !sq_le(x, n)) {
        --x;
    }
    while (sq_le(x + 1, n)) {
        ++x;
    }
    return x;
}

__extension__ typedef __int128 Wide;

[[nodiscard]] auto fits(Wide v) -> bool {
    return v >= std::numeric_limits<std::int64_t>::min() &&
           v <= std::numeric_limits<std::int64_t>::max();
}

[[nodiscard]] auto big_rational(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(v)).and_then([&](const auto& p) -> Result<Rational> { return p.coefficient(0); });
}

}  // namespace

// --- simple continued fractions ---------------------------------------------

auto from_rational(const Rational& r) -> Result<std::vector<std::int64_t>> {
    // Euclidean algorithm on p/q with q > 0 (Rational keeps denominator positive).
    // a = floor(p/q); remainder in [0, q); (p, q) <- (q, remainder). Only division and
    // remainder are used, so no multiplication can overflow.
    std::int64_t p = r.numerator();
    std::int64_t q = r.denominator();  // > 0 for any Rational
    std::vector<std::int64_t> out;
    while (q != 0) {
        std::int64_t a = p / q;
        std::int64_t rem = p % q;   // sign of p (C++ truncates toward zero)
        if (rem < 0) {              // fold to the floor so 0 <= rem < q
            --a;
            rem += q;
        }
        out.push_back(a);
        p = q;
        q = rem;
    }
    return out;  // non-empty: q started > 0, so at least one quotient is emitted
}

auto convergents(std::span<const std::int64_t> coeffs) -> Result<std::vector<Rational>> {
    using Out = std::vector<Rational>;
    if (coeffs.empty()) {
        return make_error<Out>(MathError::domain_error);
    }
    // p_{-2}=0, p_{-1}=1 ; q_{-2}=1, q_{-1}=0. |a p| < 2^126, so the step is exact.
    std::int64_t p2 = 0;
    std::int64_t p1 = 1;
    std::int64_t q2 = 1;
    std::int64_t q1 = 0;
    Out out;
    out.reserve(coeffs.size());
    return try_for_each(coeffs, [&](const std::int64_t a) -> Result<void> {
        const Wide p = static_cast<Wide>(a) * p1 + p2;
        const Wide q = static_cast<Wide>(a) * q1 + q2;
        if (!fits(p) || !fits(q)) {
            return make_error<void>(MathError::overflow);
        }
        p2 = std::exchange(p1, static_cast<std::int64_t>(p));
        q2 = std::exchange(q1, static_cast<std::int64_t>(q));
        // make refuses -2^63 / 1, which is an integer like any other.
        // q_k == 0 only for a non-canonical list
        return (q1 == 1 ? Result<Rational>{Rational::from_int(p1)}
                             : Rational::make(p1, q1)).transform([&](const auto& value) { out.push_back(value); });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto reconstruct(std::span<const std::int64_t> coeffs) -> Result<Rational> {
    if (coeffs.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // value = n / d with gcd(n, d) = 1, which a_k + d/n keeps: no reduction is ever needed.
    Wide n = coeffs.back();
    Wide d = 1;
    for (const std::int64_t a : coeffs.first(coeffs.size() - 1) | std::views::reverse) {
        if (n == 0) {
            return make_error<Rational>(MathError::division_by_zero);
        }
        const Wide next = static_cast<Wide>(a) * n + d;
        d = std::exchange(n, next);
        // The sign moves to the numerator only at the end, so -2^63 may sit in either.
        if (!fits(n) || !fits(d)) {
            return make_error<Rational>(MathError::overflow);
        }
    }
    if (d < 0) {
        n = -n;
        d = -d;
    }
    if (!fits(n) || !fits(d)) {
        return make_error<Rational>(MathError::overflow);
    }
    if (d == 1) {
        return Rational::from_int(static_cast<std::int64_t>(n));  // make refuses -2^63 / 1
    }
    return Rational::make(static_cast<std::int64_t>(n), static_cast<std::int64_t>(d));
}

// --- quadratic irrationals --------------------------------------------------

auto quadratic_irrational_cf(std::int64_t D) -> Result<PeriodicCF> {
    if (D <= 0) {
        return make_error<PeriodicCF>(MathError::domain_error);
    }
    const std::int64_t a0 = isqrt(D);
    if (a0 * a0 == D) {  // perfect square: sqrt(D) is an integer, not a quadratic irrational
        return make_error<PeriodicCF>(MathError::domain_error);
    }

    // (m, d, a) recurrence with (m0, d0, a0) = (0, 1, floor(sqrt D)). The period closes
    // when a first returns to 2*a0. All intermediate values are bounded integers; every
    // product is overflow-checked so a pathological D surfaces as MathError::overflow.
    // a0 < 2^32, and m <= a0, d <= 2 a0 and m^2 < D throughout: nothing can overflow.
    const std::int64_t two_a0 = 2 * a0;
    std::int64_t m = 0;
    std::int64_t d = 1;
    std::int64_t a = a0;
    std::vector<std::int64_t> period;
    do {
        if (period.size() == kMaxPeriodLength) {
            return make_error<PeriodicCF>(MathError::not_implemented);
        }
        m = d * a - m;
        d = (D - m * m) / d;  // exact: d divides D - m^2, and d > 0 throughout
        a = (a0 + m) / d;     // a0 + m >= 0, so truncation equals floor
        period.push_back(a);
    } while (a != two_a0);

    return PeriodicCF{.prefix = {a0}, .period = std::move(period)};
}

// --- Viskovatov -------------------------------------------------------------

auto viskovatov(std::span<const Rational> series_coeffs) -> Result<SeriesCF> {
    if (series_coeffs.empty()) {
        return make_error<SeriesCF>(MathError::domain_error);
    }
    if (series_coeffs.size() > kMaxViskovatovTerms) {
        return make_error<SeriesCF>(MathError::not_implemented);
    }
    SeriesCF out;
    out.b0 = series_coeffs.front();

    // N(x) = f(x) - c_0 (order >= 1), D(x) = 1. N holds only its reliably known coefficients:
    // it loses one per stage, so nothing tainted by the unknown next input term is read.
    std::vector<BigRational> n;
    for (const Rational& c : series_coeffs) {
        n.push_back(big_rational(c));
    }
    n.front() = BigRational{};
    std::vector<BigRational> d{BigRational::from_int(1)};

    return try_repeat([&] { return !std::ranges::all_of(n, &BigRational::is_zero) && n.size() >= 2; }, [&]() -> Result<void> {
        // shift(N): divide out one factor of x, which N(0) == 0 allows.
        std::vector<BigRational> shifted(std::next(n.begin()), n.end());
        if (shifted.front().is_zero()) {
            // The pivot is zero but the numerator is not: this C-fraction does not exist.
            return make_error<void>(MathError::not_implemented);
        }
        return shifted.front().divide(d.front()).and_then([&](const auto& a) -> Result<void> {
            return narrow(a).and_then([&](const auto& partial) -> Result<void> {
                out.a.push_back(partial);
                // (N, D) <- (a D - shift(N), shift(N)).
                std::vector<BigRational> next(shifted.size());
                std::ranges::transform(shifted, next.begin(), [](const BigRational& v) { return v.negate(); });
                auto to = next.begin();
                for (const BigRational& v : d | std::views::take(next.size())) {
                    *to = to->add(a.multiply(v));
                    ++to;
                }
                n = std::move(next);
                d = std::move(shifted);
                return {};
            });
        });
    }).and_then([&]() -> Result<SeriesCF> { return std::move(out); });
}

}  // namespace nimblecas
