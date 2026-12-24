// Products as power series in q: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.q_products;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas {
namespace {

constexpr std::size_t kMaxTerms = 10'000;
constexpr std::size_t kMaxLaurentTerms = 500;

auto whole(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto whole(std::size_t v) -> BigInt { return BigInt::from_u64(v); }

auto checked_terms(std::size_t terms, std::size_t limit) -> Result<std::size_t> {
    if (terms == 0) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return terms > limit ? make_error<std::size_t>(MathError::not_implemented) : Result<std::size_t>{terms};
}
auto one_series(std::size_t terms) -> QSeries {
    QSeries out(terms);
    out.front() = whole(std::int64_t{1});
    return out;
}
// The part of x from the given place on.
auto from_place(QSeries& x, std::size_t at) -> std::span<BigInt> { return at < x.size() ? std::span{x}.subspan(at) : std::span<BigInt>{}; }

// The sum of x_i y_(n - i) for i = 1 .. n, where y holds y_0 .. y_(n - 1) and x starts at x_0.
auto backward_sum(std::span<const BigInt> x, std::span<const BigInt> y) -> BigInt {
    BigInt sum;
    for (const auto& [a, b] : std::views::zip(x.subspan(1, y.size()), y | std::views::reverse)) {
        if (!a.is_zero() && !b.is_zero()) {
            sum = sum + a * b;
        }
    }
    return sum;
}

// The product of (1 - q^n)^a_n, a_0 being unused, from the derivative of its logarithm: n c_n is the sum of b_k c_(n-k), b_k that
// of -d a_d over the divisors d of k.
auto expand(const std::vector<BigInt>& a) -> QSeries {
    std::vector<BigInt> b(a.size());
    for (std::size_t d = 1; d < a.size(); ++d) {
        const BigInt step = (a[d] * whole(d)).negate();
        if (!step.is_zero()) {
            for (std::size_t k = d; k < a.size(); k += d) {
                b[k] = b[k] + step;
            }
        }
    }
    QSeries c{whole(std::int64_t{1})};
    c.reserve(a.size());
    while (c.size() < a.size()) {
        c.push_back(backward_sum(b, c).divide(whole(c.size())).value_or(BigInt{}));
    }
    return c;
}

auto valid(int sign, std::int64_t start, std::int64_t step) -> bool { return (sign == 1 || sign == -1) && start >= 0 && step >= 1; }

// start, start + step, .. below the limit, without overflow for any step.
auto powers_of(std::int64_t start, std::int64_t step, std::int64_t limit) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> out;
    for (std::int64_t p = start; p < limit; p += std::min(step, limit)) {
        out.push_back(p);
    }
    return out;
}

// x / (1 - q^n), in place.
auto divide_by_binomial(QSeries& x, std::size_t n) -> void {
    for (const auto& [to, from] : std::views::zip(from_place(x, n), x)) {
        to = to + from;
    }
}
// to + q^by x.
auto add_shifted(QSeries& to, const QSeries& x, std::size_t by) -> void {
    for (const auto& [c, from] : std::views::zip(from_place(to, by), x)) {
        c = c + from;
    }
}

auto valid_theta(std::int64_t a, std::int64_t b, int sign) -> bool {
    return a > 0 && a <= (std::int64_t{1} << 40) && b >= -a && b <= a && (a + b) % 2 == 0 && (sign == 1 || sign == -1);
}
auto valid_gordon(std::int64_t k, std::int64_t i) -> bool { return k >= 2 && k <= 50 && i >= 1 && i <= k; }

}  // namespace

auto product_series(std::span<const QFactor> factors, std::size_t terms) -> Result<QSeries> {
    if (!std::ranges::all_of(factors, [](const QFactor& f) { return valid(f.sign, f.start, f.step) && (f.start > 0 || f.exponent >= 0); })) {
        return make_error<QSeries>(MathError::domain_error);
    }
    const auto numbers = factors | std::views::filter([](const QFactor& f) { return f.start == 0 && f.exponent > 0; }) | std::ranges::to<std::vector>();
    return checked_terms(terms, kMaxTerms).and_then([&](std::size_t n) -> Result<QSeries> {
        if (std::ranges::any_of(numbers, [](const QFactor& f) { return f.sign == 1; })) {
            return QSeries(n);
        }
        if (std::ranges::any_of(numbers, [](const QFactor& f) { return f.exponent > 1'000'000; })) {
            return make_error<QSeries>(MathError::not_implemented);
        }
        const auto limit = static_cast<std::int64_t>(n);
        std::vector<BigInt> a(n);
        const auto add = [&](std::int64_t power, const BigInt& exponent) {
            if (power < limit) {
                BigInt& at = a[static_cast<std::size_t>(power)];
                at = at + exponent;
            }
        };
        for (const QFactor& f : factors) {
            const BigInt exponent = whole(f.exponent);
            for (const std::int64_t power : powers_of(f.start == 0 ? f.step : f.start, f.step, limit)) {
                // 1 + q^m = (1 - q^(2m)) / (1 - q^m).
                add(power, f.sign == 1 ? exponent : exponent.negate());
                if (f.sign == -1) {
                    add(2 * power, exponent);
                }
            }
        }
        QSeries out = expand(a);
        for (const QFactor& f : numbers) {
            const BigInt first = whole(std::int64_t{2}).pow(static_cast<std::uint64_t>(f.exponent));
            std::ranges::for_each(out, [&](BigInt& c) { c = c * first; });
        }
        return out;
    });
}

auto power_product_series(std::span<const BigInt> exponents, std::size_t terms) -> Result<QSeries> {
    return checked_terms(terms, kMaxTerms).transform([&](std::size_t n) {
        std::vector<BigInt> a(n);
        std::ranges::copy(exponents.first(std::min(exponents.size(), n - 1)), std::next(a.begin()));
        return expand(a);
    });
}

auto product_exponents(const QSeries& series) -> Result<std::vector<BigInt>> {
    if (series.empty() || series.front() != whole(std::int64_t{1})) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    return checked_terms(series.size(), kMaxTerms).transform([&](std::size_t terms) {
        // b_n = n c_n - sum of b_k c_(n-k) for 0 < k < n, and -n a_n is b_n less the d (-a_d) for the smaller divisors d.
        std::vector<BigInt> b{BigInt{}};
        for (std::size_t n = 1; n < terms; ++n) {
            b.push_back(series[n] * whole(n) - backward_sum(b, std::span{series}.subspan(1, n - 1)));
        }
        std::vector<BigInt> known(terms);
        std::vector<BigInt> a;
        for (std::size_t n = 1; n < terms; ++n) {
            const BigInt step = b[n] - known[n];
            a.push_back(step.divide(whole(n)).value_or(BigInt{}).negate());
            for (std::size_t k = 2 * n; k < terms; k += n) {
                known[k] = known[k] + step;
            }
        }
        return a;
    });
}

auto product_period(std::span<const BigInt> exponents) -> std::optional<std::size_t> {
    for (std::size_t p = 1; 2 * p <= exponents.size(); ++p) {
        if (std::ranges::equal(exponents.subspan(p), exponents.first(exponents.size() - p))) {
            return p;
        }
    }
    return std::nullopt;
}

auto series_dissection(const QSeries& series, std::size_t step, std::size_t offset) -> Result<QSeries> {
    if (step == 0 || offset >= step) {
        return make_error<QSeries>(MathError::domain_error);
    }
    QSeries out;
    for (const auto& [n, c] : std::views::zip(std::views::iota(std::size_t{0}), series)) {
        if (n % step == offset) {
            out.push_back(c);
        }
    }
    return out;
}

auto theta_series(std::int64_t a, std::int64_t b, int sign, std::size_t terms) -> Result<QSeries> {
    if (!valid_theta(a, b, sign)) {
        return make_error<QSeries>(MathError::domain_error);
    }
    return checked_terms(terms, kMaxTerms).transform([&](std::size_t count) {
        QSeries out(count);
        // In both directions from 0 the powers do not fall, as |b| <= a.
        for (const std::int64_t way : {std::int64_t{1}, std::int64_t{-1}}) {
            for (std::int64_t n = way == 1 ? 0 : -1;; n += way) {
                const auto power = static_cast<std::size_t>(n * (a * n + b) / 2);
                if (power >= count) {
                    break;
                }
                out[power] = out[power] + whole(std::int64_t{n % 2 == 0 ? 1 : sign});
            }
        }
        return out;
    });
}

auto theta_product(std::int64_t a, std::int64_t b, int sign) -> Result<std::vector<QFactor>> {
    if (!valid_theta(a, b, sign)) {
        return make_error<std::vector<QFactor>>(MathError::domain_error);
    }
    return std::vector<QFactor>{{1, a, a, 1}, {-sign, (a + b) / 2, a, 1}, {-sign, (a - b) / 2, a, 1}};
}

auto laurent_product_series(std::span<const LaurentQFactor> factors, std::size_t terms) -> Result<LaurentQSeries> {
    if (factors.size() > 64 || !std::ranges::all_of(factors, [](const LaurentQFactor& f) { return valid(f.sign, f.start, f.step) && f.z_power >= -1000 && f.z_power <= 1000; })) {
        return make_error<LaurentQSeries>(MathError::domain_error);
    }
    return checked_terms(terms, kMaxLaurentTerms).transform([&](std::size_t n) {
        LaurentQSeries out{{0, one_series(n)}};
        for (const LaurentQFactor& f : factors) {
            for (const std::int64_t power : powers_of(f.start, f.step, static_cast<std::int64_t>(n))) {
                LaurentQSeries next = out;
                for (const auto& [z, series] : out) {
                    QSeries& to = next.try_emplace(z + f.z_power, QSeries(n)).first->second;
                    for (const auto& [c, from] : std::views::zip(from_place(to, static_cast<std::size_t>(power)), series)) {
                        c = f.sign == 1 ? c - from : c + from;
                    }
                }
                std::erase_if(next, [](const auto& entry) { return std::ranges::all_of(entry.second, &BigInt::is_zero); });
                out = std::move(next);
            }
        }
        return out;
    });
}

auto jacobi_triple_series(std::size_t terms) -> Result<LaurentQSeries> {
    return checked_terms(terms, kMaxLaurentTerms).transform([](std::size_t count) {
        LaurentQSeries out;
        std::int64_t z = 0;
        for (std::size_t power = 0; power < count; power += static_cast<std::size_t>(z)) {
            // z^(-n) and z^(n + 1) have the same power n (n + 1) / 2 of q, and opposite signs.
            const std::int64_t sign = z % 2 == 0 ? 1 : -1;
            out.try_emplace(-z, QSeries(count)).first->second[power] = whole(sign);
            out.try_emplace(z + 1, QSeries(count)).first->second[power] = whole(-sign);
            ++z;
        }
        return out;
    });
}

auto quintuple_series(std::size_t terms) -> Result<LaurentQSeries> {
    return checked_terms(terms, kMaxLaurentTerms).transform([](std::size_t count) {
        LaurentQSeries out;
        const auto limit = static_cast<std::int64_t>(count);
        const auto add = [&](std::int64_t z, std::int64_t power, std::int64_t c) {
            if (power < limit) {
                BigInt& at = out.try_emplace(z, QSeries(count)).first->second[static_cast<std::size_t>(power)];
                at = at + whole(c);
            }
        };
        for (std::int64_t n = -limit; n <= limit; ++n) {
            const std::int64_t power = n * (3 * n - 1) / 2;
            add(3 * n, power, 1);
            add(3 * n + 1, power + n, -1);
        }
        return out;
    });
}

auto andrews_gordon_series(std::int64_t k, std::int64_t i, std::size_t terms) -> Result<QSeries> {
    if (!valid_gordon(k, i)) {
        return make_error<QSeries>(MathError::domain_error);
    }
    return checked_terms(terms, kMaxTerms).transform([&](std::size_t count) {
        std::size_t largest = 0;
        while ((largest + 1) * (largest + 1) < count) {
            ++largest;
        }
        // inner[N] is the sum over N_(j+1) = N, N_(j+2), .. without the factor 1 / (q)_(N_j - N): at first 1 for N = 0.
        std::vector<QSeries> inner(largest + 1, QSeries(count));
        inner.front() = one_series(count);
        for (std::int64_t j = k - 1; j >= 1; --j) {
            std::vector<QSeries> next(largest + 1, QSeries(count));
            for (std::size_t from = 0; from <= largest; ++from) {
                QSeries term = inner[from];
                for (std::size_t n = from; n <= largest; ++n) {
                    if (n > from) {
                        divide_by_binomial(term, n - from);
                    }
                    add_shifted(next[n], term, n * n + (j >= i ? n : 0));
                }
            }
            inner = std::move(next);
        }
        QSeries sum(count);
        for (const QSeries& x : inner) {
            add_shifted(sum, x, 0);
        }
        return sum;
    });
}

auto andrews_gordon_product(std::int64_t k, std::int64_t i) -> Result<std::vector<QFactor>> {
    if (!valid_gordon(k, i)) {
        return make_error<std::vector<QFactor>>(MathError::domain_error);
    }
    std::vector<QFactor> out;
    for (std::int64_t n = 1; n <= 2 * k; ++n) {
        if (n != i && n != 2 * k + 1 - i) {
            out.push_back({1, n, 2 * k + 1, -1});
        }
    }
    return out;
}

}  // namespace nimblecas
