// The implementation of nimblecas.angular_momentum.
// @author Olumuyiwa Oluwasanmi

module nimblecas.angular_momentum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigcombinatorics;

namespace nimblecas {

namespace {

constexpr std::int64_t kLimit = 400;      // of 2j
constexpr std::int64_t kNineLimit = 100;  // of 2j, for the 9j symbol

// Twice the number, for a multiple of 1/2.
auto twice(const Rational& q) -> Result<std::int64_t> {
    if (q.denominator() > 2) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (std::abs(q.numerator() / 2) > 1'000'000'000) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    return q.denominator() == 2 ? q.numerator() : 2 * q.numerator();
}
auto momentum(const Rational& j, std::int64_t limit) -> Result<std::int64_t> {
    return twice(j).and_then([limit](std::int64_t v) -> Result<std::int64_t> {
        return v < 0       ? make_error<std::int64_t>(MathError::domain_error)
               : v > limit ? make_error<std::int64_t>(MathError::overflow)
                           : Result<std::int64_t>{v};
    });
}
// All the momenta, doubled.
template <std::size_t N>
auto momenta(const std::array<Rational, N>& all, std::int64_t limit) -> Result<std::array<std::int64_t, N>> {
    std::array<std::int64_t, N> out{};
    return try_for_each(std::views::zip(out, all), [&](auto&& entry) -> Result<void> {
        auto&& [to, from] = entry;
        return momentum(from, limit).transform(assign_to(to));
    }).and_then([&]() -> Result<std::array<std::int64_t, N>> { return std::move(out); });
}
// The projection m of j, both doubled in the result.
auto projection(const Rational& m, std::int64_t twice_j) -> Result<std::int64_t> {
    return twice(m).and_then([twice_j](std::int64_t v) -> Result<std::int64_t> {
        return std::abs(v) > twice_j || (twice_j - v) % 2 != 0 ? make_error<std::int64_t>(MathError::domain_error)
                                                               : Result<std::int64_t>{v};
    });
}

auto couples(std::int64_t a, std::int64_t b, std::int64_t c) -> bool {
    return (a + b + c) % 2 == 0 && c <= a + b && a <= b + c && b <= a + c;
}
// (a+b-c)! (a-b+c)! (-a+b+c)! / (a+b+c+1)!, for a triad that couples.
auto triangle(std::int64_t a, std::int64_t b, std::int64_t c) -> Result<BigRational> {
    const auto x = factorial((a + b - c) / 2);
    const auto y = factorial((a - b + c) / 2);
    const auto z = factorial((b + c - a) / 2);
    const auto w = factorial((a + b + c) / 2 + 1);
    return x && y && z && w ? BigRational::make(x->multiply(*y).multiply(*z), *w)
                            : make_error<BigRational>(MathError::overflow);
}
auto product(std::span<const Result<BigRational>> factors) -> Result<BigRational> {
    BigRational out = BigRational::from_int(1);
    return try_for_each(factors, [&](const auto& f) -> Result<void> {
        return f.transform([&](const auto& f) { out = out.multiply(f); });
    }).and_then([&]() -> Result<BigRational> { return std::move(out); });
}
// The sum of (-1)^t times the product of the binomials that `terms(t)` lists as (n, k).
template <class Terms>
auto alternating(std::int64_t first, std::int64_t last, Terms terms) -> Result<BigInt> {
    BigInt sum;
    return try_for_each(std::views::iota(std::int64_t{first}, std::max<std::int64_t>(first, last + 1)), [&](std::int64_t t) -> Result<void> {
        BigInt term = BigInt::from_i64(t % 2 == 0 ? 1 : -1);
        return try_for_each(terms(t), [&](const auto& entry) -> Result<void> {
            const auto& [n, k] = entry;
            return binomial(n, k).transform([&](const auto& c) { term = term.multiply(c); });
        }).transform([&] { sum = sum.add(term); });
    }).and_then([&]() -> Result<BigInt> { return std::move(sum); });
}
auto signed_one(std::int64_t exponent) -> BigRational { return BigRational::from_int(exponent % 2 == 0 ? 1 : -1); }

// Racah's sum for {a b c; d e f}, divided by the triangle factor of (a b c). The whole symbol is this
// times the root of the four triangle factors.
auto racah_sum(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d, std::int64_t e, std::int64_t f)
    -> Result<BigRational> {
    const auto abc = (a + b + c) / 2;
    const auto aef = (a + e + f) / 2;
    const auto dbf = (d + b + f) / 2;
    const auto dec = (d + e + c) / 2;
    const auto first = std::max({abc, aef, dbf, dec});
    const auto last = std::min({(a + b + d + e) / 2, (b + c + e + f) / 2, (c + a + f + d) / 2});
    const auto sum = alternating(first, last, [&](std::int64_t t) {
        return std::array{std::pair{t + 1, abc + 1}, std::pair{(a + b - c) / 2, t - dec},
                          std::pair{(b + c - a) / 2, t - aef}, std::pair{(c + a - b) / 2, t - dbf}};
    });
    const auto delta = triangle(a, b, c);
    return sum && delta ? BigRational::from_bigint(*sum).divide(*delta)
                        : make_error<BigRational>(sum ? delta.error() : sum.error());
}

}  // namespace

// --- SignedRoot --------------------------------------------------------------

auto SignedRoot::make(const BigRational& coefficient, const BigRational& radicand) -> Result<SignedRoot> {
    if (radicand.sign() < 0) {
        return make_error<SignedRoot>(MathError::domain_error);
    }
    SignedRoot out;
    out.square_ = coefficient.multiply(coefficient).multiply(radicand);
    out.sign_ = out.square_.is_zero() ? 0 : coefficient.sign();
    return out;
}
auto SignedRoot::multiply(const SignedRoot& o) const -> SignedRoot {
    SignedRoot out;
    out.sign_ = sign_ * o.sign_;
    out.square_ = square_.multiply(o.square_);
    return out;
}
auto SignedRoot::to_double() const -> double { return sign_ * std::sqrt(square_.to_double()); }
auto SignedRoot::to_string() const -> std::string {
    return sign_ == 0 ? "0" : std::format("{}sqrt({})", sign_ < 0 ? "-" : "", square_.to_string());
}

// --- Coupling ----------------------------------------------------------------

auto wigner_3j(const Rational& j1, const Rational& j2, const Rational& j3, const Rational& m1, const Rational& m2,
               const Rational& m3) -> Result<SignedRoot> {
    return momenta<3>({j1, j2, j3}, kLimit).and_then([&](const auto& j) -> Result<SignedRoot> {
        const auto [a, b, c] = j;
        return zip_results(projection(m1, a), projection(m2, b), projection(m3, c)).and_then(unpacked([&](const auto& x, const auto& y, const auto& z) -> Result<SignedRoot> {
            if (x + y + z != 0 || !couples(a, b, c)) {
                return SignedRoot{};
            }
            // Racah's formula, with its factorials gathered into three binomials.
            const auto n1 = (a + b - c) / 2;
            const auto n2 = (a - b + c) / 2;
            const auto n3 = (b + c - a) / 2;
            const auto up = (a - x) / 2;
            const auto down = (b + y) / 2;
            const auto sum = alternating(std::max({std::int64_t{0}, up - n2, down - n3}), std::min({n1, up, down}),
                                         [&](std::int64_t t) {
                                             return std::array{std::pair{n1, t}, std::pair{n2, up - t}, std::pair{n3, down - t}};
                                         });
            const auto over = [](std::int64_t n) {
                return factorial(n).and_then([](const BigInt& f) { return BigRational::make(BigInt::from_i64(1), f); });
            };
            const auto whole = [](std::int64_t n) {
                return factorial(n).transform([](const BigInt& f) { return BigRational::from_bigint(f); });
            };
            // The triangle factor over (n1! n2! n3!)^2 is 1 / (n1! n2! n3! (a+b+c+1)!).
            const auto radicand = product(std::array{over(n1), over(n2), over(n3), over((a + b + c) / 2 + 1), whole((a + x) / 2),
                                                     whole((a - x) / 2), whole((b + y) / 2), whole((b - y) / 2),
                                                     whole((c + z) / 2), whole((c - z) / 2)});
            return zip_results(sum, radicand).and_then(unpacked([&](const auto& sum, const auto& radicand) -> Result<SignedRoot> { return SignedRoot::make(BigRational::from_bigint(sum).multiply(signed_one((a - b - z) / 2)), radicand); }));
        }));
    });
}

auto clebsch_gordan(const Rational& j1, const Rational& m1, const Rational& j2, const Rational& m2, const Rational& j,
                    const Rational& m) -> Result<SignedRoot> {
    return m.negate().and_then([&](const auto& opposite) -> Result<SignedRoot> {
        const auto symbol = wigner_3j(j1, j2, j, m1, m2, opposite);
        if (!symbol || symbol->sign() == 0) {
            return symbol;
        }
        // (-1)^(j1 - j2 + m) sqrt(2j + 1). The arguments have passed the checks of the symbol.
        const auto phase = twice(j1).value_or(0) - twice(j2).value_or(0) + twice(m).value_or(0);
        return SignedRoot::make(signed_one(phase / 2), BigRational::from_int(twice(j).value_or(0) + 1))
            .transform([&](const SignedRoot& factor) { return factor.multiply(*symbol); });
    });
}

auto wigner_6j(const Rational& j1, const Rational& j2, const Rational& j3, const Rational& l1, const Rational& l2,
               const Rational& l3) -> Result<SignedRoot> {
    return momenta<6>({j1, j2, j3, l1, l2, l3}, kLimit).and_then([&](const auto& all) -> Result<SignedRoot> {
        const auto [a, b, c, d, e, f] = all;
        if (!couples(a, b, c) || !couples(a, e, f) || !couples(d, b, f) || !couples(d, e, c)) {
            return SignedRoot{};
        }
        const auto radicand = product(std::array{triangle(a, b, c), triangle(a, e, f), triangle(d, b, f), triangle(d, e, c)});
        const auto sum = racah_sum(a, b, c, d, e, f);
        return radicand && sum ? SignedRoot::make(*sum, *radicand)
                               : make_error<SignedRoot>(sum ? radicand.error() : sum.error());
    });
}

auto racah_w(const Rational& a, const Rational& b, const Rational& c, const Rational& d, const Rational& e,
             const Rational& f) -> Result<SignedRoot> {
    const auto symbol = wigner_6j(a, b, e, d, c, f);
    if (!symbol || symbol->sign() == 0) {
        return symbol;
    }
    const auto sum = twice(a).value_or(0) + twice(b).value_or(0) + twice(c).value_or(0) + twice(d).value_or(0);
    return SignedRoot::make(signed_one(sum / 2), BigRational::from_int(1)).transform([&](const SignedRoot& phase) {
        return phase.multiply(*symbol);
    });
}

auto wigner_9j(const std::vector<Rational>& rows) -> Result<SignedRoot> {
    if (rows.size() != 9) {
        return make_error<SignedRoot>(MathError::domain_error);
    }
    std::array<Rational, 9> entries;
    std::ranges::copy(rows, entries.begin());
    return momenta<9>(entries, kNineLimit).and_then([&](const auto& all) -> Result<SignedRoot> {
        const auto [a, b, c, d, e, f, g, h, i] = all;
        if (!couples(a, b, c) || !couples(d, e, f) || !couples(g, h, i) || !couples(a, d, g) || !couples(b, e, h) ||
            !couples(c, f, i)) {
            return SignedRoot{};
        }
        // The sum over x of (-1)^2x (2x+1) {a d g; h i x} {b e h; d x f} {c f i; x a b}. The roots of the
        // triads that contain x come in pairs, so only those of the rows and columns remain.
        BigRational sum;
        const auto last = std::min({a + i, d + h, b + f});
        auto x = std::max({std::abs(a - i), std::abs(d - h), std::abs(b - f)});
        return try_repeat([&] { return x <= last; }, [&]() -> Result<void> {
            return product(std::array{triangle(a, i, x), triangle(d, h, x), triangle(b, f, x),
                                                 racah_sum(a, d, g, h, i, x), racah_sum(b, e, h, d, x, f),
                                                 racah_sum(c, f, i, x, a, b)}).transform([&](const auto& term) {
                sum = sum.add(term.multiply(signed_one(x)).multiply(BigRational::from_int(x + 1)));
                x += 2;
            });
        }).and_then([&]() -> Result<SignedRoot> {
            return product(std::array{triangle(a, b, c), triangle(d, e, f), triangle(g, h, i), triangle(a, d, g),
                                      triangle(b, e, h), triangle(c, f, i)})
                .and_then([&](const BigRational& radicand) { return SignedRoot::make(sum, radicand); });
        });
    });
}

auto gaunt(const Rational& l1, const Rational& l2, const Rational& l3, const Rational& m1, const Rational& m2,
           const Rational& m3) -> Result<double> {
    if (!l1.is_integer() || !l2.is_integer() || !l3.is_integer()) {
        return make_error<double>(MathError::domain_error);
    }
    const Rational zero;
    return zip_results(wigner_3j(l1, l2, l3, zero, zero, zero), wigner_3j(l1, l2, l3, m1, m2, m3)).and_then(unpacked([&](const auto& flat, const auto& symbol) -> Result<double> {
        const auto weight = BigRational::from_int((2 * l1.numerator() + 1) * (2 * l2.numerator() + 1) * (2 * l3.numerator() + 1));
        return SignedRoot::make(BigRational::from_int(1), weight).transform([&](const SignedRoot& w) {
            return w.multiply(flat).multiply(symbol).to_double() / std::sqrt(4 * std::numbers::pi);
        });
    }));
}

auto ladder_coefficient(const Rational& j, const Rational& m, bool raise) -> Result<SignedRoot> {
    const auto a = momentum(j, 2'000'000'000);
    return a.and_then([&](std::int64_t v) { return projection(m, v); }).and_then([&](const auto& b) -> Result<SignedRoot> {
        // (j - m)(j + m + 1), and the same with -m.
        const auto s = raise ? b : -b;
        return SignedRoot::make(BigRational::from_int(1),
                                BigRational::from_int((*a - s) / 2).multiply(BigRational::from_int((*a + s) / 2 + 1)));
    });
}

auto coupled_momenta(const Rational& j1, const Rational& j2) -> Result<std::vector<Rational>> {
    using List = std::vector<Rational>;
    const auto a = momentum(j1, 2'000'000'000);
    const auto b = momentum(j2, 2'000'000'000);
    if (!a || !b || std::min(*a, *b) >= 100'000) {
        return make_error<List>(!a ? a.error() : !b ? b.error() : MathError::overflow);
    }
    List out;
    auto v = std::abs(*a - *b);
    return try_repeat([&] { return v <= *a + *b; }, [&]() -> Result<void> {
        return Rational::make(v, 2).transform([&](const auto& q) {
            out.push_back(q);
            v += 2;
        });
    }).and_then([&]() -> Result<List> { return std::move(out); });
}

// --- Rotations ---------------------------------------------------------------

auto wigner_small_d(const Rational& j, const Rational& m_row, const Rational& m_column, double beta) -> Result<double> {
    const auto twice_j = momentum(j, kLimit);
    const auto p = twice_j.and_then([&](std::int64_t v) { return projection(m_row, v); });
    const auto m = twice_j.and_then([&](std::int64_t v) { return projection(m_column, v); });
    if (!p || !m || !std::isfinite(beta)) {
        return make_error<double>(!p ? p.error() : !m ? m.error() : MathError::domain_error);
    }
    // sin^a cos^b of beta/2 times the Jacobi polynomial P_k^(a,b)(cos beta), whose recurrence is stable
    // for a, b >= 0 on [-1, 1].
    const auto k = std::min({*twice_j + *m, *twice_j - *m, *twice_j + *p, *twice_j - *p}) / 2;
    const auto a = std::abs(*p - *m) / 2;
    const auto b = *twice_j - 2 * k - a;
    // The sign is that of d^j_{m' m} for m' > m, where the least of the four is j + m or j - m'.
    const double sign = *p > *m && a % 2 != 0 ? -1.0 : 1.0;
    const double s = std::sin(beta / 2);
    const double c = std::cos(beta / 2);
    const double x = (c - s) * (c + s);
    const auto da = static_cast<double>(a);
    const auto db = static_cast<double>(b);
    double before = 0.0;
    double value = 1.0;
    for (std::int64_t i = 1; i <= k; ++i) {
        const auto n = static_cast<double>(i);
        const double q = 2 * n + da + db;
        // For i = 1 the general form can divide by 0.
        const double next = i == 1 ? (da - db) / 2 + (da + db + 2) / 2 * x
                                   : ((q - 1) * (q * (q - 2) * x + (da - db) * (da + db)) * value -
                                      2 * (n + da - 1) * (n + db - 1) * q * before) /
                                         (2 * n * (n + da + db) * (q - 2));
        before = value;
        value = next;
    }
    // sqrt(k! (k+a+b)! / ((k+a)! (k+b)!)), as a product of a ratios near 1.
    double scale = 1.0;
    for (std::int64_t i = 1; i <= a; ++i) {
        const auto n = static_cast<double>(k + i);
        scale *= std::sqrt((n + db) / n);
        // The powers of the sine go along, so that nothing overflows on the way.
        scale *= s;
    }
    return sign * scale * std::pow(c, static_cast<double>(b)) * value;
}

auto wigner_big_d(const Rational& j, const Rational& m_row, const Rational& m_column, double alpha, double beta,
                  double gamma) -> Result<std::complex<double>> {
    if (!std::isfinite(alpha) || !std::isfinite(gamma)) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    return wigner_small_d(j, m_row, m_column, beta).transform([&](double d) {
        const auto turn = [](const Rational& m, double angle) {
            return std::polar(1.0, -static_cast<double>(m.numerator()) / static_cast<double>(m.denominator()) * angle);
        };
        return d * turn(m_row, alpha) * turn(m_column, gamma);
    });
}

auto lande_factor(const Rational& l, const Rational& s, const Rational& j, const Rational& g_l, const Rational& g_s)
    -> Result<Rational> {
    return momenta<3>({l, s, j}, 1'000'000).and_then([&](const auto& all) -> Result<Rational> {
        const auto [a, b, c] = all;
        if (c == 0 || !couples(a, b, c)) {
            return make_error<Rational>(MathError::domain_error);
        }
        // g_l (J + L - S) / 2J + g_s (J - L + S) / 2J, with X = x (x + 1), four times over.
        const auto cas = [](std::int64_t v) { return v * (v + 2); };
        const auto total = cas(c);
        const auto part = [&](std::int64_t excess, const Rational& g) {
            return Rational::make(total + excess, 2 * total).and_then([&](const Rational& w) { return w.multiply(g); });
        };
        const auto orbit = part(cas(a) - cas(b), g_l);
        const auto spin = part(cas(b) - cas(a), g_s);
        return orbit && spin ? orbit->add(*spin) : make_error<Rational>(orbit ? spin.error() : orbit.error());
    });
}

}  // namespace nimblecas
