// Values of the inverse Laplace transform by numerical integration: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.laplace_inversion;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.complex_expressions;
import nimblecas.extrapolation;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using balls::Arithmetic;
using balls::Ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
// The hyperbola s = mu (1 + sin(i u - alpha)) with n points u = (k + 1/2) step / n above the axis and mu = size n / t, the best one for singularities
// s <= 0 (Weideman and Trefethen, table 1). For any values the integral is the same.
constexpr double kAlpha = 1.172104229;
constexpr double kStep = 1.081792140;
constexpr double kSize = 4.492075287;

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto check(double t, double abscissa) -> Result<void> { return t > 0.0 && std::isfinite(t) && std::isfinite(abscissa) ? Result<void>{} : make_error<void>(MathError::domain_error); }

// The logarithm of the error on the hyperbola for singularities up to the height q size n / t, without a factor that F has. The integrand is analytic
// for |Im u| < d, where d is the distance of the images of the singularities.
auto log_error(double height_t, double n) -> double {
    const double q = height_t / (kSize * n);
    // The real part of asin(1 - i q).
    const double real = std::asin(2.0 / (std::hypot(2.0, q) + q));
    const double d = real - kAlpha;
    return d > 0.0 ? -2.0 * std::numbers::pi * d * n / kStep : 0.0;
}
// The factor by which rounding grows is about exp of this.
auto log_growth(double n) -> double { return kSize * (1.0 - std::sin(kAlpha)) * n; }

struct Sum {
    double value = 0.0;
    double largest = 0.0;  // of the terms
};
// F at s, with F(conj(s)) looked at too where that is asked for.
auto image_at(const LaplaceImage& f, C s, bool look) -> Result<C> {
    const auto good = [&](C at) { return f(at).and_then([](C v) { return finite(v) ? Result<C>{v} : make_error<C>(MathError::domain_error); }); };
    return good(s).and_then([&](C v) -> Result<C> {
        if (!look) {
            return v;
        }
        return good(std::conj(s)).and_then([&](C w) { return std::abs(std::conj(w) - v) <= 1e-8 * std::abs(v) ? Result<C>{v} : make_error<C>(MathError::domain_error); });
    });
}
auto over(const std::vector<LaplaceNode>& nodes, const LaplaceImage& f) -> Result<Sum> {
    struct State {
        Sum sum;
        bool first = true;
    };
    return try_fold(nodes, State{}, [&](State s, const LaplaceNode& node) {
        return image_at(f, node.s, s.first).transform([&](C v) {
            const C term = node.weight * v;
            return State{{s.sum.value + term.real(), std::max(s.sum.largest, std::abs(term))}, false};
        });
    }).transform([](const State& s) { return s.sum; });
}

auto on_hyperbola(const LaplaceImage& f, double t, const LaplaceSingularities& where) -> Result<LaplaceEstimate> {
    const double height = where.height * t;
    const auto error_of = [&](std::int64_t n) { return std::max(log_error(height, static_cast<double>(n)), std::log(kEpsilon) + log_growth(static_cast<double>(n))); };
    const std::int64_t best = std::ranges::min(std::views::iota(std::int64_t{7}, std::int64_t{61}), {}, error_of);
    const auto with = [&](std::int64_t n) { return laplace_contour(t, n, where.abscissa).and_then([&](const std::vector<LaplaceNode>& nodes) { return over(nodes, f); }); };
    return zip_results(with(best - 6), with(best - 3), with(best)).and_then(unpacked([&](const Sum& a, const Sum& b, const Sum& c) {
        // The changes fall by about the same factor each time, the one that the singularities give or a larger one. A single change can be small by chance.
        const double before = std::abs(b.value - a.value);
        const double now = std::abs(c.value - b.value);
        const double rounding = 8.0 * kEpsilon * c.largest * static_cast<double>(best);
        const double expected = std::exp(log_error(height, static_cast<double>(best)) - log_error(height, static_cast<double>(best - 3)));
        const double factor = std::max(expected, now < before ? now / before : 1.0);
        const double error = 10.0 * factor * std::max(now, before * factor) + rounding;
        return error <= 1e-3 * c.largest || c.largest == 0.0 ? Result<LaplaceEstimate>{{c.value, error}} : make_error<LaplaceEstimate>(MathError::not_converged);
    }));
}

// The limit of partial sums, from the last ones by the epsilon algorithm: of 9 to 75 of them, the number where one more step changes least. Not from all of them:
// the first ones can seem to converge long before the terms that matter are reached. More of them than are of use leave a difference 0 in the table, and no
// value.
auto limit_of(std::span<const C> sums) -> LaplaceEstimate {
    LaplaceEstimate best{sums.back().real(), std::abs(sums.back())};
    std::optional<double> last;
    for (const std::size_t count : std::array<std::size_t, 8>{9, 13, 17, 23, 31, 41, 55, 75}) {
        const auto found = wynn_epsilon(sums.last(count));
        if (!found) {
            continue;
        }
        const double value = found.value_or(C{}).real();
        const double change = std::abs(value - last.value_or(value + best.error));
        if (last && change < best.error) {
            best = {value, change};
        }
        last = value;
    }
    return best;
}

auto on_line(const LaplaceImage& f, double t, const LaplaceSingularities& where) -> Result<LaplaceEstimate> {
    // The Fourier series with the period 2 T = 4 t of f(t) exp(-gamma t): its error is exp(-2 T (gamma - abscissa)) f(t + 2 T) + ..
    constexpr double kAliasing = 1e-14;
    constexpr double kMostTerms = 20'000.0;
    const double gamma = where.abscissa - std::log(kAliasing) / (4.0 * t);
    const double scale = std::exp(gamma * t) / (2.0 * t);
    if (!std::isfinite(scale) || !std::isfinite(gamma)) {
        return make_error<LaplaceEstimate>(MathError::overflow);
    }
    // The terms reach above the known height from the start.
    const double above = std::isfinite(where.height) ? 2.0 * where.height * t / std::numbers::pi + 60.0 : 0.0;
    if (above > kMostTerms / 2.0) {
        return make_error<LaplaceEstimate>(MathError::not_implemented);
    }
    struct State {
        std::vector<C> sums;
        C power{1.0, 0.0};  // i^k
        double largest = 0.0;
        std::optional<double> last;
        LaplaceEstimate best{0.0, std::numeric_limits<double>::infinity()};
    };
    const auto extended = [&](State s, std::size_t count) {
        return try_fold(std::views::iota(s.sums.size(), count), std::move(s), [&](State now, std::size_t k) {
            return image_at(f, {gamma, std::numbers::pi * static_cast<double>(k) / (2.0 * t)}, k == 1).transform([&](C v) {
                const C term = k == 0 ? v / 2.0 : v * now.power;
                now.sums.push_back(k == 0 ? term : now.sums.back() + term);
                now.power *= C{0.0, 1.0};
                now.largest = std::max(now.largest, std::abs(now.sums.back()));
                return now;
            });
        });
    };
    // Twice as many terms each time, until two values agree.
    std::vector<std::size_t> counts;
    for (double count = std::max(121.0, above); count <= kMostTerms; count *= 2.0) {
        counts.push_back(static_cast<std::size_t>(count));
    }
    return try_fold(counts, State{}, [&](State s, std::size_t count) -> Result<State> {
        if (s.best.error <= 1e-9 * s.largest) {
            return s;
        }
        return extended(std::move(s), count).transform([&](State now) {
            const LaplaceEstimate limit = limit_of(now.sums);
            const double error = limit.error + std::abs(limit.value - now.last.value_or(std::numeric_limits<double>::infinity())) + 16.0 * kEpsilon * now.largest;
            if (error < now.best.error) {
                now.best = {limit.value, error};
            }
            now.last = limit.value;
            return now;
        });
    }).and_then([&](const State& s) {
        return s.best.error <= 1e-5 * s.largest || s.largest == 0.0 ? Result<LaplaceEstimate>{{scale * s.best.value, s.largest == 0.0 ? 0.0 : scale * s.best.error}} : make_error<LaplaceEstimate>(MathError::not_converged);
    });
}

// --- From real values ------------------------------------------------------------------------------------

// M! times the weights of Stehfest for 2 M values, the first one for F(ln 2 / t):
// (-1)^(M + k) times the sum over j of j^(M + 1) C(M, j) C(2 j, j) C(j, k - j).
auto stehfest(std::int64_t m) -> std::vector<BigInt> {
    std::vector<BigInt> weights(static_cast<std::size_t>(2 * m));
    const auto small = [](std::int64_t v) { return BigInt::from_i64(v); };
    const auto quotient = [](const BigInt& a, std::int64_t b) { return a.divide(BigInt::from_i64(b)).value_or(BigInt{}); };
    BigInt chosen = small(1);   // C(M, j)
    BigInt central = small(1);  // C(2 j, j)
    for (std::int64_t j = 1; j <= m; ++j) {
        chosen = quotient(chosen.multiply(small(m - j + 1)), j);
        central = quotient(central.multiply(small(2 * (2 * j - 1))), j);
        BigInt term = small(j).pow(static_cast<std::uint64_t>(m + 1)).multiply(chosen).multiply(central);
        for (std::int64_t i = 0; i <= j; ++i) {
            BigInt& weight = weights.at(static_cast<std::size_t>(j + i - 1));
            weight = (m + j + i) % 2 == 0 ? weight.add(term) : weight.subtract(term);
            term = quotient(term.multiply(small(j - i)), i + 1);
        }
    }
    return weights;
}
auto factorial(std::int64_t m) -> BigInt {
    return std::ranges::fold_left(std::views::iota(std::int64_t{1}, m + 1), BigInt::from_i64(1), [](const BigInt& p, std::int64_t k) { return p.multiply(BigInt::from_i64(k)); });
}

struct Point {
    Ball t;
    Ball abscissa;
    Ball height;
};
// The sum over the hyperbola with n points, F and all else in balls.
auto hyperbola_sum(const BigLaplaceImage& f, const ComplexArithmetic& a, const Point& p, std::int64_t n) -> ComplexBall {
    const Arithmetic& r = a.real();
    const auto [sine, cosine] = r.sincos(balls::from_double(kAlpha));
    const Ball step = r.divide(balls::from_double(kStep), balls::whole(n));
    const Ball size = r.multiply(balls::from_double(kSize), balls::whole(n));
    const Ball shift = r.multiply(p.abscissa, p.t);
    ComplexBall sum;
    for (std::int64_t k = 0; k < n && sum.usable(); ++k) {
        const Ball u = scaled(r.multiply(step, balls::whole(2 * k + 1)), -1);
        const Ball even = r.cosh(u);
        const Ball odd = r.sinh(u);
        // s t, and the derivative of the curve over i.
        const ComplexBall exponent{r.add(shift, r.multiply(size, r.subtract(balls::whole(1), r.multiply(sine, even)))), r.multiply(size, r.multiply(cosine, odd))};
        const ComplexBall slope{r.multiply(cosine, even), r.multiply(sine, odd)};
        const ComplexBall s = a.divide(exponent, p.t);
        const ComplexBall value = f(a, s);
        if (k == 0 && value.usable()) {
            const ComplexBall mirrored = f(a, conjugate(s));
            if (mirrored.usable() && !overlap(conjugate(mirrored), value)) {
                return balls::complex_failure(MathError::domain_error);
            }
        }
        sum = a.add(sum, a.multiply(a.multiply(a.exp(exponent), slope), value));
    }
    const Ball factor = r.divide(r.multiply(step, size), r.multiply(r.pi(), p.t));
    return a.multiply(real_ball(sum.re), factor);
}
// The least number of points for an error of 2^-bits.
auto points_for(double height_t, double bits) -> std::int64_t {
    auto n = static_cast<std::int64_t>(std::ceil(bits * 0.3)) + 2;
    while (log_error(height_t, static_cast<double>(n)) > -bits * std::numbers::ln2) {
        n += 1 + n / 32;
    }
    return n;
}
auto lost() -> ComplexBall {
    ComplexBall z;
    z.re.lost = true;
    return z;
}
// The better of two approximations, with their difference added to its radius.
auto compared(const ComplexArithmetic& a, const ComplexBall& worse, const ComplexBall& better) -> ComplexBall {
    if (!worse.usable() || !better.usable()) {
        return better.failure() || !worse.failure() ? better : worse;
    }
    return real_ball(widened(better.re, upper_bound(a.real().subtract(better.re, worse.re))));
}
auto real_part(const balls::ComplexBounded& v) -> balls::Bounded { return {v.re, v.radius}; }

}  // namespace

// --- Double precision -------------------------------------------------------------------------------------

auto laplace_contour(double t, std::int64_t n, double abscissa) -> Result<std::vector<LaplaceNode>> {
    if (n < 1 || n > 200) {
        return make_error<std::vector<LaplaceNode>>(MathError::domain_error);
    }
    return check(t, abscissa).and_then([&]() -> Result<std::vector<LaplaceNode>> {
        const auto count = static_cast<double>(n);
        const double mu = kSize * count / t;
        const double sine = std::sin(kAlpha);
        const double cosine = std::cos(kAlpha);
        std::vector<LaplaceNode> nodes;
        for (std::int64_t k = 0; k < n; ++k) {
            const double u = (static_cast<double>(k) + 0.5) * kStep / count;
            const double even = std::cosh(u);
            const double odd = std::sinh(u);
            const double size = kStep / count * mu / std::numbers::pi * std::exp(abscissa * t + kSize * count * (1.0 - sine * even));
            const double angle = kSize * count * cosine * odd;
            const LaplaceNode node{{abscissa + mu * (1.0 - sine * even), mu * cosine * odd}, size * C{std::cos(angle), std::sin(angle)} * C{cosine * even, sine * odd}};
            if (!finite(node.s) || !finite(node.weight)) {
                return make_error<std::vector<LaplaceNode>>(MathError::overflow);
            }
            nodes.push_back(node);
        }
        return nodes;
    });
}

auto inverse_laplace_at(const LaplaceImage& f, double t, const LaplaceSingularities& where) -> Result<LaplaceEstimate> {
    if (!f || !(where.height >= 0.0)) {
        return make_error<LaplaceEstimate>(MathError::domain_error);
    }
    return check(t, where.abscissa).and_then([&] { return where.height * t <= 4.0 ? on_hyperbola(f, t, where) : on_line(f, t, where); }).and_then([](const LaplaceEstimate& e) {
        return std::isfinite(e.value) && std::isfinite(e.error) ? Result<LaplaceEstimate>{e} : make_error<LaplaceEstimate>(MathError::overflow);
    });
}
auto inverse_laplace_at(const Expr& f, std::string_view s, double t, const LaplaceSingularities& where) -> Result<LaplaceEstimate> {
    return inverse_laplace_at([&](C z) { return eval_complex(f, ComplexBindings{{std::string{s}, z}}); }, t, where);
}

auto inverse_laplace_from_real(const std::function<Result<double>(double)>& f, double t, double abscissa) -> Result<LaplaceEstimate> {
    if (!f) {
        return make_error<LaplaceEstimate>(MathError::domain_error);
    }
    constexpr std::int64_t kMost = 10;
    return check(t, abscissa).and_then([&] {
        const double unit = std::numbers::ln2 / t;
        return try_transform(std::views::iota(std::int64_t{1}, 2 * kMost + 1), [&](std::int64_t k) {
            return f(abscissa + static_cast<double>(k) * unit).and_then([](double v) { return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::domain_error); });
        }).and_then([&](const std::vector<double>& values) -> Result<LaplaceEstimate> {
            LaplaceEstimate best{0.0, std::numeric_limits<double>::infinity()};
            // The larger one of two changes: a single one can be small by chance.
            std::optional<double> last;
            std::optional<double> change;
            for (std::int64_t m = 1; m <= kMost; ++m) {
                const BigInt below = factorial(m);
                Sum sum;
                for (const auto& [value, weight] : std::views::zip(values, stehfest(m))) {
                    const double term = value * BigRational::make(weight, below).transform([](const BigRational& q) { return q.to_double(); }).value_or(0.0);
                    sum = {sum.value + term, std::max(sum.largest, std::abs(term))};
                }
                const double now = std::abs(sum.value - last.value_or(sum.value));
                const double error = std::max(now, change.value_or(now)) + 4.0 * kEpsilon * static_cast<double>(m) * sum.largest;
                if (change && error < best.error) {
                    best = {sum.value, error};
                }
                change = last ? std::optional{now} : std::nullopt;
                last = sum.value;
            }
            const double scale = unit * std::exp(abscissa * t);
            return std::isfinite(scale * best.value) && std::isfinite(scale * best.error) ? Result<LaplaceEstimate>{{scale * best.value, scale * best.error}} : make_error<LaplaceEstimate>(MathError::overflow);
        });
    });
}

// --- Any number of digits -----------------------------------------------------------------------------------

auto big_inverse_laplace_at(const BigLaplaceImage& f, const BigRational& t, const LaplaceSingularities& where, std::int64_t prec) -> Result<balls::Bounded> {
    if (!f || t.sign() <= 0 || !std::isfinite(where.abscissa) || !(where.height >= 0.0) || !std::isfinite(where.height)) {
        return make_error<balls::Bounded>(MathError::domain_error);
    }
    const double height_t = where.height * t.to_double();
    if (!(height_t <= 1000.0)) {
        return make_error<balls::Bounded>(MathError::not_implemented);
    }
    return to_precision([&](const ComplexArithmetic& outer) {
        // The first sum has the bits asked for, the second some more, so that the difference is the error of the first.
        const auto bits = static_cast<double>(outer.bits());
        const std::int64_t n = points_for(height_t, 1.2 * bits);
        const ComplexArithmetic a{static_cast<std::int64_t>(1.2 * bits + 1.5 * log_growth(static_cast<double>(n))) + 32};
        const Point p{a.rational(t), balls::from_double(where.abscissa), {}};
        const ComplexBall worse = hyperbola_sum(f, a, p, points_for(height_t, bits));
        return compared(a, worse, worse.usable() ? hyperbola_sum(f, a, p, n) : lost());
    }, prec).transform(real_part);
}

auto big_inverse_laplace_from_real(const BigRealLaplaceImage& f, const BigRational& t, double abscissa, std::int64_t prec) -> Result<balls::Bounded> {
    if (!f || t.sign() <= 0 || !std::isfinite(abscissa)) {
        return make_error<balls::Bounded>(MathError::domain_error);
    }
    if (prec > 1000) {
        return make_error<balls::Bounded>(MathError::not_implemented);
    }
    return to_precision([&](const ComplexArithmetic& outer) {
        // 2 m values give about 0.9 m digits of a smooth f, and lose 2.2 m digits (Abate and Whitt, INFORMS J. Comput. 18 (2006) 408).
        const auto m = static_cast<std::int64_t>(static_cast<double>(outer.bits()) * 0.335) + 2;
        const std::int64_t more = m + m / 5 + 1;
        const ComplexArithmetic a{outer.bits() + static_cast<std::int64_t>(7.5 * static_cast<double>(more)) + 32};
        const Arithmetic& r = a.real();
        const Ball time = a.rational(t);
        const Ball shift = balls::from_double(abscissa);
        const Ball unit = r.divide(r.ln2(), time);
        std::vector<Ball> values;
        for (std::int64_t k = 1; k <= 2 * more; ++k) {
            values.push_back(f(r, r.add(shift, r.multiply(unit, balls::whole(k)))));
        }
        const auto with = [&](std::int64_t count) {
            const Ball sum = std::ranges::fold_left(std::views::zip(values, stehfest(count)), Ball{}, [&](const Ball& s, const auto& both) { return r.add(s, r.multiply(std::get<0>(both), balls::whole(std::get<1>(both)))); });
            return real_ball(r.multiply(r.divide(sum, balls::whole(factorial(count))), r.multiply(unit, r.exp(r.multiply(shift, time)))));
        };
        return compared(a, with(m), with(more));
    }, prec).transform(real_part);
}

}  // namespace nimblecas
