// The numerics that the families share: tails on the logarithmic scale, incomplete gamma and beta
// functions, sums and integrals of a single peak, and a root finder.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.special has the incomplete gamma and beta functions too, but it returns 1 minus the small
// tail on one side, underflows below 1e-308, and stops at 500 terms, which large parameters exceed.

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {

constexpr int kMaxTerms = 3'000'000;  // enough for shapes of 1e9 at their mean
constexpr double kNegligible = 42.0;  // e^-42 is far below the rounding of a sum

auto away_from_zero(double v) -> double { return std::abs(v) < 1e-300 ? 1e-300 : v; }

// log gamma(a + 1) - log(sqrt(2 pi a) (a / e)^a), the error of Stirling's formula.
auto stirling_error(double a) -> double {
    if (a < 15.0) {
        return std::lgamma(a + 1.0) - (a + 0.5) * std::log(a) + a - kLogRoot2Pi;
    }
    const double r = 1.0 / (a * a);
    return (1.0 / 12.0 - r * (1.0 / 360.0 - r * (1.0 / 1260.0 - r * (1.0 / 1680.0 - r / 1188.0)))) / a;
}

// a log(a / m) + m - a, where d = a - m is known better than the difference of the rounded numbers.
auto deviance(double a, double m, double log_m, double d) -> double {
    if (std::abs(d) >= 0.1 * (a + m)) {
        return a * (std::log(a) - log_m) - d;
    }
    const double v = d / (a + m);
    double sum = d * v;
    double power = 2.0 * a * v;
    for (int j = 3; j < 100; j += 2) {
        power *= v * v;
        const double next = sum + power / j;
        if (next == sum) {
            break;
        }
        sum = next;
    }
    return sum;
}

// Order-preserving map of the doubles to integers: neighbours differ by 1.
auto to_key(double x) -> std::int64_t {
    const auto bits = std::bit_cast<std::int64_t>(x);
    return bits >= 0 ? bits : std::numeric_limits<std::int64_t>::min() - bits;
}
auto from_key(std::int64_t k) -> double {
    return std::bit_cast<double>(k >= 0 ? k : std::numeric_limits<std::int64_t>::min() - k);
}
}  // namespace

auto middle(double a, double b) -> double {
    return from_key(std::midpoint(to_key(a), to_key(b)));
}

auto Accumulator::add(double v) -> void {
    const double next = sum_ + v;
    rest_ += std::abs(sum_) >= std::abs(v) ? (sum_ - next) + v : (v - next) + sum_;
    sum_ = next;
}

auto log1m_exp(double u) -> double {
    return u > -std::numbers::ln2 ? std::log(-std::expm1(u)) : std::log1p(-std::exp(u));
}
auto log_add(double u, double v) -> double {
    const double high = std::max(u, v);
    return std::isinf(high) ? high : high + std::log1p(std::exp(std::min(u, v) - high));
}
auto log_subtract(double u, double v) -> double {
    return u <= v ? -kInf : u + log1m_exp(v - u);
}

auto from_log_lower(double log_p) -> Tails {
    const double u = std::min(log_p, 0.0);
    return {std::exp(u), -std::expm1(u), u, log1m_exp(u)};
}
auto from_log_upper(double log_q) -> Tails { return swapped(from_log_lower(log_q)); }
auto from_lower(double p) -> Tails {
    const double v = std::clamp(p, 0.0, 1.0);
    return {v, 1.0 - v, std::log(v), std::log1p(-v)};
}
auto from_upper(double q) -> Tails { return swapped(from_lower(q)); }
auto from_log_hazard(double log_h) -> Tails {
    const double h = std::exp(log_h);
    // For tiny h the lower tail is h itself, which may be below the smallest double.
    return {-std::expm1(-h), std::exp(-h), h < 1e-8 ? log_h - 0.5 * h : log1m_exp(-h), -h};
}
auto swapped(const Tails& t) -> Tails { return {t.upper, t.lower, t.log_upper, t.log_lower}; }

auto log_beta(double a, double b) -> double {
    const double n = a + b;
    // a log(a / n) + b log(b / n), with each logarithm taken near 1 where it is small.
    const auto part = [n](double u, double v) { return u > v ? -u * std::log1p(v / u) : u * std::log(u / n); };
    return stirling_error(a) + stirling_error(b) - stirling_error(n) + part(a, b) + part(b, a) +
           kLogRoot2Pi - 0.5 * (std::log(a) + std::log(b) - std::log(n));
}
auto log_gamma_ratio(double a, double n) -> double {
    return stirling_error(a + n) - stirling_error(a) + (a - 0.5) * std::log1p(n / a) + n * std::log(a + n) - n;
}

auto log_poisson_term(double a, double x, double log_x) -> double {
    return a == 0.0 ? -x
                    : -stirling_error(a) - deviance(a, x, log_x, a - x) - kLogRoot2Pi - 0.5 * std::log(a);
}

auto log_binomial_term(double a, double b, const UnitPoint& at) -> double {
    if (a == 0.0 || b == 0.0) {
        return a == b ? 0.0 : (a == 0.0 ? b * at.log_y : a * at.log_x);
    }
    const double n = a + b;
    const double log_n = std::log(n);
    const double d = a * at.y - b * at.x;
    return stirling_error(n) - stirling_error(a) - stirling_error(b) -
           deviance(a, n * at.x, log_n + at.log_x, d) - deviance(b, n * at.y, log_n + at.log_y, -d) -
           kLogRoot2Pi + 0.5 * (log_n - std::log(a) - std::log(b));
}

auto gamma_tails(double a, double x, double log_x) -> Result<Tails> {
    const double front = log_poisson_term(a, x, log_x);
    if (x < a + 1.0) {
        double term = 1.0;
        double sum = 1.0;
        for (int i = 1; i <= kMaxTerms; ++i) {
            term *= x / (a + i);
            sum += term;
            if (term <= 1e-17 * sum) {
                return from_log_lower(front + std::log(sum));
            }
        }
        return make_error<Tails>(MathError::not_converged);
    }
    // Lentz's method for the continued fraction of the upper function.
    double b = x + 1.0 - a;
    double c = 1e300;
    double d = 1.0 / b;
    double h = d;
    for (int i = 1; i <= kMaxTerms; ++i) {
        const double k = i;
        const double numerator = k * (a - k);
        b += 2.0;
        d = 1.0 / away_from_zero(numerator * d + b);
        c = away_from_zero(b + numerator / c);
        const double step = d * c;
        h *= step;
        if (std::abs(step - 1.0) <= 2.0 * std::numeric_limits<double>::epsilon()) {
            return from_log_upper(front + std::log(a * h));
        }
    }
    return make_error<Tails>(MathError::not_converged);
}

auto beta_fraction(double a, double b, double x) -> Result<double> {
    double c = 1.0;
    double d = 1.0 / away_from_zero(1.0 - (a + b) * x / (a + 1.0));
    double h = d;
    for (int i = 1; i <= kMaxTerms; ++i) {
        const double m = i;
        const double even = m * (b - m) * x / ((a - 1.0 + 2.0 * m) * (a + 2.0 * m));
        d = 1.0 / away_from_zero(1.0 + even * d);
        c = away_from_zero(1.0 + even / c);
        h *= d * c;
        const double odd = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 1.0 + 2.0 * m));
        d = 1.0 / away_from_zero(1.0 + odd * d);
        c = away_from_zero(1.0 + odd / c);
        const double step = d * c;
        h *= step;
        if (std::abs(step - 1.0) <= 2.0 * std::numeric_limits<double>::epsilon()) {
            return h;
        }
    }
    return make_error<double>(MathError::not_converged);
}

auto beta_tails(double a, double b, const UnitPoint& at) -> Result<Tails> {
    if (at.x > (a + 1.0) / (a + b + 2.0)) {
        // The fraction converges fast for the other tail.
        return beta_tails(b, a, {.x = at.y, .y = at.x, .log_x = at.log_y, .log_y = at.log_x}).transform(swapped);
    }
    const double front = log_binomial_term(a, b, at) - std::log1p(a / b);
    return beta_fraction(a, b, at.x).transform([front](double f) { return from_log_lower(front + std::log(f)); });
}

auto log_normal_tail(double z) -> double {
    if (z < 35.0) {
        return z < -1.0 ? std::log1p(-0.5 * std::erfc(-z / std::numbers::sqrt2))
                        : std::log(0.5 * std::erfc(z / std::numbers::sqrt2));
    }
    const double r = 1.0 / (z * z);  // the asymptotic series; the next term is below 1e-17
    const double series = 1.0 - r * (1.0 - r * (3.0 - r * (15.0 - r * (105.0 - r * 945.0))));
    return -0.5 * z * z - kLogRoot2Pi - std::log(z) + std::log(series);
}
auto normal_tails(double z) -> Tails {
    if (z < 0.0) {
        return swapped(normal_tails(-z));
    }
    return z < 35.0 ? from_upper(0.5 * std::erfc(z / std::numbers::sqrt2)) : from_log_upper(log_normal_tail(z));
}

namespace {

// Climbs to the maximum of a function with one peak, in steps of at least `finest`.
auto climb(const LogTerm& f, double at, double step, double finest) -> double {
    double best = f(at);
    while (step >= finest) {
        const double up = f(at + step);
        const double down = up > best ? -kInf : f(at - step);
        if (up > best || down > best) {
            at += up > best ? step : -step;
            best = std::max(up, down);
            step *= 2.0;
        } else {
            step *= 0.5;
        }
    }
    return at;
}

}  // namespace

auto log_peak_sum(const LogTerm& f, double lo, double hi, double guess) -> Result<double> {
    const LogTerm inside = [&](double j) { return j < lo || j > hi ? -kInf : f(j); };
    const double top = climb(inside, std::clamp(std::floor(guess), lo, hi), 1.0, 1.0);
    const double peak = inside(top);
    if (peak == -kInf) {
        return peak;
    }
    Accumulator sum;
    for (const double direction : {1.0, -1.0}) {
        double j = direction > 0.0 ? top : top - 1.0;
        for (int count = 0;; ++count, j += direction) {
            const double drop = inside(j) - peak;
            if (std::isnan(drop)) {
                return make_error<double>(MathError::not_converged);
            }
            if (!(drop > -kNegligible)) {
                break;
            }
            if (count == kMaxTerms) {
                return make_error<double>(MathError::not_converged);
            }
            sum.add(std::exp(drop));
        }
    }
    return peak + std::log(sum.total());
}

auto noncentral_chi_squared_tails(double degrees, double noncentrality, double x) -> Result<Tails> {
    // A Poisson(h) mixture of gamma(a + j) tails. All terms are positive, so adding up the smaller tail
    // directly keeps its relative accuracy. With g_j = y^(a+j) e^-y / gamma(a + j + 1) the gamma tails
    // obey P_j = P_(j+1) + g_j and Q_(j+1) = Q_j + g_j, which is stable downwards for P and upwards for Q.
    const double h = 0.5 * noncentrality;
    const double a = 0.5 * degrees;
    const double y = 0.5 * x;
    const double log_y = std::log(y);
    const bool lower = y < a + h;
    if (!lower && std::sqrt(y) - std::sqrt(a + h) > 2e4) {
        return from_upper(0.0);  // below exp(-4e8)
    }
    if (y * (1.0 + h) < 1e-17) {
        return gamma_tails(a, y, log_y).transform([h](const Tails& t) { return from_log_lower(t.log_lower - h); });
    }
    // The weights are below e^-45 of the largest beyond this distance from h.
    const double reach = 10.0 * std::sqrt(h) + 50.0;
    double j = std::floor(lower ? h + reach : std::max(0.0, h - reach));
    const double front = log_poisson_term(a + j, y, log_y);
    return gamma_tails(a + j, y, log_y).and_then([&](const Tails& first) -> Result<Tails> {
        double ratio = std::exp((lower ? first.log_lower : first.log_upper) - front);  // tail_j / g_j
        double weight = 1.0;                                                            // w_j g_j, scaled
        double scale = log_poisson_term(j, h, std::log(h)) + front;
        double sum = 0.0;
        for (int i = 0; i < kMaxTerms; ++i) {
            const double term = weight * ratio;
            sum += term;
            const bool past_peak = lower ? j < h : j > h;
            if ((lower && j == 0.0) || (past_peak && term * (h + 1.0) < 1e-20 * sum)) {
                const double total = std::log(sum) + scale;
                return lower ? from_log_lower(total) : from_log_upper(total);
            }
            if (lower) {
                weight *= j / h * ((a + j) / y);
                ratio = 1.0 + ratio * y / (a + j);
                j -= 1.0;
            } else {
                j += 1.0;
                weight *= h / j * (y / (a + j));
                ratio = (ratio + 1.0) * (a + j) / y;
            }
            if (weight > 1e200 || sum > 1e200) {
                weight *= 1e-200;
                sum *= 1e-200;
                scale += 200.0 * std::numbers::ln10;
            }
        }
        return make_error<Tails>(MathError::not_converged);
    });
}

auto log_peak_integral(const LogTerm& f, double guess) -> Result<double> {
    const double top = climb(f, guess, 0.5, 1e-4);
    const double peak = f(top);
    double width = 1.0;  // to where the integrand has dropped by a factor of e on either side
    while (width > 1e-9 && std::min(f(top + width), f(top - width)) < peak - 1.0) {
        width *= 0.5;
    }
    // With u = top + width sinh(w) a slow exponential tail costs few points too, and the trapezoidal
    // rule in w converges exponentially for an analytic function that decays at both ends.
    const auto points = [&](double first, double h) {
        Accumulator sum;
        for (const double direction : {1.0, -1.0}) {
            for (int i = direction > 0.0 || first != 0.0 ? 0 : 1; i < 1'000'000; ++i) {
                const double w = first + i * h;
                const double drop = f(top + direction * width * std::sinh(w)) - peak;
                if (!(drop > -kNegligible)) {
                    break;
                }
                sum.add(std::exp(drop) * std::cosh(w));
            }
        }
        return sum.total();
    };
    double h = 0.5;
    double total = points(0.0, h);
    for (int halving = 0; halving < 12; ++halving) {
        const double refined = total + points(0.5 * h, h);
        // Halving the step about squares the relative error, so this one is below 1e-14.
        const bool settled = std::abs(refined - 2.0 * total) <= 1e-8 * refined;
        total = refined;
        h *= 0.5;
        if (settled) {
            return peak + std::log(h * width * total);
        }
    }
    return make_error<double>(MathError::not_converged);
}

auto bracketed_root(const std::function<Result<double>(double)>& f, double lo, double hi) -> Result<double> {
    // x1 is the newest point, x2 the other end of the bracket, x3 the point dropped last.
    double x1 = hi;
    double x2 = lo;
    double x3 = hi;
    double f1 = kInf;
    double f2 = -kInf;
    double f3 = kInf;
    double t = 0.5;
    for (int i = 0; i < 400; ++i) {
        const bool near = x1 * x2 > 0.0 && std::abs(x1) < 2.0 * std::abs(x2) && std::abs(x2) < 2.0 * std::abs(x1);
        // Far apart, halve the number of doubles between the ends: that finds any scale quickly.
        double x = near || t != 0.5 ? x1 + t * (x2 - x1) : middle(x1, x2);
        if (x == x1 || x == x2) {
            x = middle(x1, x2);
        }
        const auto value = f(x);
        if (!value) {
            return value;
        }
        const double fx = *value;
        if ((fx < 0.0) == (f1 < 0.0)) {
            x3 = x1;
            f3 = f1;
        } else {
            x3 = x2;
            f3 = f2;
            x2 = x1;
            f2 = f1;
        }
        x1 = x;
        f1 = fx;
        const double upper_end = f1 < 0.0 ? x2 : x1;
        const double nearest = std::abs(f1) < std::abs(f2) ? x1 : x2;
        const double room = std::abs(x2 - x1);
        const double tolerance = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(nearest) +
                                 std::numeric_limits<double>::denorm_min();
        if (fx == 0.0) {
            return x1;
        }
        if (room <= tolerance || std::abs(to_key(x1) - to_key(x2)) <= 2) {
            return upper_end;
        }
        const double xi = (x1 - x2) / (x3 - x2);
        const double phi = (f1 - f2) / (f3 - f2);
        t = 0.5;
        if (phi * phi < xi && (1.0 - phi) * (1.0 - phi) < 1.0 - xi) {
            t = f1 / (f2 - f1) * f3 / (f2 - f3) + (x3 - x1) / (x2 - x1) * f1 / (f3 - f1) * f2 / (f3 - f2);
            const double least = std::min(0.5, 0.75 * tolerance / room);
            t = std::isfinite(t) ? std::clamp(t, least, 1.0 - least) : 0.5;
        }
    }
    return make_error<double>(MathError::not_converged);
}

auto draw_level(Rng& rng) -> Level {
    const std::uint64_t bits = rng.next_u64();
    return {.p = std::ldexp(static_cast<double>(bits >> 12U) + 0.5, -53), .upper = (bits & 1U) != 0U};
}
auto draw_normal(Rng& rng) -> double {
    const Level level = draw_level(rng);
    // The levels are at least 2^-54, where the quantile function has a value.
    const double z = normal_quantile(level.p).value_or(0.0);
    return level.upper ? -z : z;
}
auto draw_log_gamma(Rng& rng, double a) -> double {
    if (a < 1.0) {
        const double u = draw_level(rng).p * 2.0;
        return draw_log_gamma(rng, a + 1.0) + std::log(u) / a;
    }
    // G. Marsaglia and W. W. Tsang, A simple method for generating gamma variables, 2000.
    const double d = a - 1.0 / 3.0;
    const double c = 1.0 / std::sqrt(9.0 * d);
    while (true) {
        const double z = draw_normal(rng);
        const double u = draw_level(rng).p * 2.0;
        const double root = 1.0 + c * z;
        if (root > 0.0) {
            const double v = root * root * root;
            if (std::log(u) < 0.5 * z * z + d - d * v + d * std::log(v)) {
                return std::log(d * v);
            }
        }
    }
}

auto NamedLaw::describe() const -> std::string { return call_text(name_, parameters_); }

auto from_shape_numbers(std::size_t n, double variance, double skewness, double excess) -> Moment {
    switch (n) {
        case 2: return finite_result(variance);
        case 3: return finite_result(skewness * variance * std::sqrt(variance));
        case 4: return finite_result((3.0 + excess) * variance * variance);
        default: return std::nullopt;
    }
}

auto finite_value(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::domain_error);
}
auto positive(double v) -> Result<double> {
    return std::isfinite(v) && v > 0.0 ? Result<double>{v} : make_error<double>(MathError::domain_error);
}
auto shape(double v, double lowest, double highest) -> Result<double> {
    return positive(v).and_then([=](double s) {
        return s >= lowest && s <= highest ? Result<double>{s} : make_error<double>(MathError::not_implemented);
    });
}
auto finite_result(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}
auto call_text(std::string_view name, std::span<const double> parameters) -> std::string {
    std::string text;
    for (const double p : parameters) {
        text += std::format("{}{}", text.empty() ? "" : ", ", p);
    }
    return std::format("{}({})", name, text);
}

}  // namespace nimblecas
