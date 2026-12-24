// The Fredholm determinants for nimblecas.random_matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_matrices;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Wide = WideReal;
using Wides = std::vector<Wide>;
constexpr double kPi = std::numbers::pi;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto is_beta(int beta) -> bool { return beta == 1 || beta == 2 || beta == 4; }

// The number of 64-bit words for a result that loses this many bits.
auto words_for(double bits) -> int { return std::clamp(static_cast<int>(std::ceil((bits + 80.0) / 64.0)), 2, Wide::kLimbs); }

// --- Square matrices of up to 512 bits ----------------------------------------------------------

struct WideSquare {
    explicit WideSquare(std::size_t size) : n(size), entries(size * size) {}
    [[nodiscard]] auto row(std::size_t i) -> std::span<Wide> { return std::span{entries}.subspan(i * n, n); }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const Wide> { return std::span{entries}.subspan(i * n, n); }

    std::size_t n;
    Wides entries;
};
auto subtract_multiple(std::span<Wide> target, std::span<const Wide> source, const Wide& factor, int words) -> void {
    std::ranges::transform(target, source, target.begin(), [&](const Wide& a, const Wide& b) { return (a - factor * b).truncated(words); });
}
// det(a) for a positive definite matrix; each right side b becomes a^-1 b.
auto solve_all(WideSquare a, std::span<WideSquare> sides, int words) -> Wide {
    Wide determinant = 1.0;
    const std::size_t n = a.n;
    for (std::size_t k = 0; k < n; ++k) {
        const Wide pivot = a.row(k)[k];
        determinant *= pivot;
        const Wide inverse = (Wide{1.0} / pivot).truncated(words);
        for (Wide& v : a.row(k).subspan(k)) {
            v = (v * inverse).truncated(words);
        }
        for (WideSquare& b : sides) {
            std::ranges::for_each(b.row(k), [&](Wide& v) { v = (v * inverse).truncated(words); });
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const Wide factor = a.row(i)[k];
            subtract_multiple(a.row(i).subspan(k), a.row(k).subspan(k), factor, words);
            for (WideSquare& b : sides) {
                subtract_multiple(b.row(i), b.row(k), factor, words);
            }
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t i = 0; i < k; ++i) {
            for (WideSquare& b : sides) {
                subtract_multiple(b.row(i), b.row(k), a.row(i)[k], words);
            }
        }
    }
    return determinant;
}
auto trace(const WideSquare& a) -> Wide {
    Wide sum;
    for (std::size_t i = 0; i < a.n; ++i) {
        sum += a.row(i)[i];
    }
    return sum;
}
auto trace_of_square(const WideSquare& a) -> Wide {
    Wide sum;
    for (std::size_t i = 0; i < a.n; ++i) {
        for (std::size_t j = 0; j < a.n; ++j) {
            sum += a.row(i)[j] * a.row(j)[i];
        }
    }
    return sum;
}

// --- The function of Airy ------------------------------------------------------------------------

struct WidePair {
    Wide value;
    Wide slope;
};
constexpr int kTaylorTerms = 64;
constexpr double kFirstPoint = -16.0;
constexpr double kLastPoint = 40.0;  // Ai is below 1e-73 beyond it, and counts as 0
constexpr double kPointsPerUnit = 2.0;

// Ai and Ai' at x by the power series at 0. Absolute error below 2^-500 exp(2/3 |x|^(3/2)).
auto airy_series(const Wide& x) -> WidePair {
    static const Wide third = Wide::ratio(1, 3);
    static const Wide at_zero = (wide_pow(3.0, -third - third) * wide_reciprocal_gamma(WideComplex{third + third}).re);
    static const Wide slope_at_zero = -(wide_pow(3.0, -third) * wide_reciprocal_gamma(WideComplex{third}).re);
    const Wide square = x * x;
    // a sum of t_k = c_k x^k with t_k = t_(k-3) x^3 / (k (k - 1)); its derivative has the terms t_(k-3) x^2 / (k - 1).
    const auto solution = [&](double first) {
        Wide term = first == 0.0 ? Wide{1.0} : x;
        WidePair sum{.value = term, .slope = first};
        for (double k = first + 3.0; k < 2000.0; k += 3.0) {
            const Wide derivative = term * square / (k - 1.0);
            term = derivative * x / k;
            sum.value += term;
            sum.slope += derivative;
            if (std::max(term.exponent(), derivative.exponent()) < -560) {
                break;
            }
        }
        return sum;
    };
    const WidePair f = solution(0.0);
    const WidePair g = solution(1.0);
    return {.value = at_zero * f.value + slope_at_zero * g.value, .slope = at_zero * f.slope + slope_at_zero * g.slope};
}
// The coefficients of the Taylor series at each point of a grid: (k + 1)(k + 2) c_(k+2) = x c_k + c_(k-1).
auto airy_table() -> const std::vector<Wides>& {
    static const std::vector<Wides> table = [] {
        std::vector<Wides> out;
        for (double x = kFirstPoint; x <= kLastPoint; x += 1.0 / kPointsPerUnit) {
            const auto [value, slope] = airy_series(x);
            Wides c{value, slope, Wide{0.5 * x} * value};
            for (std::size_t k = 1; k + 2 < kTaylorTerms; ++k) {
                const std::size_t before = k - 1;
                const double divisor = static_cast<double>((k + 1) * (k + 2));
                c.push_back((Wide{x} * c[k] + c[before]) / divisor);
            }
            out.push_back(std::move(c));
        }
        return out;
    }();
    return table;
}
auto wide_airy(const Wide& x, int words) -> WidePair {
    const double place = std::round((x.to_double() - kFirstPoint) * kPointsPerUnit);
    const auto& table = airy_table();
    if (place >= static_cast<double>(table.size())) {
        return {};
    }
    const Wides& c = table[static_cast<std::size_t>(std::max(place, 0.0))];
    const Wide d = (x - Wide{kFirstPoint + place / kPointsPerUnit}).truncated(words);  // at most 1/4, and |c_k| < 2 / sqrt(k!)
    WidePair out;
    for (std::size_t k = std::min(c.size(), static_cast<std::size_t>(12 * words + 12)); k-- > 0;) {
        out.slope = (out.slope * d + out.value).truncated(words);
        out.value = (out.value * d + c[k].truncated(words)).truncated(words);
    }
    return out;
}

// --- The edge ------------------------------------------------------------------------------------
// With B the operator on (0, oo) with the kernel Ai(x + y + u), P = det(1 - B) and Q = det(1 + B), the laws are P for beta = 1,
// P Q for 2 and (P + Q) / 2 at u = sqrt(2) s for 4 (Ferrari and Spohn 2005).

// From the eigenvalues t of B and their derivatives c. Each tail keeps its digits: for beta = 4 through the even part of the
// product of 1 + t less 1, whose terms of the first order cancel.
auto edge_law(int beta, const std::vector<double>& t, const std::vector<double>& c) -> EdgeLaw {
    double even = 0.0;
    double odd = 0.0;
    double even_slope = 0.0;
    double odd_slope = 0.0;
    double logarithm = 0.0;
    double slope = 0.0;
    for (std::size_t i = 0; i < t.size(); ++i) {
        logarithm += beta == 1 ? std::log1p(-t[i]) : std::log1p(-t[i] * t[i]);
        slope -= beta == 1 ? c[i] / (1.0 - t[i]) : 2.0 * t[i] * c[i] / ((1.0 - t[i]) * (1.0 + t[i]));
        const double last_even = even;
        const double last_slope = even_slope;
        even += t[i] * odd;
        even_slope += c[i] * odd + t[i] * odd_slope;
        odd_slope += c[i] * (1.0 + last_even) + t[i] * last_slope;
        odd += t[i] * (1.0 + last_even);
    }
    if (beta == 4) {
        return {.cdf = 1.0 + even, .survival = std::max(-even, 0.0), .density = std::max(even_slope, 0.0)};
    }
    return {.cdf = std::exp(logarithm), .survival = std::max(-std::expm1(logarithm), 0.0), .density = std::max(std::exp(logarithm) * slope, 0.0)};
}
// For u >= -4.
auto edge_of_doubles(int beta, double u) -> Result<EdgeLaw> {
    // The interval ends where Ai is e^-42 times its value at the start.
    const double start = std::max(u, 0.0);
    const double end = std::pow(63.0 + start * std::sqrt(start), 2.0 / 3.0);
    const double half = 0.5 * (end - u);
    return gauss_legendre(40).and_then([&](const GaussRule& rule) {
        const std::size_t n = rule.nodes.size();
        const auto matrix = [&](auto f) {
            RealMatrix m(n, n);
            return try_for_each(std::views::iota(std::size_t{0}, n * n), [&](std::size_t k) {
                       const std::size_t i = k / n;
                       const std::size_t j = k % n;
                       if (j > i) {
                           return Result<void>{};
                       }
                       return f(u + half * (2.0 + rule.nodes[i] + rule.nodes[j])).transform([&](double v) {
                           m(i, j) = half * std::sqrt(rule.weights[i] * rule.weights[j]) * v;
                           m(j, i) = m(i, j);
                       });
                   })
                .transform([&] { return std::move(m); });
        };
        return zip_results(matrix(airy_ai), matrix(airy_ai_prime)).and_then(unpacked([&](const RealMatrix& b, const RealMatrix& derivative) {
            const double unit = std::ranges::fold_left(b.entries(), 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
            if (unit == 0.0) {
                return Result<EdgeLaw>{EdgeLaw{.cdf = 1.0, .survival = 0.0, .density = 0.0}};
            }
            return symmetric_eigen(b.scaled(1.0 / unit)).transform([&](const SymmetricEigen& e) {
                std::vector<double> values = e.values;
                std::ranges::transform(values, values.begin(), [&](double v) { return v * unit; });
                const RealMatrix moved = derivative.times(e.vectors);
                std::vector<double> slopes(n);
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) {
                        slopes[j] += e.vectors(i, j) * moved(i, j);
                    }
                }
                return edge_law(beta, values, slopes);
            });
        }));
    });
}

struct WideLaw {
    Wide value;
    Wide slope;
};
// det(1 - sign B) and its derivative, for -15 <= u < -4.
auto edge_determinant(double u, double sign) -> WideLaw {
    const double x = -u;
    const int words = words_for((x * x * x / 24.0 + 0.24 * x * std::sqrt(x)) / std::numbers::ln2);  // -log P
    const auto n = static_cast<std::size_t>(40.0 - 4.0 * u);
    const auto rule = wide_gauss_legendre(n);
    const Wide half = 0.5 * (14.0 - 2.1 * u);
    Wides roots(n);
    std::ranges::transform(rule->weights, roots.begin(), [&](const Wide& w) { return wide_sqrt(w * half); });
    WideSquare a(n);
    std::vector<WideSquare> sides{WideSquare(n)};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const auto [value, slope] = wide_airy(Wide{u} + half * (Wide{2.0} + rule->nodes[i] + rule->nodes[j]), words);
            const Wide weight = (Wide{sign} * roots[i] * roots[j]).truncated(words);
            a.row(i)[j] = ((i == j ? Wide{1.0} : Wide{}) - weight * value).truncated(words);
            a.row(j)[i] = a.row(i)[j];
            sides.front().row(i)[j] = (weight * slope).truncated(words);
            sides.front().row(j)[i] = sides.front().row(i)[j];
        }
    }
    const Wide value = solve_all(std::move(a), sides, words);
    return {.value = value, .slope = -value * trace(sides.front())};
}
auto edge_of_wides(int beta, double u) -> EdgeLaw {
    const WideLaw p = edge_determinant(u, 1.0);
    const WideLaw q = beta == 1 ? WideLaw{.value = 1.0, .slope = 0.0} : edge_determinant(u, -1.0);
    const Wide cdf = beta == 4 ? (p.value + q.value).scaled(-1) : p.value * q.value;
    const Wide density = beta == 4 ? (p.slope + q.slope).scaled(-1) : p.slope * q.value + p.value * q.slope;
    return {.cdf = cdf.to_double(), .survival = (Wide{1.0} - cdf).to_double(), .density = density.to_double()};
}

// For u < -15 by the solution q of Hastings and McLeod, q^2 = -(log P Q)^(2) and q = -(log Q / P)^(1): with x = -u,
// q = sqrt(x / 2) sum a_k x^(-3k), where 2 a_k = ((3 (k - 1))^2 - 1/4) a_(k-1) - (the products of three earlier ones).
// The constants are those of Deift, Its and Krasovsky (2008) and of Baik, Buckingham and DiFranco (2008).
auto edge_far_below(int beta, double u) -> EdgeLaw {
    const double x = -u;
    if (x > 40.0) {
        return {.cdf = 0.0, .survival = 1.0, .density = 0.0};  // the cdf is below e^-2600
    }
    constexpr std::size_t kTerms = 7;
    std::array<double, kTerms> a{1.0};
    std::array<double, kTerms> square{1.0};  // of the series
    for (std::size_t k = 1; k < kTerms; ++k) {
        const double step = 3.0 * static_cast<double>(k - 1);
        double cross = 0.0;  // of the square, without 2 a_k
        double cube = 0.0;   // without 3 a_k
        for (std::size_t j = 1; j < k; ++j) {
            const std::size_t rest = k - j;
            cross += a[j] * a[rest];
            cube += square[j] * a[rest];
        }
        const std::size_t last = k - 1;
        a[k] = 0.5 * ((step * step - 0.25) * a[last] - cube - cross);
        square[k] = 2.0 * a[k] + cross;
    }
    constexpr double kZetaSlope = -0.16542114370045092921;  // of the zeta function at -1
    const double cubed = x * x * x;
    double product = std::numbers::ln2 / 24.0 + kZetaSlope - cubed / 12.0 - 0.125 * std::log(x);  // log P Q
    double product_slope = -0.25 * x * x - 0.125 / x;                                            // with respect to x
    double quotient = 0.0;                                                                       // log Q / P
    double power = 1.0;
    double root = 0.0;  // q
    for (std::size_t k = 0; k < kTerms; ++k) {
        const double order = 3.0 * static_cast<double>(k);
        if (k >= 2) {
            product -= 0.5 * square[k] * cubed * power / ((2.0 - order) * (3.0 - order));
            product_slope -= 0.5 * square[k] * x * x * power / (2.0 - order);
        }
        const double term = a[k] * std::sqrt(0.5 * x) * power;
        root += term;
        quotient += term * x / (1.5 - order);
        power /= cubed;
    }
    quotient += 0.5 * std::numbers::ln2;
    const double p = std::exp(0.5 * (product - quotient));
    const double q = std::exp(0.5 * (product + quotient));
    const double p_slope = 0.5 * p * (root - product_slope);
    const double q_slope = -0.5 * q * (root + product_slope);
    const double cdf = beta == 1 ? p : beta == 2 ? std::exp(product) : 0.5 * (p + q);
    return {.cdf = cdf, .survival = 1.0 - cdf, .density = beta == 1 ? p_slope : beta == 2 ? -cdf * product_slope : 0.5 * (p_slope + q_slope)};
}

// --- The bulk --------------------------------------------------------------------------------------
// D+ and D- are the determinants of the even and of the odd part of the kernel sin(pi (x - y)) / (pi (x - y)) on an interval of
// the length s. No level lies in it with the probability D+ for beta = 1, D+ D- for 2, and (D+ + D-) / 2 at 2 s for 4 (Mehta).

struct WideJet {
    Wide value;
    Wide first;
    Wide second;
};
auto times(const WideJet& a, const WideJet& b) -> WideJet {
    return {.value = a.value * b.value, .first = a.first * b.value + a.value * b.first, .second = a.second * b.value + (a.first * b.first).scaled(1) + a.value * b.second};
}
// On (0, 1) the kernel is (sin(pi s a) / (pi a) + sign sin(pi s b) / (pi b)) / 2 with a = (x - y) / 2 and b = (x + y) / 2.
auto bulk_determinant(double s, double sign) -> WideJet {
    // -log D+- is about (pi s)^2 / 16 + pi s / 4, and the density is of the order s^4 or larger for a small s.
    const double angle = kPi * s;
    const int words = words_for((angle * angle / 16.0 + angle / 4.0) / std::numbers::ln2 + 6.0 * std::max(-std::log2(s), 0.0));
    const auto n = static_cast<std::size_t>(24.0 + 5.0 * s);
    const auto rule = wide_gauss_legendre(n);
    Wides nodes(n);
    Wides roots(n);
    std::vector<WideSinCos> angles(n);
    for (std::size_t i = 0; i < n; ++i) {
        nodes[i] = (Wide{1.0} + rule->nodes[i]).scaled(-1);
        roots[i] = wide_sqrt(rule->weights[i].scaled(-1));
        angles[i] = wide_sincos_pi((Wide{s} * nodes[i]).scaled(-1));
    }
    WideSquare a(n);
    std::vector<WideSquare> sides(2, WideSquare(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const Wide sc = angles[i].sin * angles[j].cos;
            const Wide cs = angles[i].cos * angles[j].sin;
            const Wide cc = angles[i].cos * angles[j].cos;
            const Wide ss = angles[i].sin * angles[j].sin;
            const Wide difference = wide_pi() * (nodes[i] - nodes[j]).scaled(-1);
            const Wide sum = wide_pi() * (nodes[i] + nodes[j]).scaled(-1);
            const Wide weight = (roots[i] * roots[j]).scaled(-1);
            const Wide kernel = (i == j ? Wide{s} : (sc - cs) / difference) + Wide{sign} * (sc + cs) / sum;
            const Wide first = cc + ss + Wide{sign} * (cc - ss);
            const Wide second = -(difference * (sc - cs)) - Wide{sign} * sum * (sc + cs);
            a.row(i)[j] = ((i == j ? Wide{1.0} : Wide{}) - weight * kernel).truncated(words);
            a.row(j)[i] = a.row(i)[j];
            sides.front().row(i)[j] = (weight * first).truncated(words);
            sides.front().row(j)[i] = sides.front().row(i)[j];
            sides.back().row(i)[j] = (weight * second).truncated(words);
            sides.back().row(j)[i] = sides.back().row(i)[j];
        }
    }
    const Wide value = solve_all(std::move(a), sides, words);
    const Wide slope = -trace(sides.front());  // of the logarithm
    const Wide curvature = -trace(sides.back()) - trace_of_square(sides.front());
    return {.value = value, .first = value * slope, .second = value * (curvature + slope * slope)};
}

}  // namespace

auto tracy_widom_law(int beta, double s) -> Result<EdgeLaw> {
    if (!is_beta(beta) || !std::isfinite(s)) {
        return fail<EdgeLaw>();
    }
    const double scale = beta == 4 ? std::numbers::sqrt2 : 1.0;
    const double u = scale * std::clamp(s, -100.0, 200.0);  // beyond these the law is 0 and 1
    const Result<EdgeLaw> law = u >= -4.0 ? edge_of_doubles(beta, u) : Result<EdgeLaw>{u >= -15.0 ? edge_of_wides(beta, u) : edge_far_below(beta, u)};
    return law.transform([&](EdgeLaw e) {
        e.density *= scale;
        return e;
    });
}

auto tracy_widom_quantile(int beta, double p) -> Result<double> {
    if (!is_beta(beta) || !(p > 0.0 && p < 1.0)) {
        return fail<double>();
    }
    // The steps of Newton for the logarithm of the smaller tail, which is concave, inside a bracket that shrinks.
    struct Search {
        double low = -40.0;
        double high = 120.0;
        double at = -1.5;
        int steps = 0;
        bool found = false;
    };
    const bool lower = p < 0.5;
    const double goal = std::log(lower ? p : 1.0 - p);
    return try_while(Search{}, [](const Search& s) { return !s.found && s.steps < 200; },
                     [&](Search s) {
                         return tracy_widom_law(beta, s.at).transform([&](const EdgeLaw& e) {
                             const double tail = lower ? e.cdf : e.survival;
                             const double excess = std::log(tail) - goal;
                             ((excess < 0.0) == lower ? s.low : s.high) = s.at;
                             const double newton = s.at - (lower ? 1.0 : -1.0) * excess * tail / e.density;
                             const double next = newton > s.low && newton < s.high ? newton : 0.5 * (s.low + s.high);
                             s.found = excess == 0.0 || std::abs(next - s.at) <= 1e-14 * std::max(1.0, std::abs(s.at));
                             s.at = excess == 0.0 ? s.at : next;
                             ++s.steps;
                             return s;
                         });
                     })
        .transform([](const Search& s) { return s.at; });
}

auto level_spacing_law(int beta, double s) -> Result<SpacingLaw> {
    if (!is_beta(beta) || !std::isfinite(s) || s < 0.0) {
        return fail<SpacingLaw>();
    }
    if (s > (beta == 4 ? 5.0 : 10.0)) {
        return fail<SpacingLaw>(MathError::not_implemented);
    }
    if (s < 1e-8) {
        // The first terms; the next ones are smaller by s^2.
        const double z = kPi * s;
        const double density = beta == 1 ? kPi * z / 6.0 : beta == 2 ? z * z / 3.0 : 16.0 * z * z * z * z / 135.0;
        return SpacingLaw{.gap = 1.0 - s, .cdf = density * s / (beta + 1.0), .density = density};
    }
    const double length = beta == 4 ? 2.0 * s : s;
    const WideJet even = bulk_determinant(length, 1.0);
    const WideJet odd = beta == 1 ? WideJet{.value = 1.0, .first = 0.0, .second = 0.0} : bulk_determinant(length, -1.0);
    const WideJet gap = beta == 4 ? WideJet{.value = (even.value + odd.value).scaled(-1), .first = even.first + odd.first, .second = (even.second + odd.second).scaled(1)} : times(even, odd);
    return SpacingLaw{.gap = gap.value.to_double(), .cdf = (Wide{1.0} + gap.first).to_double(), .density = gap.second.to_double()};
}

}  // namespace nimblecas
