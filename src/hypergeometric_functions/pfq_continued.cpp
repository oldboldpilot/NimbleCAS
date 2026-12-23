// pFq with p = q + 1 outside of the disk where its series is summed: by its differential equation, by 16.8.8 for large
// |z|, and at z = 1 by the asymptotic form of the terms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypergeometric_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Row = std::vector<WideComplex>;

constexpr int kMostSteps = 120;
constexpr std::size_t kMostUpper = 12;
constexpr std::int64_t kStepRound = 490;

auto constant(double v) -> WideComplex { return WideComplex{v}; }
auto times(const WideComplex& v, double x) -> WideComplex {
    const WideReal r{x};
    return {v.re * r, v.im * r};
}

// The coefficients of (x + r_1) (x + r_2) .. in the products x (x - 1) .. (x - k + 1), which stand for z^k d^k / dz^k
// when x is z d / dz.
auto factorial_powers(const Row& roots) -> Row {
    Row c{constant(1.0)};
    for (const WideComplex& r : roots) {
        Row next(c.size() + 1);
        for (const auto& [k, v] : c | std::views::enumerate) {
            auto at = next.begin() + k;
            *at += v * (r + constant(static_cast<double>(k)));
            *std::next(at) += v;
        }
        c = std::move(next);
    }
    return c;
}

// sum_k C_k(z) w^(k) = 0 with C_k = below_k z^k - above_k z^(k + 1), which is
// z d/dz prod (z d/dz + b_j - 1) w = z prod (z d/dz + a_j) w.
struct Equation {
    Row below;
    Row above;
    [[nodiscard]] auto order() const -> std::size_t { return below.size() - 1; }
};

// w at a point: w^(k) h^k / k! for k below the order, and log2 of the errors.
struct State {
    Row values;
    std::vector<double> errors;
};

// The recurrence w_(n + m) = -sum_l w_x sum_k factor_(l, k) x (x - 1) .. (x - k + 1) / (lead (n + m) .. (n + 1)) with
// x = n + m - 1 - l, for z = at + h t. The factors are divided by -lead.
struct Recurrence {
    std::vector<Row> factors;
};

auto recurrence(const Equation& e, const WideComplex& at, const WideComplex& h) -> Recurrence {
    const std::size_t m = e.order();
    Row at_powers{constant(1.0)};
    Row h_powers{constant(1.0)};
    for (std::size_t k = 0; k <= m; ++k) {
        at_powers.push_back(at_powers.back() * at);
        h_powers.push_back(h_powers.back() * h);
    }
    WideComplex lead;
    Recurrence out{std::vector<Row>(m + 1, Row(m + 1))};
    for (const auto& [k, under, over] : std::views::zip(std::views::iota(0uz, m + 1), e.below, e.above)) {
        // The coefficients of t^i in C_k(at + h t) h^(m - k).
        double under_binomial = 1.0;
        double over_binomial = 1.0;
        for (const std::size_t i : std::views::iota(0uz, k + 2)) {
            const std::size_t left = k + 1 - i;
            const std::size_t scale = m - k + i;
            WideComplex c = times(over * at_powers.at(left), -over_binomial);
            if (i <= k) {
                const std::size_t fewer = k - i;
                c += times(under * at_powers.at(fewer), under_binomial);
                under_binomial = under_binomial * static_cast<double>(fewer) / static_cast<double>(i + 1);
            }
            over_binomial = over_binomial * static_cast<double>(left) / static_cast<double>(i + 1);
            c = c * h_powers.at(scale);
            if (k == m && i == 0) {
                lead = c;
            } else {
                const std::size_t lag = m + i - k - 1;
                out.factors.at(lag).at(k) = c;
            }
        }
    }
    const WideComplex inverse = constant(-1.0) / lead;
    for (Row& row : out.factors) {
        for (WideComplex& c : row) {
            c = c * inverse;
        }
    }
    return out;
}

// A solution: its state at t = 1, and the exponents of the largest terms of it.
struct Solution {
    Row values;
    std::vector<std::int64_t> largest;
    std::deque<WideComplex> recent;  // the last coefficients, the newest first
};

// The solutions with the states (1, 0, ..), (0, 1, 0, ..), .. at t = 0.
auto solutions(const Recurrence& r, std::size_t m) -> std::optional<std::vector<Solution>> {
    constexpr int kMostStepTerms = 3000;
    std::vector<Solution> all(m, Solution{Row(m), std::vector<std::int64_t>(m, WideBall::kExact), {}});
    // The binomial coefficients of n over 0, .., m - 1.
    const auto binomials = [m](double n) {
        std::vector<double> out{1.0};
        for (const std::size_t j : std::views::iota(1uz, m)) {
            out.push_back(out.back() * (n - static_cast<double>(j - 1)) / static_cast<double>(j));
        }
        return out;
    };
    const auto add = [](Solution& s, WideComplex w, const std::vector<double>& weights) {
        bool tiny = true;
        for (auto&& [weight, value, largest] : std::views::zip(weights, s.values, s.largest)) {
            const WideComplex term = times(w, weight);
            value += term;
            largest = term.is_zero() ? largest : std::max(largest, term.exponent());
            tiny = tiny && (term.is_zero() || term.exponent() < largest - 530);
        }
        s.recent.push_front(std::move(w));
        return tiny;
    };
    for (const std::size_t n : std::views::iota(0uz, m)) {
        const auto weights = binomials(static_cast<double>(n));
        for (auto&& [j, s] : std::views::zip(std::views::iota(0uz, m), all)) {
            add(s, constant(j == n ? 1.0 : 0.0), weights);
        }
    }
    const auto order = static_cast<double>(m);
    int small = 0;
    for (int n = 0; n < kMostStepTerms; ++n) {
        WideReal under{1.0};
        for (const int k : std::views::iota(1, static_cast<int>(m) + 1)) {
            under *= WideReal{static_cast<double>(n) + k};
        }
        const WideReal inverse = WideReal{1.0} / under;
        Row weights_of_lags;
        for (const auto& [lag, factors] : std::views::zip(std::views::iota(0uz, r.factors.size()), r.factors)) {
            const double x = n + order - 1.0 - static_cast<double>(lag);
            WideComplex inner;
            for (const auto& [k, c] : std::views::zip(std::views::iota(0uz, factors.size()), factors) | std::views::reverse) {
                inner = times(inner, x - static_cast<double>(k)) + c;
            }
            weights_of_lags.push_back({inner.re * inverse, inner.im * inverse});
        }
        const auto weights = binomials(n + order);
        bool tiny = true;
        for (Solution& s : all) {
            WideComplex next;
            for (const auto& [w, factor] : std::views::zip(s.recent, weights_of_lags)) {
                next += w * factor;
            }
            if (!next.defined()) {
                return std::nullopt;
            }
            tiny = add(s, std::move(next), weights) && tiny;
            if (s.recent.size() > r.factors.size()) {
                s.recent.pop_back();
            }
        }
        small = tiny ? small + 1 : 0;
        if (std::cmp_greater(small, 2 * m + 2)) {
            return all;
        }
    }
    return std::nullopt;
}

auto log_sum(double a, double b) -> double { return std::max(a, b) + std::log2(1.0 + std::exp2(-std::abs(a - b))); }

// From `at` along a straight line, which does not meet 0 and 1, to z. The state is for h = 1.
auto walked(const Equation& e, WideComplex at, State now, const WideComplex& z) -> WideBall {
    const std::size_t m = e.order();
    WideComplex unit = constant(1.0);
    for (int step = 0; step < kMostSteps; ++step) {
        const WideComplex rest = z - at;
        if (rest.is_zero()) {
            return WideBall{now.values.front(), static_cast<std::int64_t>(std::ceil(now.errors.front())) + 2};
        }
        // Half of the way to the next singular point.
        const WideReal to_zero = wide_abs(at);
        const WideReal to_one = wide_abs(at - constant(1.0));
        const WideReal reach = (to_zero < to_one ? to_zero : to_one).scaled(-1);
        const WideReal length = wide_abs(rest);
        const bool last = !(reach < length);
        const WideComplex h = last ? rest : rest * WideComplex{reach / length};
        const WideComplex change = h / unit;
        const double change_size = static_cast<double>(change.exponent()) + 0.5;
        WideComplex power = constant(1.0);
        for (auto&& [k, value, error] : std::views::zip(std::views::iota(0uz, m), now.values, now.errors)) {
            value = value * power;
            error += static_cast<double>(k) * change_size;
            power = power * change;
        }
        unit = h;
        const Recurrence r = recurrence(e, at, h);
        State next{Row(m), std::vector<double>(m, -1e18)};
        const auto basis = solutions(r, m);
        if (!basis) {
            return WideBall{MathError::not_implemented};
        }
        for (const auto& [end, value, error] : std::views::zip(*basis, now.values, now.errors)) {
            const double size = value.is_zero() ? -1e18 : static_cast<double>(value.exponent());
            const double start_error = std::max(error, size - static_cast<double>(kStepRound));
            for (auto&& [to, to_error, v, largest] : std::views::zip(next.values, next.errors, end.values, end.largest)) {
                to += value * v;
                to_error = log_sum(to_error, static_cast<double>(v.exponent()) + 0.5 + start_error);
                to_error = log_sum(to_error, static_cast<double>(largest) + size - static_cast<double>(kStepRound));
            }
        }
        now = std::move(next);
        at = last ? z : at + h;
    }
    return WideBall{MathError::not_implemented};
}

auto by_equation(const Row& a, const Row& b, const WideComplex& z) -> WideBall {
    Row lowered{WideComplex{}};
    std::ranges::transform(b, std::back_inserter(lowered), [](const WideComplex& v) { return v - constant(1.0); });
    const Equation e{factorial_powers(lowered), factorial_powers(a)};
    // On the ray to z when that keeps away from 1, otherwise from +-i/2. The values on the cut are those from below.
    const WideReal size = wide_abs(z);
    const bool ray = !(size.scaled(-1) < z.re) || (z.im.is_zero() && z.re < WideReal{1.0});
    const bool lower = z.im.is_zero() || z.im.negative();
    const WideComplex start = ray ? z * WideComplex{WideReal{0.5} / size} : WideComplex{WideReal{}, WideReal{lower ? -0.5 : 0.5}};
    State state;
    WideBall factor{1.0};
    Row above = a;
    Row below = b;
    for (std::size_t k = 0; k < a.size(); ++k) {
        const WideBall v = factor * ball_pfq(above, below, start);
        if (v.failure()) {
            return v;
        }
        state.values.push_back(v.value());
        state.errors.push_back(static_cast<double>(std::max(v.error(), v.exponent() - kStepRound)));
        factor = factor / WideBall{static_cast<double>(k + 1)};
        for (WideComplex& x : above) {
            factor = factor * WideBall{x};
            x += constant(1.0);
        }
        for (WideComplex& x : below) {
            factor = factor / WideBall{x};
            x += constant(1.0);
        }
    }
    return walked(e, start, std::move(state), z);
}

auto exponential(const WideComplex& exponent) -> WideBall {
    const WideBall v = ball_exp(exponent);
    return v.failure() ? v : v.widened(std::max(v.error(), v.exponent() + std::max<std::int64_t>(exponent.exponent(), 0) - kStepRound + 4));
}

// log(-z), on the cut z > 0 from below.
auto log_of_minus(const WideComplex& z) -> WideBall {
    return z.im.is_zero() && !z.re.negative() ? ball_log(z) + ball_pi() * WideBall{WideComplex{WideReal{}, WideReal{1.0}}} : ball_log(-z);
}

// 16.8.8, when no two a_j have an integer difference.
auto inverted(const Row& a, const Row& b, const WideComplex& z) -> WideBall {
    const WideComplex inverse = constant(1.0) / z;
    const WideComplex log = log_of_minus(z).value();
    WideBall sum{0.0};
    for (const auto& [k, first] : a | std::views::enumerate) {
        WideBall factor = exponential(-first * log);
        Row upper{first};
        Row lower;
        for (const auto& [j, other] : a | std::views::enumerate) {
            if (j != k) {
                factor = factor * ball_gamma(other - first) * ball_reciprocal_gamma(other);
                lower.push_back(first - other + constant(1.0));
            }
        }
        for (const WideComplex& other : b) {
            factor = factor * ball_gamma(other) * ball_reciprocal_gamma(other - first);
            upper.push_back(first - other + constant(1.0));
        }
        if (factor.value().is_zero() && !factor.failure()) {
            continue;  // 1 / Gamma at a pole
        }
        sum = sum + factor * ball_pfq(upper, lower, inverse);
    }
    return sum;
}

auto far(const Row& a, const Row& b, const WideComplex& z) -> WideBall {
    std::ptrdiff_t most = 1;
    for (const WideComplex& x : a) {
        most = std::max(most, std::ranges::count_if(a, [&](const WideComplex& y) {
            const WideComplex d = x - y;
            return d.im.is_zero() && (d.re - d.re.nearest_integer()).is_zero();
        }));
    }
    if (most == 1) {
        return inverted(a, b, z);
    }
    if (most > 3) {
        return WideBall{MathError::not_implemented};
    }
    return ball_limit([&](const WideComplex& d) {
        Row moved = a;
        for (auto&& [k, v] : moved | std::views::enumerate) {
            v += times(d, static_cast<double>(k) + 1.0);
        }
        return inverted(moved, b, z);
    });
}

// The value at z = 1. The terms t_n have the rest t_N N (d_0 + d_1 / N + ..) from t_N on, where the d_k follow from
// rest(N) - rest(N + 1) = t_N.
auto at_one(const Row& a, const Row& b) -> WideBall {
    constexpr std::size_t kTerms = 140;
    WideComplex excess;
    double size = 0.0;
    for (const WideComplex& v : b) {
        excess += v;
        size += wide_abs(v).to_double();
    }
    for (const WideComplex& v : a) {
        excess -= v;
        size += wide_abs(v).to_double();
    }
    if (excess.re.negative() || excess.re.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    const double count = std::ceil(300.0 + 20.0 * size);
    if (!(count < 20'000.0)) {
        return WideBall{MathError::not_implemented};
    }
    WideComplex term = constant(1.0);
    WideComplex sum;
    std::int64_t largest = 0;
    for (double n = 0.0; n < count; n += 1.0) {
        sum += term;
        largest = std::max(largest, term.exponent());
        WideComplex under = constant(n + 1.0);
        for (const WideComplex& v : a) {
            term = term * (v + constant(n));
        }
        for (const WideComplex& v : b) {
            under = under * (v + constant(n));
        }
        term = term / under;
    }
    // With x = 1 / N, A = prod (1 + a x) and B = prod (1 + b x): B sum d_k x^k - A sum d_k (x / (1 + x))^k = x B.
    const auto product = [](const Row& roots) {
        Row c(kTerms + 2);
        c.front() = constant(1.0);
        for (const WideComplex& r : roots) {
            WideComplex before;
            for (WideComplex& v : c) {
                const WideComplex here = v;
                v += before * r;
                before = here;
            }
        }
        return c;
    };
    const Row below = product(b);
    Row above = product(a);
    // What is left of x B, from the power k on.
    std::deque<WideComplex> left{WideComplex{}};
    left.insert(left.end(), below.begin(), std::prev(below.end()));
    const WideComplex x = constant(1.0) / constant(count);
    WideComplex power = constant(1.0);
    WideComplex rest;
    std::int64_t widest = WideBall::kExact;
    std::int64_t last = WideBall::kExact;
    for (std::size_t k = 0; k < kTerms; ++k) {
        const WideComplex d = *std::next(left.begin()) / (excess + constant(static_cast<double>(k)));
        const WideComplex part = d * power;
        rest += part;
        widest = std::max(widest, part.exponent());
        last = k + 6 < kTerms ? last : std::max(last, part.exponent());
        power = power * x;
        for (auto&& [v, under, over] : std::views::zip(left, below, above)) {
            v -= d * (under - over);
        }
        left.pop_front();
        // A / (1 + x)^(k + 1)
        WideComplex before;
        for (WideComplex& v : above) {
            v -= before;
            before = v;
        }
    }
    // The recurrence of the d_k loses some bits, and the series is asymptotic.
    const WideBall tail{rest, std::max(widest - 440, last + 10)};
    const WideComplex end = term * constant(count);
    return WideBall{sum, largest - 480} + WideBall{end, end.exponent() - 480} * tail;
}

auto continued(const Row& a, const Row& b, const WideComplex& z) -> WideBall {
    if (!z.defined() || a.empty() || a.size() > kMostUpper) {
        return WideBall{MathError::not_implemented};
    }
    const WideComplex base = constant(1.0) - z;
    if (a.size() == 1) {
        // (1 - z)^(-a)
        return base.is_zero() ? ball_pow(base, -a.front()) : exponential(-a.front() * log_of_minus(-base).value());
    }
    if (base.is_zero()) {
        return at_one(a, b);
    }
    if (WideReal{16.0} < z.norm()) {
        const WideBall v = far(a, b, z);
        if (v.bits() > 80 || (v.failure() && *v.failure() == MathError::overflow)) {
            return v;
        }
    }
    return by_equation(a, b, z);
}

}  // namespace

auto pfq_continued(std::span<const WideComplex> upper, std::span<const WideComplex> lower, const WideComplex& z) -> WideBall {
    const auto real = [](const WideComplex& v) { return v.im.is_zero(); };
    const WideBall v = continued({upper.begin(), upper.end()}, {lower.begin(), lower.end()}, z);
    // Before the cut the value is real for real arguments.
    return real(z) && z.re < WideReal{1.0} && std::ranges::all_of(upper, real) && std::ranges::all_of(lower, real) ? ball_real(v) : v;
}

}  // namespace nimblecas
