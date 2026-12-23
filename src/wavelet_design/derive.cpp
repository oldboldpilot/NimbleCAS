// Exact derivations and lifting of nimblecas.wavelet_design.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wavelet_design;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.numeigen;

namespace nimblecas::wavelet_design {
namespace {

using Q = BigRational;
using Taps = std::vector<Q>;
using RVector = std::vector<double>;

constexpr std::size_t kMaxTaps = 128;
constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;

[[nodiscard]] auto rat(std::int64_t v) -> Q { return Q::from_int(v); }
[[nodiscard]] auto over(const Q& a, const Q& b) -> Q { return a.divide(b).value_or(Q{}); }
// BigRational::to_double keeps 18 decimals after the point, which loses the digits of a small
// number; its reciprocal keeps them all.
[[nodiscard]] auto approximate(const Q& v) -> double {
    if (v.is_zero() || v.numerator().abs() >= v.denominator()) {
        return v.to_double();
    }
    return 1.0 / v.reciprocal().value_or(Q::from_int(1)).to_double();
}
[[nodiscard]] auto two_to(std::size_t n) -> Q {
    Q out = rat(1);
    for (std::size_t i = 0; i < n; ++i) {
        out = out.multiply(rat(2));
    }
    return out;
}
[[nodiscard]] auto binomial(std::size_t n, std::size_t k) -> Q {
    Q out = rat(1);
    for (std::size_t i = 1; i <= k; ++i) {
        out = over(out.multiply(rat(static_cast<std::int64_t>(n - k + i))),
                   rat(static_cast<std::int64_t>(i)));
    }
    return out;
}

[[nodiscard]] auto convolve(const Taps& a, const Taps& b) -> Taps {
    Taps out(a.size() + b.size() - 1, Q{});
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            out.at(i + j) = out.at(i + j).add(a[i].multiply(b[j]));
        }
    }
    return out;
}

// A Laurent polynomial without zero end coefficients; empty is zero.
[[nodiscard]] auto trimmed(Filter f) -> Filter {
    while (!f.taps.empty() && f.taps.back().is_zero()) {
        f.taps.pop_back();
    }
    const auto first = std::ranges::find_if(f.taps, [](const Q& v) { return !v.is_zero(); });
    f.start += first - f.taps.begin();
    f.taps.erase(f.taps.begin(), first);
    if (f.taps.empty()) {
        f.start = 0;
    }
    return f;
}

[[nodiscard]] auto admit(const Filter& f) -> std::optional<MathError> {
    if (f.taps.size() > kMaxTaps) {
        return MathError::not_implemented;
    }
    if (f.taps.empty() || f.start < -1'000'000 || f.start > 1'000'000) {
        return MathError::domain_error;
    }
    // Very long numbers make the exact eliminations unbounded in time.
    for (const Q& v : f.taps) {
        if (v.numerator().to_string().size() > 200 || v.denominator().to_string().size() > 200) {
            return MathError::not_implemented;
        }
    }
    return std::nullopt;
}

[[nodiscard]] auto total(const Taps& t) -> Q {
    Q sum;
    for (const Q& v : t) {
        sum = sum.add(v);
    }
    return sum;
}

// sum_k k^i h_k for i = 0 .. count-1, raising each k's power once per i.
[[nodiscard]] auto discrete_moments(const Filter& f, std::size_t count) -> Taps {
    Taps out(count, Q{});
    std::int64_t k = f.start;
    for (const Q& v : f.taps) {
        Q term = v;
        const Q base = rat(k);
        for (Q& sum : out) {
            sum = sum.add(term);
            term = term.multiply(base);
        }
        ++k;
    }
    return out;
}

// Divides by (1 + z) / 2; nothing when there is a remainder.
[[nodiscard]] auto divide_average(const Taps& t) -> std::optional<Taps> {
    if (t.size() < 2) {
        return std::nullopt;
    }
    Taps out;
    Q carry;
    for (std::size_t i = 0; i + 1 < t.size(); ++i) {
        carry = t[i].multiply(rat(2)).subtract(carry);
        out.push_back(carry);
    }
    if (t.back().multiply(rat(2)) != carry) {
        return std::nullopt;
    }
    return out;
}

// Spectral radius of T(m, n) = 2 a(2m - n) for the autocorrelation a of q.
[[nodiscard]] auto transition_radius(const RVector& q) -> Result<double> {
    const std::size_t degree = q.size() - 1;
    if (degree == 0) {
        return 2.0 * q.front() * q.front();
    }
    RVector a(2 * degree + 1, 0.0);
    for (std::size_t i = 0; i < q.size(); ++i) {
        for (std::size_t j = 0; j < q.size(); ++j) {
            a.at(degree + i - j) += q[i] * q[j];
        }
    }
    const std::size_t n = 2 * degree + 1;
    RVector matrix(n * n, 0.0);
    const auto offset = static_cast<std::int64_t>(degree);
    for (std::int64_t r = -offset; r <= offset; ++r) {
        for (std::int64_t c = -offset; c <= offset; ++c) {
            const std::int64_t at = 2 * r - c + offset;
            if (at >= 0 && at < static_cast<std::int64_t>(n)) {
                matrix.at(static_cast<std::size_t>((r + offset) * static_cast<std::int64_t>(n) + c +
                                                   offset)) = 2.0 * a[static_cast<std::size_t>(at)];
            }
        }
    }
    const auto values = eigenvalues_qr(matrix, n, 1e-14, 4000);
    if (!values) {
        return make_error<double>(MathError::not_converged);
    }
    double radius = 0.0;
    for (const auto& v : *values) {
        radius = std::max(radius, std::abs(v));
    }
    return radius;
}

[[nodiscard]] auto exponent(const RVector& q, std::size_t zeros) -> Result<double> {
    if (q.size() > 40) {
        return make_error<double>(MathError::not_implemented);
    }
    const auto radius = transition_radius(q);
    if (!radius) {
        return radius;
    }
    const double s = static_cast<double>(zeros) - 0.5 * std::log2(*radius);
    if (!std::isfinite(s)) {
        return make_error<double>(MathError::undefined_value);
    }
    return s;
}

// --- Laurent arithmetic for lifting -----------------------------------------------

[[nodiscard]] auto product(const Filter& a, const Filter& b) -> Filter {
    if (a.taps.empty() || b.taps.empty()) {
        return {};
    }
    return trimmed({convolve(a.taps, b.taps), a.start + b.start});
}
[[nodiscard]] auto minus(const Filter& a, const Filter& b) -> Filter {
    if (b.taps.empty()) {
        return a;
    }
    const std::int64_t low = a.taps.empty() ? b.start : std::min(a.start, b.start);
    const auto end = [](const Filter& f) { return f.start + static_cast<std::int64_t>(f.taps.size()); };
    const std::int64_t high = a.taps.empty() ? end(b) : std::max(end(a), end(b));
    Filter out{Taps(static_cast<std::size_t>(high - low)), low};
    for (std::size_t i = 0; i < a.taps.size(); ++i) {
        out.taps.at(static_cast<std::size_t>(a.start - low) + i) = a.taps[i];
    }
    for (std::size_t i = 0; i < b.taps.size(); ++i) {
        Q& into = out.taps.at(static_cast<std::size_t>(b.start - low) + i);
        into = into.subtract(b.taps[i]);
    }
    return trimmed(std::move(out));
}
// Quotient q with a - q b shorter than b; b nonzero and no longer than a.
[[nodiscard]] auto quotient(const Filter& a, const Filter& b) -> Filter {
    const std::size_t count = a.taps.size() - b.taps.size() + 1;
    Taps rest = a.taps;
    Taps q(count);
    for (std::size_t i = count; i-- > 0;) {
        q[i] = over(rest.at(i + b.taps.size() - 1), b.taps.back());
        for (std::size_t j = 0; j < b.taps.size(); ++j) {
            rest.at(i + j) = rest.at(i + j).subtract(q[i].multiply(b.taps[j]));
        }
    }
    return trimmed({std::move(q), a.start - b.start});
}
// Even (parity 0) or odd polyphase part: coefficients h_{2j + parity} at j.
[[nodiscard]] auto polyphase(const Filter& f, std::int64_t parity) -> Filter {
    Filter out;
    bool begun = false;
    std::int64_t k = f.start;
    for (const Q& v : f.taps) {
        if (((k - parity) & 1) == 0) {
            if (!begun) {
                out.start = (k - parity) / 2;
                begun = true;
            }
            out.taps.push_back(v);
        }
        ++k;
    }
    return trimmed(std::move(out));
}

[[nodiscard]] auto wrap(std::int64_t i, std::size_t n) -> std::size_t {
    const auto size = static_cast<std::int64_t>(n);
    return static_cast<std::size_t>(((i % size) + size) % size);
}

[[nodiscard]] auto largest(const RVector& v) -> double {
    double out = 0.0;
    for (double x : v) {
        out = std::max(out, std::abs(x));
    }
    return out;
}

// The two channels with a bound on the rounding error each has accumulated.
struct Channels {
    RVector even;
    RVector odd;
    double even_error{};
    double odd_error{};

    // into[n] += sign * sum c_j from[n + j], periodically. The new error is the source's,
    // amplified by the step, plus the rounding of the terms.
    auto lift(const LiftingStep& step, double sign) -> void {
        RVector& into = step.updates_odd ? odd : even;
        const RVector& from = step.updates_odd ? even : odd;
        double gain = 0.0;
        for (const Q& c : step.filter.taps) {
            gain += std::abs(approximate(c));
        }
        double peak = 0.0;
        for (std::size_t n = 0; n < into.size(); ++n) {
            double sum = 0.0;
            double size = std::abs(into[n]);
            std::int64_t j = step.filter.start;
            for (const Q& c : step.filter.taps) {
                const double term =
                    approximate(c) * from.at(wrap(static_cast<std::int64_t>(n) + j, from.size()));
                sum += term;
                size += std::abs(term);
                ++j;
            }
            into[n] += sign * sum;
            peak = std::max(peak, size);
        }
        double& error = step.updates_odd ? odd_error : even_error;
        error += gain * (step.updates_odd ? even_error : odd_error) +
                 2.0 * std::numeric_limits<double>::epsilon() * peak;
    }
};

// A result is refused when its error bound exceeds this fraction of the input.
constexpr double kMaxError = 1e-7;

[[nodiscard]] auto admit_scheme(const Lifting& s) -> std::optional<MathError> {
    if (s.steps.size() > 2 * kMaxTaps || s.low_scale.is_zero() || s.high_scale.is_zero()) {
        return MathError::domain_error;
    }
    for (const LiftingStep& step : s.steps) {
        if (step.filter.taps.size() > kMaxTaps || std::abs(step.filter.start) > 1'000'000) {
            return MathError::domain_error;
        }
    }
    if (std::abs(s.low_shift) > 1'000'000 || std::abs(s.high_shift) > 1'000'000) {
        return MathError::domain_error;
    }
    return std::nullopt;
}

[[nodiscard]] auto all_finite(const RVector& v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

// The values for a filter without zero end taps whose function is continuous.
[[nodiscard]] auto values_at_dyadics(const Filter& f, std::size_t level) -> Result<DyadicValues> {
    const std::size_t width = f.taps.size() - 1;
    if (level > 12 || width > 48 || (width << level) > 1024) {
        return make_error<DyadicValues>(MathError::not_implemented);
    }
    // phi(i) = 2 sum_j h(2i - j) phi(j) on the integers of the support, offsets from its start;
    // one equation is replaced by sum phi = 1.
    const std::size_t n = width + 1;
    std::vector<Taps> m(n, Taps(n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (2 * i >= j && 2 * i - j <= width) {
                m[i][j] = f.taps.at(2 * i - j).multiply(rat(2));
            }
        }
        m[i][i] = m[i][i].subtract(rat(1));
    }
    // Gauss-Jordan on the rows plus the normalization.
    m.emplace_back(n + 1, rat(1));
    std::size_t rank = 0;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t pivot = rank;
        while (pivot < m.size() && m[pivot][c].is_zero()) {
            ++pivot;
        }
        if (pivot == m.size()) {
            return make_error<DyadicValues>(MathError::undefined_value);
        }
        std::swap(m[rank], m[pivot]);
        for (std::size_t r = 0; r < m.size(); ++r) {
            if (r == rank || m[r][c].is_zero()) {
                continue;
            }
            const Q factor = over(m[r][c], m[rank][c]);
            for (std::size_t k = c; k <= n; ++k) {
                m[r][k] = m[r][k].subtract(factor.multiply(m[rank][k]));
            }
        }
        ++rank;
    }
    if (!m.back().back().is_zero()) {
        return make_error<DyadicValues>(MathError::undefined_value);
    }
    Taps values;
    for (std::size_t i = 0; i < n; ++i) {
        values.push_back(over(m[i][n], m[i][i]));
    }
    for (std::size_t j = 1; j <= level; ++j) {
        const std::size_t step = std::size_t{1} << (j - 1);
        Taps finer(width * (std::size_t{1} << j) + 1);
        for (std::size_t i = 0; i < finer.size(); ++i) {
            // phi(i / 2^j) = 2 sum_k h_k phi(i / 2^(j-1) - k).
            for (std::size_t k = 0; k < f.taps.size() && k * step <= i; ++k) {
                if (i - k * step < values.size()) {
                    finer[i] = finer[i].add(f.taps[k].multiply(values.at(i - k * step)).multiply(rat(2)));
                }
            }
        }
        values = std::move(finer);
    }
    return DyadicValues{std::move(values), f.start * static_cast<std::int64_t>(std::size_t{1} << level)};
}

}  // namespace

auto spline_filter(std::size_t order) -> Result<Filter> {
    if (order == 0) {
        return make_error<Filter>(MathError::domain_error);
    }
    if (order > 64) {
        return make_error<Filter>(MathError::not_implemented);
    }
    Filter out{{}, -static_cast<std::int64_t>(order / 2)};
    for (std::size_t k = 0; k <= order; ++k) {
        out.taps.push_back(over(binomial(order, k), two_to(order)));
    }
    return out;
}

auto biorthogonal_spline(std::size_t order, std::size_t dual_order) -> Result<FilterPair> {
    if (order == 0 || dual_order == 0 || (order + dual_order) % 2 != 0) {
        return make_error<FilterPair>(MathError::domain_error);
    }
    if (order > 24 || dual_order > 24) {
        return make_error<FilterPair>(MathError::not_implemented);
    }
    auto primal = spline_filter(order);
    auto base = spline_filter(dual_order);
    if (!primal || !base) {
        return make_error<FilterPair>(MathError::domain_error);
    }
    // sum_{k<K} C(K-1+k, k) y^k with y = sin^2(w/2) = -z^-1/4 + 1/2 - z/4.
    const std::size_t half = (order + dual_order) / 2;
    const Taps y{over(rat(-1), rat(4)), over(rat(1), rat(2)), over(rat(-1), rat(4))};
    Taps sum(2 * half - 1, Q{});
    Taps power{rat(1)};
    for (std::size_t k = 0; k < half; ++k) {
        const Q weight = binomial(half - 1 + k, k);
        for (std::size_t i = 0; i < power.size(); ++i) {
            Q& into = sum.at(half - 1 - k + i);
            into = into.add(weight.multiply(power[i]));
        }
        power = convolve(power, y);
    }
    // The dual is centred where the primal is: a half sample right of 0 when N is odd.
    Filter dual{convolve(base->taps, sum),
                -static_cast<std::int64_t>(dual_order / 2) - static_cast<std::int64_t>(half - 1)};
    return FilterPair{std::move(*primal), trimmed(std::move(dual))};
}

auto cdf97() -> Result<NumericPair> {
    // 1 + 4y + 10y^2 + 20y^3 has one real root r; (1 - y/r) goes to the 7-tap filter.
    double low = -1.0;
    double high = 0.0;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (low + high);
        (1.0 + mid * (4.0 + mid * (10.0 + mid * 20.0)) < 0.0 ? low : high) = mid;
    }
    const double r = 0.5 * (low + high);
    // The quadratic cofactor, normalized to 1 at y = 0.
    const double b = (10.0 + 20.0 * r) * -r;
    const double c = 20.0 * -r;
    const auto times = [](const RVector& x, const RVector& v) {
        RVector out(x.size() + v.size() - 1, 0.0);
        for (std::size_t i = 0; i < x.size(); ++i) {
            for (std::size_t j = 0; j < v.size(); ++j) {
                out.at(i + j) += x[i] * v[j];
            }
        }
        return out;
    };
    const RVector y{-0.25, 0.5, -0.25};
    const RVector y2 = times(y, y);
    const RVector zeros{0.0625, 0.25, 0.375, 0.25, 0.0625};
    const RVector linear{-y[0] / r, 1.0 - y[1] / r, -y[2] / r};
    RVector quadratic(5, 0.0);
    for (std::size_t i = 0; i < 5; ++i) {
        quadratic[i] = c * y2[i] + (i >= 1 && i <= 3 ? b * y.at(i - 1) : 0.0) + (i == 2 ? 1.0 : 0.0);
    }
    return NumericPair{.primal = {times(zeros, linear), -3}, .dual = {times(zeros, quadratic), -4}};
}

auto high_pass(const Filter& other) -> Result<Filter> {
    if (auto bad = admit(other)) {
        return make_error<Filter>(*bad);
    }
    const auto size = static_cast<std::int64_t>(other.taps.size());
    Filter out{{}, 2 - other.start - size};
    std::int64_t k = out.start;
    for (const Q& v : other.taps | std::views::reverse) {
        out.taps.push_back((k & 1) == 0 ? v : v.negate());
        ++k;
    }
    return out;
}

auto is_perfect_reconstruction(const Filter& h, const Filter& dual) -> Result<bool> {
    if (auto bad = admit(h)) {
        return make_error<bool>(*bad);
    }
    if (auto bad = admit(dual)) {
        return make_error<bool>(*bad);
    }
    const Taps reversed(h.taps.rbegin(), h.taps.rend());
    const Taps cross = convolve(reversed, dual.taps);
    // cross[i] is sum_k h_k dual_{k+lag} with lag = first + i.
    const std::int64_t first =
        dual.start - (h.start + static_cast<std::int64_t>(h.taps.size()) - 1);
    const Q half = over(rat(1), rat(2));
    bool centre = false;
    std::int64_t lag = first;
    for (const Q& v : cross) {
        if ((lag & 1) == 0) {
            if (lag == 0) {
                centre = true;
                if (v != half) {
                    return false;
                }
            } else if (!v.is_zero()) {
                return false;
            }
        }
        ++lag;
    }
    return centre;
}

auto reconstruction_defect(const NumericFilter& h, const NumericFilter& dual) -> Result<double> {
    if (h.taps.empty() || dual.taps.empty() || !all_finite(h.taps) || !all_finite(dual.taps) ||
        std::abs(h.start) > 1'000'000 || std::abs(dual.start) > 1'000'000) {
        return make_error<double>(MathError::domain_error);
    }
    if (h.taps.size() > kMaxTaps || dual.taps.size() > kMaxTaps) {
        return make_error<double>(MathError::not_implemented);
    }
    const auto span = static_cast<std::int64_t>(h.taps.size() + dual.taps.size()) +
                      std::abs(dual.start - h.start);
    double worst = 0.0;
    for (std::int64_t lag = -2 * (span / 2 + 1); lag <= 2 * (span / 2 + 1); lag += 2) {
        double sum = lag == 0 ? -0.5 : 0.0;
        for (std::size_t i = 0; i < h.taps.size(); ++i) {
            const std::int64_t j = h.start + static_cast<std::int64_t>(i) + lag - dual.start;
            if (j >= 0 && j < static_cast<std::int64_t>(dual.taps.size())) {
                sum += h.taps[i] * dual.taps[static_cast<std::size_t>(j)];
            }
        }
        worst = std::max(worst, std::abs(sum));
    }
    if (!std::isfinite(worst)) {
        return make_error<double>(MathError::overflow);
    }
    return worst;
}

auto vanishing_moments(const Filter& h) -> Result<std::size_t> {
    if (auto bad = admit(h)) {
        return make_error<std::size_t>(*bad);
    }
    Taps t = trimmed(h).taps;
    if (t.empty()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    std::size_t count = 0;
    while (auto next = divide_average(t)) {
        t = std::move(*next);
        ++count;
    }
    return count;
}

auto scaling_moments(const Filter& h, std::size_t count) -> Result<Taps> {
    if (auto bad = admit(h)) {
        return make_error<Taps>(*bad);
    }
    if (total(h.taps) != rat(1)) {
        return make_error<Taps>(MathError::domain_error);
    }
    if (count > 32) {
        return make_error<Taps>(MathError::not_implemented);
    }
    const Taps mu = discrete_moments(h, count);
    Taps m;
    for (std::size_t n = 0; n < count; ++n) {
        if (n == 0) {
            m.push_back(rat(1));
            continue;
        }
        Q sum;
        for (std::size_t j = 0; j < n; ++j) {
            sum = sum.add(binomial(n, j).multiply(mu.at(n - j)).multiply(m[j]));
        }
        m.push_back(over(sum, two_to(n).subtract(rat(1))));
    }
    return m;
}

auto wavelet_moments(const Filter& h, const Filter& g, std::size_t count) -> Result<Taps> {
    if (auto bad = admit(g)) {
        return make_error<Taps>(*bad);
    }
    const auto m = scaling_moments(h, count);
    if (!m) {
        return m;
    }
    const Taps nu = discrete_moments(g, count);
    Taps out;
    for (std::size_t n = 0; n < count; ++n) {
        Q sum;
        for (std::size_t j = 0; j <= n; ++j) {
            sum = sum.add(binomial(n, j).multiply(nu.at(n - j)).multiply((*m)[j]));
        }
        out.push_back(over(sum, two_to(n)));
    }
    return out;
}

auto sobolev_exponent(const Filter& h) -> Result<double> {
    if (auto bad = admit(h)) {
        return make_error<double>(*bad);
    }
    if (total(h.taps) != rat(1)) {
        return make_error<double>(MathError::domain_error);
    }
    Taps t = trimmed(h).taps;
    std::size_t zeros = 0;
    while (auto next = divide_average(t)) {
        t = std::move(*next);
        ++zeros;
    }
    RVector q;
    for (const Q& v : t) {
        q.push_back(approximate(v));
    }
    if (!all_finite(q)) {
        return make_error<double>(MathError::overflow);
    }
    return exponent(q, zeros);
}

auto sobolev_exponent_numeric(const NumericFilter& h, std::size_t zeros) -> Result<double> {
    if (h.taps.empty() || !all_finite(h.taps) || h.taps.size() <= zeros) {
        return make_error<double>(MathError::domain_error);
    }
    if (h.taps.size() > kMaxTaps) {
        return make_error<double>(MathError::not_implemented);
    }
    RVector q = h.taps;
    double sum = 0.0;
    for (double v : q) {
        sum += v;
    }
    if (!(std::abs(sum - 1.0) < 1e-9)) {
        return make_error<double>(MathError::domain_error);
    }
    for (std::size_t z = 0; z < zeros; ++z) {
        RVector next;
        double carry = 0.0;
        double size = 0.0;
        for (std::size_t i = 0; i + 1 < q.size(); ++i) {
            carry = 2.0 * q[i] - carry;
            next.push_back(carry);
            size += std::abs(q[i]);
        }
        if (!(std::abs(2.0 * q.back() - carry) <= 1e-8 * (size + std::abs(q.back())))) {
            return make_error<double>(MathError::domain_error);
        }
        q = std::move(next);
    }
    return exponent(q, zeros);
}

auto dyadic_values(const Filter& h, std::size_t level) -> Result<DyadicValues> {
    return sobolev_exponent(h)
        .and_then([&h](double s) -> Result<Filter> {
            if (!(s > 0.5 + 1e-9)) {
                return make_error<Filter>(MathError::undefined_value);
            }
            return trimmed(h);
        })
        .and_then([level](const Filter& f) { return values_at_dyadics(f, level); });
}

auto lifting_factorization(const Filter& h, const Filter& g) -> Result<Lifting> {
    if (auto bad = admit(h)) {
        return make_error<Lifting>(*bad);
    }
    if (auto bad = admit(g)) {
        return make_error<Lifting>(*bad);
    }
    Filter he = polyphase(h, 0);
    Filter ho = polyphase(h, 1);
    Filter ge = polyphase(g, 0);
    Filter go = polyphase(g, 1);
    // PR means a monomial determinant.
    const Filter det = minus(product(he, go), product(ho, ge));
    if (det.taps.size() != 1) {
        return make_error<Lifting>(MathError::domain_error);
    }
    Lifting out;
    while (!he.taps.empty() && !ho.taps.empty()) {
        if (he.taps.size() >= ho.taps.size()) {
            const Filter q = quotient(he, ho);
            he = minus(he, product(q, ho));
            ge = minus(ge, product(q, go));
            out.steps.push_back({true, q});
        } else {
            const Filter q = quotient(ho, he);
            ho = minus(ho, product(q, he));
            go = minus(go, product(q, ge));
            out.steps.push_back({false, q});
        }
        if (out.steps.size() > 2 * kMaxTaps) {
            return make_error<Lifting>(MathError::not_converged);
        }
    }
    // What is left is triangular (or anti-triangular) with monomials on the diagonal.
    out.swapped = he.taps.empty();
    const Filter& low = out.swapped ? ho : he;
    const Filter& high = out.swapped ? ge : go;
    const Filter& off = out.swapped ? go : ge;
    if (low.taps.size() != 1 || high.taps.size() != 1) {
        return make_error<Lifting>(MathError::domain_error);
    }
    Filter last = off;
    for (Q& v : last.taps) {
        v = over(v, high.taps.front());
    }
    if (!last.taps.empty()) {
        last.start -= high.start;
        out.steps.push_back({!out.swapped, last});
    }
    out.low_scale = low.taps.front();
    out.low_shift = low.start;
    out.high_scale = high.taps.front();
    out.high_shift = high.start;
    return out;
}

auto lifting_analysis(const Lifting& scheme, std::span<const double> x) -> Result<Bands> {
    if (auto bad = admit_scheme(scheme)) {
        return make_error<Bands>(*bad);
    }
    if (x.size() > kMaxSamples) {
        return make_error<Bands>(MathError::not_implemented);
    }
    if (x.empty() || x.size() % 2 != 0 ||
        !std::ranges::all_of(x, [](double v) { return std::isfinite(v); })) {
        return make_error<Bands>(MathError::domain_error);
    }
    Channels c;
    for (std::size_t i = 0; i < x.size(); ++i) {
        (i % 2 == 0 ? c.even : c.odd).push_back(x[i]);
    }
    const double size = std::max(largest(c.even), largest(c.odd));
    for (const LiftingStep& step : scheme.steps) {
        c.lift(step, 1.0);
    }
    const RVector& low = scheme.swapped ? c.odd : c.even;
    const RVector& high = scheme.swapped ? c.even : c.odd;
    const double error =
        std::max(std::abs(approximate(scheme.low_scale)) * (scheme.swapped ? c.odd_error : c.even_error),
                 std::abs(approximate(scheme.high_scale)) * (scheme.swapped ? c.even_error : c.odd_error));
    Bands out;
    for (std::size_t n = 0; n < low.size(); ++n) {
        const auto at = static_cast<std::int64_t>(n);
        out.approx.push_back(approximate(scheme.low_scale) * low.at(wrap(at + scheme.low_shift, low.size())));
        out.detail.push_back(approximate(scheme.high_scale) *
                             high.at(wrap(at + scheme.high_shift, high.size())));
    }
    if (!all_finite(out.approx) || !all_finite(out.detail)) {
        return make_error<Bands>(MathError::overflow);
    }
    if (!(error <= kMaxError * size)) {
        return make_error<Bands>(MathError::inexact);
    }
    return out;
}

auto lifting_synthesis(const Lifting& scheme, const Bands& bands) -> Result<RVector> {
    if (auto bad = admit_scheme(scheme)) {
        return make_error<RVector>(*bad);
    }
    const std::size_t m = bands.approx.size();
    if (m > kMaxSamples / 2) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (m == 0 || bands.detail.size() != m || !all_finite(bands.approx) ||
        !all_finite(bands.detail)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector low(m);
    RVector high(m);
    for (std::size_t n = 0; n < m; ++n) {
        const auto at = static_cast<std::int64_t>(n);
        low.at(wrap(at + scheme.low_shift, m)) = bands.approx[n] / approximate(scheme.low_scale);
        high.at(wrap(at + scheme.high_shift, m)) = bands.detail[n] / approximate(scheme.high_scale);
    }
    const double size = std::max(largest(low), largest(high));
    Channels c{.even = scheme.swapped ? high : low, .odd = scheme.swapped ? low : high};
    for (const LiftingStep& step : scheme.steps | std::views::reverse) {
        c.lift(step, -1.0);
    }
    if (!(std::max(c.even_error, c.odd_error) <= kMaxError * size)) {
        return make_error<RVector>(MathError::inexact);
    }
    RVector out;
    for (std::size_t n = 0; n < m; ++n) {
        out.push_back(c.even[n]);
        out.push_back(c.odd[n]);
    }
    if (!all_finite(out)) {
        return make_error<RVector>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas::wavelet_design
