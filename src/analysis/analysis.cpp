// Functions of nimblecas.analysis that other modules compute.
// @author Olumuyiwa Oluwasanmi

module nimblecas.analysis;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.matdecomp;
import nimblecas.matstruct;
import nimblecas.semigroup;
import nimblecas.dynamics;
import nimblecas.eigensolve;

namespace nimblecas {

auto is_positive_definite(const Matrix& p) -> Result<bool> {
    return is_symmetric(p) ? Result<bool>{is_symmetric_positive_definite(p)} : make_error<bool>(MathError::domain_error);
}
auto matrix_norm_1(const Matrix& a) -> Result<Rational> {
    return a.rows() == 0 || a.cols() == 0 ? make_error<Rational>(MathError::domain_error) : operator_norm_1(a);
}
auto matrix_norm_inf(const Matrix& a) -> Result<Rational> {
    return a.rows() == 0 || a.cols() == 0 ? make_error<Rational>(MathError::domain_error) : operator_norm_inf(a);
}

}  // namespace nimblecas

namespace nimblecas {
namespace {

// --- small Rational helpers -------------------------------------------------

// A double view of an exact fraction (for NUMERICAL estimates and reporting only).
[[nodiscard]] auto to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// |r|, exact. Fails only when the numerator is INT64_MIN (unrepresentable negation).
[[nodiscard]] auto rat_abs(const Rational& r) -> Result<Rational> {
    if (r.numerator() < 0) {
        return r.negate();
    }
    return r;
}

// Compare a NON-NEGATIVE rational L to 1 without any arithmetic: with den > 0 canonical,
// L < 1 iff num < den, L > 1 iff num > den, L == 1 iff num == den.
[[nodiscard]] auto verdict_vs_one(const Rational& l) -> Verdict {
    if (l.numerator() < l.denominator()) {
        return Verdict::converges;
    }
    if (l.numerator() > l.denominator()) {
        return Verdict::diverges;
    }
    return Verdict::inconclusive;
}

[[nodiscard]] auto verdict_from_double(double l, double tol) -> Verdict {
    if (l < 1.0 - tol) {
        return Verdict::converges;
    }
    if (l > 1.0 + tol) {
        return Verdict::diverges;
    }
    return Verdict::inconclusive;
}

// --- double bridges for the NUMERICAL routines ------------------------------

// The verdict for an estimate and an earlier one of the same limit: `above` or `below` when the
// estimate is more than `band` from the threshold and has not closed in on it, else neither.
[[nodiscard]] auto settled_side(double now, double earlier, double threshold, double band,
                                Verdict above, Verdict below) -> Verdict {
    const double gap = now - threshold;
    const double before = earlier - threshold;
    if (!(std::fabs(gap) > band) || !(gap * before > 0.0) ||
        !(std::fabs(gap) >= 0.85 * std::fabs(before))) {
        return Verdict::inconclusive;
    }
    return gap > 0.0 ? above : below;
}

// The largest singular value.
[[nodiscard]] auto spectral_norm(const Matrix& m) -> Result<double> {
    DenseMatrix d(m.rows(), m.cols());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            d(i, j) = to_double(m.at(i, j));
        }
    }
    return jacobi_svd(d).transform(
        [](const Svd& f) { return f.values.front(); });
}

// --- Kronecker machinery for the Lyapunov / Stein solves --------------------

// The Kronecker product B (x) C of two n x n exact matrices: an (n*n) x (n*n) matrix whose
// entry at (p*n + r, q*n + s) is B(p,q) * C(r,s). Overflow in an entry product propagates.
[[nodiscard]] auto kron(const Matrix& b, const Matrix& c) -> Result<Matrix> {
    const std::size_t n = b.rows();
    const std::size_t big = n * n;
    std::vector<Rational> entries;
    entries.reserve(big * big);
    const auto indices = std::views::iota(0UZ, n);
    // Row by row: p and r name the row, q and s the column.
    return try_for_each(indices, [&](std::size_t p) {
        return try_for_each(indices, [&](std::size_t r) {
            return try_for_each(indices, [&](std::size_t q) {
                const Rational& bpq = b.at(p, q);
                return try_for_each(indices, [&](std::size_t s) {
                    return bpq.multiply(c.at(r, s)).transform([&](const Rational& prod) { entries.push_back(prod); });
                });
            });
        });
    }).and_then([&] { return Matrix::from_entries(big, big, std::move(entries)); });
}

// Column-major vec of -Q as an (n*n) x 1 column: entry (i + j*n, 0) = -Q(i,j).
[[nodiscard]] auto neg_vec(const Matrix& q) -> Result<Matrix> {
    const std::size_t n = q.rows();
    std::vector<Rational> entries;
    entries.reserve(n * n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) {
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) {
            return q.at(i, j).negate().transform([&](const Rational& neg) { entries.push_back(neg); });
        });
    }).and_then([&] { return Matrix::from_entries(n * n, 1, std::move(entries)); });
}

// Reshape an (n*n) x 1 column-major solution back into the n x n matrix P.
[[nodiscard]] auto unvec(const Matrix& x, std::size_t n) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational{}));
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            rows[i][j] = x.at(i + j * n, 0);
        }
    }
    return Matrix::from_rows(std::move(rows));
}

}  // namespace

// --- condition number -------------------------------------------------------

auto condition_1(const Matrix& a) -> Result<Rational> {
    if (!a.is_square()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // singular / non-square => domain_error
    return a.inverse().and_then([&](const auto& inv) -> Result<Rational> {
        return matrix_norm_1(a).and_then([&](const auto& na) -> Result<Rational> { return matrix_norm_1(inv).and_then([&](const auto& ni) -> Result<Rational> { return na.multiply(ni); }); });
    });
}

auto condition_inf(const Matrix& a) -> Result<Rational> {
    if (!a.is_square()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return a.inverse().and_then([&](const auto& inv) -> Result<Rational> {
        return matrix_norm_inf(a).and_then([&](const auto& na) -> Result<Rational> { return matrix_norm_inf(inv).and_then([&](const auto& ni) -> Result<Rational> { return na.multiply(ni); }); });
    });
}

auto condition_2_estimate(const Matrix& a) -> Result<double> {
    if (!a.is_square()) {
        return make_error<double>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n == 0) {
        return make_error<double>(MathError::domain_error);
    }
    // domain_error: singular
    return a.inverse().and_then([&](const auto& inverse) -> Result<double> {
        return spectral_norm(a).and_then([&](double forward) {
            return spectral_norm(inverse).transform(
                [forward](double backward) { return forward * backward; });
        });
    });
}

// --- convergence tests ------------------------------------------------------

auto to_string_view(Verdict v) noexcept -> std::string_view {
    switch (v) {
        case Verdict::converges:    return "converges";
        case Verdict::diverges:     return "diverges";
        case Verdict::inconclusive: return "inconclusive";
    }
    return "inconclusive";
}

auto ratio_test(const RationalSequence& a) -> RatioTest {
    // Sample |a_{n+1}/a_n| at WIDELY-SPREAD small indices (kept small so a geometric r^n
    // stays inside int64; a sample that overflows the exact ratio is skipped). If every
    // computable ratio is the SAME exact rational, that constant is taken as the limit L;
    // otherwise fall back to a numerical estimate. Spreading the indices (rather than
    // clustering them at 1..4) means a non-constant statistic that happens to agree on a few
    // adjacent points is still caught: agreement across this spread pins a bounded-degree
    // rational ratio, though a pathological high-degree sequence engineered to match at every
    // sampled index could still defeat the constancy inference (documented on RatioTest).
    std::optional<Rational> constant{};
    bool constant_holds = true;
    std::size_t samples = 0;
    double last_numeric = 0.0;
    bool have_numeric = false;

    for (const std::int64_t k : {1, 2, 3, 4, 6, 8, 12, 16}) {
        const Rational ak = a(k);
        if (ak.is_zero()) {
            continue;
        }
        const Rational ak1 = a(k + 1);
        auto ratio = ak1.divide(ak);
        if (!ratio) {
            continue;  // overflow in the exact ratio at this k -> skip this sample
        }
        auto abs = rat_abs(*ratio);
        if (!abs) {
            continue;
        }
        last_numeric = to_double(*abs);
        have_numeric = true;
        ++samples;
        if (!constant.has_value()) {
            constant = *abs;
        } else if (!(*constant == *abs)) {
            constant_holds = false;
        }
    }

    RatioTest result;
    // Require at least three agreeing spread samples before taking the ratio as a constant.
    if (samples >= 3 && constant_holds && constant.has_value()) {
        result.exact = true;
        result.exact_limit = *constant;
        result.numeric_limit = to_double(*constant);
        result.verdict = verdict_vs_one(*constant);
        return result;
    }

    // NUMERICAL fallback: the ratios are NOT a single constant, so this is not a geometric
    // sequence and a few finite-n samples cannot certify the limit L — in particular they
    // cannot distinguish a genuine L < 1 from L -> 1 (e.g. the harmonic series has ratios
    // n/(n+1) -> 1 yet DIVERGES). Honestly report `inconclusive` rather than a confident,
    // possibly-wrong verdict; only the exact constant-ratio (geometric) path above concludes.
    // The finite-sample estimate is still surfaced in numeric_limit for the caller's inspection.
    result.exact = false;
    result.numeric_limit = have_numeric ? last_numeric : 0.0;
    result.verdict = Verdict::inconclusive;
    return result;
}
auto root_test(const RealSequence& a, std::int64_t n) -> NumericTest {
    NumericTest result;
    if (n < 1) {
        return result;  // inconclusive, statistic 0
    }
    const auto root_at = [&a](std::int64_t k) {
        const double value = std::fabs(a(k));
        return value == 0.0 ? 0.0 : std::pow(value, 1.0 / static_cast<double>(k));
    };
    const double l = root_at(n);
    result.numeric_limit = l;
    if (n >= 2) {
        result.verdict = settled_side(l, root_at(n / 2), 1.0, 0.1, Verdict::diverges,
                                      Verdict::converges);
    }
    return result;
}

auto comparison_test(const RealSequence& a, const RealSequence& b, Verdict b_behaviour,
                     std::int64_t samples) -> Verdict {
    if (samples < 1 || samples > kMaxSeriesSamples) {
        return Verdict::inconclusive;
    }
    if (b_behaviour == Verdict::converges) {
        for (std::int64_t n = 1; n <= samples; ++n) {
            const double an = a(n);
            const double bn = b(n);
            if (!(an >= 0.0 && an <= bn)) {
                return Verdict::inconclusive;
            }
        }
        return Verdict::converges;
    }
    if (b_behaviour == Verdict::diverges) {
        for (std::int64_t n = 1; n <= samples; ++n) {
            const double an = a(n);
            const double bn = b(n);
            if (!(bn >= 0.0 && an >= bn)) {
                return Verdict::inconclusive;
            }
        }
        return Verdict::diverges;
    }
    return Verdict::inconclusive;
}
auto integral_test(const RealSequence& f, std::int64_t upper) -> NumericTest {
    NumericTest result;
    if (upper < 16 || upper > kMaxSeriesSamples) {
        return result;
    }
    const std::int64_t end = upper - upper % 4;
    bool usable = true;
    double previous = f(1);
    std::int64_t x = 1;
    // The trapezoidal integral from where the last call stopped to `limit`.
    const auto advance = [&](std::int64_t limit) -> double {
        double sum = 0.0;
        for (; x < limit; ++x) {
            const double next = f(x + 1);
            usable = usable && std::isfinite(next) && next >= 0.0 &&
                     next <= previous * (1.0 + 1e-12);
            sum += 0.5 * (previous + next);
            previous = next;
        }
        return sum;
    };
    usable = std::isfinite(previous) && previous >= 0.0;
    const double first = advance(end / 4);
    const double earlier = advance(end / 2);
    const double before = advance(end);
    const double after = advance(2 * end);
    result.numeric_limit = first + earlier + before;
    if (!usable) {
        return result;
    }
    if (after == 0.0 || (after <= 0.85 * before && after / before <= before / earlier + 0.005)) {
        result.verdict = Verdict::converges;
    } else if (after >= before * (1.0 - 1e-6) && after / before >= before / earlier - 1e-4) {
        result.verdict = Verdict::diverges;
    }
    return result;
}

auto alternating_series_test(const RealSequence& magnitude, std::int64_t samples) -> Verdict {
    if (samples < 2 || samples > kMaxSeriesSamples) {
        return Verdict::inconclusive;
    }
    double previous = magnitude(1);
    if (!(previous >= 0.0)) {
        return Verdict::inconclusive;
    }
    for (std::int64_t n = 2; n <= samples; ++n) {
        const double next = magnitude(n);
        if (!(next >= 0.0 && next <= previous * (1.0 + 1e-12))) {
            return Verdict::inconclusive;
        }
        previous = next;
    }
    const double near = previous;
    const double far = magnitude(2 * samples);
    if (!(far >= 0.0 && far <= near * (1.0 + 1e-12))) {
        return Verdict::inconclusive;
    }
    if (far == 0.0 || far <= 0.85 * near) {
        return Verdict::converges;
    }
    // b_n not tending to 0 (nth-term test fails) -> divergence.
    return far >= near * (1.0 - 1e-12) ? Verdict::diverges : Verdict::inconclusive;
}

// --- extended battery: shared exact/numeric limit extraction ----------------

namespace {

// The outcome of trying to pin down a series-test limit L from an exact rational term(n).
// `exact` means term(n) was a CONSTANT RATIONAL across the widely-spread sample set (as for
// a ratio 1 + c/n whose Raabe/Kummer combination is constant), and that constant is taken as
// the rational limit -- a sampling determination that is correct for the intended bounded-
// degree rational statistics but that a pathological high-degree crafted sequence could
// defeat. Otherwise a NUMERICAL estimate at the largest feasible index is reported.
struct SeqLimit {
    bool exact{false};
    Rational exact_value;    // the constant rational limit, valid iff `exact`
    double numeric{0.0};       // a double view of L (constant value or finite-n estimate)
    bool have_numeric{false};  // false only when every sample overflowed / was skipped
    double earlier{std::numeric_limits<double>::quiet_NaN()};  // the estimate at half the index
};

// term: std::int64_t -> Result<Rational>, the exact test statistic at index n. A sample
// that overflows or is undefined (an error) is dropped rather than failing the whole test.
template <typename Term>
[[nodiscard]] auto extract_limit(Term&& term) -> SeqLimit {
    SeqLimit out;
    std::optional<Rational> constant{};
    bool constant_holds = true;
    int samples = 0;
    // Widely-spread indices: agreement here rejects a statistic that merely coincides on a
    // few adjacent points (e.g. h_n = 1 + (n-2)(n-3)(n-4)(n-5)(n-6)/D(n), which equals 1 only
    // on 2..6 -- it differs at 8, 12, 16, 24 and so is correctly NOT taken as constant).
    for (const std::int64_t n : {2, 3, 4, 5, 6, 8, 12, 16, 24}) {
        auto g = term(n);
        if (!g) {
            continue;
        }
        ++samples;
        if (!constant.has_value()) {
            constant = *g;
        } else if (!(*constant == *g)) {
            constant_holds = false;
        }
    }
    // Four or more agreeing spread samples are taken as constant (correct for a bounded-degree
    // rational statistic; a crafted sequence matching at all nine indices could still fool it).
    if (samples >= 4 && constant_holds && constant.has_value()) {
        out.exact = true;
        out.exact_value = *constant;
        out.numeric = to_double(*constant);
        out.have_numeric = true;
        return out;
    }
    // NUMERICAL estimate: the largest index whose exact statistic stays inside int64.
    for (const std::int64_t n : {256, 192, 128, 96, 64, 48, 32, 24, 16, 12, 8, 6, 4}) {
        auto g = term(n);
        if (g) {
            out.numeric = to_double(*g);
            out.have_numeric = true;
            if (const auto half = term(n / 2)) {
                out.earlier = to_double(*half);
            }
            break;
        }
    }
    return out;
}

// n (a_n/a_{n+1} - 1), the Raabe / Gauss statistic h_n, exact over Q. Undefined (error)
// when a_{n+1} == 0 or an int64 boundary is crossed.
[[nodiscard]] auto raabe_statistic(const RationalSequence& a, std::int64_t n) -> Result<Rational> {
    const Rational an = a(n);
    const Rational an1 = a(n + 1);
    if (an1.is_zero()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // a_n / a_{n+1}
    return an.divide(an1).and_then([&](const auto& ratio) {
        // - 1
        return ratio.subtract(Rational::from_int(1));
    }).and_then([&](const auto& shifted) -> Result<Rational> {
        return Rational::from_int(n).multiply(shifted);  // n * (...)
    });
}

// Verdict for a limit compared to 1 with Raabe's direction: l > 1 converges, l < 1
// diverges, l == 1 inconclusive (den > 0 canonical, so the test is num vs den).
[[nodiscard]] auto verdict_raabe(const Rational& l) -> Verdict {
    if (l.numerator() > l.denominator()) {
        return Verdict::converges;
    }
    if (l.numerator() < l.denominator()) {
        return Verdict::diverges;
    }
    return Verdict::inconclusive;
}

}  // namespace

auto raabe_test(const RationalSequence& a) -> RatioTest {
    const SeqLimit lim =
        extract_limit([&a](std::int64_t n) { return raabe_statistic(a, n); });
    RatioTest result;
    if (lim.exact) {
        result.exact = true;
        result.exact_limit = lim.exact_value;
        result.numeric_limit = lim.numeric;
        result.verdict = verdict_raabe(lim.exact_value);  // l>1 conv, l<1 div, l==1 inconc
        return result;
    }
    result.numeric_limit = lim.have_numeric ? lim.numeric : 0.0;
    // A non-constant statistic cannot certify the l == 1 boundary; conclude only when the
    // estimate is clearly on one side of 1 (band 0.1), else honestly inconclusive.
    result.verdict = settled_side(lim.numeric, lim.earlier, 1.0, 0.1, Verdict::converges,
                                  Verdict::diverges);
    return result;
}

auto gauss_test(const RationalSequence& a) -> RatioTest {
    const SeqLimit lim =
        extract_limit([&a](std::int64_t n) { return raabe_statistic(a, n); });
    RatioTest result;
    if (lim.exact) {
        result.exact = true;
        result.exact_limit = lim.exact_value;
        result.numeric_limit = lim.numeric;
        // Gauss RESOLVES the boundary on the exact path: converges iff h > 1, else diverges
        // (h == 1 and h < 1 both diverge -- the O(1/n^{1+r}) hypothesis decides h == 1).
        const Rational& h = lim.exact_value;
        result.verdict =
            (h.numerator() > h.denominator()) ? Verdict::converges : Verdict::diverges;
        return result;
    }
    result.numeric_limit = lim.have_numeric ? lim.numeric : 0.0;
    // Numeric path: the h == 1 boundary is not certifiable, so a near-1 estimate stays
    // inconclusive (only a clearly-off-1 estimate concludes).
    result.verdict = settled_side(lim.numeric, lim.earlier, 1.0, 0.1, Verdict::converges,
                                  Verdict::diverges);
    return result;
}

auto kummer_test(const RationalSequence& a, const RationalSequence& b,
                 bool one_over_b_diverges) -> RatioTest {
    // k_n = b_n (a_n/a_{n+1}) - b_{n+1}, exact over Q.
    const auto kummer_statistic = [&a, &b](std::int64_t n) -> Result<Rational> {
        const Rational an = a(n);
        const Rational an1 = a(n + 1);
        if (an1.is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        // a_n / a_{n+1}
        return an.divide(an1).and_then([&](const auto& ratio) {
            // b_n * a_n/a_{n+1}
            return b(n).multiply(ratio);
        }).and_then([&](const auto& scaled) -> Result<Rational> {
            return scaled.subtract(b(n + 1));  // - b_{n+1}
        });
    };
    const SeqLimit lim = extract_limit(kummer_statistic);
    RatioTest result;
    if (lim.exact) {
        result.exact = true;
        result.exact_limit = lim.exact_value;
        result.numeric_limit = lim.numeric;
        const std::int64_t sign = lim.exact_value.numerator();  // den > 0, so sign(l) = sign(num)
        if (sign > 0) {
            result.verdict = Verdict::converges;  // l > 0
        } else if (sign < 0 && one_over_b_diverges) {
            result.verdict = Verdict::diverges;  // l < 0 AND Sum 1/b_n diverges
        } else {
            result.verdict = Verdict::inconclusive;  // l == 0, or l < 0 without the side condition
        }
        return result;
    }
    result.numeric_limit = lim.have_numeric ? lim.numeric : 0.0;
    constexpr double band = 1e-3;
    result.verdict = settled_side(
        lim.numeric, lim.earlier, 0.0, band, Verdict::converges,
        one_over_b_diverges ? Verdict::diverges : Verdict::inconclusive);
    return result;
}

auto limit_comparison_test(const RealSequence& a, const RealSequence& b, Verdict b_behaviour,
                           std::int64_t samples) -> NumericTest {
    NumericTest result;  // inconclusive, statistic 0
    if (samples < 1 || samples > kMaxSeriesSamples) {
        return result;
    }
    // The exact ratio q_n = a_n/b_n at index n, provided it is finite and strictly positive.
    const auto ratio_at = [&a, &b](std::int64_t n) -> std::optional<double> {
        const double bn = b(n);
        if (bn == 0.0) {
            return std::nullopt;
        }
        const double q = a(n) / bn;
        if (!std::isfinite(q) || q <= 0.0) {
            return std::nullopt;
        }
        return q;
    };
    // Scan n = 1..samples: any non-finite/non-positive ratio breaks the 0 < l < infinity
    // hypothesis outright, and the last valid ratio is the reported finite-n estimate of l.
    double last = 0.0;
    bool have = false;
    for (std::int64_t n = 1; n <= samples; ++n) {
        const double bn = b(n);
        if (bn == 0.0) {
            continue;
        }
        const double q = a(n) / bn;
        if (!std::isfinite(q) || q <= 0.0) {
            result.numeric_limit = std::isfinite(q) ? q : 0.0;
            result.verdict = Verdict::inconclusive;
            return result;
        }
        last = q;
        have = true;
    }
    if (!have) {
        return result;  // inconclusive, statistic 0
    }
    result.numeric_limit = last;  // estimate of l at the largest sampled index
    // 0 < l < infinity must be EVIDENCED, not merely assumed from bounded spread: a ratio
    // slowly decaying to 0 (e.g. q_n = 1/(ln n)^2) or growing to infinity stays finite and
    // positive over any window, yet its limit is NOT in (0, infinity). Probe q_n at
    // geometrically spaced indices and require the successive probe ratios to PLATEAU near 1
    // (a settled positive limit); a persistent multiplicative trend (probe ratios staying off
    // 1) signals q_n -> 0 or infinity, so the hypothesis fails and the verdict is inconclusive.
    bool settled = false;
    if (samples >= 8) {
        const std::optional<double> p0 = ratio_at(samples);
        const std::optional<double> p1 = ratio_at(samples / 2);
        const std::optional<double> p2 = ratio_at(samples / 4);
        const std::optional<double> p3 = ratio_at(samples / 8);
        if (p0 && p1 && p2 && p3 && *p1 > 0.0 && *p2 > 0.0 && *p3 > 0.0) {
            constexpr double plateau_lo = 0.85;
            constexpr double plateau_hi = 1.15;
            const double r0 = *p0 / *p1;
            const double r1 = *p1 / *p2;
            const double r2 = *p2 / *p3;
            // The steps between probes must die away, as they do towards a limit.
            const double d0 = std::fabs(*p0 - *p1);
            const double d1 = std::fabs(*p1 - *p2);
            const double d2 = std::fabs(*p2 - *p3);
            const double noise = 1e-9 * *p0;
            const bool shrinking =
                (d0 <= noise || d0 <= 0.6 * d1) && (d1 <= noise || d1 <= 0.6 * d2);
            settled = shrinking && r0 > plateau_lo && r0 < plateau_hi && r1 > plateau_lo &&
                      r1 < plateau_hi && r2 > plateau_lo && r2 < plateau_hi;
        }
    }
    if (settled && (b_behaviour == Verdict::converges || b_behaviour == Verdict::diverges)) {
        result.verdict = b_behaviour;  // 0 < l < infinity evidenced => mirror the reference
    } else {
        result.verdict = Verdict::inconclusive;
    }
    return result;
}

auto cauchy_condensation_test(const RealSequence& a, std::int64_t samples) -> Result<Verdict> {
    if (samples < 2) {
        return make_error<Verdict>(MathError::domain_error);
    }
    if (samples > kMaxSeriesSamples) {
        return make_error<Verdict>(MathError::not_implemented);
    }
    // Precondition: a_n >= 0 and non-increasing on the sampled range [1, samples].
    constexpr double mono_eps = 1e-12;
    double prev = a(1);
    if (!(prev >= 0.0)) {
        return make_error<Verdict>(MathError::domain_error);
    }
    for (std::int64_t n = 2; n <= samples; ++n) {
        const double cur = a(n);
        if (!(cur >= 0.0)) {
            return make_error<Verdict>(MathError::domain_error);  // negative term
        }
        if (cur > prev + mono_eps) {
            return make_error<Verdict>(MathError::domain_error);  // not non-increasing
        }
        prev = cur;
    }
    // Condensed series c_k = 2^k a(2^k); Sum a_n and Sum c_k share convergence. A finite
    // sample can only certify the two DECISIVE regimes -- so we examine the successive
    // condensed-term ratios r_k = c_{k+1}/c_k across an asymptotic window:
    //
    //   * every r_k <= conv_ratio (clear geometric decay, as for 1/n^p, p>1, whose condensed
    //     ratio is the constant 2^{1-p} < 1)                                => converges;
    //   * every r_k >= div_ratio  (condensed terms do NOT shrink to 0, as for the harmonic
    //     1/n whose condensed terms are all 1, or a growing 1/n^p, p<1)     => diverges
    //     (nth-term test on the condensed series);
    //   * otherwise -- a SUB-GEOMETRIC decay (r_k -> 1 from below, as for the Bertrand series
    //     1/(n (ln n)^p) whose condensed terms decay like 1/k^p) -- the sampled window cannot
    //     certify either regime                                             => inconclusive.
    //
    // The window is asymptotic (k in [k_lo, k_hi]) so small-index transients don't mislead;
    // 2^k stays inside int64 for k <= 50. This is a NUMERICAL (sampled) determination.
    const auto condensed_term = [&a](std::int64_t k) -> double {
        const auto idx =
            static_cast<std::int64_t>(std::uint64_t{1} << static_cast<unsigned>(k));  // 2^k
        return static_cast<double>(idx) * a(idx);
    };
    constexpr std::int64_t k_lo = 16;
    constexpr std::int64_t k_hi = 50;
    constexpr double conv_ratio = 0.85;       // per-step decay this strong => geometric-like
    constexpr double div_ratio = 1.0 - 1e-6;  // terms not shrinking => nth-term divergence
    bool all_geometric = true;   // every window ratio <= conv_ratio (clear geometric decay)
    bool none_shrinking = true;  // every window ratio >= div_ratio (terms do not tend to 0)
    bool saw_ratio = false;
    double prev_c = condensed_term(k_lo);
    for (std::int64_t k = k_lo + 1; k <= k_hi; ++k) {
        if (prev_c <= 0.0) {
            // Condensed terms have vanished (rapid decay underflowing to 0) => summable.
            return Verdict::converges;
        }
        const double c = condensed_term(k);
        const double r = c / prev_c;
        if (!std::isfinite(r) || r < 0.0) {
            return Verdict::inconclusive;
        }
        saw_ratio = true;
        if (r > conv_ratio) {
            all_geometric = false;
        }
        if (r < div_ratio) {
            none_shrinking = false;
        }
        prev_c = c;
    }
    if (!saw_ratio) {
        return Verdict::inconclusive;
    }
    if (all_geometric) {
        return Verdict::converges;  // condensed terms decay at least geometrically
    }
    if (none_shrinking) {
        return Verdict::diverges;  // condensed terms do not tend to 0 (nth-term test)
    }
    return Verdict::inconclusive;  // sub-geometric decay: undecidable on the sampled window
}
namespace {

// b is non-increasing or non-decreasing on [1, last].
[[nodiscard]] auto is_monotone(const RealSequence& b, std::int64_t last) -> bool {
    bool rises = false;
    bool falls = false;
    double previous = b(1);
    for (std::int64_t n = 2; n <= last; ++n) {
        const double next = b(n);
        if (!std::isfinite(next)) {
            return false;
        }
        const double slack = 1e-12 * std::fabs(previous);
        rises = rises || next > previous + slack;
        falls = falls || next < previous - slack;
        previous = next;
    }
    return !(rises && falls);
}

[[nodiscard]] auto has_shrunk(double now, double before) -> bool {
    return now == 0.0 || now <= 0.85 * before;
}

}  // namespace

auto dirichlet_test(const RealSequence& a, const RealSequence& b, std::int64_t samples)
    -> Verdict {
    if (samples < 4 || samples > kMaxSeriesSamples) {
        return Verdict::inconclusive;
    }
    // A bounded partial sum has all but reached its largest size by half way.
    double partial = 0.0;
    double max_first = 0.0;
    double max_second = 0.0;
    const std::int64_t half = samples / 2;
    for (std::int64_t n = 1; n <= samples; ++n) {
        partial += a(n);
        if (!std::isfinite(partial)) {
            return Verdict::inconclusive;
        }
        double& largest = n <= half ? max_first : max_second;
        largest = std::max(largest, std::fabs(partial));
    }
    const bool bounded = max_second <= 1.01 * max_first;
    const bool to_zero = has_shrunk(std::fabs(b(samples)), std::fabs(b(half)));
    return bounded && to_zero && is_monotone(b, samples) ? Verdict::converges
                                                         : Verdict::inconclusive;
}

auto abel_test(const RealSequence& a, const RealSequence& b, std::int64_t samples) -> Verdict {
    if (samples < 4 || samples > kMaxSeriesSamples) {
        return Verdict::inconclusive;
    }
    const std::int64_t half = samples / 2;
    // The increment of the partial sum and the largest term over (first - 1, last].
    const auto window = [&a](std::int64_t first, std::int64_t last) {
        double sum = 0.0;
        double largest = 0.0;
        for (std::int64_t n = first; n <= last; ++n) {
            const double term = a(n);
            sum += term;
            largest = std::isfinite(term) ? std::max(largest, std::fabs(term))
                                          : std::numeric_limits<double>::infinity();
        }
        return std::pair{std::fabs(sum), largest};
    };
    const auto before = window(half + 1, samples);
    const auto after = window(samples + 1, 2 * samples);
    const bool sum_converges = std::isfinite(before.second) && std::isfinite(after.second) &&
                               has_shrunk(after.first, before.first) &&
                               has_shrunk(after.second, before.second);
    const bool b_converges = has_shrunk(std::fabs(b(2 * samples) - b(samples)),
                                        std::fabs(b(samples) - b(half))) &&
                             is_monotone(b, 2 * samples);
    return sum_converges && b_converges ? Verdict::converges : Verdict::inconclusive;
}

auto p_series_test(const Rational& p) -> Verdict {
    // Sum 1/n^p converges iff p > 1 (den > 0 canonical, so p > 1 iff num > den), else
    // diverges. Sharp threshold -- exact over Q, never inconclusive.
    return (p.numerator() > p.denominator()) ? Verdict::converges : Verdict::diverges;
}

auto bertrand_test(const Rational& p) -> Verdict {
    // Sum_{n>=2} 1/(n (ln n)^p) converges iff p > 1, else diverges (including p == 1, where
    // Sum 1/(n ln n) diverges). The known logarithmic-scale threshold -- exact over Q.
    return (p.numerator() > p.denominator()) ? Verdict::converges : Verdict::diverges;
}

// --- Lyapunov equations -----------------------------------------------------

auto lyapunov_solve(const Matrix& a, const Matrix& q) -> Result<Matrix> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (q.rows() != a.rows() || q.cols() != a.cols()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (a.rows() > kMaxLyapunovSize) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    const std::size_t n = a.rows();
    const Matrix id = Matrix::identity(n);
    return a.transpose().and_then([&](const auto& at) -> Result<Matrix> {
        // K = I (x) A^T + A^T (x) I  (column-major vec convention).
        return kron(id, at).and_then([&](const auto& k_left) -> Result<Matrix> {
            return kron(at, id).and_then([&](const auto& k_right) { return k_left.add(k_right); }).and_then([&](const auto& k) -> Result<Matrix> {
                // -vec(Q)
                return neg_vec(q).and_then([&](const auto& rhs) {
                    // singular Kronecker sum => domain_error
                    return k.solve(rhs);
                }).and_then([&](const auto& x) -> Result<Matrix> { return unvec(x, n); });
            });
        });
    });
}

auto stein_solve(const Matrix& a, const Matrix& q) -> Result<Matrix> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (q.rows() != a.rows() || q.cols() != a.cols()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (a.rows() > kMaxLyapunovSize) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    const std::size_t n = a.rows();
    return a.transpose().and_then([&](const auto& at) {
        // K = A^T (x) A^T - I_{n^2}.
        return kron(at, at);
    }).and_then([&](const auto& kk) -> Result<Matrix> {
        const Matrix big_id = Matrix::identity(n * n);
        return kk.subtract(big_id).and_then([&](const auto& k) -> Result<Matrix> {
            // -vec(Q)
            return neg_vec(q).and_then([&](const auto& rhs) { return k.solve(rhs); }).and_then([&](const auto& x) -> Result<Matrix> { return unvec(x, n); });
        });
    });
}

auto is_stable_lyapunov(const Matrix& a) -> Result<bool> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<bool>(MathError::domain_error);
    }
    const Matrix q = Matrix::identity(a.rows());  // Q = I (positive definite)
    using Solution = std::optional<Matrix>;
    // A singular Kronecker sum (an eigenvalue pair summing to zero) cannot occur for a
    // Hurwitz A, so a domain_error here means A is NOT asymptotically stable.
    return lyapunov_solve(a, q).transform([](Matrix p) { return Solution{std::move(p)}; }).or_else([](MathError e) {
        return e == MathError::domain_error ? Result<Solution>{std::nullopt} : make_error<Solution>(e);
    }).and_then([](const Solution& p) { return p ? is_positive_definite(*p) : Result<bool>{false}; });
}

auto stability_cross_check(const Matrix& a) -> Result<StabilityCrossCheck> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<StabilityCrossCheck>(MathError::domain_error);
    }
    return is_stable_lyapunov(a).and_then([&](const auto& lyap) -> Result<StabilityCrossCheck> {
        // nimblecas.dynamics, exact Routh-Hurwitz
        return is_asymptotically_stable(a).and_then([&](const auto& routh) -> Result<StabilityCrossCheck> {
            StabilityCrossCheck out;
            out.lyapunov_stable = lyap;
            out.routh_hurwitz_stable = routh;
            out.agree = (lyap == routh);
            return std::move(out);
        });
    });
}

auto lyapunov_exponent(std::span<const Matrix> jacobians) -> Result<double> {
    if (jacobians.empty()) {
        return make_error<double>(MathError::domain_error);
    }
    const std::size_t n = jacobians.front().rows();
    if (n < 1) {
        return make_error<double>(MathError::domain_error);
    }
    for (const Matrix& j : jacobians) {
        if (!j.is_square() || j.rows() != n) {
            return make_error<double>(MathError::domain_error);
        }
    }
    // product = J_k ... J_1 scaled to Frobenius norm 1, the scales accumulated as logarithms.
    std::vector<std::vector<double>> product(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        product.at(i).at(i) = 1.0 / std::sqrt(static_cast<double>(n));
    }
    double sum_log = 0.0;
    for (const Matrix& j : jacobians) {
        std::vector<std::vector<double>> next(n, std::vector<double>(n, 0.0));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < n; ++k) {
                const double entry = to_double(j.at(i, k));
                for (std::size_t c = 0; c < n; ++c) {
                    next.at(i).at(c) += entry * product.at(k).at(c);
                }
            }
        }
        double norm = 0.0;
        for (const auto& row : next) {
            for (const double x : row) {
                norm = std::hypot(norm, x);
            }
        }
        if (norm == 0.0) {
            return -std::numeric_limits<double>::infinity();  // total contraction
        }
        sum_log += std::log(norm);
        for (auto& row : next) {
            for (double& x : row) {
                x /= norm;
            }
        }
        product = std::move(next);
    }
    return sum_log / static_cast<double>(jacobians.size());
}

}  // namespace nimblecas
