// NimbleCAS sequence acceleration / extrapolation (ROADMAP §7).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] everywhere.
//
// Richardson extrapolation, Romberg integration, Aitken's Δ² process and Wynn's
// epsilon algorithm are all RATIONAL LINEAR COMBINATIONS of their inputs. The key
// consequence for a CAS is HONESTY about exactness:
//
// ── HONESTY BOUNDARY (documented and enforced by the API split) ─────────────────────
//   * On EXACT rational inputs (a `Rational` sequence, or a rational integrand sampled
//     at rational abscissae) every routine here is EXACT over Q — the outputs are pure
//     reduced fractions produced by add/sub/mul/div of rationals, with NO rounding.
//     These are the `*_exact` / `Rational`-overload paths.
//   * On `double`-valued functions the same algebra runs in IEEE-754 and is therefore
//     NUMERICAL. Extrapolation ACCELERATES convergence ONLY when the assumed asymptotic
//     error expansion actually holds (i.e. the data is smooth); for rough or noisy data
//     it can AMPLIFY error rather than remove it. No universal-acceleration claim is made.
//   * A stalled sequence makes the Aitken/epsilon denominator (Δ², or an ε difference)
//     ZERO. That is reported as MathError::domain_error on the railway — never a wrong
//     result, never a silent NaN.
//
// Every failure travels the railway (Result<T> / MathError); nothing throws. All exact
// paths are overflow-checked through Rational's own guarded arithmetic (Rule 32).

export module nimblecas.extrapolation;

import std;
import nimblecas.core;
import nimblecas.ratpoly;   // Rational — exact reduced int64 fraction

export namespace nimblecas {

// Limits. The table methods (richardson_tableau, wynn_epsilon, levin_*, theta, rho) take at
// most 2048 terms and euler_transform 1024; richardson_derivative takes at most 60 levels and
// romberg 24, since level i costs 2^i evaluations. Beyond these the answer is not_implemented.
// The double forms refuse a NaN or infinite argument or sample (domain_error) and report a
// result that leaves the range of a double as overflow. An empty function is domain_error.

// ---------------------------------------------------------------------------
// Function-sampling callbacks.
// ---------------------------------------------------------------------------
// Numerical scalar function R -> R (IEEE-754).
using RealFunction = std::function<double(double)>;
// Exact scalar function Q -> Q, on the railway (so an integrand undefined at a point,
// or one that overflows int64, can report it rather than fabricate a value).
using ExactFunction = std::function<Result<Rational>(const Rational&)>;

// ---------------------------------------------------------------------------
// Extrapolation tableaux (lower-triangular). table[i] has length i+1; column j is
// the j-th extrapolation level and `best` is the fully-extrapolated corner
// table[n-1][n-1].
// ---------------------------------------------------------------------------
struct RationalTableau {
    std::vector<std::vector<Rational>> table;  // EXACT over Q
    Rational best;
};
struct DoubleTableau {
    std::vector<std::vector<double>> table;    // NUMERICAL (IEEE-754)
    double best{};
};

// ===========================================================================
// RICHARDSON EXTRAPOLATION.
// ===========================================================================
// Given A(h) = A + c_1 h^p + c_2 h^{2p} + ... a single step combines A(h) and the
// refined A(h/r) to cancel the leading h^p term:
//     A_new = (r^p A(h/r) - A(h)) / (r^p - 1).
// EXACT over Q (r, p integers -> r^p integer -> a rational linear combination). The
// refinement ratio r must be >= 2 and the leading order p >= 1 (else domain_error).
[[nodiscard]] auto richardson_step(const Rational& a_h, const Rational& a_hr,
                                   std::int64_t r, std::int64_t p) -> Result<Rational>;
// NUMERICAL double form; r may be any real > 1 and p any real > 0 (uses std::pow).
[[nodiscard]] auto richardson_step(double a_h, double a_hr, double r, double p) -> Result<double>;

// Full iterated Richardson/Neville tableau over a sequence of approximations
// a = [A(h_0), A(h_0/r), A(h_0/r^2), ...] (successive refinement by the factor r),
// with successive error orders p, 2p, 3p, ... The recurrence per column j >= 1 is
//     T[i][j] = T[i][j-1] + (T[i][j-1] - T[i-1][j-1]) / (r^{p j} - 1).
// EXACT over Q. Fails with domain_error on an empty sequence, r < 2, or p < 1, and
// propagates Rational overflow.
[[nodiscard]] auto richardson_tableau(std::span<const Rational> a, std::int64_t r,
                                      std::int64_t p) -> Result<RationalTableau>;
// NUMERICAL double form; requires r > 1 and p > 0.
[[nodiscard]] auto richardson_tableau(std::span<const double> a, double r, double p)
    -> Result<DoubleTableau>;

// Richardson-accelerated numerical derivative. Central differences
// D(h) = (f(x+h) - f(x-h)) / (2h) have an error expansion in EVEN powers h^2, h^4, ...
// so the tableau is built with refinement r = 2 and leading order p = 2 on
// D(h_0), D(h_0/2), ..., D(h_0/2^levels). `best` is the extrapolated estimate.
// NUMERICAL: accelerates for smooth f, but very small h eventually loses accuracy to
// cancellation — extrapolating from a moderate h_0 is the point of the method.
[[nodiscard]] auto richardson_derivative(const RealFunction& f, double x, double h0,
                                         std::size_t levels) -> Result<DoubleTableau>;
// EXACT form for a rational function sampled at rational points: for a polynomial (or
// any rational f whose central-difference error expansion terminates) enough levels
// recover the derivative value EXACTLY over Q.
[[nodiscard]] auto richardson_derivative_exact(const ExactFunction& f, const Rational& x,
                                               const Rational& h0, std::size_t levels)
    -> Result<RationalTableau>;

// ===========================================================================
// ROMBERG INTEGRATION — Richardson applied to the composite trapezoidal rule.
// ===========================================================================
// Build R[i][0] = T(h_i), the composite trapezoid on 2^i sub-intervals of [a,b]
// (successive halving, reusing the previous level's points), then Richardson columns
// with r = 2, p = 2 (the Euler–Maclaurin error is even in h). `best` = R[levels][levels].
// The double form is NUMERICAL. Fails with domain_error on b < a.
[[nodiscard]] auto romberg(const RealFunction& f, double a, double b, std::size_t levels)
    -> Result<DoubleTableau>;
// EXACT form: when the integrand is rational-valued at the (rational) trapezoid
// abscissae the whole tableau is EXACT over Q — e.g. ∫_0^1 x^2 dx resolves to 1/3 after
// the first Richardson column (that column is Simpson's rule, exact for cubics). Fails
// with domain_error on b < a and propagates Rational overflow / any error from f.
[[nodiscard]] auto romberg_exact(const ExactFunction& f, const Rational& a, const Rational& b,
                                 std::size_t levels) -> Result<RationalTableau>;

// ===========================================================================
// AITKEN'S Δ² PROCESS — accelerate a linearly-convergent sequence.
// ===========================================================================
// x_n' = x_n - (Δx_n)^2 / (Δ² x_n),  Δx_n = x_{n+1}-x_n,  Δ² x_n = x_{n+2}-2x_{n+1}+x_n.
// Returns the accelerated sequence (length n-2). EXACT over Q. Fails with domain_error
// if the input has fewer than 3 terms, or if any Δ² x_n == 0 (a stalled window — the
// denominator would vanish; reported, never divided).
[[nodiscard]] auto aitken(std::span<const Rational> x) -> Result<std::vector<Rational>>;
// NUMERICAL double form (guards an exact-zero Δ²; a merely tiny Δ² is the noise-
// amplification regime the honesty note warns about, not an error).
[[nodiscard]] auto aitken(std::span<const double> x) -> Result<std::vector<double>>;

// ===========================================================================
// SHANKS TRANSFORMATION / WYNN'S EPSILON ALGORITHM.
// ===========================================================================
// The epsilon table on a sequence of partial sums s = [S_0, S_1, ..., S_{N-1}]:
//   ε_{-1}^{(n)} = 0,  ε_0^{(n)} = S_n,
//   ε_{k+1}^{(n)} = ε_{k-1}^{(n+1)} + 1 / (ε_k^{(n+1)} - ε_k^{(n)}).
// The even-order columns hold the accelerated estimates (ε_2 is the Shanks transform,
// generalising Aitken). Returns the deepest even-column entry — the most accelerated
// value. EXACT over Q. Fails with domain_error if N < 3, or if any ε difference in the
// recurrence is 0 (a stalled sequence — division by zero, reported not performed).
[[nodiscard]] auto wynn_epsilon(std::span<const Rational> s) -> Result<Rational>;
// NUMERICAL double form (guards an exact-zero ε difference).
[[nodiscard]] auto wynn_epsilon(std::span<const double> s) -> Result<double>;

// ===========================================================================
// LEVIN TRANSFORMS (u-, t-, v-).
// ===========================================================================
// Nonlinear sequence transforms built from the partial sums s_n and an explicit
// remainder estimate ω_n. With the sequence viewed as 1-indexed (first partial sum is
// s_1, term Δs_n = s_n - s_{n-1}) the three classic remainder estimates are:
//   * t:  ω_n = Δs_n                              (Levin t-transform),
//   * u:  ω_n = n · Δs_n                          (Levin u-transform),
//   * v:  ω_n = Δs_n · Δs_{n+1} / (Δs_n - Δs_{n+1})   (Levin v-transform).
// Each returns the top-order transform 𝓛_{k}^{(0)} = Σ_j w_j s_j/ω_j / Σ_j w_j/ω_j with
// w_j = (-1)^j C(k,j) (j+1)^{k-1} — a pure RATIONAL LINEAR-FRACTIONAL combination, hence
// EXACT over Q on rational inputs. These are among the most powerful accelerators for
// BOTH linearly and logarithmically convergent series, but like every nonlinear
// transform they carry NO universal-convergence guarantee: on data that violates the
// implied remainder model they may fail to accelerate (or, in double, amplify rounding).
// Fails with domain_error on too-short input (t/u need >= 2 terms, v needs >= 3), a zero
// remainder estimate ω_n, or a vanishing final denominator; propagates Rational overflow.
[[nodiscard]] auto levin_t(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto levin_u(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto levin_v(std::span<const Rational> s) -> Result<Rational>;
// NUMERICAL double forms (same contract; the model-violation caveat above applies).
[[nodiscard]] auto levin_t(std::span<const double> s) -> Result<double>;
[[nodiscard]] auto levin_u(std::span<const double> s) -> Result<double>;
[[nodiscard]] auto levin_v(std::span<const double> s) -> Result<double>;

// ===========================================================================
// EULER TRANSFORMATION of an alternating series.
// ===========================================================================
// For an alternating series Σ_{k>=0} (-1)^k a_k with magnitudes a = [a_0, ..., a_{N-1}],
// the Euler transform reweights by iterated forward differences:
//   E = Σ_{k=0}^{N-1} D_k / 2^{k+1},   D_k = Σ_{i=0}^{k} (-1)^i C(k,i) a_i.
// EXACT over Q (only halvings and integer-binomial-weighted rational sums — no division
// by a data-dependent quantity, so it never stalls). Fails with domain_error only on an
// empty input; propagates Rational overflow (large binomials). NUMERICAL in the double
// form. Accelerates alternating series well; it is not meant for same-sign series (use
// van_wijngaarden first).
[[nodiscard]] auto euler_transform(std::span<const Rational> a) -> Result<Rational>;
[[nodiscard]] auto euler_transform(std::span<const double> a) -> Result<double>;

// ===========================================================================
// THETA ALGORITHM (Brezinski).
// ===========================================================================
// θ_{-1}^{(n)} = 0, θ_0^{(n)} = s_n, and
//   θ_{2k+1}^{(n)} = θ_{2k-1}^{(n+1)} + 1 / Δθ_{2k}^{(n)},
//   θ_{2k+2}^{(n)} = θ_{2k}^{(n+1)} + (Δθ_{2k}^{(n+1)} · Δθ_{2k+1}^{(n+1)}) / Δ²θ_{2k+1}^{(n)},
// where Δ acts on the upper index. The even columns hold the accelerated estimates;
// θ returns the deepest even-column entry. More robust than Wynn ε for some sequences,
// but still a nonlinear transform with NO universal-convergence guarantee. EXACT over Q.
// Needs >= 4 terms for θ_2 (else domain_error). A vanishing denominator STOPS the table
// early and returns the best even column already formed; it is a domain_error only if no
// acceleration column (beyond θ_0) could be formed at all.
[[nodiscard]] auto theta(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto theta(std::span<const double> s) -> Result<double>;

// ===========================================================================
// RHO ALGORITHM (Wynn), for LOGARITHMICALLY convergent sequences.
// ===========================================================================
// ρ_{-1}^{(n)} = 0, ρ_0^{(n)} = s_n, and
//   ρ_{k+1}^{(n)} = ρ_{k-1}^{(n+1)} + (x_{n+k+1} - x_n) / (ρ_k^{(n+1)} - ρ_k^{(n)}),
// with the auxiliary abscissae taken as the index positions x_n = n by default, so the
// step x_{n+k+1} - x_n reduces to the integer (k+1). The even columns hold the estimates;
// ρ returns the deepest even-column entry. Designed for logarithmic convergence (where
// ε/Aitken struggle); still nonlinear, no universal guarantee. EXACT over Q. Needs >= 3
// terms (else domain_error). Same stall policy as theta: a zero denominator stops the
// table and returns the best even column, domain_error only if none was formed.
[[nodiscard]] auto rho(std::span<const Rational> s) -> Result<Rational>;
[[nodiscard]] auto rho(std::span<const double> s) -> Result<double>;

// ===========================================================================
// VAN WIJNGAARDEN TRANSFORMATION.
// ===========================================================================
// Condenses a slowly-convergent series of POSITIVE terms Σ_{n>=1} a_n (input a = [a_1,
// ..., a_N], 1-indexed) into an alternating series Σ_{k>=1} (-1)^{k-1} b_k with the SAME
// sum, where b_k = Σ_{j>=0} 2^j a_{2^j k} (each b_k truncated to the terms available in
// the input). Returns the magnitudes b = [b_1, ..., b_N]; feed them straight into
// euler_transform (whose Σ (-1)^k b_{k+1} matches the (-1)^{k-1} sign pattern). EXACT over
// Q (only powers of two and rational sums — never divides). Fails with domain_error on an
// empty input; propagates overflow if an index 2^j k exceeds int64.
[[nodiscard]] auto van_wijngaarden(std::span<const Rational> a) -> Result<std::vector<Rational>>;
[[nodiscard]] auto van_wijngaarden(std::span<const double> a) -> Result<std::vector<double>>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

// base^exp as an EXACT Rational (exp >= 0), overflow-checked through Rational::multiply.
[[nodiscard]] auto rat_int_pow(std::int64_t base, std::int64_t exp) -> Result<Rational> {
    return try_fold(std::views::iota(std::int64_t{0}, exp), Rational::from_int(1),
                    [b = Rational::from_int(base)](const Rational& acc, std::int64_t) { return acc.multiply(b); });
}

// a / b, where a zero b is a domain_error: a recurrence that stalls.
[[nodiscard]] auto ratio(const Rational& a, const Rational& b) -> Result<Rational> {
    return b.is_zero() ? make_error<Rational>(MathError::domain_error) : a.divide(b);
}

// Build the Richardson/Neville columns from a column-0 vector, refinement r, order p.
// Shared by richardson_tableau, richardson_derivative_exact and romberg_exact.
[[nodiscard]] auto build_columns_exact(std::vector<Rational> col0, std::int64_t r,
                                       std::int64_t p) -> Result<RationalTableau> {
    const std::size_t n = col0.size();
    if (n == 0 || r < 2 || p < 1) {
        return make_error<RationalTableau>(MathError::domain_error);
    }
    std::vector<std::vector<Rational>> t(n);
    for (std::size_t i = 0; i < n; ++i) {
        t[i].resize(i + 1);
        t[i][0] = col0[i];
    }
    // denom = r^{p*j} - 1  (>= 3 for r>=2, p>=1, j>=1; never zero, but guarded).
    const auto divisor = [&](std::size_t j) -> Result<Rational> {
        std::int64_t exp = 0;
        if (__builtin_mul_overflow(p, static_cast<std::int64_t>(j), &exp)) {
            return make_error<Rational>(MathError::overflow);
        }
        return rat_int_pow(r, exp) - Rational::from_int(1);
    };
    return try_for_each(std::views::iota(1UZ, n), [&](std::size_t j) {
        const std::size_t before = j - 1;
        return divisor(j).and_then([&](const Rational& denom) {
            return try_for_each(std::views::iota(j, n), [&](std::size_t i) {
                const Rational& finer = t[i][before];
                return finer.subtract(t[i - 1][before])
                    .and_then([&](const Rational& diff) { return finer + ratio(diff, denom); })
                    .transform(assign_to(t[i][j]));
            });
        });
    }).transform([&] {
        const Rational best = t.back().back();
        return RationalTableau{.table = std::move(t), .best = best};
    });
}

// Numerical (double) counterpart of build_columns_exact.
[[nodiscard]] auto build_columns_double(std::vector<double> col0, double r, double p)
    -> Result<DoubleTableau> {
    const std::size_t n = col0.size();
    if (n == 0 || !(r > 1.0) || !(p > 0.0)) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    std::vector<std::vector<double>> t(n);
    for (std::size_t i = 0; i < n; ++i) {
        t[i].assign(i + 1, 0.0);
        t[i][0] = col0[i];
    }
    for (std::size_t j = 1; j < n; ++j) {
        const double denom = std::pow(r, p * static_cast<double>(j)) - 1.0;
        if (denom == 0.0) {
            return make_error<DoubleTableau>(MathError::domain_error);
        }
        for (std::size_t i = j; i < n; ++i) {
            t[i][j] = t[i][j - 1] + (t[i][j - 1] - t[i - 1][j - 1]) / denom;
        }
    }
    const double best = t[n - 1][n - 1];
    return DoubleTableau{.table = std::move(t), .best = best};
}

}  // namespace

// --- Richardson single step -------------------------------------------------

auto richardson_step(const Rational& a_h, const Rational& a_hr, std::int64_t r,
                     std::int64_t p) -> Result<Rational> {
    if (r < 2 || p < 1) {
        return make_error<Rational>(MathError::domain_error);
    }
    return rat_int_pow(r, p).and_then([&](const Rational& factor) {
        // num = r^p * A(h/r) - A(h);  denom = r^p - 1.
        return (factor.multiply(a_hr) - a_h).and_then([&](const Rational& num) {
            return factor.subtract(Rational::from_int(1)).and_then([&](const Rational& denom) { return ratio(num, denom); });
        });
    });
}

auto richardson_step_on_doubles(double a_h, double a_hr, double r, double p) -> Result<double> {
    if (!(r > 1.0) || !(p > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double factor = std::pow(r, p);
    const double denom = factor - 1.0;
    if (denom == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    return (factor * a_hr - a_h) / denom;
}

// --- Richardson tableau -----------------------------------------------------

auto richardson_tableau(std::span<const Rational> a, std::int64_t r, std::int64_t p)
    -> Result<RationalTableau> {
    if (a.size() > 2048) {
        return make_error<RationalTableau>(MathError::not_implemented);
    }
    if (a.empty()) {
        return make_error<RationalTableau>(MathError::domain_error);
    }
    return build_columns_exact(std::vector<Rational>(a.begin(), a.end()), r, p);
}

auto richardson_tableau_on_doubles(std::span<const double> a, double r, double p) -> Result<DoubleTableau> {
    if (a.empty()) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    return build_columns_double(std::vector<double>(a.begin(), a.end()), r, p);
}

// --- Richardson-accelerated derivative --------------------------------------

auto richardson_derivative_on_doubles(const RealFunction& f, double x, double h0, std::size_t levels) -> Result<DoubleTableau> {
    if (levels > 60) {
        return make_error<DoubleTableau>(MathError::not_implemented);
    }
    if (h0 == 0.0) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    std::vector<double> col0(levels + 1);
    double h = h0;
    for (std::size_t i = 0; i <= levels; ++i) {
        col0[i] = (f(x + h) - f(x - h)) / (2.0 * h);  // central difference D(h)
        h *= 0.5;                                      // refine h -> h/2
    }
    return build_columns_double(std::move(col0), 2.0, 2.0);
}

auto richardson_derivative_exact(const ExactFunction& f, const Rational& x, const Rational& h0,
                                 std::size_t levels) -> Result<RationalTableau> {
    if (!f) {
        return make_error<RationalTableau>(MathError::domain_error);
    }
    if (levels > 60) {
        return make_error<RationalTableau>(MathError::not_implemented);
    }
    if (h0.is_zero()) {
        return make_error<RationalTableau>(MathError::domain_error);
    }
    // D(h) = (f(x+h) - f(x-h)) / 2h
    const auto central = [&](const Rational& h) {
        return zip_results(x.add(h), x.subtract(h)).and_then(unpacked([&](const Rational& xp, const Rational& xm) {
            return f(xp).and_then([&](const Rational& fp) { return fp - f(xm); });
        })) / Rational::from_int(2).multiply(h);
    };
    return try_transform(std::views::iota(std::int64_t{0}, static_cast<std::int64_t>(levels) + 1), [&](std::int64_t i) {
        return (h0 / rat_int_pow(2, i)).and_then(central);  // h_i = h0 / 2^i
    }).and_then([](std::vector<Rational> col0) { return build_columns_exact(std::move(col0), 2, 2); });
}

// --- Romberg integration ----------------------------------------------------

auto romberg_on_doubles(const RealFunction& f, double a, double b, std::size_t levels) -> Result<DoubleTableau> {
    if (levels > 24) {
        return make_error<DoubleTableau>(MathError::not_implemented);
    }
    if (b < a) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    std::vector<double> col0(levels + 1);
    const double span = b - a;
    col0[0] = 0.5 * span * (f(a) + f(b));  // one-interval trapezoid T(h_0)
    for (std::size_t i = 1; i <= levels; ++i) {
        if (i >= 63) {  // guard BOTH shifts below: 1<<(i-1) and 1<<i (the latter needs i<=62)
            return make_error<DoubleTableau>(MathError::overflow);
        }
        const auto new_pts = static_cast<std::int64_t>(std::uint64_t{1} << (i - 1));
        const double h =
            span / static_cast<double>(std::uint64_t{1} << i);  // h_i = span/2^i
        double s = 0.0;
        for (std::int64_t k = 1; k <= new_pts; ++k) {
            s += f(a + static_cast<double>(2 * k - 1) * h);
        }
        col0[i] = 0.5 * col0[i - 1] + h * s;  // trapezoid refinement (reuses prior points)
    }
    return build_columns_double(std::move(col0), 2.0, 2.0);
}

auto romberg_exact(const ExactFunction& f, const Rational& a, const Rational& b,
                   std::size_t levels) -> Result<RationalTableau> {
    if (!f) {
        return make_error<RationalTableau>(MathError::domain_error);
    }
    if (levels > 24) {
        return make_error<RationalTableau>(MathError::not_implemented);
    }
    const Rational two = Rational::from_int(2);
    // The sum of f over the new midpoints x_k = a + (2k-1) h, k = 1..count.
    const auto midpoint_sum = [&](const Rational& h, std::int64_t count) {
        return try_fold(std::views::iota(std::int64_t{1}, count + 1), Rational{}, [&](const Rational& sum, std::int64_t k) {
            return (a + Rational::from_int(2 * k - 1).multiply(h)).and_then(f).and_then([&](const Rational& fx) { return sum.add(fx); });
        });
    };
    const auto trapezoids = [&](const Rational& span) {
        std::vector<Rational> col0(levels + 1);
        return f(a)
            .and_then([&](const Rational& fa) { return fa + f(b); })
            .and_then([&](const Rational& fsum) { return span.divide(two) * fsum; })  // T(h_0) = (span / 2) * (f(a) + f(b))
            .transform(assign_to(col0[0]))
            .and_then([&] {
                return try_for_each(std::views::iota(1UZ, levels + 1), [&](std::size_t i) {
                    const auto new_pts = static_cast<std::int64_t>(std::uint64_t{1} << (i - 1));  // levels <= 24
                    // T(h_i) = T(h_{i-1})/2 + h_i * S with h_i = span / 2^i.
                    return (span / rat_int_pow(2, static_cast<std::int64_t>(i))).and_then([&](const Rational& h) {
                        return midpoint_sum(h, new_pts).and_then([&](const Rational& s) {
                            return (col0[i - 1].divide(two) + h.multiply(s)).transform(assign_to(col0[i]));
                        });
                    });
                });
            })
            .transform([&] { return std::move(col0); });
    };
    return b.subtract(a)
        .and_then([](const Rational& span) {
            return span.numerator() < 0 ? make_error<Rational>(MathError::domain_error) : Result<Rational>{span};  // b < a
        })
        .and_then(trapezoids)
        .and_then([](std::vector<Rational> col0) { return build_columns_exact(std::move(col0), 2, 2); });
}

// --- Aitken's Δ² ------------------------------------------------------------

auto aitken(std::span<const Rational> x) -> Result<std::vector<Rational>> {
    if (x.size() < 3) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    return try_transform(x | std::views::adjacent<3>, [](const auto& window) {
        const auto& [x0, x1, x2] = window;
        return x1.subtract(x0).and_then([&](const Rational& dx) {  // Δx_n
            // Δ² x_n = Δx_{n+1} - Δx_n; a stalled window makes it vanish.
            return (x2.subtract(x1) - dx).and_then([&](const Rational& d2) {
                return d2.is_zero() ? make_error<Rational>(MathError::domain_error) : x0 - dx.multiply(dx) / d2;
            });
        });
    });
}

auto aitken_on_doubles(std::span<const double> x) -> Result<std::vector<double>> {
    if (x.size() < 3) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> out;
    out.reserve(x.size() - 2);
    for (std::size_t n = 0; n + 2 < x.size(); ++n) {
        const double dx = x[n + 1] - x[n];
        const double d2 = (x[n + 2] - x[n + 1]) - dx;
        if (d2 == 0.0) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        out.push_back(x[n] - (dx * dx) / d2);
    }
    return out;
}

// --- Wynn's epsilon algorithm -----------------------------------------------

auto wynn_epsilon(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    const std::size_t N = s.size();
    if (N < 3) {
        return make_error<Rational>(MathError::domain_error);
    }
    // cols[k][n] = ε_k^{(n)}; column k has length N - k. ε_{-1} is the zero column.
    std::vector<std::vector<Rational>> cols;
    cols.reserve(N);
    cols.emplace_back(s.begin(), s.end());  // ε_0 = S
    const Rational one = Rational::from_int(1);
    return try_for_each(std::views::iota(1UZ, N), [&](std::size_t k) {
        const auto& last = cols.back();
        return try_transform(std::views::iota(0UZ, N - k), [&](std::size_t n) {
            const std::size_t next = n + 1;
            // ε_{-1} term is 0 for k == 1; otherwise ε_{k-2}^{(n+1)}. A stalled sequence means 1/0.
            const Rational prev2 = (k >= 2) ? cols[k - 2][next] : Rational{};
            return last[next].subtract(last[n]).and_then([&](const Rational& denom) { return prev2 + ratio(one, denom); });
        }).transform([&](std::vector<Rational> col) { cols.push_back(std::move(col)); });
    }).transform([&] {
        // Deepest EVEN column holds the most-accelerated estimate; entry [0].
        const std::size_t k_best = ((N - 1) % 2 == 0) ? (N - 1) : (N - 2);
        return cols[k_best][0];
    });
}

auto wynn_epsilon_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 3) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<std::vector<double>> cols;
    cols.reserve(N);
    cols.emplace_back(s.begin(), s.end());
    for (std::size_t k = 1; k < N; ++k) {
        std::vector<double> col(N - k);
        for (std::size_t n = 0; n < N - k; ++n) {
            const double denom = cols[k - 1][n + 1] - cols[k - 1][n];
            if (denom == 0.0) {
                return make_error<double>(MathError::domain_error);
            }
            const double prev2 = (k >= 2) ? cols[k - 2][n + 1] : 0.0;
            col[n] = prev2 + 1.0 / denom;
        }
        cols.push_back(std::move(col));
    }
    const std::size_t k_best = ((N - 1) % 2 == 0) ? (N - 1) : (N - 2);
    return cols[k_best][0];
}

// ===========================================================================
// ADDITIONAL transforms: Levin (u/t/v), Euler, theta, rho, van Wijngaarden.
// ===========================================================================
namespace {

// Exact binomial coefficient C(k, j) as int64, overflow-checked (Rule 32).
[[nodiscard]] auto binom_i64(std::size_t k, std::size_t j) -> Result<std::int64_t> {
    if (j > k) {
        return std::int64_t{0};
    }
    const std::size_t jj = std::min(j, k - j);
    std::int64_t result = 1;
    for (std::size_t i = 0; i < jj; ++i) {
        std::int64_t prod = 0;
        const std::int64_t mul = static_cast<std::int64_t>(k - jj + 1 + i);
        if (__builtin_mul_overflow(result, mul, &prod)) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        result = prod / static_cast<std::int64_t>(i + 1);  // exact: running binomial
    }
    return result;
}

// Numerical binomial (no overflow railway — used only on the double paths).
[[nodiscard]] auto binom_double(std::size_t k, std::size_t j) -> double {
    if (j > k) {
        return 0.0;
    }
    const std::size_t jj = std::min(j, k - j);
    double result = 1.0;
    for (std::size_t i = 0; i < jj; ++i) {
        result = result * static_cast<double>(k - jj + 1 + i) / static_cast<double>(i + 1);
    }
    return result;
}

// Levin core: 𝓛_{L-1}^{(0)} = Σ_j w_j s_j/ω_j / Σ_j w_j/ω_j, w_j = (-1)^j C(k,j)(j+1)^{k-1}.
// EXACT over Q. s and ω must share length L >= 2.
[[nodiscard]] auto levin_core(std::span<const Rational> s, std::span<const Rational> omega)
    -> Result<Rational> {
    const std::size_t L = s.size();
    if (L < 2 || omega.size() != L) {
        return make_error<Rational>(MathError::domain_error);
    }
    const std::size_t k = L - 1;
    struct Sums {
        Rational num;
        Rational den;
    };
    // w_j / ω_j; the remainder estimate must be non-zero.
    const auto coefficient = [&](std::size_t j) -> Result<Rational> {
        if (omega[j].is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        const auto weight = binom_i64(k, j).transform(Rational::from_int) *
                            rat_int_pow(static_cast<std::int64_t>(j + 1), static_cast<std::int64_t>(k) - 1);  // (j+1)^{k-1}
        return (j % 2 == 1 ? -weight : weight) / omega[j];
    };
    return try_fold(std::views::iota(0UZ, L), Sums{}, [&](const Sums& sums, std::size_t j) {
        return coefficient(j).and_then([&](const Rational& coeff) {
            return (sums.num + coeff.multiply(s[j])).and_then([&](const Rational& num) {
                return sums.den.add(coeff).transform([&](const Rational& den) { return Sums{num, den}; });
            });
        });
    }).and_then([](const Sums& sums) { return ratio(sums.num, sums.den); });  // a zero is a degenerate weighting
}

// Numerical Levin core.
[[nodiscard]] auto levin_core_d(std::span<const double> s, std::span<const double> omega)
    -> Result<double> {
    const std::size_t L = s.size();
    if (L < 2 || omega.size() != L) {
        return make_error<double>(MathError::domain_error);
    }
    const std::size_t k = L - 1;
    double num = 0.0;
    double den = 0.0;
    for (std::size_t j = 0; j <= k; ++j) {
        if (omega[j] == 0.0) {
            return make_error<double>(MathError::domain_error);
        }
        double weight = binom_double(k, j) * std::pow(static_cast<double>(j + 1),
                                                      static_cast<double>(k) - 1.0);
        if (j % 2 == 1) {
            weight = -weight;
        }
        const double coeff = weight / omega[j];
        num += coeff * s[j];
        den += coeff;
    }
    if (den == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    return num / den;
}

// Forward differences a = [a_0 = s_0, a_i = s_i - s_{i-1}] over the partial sums (exact).
[[nodiscard]] auto exact_terms(std::span<const Rational> s) -> Result<std::vector<Rational>> {
    std::vector<Rational> a(s.begin(), s.end());
    return try_for_each(std::views::iota(1UZ, std::max(s.size(), 1UZ)), [&](std::size_t i) {
        return s[i].subtract(s[i - 1]).transform(assign_to(a[i]));
    }).transform([&] { return std::move(a); });
}

}  // namespace

// --- Levin transforms -------------------------------------------------------

auto levin_t(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    if (s.size() < 2) {
        return make_error<Rational>(MathError::domain_error);
    }
    return exact_terms(s).and_then([&](const std::vector<Rational>& a) { return levin_core(s, a); });  // ω_n = Δs_n
}

auto levin_u(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    if (s.size() < 2) {
        return make_error<Rational>(MathError::domain_error);
    }
    return exact_terms(s)
        .and_then([](const std::vector<Rational>& a) {
            // ω_n = n · Δs_n (1-indexed) = (i+1) · a_i
            return try_transform(std::views::iota(0UZ, a.size()), [&](std::size_t i) {
                return Rational::from_int(static_cast<std::int64_t>(i + 1)).multiply(a[i]);
            });
        })
        .and_then([&](const std::vector<Rational>& omega) { return levin_core(s, omega); });
}

auto levin_v(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    const std::size_t N = s.size();
    if (N < 3) {
        return make_error<Rational>(MathError::domain_error);
    }
    return exact_terms(s)
        .and_then([](const std::vector<Rational>& a) {
            // ω_i = a_i · a_{i+1} / (a_i - a_{i+1}), i = 0..N-2; paired with s_0..s_{N-2}.
            return try_transform(a | std::views::adjacent<2>, [](const auto& pair) {
                const auto& [now, next] = pair;
                return now.subtract(next).and_then([&](const Rational& diff) {
                    return diff.is_zero() ? make_error<Rational>(MathError::domain_error) : now.multiply(next) / diff;
                });
            });
        })
        .and_then([&](const std::vector<Rational>& omega) { return levin_core(s.first(N - 1), omega); });
}

auto levin_t_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 2) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> a(N);
    a[0] = s[0];
    for (std::size_t i = 1; i < N; ++i) {
        a[i] = s[i] - s[i - 1];
    }
    return levin_core_d(s, a);
}

auto levin_u_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 2) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> omega(N);
    omega[0] = s[0];  // (0+1) · a_0
    for (std::size_t i = 1; i < N; ++i) {
        omega[i] = static_cast<double>(i + 1) * (s[i] - s[i - 1]);
    }
    return levin_core_d(s, omega);
}

auto levin_v_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 3) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> a(N);
    a[0] = s[0];
    for (std::size_t i = 1; i < N; ++i) {
        a[i] = s[i] - s[i - 1];
    }
    std::vector<double> omega(N - 1);
    for (std::size_t i = 0; i + 1 < N; ++i) {
        const double diff = a[i] - a[i + 1];
        if (diff == 0.0) {
            return make_error<double>(MathError::domain_error);
        }
        omega[i] = a[i] * a[i + 1] / diff;
    }
    return levin_core_d(s.first(N - 1), omega);
}

// --- Euler transformation ---------------------------------------------------

auto euler_transform(std::span<const Rational> a) -> Result<Rational> {
    if (a.size() > 1024) {
        return make_error<Rational>(MathError::not_implemented);
    }
    if (a.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // D_k = Σ_{i=0}^{k} (-1)^i C(k,i) a_i.
    const auto difference = [&](std::size_t k) {
        return try_fold(std::views::iota(0UZ, k + 1), Rational{}, [&](const Rational& sum, std::size_t i) {
            const auto term = binom_i64(k, i).transform(Rational::from_int) * a[i];
            return sum + (i % 2 == 1 ? -term : term);
        });
    };
    return try_fold(std::views::iota(0UZ, a.size()), Rational{}, [&](const Rational& total, std::size_t k) {
        return total + difference(k) / rat_int_pow(2, static_cast<std::int64_t>(k) + 1);  // contribution D_k / 2^{k+1}
    });
}

auto euler_transform_on_doubles(std::span<const double> a) -> Result<double> {
    const std::size_t N = a.size();
    if (N == 0) {
        return make_error<double>(MathError::domain_error);
    }
    double total = 0.0;
    for (std::size_t k = 0; k < N; ++k) {
        double dk = 0.0;
        for (std::size_t i = 0; i <= k; ++i) {
            const double term = binom_double(k, i) * a[i];
            dk += (i % 2 == 1) ? -term : term;
        }
        total += dk / std::pow(2.0, static_cast<double>(k) + 1.0);
    }
    return total;
}

// --- Theta algorithm (Brezinski) --------------------------------------------

namespace {

using Columns = std::vector<std::vector<Rational>>;

// A column with the entries entry(0), entry(1), ..., each a Result<std::optional<Rational>>: empty
// when an entry is, because a divisor vanished and the recurrence stalls.
template <typename Entry>
[[nodiscard]] auto column_of(std::size_t length, const Entry& entry) -> Result<std::optional<std::vector<Rational>>> {
    std::vector<Rational> col(length);
    return try_find_first(std::views::iota(0UZ, length), [&](std::size_t n) {
        return entry(n).transform([&](const std::optional<Rational>& value) {
            col[n] = value.value_or(Rational{});
            return value ? std::nullopt : std::optional{n};
        });
    }).transform([&](const std::optional<std::size_t>& stalled) { return stalled ? std::nullopt : std::optional{std::move(col)}; });
}

// x_{j-2}^{(n+1)} + step / (x_{j-1}^{(n+1)} - x_{j-1}^{(n)}) for the next column j, with 0 for column -1.
[[nodiscard]] auto reciprocal_difference(const Columns& cols, std::size_t n, const Rational& step) -> Result<std::optional<Rational>> {
    const std::size_t next = n + 1;
    const Rational prev2 = cols.size() >= 2 ? cols[cols.size() - 2][next] : Rational{};
    return cols.back()[next].subtract(cols.back()[n]).and_then([&](const Rational& denom) -> Result<std::optional<Rational>> {
        if (denom.is_zero()) {
            return std::nullopt;
        }
        return (prev2 + step.divide(denom)).transform([](const Rational& value) { return std::optional{value}; });
    });
}

// Adds columns to cols while next_column(cols) gives one, then returns the first entry of the
// deepest even column; domain_error if only column 0 exists.
template <typename NextColumn>
[[nodiscard]] auto deepest_even_entry(Columns cols, const NextColumn& next_column) -> Result<Rational> {
    bool stalled = false;
    return try_while(std::move(cols), [&](const Columns&) { return !stalled; }, [&](Columns now) {
        return next_column(now).transform([&](std::optional<std::vector<Rational>> column) {
            stalled = !column;
            if (column) {
                now.push_back(*std::move(column));
            }
            return std::move(now);
        });
    }).and_then([](const Columns& all) {
        const std::size_t best = (all.size() - 1) / 2 * 2;
        return best == 0 ? make_error<Rational>(MathError::domain_error) : Result<Rational>{all[best].front()};
    });
}

}  // namespace

auto theta(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    if (s.size() < 4) {  // need θ_2, which consumes 4 partial sums
        return make_error<Rational>(MathError::domain_error);
    }
    const Rational one = Rational::from_int(1);
    const Rational two = Rational::from_int(2);
    // θ_j^{(n)} = θ_{j-2}^{(n+1)}
    //   + (Δθ_{j-2}^{(n+1)} · Δθ_{j-1}^{(n+1)}) / Δ²θ_{j-1}^{(n)} for an even j.
    const auto even_entry = [&](const Columns& cols, std::size_t n) {
        const auto older = std::span{cols[cols.size() - 2]}.subspan(n, 3);
        const auto last = std::span{cols.back()}.subspan(n, 3);
        const auto dprev2 = older[2].subtract(older[1]);
        const auto dprev1 = last[2].subtract(last[1]);
        return (last[2] - two.multiply(last[1]) + last[0]).and_then([&](const Rational& d2) -> Result<std::optional<Rational>> {
            if (d2.is_zero()) {
                return std::nullopt;
            }
            return (older[1] + dprev2 * dprev1 / d2).transform([](const Rational& value) { return std::optional{value}; });
        });
    };
    return deepest_even_entry({{s.begin(), s.end()}}, [&](const Columns& cols) {
        const std::size_t j = cols.size();
        const bool odd = j % 2 == 1;
        const std::size_t base = j >= 2 ? std::min(cols.back().size(), cols[j - 2].size()) : cols.back().size();
        const std::size_t shrink = odd ? 1U : 2U;
        if (base <= shrink) {
            return Result<std::optional<std::vector<Rational>>>{std::nullopt};  // no room for another column
        }
        // θ_j^{(n)} = θ_{j-2}^{(n+1)} + 1 / (θ_{j-1}^{(n+1)} - θ_{j-1}^{(n)}) for an odd j.
        return column_of(base - shrink, [&](std::size_t n) { return odd ? reciprocal_difference(cols, n, one) : even_entry(cols, n); });
    });
}

auto theta_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 4) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<std::vector<double>> cols;
    cols.emplace_back(s.begin(), s.end());
    bool stalled = false;
    for (std::size_t j = 1; !stalled; ++j) {
        const std::size_t l_prev = cols[j - 1].size();
        const std::size_t l_prev2 =
            (j >= 2) ? cols[j - 2].size() : std::numeric_limits<std::size_t>::max();
        const std::size_t base = std::min(l_prev, l_prev2);
        const std::size_t shrink = (j % 2 == 1) ? 1U : 2U;
        if (base <= shrink) {
            break;
        }
        const std::size_t l_new = base - shrink;
        std::vector<double> col(l_new);
        for (std::size_t n = 0; n < l_new; ++n) {
            if (j % 2 == 1) {
                const double denom = cols[j - 1][n + 1] - cols[j - 1][n];
                if (denom == 0.0) {
                    stalled = true;
                    break;
                }
                const double prev2 = (j >= 2) ? cols[j - 2][n + 1] : 0.0;
                col[n] = prev2 + 1.0 / denom;
            } else {
                const double dprev2 = cols[j - 2][n + 2] - cols[j - 2][n + 1];
                const double dprev1 = cols[j - 1][n + 2] - cols[j - 1][n + 1];
                const double d2 =
                    cols[j - 1][n + 2] - 2.0 * cols[j - 1][n + 1] + cols[j - 1][n];
                if (d2 == 0.0) {
                    stalled = true;
                    break;
                }
                col[n] = cols[j - 2][n + 1] + (dprev2 * dprev1) / d2;
            }
        }
        if (stalled) {
            break;
        }
        cols.push_back(std::move(col));
    }
    std::size_t best = 0;
    for (std::size_t c = 0; c < cols.size(); ++c) {
        if (c % 2 == 0 && !cols[c].empty()) {
            best = c;
        }
    }
    if (best == 0) {
        return make_error<double>(MathError::domain_error);
    }
    return cols[best][0];
}

// --- Rho algorithm (Wynn) ---------------------------------------------------

auto rho(std::span<const Rational> s) -> Result<Rational> {
    if (s.size() > 2048) {
        return make_error<Rational>(MathError::not_implemented);
    }
    const std::size_t N = s.size();
    if (N < 3) {  // need ρ_2
        return make_error<Rational>(MathError::domain_error);
    }
    return deepest_even_entry({{s.begin(), s.end()}}, [&](const Columns& cols) {
        const std::size_t j = cols.size();
        const Rational step = Rational::from_int(static_cast<std::int64_t>(j));  // x_{n+j}-x_n
        return j == N ? Result<std::optional<std::vector<Rational>>>{std::nullopt}
                      : column_of(N - j, [&](std::size_t n) { return reciprocal_difference(cols, n, step); });
    });
}

auto rho_on_doubles(std::span<const double> s) -> Result<double> {
    const std::size_t N = s.size();
    if (N < 3) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<std::vector<double>> cols;
    cols.emplace_back(s.begin(), s.end());
    bool stalled = false;
    for (std::size_t j = 1; j < N && !stalled; ++j) {
        std::vector<double> col(N - j);
        const double step = static_cast<double>(j);
        for (std::size_t n = 0; n + j < N; ++n) {
            const double denom = cols[j - 1][n + 1] - cols[j - 1][n];
            if (denom == 0.0) {
                stalled = true;
                break;
            }
            const double prev2 = (j >= 2) ? cols[j - 2][n + 1] : 0.0;
            col[n] = prev2 + step / denom;
        }
        if (stalled) {
            break;
        }
        cols.push_back(std::move(col));
    }
    std::size_t best = 0;
    for (std::size_t c = 0; c < cols.size(); ++c) {
        if (c % 2 == 0 && !cols[c].empty()) {
            best = c;
        }
    }
    if (best == 0) {
        return make_error<double>(MathError::domain_error);
    }
    return cols[best][0];
}

// --- Van Wijngaarden transformation -----------------------------------------

auto van_wijngaarden(std::span<const Rational> a) -> Result<std::vector<Rational>> {
    if (a.empty()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    struct Partial {
        Rational sum;
        std::size_t power;  // 2^j
    };
    return try_transform(std::views::iota(1UZ, a.size() + 1), [&](std::size_t k) {
        // b_k = Σ_{j>=0, 2^j k <= N} 2^j a_{2^j k}.
        return try_while(Partial{Rational{}, 1}, [&](const Partial& x) { return x.power <= a.size() / k; }, [&](const Partial& x) {
            const std::size_t index = x.power * k - 1;
            return (x.sum + Rational::from_int(static_cast<std::int64_t>(x.power)).multiply(a[index])).transform([&](const Rational& sum) {
                return Partial{sum, 2 * x.power};
            });
        }).transform([](const Partial& x) { return x.sum; });
    });
}

auto van_wijngaarden_on_doubles(std::span<const double> a) -> Result<std::vector<double>> {
    const std::size_t N = a.size();
    if (N == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    constexpr std::int64_t i64_max = std::numeric_limits<std::int64_t>::max();
    const std::int64_t n = static_cast<std::int64_t>(N);
    std::vector<double> b(N);
    for (std::int64_t k = 1; k <= n; ++k) {
        double bk = 0.0;
        std::int64_t p2 = 1;
        std::int64_t idx = k;
        while (idx <= n) {
            bk += static_cast<double>(p2) * a[static_cast<std::size_t>(idx) - 1];
            if (p2 > i64_max / 2) {
                break;
            }
            p2 *= 2;
            if (p2 > i64_max / k) {
                break;
            }
            idx = p2 * k;
        }
        b[static_cast<std::size_t>(k) - 1] = bk;
    }
    return b;
}

namespace {

[[nodiscard]] auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto finite(std::initializer_list<double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

[[nodiscard]] auto in_range(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}
[[nodiscard]] auto in_range(std::vector<double> v) -> Result<std::vector<double>> {
    if (!finite(std::span<const double>{v})) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    return v;
}
[[nodiscard]] auto in_range(DoubleTableau t) -> Result<DoubleTableau> {
    const auto row_ok = [](const std::vector<double>& row) {
        return finite(std::span<const double>{row});
    };
    if (!std::ranges::all_of(t.table, row_ok)) {
        return make_error<DoubleTableau>(MathError::overflow);
    }
    return t;
}

// The tableau that `run` makes of the samples of f; a sample that is not finite is a point outside
// the domain of f, not a result that is too large.
template <typename Run>
[[nodiscard]] auto on_finite_samples(const RealFunction& f, const Run& run) -> Result<DoubleTableau> {
    bool all = true;
    const RealFunction watched = [&](double x) {
        const double y = f(x);
        all = all && std::isfinite(y);
        return y;
    };
    auto made = run(watched);
    return all ? std::move(made).and_then([](auto v) { return in_range(std::move(v)); }) : make_error<DoubleTableau>(MathError::domain_error);
}

}  // namespace

auto richardson_step(double a_h, double a_hr, double r, double p) -> Result<double> {
    if (!(finite({a_h, a_hr, r, p}))) {
        return make_error<double>(MathError::domain_error);
    }
    return richardson_step_on_doubles(a_h, a_hr, r, p).and_then([](auto v) { return in_range(std::move(v)); });
}

auto richardson_tableau(std::span<const double> a, double r, double p) -> Result<DoubleTableau> {
    if (!(finite(a) && finite({r, p}))) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    if (a.size() > 2048) {
        return make_error<DoubleTableau>(MathError::not_implemented);
    }
    return richardson_tableau_on_doubles(a, r, p).and_then([](auto v) { return in_range(std::move(v)); });
}

auto richardson_derivative(const RealFunction& f, double x, double h0, std::size_t levels) -> Result<DoubleTableau> {
    if (!(f && finite({x, h0}))) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    return on_finite_samples(f, [&](const RealFunction& g) { return richardson_derivative_on_doubles(g, x, h0, levels); });
}

auto romberg(const RealFunction& f, double a, double b, std::size_t levels) -> Result<DoubleTableau> {
    if (!(f && finite({a, b}))) {
        return make_error<DoubleTableau>(MathError::domain_error);
    }
    return on_finite_samples(f, [&](const RealFunction& g) { return romberg_on_doubles(g, a, b, levels); });
}

auto aitken(std::span<const double> x) -> Result<std::vector<double>> {
    if (!(finite(x))) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return aitken_on_doubles(x).and_then([](auto v) { return in_range(std::move(v)); });
}

auto wynn_epsilon(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return wynn_epsilon_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto levin_t(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return levin_t_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto levin_u(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return levin_u_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto levin_v(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return levin_v_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto euler_transform(std::span<const double> a) -> Result<double> {
    if (!(finite(a))) {
        return make_error<double>(MathError::domain_error);
    }
    if (a.size() > 1024) {
        return make_error<double>(MathError::not_implemented);
    }
    return euler_transform_on_doubles(a).and_then([](auto v) { return in_range(std::move(v)); });
}

auto theta(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return theta_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto rho(std::span<const double> s) -> Result<double> {
    if (!(finite(s))) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.size() > 2048) {
        return make_error<double>(MathError::not_implemented);
    }
    return rho_on_doubles(s).and_then([](auto v) { return in_range(std::move(v)); });
}

auto van_wijngaarden(std::span<const double> a) -> Result<std::vector<double>> {
    if (!(finite(a))) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return van_wijngaarden_on_doubles(a).and_then([](auto v) { return in_range(std::move(v)); });
}

}  // namespace nimblecas
