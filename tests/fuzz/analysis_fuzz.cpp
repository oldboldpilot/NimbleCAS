// Fuzz tests for nimblecas.analysis.
// @author Olumuyiwa Oluwasanmi
//
// Norms, conditioning and the Lyapunov solutions are compared with their definitions. The series
// tests are run on families whose convergence is known from theory: a test may be inconclusive
// but must never claim the opposite of the truth.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.analysis;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

using Grid = std::vector<std::vector<Rational>>;

[[nodiscard]] auto whole(std::int64_t v) -> Rational {
    return Rational::from_int(v);
}

[[nodiscard]] auto frac(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational{});
}

// An n x n matrix read from a list of small integers.
[[nodiscard]] auto square(const std::vector<std::int64_t>& entries, std::size_t n) -> Matrix {
    Grid rows(n, std::vector<Rational>(n));
    std::size_t next = 0;
    for (auto& row : rows) {
        for (Rational& cell : row) {
            cell = next < entries.size() ? whole(entries.at(next)) : Rational{};
            ++next;
        }
    }
    return Matrix::from_rows(std::move(rows)).value_or(Matrix::identity(1));
}

[[nodiscard]] auto magnitude(const Rational& r) -> Rational {
    return r.numerator() < 0 ? r.negate().value_or(r) : r;
}

[[nodiscard]] auto larger(const Rational& a, const Rational& b) -> Rational {
    const auto d = a.subtract(b);
    return d && d->numerator() < 0 ? b : a;
}

[[nodiscard]] auto largest_line_sum(const Matrix& m, bool columns) -> Rational {
    Rational best;
    const std::size_t outer = columns ? m.cols() : m.rows();
    const std::size_t inner = columns ? m.rows() : m.cols();
    for (std::size_t i = 0; i < outer; ++i) {
        Rational sum;
        for (std::size_t j = 0; j < inner; ++j) {
            sum = sum.add(magnitude(columns ? m.at(j, i) : m.at(i, j))).value_or(Rational{});
        }
        best = larger(best, sum);
    }
    return best;
}

auto norms(const Matrix& m) -> fuzz::Verdict {
    const auto one = matrix_norm_1(m);
    const auto inf = matrix_norm_inf(m);
    if (m.rows() == 0 || m.cols() == 0) {
        return !one && !inf ? fuzz::pass() : fuzz::Verdict{"a norm of an empty matrix"};
    }
    if (!one || !inf) {
        return fuzz::skip();
    }
    return *one == largest_line_sum(m, true) && *inf == largest_line_sum(m, false)
               ? fuzz::pass()
               : fuzz::Verdict{"not the largest line sum"};
}

auto conditions(const std::vector<std::int64_t>& entries) -> fuzz::Verdict {
    const Matrix m = square(entries, 2);
    const double a = static_cast<double>(entries.at(0));
    const double b = static_cast<double>(entries.at(1));
    const double c = static_cast<double>(entries.at(2));
    const double d = static_cast<double>(entries.at(3));
    const double det = a * d - b * c;
    const auto one = condition_1(m);
    const auto inf = condition_inf(m);
    const auto two = condition_2_estimate(m);
    if (det == 0.0) {
        return !one && !inf && !two ? fuzz::pass() : fuzz::Verdict{"a singular matrix"};
    }
    if (!one || !inf || !two) {
        return "refused a nonsingular matrix";
    }
    // The singular values of a 2 x 2 matrix in closed form.
    const double trace = a * a + b * b + c * c + d * d;
    const double top = (trace + std::sqrt(std::max(0.0, trace * trace - 4.0 * det * det))) / 2.0;
    const double want = top / std::fabs(det);
    if (std::fabs(*two - want) > 1e-7 * want) {
        return std::format("kappa_2 {} want {}", *two, want);
    }
    // For 2 x 2 the adjugate makes both exact condition numbers the same.
    const auto k1 = static_cast<double>(one->numerator()) / static_cast<double>(one->denominator());
    const auto ki = static_cast<double>(inf->numerator()) / static_cast<double>(inf->denominator());
    return *one == *inf && want <= std::sqrt(k1 * ki) * (1.0 + 1e-9)
               ? fuzz::pass()
               : fuzz::Verdict{"the exact condition numbers"};
}

// ---- series with a known answer -------------------------------------------------------------

struct Term {
    std::int64_t kind;
    std::int64_t shape;
    std::int64_t scale;
};

constexpr std::array<double, 7> kPowers{0.0, 0.5, 1.0, 1.25, 2.0, 3.0, 8.0};
constexpr std::array<double, 5> kRatios{0.5, 0.9, 1.0, 1.1, 0.999};
constexpr std::array<double, 4> kScales{1e-7, 1.0, 100.0, 3.0};

[[nodiscard]] auto shape_of(std::int64_t v, std::size_t count) -> std::size_t {
    return static_cast<std::size_t>(v) % count;
}

// Kind 0: c n^-p. Kind 1: c r^n. Kind 2: c / (n (ln(n+1))^p). Kind 3: c n^k r^n with r < 1.
[[nodiscard]] auto sequence(Term t) -> RealSequence {
    const double c = kScales.at(shape_of(t.scale, kScales.size()));
    switch (t.kind % 4) {
        case 0: {
            const double p = kPowers.at(shape_of(t.shape, kPowers.size()));
            return [c, p](std::int64_t n) { return c * std::pow(static_cast<double>(n), -p); };
        }
        case 1: {
            const double r = kRatios.at(shape_of(t.shape, kRatios.size()));
            return [c, r](std::int64_t n) { return c * std::pow(r, static_cast<double>(n)); };
        }
        case 2: {
            const double p = static_cast<double>(t.shape % 3);
            return [c, p](std::int64_t n) {
                const auto x = static_cast<double>(n);
                return c / (x * std::pow(std::log(x + 1.0), p));
            };
        }
        default: {
            const double k = static_cast<double>(t.shape % 4) * 7.0;
            return [c, k](std::int64_t n) {
                const auto x = static_cast<double>(n);
                return c * std::exp(k * std::log(x) - x * std::log(2.0));
            };
        }
    }
}

[[nodiscard]] auto series_converges(Term t) -> bool {
    switch (t.kind % 4) {
        case 0:
            return kPowers.at(shape_of(t.shape, kPowers.size())) > 1.0;
        case 1:
            return kRatios.at(shape_of(t.shape, kRatios.size())) < 1.0;
        case 2:
            return t.shape % 3 > 1;
        default:
            return true;
    }
}

[[nodiscard]] auto terms_vanish(Term t) -> bool {
    switch (t.kind % 4) {
        case 0:
            return kPowers.at(shape_of(t.shape, kPowers.size())) > 0.0;
        case 1:
            return kRatios.at(shape_of(t.shape, kRatios.size())) < 1.0;
        default:
            return true;
    }
}

[[nodiscard]] auto honest(Verdict got, bool converges) -> bool {
    return got == Verdict::inconclusive || got == (converges ? Verdict::converges
                                                            : Verdict::diverges);
}

auto one_series(Term t, std::int64_t samples) -> fuzz::Verdict {
    const RealSequence a = sequence(t);
    const bool truth = series_converges(t);
    if (!honest(root_test(a, samples).verdict, truth)) {
        return "root test";
    }
    if (!honest(integral_test(a, samples).verdict, truth)) {
        return "integral test";
    }
    // The alternating series converges exactly when the terms vanish.
    if (!honest(alternating_series_test(a, samples), terms_vanish(t))) {
        return "alternating series test";
    }
    const auto condensed = cauchy_condensation_test(a, samples);
    if (condensed && !honest(*condensed, truth)) {
        return "condensation test";
    }
    return fuzz::pass();
}

auto two_series(Term t, Term u, std::int64_t samples) -> fuzz::Verdict {
    const RealSequence a = sequence(t);
    const RealSequence b = sequence(u);
    const Verdict known = series_converges(u) ? Verdict::converges : Verdict::diverges;
    // The comparison test answers for the sampled range: domination there, term by term.
    bool below = true;
    bool above = true;
    for (std::int64_t n = 1; n <= samples; ++n) {
        below = below && a(n) <= b(n);
        above = above && a(n) >= b(n);
    }
    const bool decides = series_converges(u) ? below : above;
    if (comparison_test(a, b, known, samples) != (decides ? known : Verdict::inconclusive)) {
        return "comparison test";
    }
    // The families have either a positive limit ratio and one behaviour, or no such limit.
    // Logarithms against powers drift too slowly for samples to tell.
    const bool drifting = (t.kind % 4 == 2) != (u.kind % 4 == 2) ||
                          (t.kind % 4 == 2 && t.shape % 3 != u.shape % 3);
    if (!drifting && !honest(limit_comparison_test(a, b, known, samples).verdict,
                             series_converges(t))) {
        return "limit comparison test";
    }
    return fuzz::pass();
}

// Sum w_n b_n with w one of (-1)^n, 1, n^-2 and b from the families.
auto products(std::int64_t which, Term u, std::int64_t samples) -> fuzz::Verdict {
    const RealSequence b = sequence(u);
    RealSequence a;
    bool truth = false;
    switch (which % 3) {
        case 0:
            a = [](std::int64_t n) { return n % 2 == 0 ? 1.0 : -1.0; };
            truth = terms_vanish(u);
            break;
        case 1:
            a = [](std::int64_t) { return 1e-6; };
            truth = series_converges(u);
            break;
        default:
            a = [](std::int64_t n) { return 1.0 / static_cast<double>(n * n); };
            truth = true;
            break;
    }
    // t.kind 3 rises before it falls, so neither test may use it.
    if (dirichlet_test(a, b, samples) == Verdict::converges && !truth) {
        return "dirichlet test";
    }
    if (abel_test(a, b, samples) == Verdict::converges && !truth) {
        return "abel test";
    }
    return fuzz::pass();
}

// Rational terms: 0: r^n. 1: 1/(n + c). 2: 1/(n (n + c)). 3: n/(n^2 + c).
[[nodiscard]] auto rational_term(std::int64_t kind, std::int64_t c) -> RationalSequence {
    switch (kind % 4) {
        case 0:
            return [c](std::int64_t n) {
                const std::array<Rational, 3> ratios{frac(1, 2), frac(1, 1), frac(3, 2)};
                const Rational r = ratios.at(static_cast<std::size_t>(c) % ratios.size());
                Rational power = whole(1);
                for (std::int64_t i = 0; i < std::min<std::int64_t>(n, 40); ++i) {
                    power = power.multiply(r).value_or(Rational{});
                }
                return n > 40 ? Rational{} : power;
            };
        case 1:
            return [c](std::int64_t n) { return frac(1, n + c); };
        case 2:
            return [c](std::int64_t n) { return frac(1, n * (n + c)); };
        default:
            return [c](std::int64_t n) { return frac(n, n * n + c); };
    }
}

[[nodiscard]] auto rational_converges(std::int64_t kind, std::int64_t c) -> bool {
    return kind % 4 == 0 ? c % 3 == 0 : kind % 4 == 2;
}

auto rational_series(std::int64_t kind, std::int64_t c) -> fuzz::Verdict {
    const RationalSequence a = rational_term(kind, c);
    const bool truth = rational_converges(kind, c);
    if (!honest(ratio_test(a).verdict, truth)) {
        return "ratio test";
    }
    if (!honest(raabe_test(a).verdict, truth)) {
        return "raabe test";
    }
    if (!honest(gauss_test(a).verdict, truth)) {
        return "gauss test";
    }
    const RationalSequence unit = [](std::int64_t) { return whole(1); };
    const RationalSequence index = [](std::int64_t n) { return whole(n); };
    if (!honest(kummer_test(a, unit, true).verdict, truth) ||
        !honest(kummer_test(a, index, true).verdict, truth)) {
        return "kummer test";
    }
    return fuzz::pass();
}

// ---- Lyapunov -------------------------------------------------------------------------------

auto equations(const std::vector<std::int64_t>& entries, std::int64_t size) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const Matrix a = square(entries, n);
    const Matrix q = Matrix::identity(n);
    const auto at = a.transpose();
    if (!at) {
        return "transpose";
    }
    if (const auto p = lyapunov_solve(a, q)) {
        const auto sum = at->multiply(*p).and_then([&](const Matrix& left) {
            return p->multiply(a).and_then([&](const Matrix& right) { return left.add(right); });
        });
        const auto residual = sum.and_then([&](const Matrix& s) { return s.add(q); });
        if (residual && !(matrix_norm_1(*residual) == whole(0))) {
            return "A^T P + P A is not -Q";
        }
    }
    if (const auto p = stein_solve(a, q)) {
        const auto product = at->multiply(*p).and_then(
            [&](const Matrix& left) { return left.multiply(a); });
        const auto residual = product.and_then([&](const Matrix& m) {
            return m.subtract(*p).and_then([&](const Matrix& d) { return d.add(q); });
        });
        if (residual && !(matrix_norm_1(*residual) == whole(0))) {
            return "A^T P A - P is not -Q";
        }
    }
    return fuzz::pass();
}

// A 2 x 2 matrix is stable exactly when its trace is negative and its determinant positive.
auto stability(const std::vector<std::int64_t>& entries) -> fuzz::Verdict {
    const std::int64_t trace = entries.at(0) + entries.at(3);
    const std::int64_t det =
        entries.at(0) * entries.at(3) - entries.at(1) * entries.at(2);
    const bool stable = trace < 0 && det > 0;
    const Matrix m = square(entries, 2);
    const auto got = is_stable_lyapunov(m);
    const auto both = stability_cross_check(m);
    return got && *got == stable && both && both->agree && both->lyapunov_stable == stable
               ? fuzz::pass()
               : fuzz::Verdict{"stability"};
}

// Positive definiteness by elimination: every pivot positive.
auto definiteness(const std::vector<std::int64_t>& entries, std::int64_t size) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const Matrix raw = square(entries, n);
    Grid rows(n, std::vector<Rational>(n));
    bool symmetric = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            rows.at(i).at(j) = raw.at(i, j);
            symmetric = symmetric && raw.at(i, j) == raw.at(j, i);
        }
    }
    const auto got = is_positive_definite(raw);
    if (!symmetric) {
        return !got ? fuzz::pass() : fuzz::Verdict{"accepted an unsymmetric matrix"};
    }
    bool definite = true;
    for (std::size_t k = 0; k < n && definite; ++k) {
        const Rational pivot = rows.at(k).at(k);
        definite = pivot.numerator() > 0;
        for (std::size_t i = k + 1; definite && i < n; ++i) {
            const Rational factor = rows.at(i).at(k).divide(pivot).value_or(Rational{});
            for (std::size_t j = k; j < n; ++j) {
                const Rational take = factor.multiply(rows.at(k).at(j)).value_or(Rational{});
                rows.at(i).at(j) = rows.at(i).at(j).subtract(take).value_or(Rational{});
            }
        }
    }
    return got && *got == definite ? fuzz::pass() : fuzz::Verdict{"definiteness"};
}

// The exponent of a repeated matrix against the norm of its exact power.
auto exponent(const std::vector<std::int64_t>& entries, std::int64_t count) -> fuzz::Verdict {
    const Matrix a = square(entries, 2);
    std::vector<Matrix> factors(static_cast<std::size_t>(count), a);
    Matrix power = Matrix::identity(2);
    for (std::int64_t k = 0; k < count; ++k) {
        const auto next = a.multiply(power);
        if (!next) {
            return fuzz::skip();
        }
        power = *next;
    }
    double squares = 0.0;
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            const auto v = static_cast<double>(power.at(i, j).numerator());
            squares += v * v;
        }
    }
    const auto got = lyapunov_exponent(factors);
    if (!got) {
        return "refused";
    }
    if (squares == 0.0) {
        return std::isinf(*got) && *got < 0 ? fuzz::pass() : fuzz::Verdict{"a zero product"};
    }
    const double want = 0.5 * std::log(squares / 2.0) / static_cast<double>(count);
    return std::fabs(*got - want) < 1e-9 ? fuzz::pass()
                                         : fuzz::Verdict{std::format("{} want {}", *got, want)};
}

// Requests too large to carry out are declined at once.
auto huge(std::int64_t samples) -> fuzz::Verdict {
    const RealSequence a = [](std::int64_t n) { return 1.0 / static_cast<double>(n); };
    const bool declined =
        comparison_test(a, a, Verdict::diverges, samples) == Verdict::inconclusive &&
        integral_test(a, samples).verdict == Verdict::inconclusive &&
        alternating_series_test(a, samples) == Verdict::inconclusive &&
        limit_comparison_test(a, a, Verdict::diverges, samples).verdict == Verdict::inconclusive &&
        dirichlet_test(a, a, samples) == Verdict::inconclusive &&
        abel_test(a, a, samples) == Verdict::inconclusive &&
        !cauchy_condensation_test(a, samples);
    const Matrix big = Matrix::identity(kMaxLyapunovSize + 1);
    return declined && !lyapunov_solve(big, big) && !stein_solve(big, big)
               ? fuzz::pass()
               : fuzz::Verdict{"not declined"};
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::vectors_of(fuzz::integers(-4, 4), 4, 4);
    const auto nine = fuzz::vectors_of(fuzz::integers(-3, 3), 9, 9);
    const auto size = fuzz::integers(1, 3);
    const auto term = fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(0, 20), 3, 3),
        [](const std::vector<std::int64_t>& v) {
            return std::tuple{v.at(0), v.at(1), v.at(2)};
        });
    const auto as_term = [](const std::tuple<std::int64_t, std::int64_t, std::int64_t>& t) {
        return Term{std::get<0>(t), std::get<1>(t), std::get<2>(t)};
    };
    const auto samples = fuzz::one_of(std::vector<std::int64_t>{16, 17, 64, 200, 1000, 4096});
    const auto any_count =
        fuzz::one_of(std::vector<std::int64_t>{-5, 0, 1, 2, 3, 7, 16, 100, 4096});
    const auto entry = fuzz::small_rationals(9);
    const auto matrices = fuzz::matrices(0, 3, 0, 3, entry);
    const auto squares = fuzz::matrices(0, 3, 0, 3, entry);
    const auto kind = fuzz::integers(0, 3);
    const auto shift = fuzz::one_of(std::vector<std::int64_t>{0, 1, 2, 3, 30, 1000, 100000});
    const auto verdicts = fuzz::one_of(std::vector<std::int64_t>{0, 1, 2});

    using Verdicts = std::pair<int, double>;
    const auto numbers = [](const NumericTest& r) {
        return Verdicts{static_cast<int>(r.verdict), r.numeric_limit};
    };
    const auto exacts = [](const RatioTest& r) {
        return std::tuple{static_cast<int>(r.verdict), r.exact, r.numeric_limit};
    };

    return fuzz::Suite("fuzz: nimblecas.analysis", 200)
        .function("matrix_norm_1", [](const Matrix& m) { return matrix_norm_1(m); }, matrices)
        .function("matrix_norm_inf", [](const Matrix& m) { return matrix_norm_inf(m); },
                  matrices)
        .function("condition_1", [](const Matrix& m) { return condition_1(m); }, squares)
        .function("condition_inf", [](const Matrix& m) { return condition_inf(m); }, squares)
        .function("condition_2_estimate",
                  [](const Matrix& m) { return condition_2_estimate(m); }, squares)
        .function("to_string_view",
                  [](std::int64_t v) {
                      return std::string{to_string_view(static_cast<Verdict>(v))};
                  },
                  verdicts)
        .function("ratio_test",
                  [exacts](std::int64_t k, std::int64_t c) {
                      return exacts(ratio_test(rational_term(k, c)));
                  },
                  kind, shift)
        .function("raabe_test",
                  [exacts](std::int64_t k, std::int64_t c) {
                      return exacts(raabe_test(rational_term(k, c)));
                  },
                  kind, shift)
        .function("gauss_test",
                  [exacts](std::int64_t k, std::int64_t c) {
                      return exacts(gauss_test(rational_term(k, c)));
                  },
                  kind, shift)
        .function("kummer_test",
                  [exacts](std::int64_t k, std::int64_t c) {
                      return exacts(kummer_test(rational_term(k, c), rational_term(1, c)));
                  },
                  kind, shift)
        .function("root_test",
                  [numbers, as_term](auto t, std::int64_t n) {
                      return numbers(root_test(sequence(as_term(t)), n));
                  },
                  term, any_count)
        .function("integral_test",
                  [numbers, as_term](auto t, std::int64_t n) {
                      return numbers(integral_test(sequence(as_term(t)), n));
                  },
                  term, any_count)
        .function("limit_comparison_test",
                  [numbers, as_term](auto t, auto u, std::int64_t n) {
                      return numbers(limit_comparison_test(sequence(as_term(t)),
                                                           sequence(as_term(u)),
                                                           Verdict::converges, n));
                  },
                  term, term, any_count)
        .function("comparison_test",
                  [as_term](auto t, auto u, std::int64_t n) {
                      return static_cast<int>(comparison_test(
                          sequence(as_term(t)), sequence(as_term(u)), Verdict::converges, n));
                  },
                  term, term, any_count)
        .function("alternating_series_test",
                  [as_term](auto t, std::int64_t n) {
                      return static_cast<int>(
                          alternating_series_test(sequence(as_term(t)), n));
                  },
                  term, any_count)
        .function("cauchy_condensation_test",
                  [as_term](auto t, std::int64_t n) {
                      return cauchy_condensation_test(sequence(as_term(t)), n)
                          .transform([](Verdict v) { return static_cast<int>(v); });
                  },
                  term, any_count)
        .function("dirichlet_test",
                  [as_term](auto t, auto u, std::int64_t n) {
                      return static_cast<int>(
                          dirichlet_test(sequence(as_term(t)), sequence(as_term(u)), n));
                  },
                  term, term, any_count)
        .function("abel_test",
                  [as_term](auto t, auto u, std::int64_t n) {
                      return static_cast<int>(
                          abel_test(sequence(as_term(t)), sequence(as_term(u)), n));
                  },
                  term, term, any_count)
        .function("p_series_test",
                  [](const Rational& p) { return static_cast<int>(p_series_test(p)); },
                  fuzz::rationals())
        .function("bertrand_test",
                  [](const Rational& p) { return static_cast<int>(bertrand_test(p)); },
                  fuzz::rationals())
        .function("lyapunov_solve",
                  [](const Matrix& a) { return lyapunov_solve(a, Matrix::identity(a.rows())); },
                  squares)
        .function("stein_solve",
                  [](const Matrix& a) { return stein_solve(a, Matrix::identity(a.rows())); },
                  squares)
        .function("is_positive_definite",
                  [](const Matrix& a) { return is_positive_definite(a); }, squares)
        .function("is_stable_lyapunov",
                  [](const Matrix& a) { return is_stable_lyapunov(a); }, squares)
        .function("stability_cross_check",
                  [](const Matrix& a) {
                      return stability_cross_check(a).transform(
                          [](const StabilityCrossCheck& c) {
                              return std::tuple{c.lyapunov_stable, c.routh_hurwitz_stable,
                                                c.agree};
                          });
                  },
                  squares)
        .function("lyapunov_exponent",
                  [](const std::vector<Matrix>& j) {
                      // -infinity is the documented answer for a zero product.
                      return lyapunov_exponent(j).transform([](double e) {
                          return std::isinf(e) && e < 0.0 ? std::pair{true, 0.0}
                                                          : std::pair{false, e};
                      });
                  },
                  fuzz::vectors_of(fuzz::square_matrices(3, entry), 0, 3))
        .law("norms", norms, matrices)
        .law("conditions", conditions, small)
        .law("one_series", [as_term](auto t, std::int64_t n) { return one_series(as_term(t), n); },
             term, samples)
        .law("two_series",
             [as_term](auto t, auto u, std::int64_t n) {
                 return two_series(as_term(t), as_term(u), n);
             },
             term, term, samples)
        .law("products",
             [as_term](std::int64_t w, auto u, std::int64_t n) {
                 return products(w, as_term(u), n);
             },
             fuzz::integers(0, 2), term, samples)
        .law("rational_series", rational_series, kind, shift)
        .law("thresholds",
             [](const Rational& p) -> fuzz::Verdict {
                 const Verdict want = p.numerator() > p.denominator() ? Verdict::converges
                                                                      : Verdict::diverges;
                 return p_series_test(p) == want && bertrand_test(p) == want
                            ? fuzz::pass()
                            : fuzz::Verdict{"threshold"};
             },
             fuzz::rationals())
        .law("equations", equations, nine, size)
        .law("stability", stability, small)
        .law("definiteness", definiteness, nine, size)
        .law("exponent", exponent, small, fuzz::integers(1, 8))
        .law("huge", huge,
             fuzz::one_of(std::vector<std::int64_t>{
                 kMaxSeriesSamples + 1, std::int64_t{1} << 40,
                 std::numeric_limits<std::int64_t>::max()}))
        .run();
}
