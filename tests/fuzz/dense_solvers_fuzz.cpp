// Fuzz tests for nimblecas.dense_solvers (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Systems with small integers have solutions known without error; matrices with drawn elements satisfy the
// conditions that define a least-squares solution, a minimum within bounds and a factorization.

import std;
import nimblecas.core;
import nimblecas.dense_solvers;
import nimblecas.port.linear_solver;
import nimblecas.fuzz;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Vector = std::vector<double>;

auto wrapped(const Vector& data, std::size_t rows, std::size_t cols) -> RealMatrix {
    RealMatrix a(rows, cols);
    std::size_t k = 0;
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j, ++k) {
            // The second term keeps a repeated list from making equal rows.
            a.set(i, j, data.at(k % data.size()) + static_cast<double>((i * i + 3 * j * i + j) % 7) - 3.0);
        }
    }
    return a;
}
auto times(const RealMatrix& a, const Vector& x) -> Vector {
    Vector y;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        y.push_back(std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, a.row(i), x), 0.0, std::plus{}));
    }
    return y;
}
auto largest(const Vector& x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto minus(Vector x, const Vector& y) -> Vector {
    std::ranges::transform(x, y, x.begin(), std::minus{});
    return x;
}
auto rounded(Vector x) -> Vector {
    std::ranges::transform(x, x.begin(), [](double v) { return std::round(v); });
    return x;
}

// The solutions p/d of a small integer system by Cramer's rule are seldom doubles: d x - p is known to all digits from
// fma, and x has to be within the estimate of p/d, which is no more than some units in the last place here.
auto estimate(const std::vector<std::int64_t>& data) -> fuzz::Verdict {
    const auto at = [&](std::size_t i, std::size_t j) { return data.at(4 * i + j); };  // column 3 is the right side
    const auto determinant = [&](std::size_t replaced) {
        const auto e = [&](std::size_t i, std::size_t j) { return j == replaced ? at(i, 3) : at(i, j); };
        return e(0, 0) * (e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1)) - e(0, 1) * (e(1, 0) * e(2, 2) - e(1, 2) * e(2, 0)) + e(0, 2) * (e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0));
    };
    const std::int64_t d = determinant(3);
    RealMatrix a(3, 3);
    Vector b;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            a.set(i, j, static_cast<double>(at(i, j)));
        }
        b.push_back(static_cast<double>(at(i, 3)));
    }
    const auto s = RealLu::factorize(a).and_then([&](const RealLu& f) { return f.solve(b); });
    if (!s) {
        return d == 0 ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    if (d == 0) {
        return largest(b) == 0.0 ? fuzz::pass() : fuzz::Verdict{"a singular matrix"};
    }
    double error = 0.0;
    for (std::size_t j = 0; j < 3; ++j) {
        error = std::max(error, std::abs(std::fma(static_cast<double>(d), s->x.at(j), -static_cast<double>(determinant(j))) / static_cast<double>(d)));
    }
    return error <= s->error && s->error <= 1e-15 * largest(s->x) ? fuzz::pass() : fuzz::Verdict{std::format("error {}, estimated {}", error, s->error)};
}
// Integers make the right side exact, so x is known: the error must be below the estimate, or the matrix refused.
auto solves(const Vector& data, std::int64_t n, std::int64_t scale, bool symmetric) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    RealMatrix a = wrapped(rounded(data), order, order);
    if (symmetric) {
        const RealMatrix other = real_transpose(a);
        for (std::size_t i = 0; i < order; ++i) {
            for (std::size_t j = 0; j < order; ++j) {
                a.set(i, j, a.at(i, j) + other.at(i, j));
            }
        }
    }
    // An equation in other units.
    if (!symmetric) {
        for (double& v : a.row(0)) {
            v = std::ldexp(v, static_cast<int>(scale));
        }
    }
    Vector x;
    for (std::size_t i = 0; i < order; ++i) {
        x.push_back(static_cast<double>(i * i % 11) - 4.0);
    }
    const auto check = [&](const Result<DenseSolution>& s, std::string_view what) -> std::string {
        if (!s) {
            return "refused";
        }
        const double error = largest(minus(s->x, x));
        return error <= s->error && s->error <= 1e-12 * std::max(1.0, s->condition) * std::max(1.0, largest(x))
                   ? ""
                   : std::format("{}: error {}, estimated {}, condition {}", what, error, s->error, s->condition);
    };
    if (symmetric) {
        const auto f = SymmetricFactors::factorize(a);
        if (!f) {
            return "not factorized";
        }
        const auto lu = RealLu::factorize(a);
        const auto one = check(f->solve(times(a, x)), "symmetric");
        const auto two = lu ? check(lu->solve(times(a, x)), "LU") : "refused";
        if ((one == "refused") != (two == "refused")) {
            return "one of two factorizations refused";
        }
        const auto count = f->inertia();
        if (count.positive + count.negative + count.zero != order) {
            return "the inertia does not add up";
        }
        if (lu && one != "refused" && ((count.negative % 2 == 0) != (lu->log_determinant().second > 0))) {
            return "the inertia contradicts the sign of the determinant";
        }
        const auto diagonal = f->inverse_diagonal();
        const auto inverse = lu.and_then([](const RealLu& g) { return g.inverse(); });
        if (one != "refused" && inverse) {
            for (std::size_t i = 0; i < order; ++i) {
                const auto row = inverse->row(i);
                const double size = largest(Vector(row.begin(), row.end()));
                if (!diagonal || std::abs(diagonal->at(i) - inverse->at(i, i)) > 1e-14 * lu->condition() * size) {
                    return "the diagonal of the inverse";
                }
            }
        }
        return one == "refused" || one.empty() ? fuzz::pass() : fuzz::Verdict{one};
    }
    const auto lu = RealLu::factorize(a);
    if (!lu) {
        return fuzz::skip();
    }
    const auto one = check(lu->solve(times(a, x)), "LU");
    // With a larger scale this right side would be rounded.
    const auto two = std::abs(scale) > 40 ? "" : check(lu->solve_transposed(times(real_transpose(a), x)), "transposed");
    if (one == "refused" || two == "refused") {
        return lu->condition() > 1e12 ? fuzz::skip() : fuzz::Verdict{"refused a good matrix"};
    }
    return one.empty() ? (two.empty() ? fuzz::pass() : fuzz::Verdict{two}) : fuzz::Verdict{one};
}
auto inverts(const Vector& data, std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const RealMatrix a = wrapped(data, order, order);
    const auto lu = RealLu::factorize(a);
    const auto inverse = lu.and_then([](const RealLu& f) { return f.inverse(); });
    if (!inverse) {
        return fuzz::skip();
    }
    double norm = 0.0;
    double inverse_norm = 0.0;
    for (std::size_t j = 0; j < order; ++j) {
        const auto sum = [](const Vector& v) { return std::ranges::fold_left(v, 0.0, [](double s, double u) { return s + std::abs(u); }); };
        norm = std::max(norm, sum(a.column(j)));
        inverse_norm = std::max(inverse_norm, sum(inverse->column(j)));
    }
    const double condition = lu->condition();
    if (condition > 1.0001 * norm * inverse_norm || condition < 0.05 * norm * inverse_norm) {
        return std::format("condition {} instead of {}", condition, norm * inverse_norm);
    }
    const auto product = real_product(*inverse, a);
    for (std::size_t i = 0; i < order; ++i) {
        for (std::size_t j = 0; j < order; ++j) {
            if (std::abs(product->at(i, j) - (i == j ? 1.0 : 0.0)) > 1e-13 * condition) {
                return "a^-1 a is not 1";
            }
        }
    }
    return fuzz::pass();
}
auto updates(const Vector& data, std::int64_t n, const Vector& drawn) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    RealMatrix l = wrapped(data, order, order);
    for (std::size_t i = 0; i < order; ++i) {
        l.set(i, i, 1.0 + std::abs(l.at(i, i)));
        std::ranges::fill(l.row(i).subspan(i + 1), 0.0);
    }
    Vector x;
    for (std::size_t i = 0; i < order; ++i) {
        x.push_back(drawn.at(i % drawn.size()));
    }
    const auto up = cholesky_update(l, x, false);
    if (!up) {
        return "refused";
    }
    const auto gram = [](const RealMatrix& m) { return *real_product(m, real_transpose(m)); };
    const RealMatrix before = gram(l);
    const RealMatrix after = gram(*up);
    double size = 1.0;
    for (std::size_t i = 0; i < order; ++i) {
        size = std::max(size, after.at(i, i));
    }
    for (std::size_t i = 0; i < order; ++i) {
        for (std::size_t j = 0; j < order; ++j) {
            if (std::abs(after.at(i, j) - before.at(i, j) - x[i] * x[j]) > 1e-13 * size) {
                return "the update is wrong";
            }
        }
    }
    const auto down = cholesky_update(*up, x, true);
    if (!down) {
        return "refused the way back";
    }
    const RealMatrix again = gram(*down);
    for (std::size_t i = 0; i < order; ++i) {
        for (std::size_t j = 0; j < order; ++j) {
            if (std::abs(again.at(i, j) - before.at(i, j)) > 1e-12 * size) {
                return "the downdate is wrong";
            }
        }
    }
    return fuzz::pass();
}
// a = f g has the rank r at most. The residual is orthogonal to the columns; x is in the span of the rows, so orthogonal
// to what g sends to 0.
auto minimum_norm(const Vector& data, std::int64_t rows, std::int64_t cols, std::int64_t r, const Vector& right) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    const auto k = std::min({static_cast<std::size_t>(r), m, n});
    const RealMatrix a = *real_product(wrapped(data, m, k), wrapped(right, k, n));
    Vector b;
    for (std::size_t i = 0; i < m; ++i) {
        b.push_back(right.at(i % right.size()));
    }
    const auto s = minimum_norm_least_squares(a, b, 1e-11);
    if (!s || s->rank > k) {
        return "refused, or the rank is too high";
    }
    if (s->smallest_kept < 1e-5) {
        return fuzz::skip();
    }
    const Vector rest = minus(b, times(a, s->x));
    const double size = 1000.0 * largest(b) + 1.0;
    if (largest(times(real_transpose(a), rest)) > 1e-12 * size / s->smallest_kept) {
        return "the residual is not orthogonal";
    }
    // Any vector less its projection on the rows is sent to 0 by a.
    Vector probe;
    for (std::size_t j = 0; j < n; ++j) {
        probe.push_back(static_cast<double>(j % 5) - 1.5);
    }
    const auto projection = minimum_norm_least_squares(real_transpose(a), probe, 1e-11);
    const Vector null = minus(probe, times(real_transpose(a), projection->x));
    const double inner = std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, null, s->x), 0.0, std::plus{});
    return std::abs(inner) <= 1e-10 * (1.0 + largest(s->x)) / s->smallest_kept ? fuzz::pass() : fuzz::Verdict{"not the shortest"};
}
// The gradient at the minimum is a combination of the constraints.
auto equality(const Vector& data, std::int64_t rows, std::int64_t cols, std::int64_t count, const Vector& right) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    const RealMatrix a = wrapped(data, m, n);
    const RealMatrix c = wrapped(right, static_cast<std::size_t>(count), n);
    Vector b;
    for (std::size_t i = 0; i < m; ++i) {
        b.push_back(right.at(i % right.size()));
    }
    Vector inside;
    for (std::size_t j = 0; j < n; ++j) {
        inside.push_back(data.at(j % data.size()));
    }
    const Vector d = times(c, inside);
    const auto s = equality_least_squares(a, b, {.c = c, .d = d});
    if (!s) {
        return "refused";
    }
    if (s->smallest_kept < 1e-5) {
        return fuzz::skip();
    }
    const double size = (1.0 + largest(s->x)) / s->smallest_kept;
    if (largest(minus(times(c, s->x), d)) > 1e-11 * size) {
        return "the constraints do not hold";
    }
    const Vector gradient = times(real_transpose(a), minus(b, times(a, s->x)));
    const auto multipliers = minimum_norm_least_squares(real_transpose(c), gradient, 0.0);
    return multipliers && multipliers->residual <= 1e-9 * size / s->smallest_kept ? fuzz::pass() : fuzz::Verdict{"not a minimum"};
}
auto bounded(const Vector& data, std::int64_t rows, std::int64_t cols, const Vector& limits, const Vector& right) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    RealMatrix a = wrapped(data, m, n);
    for (std::size_t i = 0; i < m && n > 5; ++i) {  // two columns that are nearly the same
        a.set(i, 5, a.at(i, 1) + 1e-10 * a.at(i, 3));
    }
    Vector b;
    for (std::size_t i = 0; i < m; ++i) {
        b.push_back(right.at(i % right.size()));
    }
    constexpr double kInf = std::numeric_limits<double>::infinity();
    Bounds bounds;
    for (std::size_t j = 0; j < n; ++j) {
        const double v = limits.at(j % limits.size());
        bounds.lower.push_back(j % 4 == 3 ? -kInf : v);
        bounds.upper.push_back(j % 3 == 2 ? kInf : v + static_cast<double>(j % 5));
    }
    const auto s = bounded_least_squares(a, b, bounds);
    if (!s) {
        return std::format("refused: {}", static_cast<int>(s.error()));
    }
    const Vector gradient = times(real_transpose(a), minus(b, times(a, s->x)));
    const double size = 1e-9 * (1.0 + largest(b) + largest(s->x));
    if (largest(minus(gradient, s->gradient)) > size) {
        return "the gradient";
    }
    for (const auto [x, g, low, high] : std::views::zip(s->x, gradient, bounds.lower, bounds.upper)) {
        if (x < low || x > high || (g > size && x < high) || (g < -size && x > low)) {
            return std::format("no minimum: x = {} in [{}, {}] with gradient {}", x, low, high, g);
        }
    }
    return fuzz::pass();
}
auto contract(const Vector& data, std::int64_t rows, std::int64_t cols, const Vector& b) -> fuzz::Verdict {
    RealMatrix a(static_cast<std::size_t>(rows), static_cast<std::size_t>(cols));
    std::size_t k = 0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j, ++k) {
            a.set(i, j, data.at(k % data.size()));
        }
    }
    const auto sound = [](const auto& r) {
        return !r || std::ranges::all_of(r->x, [](double v) { return std::isfinite(v); });
    };
    const auto lu = RealLu::factorize(a);
    const auto symmetric = SymmetricFactors::factorize(a);
    const auto updated = cholesky_update(a, b, false);
    return (!lu || (sound(lu->solve(b)) && sound(lu->solve_transposed(b)))) && (!symmetric || sound(symmetric->solve(b))) &&
                   sound(minimum_norm_least_squares(a, b, 0.0)) && sound(bounded_least_squares(a, b, {.lower = b, .upper = {}})) &&
                   sound(equality_least_squares(a, b, {.c = a, .d = b})) && (!updated || updated->finite())
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

// The plain elimination: the residual is that of rounding, whatever the condition and the unit of the numbers.
auto eliminates(const std::vector<double>& elements, std::int64_t order, std::int64_t scale) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(order);
    const double unit = std::pow(10.0, static_cast<double>(scale));
    std::vector<double> a;
    for (std::size_t i = 0; i < n * n; ++i) {
        a.push_back(unit * (elements.at(i % elements.size()) + 0.37 * static_cast<double>((7 * i + i / n) % 11)));
    }
    const std::vector<double> b(n, unit);
    const auto largest = [](std::span<const double> v) {
        return std::ranges::fold_left(v, 0.0, [](double m, double e) { return std::max(m, std::abs(e)); });
    };
    const auto check = [&](const ports::LinearSolution& s) -> fuzz::Verdict {
        // The growth of the entries is far below its bound 2^(n - 1) in practice.
        const double allowed = 1e-13 * static_cast<double>(n * n) * largest(a) * largest(s.x);
        for (std::size_t i = 0; i < n; ++i) {
            const auto row = std::span<const double>{a}.subspan(i * n, n);
            const double miss = std::inner_product(row.begin(), row.end(), s.x.begin(), -unit);
            if (std::abs(miss) > allowed) {
                return std::format("an equation is off by {}, allowed is {}", miss, allowed);
            }
        }
        const bool regular = s.smallest_pivot > 8.0 * static_cast<double>(n) * std::numeric_limits<double>::epsilon();
        return regular == s.unless_singular().has_value() ? fuzz::pass() : fuzz::Verdict{"regular or not"};
    };
    const auto verdict = solve_by_elimination(a, b).transform(check);
    return verdict == std::unexpected(MathError::domain_error) ? fuzz::skip() : verdict.value_or(fuzz::Verdict{"refused"});
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    const auto elements = vectors_of(reals(-5.0, 5.0), 1, 40);
    return fuzz::Suite("fuzz: nimblecas.dense_solvers", 300)
        .law("solves", solves, elements, integers(1, 20), integers(-200, 200), fuzz::one_of(std::vector{false, true}))
        .function("solve_by_elimination", eliminates, elements, integers(1, 20), integers(-150, 150))
        .law("the estimated error", estimate, vectors_of(integers(-9, 9), 12, 12))
        .law("inverts", inverts, elements, integers(1, 12))
        .law("cholesky_update", updates, elements, integers(1, 12), vectors_of(reals(-5.0, 5.0), 1, 12))
        .law("minimum_norm_least_squares", minimum_norm, elements, integers(1, 12), integers(1, 12), integers(1, 12), elements)
        .law("equality_least_squares", equality, elements, integers(1, 12), integers(1, 12), integers(1, 12), elements)
        .law("bounded_least_squares", bounded, elements, integers(1, 15), integers(1, 12), elements, elements)
        .law("contract", contract, vectors_of(fuzz::any_real(), 1, 9), integers(0, 3), integers(0, 3), vectors_of(fuzz::any_real(), 0, 3))
        .excluded("cholesky_update", "the law of the same name, and contract")
        .excluded("minimum_norm_least_squares", "the law of the same name, and contract")
        .excluded("equality_least_squares", "the law of the same name, and contract")
        .excluded("bounded_least_squares", "the law of the same name, and contract")
        .run();
}
