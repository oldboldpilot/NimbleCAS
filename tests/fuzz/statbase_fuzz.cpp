// Fuzz tests for nimblecas.statbase (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// A matrix drawn from a flat list of values.
struct Drawn {
    Values data;
    std::size_t cols{1};

    [[nodiscard]] auto matrix() const -> RealMatrix {
        RealMatrix m(data.size() / cols, cols);
        auto it = data.begin();
        for (std::size_t i = 0; i < m.rows(); ++i) {
            for (double& v : m.row(i)) {
                v = *it++;
            }
        }
        return m;
    }
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("Drawn{{{}, {}}}", fuzz::show(data), cols);
    }
};

auto drawn(fuzz::Domain<double> element, std::size_t max_rows, std::size_t max_cols)
    -> fuzz::Domain<Drawn> {
    return {.draw = [=](fuzz::Source& s) {
        Drawn d;
        d.cols = 1 + s.below(max_cols);
        d.data.resize(d.cols * (1 + s.below(max_rows)));
        std::ranges::generate(d.data, [&] { return element.draw(s); });
        return d;
    }};
}

auto wild() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-5, 5), fuzz::any_real(), 0.05);
}

auto samples() -> fuzz::Domain<Values> { return fuzz::vectors_of(wild(), 0, 9); }

auto sized(double v) -> double { return std::max(1.0, std::abs(v)); }

// X'r = 0 characterizes the least squares solution.
auto residual_is_orthogonal(const Drawn& d, Values y) -> fuzz::Verdict {
    const auto x = d.matrix();
    y.resize(x.rows(), 1.0);
    const auto fit = householder_least_squares(x, y);
    if (!fit) {
        return fuzz::skip();
    }
    double beta = 1.0;
    for (const double b : fit->coefficients) {
        beta = std::max(beta, std::abs(b));
    }
    Values gradient(x.cols(), 0.0);
    double rss = 0.0;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        double r = y[i];
        for (std::size_t j = 0; j < x.cols(); ++j) {
            r -= x.at(i, j) * fit->coefficients[j];
        }
        rss += r * r;
        for (std::size_t j = 0; j < x.cols(); ++j) {
            gradient[j] += x.at(i, j) * r;
        }
    }
    for (const double g : gradient) {
        if (std::abs(g) > 1e-9 * 500.0 * beta) {
            return std::format("X'r = {}", g);
        }
    }
    return holds(std::abs(rss - fit->residual_sum_squares) <= 1e-9 * beta * beta * 500.0,
                 "residual sum of squares");
}

// B B' + I is positive definite: the solutions and the inverse must satisfy their equations.
auto cholesky_round_trip(const Drawn& d, Values b) -> fuzz::Verdict {
    const auto m = d.matrix();
    auto a = real_product(m, real_transpose(m));
    if (!a) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < a->rows(); ++i) {
        a->set(i, i, a->at(i, i) + 1.0);
    }
    b.resize(a->rows(), 1.0);
    const auto l = spd_cholesky(*a);
    const auto x = spd_solve(*a, b);
    const auto inverse = spd_inverse(*a);
    const auto det = spd_log_determinant(*a);
    if (!l || !x || !inverse || !det) {
        return "refused a positive definite matrix";
    }
    const auto back = real_product(*l, real_transpose(*l));
    const auto one = real_product(*a, *inverse);
    for (std::size_t i = 0; i < a->rows(); ++i) {
        double ax = 0.0;
        for (std::size_t j = 0; j < a->cols(); ++j) {
            ax += a->at(i, j) * (*x)[j];
            if (std::abs(back->at(i, j) - a->at(i, j)) > 1e-9 * sized(a->at(i, j))) {
                return "L L' differs from A";
            }
            if (std::abs(one->at(i, j) - (i == j ? 1.0 : 0.0)) > 1e-6) {
                return "A A^-1 differs from I";
            }
        }
        if (std::abs(ax - b[i]) > 1e-6 * sized(b[i])) {
            return "A x differs from b";
        }
    }
    const auto e = symmetric_eigen(*a);
    double sum = 0.0;
    for (const double v : e->values) {
        sum += std::log(v);
    }
    return holds(std::abs(sum - *det) <= 1e-6 * sized(*det), "log det != sum of log eigenvalues");
}

auto eigen_reconstructs(const Drawn& d) -> fuzz::Verdict {
    const auto m = d.matrix();
    const std::size_t n = std::min(m.rows(), m.cols());
    RealMatrix a(n, n);
    double scale = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            a.set(i, j, 0.5 * m.at(i, j) + 0.5 * m.at(j, i));
            scale = std::max(scale, std::abs(a.at(i, j)));
        }
    }
    if (!a.finite() || scale > 1e100) {
        return fuzz::skip();
    }
    const auto e = symmetric_eigen(a);
    if (!e) {
        return "refused a symmetric matrix";
    }
    if (!std::ranges::is_sorted(e->values, std::greater{})) {
        return "eigenvalues not decreasing";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double value = 0.0;
            double unit = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                value += e->values[k] * e->vectors.at(i, k) * e->vectors.at(j, k);
                unit += e->vectors.at(k, i) * e->vectors.at(k, j);
            }
            if (std::abs(value - a.at(i, j)) > 1e-11 * scale) {
                return std::format("V D V' entry {} instead of {}", value, a.at(i, j));
            }
            if (std::abs(unit - (i == j ? 1.0 : 0.0)) > 1e-11) {
                return "V is not orthogonal";
            }
        }
    }
    return fuzz::pass();
}

// Shifting a sample moves the mean and median and keeps the variance and ranks.
auto shift_invariance(Values x, std::int64_t shift) -> fuzz::Verdict {
    for (double& v : x) {
        v = std::round(v * 4.0) / 4.0;
    }
    if (x.size() < 2 || !real_mean(x) || std::abs(*real_mean(x)) > 1e6) {
        return fuzz::skip();
    }
    Values y = x;
    for (double& v : y) {
        v += static_cast<double>(shift);
    }
    const double s = static_cast<double>(shift);
    if (std::abs(*real_mean(y) - *real_mean(x) - s) > 1e-9) {
        return "mean";
    }
    if (std::abs(*sample_median(y) - *sample_median(x) - s) > 1e-9) {
        return "median";
    }
    if (std::abs(*real_variance(y) - *real_variance(x)) > 1e-9 * sized(*real_variance(x))) {
        return "variance";
    }
    const auto ranks = *average_ranks(x);
    double total = 0.0;
    for (const double r : ranks) {
        total += r;
    }
    const double n = static_cast<double>(x.size());
    return holds(ranks == *average_ranks(y) && std::abs(total - n * (n + 1) / 2) < 1e-9, "ranks");
}

// t^2 ~ F(1, df), z^2 ~ chi^2(1), and chi^2/df -> F(df, huge).
auto tails_agree(double t, double df) -> fuzz::Verdict {
    if (auto v = fuzz::agree(student_t_two_sided(t, df), f_sf(t * t, 1.0, df), 1e-10)) {
        return v;
    }
    return fuzz::agree(normal_two_sided(t), chi_square_sf(t * t, 1.0), 1e-10);
}
// The t and F distributions with many degrees of freedom are nearly normal and chi squared. The
// first correction is a polynomial of degree 4 in t over df.
auto many_degrees_are_normal(double t, double df) -> fuzz::Verdict {
    const double tolerance = (1.0 + std::pow(t, 4)) / df + 1e-11;
    if (auto v = fuzz::agree(student_t_two_sided(t, df), normal_two_sided(t), tolerance)) {
        return v;
    }
    return fuzz::agree(f_sf(t * t, 3.0, df), chi_square_sf(3.0 * t * t, 3.0), 9.0 * tolerance);
}

}  // namespace

auto main() -> int {
    using fuzz::any_real;
    return fuzz::Suite("fuzz: nimblecas.statbase")
        .function("from_rows", [](const Drawn& d) {
            std::vector<Values> rows{d.data, Values(d.cols, 1.0)};
            return RealMatrix::from_rows(rows);
        }, drawn(wild(), 2, 4))
        .law("accessors", [](const Drawn& d) {
            const auto m = d.matrix();
            const auto c = m.column(m.cols() - 1);
            RealMatrix copy(m.rows(), m.cols());
            for (std::size_t i = 0; i < m.rows(); ++i) {
                for (std::size_t j = 0; j < m.cols(); ++j) {
                    copy.set(i, j, m.at(i, j));
                }
            }
            return holds(c.back() == m.row(m.rows() - 1).back() && m.finite() && copy == m &&
                             real_transpose(real_transpose(m)) == m &&
                             with_intercept(m).column(0) == Values(m.rows(), 1.0),
                         "accessors disagree");
        }, drawn(fuzz::reals(-5, 5), 5, 4))
        .function("real_transpose", [](const Drawn& d) { return real_transpose(d.matrix()).cols(); },
                  drawn(wild(), 4, 4))
        .function("real_product", [](const Drawn& a, const Drawn& b) {
            return real_product(a.matrix(), b.matrix()).has_value();
        }, drawn(wild(), 3, 3), drawn(wild(), 3, 3))
        .function("with_intercept", [](const Drawn& d) { return with_intercept(d.matrix()).rows(); },
                  drawn(wild(), 4, 4))
        .function("householder_least_squares", [](const Drawn& d, Values y) {
            const auto fit = householder_least_squares(d.matrix(), y);
            return fit ? Result<Values>{fit->coefficients} : make_error<Values>(fit.error());
        }, drawn(wild(), 6, 3), samples())
        .law("residual_is_orthogonal", residual_is_orthogonal, drawn(fuzz::reals(-5, 5), 8, 3),
             fuzz::vectors_of(fuzz::reals(-5, 5), 0, 8))
        .function("spd_cholesky", [](const Drawn& d) {
            return spd_cholesky(d.matrix()).has_value();
        }, drawn(wild(), 3, 3))
        .function("cholesky_solve", [](const Drawn& d, Values b) { return spd_cholesky(d.matrix()).and_then([&b](const RealMatrix& l) { return cholesky_solve(l, b); }); },
                  drawn(wild(), 3, 3), samples())
        .function("spd_solve", [](const Drawn& d, Values b) { return spd_solve(d.matrix(), b); },
                  drawn(wild(), 3, 3), samples())
        .function("spd_inverse", [](const Drawn& d) { return spd_inverse(d.matrix()).has_value(); },
                  drawn(wild(), 3, 3))
        .function("spd_log_determinant",
                  [](const Drawn& d) { return spd_log_determinant(d.matrix()); },
                  drawn(wild(), 3, 3))
        .law("cholesky_round_trip", cholesky_round_trip, drawn(fuzz::reals(-4, 4), 4, 4),
             fuzz::vectors_of(fuzz::reals(-5, 5), 0, 4))
        .function("symmetric_eigen", [](const Drawn& d) {
            const auto e = symmetric_eigen(d.matrix());
            return e ? Result<Values>{e->values} : make_error<Values>(e.error());
        }, drawn(wild(), 3, 3))
        .law("eigen_reconstructs", eigen_reconstructs, drawn(fuzz::reals(-5, 5), 5, 5))
        .function("real_mean", [](Values x) { return real_mean(x); }, samples())
        .function("real_variance", [](Values x, std::int64_t ddof) {
            return real_variance(x, static_cast<std::size_t>(ddof));
        }, samples(), fuzz::integers(0, 3))
        .function("sample_median", [](Values x) { return sample_median(x); }, samples())
        .function("average_ranks", [](Values x) { return average_ranks(x); }, samples())
        .law("shift_invariance", shift_invariance, fuzz::vectors_of(fuzz::reals(-9, 9), 2, 12),
             fuzz::integers(-1000, 1000))
        .function("normal_two_sided", normal_two_sided, any_real())
        .function("student_t_two_sided", student_t_two_sided, any_real(), any_real())
        .function("chi_square_sf", chi_square_sf, any_real(), any_real())
        .function("f_sf", f_sf, any_real(), any_real(), any_real())
        .law("many_degrees_are_normal", many_degrees_are_normal, fuzz::reals(0.01, 20.0),
             fuzz::magnitudes(6.0, 200.0))
        .law("tails_agree", tails_agree, fuzz::magnitudes(-3.0, 1.2),
             fuzz::mapped(fuzz::integers(1, 60), [](std::int64_t v) { return double(v); }))
        .run();
}
