// Fuzz tests for nimblecas.svd.
// @author Olumuyiwa Oluwasanmi
//
// Laws of the decomposition on matrices of low rank, with noise and with graded scales, and
// the singular values against the Jacobi routine of nimblecas.eigensolve.

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.svd;
import nimblecas.eigensolve;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;

struct Dense {
    std::size_t rows;
    std::size_t cols;
    std::vector<double> a;
};

[[nodiscard]] auto pick(const Ints& v, std::size_t i) -> std::int64_t {
    return v.empty() ? 0 : v.at(i % v.size());
}

[[nodiscard]] auto cell(const std::vector<double>& m, std::size_t cols, std::size_t i,
                        std::size_t j) -> double {
    return std::span{m}.subspan(i * cols).subspan(j).front();
}

// A product of thin factors, so of low rank, with rounding-sized noise and scales that differ
// by many orders of magnitude.
[[nodiscard]] auto make(const Ints& v, std::int64_t rows, std::int64_t cols, std::int64_t rank,
                        std::int64_t kind) -> Dense {
    Dense d{static_cast<std::size_t>(rows), static_cast<std::size_t>(cols), {}};
    const auto k = static_cast<std::size_t>(rank);
    for (std::size_t i = 0; i < d.rows; ++i) {
        for (std::size_t j = 0; j < d.cols; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < k; ++t) {
                sum += static_cast<double>(pick(v, i * 7 + t) % 5) *
                       static_cast<double>(pick(v, j * 11 + t + 3) % 5);
            }
            const auto noise = static_cast<double>(pick(v, i * 13 + j * 17 + 5));
            switch (kind) {
                case 0: break;
                case 1: sum += noise * 1e-16; break;
                case 2: sum = noise * 1e-17; break;
                case 3: sum *= std::pow(10.0, -20.0 * static_cast<double>(j)); break;
                case 4: sum = sum * 1e300 + noise; break;
                case 5: sum *= 1e-300; break;
                default: sum += noise * std::pow(10.0, -40.0 * static_cast<double>(i % 3)); break;
            }
            d.a.push_back(sum);
        }
    }
    return d;
}

[[nodiscard]] auto largest(const std::vector<double>& a) -> double {
    double out = 0.0;
    for (const double x : a) {
        out = std::max(out, std::abs(x));
    }
    return out;
}

[[nodiscard]] auto orthonormal(const std::vector<double>& u, std::size_t rows, std::size_t k)
    -> bool {
    for (std::size_t p = 0; p < k; ++p) {
        for (std::size_t q = 0; q <= p; ++q) {
            double dot = 0.0;
            for (std::size_t i = 0; i < rows; ++i) {
                dot += cell(u, k, i, p) * cell(u, k, i, q);
            }
            if (std::abs(dot - (p == q ? 1.0 : 0.0)) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

auto decomposition(const Ints& v, std::int64_t rows, std::int64_t cols, std::int64_t rank,
                   std::int64_t kind) -> fuzz::Verdict {
    const Dense d = make(v, rows, cols, rank, kind);
    const auto out = svd(d.a, d.rows, d.cols);
    if (!out) {
        return "no decomposition";
    }
    const std::size_t k = std::min(d.rows, d.cols);
    const auto& s = out->singular_values;
    if (s.size() != k || !std::ranges::is_sorted(s, std::greater{}) ||
        std::ranges::any_of(s, [](double x) { return !(x >= 0.0); })) {
        return "singular values";
    }
    if (!orthonormal(out->u, d.rows, k) || !orthonormal(out->v, d.cols, k)) {
        return "vectors not orthonormal";
    }
    const double size = largest(d.a);
    for (std::size_t i = 0; i < d.rows; ++i) {
        for (std::size_t j = 0; j < d.cols; ++j) {
            double sum = 0.0;
            for (std::size_t t = 0; t < k; ++t) {
                sum += cell(out->u, k, i, t) * (s.at(t) / (size == 0.0 ? 1.0 : size)) *
                       cell(out->v, k, j, t);
            }
            if (std::abs(sum - cell(d.a, d.cols, i, j) / (size == 0.0 ? 1.0 : size)) > 1e-10) {
                return "U S V' is not A";
            }
        }
    }
    DenseMatrix other(d.rows, d.cols);
    const double scale = size == 0.0 ? 1.0 : size;
    for (std::size_t i = 0; i < d.rows; ++i) {
        for (std::size_t j = 0; j < d.cols; ++j) {
            other(i, j) = cell(d.a, d.cols, i, j) / scale;
        }
    }
    const auto want = jacobi_svd(other);
    if (want) {
        for (std::size_t t = 0; t < k; ++t) {
            if (std::abs(want->values.at(t) - s.at(t) / scale) > 1e-10) {
                return "differs from eigensolve's singular values";
            }
        }
    }
    return fuzz::pass();
}

auto polar_law(const Ints& v, std::int64_t n, std::int64_t rank, std::int64_t kind)
    -> fuzz::Verdict {
    const Dense d = make(v, n, n, rank, kind);
    const auto out = polar(d.a, d.rows);
    if (!out) {
        return "no polar form";
    }
    const std::size_t m = d.rows;
    if (!orthonormal(out->u, m, m)) {
        return "U is not orthogonal";
    }
    const double size = std::max(largest(d.a), 1e-290);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            if (std::abs(cell(out->p, m, i, j) - cell(out->p, m, j, i)) > 1e-10 * size) {
                return "P is not symmetric";
            }
        }
        if (cell(out->p, m, i, i) < -1e-10 * size) {
            return "P has a negative diagonal";
        }
    }
    const auto residual = polar_residual(*out, d.a);
    return kind == 4 || (residual && *residual <= 1e-9 * size) ? fuzz::pass()
                                                               : fuzz::Verdict{"U P is not A"};
}

// The norms of a 2 x 2 matrix from its trace and determinant.
auto norms(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) -> fuzz::Verdict {
    const std::vector<double> m{static_cast<double>(a), static_cast<double>(b),
                                static_cast<double>(c), static_cast<double>(d)};
    const double squares = static_cast<double>(a * a + b * b + c * c + d * d);
    const double det = std::abs(static_cast<double>(a * d - b * c));
    const double sum = std::sqrt(squares + 2.0 * det);
    const double gap = std::sqrt(std::max(0.0, squares - 2.0 * det));
    const auto two = matrix_norm_2(m, 2, 2);
    const auto one = nuclear_norm(m, 2, 2);
    const auto frobenius = schatten_norm(m, 2, 2, 2.0);
    return two && one && frobenius && std::abs(*two - (sum + gap) / 2.0) < 1e-9 &&
                   std::abs(*one - sum) < 1e-9 && std::abs(*frobenius - std::sqrt(squares)) < 1e-9
               ? fuzz::pass()
               : fuzz::Verdict{"norms of a 2 x 2 matrix"};
}

[[nodiscard]] auto shown(const Result<NumericSvd>& r) {
    return r.transform(
        [](const NumericSvd& d) { return std::tuple{d.u, d.singular_values, d.v}; });
}

}  // namespace

auto main() -> int {
    const auto ints = fuzz::vectors_of(fuzz::integers(-50, 50), 1, 30);
    const auto sides = fuzz::integers(1, 7);
    const auto ranks = fuzz::integers(0, 4);
    const auto kinds = fuzz::integers(0, 6);
    const auto entry = fuzz::integers(-30, 30);
    const auto values = fuzz::vectors_of(
        fuzz::one_of(std::vector<double>{0.0, 1.0, -1.0, 3.0, 1e-17, 1e-200, 1e200, 1.7e308,
                                         std::numeric_limits<double>::quiet_NaN()}),
        4, 4);
    const auto tolerances = fuzz::one_of(std::vector<double>{1e-12, 0.0, 1.0, -1.0});
    const auto sweeps = fuzz::one_of(std::vector<std::size_t>{0, 1, 60});
    const auto exact = fuzz::matrices(0, 3, 0, 3, fuzz::small_rationals(5));
    const auto ps = fuzz::one_of(std::vector<double>{0.5, 1.0, 2.0, 7.0,
                                                     std::numeric_limits<double>::infinity()});

    return fuzz::Suite("fuzz: nimblecas.svd", 300)
        .function("svd",
                  [](const std::vector<double>& a, double tol, std::size_t max, const Matrix& m) {
                      return std::pair{shown(svd(a, 2, 2, tol, max)), shown(svd(m, tol, max))};
                  },
                  values, tolerances, sweeps, exact)
        .function("polar",
                  [](const std::vector<double>& a) {
                      return polar(a, 2).transform(
                          [](const NumericPolar& p) { return std::pair{p.u, p.p}; });
                  },
                  values)
        .function("svd_residual",
                  [](const std::vector<double>& a) {
                      return svd(a, 2, 2).and_then(
                          [&](const NumericSvd& d) { return svd_residual(d, a); });
                  },
                  values)
        .function("polar_residual",
                  [](const std::vector<double>& a) {
                      return polar(a, 2).and_then(
                          [&](const NumericPolar& d) { return polar_residual(d, a); });
                  },
                  values)
        .function("gram_matrix",
                  [](const Matrix& m) {
                      return gram_matrix(m).transform([](const Matrix& g) { return g; });
                  },
                  exact)
        .function("exact_singular_value_squares",
                  [](const Matrix& m) { return exact_singular_value_squares(m); }, exact)
        .function("matrix_norm_2",
                  [](const std::vector<double>& a) { return matrix_norm_2(a, 2, 2); }, values)
        .function("nuclear_norm",
                  [](const std::vector<double>& a) { return nuclear_norm(a, 2, 2); }, values)
        .function("schatten_norm",
                  [](const std::vector<double>& a, double p) { return schatten_norm(a, 2, 2, p); },
                  values, ps)
        .law("decomposition", decomposition, ints, sides, sides, ranks, kinds)
        .law("polar_law", polar_law, ints, sides, ranks, kinds)
        .law("norms", norms, entry, entry, entry, entry)
        .run();
}
