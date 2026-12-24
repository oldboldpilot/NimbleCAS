// Fuzz tests for nimblecas.qrschur.
// @author Olumuyiwa Oluwasanmi
//
// Laws of the two decompositions on matrices with zero, repeated and graded columns at any
// scale; the eigenvalues against trace, determinant and triangular matrices.

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.qrschur;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Real = std::vector<double>;

[[nodiscard]] auto cell(const Real& m, std::size_t cols, std::size_t i, std::size_t j) -> double {
    return std::span{m}.subspan(i * cols).subspan(j).front();
}

// Entries with small whole values, scaled by rows or as a whole.
[[nodiscard]] auto make(const Ints& v, std::size_t rows, std::size_t cols, std::int64_t kind)
    -> Real {
    Real out;
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            const std::size_t from = kind == 1 ? (i % 2) * 3 + j : i * cols + j;
            double x = v.empty() ? 0.0 : static_cast<double>(v.at(from % v.size()));
            if (kind == 2) {
                x *= 1e300;
            } else if (kind == 3) {
                x *= 1e-300;
            } else if (kind == 4) {
                x *= std::pow(10.0, -8.0 * static_cast<double>(i));
            } else if (kind == 5 && i > j + 1) {
                x = 0.0;
            }
            out.push_back(x);
        }
    }
    return out;
}

[[nodiscard]] auto size_of(const Real& a) -> double {
    double out = 0.0;
    for (const double x : a) {
        out = std::max(out, std::abs(x));
    }
    return out == 0.0 ? 1.0 : out;
}

// Whether left * middle * right' is a, with a taken as size 1.
[[nodiscard]] auto product_is(const Real& q, const Real& r, std::size_t rows, std::size_t cols,
                              const Real& a) -> bool {
    const double size = size_of(a);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < rows; ++k) {
                sum += cell(q, rows, i, k) * (cell(r, cols, k, j) / size);
            }
            if (std::abs(sum - cell(a, cols, i, j) / size) > 1e-10) {
                return false;
            }
        }
    }
    return true;
}

auto qr_law(const Ints& v, std::int64_t rows, std::int64_t cols, std::int64_t kind)
    -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    const Real a = make(v, m, n, kind);
    const auto d = numeric_qr(a, m, n);
    if (!d) {
        return "refused";
    }
    const auto defect = orthonormality_defect(d->q, m, m);
    if (!defect || *defect > 1e-10) {
        return "Q is not orthonormal";
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n && j < i; ++j) {
            if (cell(d->r, n, i, j) != 0.0) {
                return "R is not triangular";
            }
        }
    }
    return product_is(d->q, d->r, m, n, a) ? fuzz::pass() : fuzz::Verdict{"Q R is not A"};
}

auto schur_law(const Ints& v, std::int64_t dim, std::int64_t kind) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Real a = make(v, n, n, kind);
    const auto d = real_schur(a, n);
    if (!d) {
        return "no Schur form";
    }
    const auto defect = orthonormality_defect(d->q, n, n);
    if (!defect || *defect > 1e-10) {
        return "Q is not orthonormal";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j + 1 < i; ++j) {
            if (cell(d->t, n, i, j) != 0.0) {
                return "T has an entry below the subdiagonal";
            }
        }
        if (i >= 2 && cell(d->t, n, i, i - 1) != 0.0 && cell(d->t, n, i - 1, i - 2) != 0.0) {
            return "two blocks of T overlap";
        }
    }
    // Q T Q' = A, scaled.
    const double size = size_of(a);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                for (std::size_t l = 0; l < n; ++l) {
                    sum += cell(d->q, n, i, k) * (cell(d->t, n, k, l) / size) * cell(d->q, n, j, l);
                }
            }
            if (std::abs(sum - cell(a, n, i, j) / size) > 1e-9) {
                return "Q T Q' is not A";
            }
        }
    }
    const auto values = schur_eigenvalues(*d);
    if (!values || values->size() != n) {
        return "eigenvalues";
    }
    std::complex<double> sum{};
    double trace = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        sum += values->at(i) / size;
        trace += cell(a, n, i, i) / size;
    }
    return std::abs(sum - trace) <= 1e-8 ? fuzz::pass()
                                         : fuzz::Verdict{"the eigenvalues do not add to the trace"};
}

// [[a, b], [c, d]] has the roots of x^2 - (a + d) x + (ad - bc).
auto two_by_two(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d,
                std::int64_t shift) -> fuzz::Verdict {
    const double unit = std::pow(10.0, static_cast<double>(shift));
    const Real m{static_cast<double>(a) * unit, static_cast<double>(b) * unit,
                 static_cast<double>(c) * unit, static_cast<double>(d) * unit};
    const auto s = real_schur(m, 2);
    if (!s) {
        return "no Schur form";
    }
    const auto values = schur_eigenvalues(*s);
    if (!values) {
        return "eigenvalues";
    }
    const std::complex<double> root = std::sqrt(std::complex<double>{
        static_cast<double>((a - d) * (a - d) + 4 * b * c), 0.0});
    const double middle = static_cast<double>(a + d);
    for (const std::complex<double> want : {(middle + root) / 2.0, (middle - root) / 2.0}) {
        const auto near = [&](const std::complex<double>& z) {
            return std::abs(z / unit - want) < 1e-6 * (1.0 + std::abs(want));
        };
        if (std::ranges::none_of(*values, near)) {
            return std::format("no eigenvalue at {} + {}i", want.real(), want.imag());
        }
    }
    return fuzz::pass();
}

// Columns of Q orthogonal and Q R = A, over the rationals.
auto exact_law(const Matrix& a) -> fuzz::Verdict {
    const auto d = exact_orthogonal_qr(a);
    if (!d) {
        return fuzz::skip();
    }
    const auto back = d->q.multiply(d->r);
    if (!back || !(*back == a)) {
        return "Q R is not A";
    }
    const auto gram = d->q.transpose().and_then(
        [&](const Matrix& t) { return t.multiply(d->q); });
    if (!gram) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < gram->rows(); ++i) {
        for (std::size_t j = 0; j < gram->cols(); ++j) {
            if (i != j && !gram->at(i, j).is_zero()) {
                return "columns of Q are not orthogonal";
            }
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto ints = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 25);
    const auto sides = fuzz::integers(1, 6);
    const auto kinds = fuzz::integers(0, 5);
    const auto entry = fuzz::integers(-6, 6);
    const auto shifts = fuzz::one_of(std::vector<std::int64_t>{-300, -8, 0, 8, 300});
    const auto values = fuzz::vectors_of(
        fuzz::one_of(std::vector<double>{0.0, 1.0, -1.0, 3.0, 1e-200, 1e200, 1.7e308,
                                         std::numeric_limits<double>::quiet_NaN()}),
        4, 4);
    const auto tolerances = fuzz::one_of(std::vector<double>{1e-12, 0.0, 1.0, -1.0});
    const auto iterations = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 1000, std::numeric_limits<std::size_t>::max()});
    const auto exact = fuzz::matrices(1, 4, 1, 3, fuzz::small_rationals(4));

    return fuzz::Suite("fuzz: nimblecas.qrschur", 300)
        .function("exact_orthogonal_qr",
                  [](const Matrix& a) {
                      return exact_orthogonal_qr(a).transform([](const ExactOrthogonalQr& d) {
                          return std::pair{d.q, d.r};
                      });
                  },
                  exact)
        .function("numeric_qr",
                  [](const Real& a) {
                      return numeric_qr(a, 2, 2).transform(
                          [](const NumericQr& d) { return std::pair{d.q, d.r}; });
                  },
                  values)
        .function("real_schur",
                  [](const Real& a, double tol, std::size_t it) {
                      return real_schur(a, 2, tol, it).transform(
                          [](const NumericSchur& d) { return std::pair{d.q, d.t}; });
                  },
                  values, tolerances, iterations)
        .function("schur_eigenvalues",
                  [](const Real& a, double tol) {
                      return schur_eigenvalues(NumericSchur{2, a, a}, tol)
                          .transform([](const std::vector<std::complex<double>>& z) {
                              Real out;
                              for (const auto& x : z) {
                                  out.push_back(x.real());
                                  out.push_back(x.imag());
                              }
                              return out;
                          });
                  },
                  values, tolerances)
        .function("qr_residual",
                  [](const Real& a) {
                      return numeric_qr(a, 2, 2).and_then(
                          [&](const NumericQr& d) { return qr_residual(d, a); });
                  },
                  values)
        .function("schur_residual",
                  [](const Real& a) {
                      return real_schur(a, 2).and_then(
                          [&](const NumericSchur& d) { return schur_residual(d, a); });
                  },
                  values)
        .function("orthonormality_defect",
                  [](const Real& a) { return orthonormality_defect(a, 2, 2); }, values)
        .law("qr_law", qr_law, ints, sides, sides, kinds)
        .law("schur_law", schur_law, ints, sides, kinds)
        .law("two_by_two", two_by_two, entry, entry, entry, entry, shifts)
        .law("exact_law", exact_law, exact)
        .run();
}
