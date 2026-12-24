// Fuzz tests for nimblecas.krylov.
// @author Olumuyiwa Oluwasanmi
//
// Systems with a known solution at any scale, the residual recomputed here; the exact
// routines against their defining identities.

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;
import nimblecas.krylov;
import nimblecas.krylov.iteration;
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

// Symmetric and diagonally dominant with a positive diagonal, so positive definite and good
// for every one of the solvers.
[[nodiscard]] auto definite(const Ints& v, std::size_t n) -> Real {
    Real out;
    for (std::size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t from = std::min(i, j) * 7 + std::max(i, j);
            const double x = v.empty() ? 0.0 : static_cast<double>(v.at(from % v.size()) % 3);
            out.push_back(i == j ? 0.0 : x);
            sum += std::abs(out.back());
        }
        out.at(i * n + i) = sum + 1.0;
    }
    return out;
}

[[nodiscard]] auto solve(std::int64_t which, const MatVec& a, const Real& b, double tol,
                         std::size_t iterations, std::size_t restart)
    -> Result<IterativeResult> {
    switch (which) {
        case 0: return gmres(a, b, tol, iterations, restart);
        case 1: return minres(a, b, tol, iterations);
        case 2: return cg(a, b, tol, iterations);
        default: return bicgstab(a, b, tol, iterations);
    }
}

auto systems(const Ints& v, std::int64_t dim, std::int64_t which, std::int64_t shift,
             std::size_t restart) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Real m = definite(v, n);
    const double unit = std::pow(10.0, static_cast<double>(shift));
    Real x;
    for (std::size_t i = 0; i < n; ++i) {
        x.push_back(v.empty() ? 0.0 : static_cast<double>(v.at((i * 3 + 1) % v.size())));
    }
    Real b;
    for (std::size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            sum += cell(m, n, i, j) * x.at(j);
        }
        b.push_back(sum * unit);
    }
    const auto r = solve(which, dense_matvec(m, n), b, 1e-10, 500, restart);
    if (!r) {
        return "refused";
    }
    // Restarted short of the dimension, GMRES may stagnate; it must then say so.
    if (!r->converged) {
        return which == 0 && restart != 0 && restart < n
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("residual {} left", r->residual / unit)};
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(r->x.at(i) / unit - x.at(i)) > 1e-6) {
            return "converged to another x";
        }
    }
    return fuzz::pass();
}

// What a solver reports is what it returns: the residual is that of x, and "converged" means it
// is within the tolerance, also when one iteration is all that is allowed.
auto reported(const Ints& v, std::int64_t dim, std::int64_t which, std::int64_t shift,
              std::size_t iterations) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Real m = definite(v, n);
    const double unit = std::pow(10.0, static_cast<double>(shift));
    Real b;
    for (std::size_t i = 0; i < n; ++i) {
        b.push_back((static_cast<double>(i * i) - 2.0) * unit);
    }
    const auto r = solve(which, dense_matvec(m, n), b, 1e-10, iterations, 0);
    if (!r) {
        return "refused";
    }
    // Norms in units of `unit`, whose squares do not leave the range of a double.
    double left = 0.0;
    double size = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        double sum = b.at(i) / unit;
        for (std::size_t j = 0; j < n; ++j) {
            sum -= cell(m, n, i, j) * (r->x.at(j) / unit);
        }
        left = std::hypot(left, sum);
        size = std::hypot(size, b.at(i) / unit);
    }
    if (std::abs(r->residual / unit - left) > 1e-6 * left + 1e-9 * size) {
        return std::format("residual reported {}, found {}", r->residual / unit, left);
    }
    if (r->converged && left > 1e-9 * size) {
        return std::format("converged with residual {} of {}", left, size);
    }
    return fuzz::pass();
}

// The same matrix in compressed rows gives the same products.
auto compressed(const Ints& v, std::int64_t dim) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Real m = definite(v, n);
    std::vector<int> offsets{0};
    std::vector<int> columns;
    Real values;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (cell(m, n, i, j) != 0.0) {
                columns.push_back(static_cast<int>(j));
                values.push_back(cell(m, n, i, j));
            }
        }
        offsets.push_back(static_cast<int>(values.size()));
    }
    Real x;
    for (std::size_t i = 0; i < n; ++i) {
        x.push_back(static_cast<double>(i + 1));
    }
    Real one(n);
    Real two(n);
    dense_matvec(m, n)(x, one);
    csr_matvec(offsets, columns, values, n)(x, two);
    return one == two ? fuzz::pass() : fuzz::Verdict{"products differ"};
}

// Ritz values of a symmetric matrix at full dimension add to its trace and lie within its
// Gershgorin discs; the Hessenberg matrix of the same space has the same trace.
auto ritz(const Ints& v, std::int64_t dim) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Real m = definite(v, n);
    Real start;
    for (std::size_t i = 0; i < n; ++i) {
        start.push_back(1.0 + static_cast<double>(i) * static_cast<double>(i));
    }
    const auto values = lanczos_ritz(dense_matvec(m, n), start, n);
    const auto h = arnoldi_hessenberg(dense_matvec(m, n), start, n);
    if (!values || !h) {
        return "refused";
    }
    double top = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        top = std::max(top, 2.0 * cell(m, n, i, i));
    }
    for (const double e : *values) {
        if (e < 1.0 - 1e-6 || e > top + 1e-6) {
            return "a Ritz value outside the discs";
        }
    }
    double of_h = 0.0;
    for (std::size_t i = 0; i < h->dim; ++i) {
        of_h += cell(h->h, h->dim, i, i);
    }
    double of_values = 0.0;
    for (const double e : *values) {
        of_values += e;
    }
    return std::abs(of_h - of_values) < 1e-6 * (1.0 + std::abs(of_h))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("two bases, two traces {} {} : {} {}", values->size(), h->dim, of_values, of_h)};
}

// A x = b exactly, and the Arnoldi basis is orthogonal.
auto exact(const Matrix& a, const std::vector<Rational>& b) -> fuzz::Verdict {
    const auto gram = a.transpose().and_then([&](const Matrix& t) { return t.multiply(a); });
    if (!gram || b.size() != a.rows()) {
        return fuzz::skip();
    }
    std::vector<std::vector<Rational>> column;
    for (const Rational& x : b) {
        column.push_back({x});
    }
    const auto rhs = Matrix::from_rows(column);
    if (rhs) {
        const auto x = conjugate_gradient(*gram, *rhs);
        if (x) {
            const auto back = gram->multiply(*x);
            if (back && !(*back == *rhs)) {
                return "A x is not b";
            }
        }
    }
    const auto arnoldi = arnoldi_rational(a, b, a.rows());
    if (!arnoldi) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < arnoldi->basis.size(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            Rational dot;
            for (std::size_t k = 0; k < b.size(); ++k) {
                const auto next = arnoldi->basis.at(i).at(k)
                                      .multiply(arnoldi->basis.at(j).at(k))
                                      .and_then([&](const Rational& p) { return dot.add(p); });
                if (!next) {
                    return fuzz::skip();
                }
                dot = *next;
            }
            if (i == j ? !(dot == arnoldi->gram_diagonal.at(i)) : !dot.is_zero()) {
                return "basis not orthogonal";
            }
        }
    }
    return fuzz::pass();
}

[[nodiscard]] auto shown(const Result<IterativeResult>& r) {
    return r.transform([](const IterativeResult& d) {
        return std::tuple{d.x, d.iterations, d.residual, d.converged};
    });
}

}  // namespace

auto main() -> int {
    constexpr auto kHuge = std::numeric_limits<std::size_t>::max();
    const auto ints = fuzz::vectors_of(fuzz::integers(-20, 20), 1, 30);
    const auto sides = fuzz::integers(1, 6);
    const auto whiches = fuzz::integers(0, 3);
    const auto shifts = fuzz::one_of(std::vector<std::int64_t>{-200, -8, 0, 8, 200});
    const auto counts =
        fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 5, 100, kHuge - 1, kHuge});
    const auto numbers = fuzz::one_of(std::vector<double>{
        0.0, 1.0, -1.0, 3.0, 1e-200, 1e200, 1.7e308, std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()});
    const auto values = fuzz::vectors_of(numbers, 0, 5);
    const auto tolerances = fuzz::one_of(std::vector<double>{
        1e-10, 0.0, 1.0, -1.0, std::numeric_limits<double>::infinity()});
    // A right side of two entries beside a 2 x 2 matrix, and sometimes neither fits.
    const auto pairs = fuzz::vectors_of(numbers, 4, 4);
    const auto rights = fuzz::vectors_of(numbers, 2, 2);
    const auto sizes = fuzz::one_of(std::vector<std::size_t>{2, 2, 2, 0, 3, kHuge});
    const auto csr = fuzz::one_of(std::vector<std::vector<int>>{
        {0, 1, 2}, {0, 2, 2}, {0, 2, 4}, {1, 2, 3}, {0, 2, 1}, {0, -1, 2}, {0, 1}, {}});
    const auto columns = fuzz::one_of(std::vector<std::vector<int>>{
        {0, 1}, {1, 0}, {0, 1, 0, 1}, {0, 2}, {-1, 0}, {}});
    const auto small = fuzz::square_matrices(2, fuzz::small_rationals(3));
    const auto right = fuzz::matrices(2, 2, 1, 1, fuzz::small_rationals(3));
    const auto vectors = fuzz::vectors_of(fuzz::small_rationals(3), 2, 2);

    const auto with = [](std::int64_t which) {
        return [which](const Real& m, std::size_t n, const Real& b, double tol, std::size_t it,
                       std::size_t restart) {
            return shown(solve(which, dense_matvec(m, n), b, tol, it, restart));
        };
    };
    // A'A is symmetric, and definite when A has full rank.
    const auto normal = [](const Matrix& a) {
        return a.transpose().and_then([&](const Matrix& t) { return t.multiply(a); });
    };

    return fuzz::Suite("fuzz: nimblecas.krylov", 200)
        .function("conjugate_gradient_steps",
                  [normal](const Matrix& a, const Matrix& b) {
                      return normal(a)
                          .and_then([&](const Matrix& s) { return conjugate_gradient_steps(s, b); })
                          .transform([](const ExactCGResult& r) {
                              return std::pair{r.solution, r.steps};
                          });
                  },
                  small, right)
        .function("conjugate_gradient",
                  [normal](const Matrix& a, const Matrix& b) {
                      return normal(a).and_then(
                          [&](const Matrix& s) { return conjugate_gradient(s, b); });
                  },
                  small, right)
        .function("krylov_basis",
                  [](const Matrix& a, const std::vector<Rational>& b, std::size_t m) {
                      return krylov_basis(a, b, m);
                  },
                  small, vectors, counts)
        .function("arnoldi_rational",
                  [](const Matrix& a, const std::vector<Rational>& b, std::size_t m) {
                      return arnoldi_rational(a, b, m).transform([](const RationalArnoldi& r) {
                          return std::tuple{r.basis, r.gram_diagonal, r.breakdown};
                      });
                  },
                  small, vectors, counts)
        .function("lanczos_rational",
                  [normal](const Matrix& a, const std::vector<Rational>& b, std::size_t m) {
                      return normal(a)
                          .and_then([&](const Matrix& s) { return lanczos_rational(s, b, m); })
                          .transform([](const RationalLanczos& r) {
                              return std::tuple{r.basis, r.alpha, r.superdiagonal};
                          });
                  },
                  small, vectors, counts)
        .function("dense_matvec",
                  [](const Real& m, std::size_t n, const Real& b) {
                      return shown(cg(dense_matvec(m, n), b));
                  },
                  pairs, sizes, rights)
        .function("csr_matvec",
                  [](const std::vector<int>& o, const std::vector<int>& c, const Real& v,
                     std::size_t n, const Real& b) {
                      return shown(cg(csr_matvec(o, c, std::span{v}.first(c.size()), n), b));
                  },
                  csr, columns, pairs, sizes, rights)
        .function("gmres", with(0), pairs, sizes, rights, tolerances, counts, counts)
        .function("minres", with(1), pairs, sizes, rights, tolerances, counts, counts)
        .function("cg", with(2), pairs, sizes, rights, tolerances, counts, counts)
        .function("bicgstab", with(3), pairs, sizes, rights, tolerances, counts, counts)
        .function("lanczos_ritz",
                  [](const Real& m, std::size_t n, const Real& b, std::size_t k) {
                      return lanczos_ritz(dense_matvec(m, n), b, k);
                  },
                  pairs, sizes, rights, counts)
        .function("arnoldi_hessenberg",
                  [](const Real& m, std::size_t n, const Real& b, std::size_t k) {
                      return arnoldi_hessenberg(dense_matvec(m, n), b, k)
                          .transform([](const DoubleHessenberg& h) { return h.h; });
                  },
                  pairs, sizes, rights, counts)
        .law("systems", systems, ints, sides, whiches, shifts, counts)
        .law("reported", reported, ints, sides, whiches, shifts, fuzz::integers(0, 3))
        .law("compressed", compressed, ints, sides)
        .law("ritz", ritz, ints, sides)
        .law("exact", exact, fuzz::square_matrices(3, fuzz::small_rationals(3)),
             fuzz::vectors_of(fuzz::small_rationals(3), 3, 3))
        .run();
}
