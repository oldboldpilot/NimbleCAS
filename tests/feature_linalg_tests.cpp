// Feature/integration tests: exact linear algebra (matrix, eigen, matdecomp, bandsolve, cmatrix, matexp, lp, stats).
// @author Olumuyiwa Oluwasanmi
//
// These are cross-module *feature* tests, not per-module unit tests: each case wires
// two or more of the exact linear-algebra modules together and asserts a concrete value
// or an exact mathematical identity that only holds because every intermediate step is a
// Rational (never a float). Nothing here is approximate — the empty product of the
// eigenvalues equals the LU pivot product equals Matrix::determinant, on the nose.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.complex;
import nimblecas.matrix;
import nimblecas.eigen;
import nimblecas.matdecomp;
import nimblecas.bandsolve;
import nimblecas.cmatrix;
import nimblecas.matexp;
import nimblecas.lp;
import nimblecas.stats;
import nimblecas.testing;

using nimblecas::characteristic_polynomial_int64;
using nimblecas::Complex;
using nimblecas::ComplexMatrix;
using nimblecas::covariance;
using nimblecas::covariance_matrix;
using nimblecas::eigenvectors_for;
using nimblecas::is_nilpotent;
using nimblecas::is_symmetric;
using nimblecas::is_tridiagonal;
using nimblecas::is_upper_triangular;
using nimblecas::LpStatus;
using nimblecas::lu_decompose;
using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::matrix_exp;
using nimblecas::matrix_exp_pade;
using nimblecas::matrix_exp_taylor;
using nimblecas::maximize;
using nimblecas::mean;
using nimblecas::Rational;
using nimblecas::RationalPoly;
using nimblecas::rational_eigenvalues_int64;
using nimblecas::solve_banded;
using nimblecas::solve_tridiagonal;
using nimblecas::variance;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto matrix_of_rows(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }

// --- Rational / Matrix builders (mirroring tests/matrix_tests.cpp) ----------

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

[[nodiscard]] auto ri(std::int64_t v) -> Rational {
    return Rational::from_int(v);
}

// Build a Matrix from integer rows (low-index row first).
[[nodiscard]] auto mat(const std::vector<std::vector<std::int64_t>>& rows) -> Matrix {
    std::vector<std::vector<Rational>> r;
    r.reserve(rows.size());
    for (const auto& row : rows) {
        std::vector<Rational> rr;
        rr.reserve(row.size());
        for (const std::int64_t v : row) {
            rr.push_back(Rational::from_int(v));
        }
        r.push_back(std::move(rr));
    }
    return Matrix::from_rows(std::move(r)).value_or(Matrix::zero(0, 0));
}

// A single-column Matrix from a list of Rationals.
[[nodiscard]] auto col(const std::vector<Rational>& entries) -> Matrix {
    std::vector<std::vector<Rational>> rows;
    rows.reserve(entries.size());
    for (const auto& e : entries) {
        rows.push_back({e});
    }
    return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0));
}

// The permutation matrix P with (P*A) row i equal to A row permutation[i]; i.e. P has a
// single 1 in row i at column permutation[i]. Used to check P*A == L*U from an LU result.
[[nodiscard]] auto perm_matrix(const std::vector<std::size_t>& permutation) -> Matrix {
    const std::size_t n = permutation.size();
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, ri(0)));
    for (std::size_t i = 0; i < n; ++i) {
        rows[i][permutation[i]] = ri(1);
    }
    return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0));
}

// --- ComplexMatrix builders --------------------------------------------------

[[nodiscard]] auto ci(std::int64_t v) -> Complex {
    return Complex::from_int(v);
}

[[nodiscard]] auto cmat(std::vector<std::vector<Complex>> rows) -> ComplexMatrix {
    return ComplexMatrix::from_rows(std::move(rows)).transform([&](const auto& value) -> ComplexMatrix { return value; }).value_or(ComplexMatrix{});
}

// --- polynomial / spectral helpers ------------------------------------------

// Horner evaluation of an exact rational polynomial at x (RationalPoly exposes no eval).
[[nodiscard]] auto poly_eval(const RationalPoly& p, const Rational& x) -> Rational {
    Rational acc;  // 0/1
    const auto coeffs = p.coefficients();  // ascending: coeffs[i] multiplies x^i
    for (std::size_t i = coeffs.size(); i-- > 0;) {
        acc = (acc.multiply(x) + coeffs[i]).value_or(Rational::from_int(-987654321));
    }
    return acc;
}

// Product of the eigenvalues counted with algebraic multiplicity.
[[nodiscard]] auto eigenvalue_product(
    const std::vector<std::pair<Rational, std::int64_t>>& spectrum) -> Rational {
    Rational prod = ri(1);
    for (const auto& [value, mult] : spectrum) {
        for (std::int64_t k = 0; k < mult; ++k) {
            prod = prod.multiply(value).value_or(Rational::from_int(-987654321));
        }
    }
    return prod;
}

// Sum of the eigenvalues counted with algebraic multiplicity.
[[nodiscard]] auto eigenvalue_sum(
    const std::vector<std::pair<Rational, std::int64_t>>& spectrum) -> Rational {
    Rational total;  // 0/1
    for (const auto& [value, mult] : spectrum) {
        total = (total + value.multiply(ri(mult))).value_or(Rational::from_int(-987654321));
    }
    return total;
}

// Product of the diagonal of U (the pivots) from an LU decomposition.
[[nodiscard]] auto diagonal_product(const Matrix& u) -> Rational {
    Rational prod = ri(1);
    for (std::size_t i = 0; i < u.rows(); ++i) {
        prod = prod.multiply(u.at(i, i)).value_or(Rational::from_int(-987654321));
    }
    return prod;
}

}  // namespace

auto main() -> int {
    return TestSuite("feature.linalg")
        // === MATRIX core: inverse / solve / singularity / product laws ==============
        .test("inverse_is_two_sided_and_solves_its_columns",
              [](TestContext& t) {
                  // A concrete invertible 3x3 (from the unit suite's solvable system).
                  auto a = mat({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
                  t.with(a.inverse(), "inverse gives a value", [&](const auto& inv) {
                      t.expect_that(a.multiply(inv), [&](const auto& value) { return value == Matrix::identity(3); }, "A * A^-1 == I");
                      t.expect_that(inv.multiply(a), [&](const auto& value) { return value == Matrix::identity(3); }, "A^-1 * A == I");

                      // Solving A x = b then re-multiplying must return b bit-for-bit; the
                      // solution here is the exact integer vector (2, 3, -1).
                      auto b = col({ri(8), ri(-11), ri(-3)});
                      t.with(a.solve(b), "solve gives a value", [&](const auto& x) {
                          t.expect(x == col({ri(2), ri(3), ri(-1)}), "solve yields (2,3,-1)");
                          t.expect(a.multiply(x) == b, "A * solve(A,b) == b exactly");
                      });

                      // The inverse's columns are exactly solve(A, e_j): compare against I.
                      t.expect(a.solve(Matrix::identity(3)) == inv,
                               "solve(A, I) == A^-1");
                  });
              })
        .test("solve_with_rational_solution_is_exact",
              [](TestContext& t) {
                  // 3x + y = 1, x - y = 1  =>  x = 1/2, y = -1/2 (needs exact fractions).
                  auto a = mat({{3, 1}, {1, -1}});
                  auto b = col({ri(1), ri(1)});
                  t.with(a.solve(b), "solve gives a value", [&](const auto& x) {
                      t.expect(x == col({rat(1, 2), rat(-1, 2)}), "solution is (1/2, -1/2)");
                      t.expect(a.multiply(x) == b, "A * x == b over Q");
                  });
              })
        .test("singular_matrix_det_zero_inverse_and_solve_domain_error",
              [](TestContext& t) {
                  auto s = mat({{1, 2}, {2, 4}});  // rank 1, det 0
                  t.expect(s.determinant() == ri(0), "singular det == 0");
                  t.expect(s.inverse() == std::unexpected(MathError::domain_error),
                           "inverse of singular -> domain_error");
                  t.expect(s.solve(col({ri(1), ri(2)})) == std::unexpected(MathError::domain_error),
                           "solve of singular -> domain_error");
              })
        .test("transpose_reverses_a_product",
              [](TestContext& t) {
                  auto a = mat({{1, 2, 3}, {4, 5, 6}});   // 2x3
                  auto b = mat({{1, 0}, {0, 1}, {1, 1}});  // 3x2
                  t.with(a.multiply(b).and_then([&](const auto& value) { return value.transpose(); }), "multiply gives a value", [&](const auto& lhs) {  // (A*B)^T
                      t.with(b.transpose() * a.transpose(), "the product gives a value", [&](const auto& rhs) {  // B^T*A^T
                          t.expect(lhs == rhs, "(A*B)^T == B^T * A^T");
                      });
                  });
              })
        .test("determinant_is_multiplicative",
              [](TestContext& t) {
                  auto a = mat({{1, 2}, {3, 4}});   // det -2
                  auto b = mat({{2, 0}, {1, 3}});   // det  6
                  t.with(zip_results(a.determinant(), b.determinant()), "determinant gives a value", [&](const auto& made) {
                      const auto& [det_a, det_b] = made;
                      t.with(a.multiply(b).and_then([&](const auto& value) { return value.determinant(); }), "multiply gives a value", [&](const auto& det_ab) {
                          t.expect(det_a == ri(-2) && det_b == ri(6), "det A, det B by hand");
                          t.expect(det_ab == det_a.multiply(det_b), "det(A*B) == det A * det B");
                          t.expect(det_ab == ri(-12), "det(A*B) == -12");
                      });
                  });
              })
        // === EIGEN <-> characteristic polynomial ====================================
        .test("char_poly_vanishes_at_each_rational_eigenvalue",
              [](TestContext& t) {
                  // [[1,2],[2,1]] has characteristic polynomial (lambda-3)(lambda+1).
                  auto a = mat({{1, 2}, {2, 1}});
                  t.with(zip_results(characteristic_polynomial_int64(a), rational_eigenvalues_int64(a)), "characteristic_polynomial_int64 and rational_eigenvalues_int64 give values", [&](const auto& made) {
                      const auto& [poly, spectrum] = made;
                      t.expect(spectrum.size() == 2, "two distinct rational eigenvalues");
                      for (const auto& [value, mult] : spectrum) {
                          t.expect(poly_eval(poly, value) == ri(0),
                                   "p(eigenvalue) == 0 exactly");
                          t.expect(mult == 1, "each eigenvalue is simple");
                      }
                  });
              })
        .test("eigenvalue_product_is_det_and_sum_is_trace",
              [](TestContext& t) {
                  // A non-triangular matrix whose whole spectrum is rational: {3, -1}.
                  auto a = mat({{1, 2}, {2, 1}});
                  t.with(rational_eigenvalues_int64(a), "rational_eigenvalues_int64 gives a value", [&](const auto& spectrum) {
                      t.expect(eigenvalue_product(spectrum) == a.determinant(),
                               "prod(eigenvalues) == det(A) == -3");
                      t.expect(eigenvalue_product(spectrum) == ri(-3), "product is -3");
                      t.expect(eigenvalue_sum(spectrum) == a.trace(),
                               "sum(eigenvalues) == trace(A) == 2");
                      t.expect(eigenvalue_sum(spectrum) == ri(2), "sum is 2");
                  });
              })
        .test("eigenvector_satisfies_A_v_equals_lambda_v",
              [](TestContext& t) {
                  auto a = mat({{1, 2}, {2, 1}});
                  const Rational lambda = ri(3);
                  t.with(eigenvectors_for(a, lambda), "eigenvectors_for gives a value", [&](auto basis) {
                      t.expect(basis.size() == 1, "eigenspace of 3 is one-dimensional");
                      auto v = col(basis.front());              // the (1,1) eigenvector
                      t.with(a.multiply(v), "multiply gives a value", [&](const auto& av) {  // A v
                          t.with(v.scale(lambda), "scale gives a value", [&](const auto& lv) {  // lambda v
                              t.expect(av == lv, "A v == lambda v exactly");
                          });
                          t.expect(av == col({ri(3), ri(3)}), "A v == (3,3)");
                      });
                  });
              })
        // === MATDECOMP: LU reconstruction, pivot-product determinant, structure =====
        .test("lu_reconstructs_P_A_equals_L_U",
              [](TestContext& t) {
                  // A zero (0,0) entry forces a row swap, exercising the permutation.
                  auto a = mat({{0, 2, 1}, {1, 1, 1}, {2, 1, 0}});
                  t.with(lu_decompose(a), "lu_decompose gives a value", [&](const auto& lu) {
                      auto p = perm_matrix(lu.permutation);
                      t.with(zip_results(p.multiply(a), lu.l.multiply(lu.u)), "multiply gives a value", [&](const auto& made) {
                          const auto& [pa, lu_prod] = made;
                          t.expect(pa == lu_prod, "P*A == L*U exactly");
                      });
                      t.expect(is_upper_triangular(lu.u), "U is upper-triangular");
                      t.expect(lu.sign == -1, "a single swap gives sign -1");
                  });
              })
        .test("determinant_equals_sign_times_pivot_product",
              [](TestContext& t) {
                  auto a = mat({{2, 1, 1}, {4, 3, 3}, {8, 7, 9}});
                  t.with(lu_decompose(a), "lu_decompose gives a value", [&](const auto& lu) {
                      t.with(ri(lu.sign).multiply(diagonal_product(lu.u)), "multiply gives a value", [&](const auto& from_lu) {
                          t.expect(from_lu == a.determinant(),
                                   "sign * prod(diag U) == Matrix::determinant");
                          t.expect(from_lu == ri(4), "determinant is 4");
                      });
                  });
              })
        .test("structure_predicates_on_constructed_matrices",
              [](TestContext& t) {
                  t.expect(is_symmetric(mat({{1, 2, 3}, {2, 5, 6}, {3, 6, 9}})),
                           "constructed symmetric matrix is symmetric");
                  t.expect(!is_symmetric(mat({{1, 2}, {3, 4}})), "generic matrix not symmetric");
                  t.expect(is_upper_triangular(mat({{1, 2, 3}, {0, 4, 5}, {0, 0, 6}})),
                           "constructed upper-triangular matrix");
                  t.expect(is_tridiagonal(mat({{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}})),
                           "constructed tridiagonal matrix");
                  t.expect(!is_tridiagonal(mat({{2, 0, 1}, {0, 2, 0}, {1, 0, 2}})),
                           "corner entry breaks tridiagonality");
              })
        // === BANDSOLVE <-> MATRIX ===================================================
        .test("thomas_matches_dense_solve_on_the_1d_laplacian",
              [](TestContext& t) {
                  // tridiag(-1, 2, -1), n = 4, rhs = ones  =>  x = (2,3,3,2).
                  const std::vector<Rational> sub{ri(-1), ri(-1), ri(-1)};
                  const std::vector<Rational> diag{ri(2), ri(2), ri(2), ri(2)};
                  const std::vector<Rational> super{ri(-1), ri(-1), ri(-1)};
                  const std::vector<Rational> rhs{ri(1), ri(1), ri(1), ri(1)};

                  t.with(solve_tridiagonal(sub, diag, super, rhs), "solve_tridiagonal gives a value", [&](const auto& thomas) {
                      const auto expected = std::vector<Rational>{ri(2), ri(3), ri(3), ri(2)};
                      t.expect(thomas == expected, "Thomas solution is (2,3,3,2)");

                      // Same system solved densely; the two exact solutions must coincide.
                      auto dense_a = mat({{2, -1, 0, 0}, {-1, 2, -1, 0}, {0, -1, 2, -1}, {0, 0, -1, 2}});
                      auto b = col({ri(1), ri(1), ri(1), ri(1)});
                      t.with(dense_a.solve(b), "solve gives a value", [&](const auto& dense_x) {
                          t.expect(col(thomas) == dense_x, "Thomas == Matrix::solve");
                          t.expect(dense_a.multiply(dense_x) == b, "A * x == b");
                      });
                  });
              })
        .test("band_solver_bandwidth_one_matches_thomas",
              [](TestContext& t) {
                  const std::vector<Rational> sub{ri(-1), ri(-1), ri(-1)};
                  const std::vector<Rational> diag{ri(2), ri(2), ri(2), ri(2)};
                  const std::vector<Rational> super{ri(-1), ri(-1), ri(-1)};
                  const std::vector<Rational> rhs{ri(1), ri(1), ri(1), ri(1)};

                  t.with(solve_tridiagonal(sub, diag, super, rhs), "solve_tridiagonal gives a value", [&](const auto& thomas) {
                      auto dense_a = mat({{2, -1, 0, 0}, {-1, 2, -1, 0}, {0, -1, 2, -1}, {0, 0, -1, 2}});
                      auto b = col({ri(1), ri(1), ri(1), ri(1)});
                      t.with(solve_banded(dense_a, 1, 1, b), "solve_banded gives a value", [&](const auto& banded) {  // bandwidth-1 LU
                          t.expect(banded == col(thomas), "solve_banded(bw 1) == Thomas");
                          t.expect(banded == col({ri(2), ri(3), ri(3), ri(2)}), "band solution (2,3,3,2)");
                      });
                  });
              })
        // === CMATRIX: Pauli algebra, adjoint involution, unitary/normal =============
        .test("pauli_matrices_are_hermitian_and_unitary",
              [](TestContext& t) {
                  const Complex i = Complex::i();
                  t.with(i.negate(), "negate gives a value", [&](auto neg_i) {
                      auto x = cmat({{ci(0), ci(1)}, {ci(1), ci(0)}});
                      auto y = cmat({{ci(0), neg_i}, {i, ci(0)}});
                      auto z = cmat({{ci(1), ci(0)}, {ci(0), ci(-1)}});
                      for (const ComplexMatrix& g : {std::cref(x), std::cref(y), std::cref(z)}) {
                          t.expect(g.is_hermitian() == true, "Pauli gate is Hermitian");
                          t.expect(g.is_unitary() == true, "Pauli gate is unitary");
                      }
                  });
              })
        .test("pauli_product_XY_equals_i_Z",
              [](TestContext& t) {
                  const Complex i = Complex::i();
                  t.with(i.negate(), "negate gives a value", [&](auto neg_i) {
                      auto x = cmat({{ci(0), ci(1)}, {ci(1), ci(0)}});
                      auto y = cmat({{ci(0), neg_i}, {i, ci(0)}});
                      auto z = cmat({{ci(1), ci(0)}, {ci(0), ci(-1)}});
                      t.with(zip_results(x.multiply(y), z.scale(i)), "multiply and scale give values", [&](const auto& made) {
                          const auto& [xy, iz] = made;
                          t.expect(xy == iz, "X*Y == i*Z");
                          t.expect(xy == cmat({{i, ci(0)}, {ci(0), neg_i}}), "X*Y == diag(i, -i)");
                      });
                  });
              })
        .test("adjoint_involution_and_non_hermitian_unitary_is_normal",
              [](TestContext& t) {
                  const Complex i = Complex::i();
                  auto one_plus_i = Complex::make(ri(1), ri(1));
                  auto a = cmat({{one_plus_i, ci(2)}, {i, ci(3)}});
                  t.expect(a.adjoint().and_then([&](const auto& value) { return value.adjoint(); }) == a, "adjoint(adjoint(A)) == A");

                  // The real 90-degree rotation: unitary but NOT Hermitian, hence normal.
                  auto u = cmat({{ci(0), ci(-1)}, {ci(1), ci(0)}});
                  t.with(u.adjoint() * u, "the product gives a value", [&](const auto& uh_u) {
                      t.expect(uh_u == ComplexMatrix::identity(2), "U^H * U == I");
                  });
                  t.expect(u.is_unitary() == true, "U is unitary");
                  t.expect(u.is_hermitian() == false, "U is not Hermitian");
                  t.expect(u.is_normal() == true, "non-Hermitian unitary is normal");
              })
        // === MATEXP: exact exponentials of nilpotents, Taylor/Pade boundary =========
        .test("exp_of_nilpotent_jordan_block_is_exact",
              [](TestContext& t) {
                  // 3x3 Jordan block N (nilpotency index 3): e^N = I + N + N^2/2 exactly.
                  auto n = mat({{0, 1, 0}, {0, 0, 1}, {0, 0, 0}});
                  t.expect_that(is_nilpotent(n), [&](const auto& value) { return value; }, "N is nilpotent");
                  t.with(matrix_exp_taylor(n, 5), "matrix_exp_taylor gives a value", [&](const auto& exp_n) {  // terms >= index 3 => exact
                      const auto expected = matrix_of_rows({{ri(1), ri(1), rat(1, 2)},
                                                         {ri(0), ri(1), ri(1)},
                                                         {ri(0), ri(0), ri(1)}})
                                          ;
                      t.expect(exp_n == expected, "e^N == I + N + N^2/2");
                  });

                  // e^0 == I via the scaling-and-squaring route.
                  t.expect_that(matrix_exp(Matrix::zero(3, 3), 2, 0), [&](const auto& value) { return value == Matrix::identity(3); }, "matrix_exp(0) == I");
              })
        .test("taylor_and_pade_agree_only_past_the_exactness_boundary",
              [](TestContext& t) {
                  // 4x4 Jordan block: nilpotency index m = 4, so [q/q] Pade is exact iff
                  // 2q+1 >= 4 (q >= 2); q = 1 (2q+1 = 3 < 4) is a genuine approximation.
                  auto j = mat({{0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {0, 0, 0, 0}});
                  t.expect_that(is_nilpotent(j), [&](const auto& value) { return value; }, "4x4 Jordan block is nilpotent");
                  t.with(matrix_exp_taylor(j, 4), "matrix_exp_taylor gives a value", [&](const auto& taylor) {  // exact e^J
                      t.with(matrix_exp_pade(j, 2), "matrix_exp_pade gives a value", [&](const auto& pade_hi) {  // 2q+1 = 5 >= 4: exact
                          t.with(matrix_exp_pade(j, 1), "matrix_exp_pade gives a value", [&](const auto& pade_lo) {  // 2q+1 = 3 <  4: not exact
                              t.expect(taylor == pade_hi, "Taylor == Pade(q=2) at exactness boundary");
                              t.expect_ne(taylor, pade_lo, "Pade(q=1) differs (J^3/4 vs J^3/6)");
                          });
                      });
                  });
              })
        // === LP: exact Simplex optimum / vertex, unbounded, domain errors ===========
        .test("simplex_solves_a_concrete_program_to_its_vertex",
              [](TestContext& t) {
                  // maximize 3x + 2y  s.t.  x + y <= 4,  x + 3y <= 6,  x,y >= 0.
                  const std::vector<std::vector<Rational>> a{{ri(1), ri(1)}, {ri(1), ri(3)}};
                  const std::vector<Rational> b{ri(4), ri(6)};
                  const std::vector<Rational> c{ri(3), ri(2)};
                  t.with(maximize(a, b, c), "maximize gives a value", [&](const auto& sol) {
                      t.expect(sol.status == LpStatus::optimal, "program is bounded/optimal");
                      t.expect(sol.value == ri(12), "optimum value is 12");
                      t.expect(sol.solution == std::vector<Rational>{ri(4), ri(0)},
                               "optimal vertex is (4, 0)");
                  });
              })
        .test("simplex_reports_unbounded_and_domain_errors",
              [](TestContext& t) {
                  // maximize x s.t. -x <= 0 (i.e. x >= 0): objective grows without bound.
                  t.with(maximize({{ri(-1)}}, {ri(0)}, {ri(1)}), "maximize gives a value", [&](const auto& unb) {
                      t.expect(unb.status == LpStatus::unbounded, "feasible cone is unbounded");
                      t.expect(unb.solution.empty(), "unbounded solution vector is empty");
                  });

                  // A negative right-hand side breaks the slack-basis feasibility precondition.
                  auto bad = maximize({{ri(1), ri(1)}}, {ri(-1)}, {ri(1), ri(1)});
                  t.expect(bad == std::unexpected(MathError::domain_error), "b < 0 -> domain_error");
              })
        // === STATS: exact moments and the covariance/linearity identities ===========
        .test("mean_and_variance_are_exact_fractions",
              [](TestContext& t) {
                  const std::vector<Rational> data{ri(1), ri(2), ri(3), ri(4), ri(5)};
                  t.expect(mean(data) == ri(3), "mean of 1..5 is 3");
                  t.expect(variance(data, true) == rat(5, 2), "sample variance is 5/2");
                  t.expect(variance(data, false) == ri(2), "population variance is 2");
              })
        .test("covariance_matrix_is_symmetric_with_hand_entries",
              [](TestContext& t) {
                  // x = (1,2,3), y = 2x = (2,4,6): a perfectly linear relation.
                  const std::vector<Rational> x{ri(1), ri(2), ri(3)};
                  const std::vector<Rational> y{ri(2), ri(4), ri(6)};
                  const std::vector<std::span<const Rational>> vars{std::span<const Rational>(x),
                                                              std::span<const Rational>(y)};
                  t.with(covariance_matrix(vars, true), "covariance_matrix gives a value", [&](const auto& sigma) {
                      t.expect(is_symmetric(sigma), "covariance matrix is symmetric");
                      // Sigma = [[var(x), cov], [cov, var(y)]] = [[1, 2], [2, 4]] by hand.
                      t.expect(sigma == mat({{1, 2}, {2, 4}}), "Sigma == [[1,2],[2,4]]");
                      t.expect(sigma.at(0, 0) == variance(x, true), "diagonal is var(x)");
                      t.expect(sigma.at(1, 1) == variance(y, true), "diagonal is var(y)");
                  });

                  // Perfect linearity <=> correlation == 1, i.e. cov^2 == var(x)*var(y)
                  // exactly (correlation itself needs an irrational sqrt, so we test the
                  // exact squared identity that a rational CAS can certify).
                  t.with(covariance(x, y, true), "covariance gives a value", [&](const auto& cov) {
                      t.with(cov.multiply(cov), "multiply gives a value", [&](const auto& cov_sq) {
                          t.with(variance(x, true) * variance(y, true), "the product gives a value", [&](const auto& var_prod) {
                              t.expect(cov_sq == var_prod, "cov^2 == var(x)*var(y): correlation is 1");
                          });
                      });
                  });
              })
        // === CROSS: three independent routes to the same determinant ================
        .test("determinant_agrees_across_eigen_lu_and_gauss",
              [](TestContext& t) {
                  auto a = mat({{1, 2}, {2, 1}});  // spectrum {3, -1}, det -3
                  t.with(a.determinant(), "determinant gives a value", [&](const auto& from_gauss) {
                      t.with(rational_eigenvalues_int64(a), "rational_eigenvalues_int64 gives a value", [&](const auto& value) {
                          auto from_eigen = eigenvalue_product(value);
                          t.with(lu_decompose(a), "lu_decompose gives a value", [&](const auto& lu) {
                              t.with(ri(lu.sign).multiply(diagonal_product(lu.u)), "multiply gives a value", [&](const auto& from_lu) {
                                  t.expect(from_gauss == ri(-3), "Gauss determinant is -3");
                                  t.expect(from_eigen == from_gauss, "eigenvalue product == Gauss determinant");
                                  t.expect(from_lu == from_gauss, "LU pivot product == Gauss determinant");
                              });
                          });
                      });
                  });
              })
        .run();
}
