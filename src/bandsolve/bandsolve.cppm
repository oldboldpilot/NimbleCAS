// NimbleCAS exact banded & tridiagonal solvers (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi
//
// Exact linear-system solvers for tridiagonal and general banded operators over the field
// Q. Every pivot, multiplier, elimination step, and back-substitution is a Rational
// operation, so the returned x satisfies A*x = b IDENTICALLY (not "up to rounding") — there
// is no floating point and no tolerance anywhere in this module. Failure is reported only on
// the railway (Result<T> / MathError); nothing throws.
//
// Three entry points:
//   * solve_tridiagonal   — the Thomas algorithm (forward elimination + back-substitution)
//                           for a single right-hand side.
//   * solve_banded        — band-restricted LU (Doolittle, no pivoting) that only touches
//                           entries inside the (lower, upper) band.
//   * solve_tridiagonal_batch — the SAME tridiagonal operator against many right-hand-side
//                           columns at once, parallelised over columns.
//
// PIVOTING: these solvers are partial-pivoting-free. Thomas and band-LU both assume a
// nonzero pivot at each step (the classic diagonal-dominance precondition). A zero pivot —
// either an original zero diagonal or one produced by exact elimination — is reported as
// MathError::domain_error ("singular, or needs a permutation we do not perform") rather than
// worked around, so a returned solution is always genuine.
//
// PARALLELISM & HONESTY: the Thomas recurrence is inherently O(n) SEQUENTIAL — each
// eliminated pivot feeds the next, so a single right-hand side cannot be sped up by threads
// here. The parallel win is the multi-RHS batch: distinct columns share one forward
// factorisation of the operator and are then solved completely independently, which is
// embarrassingly parallel. solve_tridiagonal_batch fans the columns out with
// nimblecas::parallel::transform_index; because every column is a pure function of the shared
// (immutable) factorisation and its own data, the result is bit-identical regardless of
// thread count or partitioning. This many-RHS shape is also exactly what a GPU backend would
// offload (one thread/warp per column); that offload is noted here but deliberately NOT
// implemented — there is no CUDA in this module.
//
// An exact parallel single-RHS cyclic-reduction solver is intentionally NOT provided. It is
// expressible over Q, but the reduction combines rows into new rational coefficients whose
// numerators/denominators grow with each level, and reproducing a bit-identical exact result
// across arbitrary thread partitions would require care we have not validated. Since the
// batch path already delivers the parallel speedup for the common many-RHS workload, the
// single-RHS path stays the plain sequential Thomas recurrence.

export module nimblecas.bandsolve;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.parallel;

export namespace nimblecas {

// The elimination runs in 64-bit Rationals and, where an intermediate value does not fit,
// again over the big rationals: overflow means that an entry of the solution does not fit.
// Past this many bits in a pivot or right-hand side of the second run, not_implemented.
inline constexpr std::size_t kMaxBandBits = 20'000;

// Solve a tridiagonal system A*x = rhs by the Thomas algorithm, exactly over Q.
//
// For an n x n tridiagonal A: `diag` holds the n diagonal entries b_1..b_n, `sub` holds the
// n-1 subdiagonal entries a_2..a_n (a_i = A(i, i-1)), `super` holds the n-1 superdiagonal
// entries c_1..c_{n-1} (c_i = A(i, i+1)), and `rhs` holds the n right-hand-side entries.
// n is taken from diag.size(); if it is 0, or sub/super do not have exactly n-1 entries, or
// rhs does not have n entries, the call fails with domain_error.
//
// Forward elimination then back-substitution are carried out in exact Rational arithmetic.
// The algorithm assumes diagonal dominance (no pivoting): if the original leading diagonal
// entry or any pivot produced by elimination is zero the system is singular or needs
// pivoting we do not do, and the call fails with domain_error. Any Rational-op overflow is
// propagated as MathError::overflow.
[[nodiscard]] auto solve_tridiagonal(std::span<const Rational> sub, std::span<const Rational> diag,
                                     std::span<const Rational> super, std::span<const Rational> rhs)
    -> Result<std::vector<Rational>>;

// Solve a banded system A*x = b with band-restricted LU (Doolittle elimination without
// pivoting), exactly over Q.
//
// `a` must be square (n x n) and `b` an n x 1 column, else domain_error. `lower_bw` and
// `upper_bw` are the sub- and super-diagonal bandwidths: entries of `a` outside the band
// (|i - j| beyond the respective bandwidth) are assumed zero and never touched, so the
// elimination stays inside the band and no fill-in escapes it. Like Thomas this is
// pivoting-free and assumes nonzero pivots; a zero pivot (original or produced by
// elimination) yields domain_error. Returns the n x 1 solution column. Rational-op overflow
// propagates as overflow.
[[nodiscard]] auto solve_banded(const Matrix& a, std::size_t lower_bw, std::size_t upper_bw,
                                const Matrix& b) -> Result<Matrix>;

// Solve the SAME tridiagonal operator against many right-hand-side columns at once.
//
// The operator is given by (sub, diag, super) exactly as in solve_tridiagonal; `rhs_columns`
// is an n x k matrix whose k columns are the independent right-hand sides. Returns the n x k
// solution matrix whose column j solves A*x = rhs_columns(:, j). Size validation matches
// solve_tridiagonal, with the added requirement that rhs_columns has exactly n rows (else
// domain_error).
//
// The forward factorisation of A is computed ONCE and shared; the k columns are then solved
// independently and in parallel over columns via nimblecas::parallel::transform_index. Each
// column is a pure function of the shared factorisation and its own data, so the result is
// identical regardless of thread count. A singular operator (zero pivot) fails with
// domain_error; per-column Rational-op overflow propagates as overflow.
[[nodiscard]] auto solve_tridiagonal_batch(std::span<const Rational> sub,
                                           std::span<const Rational> diag,
                                           std::span<const Rational> super,
                                           const Matrix& rhs_columns) -> Result<Matrix>;

}  // namespace nimblecas
