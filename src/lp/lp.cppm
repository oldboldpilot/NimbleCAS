// NimbleCAS exact-rational linear programming: the Simplex method (ROADMAP 7.22).
// @author Olumuyiwa Oluwasanmi
//
// Solves a standard-form linear program in *exact* rationals:
//
//     maximize  c . x   subject to  A x <= b,  x >= 0,   with b >= 0 given.
//
// Because every b_i >= 0, the slack basis (x = 0, slacks = b) is already feasible, so
// a single-phase Simplex suffices — there is no Phase I. The whole point of a rational
// Simplex is that pivoting is closed under exact arithmetic: unlike a floating-point
// tableau it accumulates no round-off, so an optimum reported as p/q is exactly p/q and
// the termination proof (Bland's rule) is not defeated by comparison noise.
//
// Entering variable: the smallest-index column with a strictly positive reduced cost
// (Bland's rule) — this anti-cycling choice guarantees termination. Leaving variable:
// the minimum-ratio row, ties broken again by smallest basic-variable index. A column
// with no positive entry certifies unboundedness. The tableau is held in big rationals, so
// that overflow means only that the answer does not fit 64 bits.

export module nimblecas.lp;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

// The budget: past this many pivots, or this many bits in a tableau entry that is pivoted
// on, the answer is not_implemented.
inline constexpr std::size_t kMaxLpPivots = 2000;
inline constexpr std::size_t kMaxLpBits = 20'000;

// Outcome classification for maximize(). A standard-form maximisation over a feasible,
// non-empty region is either bounded (optimal) or unbounded above.
enum class LpStatus : std::uint8_t { optimal, unbounded };

// The result of a solved LP. `solution` carries one value per *original* variable
// (slacks are internal and dropped) and is empty when the problem is unbounded, in
// which case `value` is left at its default 0/1 and is not meaningful.
struct LpSolution {
    LpStatus status;
    Rational value;
    std::vector<Rational> solution;
};

// Maximise c . x over { x : A x <= b, x >= 0 } with A an m x n matrix (m constraints,
// n variables), b of length m with every b_i >= 0, and c of length n.
//
// Domain errors (MathError::domain_error): a ragged A (some row's width != n), a b or c
// whose length disagrees with the derived dimensions, or any b_i < 0. overflow when the
// optimum or a component of it does not fit a Rational; not_implemented past the budget.
[[nodiscard]] auto maximize(const std::vector<std::vector<Rational>>& A,
                            const std::vector<Rational>& b,
                            const std::vector<Rational>& c) -> Result<LpSolution>;

}  // namespace nimblecas
