// Values of many-valued functions along paths: continuation, the cuts of the principal values, the
// roots w(z) of a polynomial P(z, w) and how loops permute them.
// @author Olumuyiwa Oluwasanmi
//
// Everything here follows the function in steps that are halved until the values move little. That is
// numerical evidence, not proof: two branch points closer than about 1e-9 of the size of a path may
// be taken for one.

export module nimblecas.analytic_continuation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.contour_integrals;

export namespace nimblecas {

// f may hold ln, sqrt, powers with constant exponents, the inverse circular and hyperbolic
// functions and every one-valued function of eval_complex. Each many-valued part starts with its
// principal value and goes on continuously.
//
// Errors of the functions of this kind: domain_error for a value that is not finite, a branch point on the
// path, or a name other than z without a value; not_implemented for abs, conj, re, im, arg and for z in
// an exponent over a base other than e; not_converged after 200000 steps.
struct Continuation {
    std::complex<double> start;  // the principal value there
    std::complex<double> end;
    // For each logarithm and root in f, in the order in which they are evaluated: how many times 2 pi i the
    // logarithm has moved from its principal value.
    std::vector<int> sheets;
};
[[nodiscard]] auto continue_along(const Expr& f, std::string_view z, const Contour& path) -> Result<Continuation>;

// A point of the path where the principal value of f jumps, and the jump: the value behind less the value
// before. Jumps below 1e-9 of the value, as of sqrt(z)^2, are left out, and two crossings nearer to each other
// than 1/32768 of a piece of the path can be missed. A path that runs along a cut is
// not_converged or gives meaningless points.
struct CutCrossing {
    std::complex<double> point;
    std::complex<double> jump;
};
[[nodiscard]] auto cut_crossings(const Expr& f, std::string_view z, const Contour& path) -> Result<std::vector<CutCrossing>>;

// --- Algebraic functions --------------------------------------------------------------------
// p is a polynomial in z and w with rational coefficients, of degree 1 to 8 in w and at most 12 in z.
// domain_error otherwise.

// The n values w at the start of the path, and where each of them goes. domain_error when two values meet
// or one is infinite on the path.
struct RootPaths {
    std::vector<std::complex<double>> start;
    std::vector<std::complex<double>> end;
};
[[nodiscard]] auto continue_roots(const Expr& p, std::string_view z, std::string_view w, const Contour& path) -> Result<RootPaths>;

// For a closed path: the root number k at the start arrives at number permutation[k].
[[nodiscard]] auto root_permutation(const Expr& p, std::string_view z, std::string_view w, const Contour& loop)
    -> Result<std::vector<std::size_t>>;

struct BranchLoop {
    std::complex<double> point;
    std::vector<std::size_t> permutation;  // of a loop from the base point round this point only
};
struct AlgebraicMonodromy {
    std::complex<double> base;
    std::vector<std::complex<double>> values;  // the roots there, which the permutations number
    std::vector<BranchLoop> branch_points;     // the finite ones, by the angle seen from the base point
    std::vector<std::size_t> at_infinity;      // of a large circle, counter-clockwise
    // Whether the loops take every root to every other: p is then a power of a polynomial that is
    // irreducible over C.
    bool connected;
    std::optional<int> genus;  // of the Riemann surface, by the formula of Riemann and Hurwitz, when connected
};
// domain_error also for a p with a square factor in w. not_converged when the points are not
// told apart.
[[nodiscard]] auto algebraic_monodromy(const Expr& p, std::string_view z, std::string_view w) -> Result<AlgebraicMonodromy>;

}  // namespace nimblecas
