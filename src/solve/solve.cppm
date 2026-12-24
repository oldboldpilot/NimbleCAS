// NimbleCAS analytical equation solving: exact closed-form polynomial roots (ROADMAP 7.21).
// @author Olumuyiwa Oluwasanmi
//
// Where nimblecas.roots returns only the RATIONAL roots of a polynomial, this module
// returns the full set of roots in exact closed form, as symbolic Expr values. It first
// peels the rational roots off (via rational_roots, deflating (x - r) with the required
// multiplicity), then dispatches on the degree of the remaining factor to the classical
// radical solutions:
//
//   - degree 1 (linear)    -b/a.
//   - degree 2 (quadratic) (-b +/- sqrt(b^2 - 4ac)) / (2a).
//   - degree 3 (cubic)     Cardano: depress x = t - b/(3a) to t^3 + p t + q, then combine
//                          cube-root radicals with the primitive cube roots of unity.
//   - degree 4 (quartic)   Ferrari: depress to t^4 + p t^2 + q t + r, solve the resolvent
//                          cubic with the routine above, and split into two quadratics.
//
// Radicals are built as Expr::power(base, Expr::rational(1, n)); no numeric approximation
// is ever produced. A negative quantity under a square root is kept as the exact imaginary
// radical power(negative, 1/2) (so the two roots of x^2 + 1 are power(-1, 1/2) and its
// negation), and the cubic "casus irreducibilis" keeps its nested imaginary radicals
// symbolically rather than switching to trigonometric form — the result stays exact and
// algebraic. This is documented in docs/reference/solve.md.
//
// Degree >= 5 remainder: rather than refuse, the roots of the leftover factor are computed as
// the eigenvalues of its companion matrix, in double precision, via nimblecas.numeigen's
// companion_eigenvalues. These are NUMERICAL approximations, NOT exact algebraic values, and
// every result is tagged accordingly (see Root::exact below) so an approximation is never
// presented as exact. deg <= 4 factors, and any rational or <= quartic factor peeled off a
// higher-degree polynomial, stay EXACT.
//
// Note on the boundary: after peeling rational roots, the remaining polynomial is FACTORED
// into irreducibles over Q (nimblecas.factor: Yun square-free + Kronecker). Each irreducible
// factor of degree <= 4 is then solved EXACTLY by radicals, so a reducible high-degree
// polynomial that happens to split into small pieces (e.g. (x^2-2)(x^3-2), which has no
// rational roots yet exact radicals) is returned EXACTLY, not numerically. Only a genuinely
// IRREDUCIBLE factor of degree >= 5 (no radical solution by Abel-Ruffini) is sent to the
// numeric companion-eigenvalue path. If factorisation exhausts its search budget
// (not_implemented), the code falls back to a degree-directed dispatch on the whole remainder
// so a result is still produced (radicals if <= quartic, else numeric).
//
// HONESTY (Rule 32): every operation returns Result<T>; nothing throws, and no
// plausible-but-wrong value is ever presented as exact — numeric eigenvalue roots carry
// exact = false and are documented as companion-matrix eigenvalues computed iteratively to a
// tolerance. Exact int64 rational arithmetic is overflow-checked and surfaces
// MathError::overflow on a boundary; the zero polynomial (every value is a root) is
// MathError::domain_error.

export module nimblecas.solve;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

inline constexpr std::size_t kMaxSolveIterations = 20'000;

// One root of a polynomial.
//   value        the root as a symbolic Expr (a rational, a radical, or a numeric leaf).
//   exact        true  -> value is an EXACT algebraic root (rational or a radical closed form);
//                false -> value is a NUMERICAL companion-matrix eigenvalue (deg >= 5 remainder),
//                         an approximation to the stated tolerance, never an exact value.
//   multiplicity the algebraic multiplicity when known (rational roots carry it); nullopt for
//                the flattened radical / numeric roots, which are listed one entry per root.
struct Root {
    Expr value;
    bool exact;
    std::optional<std::uint64_t> multiplicity;
};

// All roots of p. Rational roots (peeled by rational_roots) and the roots of a remaining
// factor of degree <= 4 (linear / quadratic / cubic / quartic) are returned EXACT, as
// symbolic radicals. A remaining factor of degree >= 5 that is not solvable in radicals has
// its roots returned NUMERICALLY as companion-matrix eigenvalues (via nimblecas.numeigen),
// each tagged exact = false. `tol` classifies an eigenvalue as real (|imag| < tol) vs a
// complex conjugate and bounds the iteration; `max_iter` caps it, and is itself capped at
// kMaxSolveIterations. A tol that is not a positive finite number, or the zero polynomial, is
// MathError::domain_error; a nonzero constant has no roots (empty vector).
[[nodiscard]] auto solve_poly(const RationalPoly& p, double tol = 1e-12,
                              std::size_t max_iter = 1000) -> Result<std::vector<Root>>;

}  // namespace nimblecas
