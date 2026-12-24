// NimbleCAS: the interpolation of Nevanlinna and Pick by the algorithm of Schur, exactly: all functions of the unit disc into itself with given values
// and derivatives at given points, their Schur parameters, and the functions with given parameters.
// @author Olumuyiwa Oluwasanmi
//
// The Schur class holds the analytic functions with |f| <= 1 in |z| < 1. With b(z) = (z - a) / (1 - conj(a) z) and c = f(a), |c| < 1, the function
// f_1 = (f - c) / ((1 - conj(c) f) b) is in it exactly when f is (Schwarz and Pick). So one condition after the other is taken away, and the numbers c are the
// parameters. |c| > 1 means that there is no solution; |c| = 1 that f_k is the constant c, and f a finite Blaschke product, if the
// conditions that are left agree (Garnett, Bounded Analytic Functions, chapter I). With rational data all of this is rational, so
// that nothing is decided by rounding. nimblecas.blaschke_maps answers solvability in double precision.

export module nimblecas.schur_interpolation;

import std;
import nimblecas.core;
import nimblecas.exact_complex;

export namespace nimblecas {

// The Taylor coefficients of f at a point of the open disc: f(point), f'(point), f''(point) / 2, ..; one at least.
struct DiscCondition {
    ExactComplex point;
    std::vector<ExactComplex> taylor;
};

// All solutions are f = (a g + b) / (c g + d) with g from the Schur class, each one once. Where `unique` holds there is one alone, with the constant g of
// modulus 1 that is the last parameter: a Blaschke product, whose degree is the number of the others.
struct SchurSolutions {
    bool solvable = false;
    bool unique = false;
    std::vector<ExactComplex> parameters;  // in the order of the conditions, up to the first one of modulus 1 or more
    ExactComplexPoly a;                    // a, b, c, d: 0 where there is no solution
    ExactComplexPoly b;
    ExactComplexPoly c;
    ExactComplexPoly d;
};
// domain_error for a point outside the open disc, equal points and a condition without a coefficient; not_implemented for more than 500 coefficients in all.
[[nodiscard]] auto schur_interpolation(std::span<const DiscCondition> conditions) -> Result<SchurSolutions>;
// The solution for g, in lowest terms; for a unique one g does not matter. g = 0 gives the one of least degree that the algorithm has. domain_error where
// there is no solution. That g is in the Schur class is not checked, but for a constant.
[[nodiscard]] auto schur_solution(const SchurSolutions& s, const ExactComplexQuotient& g = {}) -> Result<ExactComplexQuotient>;

// The first `count` parameters of f at 0; fewer for a finite Blaschke product, which ends with one of modulus 1. domain_error where one of them shows that f is not
// in the Schur class, or f has a pole at 0. not_implemented for more than 500.
[[nodiscard]] auto schur_parameters(const ExactComplexQuotient& f, std::size_t count) -> Result<std::vector<ExactComplex>>;
// The function with these parameters and 0 for all others. domain_error for a modulus above 1, and for one of 1 before the last.
[[nodiscard]] auto from_schur_parameters(std::span<const ExactComplex> parameters) -> Result<ExactComplexQuotient>;

// Whether f is a finite Blaschke product: |f| = 1 on the circle and no pole in the closed disc.
[[nodiscard]] auto is_blaschke_product(const ExactComplexQuotient& f) -> Result<bool>;
// (f - w) / (1 - conj(w) f) for |w| < 1, the shift of Frostman: a Blaschke product of the same degree for one f. domain_error for another w, division_by_zero for the
// denominator 0.
[[nodiscard]] auto frostman_shift(const ExactComplexQuotient& f, const ExactComplex& w) -> Result<ExactComplexQuotient>;

}  // namespace nimblecas
