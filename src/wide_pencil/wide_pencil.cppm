// Eigenvalues of D + p M as functions of a complex parameter p, for the functions of DLMF 28 to 30 whose coefficients satisfy a
// recurrence of three terms: Mathieu functions (p = q), spheroidal functions (p = gamma^2) and Lame functions. D is diagonal and
// M symmetric and tridiagonal, both real.
//
// For real p the eigenvalues never meet, and the one with the number n is the n-th from below. For complex p they are the
// branches of one function: two of them are equal at isolated points, which are branch points. The branch n is that of D's
// n-th entry, continued along the straight line from 0 to p. So its cuts run from the branch points outwards. On a cut the
// value is that of the points with a smaller |arg p|; within about 1e-11 |p| of a cut the side is not certain.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wide_pencil;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;

export namespace nimblecas {

// The first rows of D and M, or, when they extend both ways, rows around the middle. Coupling i stands between the rows i and
// i + 1. The three have the same length, and the entries of D are distinct.
struct WidePencil {
    std::vector<WideReal> fixed;
    std::vector<WideReal> slope;
    std::vector<WideReal> coupling;
    std::size_t index = 0;    // the row of the branch
    bool both_ways = false;
};

// The eigenvalue and the vector v with sum v_i^2 = 1 (without conjugates), continued from the unit vector of the row `index` at
// p = 0. `make` gives a part of the infinite matrices with about the given number of rows, which is doubled from `rows` on until
// the vector has decayed to 2^-420 at the ends.
//
// domain_error for an undefined p, and for a pencil of different lengths or without the row `index`. not_implemented when p is
// within about 1e-7 |p| of a branch point, where the vector has no such norm, when more than kMostRows rows are needed, or when the
// line needs more than 20000 steps.
[[nodiscard]] auto pencil_eigenpair(const std::function<WidePencil(std::size_t)>& make, const WideComplex& p, std::size_t rows) -> Result<WideComplexEigenpair>;

}  // namespace nimblecas
