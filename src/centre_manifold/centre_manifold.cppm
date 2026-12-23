// Centre manifold reduction and Poincare-Birkhoff normal forms of a polynomial field or map at the
// origin, to a given order, by the parametrization method: find x = h(z) and z' = R(z) (or
// z -> R(z)) with R as simple as the resonances allow.
// @author Olumuyiwa Oluwasanmi
//
// The linear part must be diagonalizable. z are coordinates along its eigenvectors, so a pair of
// imaginary eigenvalues gives two complex conjugate coordinates.
//
// Errors:
//   domain_error     bad input, the origin is not at rest, or there is nothing to reduce to
//   not_implemented  a size or order beyond the limits, a linear part that is not diagonalizable,
//                    exact arithmetic with an eigenvalue that is not of the form a + b i with
//                    rational a, b, or a resonance between a kept and a dropped direction
//   not_converged    the numeric eigenvalues or eigenvectors could not be found

export module nimblecas.centre_manifold;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.mvpoly;

export namespace nimblecas {

inline constexpr std::size_t max_reduction_dimension = 8;
inline constexpr std::size_t max_reduction_order = 7;

enum class ReductionKind : std::uint8_t { flow, map };

struct ReductionOptions {
    ReductionKind kind = ReductionKind::flow;
    std::size_t order = 3;  // of h and R, at least 2
    // Keep every direction: the Poincare-Birkhoff normal form. Otherwise keep the centre ones
    // (real part 0 for a flow, modulus 1 for a map): the normal form on the centre manifold.
    bool whole_space = false;
};

struct GaussianRational {
    BigRational re;
    BigRational im;
};

// The term coefficient * z^exponents of component `component`.
struct ExactSeriesTerm {
    std::size_t component;
    std::vector<unsigned> exponents;
    GaussianRational coefficient;
};

struct ExactReduction {
    std::vector<GaussianRational> eigenvalues;  // all, the kept ones first, +i omega before -i omega
    std::size_t kept;                           // the number of coordinates z
    std::size_t order;
    std::vector<ExactSeriesTerm> manifold;      // x = h(z); component is a state index
    std::vector<ExactSeriesTerm> reduced;       // R(z); component is a coordinate index
};

// equations[i] is the right-hand side for variables[i].
[[nodiscard]] auto exact_reduction(std::span<const MvPoly> equations,
                                   std::span<const std::string> variables,
                                   const ReductionOptions& options = {}) -> Result<ExactReduction>;

// The term coefficient * x^exponents of equation `component`.
struct TaylorTerm {
    std::size_t component;
    std::vector<unsigned> exponents;
    double coefficient;
};

struct NumericSeriesTerm {
    std::size_t component;
    std::vector<unsigned> exponents;
    std::complex<double> coefficient;
};

struct NumericReduction {
    std::vector<std::complex<double>> eigenvalues;
    std::size_t kept;
    std::size_t order;
    std::vector<NumericSeriesTerm> manifold;
    std::vector<NumericSeriesTerm> reduced;
};

// The same in double precision. A real or imaginary part, or a resonance denominator, within 1e-6
// (relative to the size of the linear part, the variables scaled to balance it) of zero counts as zero. Terms of degree 0 are not
// allowed.
[[nodiscard]] auto numeric_reduction(std::span<const TaylorTerm> field, std::size_t dimension,
                                     const ReductionOptions& options = {})
    -> Result<NumericReduction>;

// For a reduction with two coordinates and eigenvalues +-i omega: c1, c2, ... of
// z' = i omega z + c1 z |z|^2 + c2 z |z|^4 + ..., up to the order computed. The sign of the first
// nonzero real part is the sign of that Lyapunov coefficient; its size depends on the scaling of z.
[[nodiscard]] auto hopf_coefficients(const ExactReduction& reduction)
    -> Result<std::vector<GaussianRational>>;
[[nodiscard]] auto hopf_coefficients(const NumericReduction& reduction)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas
