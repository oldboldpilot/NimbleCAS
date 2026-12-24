// Exact models, exact root counts and symbolic stability tables of linear systems. The numbers are rationals of any size.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.linear_systems.exact;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.linear_systems;
import nimblecas.symbolic;

export namespace nimblecas::lti {

// --- Exact models -----------------------------------------------------------------

struct ExactStateSpace {
    BigMatrix a, b, c, d;
    BigRational dt = {};
};
struct ExactTransfer {
    BigRationalPoly num, den;
    BigRational dt = {};
};

[[nodiscard]] auto to_double(const ExactStateSpace& system) -> Result<StateSpace>;
[[nodiscard]] auto to_double(const ExactTransfer& g) -> Result<TransferFunction>;
// Cancels the common factor and makes den monic.
[[nodiscard]] auto reduce(const ExactTransfer& g) -> Result<ExactTransfer>;
[[nodiscard]] auto series(const ExactTransfer& first, const ExactTransfer& second)
    -> Result<ExactTransfer>;
[[nodiscard]] auto parallel(const ExactTransfer& left, const ExactTransfer& right)
    -> Result<ExactTransfer>;
[[nodiscard]] auto feedback(const ExactTransfer& forward, const ExactTransfer& back, int sign = -1)
    -> Result<ExactTransfer>;
[[nodiscard]] auto to_state_space(const ExactTransfer& g) -> Result<ExactStateSpace>;
// Output `output` from input `input`, not reduced: den is det(sI - A).
[[nodiscard]] auto to_transfer(const ExactStateSpace& system, std::size_t output = 0,
                               std::size_t input = 0) -> Result<ExactTransfer>;
[[nodiscard]] auto controllability_rank(const ExactStateSpace& system) -> Result<std::size_t>;
[[nodiscard]] auto observability_rank(const ExactStateSpace& system) -> Result<std::size_t>;
[[nodiscard]] auto minimal_realization(const ExactStateSpace& system) -> Result<ExactStateSpace>;

// Roots counted with multiplicity on each side. Exact: a Sturm sequence, so no special cases.
struct RootDistribution {
    std::size_t stable = 0;  // open left half-plane, or open unit disc
    std::size_t marginal = 0;
    std::size_t unstable = 0;
};
// The Routh-Hurwitz question. domain_error for the zero polynomial.
[[nodiscard]] auto root_distribution(const BigRationalPoly& p) -> Result<RootDistribution>;
// The Schur-Cohn-Jury question, through z = (1 + w) / (1 - w).
[[nodiscard]] auto unit_circle_distribution(const BigRationalPoly& p) -> Result<RootDistribution>;

// --- Symbolic stability tables ------------------------------------------------------

struct RouthTable {
    std::vector<std::vector<Expr>> rows;
    std::vector<Expr> first_column;  // all of one sign exactly when the polynomial is stable
};
// Coefficients in ascending powers; they may contain parameters. A pivot that simplifies to zero
// is undefined_value: use root_distribution for numbers. A pivot that is zero but does not
// simplify to it gives a table that cannot be evaluated there.
[[nodiscard]] auto routh_table(std::span<const Expr> coefficients) -> Result<RouthTable>;
// The table of (1 - w)^n p((1 + w) / (1 - w)): stable in the unit disc.
[[nodiscard]] auto jury_table(std::span<const Expr> coefficients) -> Result<RouthTable>;

}  // namespace nimblecas::lti
