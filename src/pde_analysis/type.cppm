// The type of a partial differential equation of second order.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.pde_analysis.type;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.pde_analysis;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

enum class PdeType : std::uint8_t {
    elliptic,         // all signs equal, none zero
    hyperbolic,       // one sign differs from all others, none zero
    ultrahyperbolic,  // at least two of each sign, none zero
    parabolic,        // exactly one zero, the others of one sign
    degenerate,       // anything else
};
// Counts the signs of the symmetric matrix A of the principal part sum A_ij u_ij. With y = transform^T x the
// principal part becomes a sum of squares: transform^T A transform is diagonal.
struct SecondOrderType {
    PdeType type = PdeType::degenerate;
    std::size_t positive = 0;
    std::size_t negative = 0;
    std::size_t zero = 0;
    BigMatrix transform;
};
// The type at a point, exactly. `at` gives rational values to the symbols that occur in A: variables, and for
// a quasilinear equation the unknown and first derivatives. domain_error when one is missing, not_implemented
// when a value is not rational.
[[nodiscard]] auto classify_pde(const Pde& pde, std::span<const std::pair<std::string, Rational>> at = {}) -> Result<SecondOrderType>;

}  // namespace nimblecas
