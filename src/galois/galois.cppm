// NimbleCAS Galois groups over Q of irreducible polynomials of degree at most 5.
// @author Olumuyiwa Oluwasanmi
//
// Everything is proved, with no numerical step and no unproved assumption. A polynomial is first
// made monic with integer coefficients (same splitting field). The group is then settled by:
// the discriminant being a square or not; the resolvent cubic (degree 4); Dummit's sextic
// resolvent having a rational root (degree 5); and, to tell C5 from D5, either a prime whose
// factorization type C5 does not contain, or an explicit polynomial b with f(b(x)) = 0 mod f.
// The resolvents are computed exactly in the universal splitting algebra. Degrees above 5 are
// not_implemented.
//
// Coefficient lists hold the constant term first.

export module nimblecas.galois;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigratpoly;
import nimblecas.permutation_group;

export namespace nimblecas::galois {

inline constexpr std::size_t kMaxDegree = 5;
// Decimal digits of a coefficient of the monic integer polynomial above which it is refused.
inline constexpr std::size_t kMaxCoefficientDigits = 200;

struct GaloisGroup {
    std::string name;  // "1", "C2", "C3", "S3", "C4", "V4", "D4", "A4", "S4", "C5", "D5",
                       // "F20", "A5" or "S5"; D_n has order 2n
    // The group as permutations of the roots, up to the numbering of the roots.
    permgroup::Group group;
    BigInt order;
    bool solvable{};  // equivalently, f is solvable by radicals
    BigInt discriminant;  // of the monic integer polynomial that was used
    std::vector<BigInt> polynomial;  // that polynomial
    std::vector<std::string> proof;  // the verified facts that determine the group
};

// Whether f is irreducible over Q. domain_error for 0 and constants; not_implemented above the
// limits.
[[nodiscard]] auto is_irreducible(const BigRationalPoly& f) -> Result<bool>;
// The monic integer polynomial c^(n-1) f(x / c) / lc used by the computation.
[[nodiscard]] auto integral_form(const BigRationalPoly& f) -> Result<std::vector<BigInt>>;
// The discriminant of a monic integer polynomial of degree 1 to 5 (domain_error otherwise).
[[nodiscard]] auto discriminant(const std::vector<BigInt>& monic) -> Result<BigInt>;
// The monic polynomial with one root for each distinct image of theta, taken as a formal
// polynomial, under the permutations of the roots of `monic`. theta is a sum of monomials, each given by the exponents of the roots.
// domain_error when monic is not monic of degree 1 to 5, or a monomial has the wrong number of
// exponents or one above 4.
[[nodiscard]] auto resolvent(const std::vector<BigInt>& monic,
                             const std::vector<std::vector<std::uint32_t>>& theta)
    -> Result<std::vector<BigInt>>;
// The distinct rational, hence integer, roots of a monic integer polynomial, ascending.
// not_implemented above degree 120.
[[nodiscard]] auto integer_roots(const std::vector<BigInt>& monic) -> Result<std::vector<BigInt>>;

// domain_error when f is constant or reducible; not_implemented above degree 5 or the
// coefficient limit; not_converged when a search for a prime fails.
[[nodiscard]] auto galois_group(const BigRationalPoly& f) -> Result<GaloisGroup>;
[[nodiscard]] auto is_solvable_by_radicals(const BigRationalPoly& f) -> Result<bool>;

}  // namespace nimblecas::galois
