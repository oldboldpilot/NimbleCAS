// NimbleCAS exact sparse multivariate polynomials over Q[x_1, ..., x_n] and
// their exact greatest common divisor.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: Every operation is exact over Q[x_1, ..., x_n] backed by BigRational.
// Nothing truncates or rounds. Division returns MathError::division_by_zero on
// zero divisor and MathError::domain_error when the divisor does not divide evenly. The
// arithmetic operators and pow return polynomials, whose size grows with the inputs; the
// functions that return a Result have the limits declared with them.

export module nimblecas.mvpoly;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {

// a + b, or the largest std::size_t when that does not fit. A degree that large is refused by
// every function with a limit; wrapping round would give a small and wrong one.
[[nodiscard]] constexpr auto add_saturating(std::size_t a, std::size_t b) noexcept
    -> std::size_t {
    return b > std::numeric_limits<std::size_t>::max() - a
               ? std::numeric_limits<std::size_t>::max()
               : a + b;
}

}  // namespace nimblecas

export namespace nimblecas {

// The largest exponent MvPoly::evaluate accepts.
inline constexpr std::size_t kMaxMvExponent = 100'000;

// The budget of checked_multiply and checked_pow: the pairs of terms multiplied, over the whole
// power, and the bits of a coefficient of a factor's numerator and denominator.
inline constexpr std::size_t kMaxMvProductWork = 100'000;
inline constexpr std::size_t kMaxMvCoefficientBits = 20'000;

// Canonical sparse monomial: sorted (var, exp) pairs with exp > 0.
struct Monomial {
    std::vector<std::pair<std::string, std::size_t>> powers;

    [[nodiscard]] auto is_one() const noexcept -> bool { return powers.empty(); }

    [[nodiscard]] auto total_degree() const noexcept -> std::size_t;

    [[nodiscard]] auto degree_in(std::string_view var) const noexcept -> std::size_t;

    [[nodiscard]] auto multiply(const Monomial& other) const -> Monomial;

    [[nodiscard]] auto divisible_by(const Monomial& other) const noexcept -> bool;

    [[nodiscard]] auto divide_exact(const Monomial& other) const -> std::optional<Monomial>;

    [[nodiscard]] auto without_var(std::string_view var) const -> Monomial;

    auto operator==(const Monomial& other) const -> bool = default;

    // Graded reverse lexicographic order (grevlex) of monomials in canonical form: larger total
    // degree first, ties broken by the smaller exponent in the last variable that differs.
    // greater: a comes before b in a polynomial.
    [[nodiscard]] static auto grevlex(const Monomial& a, const Monomial& b) -> std::strong_ordering;
    [[nodiscard]] static auto grevlex_greater(const Monomial& a, const Monomial& b) -> bool;
};

struct MvTerm {
    Monomial mon;
    BigRational coeff;
};

class MvPoly {
public:
    MvPoly() = default;

    [[nodiscard]] static auto zero() -> MvPoly { return MvPoly{}; }

    [[nodiscard]] static auto one() -> MvPoly {
        return constant(BigRational::from_int(1));
    }

    [[nodiscard]] static auto constant(BigRational c) -> MvPoly;

    [[nodiscard]] static auto variable(std::string name, std::size_t exp = 1) -> MvPoly;

    [[nodiscard]] static auto from_terms(std::vector<MvTerm> terms) -> MvPoly;

    [[nodiscard]] auto is_zero() const noexcept -> bool { return terms_.empty(); }

    [[nodiscard]] auto is_constant() const noexcept -> bool {
        return terms_.empty() || (terms_.size() == 1 && terms_[0].mon.is_one());
    }

    [[nodiscard]] auto constant_value() const -> BigRational;

    [[nodiscard]] auto terms() const noexcept -> const std::vector<MvTerm>& { return terms_; }

    [[nodiscard]] auto variables() const -> std::vector<std::string>;

    [[nodiscard]] auto total_degree() const noexcept -> std::size_t;

    [[nodiscard]] auto degree_in(std::string_view var) const noexcept -> std::size_t;

    [[nodiscard]] auto leading_coeff() const -> BigRational {
        return terms_.empty() ? BigRational{} : terms_.front().coeff;
    }

    [[nodiscard]] auto leading_monomial() const -> Monomial {
        return terms_.empty() ? Monomial{} : terms_.front().mon;
    }

    [[nodiscard]] auto operator-() const -> MvPoly;

    [[nodiscard]] auto operator+(const MvPoly& rhs) const -> MvPoly;

    [[nodiscard]] auto operator-(const MvPoly& rhs) const -> MvPoly;

    // + and - cost the sizes of their operands. * and pow have no budget and no way to report
    // a refusal: where the sizes or the exponent come from outside, use checked_multiply and
    // checked_pow.
    [[nodiscard]] auto operator*(const MvPoly& rhs) const -> MvPoly;

    [[nodiscard]] auto scalar_mul(const BigRational& s) const -> MvPoly;

    [[nodiscard]] auto pow(std::size_t n) const -> MvPoly;

    [[nodiscard]] auto monic() const -> MvPoly;

    [[nodiscard]] auto evaluate(const std::unordered_map<std::string, BigRational>& env) const
        -> Result<BigRational>;

    [[nodiscard]] auto partial_derivative(std::string_view var) const -> MvPoly;

    auto operator==(const MvPoly& other) const -> bool;

private:
    // The polynomial with these terms, which are in canonical form already.
    [[nodiscard]] static auto in_order(std::vector<MvTerm> terms) -> MvPoly;

    std::vector<MvTerm> terms_;
};

// The limits of the functions that return a Result; past them they are not_implemented.
// The total degree of each input for which mvgcd uses remainder sequences when the heuristic and the modular gcd fail.
inline constexpr std::size_t kMaxMvGcdDegree = 128;
inline constexpr std::size_t kMaxMvDivisionWork = 4'000'000;  // terms touched by a division
inline constexpr std::size_t kMaxMvGcdWork = 4'000'000;    // term products of one mvgcd

// a * b, or not_implemented past kMaxMvProductWork or kMaxMvCoefficientBits.
[[nodiscard]] auto checked_multiply(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

// base^n by repeated squaring, under the same budget for the whole power.
[[nodiscard]] auto checked_pow(const MvPoly& base, std::size_t n) -> Result<MvPoly>;

// Exact division in Q[x_1, ..., x_n]: returns q such that a == b * q, or division_by_zero if
// b == 0, domain_error if b does not divide a evenly, or not_implemented when the division
// would exceed kMaxMvDivisionWork or an exponent is 2^31 or more.
[[nodiscard]] auto exact_divide(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

// Whether exact_divide(a, b) succeeds: false also when it is beyond the work limit.
[[nodiscard]] auto divides(const MvPoly& a, const MvPoly& b) -> bool;

// Exact monic GCD of two multivariate polynomials in Q[x_1, ..., x_n], verified by exact
// division of both inputs. A zero input gives the other one made monic. not_implemented
// when the heuristic gcd and Zippel's modular one fail and the inputs are beyond kMaxMvGcdDegree or the remainders beyond kMaxMvGcdWork.
[[nodiscard]] auto mvgcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

}  // namespace nimblecas

namespace nimblecas {

// Zippel's gcd by interpolation modulo primes, for polynomials that are not constant; not_converged when chance is against it.
[[nodiscard]] auto sparse_modular_gcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

// The terms in order of the product of two polynomials that are not 0, and of a / b as exact_divide has it. Nothing for exponents
// from 2^31 on and for more variables than 63 words hold.
[[nodiscard]] auto packed_product(const MvPoly& a, const MvPoly& b) -> std::optional<std::vector<MvTerm>>;
[[nodiscard]] auto packed_quotient(const MvPoly& a, const MvPoly& b) -> std::optional<Result<std::vector<MvTerm>>>;

}  // namespace nimblecas
