// NimbleCAS: Weyl algebras: differential operators with polynomial coefficients. Exact.
// @author Olumuyiwa Oluwasanmi
//
// Generators x_1 .. x_n and d_1 .. d_n with d_i x_i - x_i d_i = 1, all other pairs commute. An operator is kept as the sum of terms
// c x^a d^b with the derivatives on the right, which is unique. It acts on polynomials in x_1 .. x_n.

export module nimblecas.weyl_algebra;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

// Exponents of x_1 .. x_n.
using PolynomialTerms = std::map<std::vector<std::uint32_t>, BigRational>;

class WeylOperator {
public:
    static constexpr std::size_t kMaxVariables = 16;
    static constexpr std::uint32_t kMaxExponent = 1000;
    static constexpr std::size_t kMaxTerms = std::size_t{1} << 20;

    // The exponents a of x and b of d, n each.
    struct Monomial {
        std::vector<std::uint32_t> x;
        std::vector<std::uint32_t> d;
        [[nodiscard]] auto operator<=>(const Monomial&) const = default;
    };
    using Terms = std::map<Monomial, BigRational>;

    WeylOperator() = default;  // 0, without variables

    // domain_error for more than kMaxVariables, exponents of another number, or above kMaxExponent.
    [[nodiscard]] static auto make(std::size_t variables, Terms terms) -> Result<WeylOperator>;
    [[nodiscard]] static auto constant(std::size_t variables, const BigRational& value) -> Result<WeylOperator>;
    // x_k and d_k for k = 1 .. n; domain_error for another k.
    [[nodiscard]] static auto position(std::size_t variables, std::size_t k) -> Result<WeylOperator>;
    [[nodiscard]] static auto derivative(std::size_t variables, std::size_t k) -> Result<WeylOperator>;

    [[nodiscard]] auto variables() const -> std::size_t { return n_; }
    [[nodiscard]] auto terms() const -> const Terms& { return terms_; }  // those that are not 0
    [[nodiscard]] auto is_zero() const -> bool { return terms_.empty(); }
    [[nodiscard]] auto operator==(const WeylOperator&) const -> bool = default;
    // "x1 d1^2 - 1/2"; "0" for zero.
    [[nodiscard]] auto to_string() const -> std::string;

    // Operators in different numbers of variables are domain_error.
    [[nodiscard]] auto add(const WeylOperator& o) const -> Result<WeylOperator>;
    [[nodiscard]] auto subtract(const WeylOperator& o) const -> Result<WeylOperator>;
    [[nodiscard]] auto scale(const BigRational& factor) const -> WeylOperator;
    // First o, then this. not_implemented where a product would need more than kMaxTerms steps or exponents above kMaxExponent.
    [[nodiscard]] auto multiply(const WeylOperator& o) const -> Result<WeylOperator>;
    [[nodiscard]] auto commutator(const WeylOperator& o) const -> Result<WeylOperator>;
    // Exponents up to 64, else not_implemented.
    [[nodiscard]] auto pow(std::uint32_t exponent) const -> Result<WeylOperator>;

    // The operator on a polynomial. domain_error for exponents of another number.
    [[nodiscard]] auto apply_to(const PolynomialTerms& polynomial) const -> Result<PolynomialTerms>;
    // x -> x, d -> -d, with products reversed: the integral of f P g is that of (adjoint(P) f) g where the ends vanish.
    [[nodiscard]] auto adjoint() const -> Result<WeylOperator>;
    // The automorphism x -> d, d -> -x of the Fourier transform. Four times it is the identity.
    [[nodiscard]] auto fourier() const -> Result<WeylOperator>;
    // The largest sum of the exponents of d; and of both x and d, the filtration of Bernstein. Nothing for 0. The degree of a product
    // is the sum of the degrees, so there are no zero divisors.
    [[nodiscard]] auto order() const -> std::optional<std::uint32_t>;
    [[nodiscard]] auto bernstein_degree() const -> std::optional<std::uint32_t>;

private:
    WeylOperator(std::size_t n, Terms terms) : n_(n), terms_(std::move(terms)) {}
    std::size_t n_ = 0;
    Terms terms_;
};

}  // namespace nimblecas
