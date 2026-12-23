// NimbleCAS finite fields GF(p^n) and polynomials over them.
// @author Olumuyiwa Oluwasanmi
//
// A field is F_p[x]/(m) for a prime p < 2^32 and a monic irreducible m of degree n <= 128. An
// element is the vector of its n coefficients, constant term first. Elements carry no field: every
// function checks the length and the range of the coefficients (domain_error), and cannot tell
// apart two fields with the same p and n.
//
// The index of an element is the integer sum c_i p^i. "Least" always means of least index.
//
// The default modulus of extension() is NOT the Conway polynomial. It is the first irreducible
// x^n + t(x), with the lower terms t taken by increasing index up to 8n + 64; when none of those
// is irreducible (large p), the first irreducible of a fixed pseudorandom sequence. It is the same on
// every platform and in every run.

export module nimblecas.finite_field;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::gf {

using Element = std::vector<std::uint64_t>;

class Field {
public:
    // GF(p^n) with the default modulus. domain_error: p not prime or n = 0. overflow: p >= 2^32 or
    // n > 128.
    [[nodiscard]] static auto extension(std::uint64_t p, std::size_t n) -> Result<Field>;
    // GF(p^n) with the given modulus: its n + 1 coefficients, constant term first, the last one 1.
    // domain_error when a coefficient is not below p, or the polynomial is not monic irreducible.
    [[nodiscard]] static auto with_modulus(std::uint64_t p, std::vector<std::uint64_t> modulus)
        -> Result<Field>;

    [[nodiscard]] auto characteristic() const -> std::uint64_t { return p_; }
    [[nodiscard]] auto degree() const -> std::size_t { return modulus_.size() - 1; }
    [[nodiscard]] auto modulus() const -> const std::vector<std::uint64_t>& { return modulus_; }
    [[nodiscard]] auto order() const -> BigInt;  // p^n

    [[nodiscard]] auto zero() const -> Element;
    [[nodiscard]] auto one() const -> Element;
    // The class of x: a root of the modulus. Not necessarily primitive.
    [[nodiscard]] auto generator() const -> Element;
    [[nodiscard]] auto from_integer(std::int64_t v) const -> Element;  // v mod p
    // The element of index i; domain_error unless 0 <= i < p^n.
    [[nodiscard]] auto from_index(const BigInt& i) const -> Result<Element>;
    [[nodiscard]] auto index_of(const Element& a) const -> Result<BigInt>;
    [[nodiscard]] auto contains(const Element& a) const -> bool;

    [[nodiscard]] auto add(const Element& a, const Element& b) const -> Result<Element>;
    [[nodiscard]] auto subtract(const Element& a, const Element& b) const -> Result<Element>;
    [[nodiscard]] auto negate(const Element& a) const -> Result<Element>;
    [[nodiscard]] auto multiply(const Element& a, const Element& b) const -> Result<Element>;
    // division_by_zero for the inverse of 0.
    [[nodiscard]] auto inverse(const Element& a) const -> Result<Element>;
    [[nodiscard]] auto divide(const Element& a, const Element& b) const -> Result<Element>;
    // a^e with 0^0 = 1. A negative e inverts a first.
    [[nodiscard]] auto power(const Element& a, const BigInt& e) const -> Result<Element>;

    // a^(p^k).
    [[nodiscard]] auto frobenius(const Element& a, std::size_t k = 1) const -> Result<Element>;
    // The distinct images a, a^p, a^(p^2), ...
    [[nodiscard]] auto conjugates(const Element& a) const -> Result<std::vector<Element>>;
    // Trace and norm down to F_p.
    [[nodiscard]] auto trace(const Element& a) const -> Result<std::uint64_t>;
    [[nodiscard]] auto norm(const Element& a) const -> Result<std::uint64_t>;
    // The monic minimal polynomial of a over F_p, constant term first.
    [[nodiscard]] auto minimal_polynomial(const Element& a) const
        -> Result<std::vector<std::uint64_t>>;

    // The multiplicative order; domain_error for 0, not_converged when p^n - 1 does not factor
    // into proved primes.
    [[nodiscard]] auto element_order(const Element& a) const -> Result<BigInt>;
    [[nodiscard]] auto is_primitive(const Element& a) const -> Result<bool>;
    // The least primitive element. not_converged when p^n - 1 does not factor, or none is found
    // among the first 100000 candidates above F_p (above 1 when n = 1).
    [[nodiscard]] auto primitive_element() const -> Result<Element>;
    // The least e >= 0 with base^e = a; nullopt when a is proved not to be a power of base.
    // domain_error when base is 0. Pohlig-Hellman: not_converged when the order of base has a prime
    // factor above 2^36, or p^n - 1 does not factor.
    [[nodiscard]] auto discrete_log(const Element& base, const Element& a) const
        -> Result<std::optional<BigInt>>;

private:
    Field(std::uint64_t p, std::vector<std::uint64_t> modulus)
        : p_(p), modulus_(std::move(modulus)) {}
    std::uint64_t p_;
    std::vector<std::uint64_t> modulus_;
};

// Coefficients in the field, constant term first, with no zero above the leading one: the zero
// polynomial is empty.
using FieldPoly = std::vector<Element>;

struct PolyDivision {
    FieldPoly quotient;
    FieldPoly remainder;
    auto operator==(const PolyDivision&) const -> bool = default;
};
struct PolyFactor {
    FieldPoly factor;  // monic
    std::size_t multiplicity{};
    auto operator==(const PolyFactor&) const -> bool = default;
};
struct PolyFactorization {
    Element leading;                  // the leading coefficient
    std::vector<PolyFactor> factors;  // by degree, then by coefficient indices from the top
    auto operator==(const PolyFactorization&) const -> bool = default;
};
struct DegreePart {
    FieldPoly product;  // monic product of all the irreducible factors of one degree
    std::size_t degree{};
    auto operator==(const DegreePart&) const -> bool = default;
};

// Polynomials over a field. Degrees are limited to 512 (overflow). Arguments may carry leading
// zeros; results never do. An element of the wrong field size is a domain_error.
class PolynomialRing {
public:
    explicit PolynomialRing(Field field) : field_(std::move(field)) {}
    [[nodiscard]] auto field() const -> const Field& { return field_; }

    // Validates and removes leading zeros.
    [[nodiscard]] auto make(FieldPoly f) const -> Result<FieldPoly>;
    // The polynomial with coefficients in F_p, given as integers, constant term first.
    [[nodiscard]] auto from_integers(std::span<const std::int64_t> c) const -> Result<FieldPoly>;

    [[nodiscard]] auto add(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly>;
    [[nodiscard]] auto subtract(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly>;
    [[nodiscard]] auto multiply(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly>;
    // division_by_zero when g = 0.
    [[nodiscard]] auto divide(const FieldPoly& f, const FieldPoly& g) const -> Result<PolyDivision>;
    // Monic; 0 only when both are 0.
    [[nodiscard]] auto gcd(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly>;
    // f / lc(f); domain_error for 0.
    [[nodiscard]] auto monic(const FieldPoly& f) const -> Result<FieldPoly>;
    [[nodiscard]] auto derivative(const FieldPoly& f) const -> Result<FieldPoly>;
    [[nodiscard]] auto evaluate(const FieldPoly& f, const Element& x) const -> Result<Element>;
    // f^e mod g for e >= 0 (domain_error otherwise), g != 0.
    [[nodiscard]] auto power_mod(const FieldPoly& f, const BigInt& e, const FieldPoly& g) const
        -> Result<FieldPoly>;

    // Ben-Or's test. A constant is not irreducible.
    [[nodiscard]] auto is_irreducible(const FieldPoly& f) const -> Result<bool>;
    // Monic pairwise coprime squarefree g_i with multiplicity i, whose product of g_i^i is
    // monic(f). domain_error for 0.
    [[nodiscard]] auto squarefree(const FieldPoly& f) const -> Result<std::vector<PolyFactor>>;
    // f monic squarefree (domain_error otherwise), split by the degree of the irreducible factors.
    [[nodiscard]] auto distinct_degree(const FieldPoly& f) const -> Result<std::vector<DegreePart>>;
    // f monic squarefree, all of whose irreducible factors have degree d (domain_error otherwise).
    // Cantor-Zassenhaus with a fixed seed.
    [[nodiscard]] auto equal_degree(const FieldPoly& f, std::size_t d) const
        -> Result<std::vector<FieldPoly>>;
    // The complete factorization into monic irreducibles. domain_error for 0.
    [[nodiscard]] auto factor(const FieldPoly& f) const -> Result<PolyFactorization>;
    // The distinct roots in the field, by increasing index. domain_error for 0.
    [[nodiscard]] auto roots(const FieldPoly& f) const -> Result<std::vector<Element>>;

private:
    Field field_;
};

}  // namespace nimblecas::gf
