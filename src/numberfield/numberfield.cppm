// NimbleCAS algebraic number fields K = Q[x]/(f): ring of integers, ideals, prime factorization,
// and class groups and units where they are proved.
// @author Olumuyiwa Oluwasanmi
//
// Everything is exact and unconditional: nothing here assumes GRH. What cannot be proved by the
// methods below returns not_implemented or not_converged.
//
// Coefficient lists hold the constant term first. An Element is its coordinates in the power basis
// 1, t, .., t^(n-1), where t is the class of x.

export module nimblecas.numberfield;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::nf {

inline constexpr std::size_t kMaxFieldDegree = 8;
// The largest |discriminant| of a quadratic field whose class group is enumerated.
inline constexpr std::int64_t kMaxQuadraticDiscriminant = 4'000'000;
// The largest Minkowski bound for which class number 1 is tried in degree above 2.
inline constexpr std::int64_t kMaxClassBound = 500;

using Element = std::vector<BigRational>;

// A fractional ideal of the ring of integers: the Z-span of the rows, divided by `denominator`,
// in coordinates of the integral basis. The form is canonical (Hermite form, lowest terms), so
// equal ideals are equal values.
struct Ideal {
    std::vector<std::vector<BigInt>> basis;
    BigInt denominator;
    auto operator==(const Ideal&) const -> bool = default;
};

struct PrimeIdeal {
    BigInt prime;                      // the rational prime below
    std::size_t ramification{};        // e
    std::size_t residue_degree{};      // f; the norm is prime^f
    Ideal ideal;
};

struct IdealPower {
    PrimeIdeal prime;
    std::int64_t exponent{};
};

struct Signature {
    std::size_t real{};
    std::size_t complex_pairs{};
    auto operator==(const Signature&) const -> bool = default;
};

struct ClassGroup {
    BigInt order;
    std::vector<BigInt> invariant_factors;  // each divides the next; none is 1
};

struct RealQuadraticUnit {
    Element unit;        // the fundamental unit, the one above 1 when t = sqrt(d) > 0
    int norm{};          // +1 or -1
    double regulator{};  // its logarithm, to about 12 digits
};

class Field {
public:
    // f monic of degree 1 to 8 and irreducible over Q. domain_error when it is not monic or is
    // reducible; not_implemented above degree 8 or when irreducibility or the factorization of the
    // discriminant cannot be settled.
    [[nodiscard]] static auto make(const std::vector<BigInt>& monic) -> Result<Field>;
    // Q(sqrt d) as Q[x]/(x^2 - d). domain_error when d is a square.
    [[nodiscard]] static auto quadratic(const BigInt& d) -> Result<Field>;
    // Q(zeta_m), by the m-th cyclotomic polynomial. not_implemented when phi(m) > 8.
    [[nodiscard]] static auto cyclotomic(std::uint64_t m) -> Result<Field>;

    [[nodiscard]] auto degree() const -> std::size_t { return f_.size() - 1; }
    [[nodiscard]] auto polynomial() const -> const std::vector<BigInt>& { return f_; }
    [[nodiscard]] auto signature() const -> Signature { return signature_; }
    [[nodiscard]] auto discriminant() const -> const BigInt& { return discriminant_; }
    // [O_K : Z[t]].
    [[nodiscard]] auto index() const -> const BigInt& { return index_; }
    [[nodiscard]] auto integral_basis() const -> const std::vector<Element>& { return basis_; }

    // Elements. domain_error for a list whose length is not the degree.
    [[nodiscard]] auto element(const std::vector<BigInt>& coefficients) const -> Result<Element>;
    [[nodiscard]] auto multiply(const Element& a, const Element& b) const -> Result<Element>;
    [[nodiscard]] auto inverse(const Element& a) const -> Result<Element>;  // domain_error for 0
    [[nodiscard]] auto trace(const Element& a) const -> Result<BigRational>;
    [[nodiscard]] auto norm(const Element& a) const -> Result<BigRational>;
    [[nodiscard]] auto characteristic_polynomial(const Element& a) const
        -> Result<std::vector<BigRational>>;
    // The coordinates in the integral basis; a is an algebraic integer when all are integers.
    [[nodiscard]] auto coordinates(const Element& a) const -> Result<std::vector<BigRational>>;
    [[nodiscard]] auto is_integral(const Element& a) const -> Result<bool>;

    // Ideals. The zero ideal is not represented: domain_error when every generator is 0.
    [[nodiscard]] auto ideal(const std::vector<Element>& generators) const -> Result<Ideal>;
    [[nodiscard]] auto unit_ideal() const -> Ideal;
    [[nodiscard]] auto contains(const Ideal& i, const Element& a) const -> Result<bool>;
    [[nodiscard]] auto sum(const Ideal& a, const Ideal& b) const -> Result<Ideal>;
    [[nodiscard]] auto product(const Ideal& a, const Ideal& b) const -> Result<Ideal>;
    [[nodiscard]] auto inverse(const Ideal& a) const -> Result<Ideal>;
    [[nodiscard]] auto norm(const Ideal& a) const -> Result<BigRational>;
    [[nodiscard]] auto different() const -> Result<Ideal>;
    // The primes above p. domain_error when p is not prime; not_implemented when p >= 2^31.
    [[nodiscard]] auto factor_prime(const BigInt& p) const -> Result<std::vector<PrimeIdeal>>;
    // The prime factorization of a fractional ideal.
    [[nodiscard]] auto factor(const Ideal& a) const -> Result<std::vector<IdealPower>>;

    // Every ideal class contains an integral ideal of norm at most this.
    [[nodiscard]] auto minkowski_bound() const -> Result<BigInt>;
    // Degrees 1 and 2: in full, by reduced forms (D < 0) or cycles of them (D > 0), up to
    // |D| = kMaxQuadraticDiscriminant. Degrees 3 to 8: only class number 1, proved by finding a
    // generator of every prime ideal up to the Minkowski bound; not_converged when one is not
    // found (which leaves the class number open), not_implemented above kMaxClassBound.
    [[nodiscard]] auto class_group() const -> Result<ClassGroup>;

    // Dirichlet: r + s - 1.
    [[nodiscard]] auto unit_rank() const -> std::size_t {
        return signature_.real + signature_.complex_pairs - 1;
    }
    // The number of roots of unity. Known when K has a real place, is quadratic or was made by
    // cyclotomic(); otherwise not_implemented.
    [[nodiscard]] auto torsion_order() const -> Result<std::size_t>;
    // domain_error unless K is real quadratic. The general unit group is not implemented.
    [[nodiscard]] auto fundamental_unit() const -> Result<RealQuadraticUnit>;

private:
    Field() = default;
    // The order, discriminant and signature for an f already known to be irreducible.
    [[nodiscard]] static auto of_irreducible(const std::vector<BigInt>& monic) -> Result<Field>;
    // Fills in everything that follows from a maximal order.
    [[nodiscard]] auto complete(std::vector<Element> basis,
                                std::vector<std::vector<BigRational>> to_basis,
                                std::vector<std::vector<std::vector<BigInt>>> table)
        -> Result<Field>;
    std::vector<BigInt> f_;
    std::vector<Element> basis_;                              // the integral basis
    std::vector<std::vector<BigRational>> to_basis_;          // the inverse of basis_
    std::vector<std::vector<std::vector<BigInt>>> table_;     // w_i w_j in the integral basis
    std::vector<std::vector<BigInt>> gram_;                   // Tr(w_i w_j)
    Signature signature_{};
    BigInt discriminant_;
    BigInt index_;
    std::uint64_t cyclotomic_{};  // m when made by cyclotomic(), else 0
};

}  // namespace nimblecas::nf
