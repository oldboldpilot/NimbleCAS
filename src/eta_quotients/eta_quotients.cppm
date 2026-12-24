// NimbleCAS: eta quotients, the products of eta(d z)^r_d for d | N, as modular forms: weight, level, character, orders at the cusps,
// q-expansions, and proofs of linear relations between them.
// @author Olumuyiwa Oluwasanmi
//
// eta(z) = q^(1/24) (1 - q)(1 - q^2)(1 - q^3)..., q = e^(2 pi i z). By Gordon, Hughes and Newman, and Ligozat for the cusps (as in Rouse and
// Webb, On spaces of modular forms spanned by eta-quotients, arXiv:1311.1460), all is decided by the exponents, in whole numbers.

export module nimblecas.eta_quotients;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.q_products;

export namespace nimblecas {

class EtaQuotient {
public:
    static constexpr std::int64_t kMaxLevel = 1'000'000;     // of the least common multiple of the d
    static constexpr std::int64_t kMaxExponent = 1'000'000;  // of |r_d|

    EtaQuotient() = default;  // 1
    // From d to r_d; those with r_d = 0 are left out. domain_error for d < 1 and outside the limits.
    [[nodiscard]] static auto make(std::map<std::int64_t, std::int64_t> exponents) -> Result<EtaQuotient>;

    [[nodiscard]] auto exponents() const noexcept -> const std::map<std::int64_t, std::int64_t>& { return exponents_; }
    [[nodiscard]] auto to_string() const -> std::string;  // like "eta(2z)^5 eta(z)^-2"
    auto operator==(const EtaQuotient&) const -> bool = default;
    auto operator<=>(const EtaQuotient&) const = default;

    [[nodiscard]] auto weight() const -> BigRational;         // the sum of r_d / 2
    [[nodiscard]] auto leading_power() const -> BigRational;  // the sum of d r_d / 24, the power of q with which the expansion starts
    // The expansion divided by q^leading_power: a series that starts with 1. Errors of power_product_series.
    [[nodiscard]] auto series(std::size_t terms) const -> Result<QSeries>;

    [[nodiscard]] auto multiply(const EtaQuotient& o) const -> Result<EtaQuotient>;
    [[nodiscard]] auto pow(std::int64_t exponent) const -> Result<EtaQuotient>;
    // f(m z) for m >= 1.
    [[nodiscard]] auto rescaled(std::int64_t m) const -> Result<EtaQuotient>;

private:
    std::map<std::int64_t, std::int64_t> exponents_;
};

// f((a z + b) / (c z + d)) = (D / d) (c z + d)^k f(z) for the matrices of Gamma_0(level) with odd d, where (D / d) is the symbol of Kronecker.
struct EtaLevel {
    std::int64_t level = 1;    // the least one that the theorem gives
    BigInt discriminant;       // D, without square factors: 1 for the trivial character
    auto operator==(const EtaLevel&) const -> bool = default;
};
// domain_error for a weight that is not whole, and where the powers of q are not whole numbers: rescale by 24 then.
[[nodiscard]] auto eta_level(const EtaQuotient& f) -> Result<EtaLevel>;

// The cusps c / d of Gamma_0(level) for one divisor d of the level: f has the same order at all of them.
struct EtaCusps {
    std::int64_t denominator = 1;
    std::int64_t count = 1;
    std::int64_t width = 1;
    BigRational order;  // in the local parameter q^(1 / width)
    auto operator==(const EtaCusps&) const -> bool = default;
};
// For each divisor of the level, in ascending order; the last one is infinity, the first one 0. domain_error for a level above 10^9, or one
// that is not a multiple of all d with r_d != 0.
[[nodiscard]] auto eta_cusps(const EtaQuotient& f, std::int64_t level) -> Result<std::vector<EtaCusps>>;
[[nodiscard]] auto is_holomorphic(const EtaQuotient& f) -> bool;  // no pole at any cusp
[[nodiscard]] auto is_cuspidal(const EtaQuotient& f) -> bool;     // a zero at every cusp

// The index of Gamma_0(level) in SL_2(Z). domain_error outside 1 .. 10^9.
[[nodiscard]] auto gamma0_index(std::int64_t level) -> Result<BigInt>;

// f(-1 / (N z)) = (z / i)^k sqrt(square) g(z), k the weight: the image under the involution of Fricke. domain_error unless N is a multiple of
// all d with r_d != 0.
struct EtaFricke {
    EtaQuotient image;
    BigRational square;
};
[[nodiscard]] auto fricke_image(const EtaQuotient& f, std::int64_t level) -> Result<EtaFricke>;

// Whether the sum of c_i f_i is 0, for any eta quotients: a proof in both cases. The terms are divided into classes by weight, by powers of q modulo
// 1 and by character, which can only vanish each for itself; in a class the quotients by one of its members are functions on the curve
// X_0(level), and the sum of their orders bounds the coefficients to look at. not_implemented where these are more than 10000.
struct EtaRelation {
    bool holds = true;
    std::int64_t coefficients = 0;  // that were compared
    auto operator==(const EtaRelation&) const -> bool = default;
};
struct EtaTerm {
    BigRational coefficient;
    EtaQuotient quotient;
};
[[nodiscard]] auto eta_relation(std::span<const EtaTerm> terms) -> Result<EtaRelation>;

// All eta quotients with d | level that are holomorphic modular forms of the weight for Gamma_0(level) with a real character, or with the trivial
// one only, in ascending order. domain_error for a level or weight below 1; not_implemented for a level above 1000 and where more than 5 million
// cases would be examined.
[[nodiscard]] auto holomorphic_eta_quotients(std::int64_t level, std::int64_t weight, bool trivial_character = true) -> Result<std::vector<EtaQuotient>>;

// The value at z in the upper half plane, by dedekind_eta; its errors, and overflow.
[[nodiscard]] auto eta_quotient_value(const EtaQuotient& f, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
