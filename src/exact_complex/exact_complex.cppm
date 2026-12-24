// NimbleCAS: the numbers a + b i with rational a and b of any size, polynomials with such coefficients, and quotients of them.
// @author Olumuyiwa Oluwasanmi
//
// For exact work in the unit disc, where conjugates and squares of moduli occur but no roots. nimblecas.complex has the same numbers with parts
// of 64 bits.

export module nimblecas.exact_complex;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

struct ExactComplex {
    BigRational re;
    BigRational im;

    [[nodiscard]] auto is_zero() const noexcept -> bool { return re.is_zero() && im.is_zero(); }
    [[nodiscard]] auto conjugate() const -> ExactComplex;
    [[nodiscard]] auto norm() const -> BigRational;                // |z|^2
    [[nodiscard]] auto inverse() const -> Result<ExactComplex>;    // division_by_zero for 0
    [[nodiscard]] auto to_double() const -> std::complex<double>;
    [[nodiscard]] auto to_string() const -> std::string;           // like "1/2 - 3 i"
    auto operator==(const ExactComplex&) const -> bool = default;
};
[[nodiscard]] auto exact_complex(std::int64_t re, std::int64_t im = 0) -> ExactComplex;
[[nodiscard]] auto operator+(const ExactComplex& a, const ExactComplex& b) -> ExactComplex;
[[nodiscard]] auto operator-(const ExactComplex& a, const ExactComplex& b) -> ExactComplex;
[[nodiscard]] auto operator-(const ExactComplex& a) -> ExactComplex;
[[nodiscard]] auto operator*(const ExactComplex& a, const ExactComplex& b) -> ExactComplex;

// The coefficients from z^0 on, the last one not 0; none for the polynomial 0.
class ExactComplexPoly {
public:
    ExactComplexPoly() = default;
    explicit ExactComplexPoly(std::vector<ExactComplex> coefficients);

    [[nodiscard]] auto coefficients() const noexcept -> const std::vector<ExactComplex>& { return coefficients_; }
    [[nodiscard]] auto degree() const noexcept -> std::int64_t { return std::ssize(coefficients_) - 1; }  // -1 for 0
    [[nodiscard]] auto is_zero() const noexcept -> bool { return coefficients_.empty(); }
    [[nodiscard]] auto at(const ExactComplex& z) const -> ExactComplex;
    [[nodiscard]] auto derivative() const -> ExactComplexPoly;
    [[nodiscard]] auto scaled(const ExactComplex& c) const -> ExactComplexPoly;
    // z^n conj(p(1 / conj(z))): the coefficients conjugated and in the other order, for n >= the degree. domain_error for a smaller n and for one above
    // 100000.
    [[nodiscard]] auto reversed(std::int64_t n) const -> Result<ExactComplexPoly>;
    // Quotient and remainder; division_by_zero for the divisor 0.
    [[nodiscard]] auto divide(const ExactComplexPoly& d) const -> Result<std::pair<ExactComplexPoly, ExactComplexPoly>>;
    [[nodiscard]] auto to_string() const -> std::string;
    auto operator==(const ExactComplexPoly&) const -> bool = default;

private:
    std::vector<ExactComplex> coefficients_;
};
[[nodiscard]] auto operator+(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly;
[[nodiscard]] auto operator-(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly;
[[nodiscard]] auto operator*(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly;
// With the leading coefficient 1; 0 for two zeros.
[[nodiscard]] auto common_divisor(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly;
// The factors q_1, q_2, .. without multiple zeros, of leading coefficient 1, with p = c q_1 q_2^2 q_3^3 ..; none for p = 0.
[[nodiscard]] auto by_multiplicity(const ExactComplexPoly& p) -> std::vector<ExactComplexPoly>;

struct ExactComplexQuotient {
    ExactComplexPoly numerator;
    ExactComplexPoly denominator{{exact_complex(1)}};
    auto operator==(const ExactComplexQuotient&) const -> bool = default;
};
// Without a common factor, the lowest coefficient of the denominator that is not 0 being 1: equal functions become equal. division_by_zero for the
// denominator 0.
[[nodiscard]] auto reduced(const ExactComplexQuotient& f) -> Result<ExactComplexQuotient>;
[[nodiscard]] auto value_at(const ExactComplexQuotient& f, const ExactComplex& z) -> Result<ExactComplex>;  // division_by_zero at a pole
// The first `count` coefficients of the powers of z - z0; division_by_zero at a pole, not_implemented for more than 10000.
[[nodiscard]] auto taylor_series(const ExactComplexQuotient& f, const ExactComplex& z0, std::size_t count) -> Result<std::vector<ExactComplex>>;

}  // namespace nimblecas
