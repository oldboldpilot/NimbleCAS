// NimbleCAS: order, type, genus and exponent of convergence of entire functions, decided exactly from a formula.
// @author Olumuyiwa Oluwasanmi
//
// With M(r) the maximum of |f| for |z| = r: the order rho is the limit superior of log log M(r) / log r, the type that of log M(r) / r^rho. The
// exponent of convergence of the zeros a_n is the infimum of the s for which the sum of |a_n|^-s converges. The genus is the larger one of the
// degree of Q and the least p for which the sum of |a_n|^-(p + 1) converges, in f = z^m e^Q prod E_p(z / a_n) (Boas, Entire Functions, chapters 1, 2).
//
// All of it needs a formula: finitely many coefficients, zeros or values fit functions of every order, so there is no function here that
// takes them.

export module nimblecas.entire_growth;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// The type, for an order between 0 and infinity: a constant expression above 0, or infinity.
struct GrowthType {
    bool infinite = false;
    Expr value = Expr::integer(1);  // when not infinite
};
struct GrowthOrder {
    bool infinite = false;
    BigRational value;  // when not infinite
    auto operator==(const GrowthOrder&) const -> bool = default;
};
struct EntireGrowth {
    GrowthOrder order;
    std::optional<GrowthType> type;                   // nothing for the order 0, and where the rules do not give it
    std::optional<std::int64_t> genus;                // nothing where the data do not give it
    std::optional<BigRational> convergence_exponent;  // the same; 0 for finitely many zeros
};

// --- From an expression ---------------------------------------------------------------------------------

// The entire functions g that are known here, with their order and type. Each has infinitely many zeros with the exponent of convergence rho, and the
// sum of |a_n|^-rho diverges.
enum class EntireFunction : std::uint8_t {
    sine, cosine, sinh, cosh,             // sin, cos, sinh, cosh: 1, 1
    reciprocal_gamma,                     // reciprocal_gamma(w), or gamma(w)^-1: 1, infinite
    airy_ai, airy_bi,                     // airy_ai, airy_bi: 3/2, 2/3
    bessel_j, bessel_i,                   // bessel_j(n, w), bessel_i(n, w) for whole n: 1, 1
    error_function,                       // erf, erfc: 2, 1
    jacobi_theta,                         // jacobi_theta(k, w, q), k from 1 to 4, period pi or 2 pi, for a constant q with 0 < |q| < 1: 2, 1 / log(1 / |q|)
    riemann_xi,                           // riemann_xi: 1, infinite
};
struct EntireFactor {
    EntireFunction function = EntireFunction::sine;
    std::vector<Expr> parameters;  // n, or k and q
    std::vector<Expr> argument;    // the coefficients of the polynomial w(z) of degree n >= 1, from z^0 on, the last one proved not to be 0
    std::int64_t power = 1;        // >= 1
};
// f = constant * polynomial * exp(exponent) * the powers of the functions. The coefficients are expressions free of the variable.
struct EntireFactors {
    Expr constant = Expr::integer(1);
    std::vector<Expr> polynomial;  // from z^0 on; {1} for none
    std::vector<Expr> exponent;    // the same; {0} for none
    std::vector<EntireFactor> functions;
};
// For a product of whole powers of polynomials in `var`, of exp(polynomial) and of the functions above of polynomials; for exp and gamma the powers may
// be negative. A factor with parameters and without `var` counts as not 0 unless it is 0 identically. domain_error for f = 0, for a gamma(w)^k with k > 0 and for a Bessel
// function of an order that is not whole, which are not entire. not_implemented for another expression, as a sum of such functions, and
// where it is not decided whether a constant factor or a leading coefficient is 0, or whether g(c) is, for an argument that turns out to be constant.
[[nodiscard]] auto entire_factors(const Expr& f, std::string_view var) -> Result<EntireFactors>;

// For a polynomial w of degree n with the leading coefficient a, g(w(z)) has the order n rho and the type tau |a|^rho. In a product
// the largest order counts; its type is known where one factor alone has it, or where exp(Q) meets one of infinite type, and
// nothing otherwise: exp(z) sin(z) has the type sqrt(2), which no rule here gives. A type needs a leading coefficient without parameters:
// not_implemented otherwise. For an entire w that is no polynomial, as in exp(exp(z)), the order is infinite (Polya), and
// nothing else is given; not_implemented for two such factors, which can cancel. The errors of entire_factors.
[[nodiscard]] auto growth_of_expr(const Expr& f, std::string_view var) -> Result<EntireGrowth>;
[[nodiscard]] auto growth_of_factors(const EntireFactors& f) -> Result<EntireGrowth>;

// --- From coefficients and zeros ------------------------------------------------------------------------

// Of the sum of c_n z^n with c_(n+1) / c_n = numerator(n) / denominator(n) for all large n, c_n not 0. With s the difference of the degrees and K the quotient
// of the leading coefficients the order is 1 / s and the type s |K|^(1/s). The genus is given where the order is not whole: it is its whole part, and the
// exponent of convergence is the order. domain_error for the polynomial 0 and for s <= 0, when the series is not entire.
[[nodiscard]] auto growth_from_coefficient_ratio(const BigRationalPoly& numerator, const BigRationalPoly& denominator) -> Result<EntireGrowth>;

// Of the product of E_p(z / a_n) with the least p, for zeros with |a_n| / n^power between two positive numbers: exponent of convergence and
// order 1 / power, and the genus. The type depends on where the zeros lie: nothing. domain_error for power <= 0, not_implemented for one below 1/1000000.
[[nodiscard]] auto growth_from_zero_power(const BigRational& power) -> Result<EntireGrowth>;

}  // namespace nimblecas
