// Gauge functions of a small positive parameter: their order, expansions in them, and dominant balance.
// @author Olumuyiwa Oluwasanmi
//
// With e -> 0+ and L = ln(1/e), a gauge is exp(c_1 e^(-p_1) + ...) e^a L^b (ln L)^c with rational numbers and
// p_j > 0. These functions are a group that is ordered by size near 0, and every comparison is exact.

export module nimblecas.gauge_scales;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.symbolic;

export namespace nimblecas {

struct ExponentialRate {
    BigRational power;        // p > 0 in exp(c e^(-p))
    BigRational coefficient;  // c, not 0
    [[nodiscard]] auto operator==(const ExponentialRate&) const -> bool = default;
};
struct Gauge {
    std::vector<ExponentialRate> rates;  // by falling power, no power twice
    BigRational power;                   // a
    BigRational log_power;               // b
    BigRational loglog_power;            // c
    [[nodiscard]] auto operator==(const Gauge&) const -> bool = default;
};
// less when a/b -> 0, equal when a = b, greater when a/b -> infinity.
[[nodiscard]] auto compare_gauges(const Gauge& a, const Gauge& b) -> std::strong_ordering;
[[nodiscard]] auto gauge_product(const Gauge& a, const Gauge& b) -> Gauge;
[[nodiscard]] auto gauge_power(const Gauge& g, const BigRational& exponent) -> Gauge;
// The function of the symbol. overflow when a number does not fit an expression.
[[nodiscard]] auto gauge_expression(const Gauge& g, std::string_view epsilon) -> Result<Expr>;
// Whether each function is o(the one before it).
[[nodiscard]] auto is_asymptotic_sequence(std::span<const Gauge> scale) -> bool;

struct GaugeTerm {
    Expr coefficient;  // a constant, not 0
    Gauge gauge;
};
struct GaugeExpansion {
    std::vector<GaugeTerm> terms;   // the largest first
    std::optional<Gauge> remainder;  // f less the terms is O(remainder); nothing when f is the sum of the terms
};
// The first `count` (1 to 32) terms of f for e -> 0+. f is made of + * and constant rational powers, exp, ln,
// sqrt, sin, cos, tan, sinh, cosh, tanh and atan. No terms and no remainder for f = 0.
//
// domain_error for f that is not real near 0 or holds another symbol; not_implemented for another function, for
// exp or ln of something whose result is no gauge, such as exp(L^2), for sin of something large, for
// coefficients of more than about 150 nodes, and when it is not decided whether one is 0; not_converged when more than 64 terms cancel;
// overflow for a coefficient that does not fit an expression, as from about 18 terms of exp on.
[[nodiscard]] auto gauge_expansion(const Expr& f, std::string_view epsilon, std::size_t count) -> Result<GaugeExpansion>;

// The coefficients of f in a given scale: f = c_1 g_1 + c_2 g_2 + ... up to O of the last one, exact for the last
// one too. domain_error when the scale is no asymptotic sequence or lacks a function that f needs before its
// last one.
[[nodiscard]] auto scale_coefficients(const Expr& f, std::string_view epsilon, std::span<const Gauge> scale)
    -> Result<std::vector<Expr>>;

enum class OrderRelation : std::uint8_t { smaller, same, larger };  // f = o(g), f/g -> a number not 0, g = o(f)
struct OrderComparison {
    OrderRelation relation;
    Expr ratio;  // the limit of f/g when relation is same; 0 otherwise
};
// For e -> 0+. domain_error also when f or g is 0.
[[nodiscard]] auto compare_orders(const Expr& f, const Expr& g, std::string_view epsilon) -> Result<OrderComparison>;

// A size of x for which at least two terms of p(x; e) = 0 balance and all others are smaller.
struct Balance {
    Gauge size;                       // x = X size
    std::vector<std::size_t> powers;  // the powers of x whose terms balance
    std::vector<Expr> coefficients;   // the equation for X: the sum of coefficients[j] X^powers[j] = 0
};
// Every dominant balance of a polynomial in x whose coefficients are functions of e as in gauge_expansion, from
// the largest x to the smallest. The numbers powers.back() - powers.front() add up to the number of roots
// x that are not 0. domain_error when p is 0 or has a single power of x.
[[nodiscard]] auto dominant_balances(const Expr& p, std::string_view x, std::string_view epsilon) -> Result<std::vector<Balance>>;

}  // namespace nimblecas
