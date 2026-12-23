// NimbleCAS implicit functions: derivatives and power series of y(x) defined by F(x, y) = 0,
// systems of two such equations, and Lagrange inversion.
// @author Olumuyiwa Oluwasanmi
//
// Every series function is not_implemented when (digits of the common denominator of the data +
// digits of its longest numerator) * order^2 is above 12000, because the exact numbers would
// make the call run for very long. For a system the limit is
// 4000.
//
// Series coefficients are exact (BigRational). F must be a polynomial with exact coefficients
// for the series functions; anything else is not_implemented. A singular point, where the
// derivative of F with respect to the unknown vanishes, is refused with domain_error.

export module nimblecas.implicit;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.symbolic;

export namespace nimblecas {

// d^order y / dx^order for F(x, y) = 0, as an expression in x and y that holds wherever
// F_y != 0. F may use any function nimblecas.diff differentiates. order is 1..8.
//   domain_error     order 0, x == y, or F_y simplifies to zero
//   not_implemented  order above 8, or the expression grows past 1500 nodes
[[nodiscard]] auto implicit_derivative(const Expr& f, std::string_view x, std::string_view y,
                                       std::size_t order) -> Result<Expr>;

// The solution y(x) of F(x, y) = 0 through (x0, y0): coefficient k is that of (x - x0)^k,
// k < order, order in 1..128. F(x(t), y(t)) = 0 mod t^order is checked before returning.
//   domain_error     F(x0, y0) != 0, or F_y(x0, y0) == 0, or order 0
//   not_implemented  F is not a polynomial in x and y with exact coefficients (total degree at
//                    most 64), or order above 128
[[nodiscard]] auto implicit_series(const Expr& f, std::string_view x, std::string_view y,
                                   const BigRational& x0, const BigRational& y0, std::size_t order)
    -> Result<BigPowerSeries>;

struct SeriesPair {
    BigPowerSeries u;
    BigPowerSeries v;
};

struct ImplicitSystem {
    Expr f;
    Expr g;
    std::string x = "x";
    std::string u = "u";
    std::string v = "v";
};

struct ImplicitPoint {
    BigRational x;
    BigRational u;
    BigRational v;
};

// The solution u(x), v(x) of f = g = 0 through `at`. The errors are those of implicit_series,
// with the Jacobian determinant of (f, g) by (u, v) in the place of F_y.
[[nodiscard]] auto implicit_series_system(const ImplicitSystem& system, const ImplicitPoint& at,
                                          std::size_t order) -> Result<SeriesPair>;

// Lagrange inversion. With w(x) the series solving w = x phi(w), phi(0) != 0, returns H(w(x)).
// The result has order min(h.order(), phi.order() + 1), at most 128.
//   domain_error     phi(0) == 0
//   not_implemented  a result order above 128
[[nodiscard]] auto lagrange_inversion(const BigPowerSeries& phi, const BigPowerSeries& h)
    -> Result<BigPowerSeries>;

// The compositional inverse g of f, f(g(x)) = x, of the order of f (2..128). Requires f(0) = 0
// and f'(0) != 0 (domain_error). The composition is checked before returning.
[[nodiscard]] auto series_reversion(const BigPowerSeries& f) -> Result<BigPowerSeries>;

}  // namespace nimblecas
