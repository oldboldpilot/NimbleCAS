// Infinite products: closed forms for rational factors, values in double precision, and the products of
// Euler, Weierstrass and Blaschke.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.infinite_products;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// The product of f(n) for n = from, from + 1, ... for a rational function f of n with rational
// coefficients, by gamma functions: the product of (n - a_j)/(n - b_j) is that of
// gamma(from - b_j)/gamma(from - a_j). Arguments that differ from others, or from their negatives, by whole numbers
// are combined, which leaves pi, sines, hyperbolic sines and rational numbers where that is possible, and
// gamma(...) in the result where it is not.
//
// 0 when a factor is 0. domain_error for another kind of f, for a pole at a whole n >= from, and for a
// product that does not converge to a number other than 0; not_implemented when the zeros or
// poles of f have no exact form; overflow when a number in the result does not fit an expression.
[[nodiscard]] auto rational_product(const Expr& f, std::string_view n, std::int64_t from) -> Result<Expr>;

// --- Values in double precision ----------------------------------------------------------------

using ProductFactor = std::function<std::complex<double>(std::int64_t)>;
struct ProductValue {
    std::complex<double> value;
    double error;  // estimated, absolute
};
// The product of factor(n) for n = from, from + 1, ..., by extrapolation of the logarithms of partial products
// of up to 65536 factors. It is made for factors 1 + c_2/n^2 + c_3/n^3 + ... and for faster ones.
// 0 when a factor is 0. domain_error for a factor that is not finite; not_converged when the estimated error
// stays above 1e-7 of the value, as for products that diverge.
[[nodiscard]] auto infinite_product(const ProductFactor& factor, std::int64_t from) -> Result<ProductValue>;

// E_p(z) = (1 - z) exp(z + z^2/2 + ... + z^p/p). domain_error for p > 64 or a value that is not finite.
[[nodiscard]] auto weierstrass_factor(std::complex<double> z, std::size_t p) -> Result<std::complex<double>>;
// The product of E_p(z/zero(n)) for n = 1, 2, ...: an entire function with these zeros. The zeros have to
// grow so that the sum of |zero(n)|^(-p - 1) is finite; those of infinite_product are the errors.
[[nodiscard]] auto canonical_product(const ProductFactor& zero, std::size_t p, std::complex<double> z) -> Result<ProductValue>;

// The product of (|a|/a) (a - z)/(1 - conj(a) z), with z for a = 0: |B(z)| = 1 on the unit circle and the zeros
// are the a. domain_error for |a| >= 1 or |z| > 1.
[[nodiscard]] auto blaschke_product(std::span<const std::complex<double>> zeros, std::complex<double> z) -> Result<std::complex<double>>;

// --- Known products ------------------------------------------------------------------------

// f(z) = first * the product of factor for n = from, from + 1, ...
struct ElementaryProduct {
    Expr first;
    Expr factor;
    std::int64_t from;
};
// For sin, cos, sinh, cosh and, by Euler's formula, gamma of the symbol z, with the index n. not_implemented
// for another name; domain_error when z and n are not two different names, or are i, pi or e.
[[nodiscard]] auto elementary_product(std::string_view function, std::string_view z, std::string_view n) -> Result<ElementaryProduct>;

}  // namespace nimblecas
