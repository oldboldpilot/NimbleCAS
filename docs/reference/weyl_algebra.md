# `nimblecas.weyl_algebra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/weyl_algebra/weyl_algebra.cppm`, `src/weyl_algebra/weyl_algebra.cpp`

Differential operators with polynomial coefficients: generators x_1 .. x_n and d_1 .. d_n with d_i x_i - x_i d_i = 1. Exact, with `BigRational` coefficients. Depends on [`core`](core.md), [`bigrational`](bigrational.md).

```cpp
import nimblecas.weyl_algebra;
```

## What is exact

Everything: the coefficients are `BigRational`, and each operator is kept in canonical form with derivatives on the right.

## Conventions

The relation is d_i x_i - x_i d_i = 1; all other pairs commute. Every operator is a unique sum of terms c x^a d^b, where x^a = x_1^{a_1} ⋯ x_n^{a_n} and d^b = d_1^{b_1} ⋯ d_n^{b_n}. A product acts by applying the right factor first, then the left.

## API

| Name | Type and meaning |
| :--- | :--- |
| `PolynomialTerms` | `std::map<std::vector<std::uint32_t>, BigRational>`; exponents of x_1 .. x_n to coefficients |
| `WeylOperator::kMaxVariables` | `std::size_t` constant; 16 |
| `WeylOperator::kMaxExponent` | `std::uint32_t` constant; 1000 |
| `WeylOperator::kMaxTerms` | `std::size_t` constant; 2^20 |
| `WeylOperator::Monomial` | struct with `std::vector<std::uint32_t> x` and `d`; exponents of position and derivative |
| `WeylOperator::Terms` | `std::map<Monomial, BigRational>`; monomials to coefficients |
| `WeylOperator()` | constructor; the zero operator in zero variables |
| `make(variables, terms)` | Result\<WeylOperator\>; from exponent vectors and coefficients; domain_error if variables exceeds kMaxVariables, any exponent exceeds kMaxExponent, or vector sizes disagree |
| `constant(variables, value)` | Result\<WeylOperator\>; multiplication by the number value; domain_error for variables > kMaxVariables |
| `position(variables, k)` | Result\<WeylOperator\>; x_k for k = 1 .. n; domain_error for k outside that range |
| `derivative(variables, k)` | Result\<WeylOperator\>; d_k for k = 1 .. n; domain_error for k outside that range |
| `variables()` | std::size_t; the number n of variables |
| `terms()` | const Terms&; nonzero monomials and coefficients in the normal form |
| `is_zero()` | bool; whether the operator is zero |
| `==` | bool; the same number of variables and the same terms |
| `to_string()` | std::string; human-readable form like "x1 d1^2 - 1/2" |
| `add(o)` | Result\<WeylOperator\>; this + o; domain_error if o has another number of variables |
| `subtract(o)` | Result\<WeylOperator\>; this − o; domain_error if o has another number of variables |
| `scale(factor)` | WeylOperator; multiplication by a scalar, exact |
| `multiply(o)` | Result\<WeylOperator\>; this · o: first o acts, then this; not_implemented if the product needs more than kMaxTerms intermediate steps or would have exponents exceeding kMaxExponent; domain_error if o has another number of variables |
| `commutator(o)` | Result\<WeylOperator\>; \[this, o\] = this · o − o · this |
| `pow(exponent)` | Result\<WeylOperator\>; this multiplied exponent times, 1 for exponent 0; not_implemented for exponent > 64 |
| `apply_to(polynomial)` | Result\<PolynomialTerms\>; the action on a polynomial in the same number of variables; domain_error if the polynomial has an exponent vector of another size |
| `adjoint()` | Result\<WeylOperator\>; x → x, d → −d, products reversed: the integral of f P g is that of (adjoint(P) f) g where the ends vanish |
| `fourier()` | Result\<WeylOperator\>; x → d, d → −x; an automorphism whose fourth power is the identity |
| `order()` | std::optional\<std::uint32_t\>; the largest sum of d exponents; nothing for zero |
| `bernstein_degree()` | std::optional\<std::uint32_t\>; the filtration degree: sum of all exponents; nothing for zero; a product's degree is the sum of its factors' degrees |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | More than kMaxVariables variables; exponents above kMaxExponent or of another number than the variables, also in the polynomial of `apply_to`; k outside 1 .. n; operators in different numbers of variables |
| `not_implemented` | A product that needs more than kMaxTerms steps or has exponents above kMaxExponent; `pow` with an exponent above 64 |

## Example

```cpp
import nimblecas.railway;

const auto commutator_is_one = zip_results(
    WeylOperator::derivative(1, 1),
    WeylOperator::position(1, 1)
).and_then([](const auto& ops) {
    return std::get<0>(ops).commutator(std::get<1>(ops));
}).transform([](const auto& c) {
    return c.to_string();
});
// The commutator d_1 x_1 - x_1 d_1 gives "1".
```

