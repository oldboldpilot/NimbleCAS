# `nimblecas.polynomial_zeros` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/polynomial_zeros/polynomial_zeros.cppm`, `src/polynomial_zeros/polynomial_zeros.cpp`

All complex zeros of a polynomial with rational complex coefficients, with any number of digits, their multiplicity and a proof for each, and on which side of the unit circle they lie, exactly. Multiple zeros are taken apart exactly first. For the simple zeros the iteration of Aberth gives points and discs about them that hold all zeros, one each where they do not meet (D. Braess and K. Hadeler 1973). A zero on the unit circle cannot be told by its digits: then it is a zero of both the given polynomial and the reciprocal polynomial, and the common part is found exactly to identify it.

```cpp
import nimblecas.polynomial_zeros;
```

## What is exact

The number of the zeros, their multiplicities, the side of the unit circle and whether a zero lies on it are exact. Each zero is a ball that holds this zero and no other one, with a radius of at most 2^-prec max(1, \|z\|); rational zeros are balls too, but for 0. The coefficients of `inside_factor` are exact.

## Method

Multiple zeros are detected and their multiplicities found exactly first. For the simple zeros the Aberth iteration produces approximate zeros z_1, .., z_n. Discs of radius n \|p(z_i)\| / \|product of (z_i - z_j)\| about each z_i are guaranteed to contain all zeros, one each where they do not meet (D. Braess and K. Hadeler 1973, Simultaneous inclusion of the zeros of a polynomial). All arithmetic is ball arithmetic, repeated with more bits until the discs are small enough. For zeros on the unit circle, the polynomial is intersected exactly with the reciprocal polynomial (zeros 1/conj(z) of p(1/conj(z))), and a zero of that common part whose disc meets the circle is its own mirror image, because the other discs are too far away: it is on the circle. The factor of `inside_factor` is guessed from its rounded coefficients, and then it is checked that it divides p and that all its zeros are inside.

## Limits

The precision is at most 10000 bits. The polynomial degree is at most 150. If the zeros cannot be told apart with 60000 bits the function does not converge.

## API

### Structs

| Name | Fields | Meaning |
|---|---|---|
| `PolynomialZero` | `at: balls::ComplexBall`, `multiplicity: std::int64_t` | A zero and its multiplicity |
| `ZerosByCircle` | `inside: std::vector<PolynomialZero>`, `on: std::vector<PolynomialZero>`, `outside: std::vector<PolynomialZero>` | Zeros classified by their modulus |

### Functions

| Function | Returns | Meaning |
|---|---|---|
| `polynomial_zeros(p, prec)` | `Result<std::vector<PolynomialZero>>` | All zeros of the polynomial p with their multiplicities, sorted |
| `zeros_by_circle(p, prec)` | `Result<ZerosByCircle>` | Zeros of p classified as inside, on, or outside the unit circle |
| `zero_discs(p, points)` | `Result<std::vector<balls::ComplexBall>>` | The proof alone, for approximations from elsewhere, as many as the degree: discs with one zero of p each |
| `inside_factor(p)` | `Result<std::optional<ExactComplexPoly>>` | The factor of p with leading coefficient 1 and all zeros of p in \|z\| < 1; nothing if its coefficients are not rational, which is proved |

## Errors

| Error | When |
|---|---|
| `domain_error` | The polynomial is 0, or prec < 2; `zero_discs` for another number of points than the degree |
| `not_implemented` | A degree above 150, or prec > 10000 |
| `not_converged` | The zeros cannot be told apart with 60000 bits; `zero_discs` where the discs with the radii r_i are not more than 8 (r_i + r_j) apart |

## Example

```cpp
import nimblecas.exact_complex;
import nimblecas.big_complex;

// The polynomial of Lehmer: one zero inside the circle, 8 on it and one outside.
const std::array<std::int64_t, 11> coefficients{1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1};
std::vector<ExactComplex> c;
for (const std::int64_t v : coefficients) {
    c.push_back(exact_complex(v));
}
const auto sides = zeros_by_circle(ExactComplexPoly{c}, 200);
const auto on = sides.transform([](const ZerosByCircle& z) { return z.on.size(); });
const auto measure = sides.and_then([](const ZerosByCircle& z) { return to_bounded(z.outside.front().at); }).transform([](const balls::ComplexBounded& v) { return v.re.to_string(50); });
// on is 8, measure starts with 1.176280818259917506544070338474.
```
