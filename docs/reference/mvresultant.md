# nimblecas.mvresultant

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mvresultant/mvresultant.cppm` · Tests: `tests/mvresultant_tests.cpp`

Polynomials of $\mathbb{Q}[x_1, \ldots, x_n]$ viewed as polynomials in one variable: extracting coefficients and leading terms, performing pseudo-division, computing contents and primitives, and computing resultants, discriminants, and subresultants.

```cpp
import nimblecas.mvresultant;
```

Depends on [`core`](core.md), [`bigrational`](bigrational.md), and [`mvpoly`](mvpoly.md).

## Honesty boundary

All computation is **exact** over $\mathbb{Q}[x_1, \ldots, x_n]$ using arbitrary-precision `BigRational` coefficients. A computation that would multiply more than `kMaxEliminationWork` pairs of terms returns `MathError::not_implemented`. Similarly, a degree in the elimination variable above `kMaxEliminationDegree` is `not_implemented`. The coefficients themselves have no size limit. Functions that return `Result` report errors through that type; `from_coefficients`, `leading_coefficient_in`, `primitive_integer` and `numeric_content` combine magnitudes only and cannot fail.

## Limits

| Constant | Value | Applies to |
| :--- | :--- | :--- |
| `kMaxEliminationWork` | `6'000'000` | Term products in pseudo-division, subresultants, resultants, discriminants and the substitution of a polynomial. Exceeding this limit is `not_implemented`. |
| `kMaxEliminationDegree` | `512` | Maximum degree in the elimination variable. A higher degree is `not_implemented`. |

## API

| Name | Signature | Meaning |
| :--- | :--- | :--- |
| `coefficients_in` | `(const MvPoly& p, std::string_view var) -> Result<std::vector<MvPoly>>` | Extract coefficients of p as a univariate polynomial in var, low degree first; empty for p = 0. |
| `from_coefficients` | `(std::span<const MvPoly> c, const std::string& var) -> MvPoly` | Construct the polynomial ∑ cᵢ varⁱ from coefficients. |
| `leading_coefficient_in` | `(const MvPoly& p, std::string_view var) -> MvPoly` | The coefficient of the highest power of var; 0 for p = 0. |
| `replace_variable` | `(const MvPoly& p, std::string_view var, const BigRational& value) -> Result<MvPoly>` | Evaluate p at var = value. |
| `replace_variable` | `(const MvPoly& p, std::string_view var, const MvPoly& value) -> Result<MvPoly>` | Substitute a polynomial for var in p. |
| `primitive_integer` | `(const MvPoly& p) -> MvPoly` | The multiple of p whose coefficients are whole numbers without a common factor and whose leading coefficient is positive; 0 for p = 0. |
| `numeric_content` | `(const MvPoly& p) -> BigRational` | The rational number c with p = c · primitive_integer(p); 0 for p = 0. |
| `content_in` | `(const MvPoly& p, std::string_view var) -> Result<MvPoly>` | The monic GCD of the coefficients of p as a univariate polynomial in var; 0 for p = 0. |
| `primitive_part_in` | `(const MvPoly& p, std::string_view var) -> Result<MvPoly>` | The quotient p / content_in(p, var). |
| `pseudo_divide` | `(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<PseudoDivision>` | Pseudo-division: lc(b)^power · a = quotient · b + remainder, where the degree of remainder in var is less than that of b. |
| `subresultants` | `(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<std::vector<MvPoly>>` | The sequence S₀, …, Sₖ₋₁ of subresultants (Sylvester determinant polynomials), where S₀ is the resultant. |
| `principal_subresultants` | `(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<std::vector<MvPoly>>` | The coefficients of varʲ in Sⱼ for j = 0, …, k−1 (the principal subresultants). |
| `resultant_in` | `(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<MvPoly>` | The determinant of the Sylvester matrix of a and b with respect to var. |
| `discriminant_in` | `(const MvPoly& p, std::string_view var) -> Result<MvPoly>` | The discriminant (−1)^(n(n−1)/2) · res(p, dp/dvar) / lc(p) for degree n ≥ 1 in var. |

## Struct: PseudoDivision

The result of `pseudo_divide`:

| Member | Type | Meaning |
| :--- | :--- | :--- |
| `quotient` | `MvPoly` | The quotient in the pseudo-division identity. |
| `remainder` | `MvPoly` | The remainder; its degree in var is less than that of the divisor. |
| `power` | `std::size_t` | The exponent: power = max(deg(a) − deg(b) + 1, 0). |

## Error model

| Function | Error | When |
| :--- | :--- | :--- |
| `coefficients_in` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`. |
| `replace_variable` (both) | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`; for a polynomial value also when term products exceed `kMaxEliminationWork`. |
| `content_in` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or a gcd is past the limits of `mvgcd`. |
| `primitive_part_in` | `not_implemented` | Same as `content_in`. |
| `pseudo_divide` | `division_by_zero` | The divisor is 0. |
| `pseudo_divide` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or term products exceed `kMaxEliminationWork`. |
| `subresultants` | `domain_error` | Either input is 0. When one of them is free of var the result is an empty list, not an error. |
| `subresultants` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or term products exceed `kMaxEliminationWork`. |
| `principal_subresultants` | `domain_error` | Either input is 0. |
| `principal_subresultants` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or term products exceed `kMaxEliminationWork`. |
| `resultant_in` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or term products exceed `kMaxEliminationWork`. |
| `discriminant_in` | `domain_error` | The input is free of var (has no dependence on var). |
| `discriminant_in` | `not_implemented` | Degree in var exceeds `kMaxEliminationDegree`, or term products exceed `kMaxEliminationWork`. |

## Example

The discriminant of a univariate quadratic is a classic formula: for $p(x) = x^2 + bx + c$ where $b$ and $c$ are rational (or polynomials in other variables), the discriminant is $b^2 - 4c$. The code below verifies this:

```cpp
import nimblecas.mvpoly;
import nimblecas.mvresultant;
import nimblecas.bigrational;

using namespace nimblecas;

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

int main() {
    // Build p(x) = x^2 + b*x + c
    const MvPoly b = MvPoly::variable("b");
    const MvPoly c = MvPoly::variable("c");
    const MvPoly x = MvPoly::variable("x");
    const MvPoly p = x * x + b * x + c;

    // Compute the discriminant in x
    const auto disc = discriminant_in(p, "x");
    
    // Expected result: b^2 - 4*c
    const MvPoly expected = b * b - MvPoly::constant(q(4)) * c;
    
    if (disc && *disc == expected) {
        // Verification successful
    }
    return 0;
}
```

The resultant eliminates the variable: for $a(x) = x^2 - \alpha$ and $b(x) = x^2 - \beta$, the resultant with respect to $x$ is $(\alpha - \beta)^2$:

```cpp
// Build a(x) = x^2 - a, b(x) = x^2 - b
const MvPoly a_var = MvPoly::variable("a");
const MvPoly b_var = MvPoly::variable("b");
const MvPoly x = MvPoly::variable("x");
const MvPoly a = x * x - a_var;
const MvPoly b = x * x - b_var;

// Compute the resultant in x
const auto res = resultant_in(a, b, "x");

// Expected result: (a - b)^2
const MvPoly expected = (a_var - b_var) * (a_var - b_var);

if (res && *res == expected) {
    // Verification successful
}
```

## See also

- [mvpoly.md](mvpoly.md)
- [bigrational.md](bigrational.md)
- [Documentation hub](../Index.md)
