# `nimblecas.malliavin` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/malliavin/malliavin.cppm`, `src/malliavin/malliavin.cpp`

Malliavin calculus and Wiener chaos for polynomials in the increments of a Brownian motion, exact over Q.

The time axis is cut into intervals of rational lengths d_1 .. d_n, and W_i is the increment of W over interval i.
A functional is a polynomial in W_1 .. W_n, stored by its coefficients in the basis H_p = prod H_(p_i)(W_i, d_i),
where H_k(x, d) = d^(k/2) He_k(x / sqrt d). These products span the chaos of each order, are orthogonal, and H_p is
the multiple integral of Ito of the indicator of a product of intervals. Every operation is algebra on these
coefficients; no approximation is made. A process that is constant in time on each interval is a vector with one
functional for each interval.

## The model

`WienerFunctional` holds the interval lengths and the chaos terms. `ChaosIndex` has one entry for each interval, and
`ChaosTerms` maps indices to nonzero rationals. `StepProcess` is a vector with one functional for each interval.
`ChaosKernel` holds `order` and `values`: a function on the n-th power of the time axis that is constant on products
of intervals. Its arguments are the numbers of the n intervals, counted from 0; a missing argument has the value 0.

## Functions

### Construction

| Function | Result |
|---|---|
| `WienerFunctional::from_chaos` | the functional from its coefficients in the basis H_p |
| `WienerFunctional::from_monomials` | the functional from the coefficients of the monomials prod W_i^p_i |
| `WienerFunctional::wiener_integral` | the integral of h dW for h constant on each interval |

### Members of `WienerFunctional`

| Function | Result |
|---|---|
| `lengths` | the interval lengths |
| `chaos` | the chaos terms |
| `monomials` | the coefficients of the monomials |
| `degree` | the highest chaos; 0 for a constant |
| `chaos_part` | the part in chaos n |
| `add`, `subtract` | the sum and the difference of two functionals on the same intervals |
| `scale` | the product with a rational |
| `multiply` | the ordinary product |
| `wick_multiply` | the Wick product: H_p times H_q is H_(p + q) |
| `mean` | E F |
| `inner_product` | E[F G] |
| `variance` | Var F |
| `conditional_mean` | E[F \| the path up to the end of interval k], for k = 0 .. n |
| `operator==` | equality of the lengths and the terms |

### Multiple integrals

| Function | Result |
|---|---|
| `multiple_wiener_integral` | the multiple integral of Ito I_n(f); it depends only on the symmetric part of f |
| `chaos_kernel` | the symmetric kernel f_n with F = sum of I_n(f_n) |
| `contract_kernels` | the contraction of the last r variables of f with the last r of g |

### Operators

| Function | Result |
|---|---|
| `malliavin_derivative` | D_t F, the derivative of Malliavin, as a step process |
| `skorokhod_integral` | the adjoint of D, with E[F delta(u)] = E[integral of D_t F u_t dt] |
| `malliavin_bracket` | the integral of D_t F D_t G dt |
| `ornstein_uhlenbeck_operator` | L = -delta D; it is -n on chaos n |
| `ornstein_uhlenbeck_inverse` | the inverse of L on F - E F |
| `ornstein_uhlenbeck_semigroup` | exp(t L) with r = exp(-t); it is r^n on chaos n, for any rational r |
| `stein_discrepancy` | Var of <DF, -D L^-1 F> |
| `clark_ocone_integrand` | the integrand of F = E F + integral of E[D_t F \| F_t] dW_t |
| `running_ito_integral` | the Ito integral of a step process |

### White noise

| Function | Result |
|---|---|
| `s_transform` | (S F)(h) = E[F exp(integral of h dW - 1/2 integral of h^2 dt)] |
| `wick_exponential` | exp(integral of h dW - 1/2 integral of h^2 dt), up to chaos `order` |

`stein_discrepancy` gives the bound of Nourdin and Peccati: for E F = 0 and Var F = 1, the distance of the law of F to
the normal law in total variation is at most twice the square root of the result.

`clark_ocone_integrand` gives, for a value at a time t inside interval i, a functional in which W_i and d_i stand for
W_t - W_s and t - s, the increment and the time since the start of the interval.

## Limits

- `not_implemented` for more than 64 intervals, a chaos above 40, or more than 20000 terms.
- The functionals see W only on the grid: they are polynomials in the increments over the intervals.
- `skorokhod_integral` equals the Ito integral for a value on each interval that depends on the earlier intervals
  only. For a value that depends on a later interval, the result is the Skorokhod integral and not an Ito integral.
  This is not checked.
- `stein_discrepancy` returns the number for any F. The distance bound applies only for E F = 0 and Var F = 1, which
  is not checked.

## Errors

| Error | When |
|---|---|
| `domain_error` | no interval, or a length that is not positive (`from_chaos`) |
| `domain_error` | an index of the wrong size, or an index out of range |
| `domain_error` | operands with different intervals |
| `domain_error` | a step process without one value for each interval (`skorokhod_integral`) |
| `domain_error` | a value on an interval that depends on a later one (`running_ito_integral`) |
| `not_implemented` | see Limits |

## Example

From the `expansion` test in `tests/malliavin_tests.cpp`. The helper `polynomial` builds a functional from the coefficients
of the monomials.

```cpp
import nimblecas.bigrational;

auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }
auto lengths(std::initializer_list<std::string_view> texts) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::ranges::transform(texts, std::back_inserter(out), q);
    return out;
}
auto is(const ChaosTerms& got, const std::map<ChaosIndex, std::string_view>& want) -> bool {
    return std::ranges::equal(got, want, [](const auto& a, const auto& b) { return a.first == b.first && a.second == q(b.second); });
}

auto polynomial(std::initializer_list<std::string_view> d, const std::map<ChaosIndex, std::string_view>& terms) -> Result<WienerFunctional> {
    ChaosTerms monomials;
    std::ranges::for_each(terms, [&](const auto& t) { monomials.emplace(t.first, q(t.second)); });
    return WienerFunctional::from_monomials(lengths(d), monomials);
}

const auto fourth = polynomial({"2"}, {{{4}, "1"}});
t.expect(is(fourth.chaos(), {{{0}, "12"}, {{2}, "12"}, {{4}, "1"}}), "W^4 = H_4 + 6 T H_2 + 3 T^2 for T = 2");
t.expect(is(fourth.monomials().value(), {{{4}, "1"}}), "and back");
const auto second = polynomial({"2"}, {{{2}, "1"}});
t.expect(second.multiply(second) == fourth, "the product of W^2 with itself");
t.expect(fourth.mean() == q("12") && fourth.variance() == q("1536"), "E W^4 = 3 T^2, E W^8 = 105 T^4");
```

For W^4 on an interval of length 2, the chaos terms are 12 H_0 + 12 H_2 + H_4. The mean is 12 and the variance is 1536.
