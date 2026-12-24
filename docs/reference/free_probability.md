# `nimblecas.free_probability` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/free_probability/free_probability.cppm`, `src/free_probability/free_probability.cpp`

Free probability: noncrossing partitions, free cumulants, the R- and S-transforms, free convolutions and the
formula of Ito for free Brownian motion, exact over Q.

A law is given by its moments m_1, m_2, .., m_n. The moment m_0 = 1 is left out. Results are as long as the shorter
argument. The functions are identities between formal series. They do not check that the numbers are the moments of a
measure.

## The model

`MomentList` is a vector of rationals, one for each moment. `SetPartition` is a vector of blocks, each a vector of
points, in the order of their first elements. `FreeIto` holds `noise`, the free difference quotient of a polynomial
as a map from index pairs to rationals, and `drift`, a rational polynomial.

## Functions

### Noncrossing partitions

| Function | Result |
|---|---|
| `noncrossing_partitions` | the noncrossing partitions of 0 .. n - 1, as many as the Catalan number |
| `kreweras_complement` | the largest noncrossing partition of the points 0', 1', .. that crosses no block |

### Cumulants and transforms

| Function | Result |
|---|---|
| `free_cumulants` | the free cumulants k_n of the moments |
| `moments_from_free_cumulants` | the moments of the free cumulants |
| `r_transform` | R(z) = k_1 + k_2 z + .., one coefficient for each moment |
| `free_s_transform` | S(z) = (1 + z) / z times the inverse series of m_1 z + m_2 z^2 + .. |
| `moments_from_free_s_transform` | the moments of the coefficients of S |

### Laws

| Function | Result |
|---|---|
| `semicircle_moments` | the moments of the semicircle law, that of free Brownian motion at the time `variance` |
| `free_poisson_moments` | the free Poisson law (Marchenko and Pastur), free cumulants rate * jump^n |
| `free_additive_convolution` | the moments of a + b for free a and b |
| `free_multiplicative_convolution` | the moments of a^(1/2) b a^(1/2) for positive a, for free a and b |
| `free_convolution_power` | the law with the free cumulants t k_n, for t >= 1 |

### Free stochastic calculus

| Function | Result |
|---|---|
| `free_ito_formula` | the formula of Ito for X_t = X_0 + S_t, with a free Brownian motion S |

`free_ito_formula` gives dp(X) = sum of c_ij X^i dS X^j + drift(X) dt. The drift is the sum of p_n (n - 1 - j) m_j
X^(n - 2 - j) over j, with the moments m_j of X at that time. This holds because dS a dS = trace(a) dt.

## Signatures

Declarations as in `src/free_probability/free_probability.cppm`, without their comments.

```cpp
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.bigratpoly;

Result<std::vector<SetPartition>> noncrossing_partitions(std::size_t n);
Result<SetPartition> kreweras_complement(const SetPartition& partition);
Result<MomentList> free_cumulants(std::span<const BigRational> moments);
Result<MomentList> moments_from_free_cumulants(std::span<const BigRational> cumulants);
Result<BigPowerSeries> r_transform(std::span<const BigRational> moments);
Result<MomentList> free_s_transform(std::span<const BigRational> moments);
Result<MomentList> moments_from_free_s_transform(std::span<const BigRational> coefficients);
Result<MomentList> semicircle_moments(const BigRational& mean, const BigRational& variance, std::size_t n);
Result<MomentList> free_poisson_moments(const BigRational& rate, const BigRational& jump, std::size_t n);
Result<MomentList> free_additive_convolution(std::span<const BigRational> a, std::span<const BigRational> b);
Result<MomentList> free_multiplicative_convolution(std::span<const BigRational> a, std::span<const BigRational> b);
Result<MomentList> free_convolution_power(std::span<const BigRational> moments, const BigRational& t);
Result<FreeIto> free_ito_formula(const BigRationalPoly& p, std::span<const BigRational> moments);
```

## Limits

- `not_implemented` for more than 64 moments, and for a polynomial of degree above 64.
- `noncrossing_partitions` returns `not_implemented` for n above 12.
- `kreweras_complement` returns `not_implemented` for more than 1000 points.
- `r_transform` with a single moment is `not_implemented`.
- For the product with a mean 0 of a or b, `free_multiplicative_convolution` takes only the first 12 moments.
  Asking for more is `not_implemented`.
- The moments are not checked to be the moments of a measure.

## Errors

| Error | When |
|---|---|
| `domain_error` | no moment |
| `domain_error` | a block list that is not a noncrossing partition of 0 .. n - 1 (`kreweras_complement`) |
| `domain_error` | blocks not in increasing order (`kreweras_complement`) |
| `domain_error` | fewer than degree - 2 moments (`free_ito_formula`) |
| `domain_error` | a negative variance or rate (`semicircle_moments`, `free_poisson_moments`) |
| `undefined_value` | a mean 0 in `free_s_transform`; a first coefficient 0 in `moments_from_free_s_transform` |
| `not_implemented` | see Limits |

## Example

From `tests/free_probability_tests.cpp`, in `convolutions`: the free additive convolution of two copies of the law
with moments 0, 1, 0, 1, 0, 1, 0, 1 gives the moments of the sum. The helper `list` builds a `MomentList` from integers.

```cpp
auto n(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto list(std::initializer_list<std::int64_t> values) -> MomentList {
    MomentList out;
    std::ranges::transform(values, std::back_inserter(out), n);
    return out;
}

const auto coin = list({0, 1, 0, 1, 0, 1, 0, 1});
t.expect(free_additive_convolution(coin, coin) == list({0, 2, 0, 6, 0, 20, 0, 70}), "two free coins: the arcsine law, C(2 n, n)");
```

The moments that come out are 0, 2, 0, 6, 0, 20, 0, 70, which are the moments of the arcsine law. (Indentation is removed.)
