# `nimblecas.rough_paths` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/rough_paths/rough_paths.cppm`, `src/rough_paths/rough_paths.cpp`

Rough paths: the truncated tensor algebra, signatures and log-signatures of piecewise linear paths, exact over Q,
and rough differential equations by the log-ODE method.

The letters 0 .. d - 1 are the coordinates of the path X. The signature has, for the word i_1 .. i_n, the iterated
integral of dX_(i_1)(t_1) .. dX_(i_n)(t_n) over 0 < t_1 < .. < t_n < T. Everything is truncated: an element of depth
N knows the words of length 0 .. N. The signature and the log-signature of a path through given points are exact
over Q; the differential equation solver is numerical.

## The model

`TensorSeries` is an element of the truncated tensor algebra over Q^d, with concatenation of words as the product. It
holds its `dimension`, its `depth` and its `terms`, a map from words (`LetterWord`, a vector of letters) to nonzero
rationals (`WordSum`). A word that is not stored has the coefficient 0.

`RoughEquation` holds the variable names and the vector fields, one field for each letter. `RoughSolution` holds
the end value and the `difference`. `LogOdeOptions` holds `depth` (default 3) and `window` (default 1).

## Functions

### Series

| Function | Result |
|---|---|
| `TensorSeries::make` | the series with the given terms |
| `TensorSeries::unit` | the series 1 |
| `dimension`, `depth`, `terms` | the size of the algebra, its depth, and the stored terms |
| `coefficient` | the coefficient of a word |
| `add`, `subtract`, `multiply`, `scale` | the algebra operations |
| `exponential` | the exponential; the coefficient of the empty word must be 0 |
| `logarithm` | the logarithm; the coefficient of the empty word must be 1 |
| `inverse` | the inverse; the coefficient of the empty word must not be 0 |
| `operator==` | equality of the stored terms |

### Signatures

| Function | Result |
|---|---|
| `path_signature` | the signature of the path that joins the points by straight lines |
| `expected_brownian_signature` | E of the signature of Brownian motion on [0, t], Stratonovich integrals, for t >= 0 |
| `shuffle_product` | the sum over the shuffles of two words, with multiplicity |
| `is_group_like` | whether the identities of a signature hold up to the depth |

### The free Lie algebra

| Function | Result |
|---|---|
| `lyndon_basis` | the words of Lyndon of length 1 .. depth, in lexicographic order |
| `lyndon_bracket` | the basis element of a word of Lyndon |
| `lyndon_coordinates` | the coordinates of a Lie element in this basis |
| `from_lyndon_coordinates` | the element with the given coordinates |
| `log_signature` | the coordinates of the logarithm of the signature of a path through the points |

### Rough differential equations

| Function | Result |
|---|---|
| `linear_rde_flow` | the matrix that takes Y_0 to Y_T for dY = sum of A_i Y dX_i, from the signature |
| `log_ode_field` | the vector field of the log-ODE method for a log-signature |
| `solve_rough_equation` | Y at the end of the path through the points, by one step for every `window` segments |

`linear_rde_flow` sums S(i_1 .. i_n) A_(i_n) .. A_(i_1) over the words, up to the words that are left out.

`log_ode_field` takes the bracket of the fields for each Lyndon word, with [V, W] = (dW) V - (dV) W.

`solve_rough_equation` uses depth 2 .. 12. `RoughSolution::difference` is what the last level of the log-signature
contributed. It is an estimate of the error, not a bound.

## Limits

- `not_implemented` for a dimension above 16, a depth above 12, or more than 100000 words of the largest length,
  which is d^N.
- `shuffle_product` returns `not_implemented` when the two words have more than 16 letters.
- `solve_rough_equation` integrates the flow of each field with the relative tolerance 1e-11.
- `difference` estimates the error of the last level; it is not a bound on the error.

## Errors

| Error | When |
|---|---|
| `domain_error` | a dimension of 0; a letter not below the dimension; a word longer than the depth |
| `domain_error` | no point, an empty point, or points of different sizes |
| `domain_error` | operands of different dimension or depth |
| `domain_error` | a constant term that breaks the condition of `exponential`, `logarithm` or `inverse` |
| `domain_error` | a series that is not Lie, or a word that is not of Lyndon |
| `domain_error` | sizes that do not fit in `linear_rde_flow` or `solve_rough_equation` |
| `domain_error` | a window of 0 in `solve_rough_equation`; an expression with another symbol |
| `not_implemented` | see Limits |

A value outside the domain of a field is passed on as the error of the field.

## Example

From the `signatures` test in `tests/rough_paths_tests.cpp`: the path through the points (0, 0), (1, 0), (1, 1) is a corner.
Its log-signature to depth 4 is the Baker, Campbell and Hausdorff series.

```cpp
import nimblecas.bigrational;

auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

auto is(const WordSum& got, const std::map<LetterWord, std::string_view>& want) -> bool {
    return std::ranges::equal(got, want, [](const auto& a, const auto& b) { return a.first == b.first && a.second == q(b.second); });
}

using Points = std::vector<std::vector<BigRational>>;

auto path(std::initializer_list<std::initializer_list<std::string_view>> rows) -> Points {
    Points out;
    for (const auto& row : rows) {
        std::ranges::transform(row, std::back_inserter(out.emplace_back()), q);
    }
    return out;
}

const auto corner = path({{"0", "0"}, {"1", "0"}, {"1", "1"}});
t.expect(is(log_signature(corner, 4).value(),
            {{{0}, "1"}, {{0, 0, 1}, "1/12"}, {{0, 0, 1, 1}, "1/24"}, {{0, 1}, "1/2"}, {{0, 1, 1}, "1/12"}, {{1}, "1"}}),
         "Baker, Campbell and Hausdorff to order 4");
```

The coordinates come out as 1 on [0], 1 on [1], 1/2 on [0, 1], 1/12 on [0, 1, 1], 1/12 on [0, 0, 1] and 1/24 on [0, 0, 1, 1].
