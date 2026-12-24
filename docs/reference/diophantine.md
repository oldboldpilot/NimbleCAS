# nimblecas.diophantine

Diophantine equations, Dirichlet characters with exact Gauss sums, and lattice reduction, all in
exact arithmetic. Everything is in the namespace `nimblecas::diophantine`.

## Answers

- `Result<std::optional<T>>` is `nullopt` only when it is proved that nothing exists.
- `not_converged` means a bounded search was cut off: undecided, not "no".
- An argument or answer above a limit is `overflow`, quickly and before any work.

## Limits

| What | Limit |
| :--- | :--- |
| Integer matrix for Hermite form and linear systems | 60 by 60, entries below 2^256 |
| Pell `D` and `N` | 10^12; continued fraction period 100000 |
| Binary quadratic coefficients | absolute value 10^4 |
| Sums of squares | n < 10^40 |
| Primitive Pythagorean triples | hypotenuse 10^6 |
| Coin problem | 1000 coins, smallest 2^20, largest 2^40 |
| Cyclotomic order and character modulus | 5000 |
| LLL basis | 30 vectors in dimension 30; `shortest_vector` 10 vectors, 10^6 nodes |

## Results that need reading

- `pell_general(D, N)` gives seeds; every solution is `+-seed * unit^n` for one seed and `n` in Z.
- `solve_binary_quadratic` returns isolated points, parametric lines and parabolas, and the
  hyperbolic families `(seed, unit)` of an indefinite form. `HyperbolicFamilies::at(seed, n)`
  turns one into a point. The seeds of a hyperbolic family are many when the unit has a long
  period modulo `2 a D`; they are not minimal.
- `sum_of_two_squares` may answer `not_converged`: it must factor n, and the budget is small.
  `sum_of_three_squares` and `sum_of_four_squares` look for a prime remainder (Rabin and
  Shallit) and so need no factoring; `sum_of_four_squares` answers `not_converged` if 5000
  trials fail, which has not been seen.
- A `DirichletCharacter` stores the exponent `e` of `chi(a) = zeta_L^e` for each residue, `L`
  the exponent of the unit group. `gauss_sum` is exact in `Z[zeta_m]`, `m = lcm(L, q)`; the cost
  grows with `phi(m)^2`, so moduli with `m` in the thousands take seconds.
- `lll_reduce` uses exact rationals and the Lovasz condition with the given `delta` in
  (1/4, 1]. Dependent rows are a `domain_error`.

## API

| Name | Purpose |
| :--- | :--- |
| `hermite_normal_form`, `solve_linear` | Row Hermite form with transform; all integer solutions of `A x = b` |
| `pell_fundamental`, `pell_negative`, `pell_general` | Pell equations |
| `solve_binary_quadratic`, `ParametricFamily::at`, `HyperbolicFamilies::at` | The general binary quadratic equation |
| `sum_of_two_squares`, `sum_of_three_squares`, `sum_of_four_squares` | Representations |
| `two_squares_count`, `four_squares_count` | `r_2(n)` and `r_4(n)` |
| `primitive_pythagorean_triples`, `pythagorean_parameters` | Pythagorean triples |
| `frobenius_number`, `frobenius_gaps`, `coin_representation` | The coin problem |
| `cyclotomic_polynomial`, `cyclotomic_reduce`, `cyclotomic_add`, `cyclotomic_multiply`, `cyclotomic_conjugate` | `Z[zeta_m]` |
| `dirichlet_character`, `character_value`, `character_order`, `character_conductor`, `gauss_sum` | Dirichlet characters |
| `lll_reduce`, `is_lll_reduced`, `shortest_vector` | Lattices |

## Types

| Name | Meaning |
| :--- | :--- |
| `IntegerPoint` | An integer point `x`, `y`. `pell_fundamental` and `pell_negative` return one. |
| `HermiteForm` | `form` (the row Hermite form), `transform` (the unimodular matrix that gives it) and `rank`. |
| `LinearSolution` | `particular` (one integer solution of `A x = b`) and `kernel` (one integer vector per row, spanning the solutions of `A x = 0`). `solve_linear` returns `nullopt` when there is no integer solution. |
| `PellSolutions` | `unit` (the fundamental solution) and `seeds` (the seeds of `pell_general`; each solution is plus or minus a seed times the unit to a power n). |
| `QuadraticSolutions` | `points` (isolated points), `families` (parametric lines and parabolas) and `hyperbolic` (the hyperbolic families, if any). The solution set is their union. `every_pair` is set when every pair of integers is a solution. All empty means there is no solution. |
| `PythagoreanTriple` | `a`, `b` and `c`, with a^2 + b^2 = c^2. |
| `PythagoreanParameters` | `m`, `n` and `k`: a = k (m^2 - n^2), b = 2 k m n, c = k (m^2 + n^2), or a and b exchanged. `pythagorean_parameters(a, b, c)` returns `nullopt` when (a, b, c) is not a triple of this form. Overflow if the parameters do not fit. |
| `CyclotomicInteger` | An element of Z[zeta_m]: `order` (m) and `coefficients`. `cyclotomic_reduce(order, values)` is the sum of values[k] zeta_m^k over all k. `cyclotomic_add` and `cyclotomic_multiply` need the same order, else a domain error. `cyclotomic_conjugate` is also a `Result`. |

## Example

```cpp
import nimblecas.bigint;

const auto u = diophantine::pell_fundamental(BigInt::from_i64(61));  // 1766319049, 226153980
const auto four = diophantine::sum_of_four_squares(BigInt::from_i64(1000));
const auto n = diophantine::frobenius_number({6, 9, 20});            // 43
```

## See also

- [`nimblecas.integers`](integers.md)
- [Documentation hub](../Index.md)
