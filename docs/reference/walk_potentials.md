# nimblecas.walk_potentials

Potentials of random walks that come back: the deviation matrix of a finite chain, and the potential kernel of the plane. The functions are in `nimblecas::green`.

## Convention

A walk that comes back for sure visits a point infinitely often, so the sum over n of P^n, the Green function, is infinite. What is left when the infinite part is taken out: the deviation matrix D, the sum of P^n - W with the stationary distribution in each row of W, and the potential kernel a(x), the sum of P^n(0, 0) - P^n(0, x). They obey (1 - P) D = 1 - W and (1 - P) a = -(1 at 0, 0 elsewhere). For walks that end or go away nimblecas.stochastic has absorbing_analysis and markov_resolvent.

### Deviation matrix and Kemeny constant

| Name | Purpose |
| :--- | :--- |
| `deviation_matrix` | The group inverse of 1 - P, exactly: rows with the sum 0, and pi D = 0 for the stationary pi. The mean time from i to j is (D(j, j) - D(i, j)) / pi_j. For a periodic chain the sum is taken in the sense of Cesaro. |
| `kemeny_constant` | The trace of D: the mean time to a state j drawn from pi, the same from every start i (0 for j = i). |

### Plane potential

| Name | Purpose |
| :--- | :--- |
| `PlanePotential` | Rational and irrational parts of a(x) of the simple walk on the square lattice: rational + over_pi / pi, exactly. |
| `PlanePotential::rational` | The rational part of a(x). |
| `PlanePotential::over_pi` | The coefficient of 1 / pi in the irrational part. |
| `PlanePotential::to_double` | Convert to double with rounding: the two parts cancel, and get as many digits as that costs. |
| `square_walk_potential` | a(x) of the simple walk on the square lattice, which goes to each of the four neighbours with the probability 1 / 4: rational + over_pi / pi, exactly. The resistance between two points at the distance x on the grid of resistors 1 is a(x) / 2. |

### Three dimensions

| Name | Purpose |
| :--- | :--- |
| `cubic_return_probability` | In three dimensions the walk goes away: the probability that the simple walk on the cubic lattice ever comes back to its start (Polya). |

## Signatures

The declarations from `src/walk_potentials/walk_potentials.cppm`, in the namespace `nimblecas::green`.

```cpp
auto deviation_matrix(const Matrix& p) -> Result<Matrix>;
auto kemeny_constant(const Matrix& p) -> Result<Rational>;

struct PlanePotential {
    BigRational rational;
    BigRational over_pi;

    [[nodiscard]] auto operator==(const PlanePotential&) const -> bool = default;
    [[nodiscard]] auto to_double() const -> Result<double>;
};
auto square_walk_potential(std::int64_t x, std::int64_t y) -> Result<PlanePotential>;

auto cubic_return_probability() -> Result<double>;
```

## Limits

- `deviation_matrix`: exactly one stationary distribution exists.
- `square_walk_potential`: coordinates of any sign, not implemented beyond 300, where a(x) = 2 / pi log\|x\| + (2 gamma + log 8) / pi with an error of about 1 / \|x\|^2.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `deviation_matrix`, `kemeny_constant`: not exactly one stationary distribution. |
| `overflow` | `deviation_matrix`, `kemeny_constant`: values beyond the numbers of nimblecas.matrix. |
| `not_implemented` | For `square_walk_potential`: coordinates beyond 300. |

## Example

The check "the table of Spitzer" of the test `plane` in `tests/walk_potentials_tests.cpp`:

```cpp
const auto is = [](std::int64_t x, std::int64_t y, BigRational a, BigRational b) { return square_walk_potential(x, y) == PlanePotential{std::move(a), std::move(b)}; };
t.expect(is(0, 0, over(0), over(0)) && is(1, 0, over(1), over(0)) && is(1, 1, over(0), over(4)) && is(2, 0, over(4), over(-8)) && is(2, 1, over(-1), over(8)) && is(2, 2, over(0), over(16, 3)), "the table of Spitzer");
```

## See also

- [stochastic.md](stochastic.md)
- [graph_green.md](graph_green.md)
- [lattice_green.md](lattice_green.md)
- [Documentation hub](../Index.md)
