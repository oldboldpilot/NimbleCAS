# nimblecas.matsubara_sums

Exact symbolic sums over the frequencies of Matsubara. The functions are in `nimblecas::green`.

## Convention

Units with hbar = k_B = 1. The Matsubara frequencies are i w_n = (2 n + 1) pi T i for fermions and 2 n pi T i for bosons, the same as in nimblecas.spectral_green.

The method uses residues: T times the sum over all n of exp(i w_n 0+) R(i w_n), where R is the sum of the poles, is computed as a sum over the residues of the summand times 1 / (exp(z / T) - 1) for bosons or 1 / (exp(z / T) + 1) for fermions. The factor exp(i w_n 0+) matters only when R falls like 1 / z: 1 / (z - e) gives 1 / (exp(e / T) + 1) for fermions and -1 / (exp(e / T) - 1) for bosons.

Parameters are generic: a pole at one of the frequencies, where the sum does not exist, is not found.

### Sums

| Name | Purpose |
| :--- | :--- |
| `SymbolicPole` | weight / (z - energy)^order. Members `energy`, `weight` (1 by default) and `order` (1 to 12, 1 by default). |
| `matsubara_sum_exact` | T times the sum over all n of exp(i w_n 0+) R(i w_n), where R is the sum of the poles, computed exactly as a symbolic expression. |
| `matsubara_time_exact` | T times the sum of exp(-i w_n tau) R(i w_n) for 0 < tau < 1 / T, computed exactly as a symbolic expression. |

## Signatures

The declarations from `src/matsubara_sums/matsubara_sums.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
struct SymbolicPole {
    Expr energy;
    Expr weight = Expr::integer(1);
    int order = 1;
};
auto matsubara_sum_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature) -> Result<Expr>;
auto matsubara_time_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature, const Expr& tau) -> Result<Expr>;
```

## Limits

- Pole order is 1 to 12.
- A pole at one of the frequencies is not found: the result is then wrong, and has a denominator that is 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Temperature is 0 (no temperature). Pole order outside 1 to 12. |

## Example

The check below is from `known` in `tests/matsubara_sums_tests.cpp`. It checks that two poles at +-E with weights -+1 / (2 E) give tanh(E / 2 T) / (2 E) for fermions and coth for bosons, by evaluating the symbolic result at E = 1.3, T = 0.6.

```cpp
import nimblecas.symbolic;

const Expr e = name("E");
const Expr one = Expr::integer(1);
const Expr two = Expr::integer(2);

auto name(std::string text) -> Expr { return Expr::symbol(std::move(text)); }

const std::vector<SymbolicPole> pair{{.energy = e, .weight = -(one / (two * e))}, {.energy = -e, .weight = one / (two * e)}};
t.expect(near(matsubara_sum_exact(pair, fermi, name("T")), std::tanh(1.3 / 1.2) / 2.6) && near(matsubara_sum_exact(pair, bose, name("T")), 1 / std::tanh(1.3 / 1.2) / 2.6), "tanh and coth");
```

## See also

- [spectral_green.md](spectral_green.md)
- [Documentation hub](../Index.md)
