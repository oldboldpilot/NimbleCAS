# `nimblecas.maxsat` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/maxsat/maxsat.cppm`, `src/maxsat/maxsat.cpp`

Weighted partial maximum satisfiability. An instance has hard clauses, which must hold, and soft
clauses with positive integer weights. The cost of an assignment is the total weight of the soft
clauses it violates, and the problem is to satisfy the hard clauses at the least cost.

```cpp
import nimblecas.maxsat;
```

Depends on [`sat`](sat.md) and [`core`](core.md).

## Choosing a solver

| Function | Method | Use it when | Budget |
|---|---|---|---|
| `maxsat_core_guided` | OLL: raises a lower bound from unsatisfiable cores | the optimum violates few clauses | conflicts |
| `maxsat_linear_search` | asks for ever cheaper models, with the cost as a binary adder | a good model early matters | conflicts |
| `maxsat_branch_and_bound` | depth-first search, no SAT solver | the instance is small, or as an independent check | nodes |
| `maxsat_local_search` | stochastic flips | only an upper bound is needed | flips |

The first three are complete. MaxSAT is NP-hard, so each can need time exponential in the number of
variables; the budget bounds it.

## Results

`MaxSatResult` has a `verdict`, a `model`, its `cost` and a `lower_bound`.

| Verdict | Meaning |
|---|---|
| `optimal` | `model` costs `cost`, and nothing costs less. |
| `infeasible` | The hard clauses cannot all hold. |
| `feasible` | The budget is spent. The optimum lies in `[lower_bound, cost]`. |
| `unknown` | The budget is spent and no model was found. The optimum, if any, is at least `lower_bound`. |

Every model is checked against the instance before it is returned.

## Instance types

| Name | Meaning |
|---|---|
| `MaxSatInstance` | `num_vars`, `hard` (clauses that must hold) and `soft` (a list of `SoftClause`). Literals are +v and -v for variable v in 1 to `num_vars`. |
| `SoftClause` | `literals` (empty means the clause is always violated) and `weight` (positive). |

## Other functions

| Function | Meaning |
|---|---|
| `maxsat_cost(instance, model)` | The cost of a model. |
| `parse_wcnf(text)` | Reads DIMACS WCNF: the current format (`h` for hard) and the older one (`p wcnf`). One clause on each line. |
| `to_wcnf(instance)` | Writes the older format, which records the number of variables. |

## Errors

| Error | When |
|---|---|
| `domain_error` | No variables, a literal that is 0 or out of range, a weight that is not positive; for `maxsat_cost` also a model of the wrong size or one that breaks a hard clause. |
| `overflow` | The soft weights do not add up in `int64`; for `to_wcnf` also when the top weight does not fit. |
| `syntax_error` | `parse_wcnf`: the text is not WCNF, or contradicts its header. |

## Limits

- Weights are integers. Scale rational weights first.
- The core-guided solver builds a counter of size n^2 for a core of n clauses, and does not
  minimise cores.
- The clauses that the SAT solver learns are never deleted, so memory grows with the budget.

## Example

```cpp
// A star: take the centre (cost 10) or all three leaves (2 + 3 + 4).
const MaxSatInstance star{4, {{1, 2}, {1, 3}, {1, 4}}, {{{-1}, 10}, {{-2}, 2}, {{-3}, 3}, {{-4}, 4}}};
maxsat_core_guided(star, 1'000'000)->cost;  // 9
```

## Tests

`tests/maxsat_tests.cpp` has optima known by hand or by counting: pigeonhole instances, and the
vertex cover of the Petersen graph. `tests/fuzz/maxsat_fuzz.cpp` compares every solver with an
exhaustive search on up to 9 variables, with and without a tight budget.
