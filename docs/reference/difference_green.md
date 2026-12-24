# nimblecas.difference_green

Green functions of linear difference equations, exactly. The functions are in `nimblecas::green`.

## Convention

(L u)(n) = c_0(n) u(n) + c_1(n) u(n + 1) + .. + c_m(n) u(n + m) for n = 0, .., rows - 1, and L G(., s) = 1 for n = s and 0 else. The unknowns are u(0), .., u(rows + m - 1), and m conditions determine them. The second difference at the middle, u(n) - 2 u(n + 1) + u(n + 2), belongs to the row n: a book that writes it as the row n + 1 has the source one further.

### Problem definition

| Name | Purpose |
| :--- | :--- |
| `DifferenceProblem` | Structure with the operator L and boundary conditions. |
| `DifferenceProblem::order` | m, the number of steps forward in the operator, 1 to 16. |
| `DifferenceProblem::rows` | [n][k] = c_k(n), m + 1 entries each, and at least one row. |
| `DifferenceProblem::conditions` | m conditions: the sum of weight u(index) = value. |
| `constant_difference` | Build a problem with constant coefficients on so many rows, with boundary values given at the first `left` unknowns and at the last m - left ones, from the first to the last. |

### Green functions

| Name | Purpose |
| :--- | :--- |
| `DifferenceGreen` | Structure with the Green function and responses to unit conditions. |
| `DifferenceGreen::green` | [n][s] with all conditions 0, the response to a unit source at row s. |
| `DifferenceGreen::responses` | [n][j]: L u = 0, the condition j is 1 and the others are 0. |
| `difference_green` | Compute the Green function and responses for a problem. |

### Solutions and impulse response

| Name | Purpose |
| :--- | :--- |
| `solve_difference` | u for L u = f, one entry for each row, and the values of the conditions. |
| `difference_impulse` | For constant coefficients without an end on the right: the solution h with L h = 1 at n = 0 and 0 after it, and h(0) = .. = h(m - 1) = 0, in closed form. The result is b(n) = h(n + 1), so that the causal Green function is G(n, s) = b(n - s - 1) for n > s and 0 for n <= s. |

## Signatures

The declarations from `src/difference_green/difference_green.cppm`, in the namespace `nimblecas::green`.

```cpp
struct DifferenceProblem {
    std::size_t order = 2;
    std::vector<std::vector<BigRational>> rows;
    std::vector<std::vector<std::pair<std::size_t, BigRational>>> conditions;
};
auto constant_difference(std::vector<BigRational> coefficients, std::size_t rows, std::size_t left) -> Result<DifferenceProblem>;

struct DifferenceGreen {
    std::vector<std::vector<BigRational>> green;
    std::vector<std::vector<BigRational>> responses;
};
auto difference_green(const DifferenceProblem& problem) -> Result<DifferenceGreen>;
auto solve_difference(const DifferenceProblem& problem, const std::vector<BigRational>& f, const std::vector<BigRational>& values) -> Result<std::vector<BigRational>>;

auto difference_impulse(const std::vector<BigRational>& coefficients) -> Result<ClosedForm>;
```

## Limits

- Order m: 1 to 16.
- not_implemented above 256 unknowns.
- For `difference_impulse`: works without an end on the right, and c_m != 0.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Sizes that do not agree, an index that does not exist, conditions that do not determine the solution. For `difference_impulse`: c_m = 0. |
| `not_implemented` | More than 256 unknowns. `difference_impulse`: what `solve_linear_recurrence` of nimblecas.rsolve cannot do. |

## Example

The check "a load" of the test `second difference` in `tests/difference_green_tests.cpp`:

```cpp
const auto problem = constant_difference(row({1, -2, 1}), 4, 1);
t.expect(problem.and_then([](const DifferenceProblem& p) { return solve_difference(p, row({1, 1, 1, 1}), row({1, 6})); }) == row({1, 0, 0, 1, 3, 6}), "a load");
```

## See also

- [rsolve.md](rsolve.md)
- [recurrence.md](recurrence.md)
- [exact_green.md](exact_green.md)
- [Documentation hub](../Index.md)
