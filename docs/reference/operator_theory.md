# `nimblecas.operator_theory` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/operator_theory/operator_theory.cppm`, `src/operator_theory/exact.cpp`, `src/operator_theory/numerical.cpp`

Operator theory: generation of semigroups and resolvents, spectra of standard operators, product formulae,
fractional powers, cosine families, the Fredholm index, the numerical range and functional calculus. Every
answer is one of three kinds, kept apart. An **exact** answer is over the rationals: a `true` or a number is a
theorem about the given operator, because each hypothesis was checked in Q. A **catalogue** answer states known
theorems about named differential operators, and their formulas are proved by substitution. A **numerical**
answer is in double precision and is evidence, not proof. The semigroup of a matrix, its resolvent and
dissipativity in the 2-norm are in `nimblecas.semigroup`.

| Group | Name | What it is |
|---|---|---|
| Generation (exact) | `OperatorNorm` | The 1-, 2- and infinity-norms |
| Generation (exact) | `logarithmic_norm` | mu(A), the least w with \|exp(tA)\| <= exp(wt) |
| Generation (exact) | `is_quasi_contraction_generator` | Lumer and Phillips: is \|exp(tA)\| <= exp(omega t)? |
| Generation (exact) | `hille_yosida_constant` | (lambda - omega)^n \|R(lambda, A)^n\|, the Hille-Yosida test |
| Generation (exact) | `yosida_approximation` | The Yosida approximation lambda A R(lambda, A) |
| Generation (exact) | `exponential_formula` | Hille's formula (I - (t/n) A)^-n, the implicit Euler method |
| Generation (exact) | `resolvent_gap` | \|R(lambda, A) - R(lambda, B)\|, the quantity of Trotter and Kato |
| Normal operators (exact) | `SymbolDomain` | Naturals, integers or reals: the domain of the symbol |
| Normal operators (exact) | `OperatorSymbol` | Real and imaginary parts re and im of a(k) |
| Normal operators (exact) | `symbol_of_operator` | Symbol of a constant-coefficient operator; d/dx becomes i k |
| Normal operators (exact) | `GenerationReport` | Flags: generates, contraction, group, analytic, cosine, and others |
| Normal operators (exact) | `classify_symbol` | Decides the flags of a `GenerationReport` from the values of a |
| Catalogue | `StandardOperator` | The named differential operators of the catalogue |
| Catalogue | `SpectrumShape` | Shape of the spectrum stated for an entry |
| Catalogue | `BoundaryPoint` | A boundary condition: the endpoint and the derivative that vanishes |
| Catalogue | `OperatorFacts` | Coefficients, conditions, eigenvalues, eigenfunctions, kernels, generation |
| Catalogue | `standard_operator` | The facts stated for a catalogue entry |
| Catalogue | `verify_standard_operator` | Proves the formulas of an entry by substitution: `Proof::yes` or `undecided` |
| Fredholm (exact) | `FredholmData` | Fredholm flag, kernel, cokernel and index of an operator |
| Fredholm (exact) | `fredholm_data` | Kernel, cokernel and index of a matrix |
| Fredholm (exact) | `toeplitz_fredholm` | Fredholm data of a Toeplitz operator whose symbol is a Laurent polynomial |
| Integral operators (numerical) | `IntegralKernel` | The kernel k(x, y) as a function of two doubles |
| Integral operators (numerical) | `NumericalValue` | A value and its `change`, the evidence of the error |
| Integral operators (numerical) | `fredholm_determinant` | det(1 - zK) by a Gauss rule of n nodes |
| Integral operators (numerical) | `integral_operator_eigenvalues` | Eigenvalues of the discretized operator, largest modulus first |
| Product formulae (numerical) | `ProductFormula` | Value, `error_bound` on the 1-norm of the error, and order |
| Product formulae (numerical) | `lie_trotter_product` | (exp(tA/n) exp(tB/n))^n with an error bound |
| Product formulae (numerical) | `strang_product` | Symmetric splitting, error of order n^-2 |
| Product formulae (numerical) | `OperatorFamily` | A function of h giving the operator F(h) |
| Product formulae (numerical) | `chernoff_product` | F(t/n)^n, which tends to exp(tA) under Chernoff's conditions |
| Product formulae (numerical) | `chernoff_defect` | \|(F(h) - 1)/h - A\| for one h |
| Product formulae (numerical) | `semigroup_perturbation_bound` | Bound on \|exp(t(A + E)) - exp(tA)\| |
| Functions (numerical) | `fractional_power` | The principal power A^alpha for \|alpha\| <= 64 |
| Functions (numerical) | `subordinate_semigroup` | exp(-t A^alpha), the subordinated semigroup of Bochner |
| Functions (numerical) | `CosineFamily` | The cosine and sine solution operators |
| Functions (numerical) | `cosine_family` | Solution operators of u'' = A u |
| Functions (numerical) | `HolomorphicFunction` | A complex function, analytic in the disc |
| Functions (numerical) | `ContourValue` | Value, `change` and the number of eigenvalues inside the circle |
| Functions (numerical) | `dunford_integral` | f(A) by the trapezoidal rule on a circle |
| Functions (numerical) | `riesz_projection` | The projection onto the eigenvalues inside a circle |
| Numerical range (numerical) | `NumericalRangeSample` | An angle, the support in that direction, and an attaining point |
| Numerical range (numerical) | `numerical_range` | Support samples of the numerical range W(A) |
| Numerical range (numerical) | `RadiusEnclosure` | Lower and upper bounds on the numerical radius |
| Numerical range (numerical) | `numerical_radius` | Enclosure of the numerical radius of A |
| Numerical range (numerical) | `sector_angle` | The least theta with W(-A) in the sector \|arg z\| <= theta |

## Limits

- Exact results cover matrices with rational entries and rational polynomials. Their hypotheses are decided in Q,
  so a `true` or a number is a theorem about the operator given. The catalogue is a separate kind: its entries
  state known theorems, and only their formulas are proved.
- Numerical results are evidence and prove nothing. The `error_bound` of `ProductFormula` bounds the
  truncation of the formula and is proved for exact arithmetic; rounding is not in it. A `change` field, as in
  `NumericalValue` and `ContourValue`, is the difference from a coarser computation and is evidence of the error.
- A value of `hille_yosida_constant` above M refutes the bound. Values below M are evidence only.
- `fredholm_determinant` converges fast only for a kernel that is smooth on the whole square. Its node count is
  2 to 200. `integral_operator_eigenvalues` gives only the leading eigenvalues as approximations.
- Size limits stated in the interface: `fredholm_determinant` takes 2 <= n <= 200; `numerical_range` and
  `numerical_radius` take 3 <= n <= 10000; `dunford_integral` and `riesz_projection` take 4 <= n <= 4096;
  `lie_trotter_product` and `strang_product` take 1 <= n <= 1e6; `toeplitz_fredholm` takes \|lowest\| <= 1e6;
  `fractional_power` takes \|alpha\| <= 64; `cosine_family` takes a matrix of at most 256 rows.
- `classify_symbol` returns `not_implemented` when the real roots of re cannot be separated within the limits of
  `nimblecas.roots`.
- Not covered: unbounded operators, other than normal operators given by a polynomial symbol and the catalogue
  entries.
- The spectrum statements of the catalogue are cited theorems. The code does not check them. `verify_standard_operator`
  does not check the spectrum, decay at infinity or completeness. The entry `backward_heat` has no formulas, so
  its verification returns `Proof::undecided`.

## Errors

Errors are returned as a `MathError` in a `Result`. The table lists the cases named in the interface comments;
each function's comment gives its exact conditions.

| Error | Where it is returned |
|---|---|
| `domain_error` | `logarithmic_norm` (A not square or empty); `hille_yosida_constant` (lambda <= omega, or lambda an eigenvalue); `exponential_formula` (t < 0, n < 1, or n/t an eigenvalue); `fractional_power` (an eigenvalue on (-oo, 0]); `dunford_integral` and `riesz_projection` (an eigenvalue within 1e-6 of the radius of the circle); `sector_angle` (-(A + A*) not positive definite to rounding) |
| `not_implemented` | `logarithmic_norm` and `hille_yosida_constant` with `OperatorNorm::two`; `classify_symbol` when the real roots of re cannot be separated |
| `overflow` | `lie_trotter_product` (a factor or the bound leaves double); `cosine_family` (exp(\|t\| sqrt\|A\|) leaves double) |

## Example

The tests build matrices with helpers `matrix` and `q`, which make a `Matrix` from rationals. From
`tests/operator_theory_tests.cpp`, in the `generation` test:

```cpp
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

auto matrix(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }

auto q(std::int64_t a, std::int64_t b = 1) -> Rational { return Rational::make(a, b).value_or(Rational::from_int(-987654321)); }

const Matrix a = matrix({{q(-3), q(1)}, {q(-4), q(-1)}});
t.expect(logarithmic_norm(a, OperatorNorm::infinity) == q(3), "rows: max(-3 + 1, -1 + 4)");
t.expect(logarithmic_norm(a, OperatorNorm::two) == std::unexpected(MathError::not_implemented), "irrational");
```

The logarithmic norm of this matrix in the infinity-norm comes out as 3, and in the 2-norm it is refused as `not_implemented`.

## Verification

`tests/operator_theory_tests.cpp` compares with hand derivations given at each check. The exponential and the
determinants of integral operators are compared with mpmath at 30 digits. One eigenvalue is checked against the
known value 4/pi^2 for the kernel min(x, y).

`tests/fuzz/operator_theory_fuzz.cpp` checks the defining inequalities and identities instead. A generation verdict
is compared with the norm of the exponential, and a Hille-Yosida value with the resolvent. Error bounds are compared
with the error. Symbol verdicts are compared with sampled values. The index of a Toeplitz operator is compared with
the winding number of its symbol. The catalogue entries are compared with their substitution checks, and the
numerical range with its boundary and radius. Non-finite inputs must not produce NaN.
