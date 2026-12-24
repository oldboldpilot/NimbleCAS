# `nimblecas.quantum_stochastic` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/quantum_stochastic/quantum_stochastic.cppm`, `src/quantum_stochastic/quantum_stochastic.cpp`

Quantum stochastic calculus of Hudson and Parthasarathy: the Ito table, unitary equations, and the generators of the
open systems they describe, exact over Q(i).

The noise acts on the Fock space of n channels in the vacuum state. Its differentials are numbered by a row a and a
column b from 0 to n: (0, 0) is dt, (i, 0) is the creation dA_i^+, (0, i) the annihilation dA_i, and (i, j) the
exchange dL_ij. The table is dN_ab dN_cd = dN_ad when b = c and b > 0, and 0 otherwise. So dA dA^+ = dt,
dL dA^+ = dA^+, dA dL = dA and dL dL = dL.

## The model

`QuantumDifferential` is the sum of F_ab dN_ab. Its `coefficients` are a square block of square complex matrices of
one size, with n + 1 rows. The first row and column belong to the time. The type is `OperatorBlock`, a vector of rows of `ComplexMatrix`.

`OpenSystem` holds the `scattering` S, a block of n rows of operators that is unitary as one matrix; the `coupling`
L, one operator for each channel; and the `hamiltonian` H, with H = H^+. The channels may be none.

## Functions

### The calculus

| Function | Result |
|---|---|
| `quantum_ito_product` | the product of two differentials by the table |
| `quantum_adjoint` | the adjoint, with (F^+)_ab = (F_ba)^+ |
| `isometry_defect` | the coefficients of d(U^+ U) for dU = (sum of F_ab dN_ab) U |
| `coisometry_defect` | the coefficients of d(U U^+) at U unitary |
| `is_unitary_equation` | whether both defects are 0, so that U stays unitary |

The isometry defect is F + F^+ + F^+ F, and the coisometry defect is F + F^+ + F F^+. Both are 0 exactly when U stays
unitary.

### Systems

| Function | Result |
|---|---|
| `unitary_equation` | the equation of the system (see below) |
| `open_system` | the system of a unitary equation |
| `series_connection` | the output of the first system is the input of the second (the product of Gough and James) |

### Flows and generators

| Function | Result |
|---|---|
| `quantum_flow` | the differential of j_t(X) = U^+ (X on the system) U, with T = X F + F^+ X + F^+ X F |
| `heisenberg_generator` | G(X) = i [H, X] + sum of L^+ X L - 1/2 (L^+ L X + X L^+ L) |
| `master_equation` | the dual on states: -i [H, r] + sum of L r L^+ - 1/2 (L^+ L r + r L^+ L) |

`unitary_equation` has F_ij = S_ij - 1 for i = j, F_i0 = L_i, F_0j = - sum of L_i^+ S_ij, and
F_00 = -iH - 1/2 sum of L_i^+ L_i.

`heisenberg_generator` is the generator of the mean in the vacuum: d/dt E j_t(X) = E j_t(G(X)). It is the one of
Lindblad. It does not depend on the scattering.

## Signatures

Declarations as in `src/quantum_stochastic/quantum_stochastic.cppm`, without their comments.

```cpp
import nimblecas.cmatrix;

struct QuantumDifferential {
    OperatorBlock coefficients;
};
struct OpenSystem {
    OperatorBlock scattering;
    std::vector<ComplexMatrix> coupling;
    ComplexMatrix hamiltonian;
};
Result<QuantumDifferential> quantum_ito_product(const QuantumDifferential& f, const QuantumDifferential& g);
Result<QuantumDifferential> quantum_adjoint(const QuantumDifferential& f);
Result<QuantumDifferential> isometry_defect(const QuantumDifferential& f);
Result<QuantumDifferential> coisometry_defect(const QuantumDifferential& f);
Result<bool> is_unitary_equation(const QuantumDifferential& f);
Result<QuantumDifferential> unitary_equation(const OpenSystem& system);
Result<OpenSystem> open_system(const QuantumDifferential& f);
Result<OpenSystem> series_connection(const OpenSystem& first, const OpenSystem& second);
Result<QuantumDifferential> quantum_flow(const QuantumDifferential& f, const ComplexMatrix& x);
Result<ComplexMatrix> heisenberg_generator(const OpenSystem& system, const ComplexMatrix& x);
Result<ComplexMatrix> master_equation(const OpenSystem& system, const ComplexMatrix& state);
```

## Limits

- Entries are rationals of 64 bits, so results may overflow.
- The operators of a system must be of one size, and the channels may be none.

## Errors

| Error | When |
|---|---|
| `domain_error` | matrices whose sizes do not fit |
| `domain_error` | an H that is not equal to its adjoint, or an S that is not unitary (`unitary_equation`) |
| `domain_error` | another equation (`open_system`) |
| `overflow` | results that do not fit the 64-bit rationals |

## Example

From `tests/quantum_stochastic_tests.cpp`, in `systems`: the equation of a two-level atom that decays into the field at
rate 1. Its Hamiltonian is diag(3, 0) and its coupling is L = [[0, 0], [1, 0]]. The helpers `c`, `m` and `atom` build the
numbers, the matrices and the system. (Indentation is removed.)

```cpp
import nimblecas.complex;
import nimblecas.ratpoly.rational;

auto c(std::int64_t re, std::int64_t im = 0, std::int64_t d = 1) -> Complex { return Complex::make(Rational::make(re, d).value(), Rational::make(im, d).value()); }
auto m(std::vector<std::vector<Complex>> rows) -> ComplexMatrix { return ComplexMatrix::from_rows(std::move(rows)).value(); }
auto atom() -> OpenSystem {
    return {.scattering = {{ComplexMatrix::identity(2)}}, .coupling = {m({{c(0), c(0)}, {c(1), c(0)}})}, .hamiltonian = m({{c(3), c(0)}, {c(0), c(0)}})};
}
const auto f = unitary_equation(atom()).value();
t.expect(f.coefficients.front().front() == m({{c(-1, -6, 2), c(0)}, {c(0), c(0)}}) && f.coefficients.at(1).at(1) == ComplexMatrix::zero(2, 2), "the equation");
```

The check passes: f_00 is diag(-1/2 - 3i, 0), and F_11 is the zero matrix.
