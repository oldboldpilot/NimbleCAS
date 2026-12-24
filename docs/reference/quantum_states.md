# `nimblecas.quantum_states` : Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/quantum_states/quantum_states.cppm`, `src/quantum_states/quantum_states.cpp`

Quantum mechanics in finite dimension, numerically: states as density matrices, channels, entanglement, open
systems, modes of fermions and bosons, and the Dirac equation of a free particle and of the hydrogen atom.
hbar = 1, and entropies are in bits. The symbolic algebra of operators is in `nimblecas.quantum`.

| Group | Functions |
|---|---|
| Matrices | `StateMatrix`, `add`, `multiply`, `tensor_product`, `state_commutator`, `hermitian_spectrum`, `hermitian_function` |
| States | `is_density_matrix`, `pure_state`, `thermal_state`, `expectation`, `purity`, `von_neumann_entropy`, `relative_entropy`, `fidelity`, `trace_distance` |
| Two parts | `partial_trace`, `partial_transpose`, `negativity`, `mutual_information`, `schmidt_coefficients`; for two qubits `concurrence`, `entanglement_of_formation` |
| Channels | `apply_channel`, `choi_matrix`, `depolarizing_channel`, `amplitude_damping_channel`, `phase_damping_channel` |
| Dynamics | `evolve_state`, `lindblad_generator`, `lindblad_evolve`, `lindblad_steady_state` |
| Second quantization | `fermion_annihilation` (Jordan-Wigner), `fermion_quadratic`, `boson_annihilation` |
| Dirac | `dirac_gamma`, `dirac_spinor`, `dirac_hydrogen_level` |

## Conventions

- `fidelity` is the squared one: |<a|b>|^2 for pure states.
- The second index is the fast one in `tensor_product`: state |i, j> has the number i * db + j.
- The mode 0 of `fermion_annihilation` is the highest bit of the number of a state.
- `dirac_spinor` has the norm u-bar u = 2m, and the metric is (+ - - -).

## Limits

- A negativity of 0 proves separability only when da * db <= 6, for example two qubits or a qubit and a qutrit.
- A state is accepted as a density matrix when the largest entry of rho minus its adjoint is at most 1e-9 times
  the largest entry of rho, the trace is within 1e-9 of 1, and no eigenvalue is below -1e-9.
- Eigenvalues come from Jacobi rotations. An off-diagonal entry at most 2.5e-16 times the largest entry is left
  unrotated. After 60 sweeps the call fails with `not_converged`.
- Before a square root or a logarithm is taken, an eigenvalue below 1e-15 is set to 0, and a negative one too. This
  is done in the internal `spectrum_of_state`, which `fidelity`, `concurrence`, `von_neumann_entropy` and
  `relative_entropy` use.
- `fidelity` and `concurrence` do not take square roots of eigenvalues. They take the singular values of a matrix
  by one-sided Jacobi (Hestenes) rotations. A pair of rows is left alone when either row has a squared norm at most
  1e-32 times the sum of all squared norms, or when the overlap of the two rows is at most 1e-15 times the product
  of their norms. After 60 sweeps the call fails with `not_converged`.
- The tests check `fidelity` at 1e-14 and `concurrence` at 1e-12 for the cases in `tests/quantum_states_tests.cpp`.
  The fuzz tests use 1e-6 and 1e-7 on random states. These are test tolerances, not a stated error bound.
- `boson_annihilation` cuts the space off, so [a, a+] = 1 fails in the last state only.
- `lindblad_steady_state` adds a multiple of |1><1| to the matrix of the generator, where |1> is the unit matrix as
  a vector. The sum is regular exactly when the steady state is unique, and one linear solve gives the state. The
  error is about 2e-16 times the condition number of the sum. Where that exceeds 1e-7 the call fails with
  `domain_error`: there is more than one steady state, or rounding cannot tell. The call fails with `not_converged`
  when the result is not a density matrix.
- `lindblad_evolve` takes ceil(b * t) steps, where b is a bound for the norm of the generator and t is the time. Each
  step sums 20 terms of the series. More than 10^6 steps fail with `not_converged`.
- `dirac_hydrogen_level` gives the energy of a Dirac electron in the field of a point charge Z, in units of m c^2,
  without the rest energy. The formula has no recoil term, so the nucleus is taken as fixed (infinite mass), and it
  has no radiative correction such as the Lamb shift.

## Matrix helpers and the spectrum

| Name | Meaning |
|---|---|
| `StateMatrix` | A square complex matrix of dimension at most 512. |
| `StateMatrix::from_matrix(matrix)`, `StateMatrix::matrix()` | From and to the `DenseMatrix` of [`dense_matrix`](dense_matrix.md). `from_matrix` gives `domain_error` for a matrix that is not square or not finite, and `overflow` above dimension 512. |
| `StateMatrix::identity(dimension)` | The identity matrix of that dimension. |
| `StateMatrix::scaled(factor)` | The matrix multiplied by `factor`. |
| `HermitianSpectrum` | `values` (the eigenvalues, as doubles) and `vectors` (the eigenvectors, as the columns of a `StateMatrix`). Returned by `hermitian_spectrum`. |

## Example

Copied from `tests/quantum_states_tests.cpp`, test `matrices`, with the helpers it uses:

```cpp
using cd = std::complex<double>;
constexpr cd i_unit{0.0, 1.0};
auto near(TestContext& t, double got, double want, double absolute, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= absolute, std::format("{}: {}, not {}", what, got, want));
}
auto matrix(const std::vector<std::vector<cd>>& rows) -> StateMatrix { return StateMatrix::from_rows(rows).value(); }
auto same(const StateMatrix& a, const StateMatrix& b) -> double { return add(a, b.scaled(-1)).value().size(); }

const auto y = matrix({{0, -i_unit}, {i_unit, 0}});
const auto s = hermitian_spectrum(y).value();
near(t, s.values.at(0), -1, 1e-15, "Pauli y");
const double r = std::numbers::sqrt2 / 2;
const auto half = hermitian_function(y, [](double e) { return std::polar(1.0, -e * std::numbers::pi / 4); }).value();
near(t, same(half, matrix({{r, -r}, {r, r}})), 0, 1e-15, "a rotation by pi/2");
t.expect(!hermitian_spectrum(matrix({{0, 1}, {0, 0}})), "not Hermitian");
```

The first eigenvalue of the Pauli y matrix (`values.at(0)`) is -1. The matrix function that multiplies each eigenvalue e by exp(-i e pi / 4) gives a rotation by pi/2. The non-Hermitian matrix is refused.

## Errors

| Error | When |
|---|---|
| `domain_error` | a matrix that is not Hermitian, not a state, or not of the size asked for; operators that are not a channel (the sum of K+ K differs from 1 by more than 1e-9 in an entry); a probability outside [0, 1]; a temperature that is not positive; an infinite relative entropy; a Lindblad system with more than one steady state, or too close to that to tell; a mass that is not positive; Z alpha >= k; a gamma index other than 0, 1, 2, 3 or 5 |
| `overflow` | a dimension above 512 in `from_rows`, `outer`, `tensor_product` or `boson_annihilation`; a channel whose dimension n has n * n above 512 in `choi_matrix`; more than 9 fermion modes; a steady state above dimension 16 |
| `not_converged` | more than 10^6 steps in `lindblad_evolve`; more than 60 Jacobi sweeps in `hermitian_spectrum` or in the internal `singular_values`; a steady state whose kernel vector has trace below 1e-9, or that is not a density matrix |

## Verification

`tests/quantum_states_tests.cpp` has values derived by hand for textbook states. The fuzz laws are the inequalities
of Fuchs and van de Graaf, Pinsker and Verstraete, invariance under unitary maps, the semigroup property, the
anticommutation relations and the sum over spins.
