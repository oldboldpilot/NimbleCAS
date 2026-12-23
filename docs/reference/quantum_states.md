# `nimblecas.quantum_states` — Reference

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

- A negativity of 0 proves that a state is separable only for two qubits or a qubit and a qutrit.
- Eigenvalues of a state below 1e-9 are noise. Quantities with a square root of them, such as the fidelity and
  the concurrence, have an error up to about 1e-8.
- `boson_annihilation` cuts the space off, so [a, a+] = 1 fails in the last state.
- `lindblad_steady_state` refuses a system with more than one steady state, and one that it cannot tell from it.
- `lindblad_evolve` takes steps proportional to the norm of the generator: a stiff system is slow.
- `dirac_hydrogen_level` is for a point nucleus of infinite mass, without the Lamb shift.

## Errors

| Error | When |
|---|---|
| `domain_error` | a matrix that is not Hermitian, not a state or not of the right size; operators that are not a channel; an infinite relative entropy; Z alpha >= k |
| `overflow` | a dimension above 512, more than 9 fermion modes, a steady state above dimension 16 |
| `not_converged` | more than 10^6 steps |

## Verification

`tests/quantum_states_tests.cpp` has values derived by hand for textbook states. The fuzz laws are the inequalities
of Fuchs and van de Graaf, Pinsker and Verstraete, invariance under unitary maps, the semigroup property, the
anticommutation relations and the sum over spins.
