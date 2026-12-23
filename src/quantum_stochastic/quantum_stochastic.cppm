// Quantum stochastic calculus of Hudson and Parthasarathy: the Ito table, unitary equations, and the generators of
// the open systems they describe, exact over Q(i).
// @author Olumuyiwa Oluwasanmi
//
// The noise acts on the Fock space of n channels in the vacuum state. Its differentials are numbered by a row a and
// a column b from 0 to n: (0, 0) is dt, (i, 0) is the creation dA_i^+, (0, i) the annihilation dA_i, and (i, j) the
// exchange dL_ij. The table is dN_ab dN_cd = dN_ad when b = c and b > 0, and 0 otherwise; so
// dA dA^+ = dt, dL dA^+ = dA^+, dA dL = dA and dL dL = dL.
//
// Entries are rationals of 64 bits, so results may overflow: the ComplexMatrix operations report it. domain_error for matrices whose sizes do not fit.

export module nimblecas.quantum_stochastic;

import std;
import nimblecas.core;
import nimblecas.cmatrix;

export namespace nimblecas {

using OperatorBlock = std::vector<std::vector<ComplexMatrix>>;

// The sum of F_ab dN_ab, with F_ab operators on the system: a square block of square matrices of one size, with n + 1
// rows. The first row and column belong to the time.
struct QuantumDifferential {
    OperatorBlock coefficients;
    [[nodiscard]] auto operator==(const QuantumDifferential&) const -> bool = default;
};

// The product of two differentials by the table, and the adjoint, with (F^+)_ab = (F_ba)^+.
[[nodiscard]] auto quantum_ito_product(const QuantumDifferential& f, const QuantumDifferential& g) -> Result<QuantumDifferential>;
[[nodiscard]] auto quantum_adjoint(const QuantumDifferential& f) -> Result<QuantumDifferential>;

// For dU = (sum of F_ab dN_ab) U: the coefficients of d(U^+ U) and, between U and U^+, of d(U U^+) at U unitary,
// which are F + F^+ + F^+ F and F + F^+ + F F^+. Both are 0 exactly when U stays unitary.
[[nodiscard]] auto isometry_defect(const QuantumDifferential& f) -> Result<QuantumDifferential>;
[[nodiscard]] auto coisometry_defect(const QuantumDifferential& f) -> Result<QuantumDifferential>;
[[nodiscard]] auto is_unitary_equation(const QuantumDifferential& f) -> Result<bool>;

// The scattering S, a block of n rows of operators that is unitary as one matrix; the coupling L, one operator for each
// channel; and the Hamiltonian H = H^+. The channels may be none.
struct OpenSystem {
    OperatorBlock scattering;
    std::vector<ComplexMatrix> coupling;
    ComplexMatrix hamiltonian;
    [[nodiscard]] auto operator==(const OpenSystem&) const -> bool = default;
};
// The equation of the system, the general unitary one: F_ij = S_ij - 1 (i = j), F_i0 = L_i, F_0j = - sum of L_i^+ S_ij and
// F_00 = -i H - 1/2 sum of L_i^+ L_i. domain_error unless S is unitary and H is equal to its adjoint.
[[nodiscard]] auto unitary_equation(const OpenSystem& system) -> Result<QuantumDifferential>;
// The system of a unitary equation. domain_error for another equation.
[[nodiscard]] auto open_system(const QuantumDifferential& f) -> Result<OpenSystem>;
// The output of the first system is the input of the second (the series product of Gough and James).
[[nodiscard]] auto series_connection(const OpenSystem& first, const OpenSystem& second) -> Result<OpenSystem>;

// The flow j_t(X) = U^+ (X on the system) U has dj_t(X) = sum of j_t(T_ab) dN_ab; the result is T = X F + F^+ X + F^+ X F.
[[nodiscard]] auto quantum_flow(const QuantumDifferential& f, const ComplexMatrix& x) -> Result<QuantumDifferential>;
// The generator of the mean in the vacuum, d/dt E j_t(X) = E j_t(G(X)), the one of Lindblad:
// G(X) = i [H, X] + sum of L^+ X L - 1/2 (L^+ L X + X L^+ L). It does not depend on the scattering.
[[nodiscard]] auto heisenberg_generator(const OpenSystem& system, const ComplexMatrix& x) -> Result<ComplexMatrix>;
// Its dual on states, the master equation: -i [H, r] + sum of L r L^+ - 1/2 (L^+ L r + r L^+ L).
[[nodiscard]] auto master_equation(const OpenSystem& system, const ComplexMatrix& state) -> Result<ComplexMatrix>;

}  // namespace nimblecas
