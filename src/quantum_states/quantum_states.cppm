// Quantum states of finite dimension: density matrices, channels, entanglement, open systems, fermions
// and bosons on modes, the Dirac matrices and the relativistic hydrogen atom.
// @author Olumuyiwa Oluwasanmi
//
// Numerical, with hbar = 1 and logarithms to the base 2 for entropies. domain_error: a matrix that is
// not of the kind that is asked for (to a tolerance of 1e-9 relative to its size), or sizes that do
// not fit. overflow: a dimension above 512.

export module nimblecas.quantum_states;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas {

// A square complex matrix: a DenseMatrix of nimblecas.dense_matrix with as many rows as columns.
class StateMatrix {
public:
    using Scalar = std::complex<double>;

    StateMatrix() = default;
    explicit StateMatrix(std::size_t dimension) : entries_(dimension, dimension) {}
    // domain_error unless there are n rows of n finite numbers, or the matrix is square and finite. overflow above
    // dimension 512.
    [[nodiscard]] static auto from_rows(const std::vector<std::vector<Scalar>>& rows) -> Result<StateMatrix>;
    [[nodiscard]] static auto from_matrix(DenseMatrix matrix) -> Result<StateMatrix>;
    [[nodiscard]] static auto identity(std::size_t dimension) -> StateMatrix;
    // |a><b|, for vectors of the same length.
    [[nodiscard]] static auto outer(std::span<const Scalar> a, std::span<const Scalar> b) -> Result<StateMatrix>;

    [[nodiscard]] constexpr auto matrix() const noexcept -> const DenseMatrix& { return entries_; }
    [[nodiscard]] constexpr auto dimension() const noexcept -> std::size_t { return entries_.rows(); }
    [[nodiscard]] constexpr auto row(std::size_t i) const -> std::span<const Scalar> { return entries_.row(i); }
    [[nodiscard]] constexpr auto row(std::size_t i) -> std::span<Scalar> { return entries_.row(i); }
    // An entry. An index outside the matrix is a defect of the caller, which the hardened library stops.
    [[nodiscard]] constexpr auto at(std::size_t i, std::size_t j) const -> Scalar { return entries_.at(i, j); }
    constexpr auto set(std::size_t i, std::size_t j, Scalar value) -> void { entries_.set(i, j, value); }

    [[nodiscard]] auto trace() const -> Scalar;
    [[nodiscard]] auto adjoint() const -> StateMatrix;
    [[nodiscard]] auto scaled(Scalar factor) const -> StateMatrix;
    // The largest absolute value of an entry.
    [[nodiscard]] auto size() const -> double;
    auto operator==(const StateMatrix&) const -> bool = default;

private:
    static auto of_square(DenseMatrix entries) -> StateMatrix;
    DenseMatrix entries_;
};
// The sum, product and tensor product.
[[nodiscard]] auto add(const StateMatrix& a, const StateMatrix& b) -> Result<StateMatrix>;
[[nodiscard]] auto multiply(const StateMatrix& a, const StateMatrix& b) -> Result<StateMatrix>;
[[nodiscard]] auto tensor_product(const StateMatrix& a, const StateMatrix& b) -> Result<StateMatrix>;
// a b - b a.
[[nodiscard]] auto state_commutator(const StateMatrix& a, const StateMatrix& b) -> Result<StateMatrix>;

// The eigenvalues of a Hermitian matrix in increasing order, with orthonormal eigenvectors as the
// columns of `vectors`.
struct HermitianSpectrum {
    std::vector<double> values;
    StateMatrix vectors;
};
// The jacobi_eigen of nimblecas.eigensolve.
[[nodiscard]] auto hermitian_spectrum(const StateMatrix& a) -> Result<HermitianSpectrum>;
// f(A) for a Hermitian matrix. domain_error where f is not finite at an eigenvalue.
[[nodiscard]] auto hermitian_function(const StateMatrix& a, const std::function<std::complex<double>(double)>& f)
    -> Result<StateMatrix>;

// --- States ------------------------------------------------------------------

// Hermitian, with trace 1 and no eigenvalue below -1e-9.
[[nodiscard]] auto is_density_matrix(const StateMatrix& rho) -> bool;
// |psi><psi| / <psi|psi>.
[[nodiscard]] auto pure_state(std::span<const std::complex<double>> psi) -> Result<StateMatrix>;
// exp(-H / T) / Z, T > 0.
[[nodiscard]] auto thermal_state(const StateMatrix& hamiltonian, double temperature) -> Result<StateMatrix>;
// tr(rho A).
[[nodiscard]] auto expectation(const StateMatrix& rho, const StateMatrix& a) -> Result<std::complex<double>>;
[[nodiscard]] auto purity(const StateMatrix& rho) -> Result<double>;
[[nodiscard]] auto von_neumann_entropy(const StateMatrix& rho) -> Result<double>;
// tr rho (log rho - log sigma). domain_error where it is infinite.
[[nodiscard]] auto relative_entropy(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double>;
// (tr sqrt(sqrt(rho) sigma sqrt(rho)))^2, and half of the trace norm of the difference.
[[nodiscard]] auto fidelity(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double>;
[[nodiscard]] auto trace_distance(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double>;

// --- Two parts, of the dimensions da and db ------------------------------------

// The state of the first (keep_first) or of the second part.
[[nodiscard]] auto partial_trace(const StateMatrix& rho, std::size_t da, std::size_t db, bool keep_first) -> Result<StateMatrix>;
// The transpose in the second part.
[[nodiscard]] auto partial_transpose(const StateMatrix& rho, std::size_t da, std::size_t db) -> Result<StateMatrix>;
// The sum of the absolute values of the negative eigenvalues of the partial transpose. Above 0 the state
// is entangled; 0 proves that it is not only for da * db <= 6.
[[nodiscard]] auto negativity(const StateMatrix& rho, std::size_t da, std::size_t db) -> Result<double>;
// S(A) + S(B) - S(AB).
[[nodiscard]] auto mutual_information(const StateMatrix& rho, std::size_t da, std::size_t db) -> Result<double>;
// Wootters: for two qubits.
[[nodiscard]] auto concurrence(const StateMatrix& rho) -> Result<double>;
[[nodiscard]] auto entanglement_of_formation(const StateMatrix& rho) -> Result<double>;
// The coefficients of Schmidt of a vector, in decreasing order.
[[nodiscard]] auto schmidt_coefficients(std::span<const std::complex<double>> psi, std::size_t da, std::size_t db)
    -> Result<std::vector<double>>;

// --- Channels ----------------------------------------------------------------

// A channel by its operators of Kraus: rho -> sum K rho K+. domain_error unless sum K+ K = 1.
using Channel = std::vector<StateMatrix>;
[[nodiscard]] auto apply_channel(const Channel& kraus, const StateMatrix& rho) -> Result<StateMatrix>;
// For one qubit, with a probability p in [0, 1]: rho -> (1 - p) rho + p / 2; loss of the excited state
// |1> with probability p; loss of the coherence, the factor sqrt(1 - p).
[[nodiscard]] auto depolarizing_channel(double p) -> Result<Channel>;
[[nodiscard]] auto amplitude_damping_channel(double p) -> Result<Channel>;
[[nodiscard]] auto phase_damping_channel(double p) -> Result<Channel>;
// sum_ij |i><j| (x) channel(|i><j|): positive exactly for a completely positive map.
[[nodiscard]] auto choi_matrix(const Channel& kraus) -> Result<StateMatrix>;

// --- Dynamics ----------------------------------------------------------------

// exp(-i H t) rho exp(i H t).
[[nodiscard]] auto evolve_state(const StateMatrix& hamiltonian, const StateMatrix& rho, double time) -> Result<StateMatrix>;
// -i [H, rho] + sum (L rho L+ - (L+ L rho + rho L+ L) / 2), the generator of Gorini, Kossakowski,
// Sudarshan and Lindblad.
[[nodiscard]] auto lindblad_generator(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps, const StateMatrix& rho)
    -> Result<StateMatrix>;
// The state after time >= 0, by the series of the exponential on short steps; the result is a density
// matrix, up to 1e-10. not_converged where that takes more than 1e6 steps.
[[nodiscard]] auto lindblad_evolve(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps, const StateMatrix& rho, double time)
    -> Result<StateMatrix>;
// The state with generator 0, with entries right to 1e-7 or better. domain_error where there is more
// than one, or where one other state decays so slowly (about 1e-9 to 1e-7 of the largest rate, by the
// dimension) that rounding does not tell which is steady. Dimension at most 16.
[[nodiscard]] auto lindblad_steady_state(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps) -> Result<StateMatrix>;

// --- Second quantization -----------------------------------------------------

// The annihilation operator of mode k in 0 .. modes - 1 of fermions, by Jordan and Wigner, on the
// 2^modes states numbered by their occupations (mode 0 is the highest bit). At most 9 modes.
[[nodiscard]] auto fermion_annihilation(std::int64_t modes, std::int64_t k) -> Result<StateMatrix>;
// The annihilation operator of one boson mode on the states with 0 .. levels - 1 quanta. The relation
// [a, a+] = 1 fails in the last state only.
[[nodiscard]] auto boson_annihilation(std::int64_t levels) -> Result<StateMatrix>;
// sum_ij h_ij c+_i c_j for Hermitian h: the operator on the states of the fermions.
[[nodiscard]] auto fermion_quadratic(const StateMatrix& h) -> Result<StateMatrix>;

// --- Dirac -------------------------------------------------------------------

// The matrix gamma^mu of nimblecas.gamma_matrices for mu = 0 .. 3 in the representation of Dirac, and gamma^5 for mu = 5, with the
// metric (+ - - -).
[[nodiscard]] auto dirac_gamma(std::int64_t mu) -> Result<StateMatrix>;
// The spinor u(p, s) with (p-slash - m) u = 0 and u-bar u = 2m, m > 0, for spin up or down along z in the
// rest frame.
[[nodiscard]] auto dirac_spinor(double mass, const std::array<double, 3>& momentum, bool up)
    -> Result<std::array<std::complex<double>, 4>>;
// The energy without the rest energy of an electron at a point charge Z, in units of m c^2, for
// n >= 1 and j = k - 1/2 with k = 1 .. n; Z alpha < k.
[[nodiscard]] auto dirac_hydrogen_level(double z, std::int64_t n, std::int64_t k, double alpha = 7.2973525643e-3) -> Result<double>;

}  // namespace nimblecas
