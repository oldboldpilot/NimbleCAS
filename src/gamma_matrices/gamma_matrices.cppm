// NimbleCAS: gamma matrices of any dimension and signature, charge conjugation, Weyl and Majorana spinors, traces and
// Fierz identities. Exact.
// @author Olumuyiwa Oluwasanmi
//
// Conventions of A. Van Proeyen, Tools for supersymmetry (arXiv:hep-th/9910030, section 3), with the generators in the
// order of nimblecas.clifford_algebra: gamma_a gamma_b + gamma_b gamma_a = 2 g_ab with g = diag(1, .., 1, -1, .., -1), p times 1 and
// then q times -1. So his s is p and his t is q. The matrices have order N = 2^floor(n/2), n = p + q; those with the square 1 are
// hermitian, the others anti-hermitian:
//   gamma_1 = s1 x 1 x 1 .., gamma_2 = s2 x 1 x 1 .., gamma_3 = s3 x s1 x 1 .., gamma_4 = s3 x s2 x 1 .., gamma_5 = s3 x s3 x s1 ..
// times i where the square is -1, s1, s2, s3 the matrices of Pauli. For the metric (+, -, -, -) take p = 1, q = 3.

export module nimblecas.gamma_matrices;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;

export namespace nimblecas {

inline constexpr std::size_t kMaxGammaDimension = 12;

// C' = -epsilon C, gamma_a' = -eta C gamma_a C^-1 (' is the transpose), with C unitary.
struct ChargeConjugation {
    ComplexMatrix matrix;
    int epsilon = 0;
    int eta = 0;
};

class GammaMatrices {
public:
    // domain_error for r > 0, for no generators and for more than kMaxGammaDimension.
    [[nodiscard]] static auto make(Signature signature) -> Result<GammaMatrices>;

    [[nodiscard]] auto signature() const -> Signature { return signature_; }
    [[nodiscard]] auto dimension() const -> std::size_t { return signature_.p + signature_.q; }  // n
    [[nodiscard]] auto order() const -> std::size_t { return std::size_t{1} << dimension() / 2; }  // N

    // gamma_a for a = 1 .. n; domain_error for another a.
    [[nodiscard]] auto gamma(std::size_t a) const -> Result<ComplexMatrix>;
    // gamma_a gamma_b ... for these indices, 1 for none.
    [[nodiscard]] auto product(std::span<const std::size_t> indices) const -> Result<ComplexMatrix>;
    // (-i)^(n/2+q) gamma_1 .. gamma_n: hermitian, with the square 1, and anticommuting with each gamma_a. Here it is s3 x s3 x ...
    // domain_error for odd n.
    [[nodiscard]] auto chirality() const -> Result<ComplexMatrix>;
    // A = the product of the gamma_a with the square -1: gamma_a^+ = (-1)^q A gamma_a A^-1. The conjugate of a spinor is psi^+ A.
    [[nodiscard]] auto adjoint_matrix() const -> Result<ComplexMatrix>;
    // For eta = 1 or -1. Both exist for even n; for odd n one of them, and domain_error for the other one.
    [[nodiscard]] auto charge_conjugation(int eta) const -> Result<ChargeConjugation>;
    // The unitary B with gamma_a* = -eta (-1)^q B gamma_a B^-1 (* is the complex conjugate), B' = C A^-1.
    [[nodiscard]] auto conjugation_matrix(int eta) const -> Result<ComplexMatrix>;

    // The matrix of an element of Cl(p, q); overflow where a number does not fit 64 bits.
    [[nodiscard]] auto to_matrix(const CliffordElement<BigRational>& a) const -> Result<ComplexMatrix>;
    // The elements R and S with M = R + i S, for even n, where they are unique. domain_error for odd n and another size.
    [[nodiscard]] auto from_matrix(const ComplexMatrix& m) const -> Result<std::pair<CliffordElement<BigRational>, CliffordElement<BigRational>>>;

private:
    explicit GammaMatrices(Signature signature) : signature_(signature) {}
    Signature signature_;
};

// --- The four matrices of space-time -----------------------------------------------------------------

// The bases of the books for the metric (+, -, -, -), by blocks of the matrices of Pauli s_k:
//   dirac:    gamma^0 = s3 x 1, gamma^k = i s2 x s_k: gamma^0 is diagonal;
//   weyl:     gamma^0 = s1 x 1, gamma^k = i s2 x s_k: gamma^5 = diag(-1, -1, 1, 1);
//   majorana: gamma^0 = s1 x s2, gamma^1 = i 1 x s3, gamma^2 = -i s2 x s2, gamma^3 = -i 1 x s1: all imaginary.
// GammaMatrices::make({1, 3, 0}) is a fourth one. They differ by a change of basis of the spinors.
enum class SpinorBasis : std::uint8_t { dirac, weyl, majorana };
// gamma^0, gamma^1, gamma^2, gamma^3 and gamma^5 = i gamma^0 gamma^1 gamma^2 gamma^3.
[[nodiscard]] auto space_time_gammas(SpinorBasis basis) -> Result<std::array<ComplexMatrix, 5>>;

// --- Spinors ---------------------------------------------------------------------------------------

// Which conditions on a spinor of N complex numbers keep their form under Spin(p, q).
struct SpinorKinds {
    bool weyl = false;                      // chirality(psi) = +-psi, for even n
    std::vector<int> majorana;              // the eta, 1 or -1, for which psi* = B psi has solutions: B* B = 1
    bool majorana_weyl = false;             // both at once
    bool symplectic_majorana = false;       // psi_i* = Omega_ij B psi_j for a pair of spinors, where no eta gives B* B = 1
    bool symplectic_majorana_weyl = false;  // and with chirality
    std::size_t real_dimension = 0;         // of the smallest spinor
};
[[nodiscard]] auto spinor_kinds(Signature signature) -> Result<SpinorKinds>;

// --- Traces ----------------------------------------------------------------------------------------

// tr gamma_a gamma_b ... for these indices. For odd n products that hold each gamma_a an odd number of times have a trace too.
[[nodiscard]] auto gamma_trace(Signature signature, std::span<const std::size_t> indices) -> Result<Complex>;
// tr chirality gamma_a gamma_b ...; domain_error for odd n.
[[nodiscard]] auto chiral_gamma_trace(Signature signature, std::span<const std::size_t> indices) -> Result<Complex>;
// tr (v_1 v_2 ... v_k) for elements v_i, for vectors "slashed" ones: N times the grade 0 part of the product. The form may be any one,
// and the coefficients symbols. domain_error for an odd number of generators and for no factors.
template <CliffordScalar S>
[[nodiscard]] auto slashed_trace(const std::vector<CliffordElement<S>>& factors) -> Result<S>;

// tr gamma_1 .. gamma_2k = N times the sum over these pairings of sign times the product of the g_ab of the pairs; the factors are
// numbered from 0. There are 1 3 5 .. (2k-1); not_implemented for k > 6.
struct SignedPairing {
    int sign = 1;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    [[nodiscard]] auto operator==(const SignedPairing&) const -> bool = default;
};
[[nodiscard]] auto signed_pairings(std::size_t k) -> Result<std::vector<SignedPairing>>;

// --- Fierz ----------------------------------------------------------------------------------------

// Gamma_A stands for the product of the gamma_a of a set A in increasing order.
// The number c with: the sum over |A| = r of Gamma_A Gamma_B Gamma_A^-1 is c Gamma_B, for |B| = s. domain_error for r or s above n, or n > 60.
[[nodiscard]] auto contraction_number(std::size_t n, std::size_t r, std::size_t s) -> Result<std::int64_t>;
// The matrix F of the identities
//   sum over |A| = r of (Gamma_A)_ab (Gamma_A^-1)_cd = sum over s of F_rs times the sum over |B| = s of (Gamma_B)_ad (Gamma_B^-1)_cb
// for r, s = 0 .. n (even n) or 0 .. (n-1)/2 (odd n). F F = 1. For n = 4 these are the classes S, V, T, A, P. Spinors that
// anticommute give each coefficient another minus sign. domain_error for n = 0 and n > kMaxGammaDimension.
[[nodiscard]] auto fierz_matrix(std::size_t n) -> Result<std::vector<std::vector<BigRational>>>;

}  // namespace nimblecas
