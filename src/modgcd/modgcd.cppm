// NimbleCAS distributed modular polynomial GCD math core (Brown's modular GCD for Z[x]).
// @author Olumuyiwa Oluwasanmi
//
// Brown's modular GCD algorithm for univariate polynomials in Z[x] with exact int64
// coefficients: computes the primitive-part GCD by reducing modulo single-word primes
// p in (2^30, 2^31), running monic Euclidean GCD over Z_p[x], lifting the modular
// images via symmetric Chinese Remainder Theorem (CRT), and strictly verifying the
// candidate by exact trial division (Polynomial::divide_exact) before returning.
//
// HONESTY BOUNDARY:
// - Exact and complete: returns the exact polynomial GCD or an honest MathError.
// - Returns MathError::not_converged if the prime budget is exhausted without
//   producing a trial-division-verified candidate.
// - Returns MathError::overflow if reconstructed coefficients or content scaling
//   exceed the int64 range.
// - NEVER returns an unverified or approximate candidate.

export module nimblecas.modgcd;

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.bigint;
import nimblecas.numbertheory;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Types & Constants
// ---------------------------------------------------------------------------

// Modular image of a GCD in Z_p[x] (canonical residues in [0, p), gamma-scaled monic).
struct ZpImage {
    std::uint64_t p{0};
    std::vector<std::uint64_t> coeffs;

    [[nodiscard]] auto operator==(const ZpImage& other) const noexcept -> bool = default;
};

// Outcomes of merge_images.
struct NeedMorePrimes {
    [[nodiscard]] auto operator==(const NeedMorePrimes&) const noexcept -> bool = default;
};

struct CoprimeProven {
    [[nodiscard]] auto operator==(const CoprimeProven&) const noexcept -> bool = default;
};

struct Candidate {
    Polynomial polynomial;

    [[nodiscard]] auto operator==(const Candidate& other) const noexcept -> bool {
        return polynomial.is_equal(other.polynomial);
    }
};

using MergeOutcome = std::variant<NeedMorePrimes, CoprimeProven, Candidate>;

// Request payload for worker image computation.
struct ImageRequest {
    std::uint64_t p{0};
    std::int64_t gamma{0};
    Polynomial a;
    Polynomial b;

    [[nodiscard]] auto operator==(const ImageRequest& other) const noexcept -> bool {
        return p == other.p && gamma == other.gamma &&
               a.is_equal(other.a) && b.is_equal(other.b);
    }
};

using ImageResult = ZpImage;

inline constexpr std::uint32_t k_image_request_magic = 0x4E434751;  // "NCGQ" in LE
inline constexpr std::uint32_t k_image_result_magic  = 0x4E434749;  // "NCGI" in LE
inline constexpr std::size_t k_max_payload_size = std::size_t{64} * 1024 * 1024; // 64 MiB
inline constexpr std::size_t k_default_prime_budget = 256;

// ---------------------------------------------------------------------------
// Exported Codec API
// ---------------------------------------------------------------------------

// Polynomial inner block codec (embedded inside ImageRequest).
[[nodiscard]] auto encode_polynomial(const Polynomial& poly, std::vector<std::byte>& out)
    -> Result<void>;
[[nodiscard]] auto encode_polynomial(const Polynomial& poly) -> Result<std::vector<std::byte>>;
[[nodiscard]] auto decode_polynomial(std::span<const std::byte> bytes, std::size_t& offset)
    -> Result<Polynomial>;
[[nodiscard]] auto decode_polynomial(std::span<const std::byte> bytes) -> Result<Polynomial>;

// ImageRequest codec.
[[nodiscard]] auto encode_image_request(const ImageRequest& req)
    -> Result<std::vector<std::byte>>;
[[nodiscard]] auto decode_image_request(std::span<const std::byte> bytes)
    -> Result<ImageRequest>;

// ImageResult codec.
[[nodiscard]] auto encode_image_result(const ZpImage& res)
    -> Result<std::vector<std::byte>>;
[[nodiscard]] auto decode_image_result(std::span<const std::byte> bytes)
    -> Result<ZpImage>;

// ---------------------------------------------------------------------------
// Exported Math Core API
// ---------------------------------------------------------------------------

// Landau-Mignotte coefficient bound in BigInt (sqrt-free formulation).
[[nodiscard]] auto landau_mignotte_bound(const Polynomial& A, const Polynomial& B)
    -> Result<BigInt>;

// Per-prime image kernel over Z_p[x]. p must be a prime that divides neither leading
// coefficient and gamma positive; anything else is domain_error.
[[nodiscard]] auto gcd_image_mod_p(const Polynomial& A, const Polynomial& B,
                                   std::uint64_t p, std::int64_t gamma)
    -> Result<ZpImage>;

// Symmetric CRT lift and merge over accumulated modular images.
[[nodiscard]] auto merge_images(std::span<const ZpImage> images, std::int64_t gamma,
                                const BigInt& b_lm) -> Result<MergeOutcome>;

// In-process reference driver for modular GCD over Z[x].
[[nodiscard]] auto modular_gcd(const Polynomial& a, const Polynomial& b,
                               std::size_t max_primes = k_default_prime_budget)
    -> Result<Polynomial>;

// The pinned prime schedule: q_0 = 2^30, q_{k+1} = next_prime(q_k), skipping any prime dividing
// lc(A) or lc(B).
//
// EXPORTED deliberately, so the in-process and distributed drivers share ONE schedule. They were
// separate copies, which is a silent-divergence hazard of the same shape as two op bodies behind
// one op id: the drivers are only interchangeable while they consume the same primes in the same
// order, and nothing would have flagged a drift between two anonymous-namespace copies.
//
// The upper bound is load-bearing, not decorative. The image-request codec rejects any p outside
// (2^30, 2^31), so without this guard a schedule that walked past 2^31 would keep working
// in-process while the distributed path failed with domain_error -- the two drivers disagreeing at
// the boundary, and reporting a capacity limit as if it were bad input. Exhausting the single-word
// window is a representational ceiling that more primes cannot fix, so it is overflow.
class PrimeSchedule {
public:
    explicit PrimeSchedule(std::int64_t lc_a, std::int64_t lc_b);

    [[nodiscard]] auto next() -> Result<std::uint64_t>;

private:
    std::uint64_t u_lc_a_{0};
    std::uint64_t u_lc_b_{0};
    BigInt current_;
};

}  // namespace nimblecas
