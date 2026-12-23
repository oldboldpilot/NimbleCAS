// NimbleCAS dense univariate polynomial arithmetic (ROADMAP 7.20).
// @author Olumuyiwa Oluwasanmi
//
// A dense univariate polynomial over exact int64 coefficients: coeffs[i] is the
// coefficient of x^i, stored trimmed (no trailing zeros) so the degree is
// unambiguous and equality is a vector compare. Ring operations are overflow-checked
// and return Result (Rule 32). evaluate_batch is the numeric fast path — it evaluates
// the polynomial at many points at once through the SIMD Horner kernel.

export module nimblecas.polynomial;

import std;
import nimblecas.core;

export namespace nimblecas {

// Minimum shard size for the evaluate_batch_parallel* entry points: below this the parallel
// path runs serially (fork/join would cost more than it saves). 1<<16 floats = 256 KiB per
// shard — a prefetcher-friendly, L2-resident streaming chunk that keeps enough shards for load
// balancing on a large sweep. Profile-tunable (Code Policy Rule 43/58); chosen from the perf
// pass on the Xeon Gold 6152 where the serial path saturated memory latency around 16 threads.
inline constexpr std::size_t default_batch_grain = std::size_t{1} << 16U;

class Polynomial {
public:
    Polynomial() = default;  // the zero polynomial
    constexpr explicit Polynomial(std::vector<std::int64_t> coefficients)
        : coeffs_(trim(std::move(coefficients))) {}

    // c (degree 0), or coeff * x^degree.
    [[nodiscard]] static auto constant(std::int64_t c) -> Polynomial;
    [[nodiscard]] static auto monomial(std::int64_t coeff, std::size_t degree) -> Polynomial;

    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return coeffs_.empty(); }

    // Degree of the polynomial; -1 for the zero polynomial (conventional).
    [[nodiscard]] constexpr auto degree() const noexcept -> std::int64_t {
        return coeffs_.empty() ? -1 : static_cast<std::int64_t>(coeffs_.size()) - 1;
    }
    // Coefficient of x^i (0 beyond the stored degree).
    [[nodiscard]] constexpr auto coefficient(std::size_t i) const noexcept -> std::int64_t {
        return i < coeffs_.size() ? coeffs_[i] : 0;
    }
    [[nodiscard]] constexpr auto leading_coefficient() const noexcept -> std::int64_t {
        return coeffs_.empty() ? 0 : coeffs_.back();
    }
    [[nodiscard]] constexpr auto coefficients() const noexcept -> std::span<const std::int64_t> {
        return coeffs_;
    }

    // Ring operations (overflow-checked, exact).
    [[nodiscard]] auto add(const Polynomial& other) const -> Result<Polynomial>;
    [[nodiscard]] auto subtract(const Polynomial& other) const -> Result<Polynomial>;
    [[nodiscard]] auto scale(std::int64_t s) const -> Result<Polynomial>;
    [[nodiscard]] auto multiply(const Polynomial& other) const -> Result<Polynomial>;

    // Content = gcd of the coefficients (>= 0; 0 for the zero polynomial).
    [[nodiscard]] auto content() const -> Result<std::int64_t>;
    // Primitive part = this / content, sign-normalised to a positive leading coeff.
    [[nodiscard]] auto primitive_part() const -> Result<Polynomial>;
    // Pseudo-remainder R: lc(divisor)^(deg-diff+1) * this = divisor*Q + R, staying in
    // Z[x] (no fractions). Fails on a zero divisor or int64 overflow.
    [[nodiscard]] auto pseudo_remainder(const Polynomial& divisor) const -> Result<Polynomial>;
    // Greatest common divisor in Z[x] via the primitive Euclidean PRS.
    [[nodiscard]] auto gcd(const Polynomial& other) const -> Result<Polynomial>;
    // Formal derivative d/dx.
    [[nodiscard]] auto derivative() const -> Result<Polynomial>;
    // Exact quotient this / divisor over Z[x]; fails (domain_error) if the division
    // is not exact, or division_by_zero on a zero divisor.
    [[nodiscard]] auto divide_exact(const Polynomial& divisor) const -> Result<Polynomial>;
    // Yun square-free factorization: returns (factor, multiplicity) pairs such that
    // the primitive part of this equals the product of factor^multiplicity, each
    // factor square-free and pairwise coprime.
    [[nodiscard]] auto square_free_factorization() const
        -> Result<std::vector<std::pair<Polynomial, std::int64_t>>>;

    // Exact evaluation at an integer point (Horner, overflow-checked).
    [[nodiscard]] auto evaluate(std::int64_t x) const -> Result<std::int64_t>;

    // Evaluate as floating point at many points at once, via the SIMD engine
    // (vectorised Horner). Coefficients are taken as float — the numeric path (NFR-1).
    [[nodiscard]] auto evaluate_batch(std::span<const float> xs) const -> std::vector<float>;

    // Allocation-free batch evaluation: writes p(xs[i]) into out[i] for each i < xs.size(),
    // returning false (a no-op) when out is smaller than xs. This is the fast path —
    // evaluate_batch() is a thin wrapper that allocates the result. Profiling (perf) shows
    // the returning form is dominated by the per-call output allocation on large sweeps;
    // reusing one caller buffer across calls removes that cost, leaving only the SIMD Horner
    // and DRAM bandwidth.
    //
    // PRECONDITION: `xs` and `out` must NOT overlap. The vectorised Horner seeds `out` with
    // the leading coefficient before it reads `xs`, so aliasing the two buffers would clobber
    // the inputs. (evaluate_batch() always passes a fresh, disjoint buffer.)
    [[nodiscard]] auto evaluate_batch_into(std::span<const float> xs, std::span<float> out) const
        -> bool;

    // Parallel batch evaluation — shards [0, xs.size()) across the fork-join runtime
    // (nimblecas.parallel; TBB on Linux/macOS, the standard library on Windows) and evaluates each shard with
    // the serial SIMD Horner (evaluate_batch_into) on its own disjoint slice. perf on a Xeon
    // Gold 6152 (AVX-512) shows evaluate_batch_into is memory-LATENCY bound at one thread
    // (IPC 0.31, ~56% of cycles stalled on L3 misses), so spreading shards across cores hides
    // that latency: cpu_bench measures ~17-19x on that 88-thread dual-socket box at 50M elements
    // (default grain, ~46 GB/s aggregate — the memory-bandwidth ceiling); the exact factor is
    // hardware-dependent. The result is BIT-IDENTICAL to evaluate_batch_into — the shards
    // partition the same indices and each runs the identical Horner; no reduction or reordering.
    //
    // PRECONDITION (as evaluate_batch_into): `xs` and `out` must NOT overlap. `grain` is the
    // minimum shard size; below `grain` items this runs serially (returns identically). Returns
    // false (a no-op) when out is smaller than xs. Prefer the serial path for small n.
    [[nodiscard]] auto evaluate_batch_parallel_into(std::span<const float> xs, std::span<float> out,
                                                    std::size_t grain = default_batch_grain) const
        -> bool;

    // Allocating convenience wrapper over evaluate_batch_parallel_into (mirrors evaluate_batch).
    [[nodiscard]] auto evaluate_batch_parallel(std::span<const float> xs,
                                               std::size_t grain = default_batch_grain) const
        -> std::vector<float>;

    [[nodiscard]] constexpr auto is_equal(const Polynomial& other) const noexcept -> bool {
        return coeffs_ == other.coeffs_;
    }
    [[nodiscard]] auto to_string(std::string_view var = "x") const -> std::string;

private:
    std::vector<std::int64_t> coeffs_;  // trimmed: back() != 0, or empty for zero

    [[nodiscard]] static constexpr auto trim(std::vector<std::int64_t> c) -> std::vector<std::int64_t> {
        while (!c.empty() && c.back() == 0) {
            c.pop_back();
        }
        return c;
    }
};

}  // namespace nimblecas
