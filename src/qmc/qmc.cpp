// The implementation of nimblecas.qmc.
// @author Olumuyiwa Oluwasanmi

module nimblecas.qmc;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;   // Rational — exact reduced int64 fraction
import nimblecas.rng;       // counter-based RNG for RQMC randomization
import nimblecas.parallel;  // deterministic, order-preserving fork-join runtime (TBB/standard library/serial)

namespace nimblecas {

namespace {

// --- small exact helpers ----------------------------------------------------

// base^exp in int64 with overflow guard (base > 0 in all uses here).
[[nodiscard]] auto int_pow_i64(std::int64_t base, std::uint32_t exp) -> Result<std::int64_t> {
    std::int64_t r = 1;
    for (std::uint32_t i = 0; i < exp; ++i) {
        if (r > std::numeric_limits<std::int64_t>::max() / base) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        r *= base;
    }
    return r;
}

// a * b in int64 with overflow guard (both non-negative here).
[[nodiscard]] auto mul_i64(std::int64_t a, std::int64_t b) -> Result<std::int64_t> {
    if (a != 0 && b > std::numeric_limits<std::int64_t>::max() / a) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    return a * b;
}

// max of two rationals on the railway (subtract can overflow).
[[nodiscard]] auto rat_max(const Rational& a, const Rational& b) -> Result<Rational> {
    return a.subtract(b).and_then([&](const auto& d) -> Result<Rational> { return d.numerator() >= 0 ? a : b; });
}

// First `k` primes by trial division (k is small — one per integration dimension).
[[nodiscard]] auto first_primes(std::size_t k) -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> primes;
    primes.reserve(k);
    for (std::uint64_t cand = 2; primes.size() < k; ++cand) {
        bool prime = true;
        for (const std::uint64_t p : primes) {
            if (p * p > cand) {
                break;
            }
            if (cand % p == 0) {
                prime = false;
                break;
            }
        }
        if (prime) {
            primes.push_back(cand);
        }
    }
    return primes;
}

// --- Sobol' direction numbers (Joe–Kuo / Bratley–Fox), dimensions 1..8 ------
// Each non-trivial dimension carries a primitive-polynomial degree s, the coefficient word a
// (bits a_1..a_{s-1}, MSB-first), and the s initial direction-number multipliers m_1..m_s.
struct SobolSpec {
    std::uint32_t s;                  // polynomial degree
    std::uint32_t a;                  // coefficient bits a_1..a_{s-1}
    std::array<std::uint32_t, 6> m;   // initial m_1..m_s (only first s used)
};

inline constexpr std::uint32_t sobol_word_bits = 32;

// Table entries for dimensions 2..8 (dimension 1 is the pure bit-reversal, handled specially).
inline constexpr std::array<SobolSpec, 7> sobol_table{{
    {1, 0, {1, 0, 0, 0, 0, 0}},   // dim 2
    {2, 1, {1, 3, 0, 0, 0, 0}},   // dim 3
    {3, 1, {1, 3, 1, 0, 0, 0}},   // dim 4
    {3, 2, {1, 1, 1, 0, 0, 0}},   // dim 5
    {4, 1, {1, 1, 3, 3, 0, 0}},   // dim 6
    {4, 4, {1, 3, 5, 13, 0, 0}},  // dim 7
    {5, 2, {1, 1, 5, 5, 17, 0}},  // dim 8
}};

inline constexpr std::size_t sobol_max_dim = 1 + sobol_table.size();  // 8

// Build the 32 direction integers V[1..32] for a 1-indexed dimension.
[[nodiscard]] auto sobol_directions(std::size_t dim) -> Result<std::array<std::uint32_t, 33>> {
    if (dim == 0 || dim > sobol_max_dim) {
        return make_error<std::array<std::uint32_t, 33>>(MathError::domain_error);
    }
    std::array<std::uint32_t, 33> v{};  // index 1..32 used
    if (dim == 1) {
        for (std::uint32_t k = 1; k <= sobol_word_bits; ++k) {
            v[k] = 1U << (sobol_word_bits - k);
        }
        return v;
    }
    const SobolSpec& spec = sobol_table[dim - 2];
    const std::uint32_t s = spec.s;
    for (std::uint32_t k = 1; k <= s; ++k) {
        v[k] = spec.m[k - 1] << (sobol_word_bits - k);
    }
    for (std::uint32_t k = s + 1; k <= sobol_word_bits; ++k) {
        std::uint32_t val = v[k - s] ^ (v[k - s] >> s);
        for (std::uint32_t i = 1; i + 1 <= s; ++i) {  // i = 1..s-1
            const std::uint32_t bit = (spec.a >> (s - 1 - i)) & 1U;
            val ^= bit * v[k - i];
        }
        v[k] = val;
    }
    return v;
}

// The integer Sobol' coordinate (in [0, 2^32)) for index n via the Gray-code construction.
[[nodiscard]] auto sobol_coordinate_u32(std::uint64_t n, std::size_t dim) -> Result<std::uint32_t> {
    return sobol_directions(dim).and_then([&](const auto& v) -> Result<std::uint32_t> {
        std::uint32_t gray = static_cast<std::uint32_t>(n ^ (n >> 1U));
        std::uint32_t x = 0;
        std::uint32_t bit = 1;
        while (gray != 0) {
            if ((gray & 1U) != 0) {
                x ^= v[bit];
            }
            gray >>= 1U;
            ++bit;
        }
        return std::move(x);
    });
}

inline constexpr std::int64_t sobol_denom = 4294967296LL;  // 2^32
inline constexpr double sobol_scale = 1.0 / 4294967296.0;  // 2^-32

}  // namespace

// --- Rational -> double -----------------------------------------------------

auto rational_to_double(const Rational& r) noexcept -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// --- Van der Corput ---------------------------------------------------------

auto van_der_corput_rational(std::uint64_t n, std::uint64_t base) -> Result<Rational> {
    if (base < 2) {
        return make_error<Rational>(MathError::domain_error);
    }
    constexpr std::uint64_t cap = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
    std::uint64_t num = 0;
    std::uint64_t den = 1;
    std::uint64_t m = n;
    while (m > 0) {
        const std::uint64_t digit = m % base;
        m /= base;
        // Guard den *= base and num = num*base + digit against exceeding int64.
        if (den > cap / base) {
            return make_error<Rational>(MathError::overflow);
        }
        den *= base;
        if (num > (cap - digit) / base) {
            return make_error<Rational>(MathError::overflow);
        }
        num = num * base + digit;
    }
    return Rational::make(static_cast<std::int64_t>(num), static_cast<std::int64_t>(den));
}

auto van_der_corput(std::uint64_t n, std::uint64_t base) -> Result<double> {
    if (base < 2) {
        return make_error<double>(MathError::domain_error);
    }
    const double inv_base = 1.0 / static_cast<double>(base);
    double f = 0.0;
    double q = inv_base;
    std::uint64_t m = n;
    while (m > 0) {
        const std::uint64_t digit = m % base;
        m /= base;
        f += static_cast<double>(digit) * q;
        q *= inv_base;
    }
    return f;
}

// --- Halton -----------------------------------------------------------------

namespace {

// Whether N points in `dimension` coordinates, `replications` times over, are more than the limit for the work.
[[nodiscard]] auto too_much(std::size_t dimension, std::uint64_t N, std::uint64_t replications = 1) -> bool {
    return dimension > kMaxQmcDimension ||
           static_cast<double>(dimension) * static_cast<double>(N) * static_cast<double>(replications) > static_cast<double>(kMaxQmcCoordinates);
}

// The point of index n, with one base for each coordinate.
[[nodiscard]] auto halton_in(std::span<const std::uint64_t> bases, std::uint64_t n) -> Result<std::vector<double>> {
    return try_transform(bases, [n](std::uint64_t base) { return van_der_corput(n, base); });
}
[[nodiscard]] auto exact_halton_in(std::span<const std::uint64_t> bases, std::uint64_t n) -> Result<std::vector<Rational>> {
    return try_transform(bases, [n](std::uint64_t base) { return van_der_corput_rational(n, base); });
}

}  // namespace

auto halton_point_rational(std::uint64_t n, std::size_t dimension) -> Result<std::vector<Rational>> {
    if (dimension == 0 || too_much(dimension, 1)) {
        return make_error<std::vector<Rational>>(dimension == 0 ? MathError::domain_error : MathError::not_implemented);
    }
    return exact_halton_in(first_primes(dimension), n);
}

auto halton_point(std::uint64_t n, std::size_t dimension) -> Result<std::vector<double>> {
    if (dimension == 0 || too_much(dimension, 1)) {
        return make_error<std::vector<double>>(dimension == 0 ? MathError::domain_error : MathError::not_implemented);
    }
    return halton_in(first_primes(dimension), n);
}

// --- Hammersley -------------------------------------------------------------

auto hammersley_point_rational(std::uint64_t i, std::uint64_t total_n, std::size_t dimension)
    -> Result<std::vector<Rational>> {
    if (dimension == 0 || total_n == 0) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (i > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) ||
        total_n > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<std::vector<Rational>>(MathError::overflow);
    }
    if (too_much(dimension, 1)) {
        return make_error<std::vector<Rational>>(MathError::not_implemented);
    }
    std::vector<Rational> point;
    point.reserve(dimension);
    return Rational::make(static_cast<std::int64_t>(i), static_cast<std::int64_t>(total_n)).and_then([&](const auto& first) -> Result<std::vector<Rational>> {
        point.push_back(first);
        const auto branch = [&]() -> Result<void> {
            if (dimension > 1) {
                const std::vector<std::uint64_t> bases = first_primes(dimension - 1);
                return try_for_each(bases, [&](const std::uint64_t base) -> Result<void> {
                    return van_der_corput_rational(i, base).transform([&](const auto& c) { point.push_back(c); });
                });
            }
            return {};
        };
        return branch().and_then([&]() -> Result<std::vector<Rational>> { return std::move(point); });
    });
}

auto hammersley_point(std::uint64_t i, std::uint64_t total_n, std::size_t dimension)
    -> Result<std::vector<double>> {
    if (dimension == 0 || total_n == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (too_much(dimension, 1)) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    std::vector<double> point;
    point.reserve(dimension);
    point.push_back(static_cast<double>(i) / static_cast<double>(total_n));
    const auto branch = [&]() -> Result<void> {
        if (dimension > 1) {
            const std::vector<std::uint64_t> bases = first_primes(dimension - 1);
            return try_for_each(bases, [&](const std::uint64_t base) -> Result<void> {
                return van_der_corput(i, base).transform([&](const auto& c) { point.push_back(c); });
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<std::vector<double>> { return std::move(point); });
}

// --- Sobol' -----------------------------------------------------------------

auto sobol_point_rational(std::uint64_t n, std::size_t dimension) -> Result<std::vector<Rational>> {
    if (dimension == 0 || dimension > sobol_max_dim) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (n > 0xFFFFFFFFULL) {  // 32-bit resolution
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    std::vector<Rational> point;
    point.reserve(dimension);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, dimension + 1)), [&](std::size_t d) -> Result<void> {
        return sobol_coordinate_u32(n, d).and_then([&](const auto& x) { return Rational::make(static_cast<std::int64_t>(x), sobol_denom); }).transform([&](const auto& r) { point.push_back(r); });
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(point); });
}

auto sobol_point(std::uint64_t n, std::size_t dimension) -> Result<std::vector<double>> {
    if (dimension == 0 || dimension > sobol_max_dim) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (n > 0xFFFFFFFFULL) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> point;
    point.reserve(dimension);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, dimension + 1)), [&](std::size_t d) -> Result<void> {
        return sobol_coordinate_u32(n, d).transform([&](const auto& x) { point.push_back(static_cast<double>(x) * sobol_scale); });
    }).and_then([&]() -> Result<std::vector<double>> { return std::move(point); });
}

// --- Rank-1 lattice ---------------------------------------------------------

auto lattice_point_rational(std::uint64_t n, std::uint64_t total_n, std::span<const std::uint64_t> z)
    -> Result<std::vector<Rational>> {
    if (total_n == 0 || z.empty()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (total_n > 0x100000000ULL) {  // > 2^32: modular product would exceed 64 bits
        return make_error<std::vector<Rational>>(MathError::overflow);
    }
    std::vector<Rational> point;
    point.reserve(z.size());
    const std::uint64_t n_mod = n % total_n;
    return try_for_each(z, [&](const std::uint64_t zj) -> Result<void> {
        // n_mod < 2^32 and (zj % total_n) < 2^32, so the product fits in uint64.
        const std::uint64_t residue = (n_mod * (zj % total_n)) % total_n;
        return Rational::make(static_cast<std::int64_t>(residue),
                                static_cast<std::int64_t>(total_n)).transform([&](const auto& r) { point.push_back(r); });
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(point); });
}

auto lattice_point(std::uint64_t n, std::uint64_t total_n, std::span<const std::uint64_t> z)
    -> Result<std::vector<double>> {
    return lattice_point_rational(n, total_n, z).and_then([&](const auto& exact) -> Result<std::vector<double>> {
        std::vector<double> point;
        point.reserve(exact.size());
        for (const Rational& r : exact) {
            point.push_back(rational_to_double(r));
        }
        return std::move(point);
    });
}

// --- QMC integration --------------------------------------------------------

auto qmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N) -> Result<double> {
    if (dimension == 0 || N == 0) {
        return make_error<double>(MathError::domain_error);
    }
    if (too_much(dimension, N)) {
        return make_error<double>(MathError::not_implemented);
    }
    const std::vector<std::uint64_t> bases = first_primes(dimension);
    double sum = 0.0;
    return try_for_each(std::views::iota(std::uint64_t{0}, N), [&](std::uint64_t before) -> Result<void> {  // skip index 0 (origin)
        const std::uint64_t n = before + 1;
        return halton_in(bases, n).transform([&](const auto& pt) { sum += f(std::span<const double>{pt}); });
    }).and_then([&]() -> Result<double> { return sum / static_cast<double>(N); });
}

auto qmc_integrate_exact(const RationalField& f, std::size_t dimension, std::uint64_t N)
    -> Result<Rational> {
    if (dimension == 0 || N == 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    if (N > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<Rational>(MathError::overflow);
    }
    if (too_much(dimension, N)) {
        return make_error<Rational>(MathError::not_implemented);
    }
    const std::vector<std::uint64_t> bases = first_primes(dimension);
    Rational sum{};  // 0/1
    return try_for_each(std::views::iota(std::uint64_t{0}, N), [&](std::uint64_t before) -> Result<void> {
        const std::uint64_t n = before + 1;
        return exact_halton_in(bases, n).and_then([&](const auto& pt) { return f(std::span<const Rational>{pt}); }).and_then([&](const auto& fv) { return sum.add(fv); }).transform(assign_to(sum));
    }).and_then([&]() -> Result<Rational> { return sum.divide(Rational::from_int(static_cast<std::int64_t>(N))); });
}

// --- RQMC -------------------------------------------------------------------

namespace {

// Estimate of a SINGLE RQMC replication `r`: the Cranley–Patterson-rotated Halton average.
// PURE and PARTITION-INDEPENDENT — it is a function only of (f, dimension, N, base, r): the
// shift is drawn from the child stream base.split(r) and the point set is the fixed Halton
// indices 1..N. It reads no shared mutable state, so it is safe to invoke concurrently for
// distinct r (given a caller-supplied thread-safe `f`) and gives bit-identical output to the
// serial loop. This single definition is shared by rqmc_integrate, parallel_rqmc_integrate and
// rqmc_shard, so all three are bit-identical BY CONSTRUCTION.
[[nodiscard]] auto rqmc_replication_estimate(const ScalarField& f, std::size_t dimension,
                                             std::uint64_t N, const Rng& base, std::uint64_t r)
    -> Result<double> {
    // Independent Cranley–Patterson shift for this replication, from a child RNG stream.
    Rng sub = base.split(r);
    std::vector<double> shift(dimension);
    for (std::size_t j = 0; j < dimension; ++j) {
        shift[j] = sub.next_unit();
    }

    double sum = 0.0;
    std::vector<double> x(dimension);
    const std::vector<std::uint64_t> bases = first_primes(dimension);
    return try_for_each(std::views::iota(std::uint64_t{0}, N), [&](std::uint64_t before) -> Result<void> {
        const std::uint64_t n = before + 1;
        return halton_in(bases, n).transform([&](const auto& pt) {
            for (std::size_t j = 0; j < dimension; ++j) {
                const double v = pt[j] + shift[j];   // in [0, 2)
                x[j] = v >= 1.0 ? v - 1.0 : v;          // wrap mod 1 into [0, 1)
            }
            sum += f(std::span<const double>{x});
        });
    }).and_then([&]() -> Result<double> { return sum / static_cast<double>(N); });
}

// Reduce per-replication estimates (given in GLOBAL index order) into an RqmcResult. The sums
// run over the vector in its stored order, so callers that supply the estimates in index order
// 0..replications-1 get a result independent of thread/shard partitioning. PRECONDITION:
// estimates.size() == replications and replications >= 2 (checked by callers).
[[nodiscard]] auto rqmc_reduce_estimates(std::span<const double> estimates, std::uint64_t N,
                                         std::uint64_t replications) -> RqmcResult {
    // Mean and standard error of the independent per-replication estimates.
    double mean = 0.0;
    for (const double e : estimates) {
        mean += e;
    }
    mean /= static_cast<double>(replications);

    double sq = 0.0;
    for (const double e : estimates) {
        const double d = e - mean;
        sq += d * d;
    }
    const double variance = sq / static_cast<double>(replications - 1);  // Bessel-corrected
    const double std_error = std::sqrt(variance / static_cast<double>(replications));

    return RqmcResult{mean, std_error, N * replications, replications};
}

}  // namespace

auto rqmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N,
                    std::uint64_t replications, std::uint64_t seed) -> Result<RqmcResult> {
    if (dimension == 0 || N == 0 || replications < 2) {
        return make_error<RqmcResult>(MathError::domain_error);
    }
    if (too_much(dimension, N, replications)) {
        return make_error<RqmcResult>(MathError::not_implemented);
    }

    const Rng base = Rng::seeded(seed);
    std::vector<double> estimates;
    estimates.reserve(replications);

    return try_for_each(std::views::iota(std::uint64_t{0}, replications), [&](std::uint64_t r) -> Result<void> {
        return rqmc_replication_estimate(f, dimension, N, base, r).transform([&](const auto& e) { estimates.push_back(e); });
    }).and_then([&]() -> Result<RqmcResult> { return rqmc_reduce_estimates(estimates, N, replications); });
}

// --- Parallel point-batch integration ---------------------------------------

auto parallel_qmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N)
    -> Result<double> {
    if (dimension == 0 || N == 0) {
        return make_error<double>(MathError::domain_error);
    }
    if (too_much(dimension, N) || N > kMaxParallelPoints) {
        return make_error<double>(MathError::not_implemented);
    }

    // Evaluate the N Halton points (indices 1..N; index 0 = origin is skipped) in parallel.
    // transform_index is order-preserving: values[i] corresponds to Halton index i+1.
    const std::vector<std::uint64_t> bases = first_primes(dimension);
    const std::vector<Result<double>> values = parallel::transform_index(
        static_cast<std::size_t>(N), [&](std::size_t i) -> Result<double> {
            const std::uint64_t n = static_cast<std::uint64_t>(i) + 1;  // 1..N
            return halton_in(bases, n).and_then([&](const auto& pt) -> Result<double> { return f(std::span<const double>{pt}); });
        });

    // Accumulate in FIXED index order 1..N — bit-identical to the serial qmc_integrate sum.
    double sum = 0.0;
    return try_for_each(values, [&](const Result<double>& v) -> Result<void> {
        return v.transform([&](const auto& v) { sum += v; });
    }).and_then([&]() -> Result<double> { return sum / static_cast<double>(N); });
}

// --- Parallel RQMC ----------------------------------------------------------

auto parallel_rqmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N,
                             std::uint64_t replications, std::uint64_t seed)
    -> Result<RqmcResult> {
    if (dimension == 0 || N == 0 || replications < 2) {
        return make_error<RqmcResult>(MathError::domain_error);
    }
    if (too_much(dimension, N, replications)) {
        return make_error<RqmcResult>(MathError::not_implemented);
    }

    const Rng base = Rng::seeded(seed);

    // Each replication is an independent, pure task; transform_index preserves index order so
    // results[r] is replication r regardless of how the runtime scheduled the work. grain 1 makes
    // every (individually heavy: N point evaluations) replication its own fan-out task.
    const std::vector<Result<double>> results = parallel::transform_index(
        static_cast<std::size_t>(replications),
        [&](std::size_t r) -> Result<double> {
            return rqmc_replication_estimate(f, dimension, N, base, static_cast<std::uint64_t>(r));
        },
        std::size_t{1});

    // Propagate the FIRST error in index order (deterministic choice of error), else reduce.
    std::vector<double> estimates;
    estimates.reserve(replications);
    return try_for_each(results, [&](const Result<double>& res) -> Result<void> {
        return res.transform([&](const auto& res) { estimates.push_back(res); });
    }).and_then([&]() -> Result<RqmcResult> { return rqmc_reduce_estimates(estimates, N, replications); });
}

// --- Distributed sharding ---------------------------------------------------

auto rqmc_shard(const ScalarField& f, std::size_t dimension, std::uint64_t N,
                std::uint64_t total_replications, std::uint64_t shard_index,
                std::uint64_t num_shards, std::uint64_t seed) -> Result<RqmcShardResult> {
    if (dimension == 0 || N == 0 || num_shards == 0 || shard_index >= num_shards ||
        total_replications == 0) {
        return make_error<RqmcShardResult>(MathError::domain_error);
    }
    if (too_much(dimension, N, total_replications)) {
        return make_error<RqmcShardResult>(MathError::not_implemented);
    }

    const Rng base = Rng::seeded(seed);

    // Global replication indices this shard owns: strided (round-robin) i % num_shards == shard.
    std::vector<std::uint64_t> indices;
    for (std::uint64_t left = shard_index < total_replications ? total_replications - shard_index : 0; left > 0; left -= std::min(left, num_shards)) {
        indices.push_back(total_replications - left);
    }
    const std::uint64_t local_count = static_cast<std::uint64_t>(indices.size());

    // Compute each owned replication in parallel; transform_index preserves order so
    // results[k] is the estimate for the global index indices[k]. grain 1 = one task per
    // (heavy) replication.
    const std::vector<Result<double>> results = parallel::transform_index(
        indices.size(),
        [&](std::size_t k) -> Result<double> {
            return rqmc_replication_estimate(f, dimension, N, base, indices[k]);
        },
        std::size_t{1});

    std::vector<double> estimates;
    estimates.reserve(indices.size());
    return try_for_each(results, [&](const Result<double>& res) -> Result<void> {
        return res.transform([&](const auto& res) { estimates.push_back(res); });
    }).and_then([&]() -> Result<RqmcShardResult> {

        return RqmcShardResult{shard_index,          num_shards,        total_replications,
                               N,                    std::move(indices), std::move(estimates),
                               N * local_count};
    });
}

auto rqmc_reduce_shards(std::span<const RqmcShardResult> shards) -> Result<RqmcResult> {
    if (shards.empty()) {
        return make_error<RqmcResult>(MathError::domain_error);
    }

    const std::uint64_t total = shards.front().total_replications;
    const std::uint64_t N = shards.front().n_per_replication;
    if (total < 2 || N == 0) {  // < 2 replications cannot form a variance
        return make_error<RqmcResult>(MathError::domain_error);
    }

    // Scatter every shard's estimates into their canonical global slots, then read them back in
    // index order 0..total-1 — making the reduction independent of the partition.
    std::vector<std::optional<double>> slots(static_cast<std::size_t>(total));
    for (const RqmcShardResult& sh : shards) {
        if (sh.total_replications != total || sh.n_per_replication != N ||
            sh.replication_indices.size() != sh.estimates.size()) {
            return make_error<RqmcResult>(MathError::domain_error);
        }
        for (std::size_t k = 0; k < sh.replication_indices.size(); ++k) {
            const std::uint64_t idx = sh.replication_indices[k];
            if (idx >= total || slots[static_cast<std::size_t>(idx)].has_value()) {
                return make_error<RqmcResult>(MathError::domain_error);  // out of range / duplicate
            }
            slots[static_cast<std::size_t>(idx)] = sh.estimates[k];
        }
    }

    std::vector<double> estimates;
    estimates.reserve(static_cast<std::size_t>(total));
    for (const std::optional<double>& s : slots) {
        if (!s) {
            return make_error<RqmcResult>(MathError::domain_error);  // gap: incomplete coverage
        }
        estimates.push_back(*s);
    }

    return rqmc_reduce_estimates(estimates, N, total);
}

// --- Adaptive / iterative ---------------------------------------------------

auto adaptive_qmc(const ScalarField& f, std::size_t dimension, double tol, std::uint64_t max_points,
                  std::uint64_t replications, std::uint64_t seed) -> Result<AdaptiveResult> {
    if (dimension == 0 || tol < 0.0 || max_points == 0 || replications < 2) {
        return make_error<AdaptiveResult>(MathError::domain_error);
    }

    std::uint64_t n = 64;                 // starting point count per replication
    std::uint64_t cumulative = 0;         // total integrand evaluations spent
    double estimate = 0.0;
    double error = std::numeric_limits<double>::infinity();
    bool converged = false;
    std::uint64_t level = 0;

    bool done = false;
    return try_repeat([&] { return !done; }, [&]() -> Result<void> {
        // Decorrelate the shifts used at different refinement levels by folding the level into
        // the seed; within a level, rqmc_integrate splits per replication.
        return rqmc_integrate(f, dimension, n, replications, seed + level).and_then([&](const auto& r) -> Result<void> {
            estimate = r.estimate;
            error = r.error_estimate;
            cumulative += r.points_used;

            if (error <= tol) {
                converged = true;
                done = true;
                return {};
            }
            if (cumulative >= max_points) {
                done = true;
                return {};
            }
            // Guard the doubling against overflow; if we cannot grow further, stop.
            if (n > (std::numeric_limits<std::uint64_t>::max() >> 1U)) {
                done = true;
                return {};
            }
            n *= 2;
            ++level;
            return {};
        });
    }).and_then([&]() -> Result<AdaptiveResult> { return AdaptiveResult{estimate, error, cumulative, converged}; });
}

// --- Discrepancy ------------------------------------------------------------

auto l2_star_discrepancy(std::span<const std::vector<double>> points, std::size_t dimension)
    -> Result<double> {
    const std::size_t N = points.size();
    if (N == 0 || dimension == 0) {
        return make_error<double>(MathError::domain_error);
    }
    for (const std::vector<double>& p : points) {
        if (p.size() != dimension) {
            return make_error<double>(MathError::domain_error);
        }
    }

    // Warnock: D2*^2 = 3^-d - (2^{1-d}/N) Σ_i Π_k (1 - x_ik^2)
    //                        + (1/N^2) Σ_i Σ_j Π_k (1 - max(x_ik, x_jk)).
    double sum1 = 0.0;
    for (const std::vector<double>& p : points) {
        double prod = 1.0;
        for (const double xk : p) {
            prod *= (1.0 - xk * xk);
        }
        sum1 += prod;
    }

    // A total for each row keeps the rounding error of order N, where one running sum over the
    // N^2 terms has order N^2.
    double sum2 = 0.0;
    for (const std::vector<double>& pi : points) {
        double row = 0.0;
        for (const std::vector<double>& pj : points) {
            double prod = 1.0;
            for (std::size_t k = 0; k < dimension; ++k) {
                prod *= (1.0 - std::max(pi[k], pj[k]));
            }
            row += prod;
        }
        sum2 += row;
    }

    const double nd = static_cast<double>(N);
    const double d2 = std::pow(3.0, -static_cast<double>(dimension)) -
                      (std::pow(2.0, 1.0 - static_cast<double>(dimension)) / nd) * sum1 +
                      sum2 / (nd * nd);
    return std::sqrt(std::max(d2, 0.0));
}

auto l2_star_discrepancy_squared_exact(std::span<const std::vector<Rational>> points,
                                       std::size_t dimension) -> Result<Rational> {
    const std::size_t N = points.size();
    if (N == 0 || dimension == 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    for (const std::vector<Rational>& p : points) {
        if (p.size() != dimension) {
            return make_error<Rational>(MathError::domain_error);
        }
    }

    const Rational one = Rational::from_int(1);

    // s1 = Σ_i Π_k (1 - x_ik^2)
    Rational s1{};
    return try_for_each(points, [&](const std::vector<Rational>& p) -> Result<void> {
        Rational prod = one;
        return try_for_each(p, [&](const Rational& xk) -> Result<void> {
            return xk.multiply(xk).and_then([&](const auto& x2) { return one.subtract(x2); }).and_then([&](const auto& term) { return prod.multiply(term); }).transform(assign_to(prod));
        }).and_then([&] { return s1.add(prod); }).transform(assign_to(s1));
    }).and_then([&]() -> Result<Rational> {

        // s2 = Σ_i Σ_j Π_k (1 - max(x_ik, x_jk))
        Rational s2{};
        return try_for_each(points, [&](const std::vector<Rational>& pi) -> Result<void> {
            return try_for_each(points, [&](const std::vector<Rational>& pj) -> Result<void> {
                Rational prod = one;
                return try_for_each(std::views::iota(0UZ, dimension), [&](std::size_t k) -> Result<void> {
                    return rat_max(pi[k], pj[k]).and_then([&](const auto& mx) { return one.subtract(mx); }).and_then([&](const auto& term) { return prod.multiply(term); }).transform(assign_to(prod));
                }).and_then([&] { return s2.add(prod); }).transform(assign_to(s2));
            });
        }).and_then([&]() -> Result<Rational> {

            const std::uint32_t d = static_cast<std::uint32_t>(dimension);
            const std::int64_t n_i64 = static_cast<std::int64_t>(N);

            // 3^-d
            return int_pow_i64(3, d).and_then([&](const auto& three_pow) { return Rational::make(1, three_pow); }).and_then([&](const auto& inv3d) -> Result<Rational> {

                // coefficient 2^{1-d}/N = 2 / (2^d · N)
                return int_pow_i64(2, d).and_then([&](const auto& two_pow) { return mul_i64(two_pow, n_i64); }).and_then([&](const auto& denom2) { return Rational::make(2, denom2); }).and_then([&](const auto& coeff2) { return coeff2.multiply(s1); }).and_then([&](const auto& term2) -> Result<Rational> {

                    // 1/N^2
                    return mul_i64(n_i64, n_i64).and_then([&](const auto& n2) { return Rational::make(1, n2); }).and_then([&](const auto& invn2) { return invn2.multiply(s2); }).and_then([&](const auto& term3) -> Result<Rational> {

                        // 3^-d - term2 + term3
                        return inv3d.subtract(term2).and_then([&](const auto& d2a) -> Result<Rational> { return d2a.add(term3); });
                    });
                });
            });
        });
    });
}

}  // namespace nimblecas
