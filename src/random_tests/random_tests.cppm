// NimbleCAS random_tests: classical random number generators for study, their theory, and the
// statistical tests of random sequences.
// @author Olumuyiwa Oluwasanmi
//
// The generators here are old and weak on purpose: the tests find their faults. For simulations use
// nimblecas.rng. No test proves a sequence random; a p-value near 0 speaks against it, and one near
// 1 of a chi-squared test says that it is more even than chance allows.

export module nimblecas.random_tests;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::random_tests {

// ---- Generators --------------------------------------------------------------------------------

// next() returns a whole number from 0 to range() - 1.
template <class G>
concept Generator = requires(G g, const G& k) {
    { g.next() } -> std::same_as<std::uint64_t>;
    { k.range() } -> std::same_as<std::uint64_t>;
};
// `count` numbers, and the same divided by the range, so in [0, 1). overflow above kMostNumbers.
inline constexpr std::size_t kMostNumbers = std::size_t{1} << 27;
[[nodiscard]] auto take(Generator auto& g, std::size_t count) -> Result<std::vector<std::uint64_t>> {
    if (count > kMostNumbers) {
        return make_error<std::vector<std::uint64_t>>(MathError::overflow);
    }
    std::vector<std::uint64_t> out(count);
    std::ranges::generate(out, [&] { return g.next(); });
    return out;
}
[[nodiscard]] auto take_units(Generator auto& g, std::size_t count) -> Result<std::vector<double>> {
    // Rounding must not give 1.
    constexpr double kBelowOne = 1 - std::numeric_limits<double>::epsilon() / 2;
    return take(g, count).transform([&](const std::vector<std::uint64_t>& numbers) {
        const auto range = static_cast<double>(g.range());
        return numbers | std::views::transform([&](std::uint64_t x) { return std::min(kBelowOne, static_cast<double>(x) / range); }) |
               std::ranges::to<std::vector<double>>();
    });
}

// x -> (a x + c) mod m (3.2.1).
class LinearCongruential {
public:
    // domain_error unless 2 <= m <= 2^63 and a, c, x < m.
    [[nodiscard]] static auto make(std::uint64_t m, std::uint64_t a, std::uint64_t c, std::uint64_t x)
        -> Result<LinearCongruential>;
    auto next() -> std::uint64_t;  // the state after the step
    auto skip(std::uint64_t steps) -> void;  // in time O(lg steps)
    [[nodiscard]] auto range() const -> std::uint64_t { return m_; }
    [[nodiscard]] auto state() const -> std::uint64_t { return x_; }

private:
    LinearCongruential(std::uint64_t m, std::uint64_t a, std::uint64_t c, std::uint64_t x)
        : m_(m), a_(a), c_(c), x_(x) {}
    std::uint64_t m_, a_, c_, x_;
};

enum class LaggedOperation : std::uint8_t { add, subtract, multiply, exclusive_or };
// x[n] = x[n - long] op x[n - short] modulo 2^bits (3.2.2).
class LaggedFibonacci {
public:
    // The first values are those before the first output, the oldest one first; their number is the
    // long lag. domain_error unless 0 < short < long, 1 <= bits <= 63 and all values fit; for
    // multiply, all must be odd, and otherwise one must be.
    [[nodiscard]] static auto make(LaggedOperation op, std::size_t short_lag, unsigned bits,
                                   std::vector<std::uint64_t> first) -> Result<LaggedFibonacci>;
    auto next() -> std::uint64_t;
    [[nodiscard]] auto range() const -> std::uint64_t { return std::uint64_t{1} << bits_; }

private:
    LaggedFibonacci(LaggedOperation op, std::size_t short_lag, unsigned bits, std::vector<std::uint64_t> first)
        : op_(op), bits_(bits), last_(std::move(first)), near_(last_.size() - short_lag) {}
    LaggedOperation op_;
    unsigned bits_;
    std::vector<std::uint64_t> last_;  // the last values, in a circle
    std::size_t oldest_ = 0;
    std::size_t near_;                 // the place of x[n - short]
};

// x[n] = x[n - short] - x[n - long] - borrow modulo b, by Marsaglia and Zaman.
class SubtractWithBorrow {
public:
    // As for LaggedFibonacci. domain_error unless 2 <= b <= 2^63 and all values are below b.
    [[nodiscard]] static auto make(std::uint64_t b, std::size_t short_lag, std::vector<std::uint64_t> first,
                                   bool borrow = false) -> Result<SubtractWithBorrow>;
    auto next() -> std::uint64_t;
    [[nodiscard]] auto range() const -> std::uint64_t { return b_; }

private:
    SubtractWithBorrow(std::uint64_t b, std::size_t short_lag, std::vector<std::uint64_t> first, bool borrow)
        : b_(b), last_(std::move(first)), near_(last_.size() - short_lag), borrow_(borrow) {}
    std::uint64_t b_;
    std::vector<std::uint64_t> last_;
    std::size_t oldest_ = 0;
    std::size_t near_;
    bool borrow_;
};

// The difference of two congruential generators modulo the greater range (L'Ecuyer). Its period is
// the least common multiple of theirs, or a divisor of that.
class CombinedCongruential {
public:
    CombinedCongruential(LinearCongruential first, LinearCongruential second);
    auto next() -> std::uint64_t;
    [[nodiscard]] auto range() const -> std::uint64_t { return first_.range(); }

private:
    LinearCongruential first_;  // the one with the greater range
    LinearCongruential second_;
};

// Bays and Durham: a table of k values in which the last output chooses the next one.
template <Generator G>
class Shuffled {
public:
    // domain_error for a table without entries, overflow above kMostNumbers.
    [[nodiscard]] static auto make(G source, std::size_t entries) -> Result<Shuffled> {
        if (entries == 0) {
            return make_error<Shuffled>(MathError::domain_error);
        }
        return take(source, entries).transform([&](std::vector<std::uint64_t> table) { return Shuffled{std::move(source), std::move(table)}; });
    }
    auto next() -> std::uint64_t {
        const double share = static_cast<double>(last_) / static_cast<double>(range());
        // A generator that breaks its promise about the range gets the last entry.
        const auto place = share < 1 ? static_cast<std::size_t>(share * static_cast<double>(table_.size())) : table_.size() - 1;
        last_ = std::exchange(table_.at(std::min(place, table_.size() - 1)), source_.next());
        return last_;
    }
    [[nodiscard]] auto range() const -> std::uint64_t { return source_.range(); }

private:
    Shuffled(G source, std::vector<std::uint64_t> table) : source_(std::move(source)), table_(std::move(table)), last_(source_.next()) {}
    G source_;
    std::vector<std::uint64_t> table_;
    std::uint64_t last_;
};

// ---- Theory of the congruential generator --------------------------------------------------------

// Whether x -> (a x + c) mod m runs through all m values, by the theorem of Hull and Dobell.
// domain_error for m = 0.
[[nodiscard]] auto has_full_period(const BigInt& m, const BigInt& a, const BigInt& c) -> Result<bool>;
// The least s with (a - 1)^s = 0 modulo m, if there is one: small values mean bad generators
// (3.2.1.3).
[[nodiscard]] auto potency(const BigInt& m, const BigInt& a) -> Result<std::optional<std::size_t>>;

struct SpectralValue {
    std::size_t dimension{};
    BigInt nu_squared;            // 1 / nu is the greatest distance of parallel planes that hold all
    std::vector<BigInt> shortest; // points (x[n], ..., x[n + t - 1]) / m; the vector across them
    double merit{};               // pi^(t/2) nu^t / ((t/2)! m): above 0.1 passes, above 1 is good
};
// The spectral test for dimensions 2 to `most`, exactly (3.3.4). domain_error unless m > 1 and
// 2 <= most <= 10.
[[nodiscard]] auto spectral_test(const BigInt& m, const BigInt& a, std::size_t most)
    -> Result<std::vector<SpectralValue>>;

// ---- Empirical tests -----------------------------------------------------------------------------

struct TestResult {
    double statistic{};
    double degrees{};  // of freedom, for chi-squared statistics
    double p_value{};  // the probability of a value at least as great
};
// Pearson's statistic. domain_error unless the lists have the same length, at least 2, the
// probabilities are positive with sum 1, and every expected number is at least 5: below that the
// chi-squared distribution is no good approximation. This holds for all tests that use it.
[[nodiscard]] auto pearson_test(std::span<const std::size_t> counts, std::span<const double> probabilities)
    -> Result<TestResult>;

// In the tests below, `digits` are numbers below d and `units` are in [0, 1): domain_error otherwise.
// Left-over values at the end are not used.

// Each digit equally often.
[[nodiscard]] auto frequency_test(std::span<const std::uint64_t> digits, std::uint64_t d) -> Result<TestResult>;
// Each group of k digits equally often, without overlaps.
[[nodiscard]] auto serial_test(std::span<const std::uint64_t> digits, std::uint64_t d, std::size_t k = 2)
    -> Result<TestResult>;
// The numbers of values between visits to [low, high); lengths from `most` on count together.
[[nodiscard]] auto gap_test(std::span<const double> units, double low, double high, std::size_t most)
    -> Result<TestResult>;
// The number of different digits among k. Rare numbers are put together with their neighbours.
[[nodiscard]] auto poker_test(std::span<const std::uint64_t> digits, std::uint64_t d, std::size_t k)
    -> Result<TestResult>;
// The number of digits until all d have come; from `most` on they count together.
[[nodiscard]] auto coupon_collector_test(std::span<const std::uint64_t> digits, std::uint64_t d,
                                         std::size_t most) -> Result<TestResult>;
// The order of t values, all t! equally likely; t <= 8. Equal values are a domain_error.
[[nodiscard]] auto permutation_test(std::span<const double> units, std::size_t t) -> Result<TestResult>;
// The lengths of ascending runs; the value behind each run is thrown away, which makes the runs
// independent. From `most` on they count together.
[[nodiscard]] auto separate_runs_test(std::span<const double> units, std::size_t most = 6)
    -> Result<TestResult>;
// The lengths of all ascending runs, with the covariances of their numbers (3.3.2G). domain_error
// for fewer than 4000 values.
[[nodiscard]] auto runs_test(std::span<const double> units) -> Result<TestResult>;
// The greatest of t values, as a power that is uniform, in `cells` equal cells.
[[nodiscard]] auto maximum_test(std::span<const double> units, std::size_t t, std::size_t cells)
    -> Result<TestResult>;

struct CollisionResult {
    std::size_t collisions{};
    double at_most{};   // the exact probability of so many or fewer
    double at_least{};
};
// How often a value has come before, for n values below m. overflow above 2^22 values.
[[nodiscard]] auto collision_test(std::span<const std::uint64_t> cells, std::uint64_t m) -> Result<CollisionResult>;
// How many spacings of the sorted values on a circle of m days equal the one before in sorted
// order. The p-value is of the Poisson distribution with mean n^3 / 4m, a good approximation if m is
// large and the mean small.
[[nodiscard]] auto birthday_spacings_test(std::span<const std::uint64_t> days, std::uint64_t m)
    -> Result<TestResult>;

struct CorrelationResult {
    double coefficient{};
    double z{};        // deviations from its mean, -1/(n - 1)
    double p_value{};  // of both sides, by the normal distribution
};
// The circular serial correlation at a lag. domain_error unless n > 2 and 0 < 2 lag < n, since
// half a turn would count every pair twice; undefined_value for equal values, overflow for values
// whose differences do not fit.
[[nodiscard]] auto serial_correlation(std::span<const double> values, std::size_t lag = 1)
    -> Result<CorrelationResult>;

// ---- Probabilities used above --------------------------------------------------------------------

// overflow when these take more than 2^28 steps; so in the tests that use them.
// Entry r: that k random digits below d have r different values, for r = 0, ..., min(k, d).
// domain_error for d = 0.
[[nodiscard]] auto poker_probabilities(std::uint64_t d, std::size_t k) -> Result<std::vector<double>>;
// Entry i: that the set of d digits is complete after exactly d + i, for all lengths below `most`,
// and at last that it takes `most` or more. domain_error unless 0 < d < most.
[[nodiscard]] auto coupon_probabilities(std::uint64_t d, std::size_t most) -> Result<std::vector<double>>;
// Entry c: that n values below m have c collisions; at both ends, what is below 1e-20 is given
// as 0. domain_error for m = 0, overflow above 2^22 values.
[[nodiscard]] auto collision_probabilities(std::uint64_t m, std::size_t n) -> Result<std::vector<double>>;

}  // namespace nimblecas::random_tests
