// NimbleCAS random_sampling: samples, shuffles and draws from a list of weights.
// @author Olumuyiwa Oluwasanmi
//
// Every function takes its random numbers from an Rng, so equal seeds give equal results. "Each with
// the same chance" is meant exactly, for a generator whose 64-bit numbers are uniform.

export module nimblecas.random_sampling;

import std;
import nimblecas.core;
import nimblecas.rng;

export namespace nimblecas::sampling {

inline constexpr std::size_t kMostItems = std::size_t{1} << 27;  // overflow for longer results
using Indices = std::vector<std::size_t>;

// A number from 0 to bound - 1, each with the same chance: numbers of an incomplete last group are
// drawn again. domain_error for bound = 0.
[[nodiscard]] auto uniform_below(Rng& rng, std::uint64_t bound) -> Result<std::uint64_t>;

// ---- Order --------------------------------------------------------------------------------------

// Puts the elements into an order in which every one of the n! has the same chance (Fisher and
// Yates).
template <std::ranges::random_access_range R>
    requires std::ranges::sized_range<R> && std::permutable<std::ranges::iterator_t<R>>
auto shuffle_in_place(R&& range, Rng& rng) -> void {
    const auto first = std::ranges::begin(range);
    using D = std::ranges::range_difference_t<R>;
    for (std::uint64_t left = std::ranges::size(range); left > 1; --left) {
        std::ranges::iter_swap(first + static_cast<D>(left - 1), first + static_cast<D>(uniform_below(rng, left).value_or(0)));
    }
}
// A permutation of 0, ..., n-1: any one; one that is a single cycle (Sattolo), any of the (n-1)!; one
// without a fixed point, by refusal at the first one: about e shuffles. random_derangement is domain_error for
// n = 1. All three give overflow above kMostItems.
[[nodiscard]] auto random_permutation(Rng& rng, std::size_t n) -> Result<Indices>;
[[nodiscard]] auto random_cycle(Rng& rng, std::size_t n) -> Result<Indices>;
[[nodiscard]] auto random_derangement(Rng& rng, std::size_t n) -> Result<Indices>;

// ---- Samples ------------------------------------------------------------------------------------

// k of the numbers 0, ..., n-1, ascending; each set has the same chance. domain_error for k > n.
// Selection sampling looks at every number once (3.4.2, Algorithm S): time O(n).
[[nodiscard]] auto selection_sample(Rng& rng, std::size_t n, std::size_t k) -> Result<Indices>;
// Floyd's method: k random numbers and time O(k lg k), whatever n is.
[[nodiscard]] auto floyd_sample(Rng& rng, std::size_t n, std::size_t k) -> Result<Indices>;

// A sample of `capacity` of the elements offered so far, however many there will be (Waterman).
template <class T>
class Reservoir {
public:
    // domain_error for capacity 0, overflow above kMostItems.
    [[nodiscard]] static auto make(std::size_t capacity, Rng rng) -> Result<Reservoir> {
        return capacity == 0 || capacity > kMostItems
                   ? make_error<Reservoir>(capacity == 0 ? MathError::domain_error : MathError::overflow)
                   : Result<Reservoir>{Reservoir(capacity, rng)};
    }
    auto offer(T item) -> void {
        ++offered_;
        if (sample_.size() < capacity_) {
            sample_.push_back(std::move(item));
        } else if (const std::uint64_t place = uniform_below(rng_, offered_).value_or(0); place < capacity_) {
            sample_.at(place) = std::move(item);
        }
    }
    // Each set of elements has the same chance; their order means nothing.
    [[nodiscard]] auto sample() const -> const std::vector<T>& { return sample_; }
    [[nodiscard]] auto offered() const -> std::uint64_t { return offered_; }

private:
    Reservoir(std::size_t capacity, Rng rng) : capacity_(capacity), rng_(rng) {}
    std::size_t capacity_;
    Rng rng_;
    std::uint64_t offered_ = 0;
    std::vector<T> sample_;
};

// The same with weights (Efraimidis and Spirakis): the sample is distributed as if its elements were
// drawn one after the other, each with a chance in proportion to its weight among those left.
template <class T>
class WeightedReservoir {
public:
    [[nodiscard]] static auto make(std::size_t capacity, Rng rng) -> Result<WeightedReservoir> {
        return capacity == 0 || capacity > kMostItems
                   ? make_error<WeightedReservoir>(capacity == 0 ? MathError::domain_error : MathError::overflow)
                   : Result<WeightedReservoir>{WeightedReservoir(capacity, rng)};
    }
    // domain_error unless the weight is finite and not negative. Weight 0 is never taken.
    auto offer(T item, double weight) -> Result<void> {
        if (!std::isfinite(weight) || weight < 0) {
            return make_error<void>(MathError::domain_error);
        }
        if (weight > 0) {
            // An exponential time with this rate; the least ones win.
            const double time = -std::log1p(-rng_.next_unit()) / weight;
            if (kept_.size() < capacity_ || time < std::prev(kept_.end())->first) {
                kept_.emplace(time, std::move(item));
                if (kept_.size() > capacity_) {
                    kept_.erase(std::prev(kept_.end()));
                }
            }
        }
        return {};
    }
    // In the order in which they were "drawn".
    [[nodiscard]] auto sample() const -> std::vector<T> { return kept_ | std::views::values | std::ranges::to<std::vector<T>>(); }

private:
    WeightedReservoir(std::size_t capacity, Rng rng) : capacity_(capacity), rng_(rng) {}
    std::size_t capacity_;
    Rng rng_;
    std::multimap<double, T> kept_;
};

// ---- Discrete laws ------------------------------------------------------------------------------

// Draws from n weights in constant time (Walker's method of aliases, in Vose's form): n columns of
// the same height hold at most two of the numbers each.
class AliasTable {
public:
    // domain_error unless the weights are finite and not negative with a positive finite sum;
    // overflow above kMostItems.
    [[nodiscard]] static auto make(std::span<const double> weights) -> Result<AliasTable>;
    [[nodiscard]] auto draw(Rng& rng) const -> std::size_t;
    [[nodiscard]] auto size() const -> std::size_t { return columns_.size(); }
    // The chance of i that the table gives; it is weight / sum but for rounding. 0 above the last one.
    [[nodiscard]] auto probability(std::size_t i) const -> double;

private:
    struct Column {
        double share = 1;       // of the column's own number
        std::size_t other = 0;  // which has the rest
    };
    explicit AliasTable(std::vector<Column> columns) : columns_(std::move(columns)) {}
    std::vector<Column> columns_;
};

}  // namespace nimblecas::sampling
