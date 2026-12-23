// NimbleCAS sorting: the classical internal and external methods, selection, merging, networks.
// @author Olumuyiwa Oluwasanmi
//
// The sorts take a random access range, a strict weak order and a projection, and work in place:
//
//   sorting::heap_sort(people, std::ranges::greater{}, &Person::age);
//
// Each says whether it is stable. A comparator that is not a strict weak order gives a permutation
// of the input in an unspecified order, never an access out of range. The functions count nothing;
// measure() runs any of them and reports its comparisons and moves.
//
// Section numbers refer to Knuth, The Art of Computer Programming, volume 3.

export module nimblecas.sorting;

import std;
import nimblecas.core;

// ---- Building blocks on iterators ------------------------------------------------------------
namespace nimblecas::sorting::detail {

template <class It>
using Value = std::iter_value_t<It>;

// "a goes before b" on elements, from an order and a projection. Both outlive the call that made it.
template <class Less, class Proj>
[[nodiscard]] auto before(Less& less, Proj& proj) {
    return [&less, &proj](const auto& a, const auto& b) -> bool {
        return std::invoke(less, std::invoke(proj, a), std::invoke(proj, b));
    };
}

template <class It, class Before>
auto insertion(It first, It last, std::iter_difference_t<It> gap, const Before& goes_before) -> void {
    const auto n = last - first;
    for (auto i = gap; i < n; ++i) {
        Value<It> moving = std::ranges::iter_move(first + i);
        auto j = i;
        for (; j >= gap && goes_before(moving, *(first + (j - gap))); j -= gap) {
            *(first + j) = std::ranges::iter_move(first + (j - gap));
        }
        *(first + j) = std::move(moving);
    }
}

// The first position in [first, last) whose element goes after `value`.
template <class It, class T, class Before>
[[nodiscard]] auto upper(It first, It last, const T& value, const Before& goes_before) -> It {
    auto n = last - first;
    while (n > 0) {
        const auto half = n / 2;
        if (goes_before(value, *(first + half))) {
            n = half;
        } else {
            first += half + 1;
            n -= half + 1;
        }
    }
    return first;
}
// The first position whose element does not go before `value`.
template <class It, class T, class Before>
[[nodiscard]] auto lower(It first, It last, const T& value, const Before& goes_before) -> It {
    return upper(first, last, value,
                 [&](const auto& v, const auto& element) { return !goes_before(element, v); });
}

template <class It, class Before>
auto sift_down(It first, std::iter_difference_t<It> hole, std::iter_difference_t<It> n,
               const Before& goes_before) -> void {
    Value<It> moving = std::ranges::iter_move(first + hole);
    while (hole < n / 2) {
        auto child = 2 * hole + 1;
        if (child + 1 < n && goes_before(*(first + child), *(first + (child + 1)))) {
            ++child;
        }
        if (!goes_before(moving, *(first + child))) {
            break;
        }
        *(first + hole) = std::ranges::iter_move(first + child);
        hole = child;
    }
    *(first + hole) = std::move(moving);
}

// Floyd's variant: follow the larger children to a leaf without looking at the moving element,
// then climb. The moving element came from a leaf, so the climb is usually short.
template <class It, class Before>
auto sift_to_leaf(It first, std::iter_difference_t<It> top, std::iter_difference_t<It> n,
                  const Before& goes_before) -> void {
    Value<It> moving = std::ranges::iter_move(first + top);
    auto hole = top;
    while (hole < n / 2) {
        auto child = 2 * hole + 1;
        if (child + 1 < n && goes_before(*(first + child), *(first + (child + 1)))) {
            ++child;
        }
        *(first + hole) = std::ranges::iter_move(first + child);
        hole = child;
    }
    while (hole > top) {
        const auto parent = (hole - 1) / 2;
        if (!goes_before(*(first + parent), moving)) {
            break;
        }
        *(first + hole) = std::ranges::iter_move(first + parent);
        hole = parent;
    }
    *(first + hole) = std::move(moving);
}

// Puts the median of the first, middle and last elements first.
template <class It, class Before>
auto median_to_front(It first, It last, const Before& goes_before) -> void {
    const auto middle = first + (last - first) / 2;
    const auto end = last - 1;
    if (goes_before(*middle, *first)) {
        std::ranges::iter_swap(first, middle);
    }
    if (goes_before(*end, *middle)) {
        std::ranges::iter_swap(middle, end);
        if (goes_before(*middle, *first)) {
            std::ranges::iter_swap(first, middle);
        }
    }
    std::ranges::iter_swap(first, middle);
}

// Splits around the first element, and returns where it ends up. Both scans stop at elements equal
// to the pivot, which keeps the parts balanced when there are many.
template <class It, class Before>
[[nodiscard]] auto split(It first, It last, const Before& goes_before) -> It {
    auto i = first;
    auto j = last;
    while (true) {
        do {
            ++i;
        } while (i < last && goes_before(*i, *first));
        do {
            --j;
        } while (j > first && goes_before(*first, *j));
        if (i >= j) {
            break;
        }
        std::ranges::iter_swap(i, j);
    }
    std::ranges::iter_swap(first, j);
    return j;
}

template <class It, class Before>
auto quick(It first, It last, const Before& goes_before) -> void {
    constexpr std::iter_difference_t<It> kSmall = 9;
    while (last - first > kSmall) {
        median_to_front(first, last, goes_before);
        const auto pivot = split(first, last, goes_before);
        // Recurse into the smaller part only, so the depth is at most lg n.
        if (pivot - first < last - pivot) {
            quick(first, pivot, goes_before);
            first = pivot + 1;
        } else {
            quick(pivot + 1, last, goes_before);
            last = pivot;
        }
    }
    insertion(first, last, 1, goes_before);
}

// Merges [first, middle) and [middle, last) through a buffer that holds the left part.
template <class It, class Before>
auto merge_adjacent(It first, It middle, It last, std::vector<Value<It>>& buffer,
                    const Before& goes_before) -> void {
    buffer.clear();
    for (auto i = first; i != middle; ++i) {
        buffer.push_back(std::ranges::iter_move(i));
    }
    auto left = buffer.begin();
    auto out = first;
    while (left != buffer.end() && middle != last) {
        if (goes_before(*middle, *left)) {
            *out++ = std::ranges::iter_move(middle++);
        } else {
            *out++ = std::move(*left++);
        }
    }
    std::move(left, buffer.end(), out);
}

template <class It, class Before>
auto merge_top_down(It first, It last, std::vector<Value<It>>& buffer, const Before& goes_before)
    -> void {
    if (last - first < 2) {
        return;
    }
    const auto middle = first + (last - first) / 2;
    merge_top_down(first, middle, buffer, goes_before);
    merge_top_down(middle, last, buffer, goes_before);
    merge_adjacent(first, middle, last, buffer, goes_before);
}

// Merges without a buffer: halve the longer part, find where its middle belongs in the other, and
// rotate the two inner blocks past each other.
template <class It, class Before>
auto merge_by_rotation(It first, It middle, It last, const Before& goes_before) -> void {
    const auto left = middle - first;
    const auto right = last - middle;
    if (left == 0 || right == 0) {
        return;
    }
    if (left + right == 2) {
        if (goes_before(*middle, *first)) {
            std::ranges::iter_swap(first, middle);
        }
        return;
    }
    auto cut_left = first;
    auto cut_right = middle;
    if (left > right) {
        cut_left += left / 2;
        cut_right = lower(middle, last, *cut_left, goes_before);
    } else {
        cut_right += right / 2;
        cut_left = upper(first, middle, *cut_right, goes_before);
    }
    const auto joint = std::rotate(cut_left, middle, cut_right);
    merge_by_rotation(first, cut_left, joint, goes_before);
    merge_by_rotation(joint, cut_right, last, goes_before);
}

template <class It, class Before>
auto merge_in_place(It first, It last, const Before& goes_before) -> void {
    if (last - first < 2) {
        return;
    }
    const auto middle = first + (last - first) / 2;
    merge_in_place(first, middle, goes_before);
    merge_in_place(middle, last, goes_before);
    merge_by_rotation(first, middle, last, goes_before);
}

// The Ford-Johnson order of 0 .. n-1, given "element i goes before element j".
[[nodiscard]] auto ford_johnson(std::size_t n,
                                const std::function<bool(std::size_t, std::size_t)>& goes_before)
    -> std::vector<std::size_t>;

// The order of 0 .. n-1 by merging lists of links (5.2.4).
[[nodiscard]] auto merge_links(std::size_t n,
                               const std::function<bool(std::size_t, std::size_t)>& goes_before)
    -> std::vector<std::size_t>;

[[nodiscard]] auto is_order(std::span<const std::size_t> order, std::size_t n) -> bool;

// Leaves [first, last) with its element of rank k in place, in linear time for any input.
template <class It, class Before>
auto select_linear(It first, It last, std::iter_difference_t<It> k, const Before& goes_before)
    -> void {
    while (last - first > 10) {
        // Medians of the groups of five are gathered at the front, and their median is the pivot.
        auto medians = first;
        for (auto group = first; last - group >= 5; group += 5) {
            insertion(group, group + 5, 1, goes_before);
            std::ranges::iter_swap(medians++, group + 2);
        }
        const auto half = (medians - first) / 2;
        select_linear(first, medians, half, goes_before);
        std::ranges::iter_swap(first, first + half);
        const auto pivot = split(first, last, goes_before);
        const auto rank = pivot - first;
        if (k == rank) {
            return;
        }
        if (k < rank) {
            last = pivot;
        } else {
            first = pivot + 1;
            k -= rank + 1;
        }
    }
    insertion(first, last, 1, goes_before);
}

// A tournament of k players that remembers the loser of each match (5.4.1). After the winner's
// key changes, only the matches on its path to the root are replayed.
class LoserTree {
public:
    // beats(a, b) is asked for a != b and must be a total order of the players at each moment.
    template <class Beats>
    LoserTree(std::size_t players, const Beats& beats) : losers_(players) {
        std::vector<std::size_t> winners(2 * players);
        for (std::size_t i = 0; i < players; ++i) {
            winners.at(players + i) = i;
        }
        for (std::size_t node = players; node-- > 1;) {
            const auto a = winners.at(2 * node);
            const auto b = winners.at(2 * node + 1);
            const bool first_wins = beats(a, b);
            winners[node] = first_wins ? a : b;
            losers_[node] = first_wins ? b : a;
        }
        winner_ = players > 1 ? winners[1] : 0;
    }
    [[nodiscard]] auto winner() const -> std::size_t { return winner_; }
    template <class Beats>
    auto replay(const Beats& beats) -> void {
        for (auto node = (winner_ + losers_.size()) / 2; node > 0; node /= 2) {
            if (beats(losers_[node], winner_)) {
                std::swap(losers_[node], winner_);
            }
        }
    }

private:
    std::vector<std::size_t> losers_;
    std::size_t winner_{};
};

}  // namespace nimblecas::sorting::detail

export namespace nimblecas::sorting {

// A range the sorts accept, with an order and a projection.
template <class R, class Less, class Proj>
concept Sortable = std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
                   std::sortable<std::ranges::iterator_t<R>, Less, Proj>;
// A range that can be compared but not changed.
template <class R, class Less, class Proj>
concept Comparable =
    std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
    std::indirect_strict_weak_order<Less, std::projected<std::ranges::iterator_t<R>, Proj>>;

// An element type of the merging functions, which work on vectors and copy.
template <class T, class Less, class Proj>
concept Mergeable =
    std::copyable<T> &&
    std::indirect_strict_weak_order<
        Less, std::projected<std::ranges::iterator_t<const std::vector<T>>, Proj>>;

// ---- Sorting by comparison -------------------------------------------------------------------

// Straight insertion (5.2.1). Stable. n - 1 + (inversions) comparisons at most; the best of all
// for short or nearly sorted input.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto insertion_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto first = std::ranges::begin(range);
    detail::insertion(first, first + std::ranges::distance(range), 1, detail::before(less, proj));
}

// Insertion that finds each place by binary search. Stable. binary_insertion_comparisons(n)
// comparisons at most, but as many moves as straight insertion.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto binary_insertion_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto last = first + std::ranges::distance(range);
    for (auto i = first; i != last; ++i) {
        const auto place = detail::upper(first, i, *i, goes_before);
        std::ranges::range_value_t<R> moving = std::ranges::iter_move(i);
        std::move_backward(place, i, i + 1);
        *place = std::move(moving);
    }
}

// Diminishing increment sorting (5.2.1): a pass of insertion for each gap. Not stable. domain_error
// unless every gap is positive and the last one is 1. See the gap sequences below.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto shell_sort(R&& range, std::span<const std::size_t> gaps, Less less = {}, Proj proj = {})
    -> Result<void> {
    if (gaps.empty() || gaps.back() != 1 || std::ranges::contains(gaps, std::size_t{0})) {
        return make_error<void>(MathError::domain_error);
    }
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    for (const std::size_t gap : gaps) {
        if (gap < static_cast<std::size_t>(n)) {
            detail::insertion(first, first + n, static_cast<std::ranges::range_difference_t<R>>(gap),
                              detail::before(less, proj));
        }
    }
    return {};
}

// Straight selection (5.2.3). Not stable. n(n-1)/2 comparisons and at most n - 1 exchanges.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto selection_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto last = first + std::ranges::distance(range);
    for (auto i = first; i != last; ++i) {
        auto least = i;
        for (auto j = i + 1; j < last; ++j) {
            least = goes_before(*j, *least) ? j : least;
        }
        if (least != i) {
            std::ranges::iter_swap(i, least);
        }
    }
}

// Exchange of neighbours (5.2.2), each pass ending where the previous one last exchanged. Stable.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto bubble_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    auto bound = std::ranges::distance(range);
    while (bound > 1) {
        std::ranges::range_difference_t<R> last_exchange = 0;
        for (std::ranges::range_difference_t<R> j = 1; j < bound; ++j) {
            if (goes_before(*(first + j), *(first + (j - 1)))) {
                std::ranges::iter_swap(first + (j - 1), first + j);
                last_exchange = j;
            }
        }
        bound = last_exchange;
    }
}

// Partition exchange with the median of three as pivot, and insertion for short parts (5.2.2). Not
// stable. About 1.2 n lg n comparisons on average, of order n^2 at worst; the depth of recursion
// is at most lg n for every input.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto quick_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto first = std::ranges::begin(range);
    detail::quick(first, first + std::ranges::distance(range), detail::before(less, proj));
}

// Heapsort (5.2.3). Not stable. At most about 2 n lg n comparisons, no extra storage.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto heap_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    for (auto i = n / 2; i-- > 0;) {
        detail::sift_down(first, i, n, goes_before);
    }
    for (auto end = n - 1; end > 0; --end) {
        std::ranges::iter_swap(first, first + end);
        detail::sift_down(first, 0, end, goes_before);
    }
}

// Heapsort that sends each hole to a leaf before it looks at the element to place. Not stable.
// Close to n lg n comparisons on average.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto bottom_up_heap_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    for (auto i = n / 2; i-- > 0;) {
        detail::sift_to_leaf(first, i, n, goes_before);
    }
    for (auto end = n - 1; end > 0; --end) {
        std::ranges::iter_swap(first, first + end);
        detail::sift_to_leaf(first, 0, end, goes_before);
    }
}

// Two-way merging of halves (5.2.4), with room for half of the elements. Stable.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto merge_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    std::vector<std::ranges::range_value_t<R>> buffer;
    const auto first = std::ranges::begin(range);
    detail::merge_top_down(first, first + std::ranges::distance(range), buffer,
                           detail::before(less, proj));
}

// Merging of the ascending runs that the input already has (5.2.4). Stable. n - 1 comparisons when
// the input is sorted.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto natural_merge_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    std::vector<std::ranges::range_difference_t<R>> ends{0};
    for (std::ranges::range_difference_t<R> i = 1; i < n; ++i) {
        if (goes_before(*(first + i), *(first + (i - 1)))) {
            ends.push_back(i);
        }
    }
    ends.push_back(n);
    std::vector<std::ranges::range_value_t<R>> buffer;
    while (ends.size() > 2) {
        std::vector<std::ranges::range_difference_t<R>> next{0};
        for (std::size_t i = 2; i < ends.size(); i += 2) {
            detail::merge_adjacent(first + ends.at(i - 2), first + ends.at(i - 1), first + ends[i],
                                   buffer, goes_before);
            next.push_back(ends[i]);
        }
        if (ends.size() % 2 == 0) {
            next.push_back(ends.back());
        }
        ends = std::move(next);
    }
}

// Merging by rotations, with no storage beyond a stack of depth O(lg n). Stable. O(n lg^2 n) moves.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto in_place_merge_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto first = std::ranges::begin(range);
    detail::merge_in_place(first, first + std::ranges::distance(range), detail::before(less, proj));
}

// The positions of the elements in sorted order, equal elements in their original order; the range
// is not changed. List merging (5.2.4): the elements are only compared.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Comparable<R, Less, Proj>
[[nodiscard]] auto sorted_order(R&& range, Less less = {}, Proj proj = {})
    -> std::vector<std::size_t> {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    using D = std::ranges::range_difference_t<R>;
    return detail::merge_links(static_cast<std::size_t>(std::ranges::distance(range)),
                               [&](std::size_t i, std::size_t j) {
                                   return goes_before(*(first + static_cast<D>(i)),
                                                      *(first + static_cast<D>(j)));
                               });
}

// Moves element order[i] to position i, for every i, along the cycles of the permutation.
// domain_error, and no change, unless `order` is a permutation of the positions.
template <std::ranges::random_access_range R>
    requires std::ranges::sized_range<R> && std::permutable<std::ranges::iterator_t<R>>
auto rearrange(R&& range, std::span<const std::size_t> order) -> Result<void> {
    const auto n = static_cast<std::size_t>(std::ranges::distance(range));
    if (!detail::is_order(order, n)) {
        return make_error<void>(MathError::domain_error);
    }
    using D = std::ranges::range_difference_t<R>;
    const auto first = std::ranges::begin(range);
    std::vector<bool> done(n);
    for (std::size_t start = 0; start < n; ++start) {
        if (done[start] || order[start] == start) {
            continue;
        }
        std::ranges::range_value_t<R> moving = std::ranges::iter_move(first + static_cast<D>(start));
        auto hole = start;
        for (; order[hole] != start; hole = order[hole]) {
            *(first + static_cast<D>(hole)) =
                std::ranges::iter_move(first + static_cast<D>(order[hole]));
            done[hole] = true;
        }
        *(first + static_cast<D>(hole)) = std::move(moving);
        done[hole] = true;
    }
    return {};
}

// Merge insertion of Ford and Johnson (5.3.1): never more than merge_insertion_comparisons(n)
// comparisons, the least possible for n <= 22. Not stable. The bookkeeping is of order n^2, so it
// is for short inputs with costly comparisons.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto merge_insertion_sort(R&& range, Less less = {}, Proj proj = {}) -> void {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    using D = std::ranges::range_difference_t<R>;
    const auto order = detail::ford_johnson(static_cast<std::size_t>(std::ranges::distance(range)),
                                            [&](std::size_t i, std::size_t j) {
                                                return goes_before(*(first + static_cast<D>(i)),
                                                                   *(first + static_cast<D>(j)));
                                            });
    // The order is a permutation by construction, so this cannot fail.
    static_cast<void>(rearrange(range, order));
}

// ---- Sorting by distribution -----------------------------------------------------------------

// Distribution counting (5.2). Stable. domain_error, and no change, when a key is negative or not
// below `keys`; overflow for more than kMaxKeys keys.
inline constexpr std::size_t kMaxKeys = std::size_t{1} << 26;
template <class R, class Key = std::identity>
    requires std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
             std::permutable<std::ranges::iterator_t<R>> &&
             std::integral<std::remove_cvref_t<
                 std::indirect_result_t<Key&, std::ranges::iterator_t<R>>>>
auto counting_sort(R&& range, std::size_t keys, Key key = {}) -> Result<void> {
    using D = std::ranges::range_difference_t<R>;
    if (keys > kMaxKeys) {
        return make_error<void>(MathError::overflow);
    }
    std::vector<std::size_t> ends(keys);
    for (const auto& element : range) {
        const auto k = std::invoke(key, element);
        if (std::cmp_less(k, 0) || std::cmp_greater_equal(k, keys)) {
            return make_error<void>(MathError::domain_error);
        }
        ++ends.at(static_cast<std::size_t>(k));
    }
    std::exclusive_scan(ends.begin(), ends.end(), ends.begin(), std::size_t{0});
    std::vector<std::size_t> order(static_cast<std::size_t>(std::ranges::distance(range)));
    const auto first = std::ranges::begin(range);
    for (std::size_t i = 0; i < order.size(); ++i) {
        const auto k = static_cast<std::size_t>(std::invoke(key, *(first + static_cast<D>(i))));
        order.at(ends.at(k)++) = i;
    }
    return rearrange(range, order);
}

// Radix sorting from the least significant digit (5.2.5), digit_bits bits at a time. Stable. The
// key is an unsigned integer. domain_error unless 1 <= digit_bits <= 16.
template <class R, class Key = std::identity>
    requires std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
             std::permutable<std::ranges::iterator_t<R>> &&
             std::unsigned_integral<std::remove_cvref_t<
                 std::indirect_result_t<Key&, std::ranges::iterator_t<R>>>>
auto radix_sort(R&& range, int digit_bits = 8, Key key = {}) -> Result<void> {
    if (digit_bits < 1 || digit_bits > 16) {
        return make_error<void>(MathError::domain_error);
    }
    std::uint64_t used = 0;
    for (const auto& element : range) {
        used |= static_cast<std::uint64_t>(std::invoke(key, element));
    }
    const std::uint64_t mask = (std::uint64_t{1} << digit_bits) - 1;
    // Passes above the highest bit in use would change nothing.
    for (int shift = 0; shift < 64 && (used >> shift) != 0; shift += digit_bits) {
        const auto digit = [&](const auto& element) -> std::uint64_t {
            return (static_cast<std::uint64_t>(std::invoke(key, element)) >> shift) & mask;
        };
        if (const auto pass = counting_sort(range, std::size_t{1} << digit_bits, digit); !pass) {
            return pass;
        }
    }
    return {};
}

// Radix exchange (5.2.2): partition on the bits of an unsigned key, from the most significant. In
// place, not stable.
template <class R, class Key = std::identity>
    requires std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
             std::permutable<std::ranges::iterator_t<R>> &&
             std::unsigned_integral<std::remove_cvref_t<
                 std::indirect_result_t<Key&, std::ranges::iterator_t<R>>>>
auto radix_exchange_sort(R&& range, Key key = {}) -> void {
    struct Part {
        std::ranges::iterator_t<R> first;
        std::ranges::iterator_t<R> last;
        int bit;
    };
    const auto first = std::ranges::begin(range);
    std::vector<Part> parts{{first, first + std::ranges::distance(range), 63}};
    while (!parts.empty()) {
        const Part part = parts.back();
        parts.pop_back();
        if (part.last - part.first < 2 || part.bit < 0) {
            continue;
        }
        const auto zero = [&](const auto& element) {
            return ((static_cast<std::uint64_t>(std::invoke(key, element)) >> part.bit) & 1U) == 0;
        };
        const auto middle = std::partition(part.first, part.last, zero);
        parts.push_back({part.first, middle, part.bit - 1});
        parts.push_back({middle, part.last, part.bit - 1});
    }
}

// Distribution into n equal parts of [0, 1), then insertion. Stable. Linear on average for uniform
// keys. domain_error, and no change, when a key lies outside [0, 1) or is NaN.
template <class R, class Key = std::identity>
    requires std::ranges::random_access_range<R> && std::ranges::sized_range<R> &&
             std::permutable<std::ranges::iterator_t<R>> &&
             std::floating_point<std::remove_cvref_t<
                 std::indirect_result_t<Key&, std::ranges::iterator_t<R>>>>
auto bucket_sort(R&& range, Key key = {}) -> Result<void> {
    const auto inside = [&](const auto& element) {
        const auto k = std::invoke(key, element);
        return k >= 0 && k < 1;
    };
    if (!std::ranges::all_of(range, inside)) {
        return make_error<void>(MathError::domain_error);
    }
    const auto n = static_cast<std::size_t>(std::ranges::distance(range));
    const auto bucket = [&](const auto& element) -> std::size_t {
        // Rounding can carry a key just below 1 to n.
        return std::min(n - 1, static_cast<std::size_t>(std::invoke(key, element) *
                                                        static_cast<double>(n)));
    };
    return counting_sort(range, n, bucket).transform([&] {
        insertion_sort(range, std::ranges::less{}, std::ref(key));
    });
}

// ---- Selection -------------------------------------------------------------------------------

// The element of rank k, counted from 0, by partition exchange on one side only (5.3.3). Leaves it
// at position k, nothing after it going before it and nothing before it going after it. Linear on
// average. domain_error unless k < n.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj> && std::copyable<std::ranges::range_value_t<R>>
auto quick_select(R&& range, std::size_t k, Less less = {}, Proj proj = {})
    -> Result<std::ranges::range_value_t<R>> {
    using T = std::ranges::range_value_t<R>;
    const auto goes_before = detail::before(less, proj);
    auto first = std::ranges::begin(range);
    auto last = first + std::ranges::distance(range);
    if (k >= static_cast<std::size_t>(last - first)) {
        return make_error<T>(MathError::domain_error);
    }
    const auto target = first + static_cast<std::ranges::range_difference_t<R>>(k);
    while (last - first > 3) {
        detail::median_to_front(first, last, goes_before);
        const auto pivot = detail::split(first, last, goes_before);
        if (pivot == target) {
            return *target;
        }
        (target < pivot ? last : first) = target < pivot ? pivot : pivot + 1;
    }
    detail::insertion(first, last, 1, goes_before);
    return *target;
}

// The same with the median of the medians of five as pivot: linear for every input, with a larger
// constant.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj> && std::copyable<std::ranges::range_value_t<R>>
auto median_of_medians_select(R&& range, std::size_t k, Less less = {}, Proj proj = {})
    -> Result<std::ranges::range_value_t<R>> {
    using T = std::ranges::range_value_t<R>;
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    if (k >= static_cast<std::size_t>(n)) {
        return make_error<T>(MathError::domain_error);
    }
    const auto rank = static_cast<std::ranges::range_difference_t<R>>(k);
    detail::select_linear(first, first + n, rank, detail::before(less, proj));
    return T(*(first + rank));
}

// The first least and the last greatest element, with ceil(3n/2) - 2 comparisons, the fewest
// possible. domain_error for an empty range.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Comparable<R, Less, Proj> && std::copyable<std::ranges::range_value_t<R>>
[[nodiscard]] auto min_and_max(R&& range, Less less = {}, Proj proj = {})
    -> Result<std::pair<std::ranges::range_value_t<R>, std::ranges::range_value_t<R>>> {
    using T = std::ranges::range_value_t<R>;
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    if (n == 0) {
        return make_error<std::pair<T, T>>(MathError::domain_error);
    }
    auto least = first;
    auto greatest = first;
    auto i = first + n % 2;
    if (n % 2 == 0) {
        (goes_before(*(first + 1), *first) ? least : greatest) = first + 1;
        i = first + 2;
    }
    for (const auto last = first + n; i != last; i += 2) {
        const bool swapped = goes_before(*(i + 1), *i);
        const auto low = swapped ? i + 1 : i;
        const auto high = swapped ? i : i + 1;
        least = goes_before(*low, *least) ? low : least;
        greatest = goes_before(*high, *greatest) ? greatest : high;
    }
    return std::pair<T, T>{*least, *greatest};
}

// The least element and the least of the others, by a knockout tournament: at most
// n - 2 + ceil(lg n) comparisons, the fewest possible (5.3.3). domain_error for fewer than two.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Comparable<R, Less, Proj> && std::copyable<std::ranges::range_value_t<R>>
[[nodiscard]] auto least_two(R&& range, Less less = {}, Proj proj = {})
    -> Result<std::pair<std::ranges::range_value_t<R>, std::ranges::range_value_t<R>>> {
    using T = std::ranges::range_value_t<R>;
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    const auto n = std::ranges::distance(range);
    if (n < 2) {
        return make_error<std::pair<T, T>>(MathError::domain_error);
    }
    struct Player {
        std::ranges::iterator_t<R> at;
        std::vector<std::ranges::iterator_t<R>> beaten;
    };
    std::vector<Player> players;
    for (auto i = first; i != first + n; ++i) {
        players.push_back({i, {}});
    }
    while (players.size() > 1) {
        std::vector<Player> winners;
        for (auto p = players.begin(); p != players.end(); ++p) {
            Player winner = std::move(*p);
            if (std::next(p) != players.end()) {
                Player other = std::move(*++p);
                if (goes_before(*other.at, *winner.at)) {
                    std::swap(winner, other);
                }
                winner.beaten.push_back(other.at);
            }
            winners.push_back(std::move(winner));
        }
        players = std::move(winners);
    }
    // Only an element that lost to the least one can be second.
    const Player& champion = players.front();
    auto second = champion.beaten.front();
    for (const auto candidate : champion.beaten | std::views::drop(1)) {
        second = goes_before(*candidate, *second) ? candidate : second;
    }
    return std::pair<T, T>{*champion.at, *second};
}

// ---- Merging and external sorting ------------------------------------------------------------

// Merges two sorted sequences of lengths m <= n by the binary merging of Hwang and Lin (5.3.2),
// which needs few comparisons when the lengths are very different. Stable: a before b. Input that is
// not sorted gives some permutation of all the elements.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto binary_merge(const std::vector<T>& a, const std::vector<T>& b, Less less = {},
                                Proj proj = {}) -> std::vector<T> {
    const auto goes_before = detail::before(less, proj);
    std::vector<T> reversed;  // built from the greatest element down
    reversed.reserve(a.size() + b.size());
    auto a_end = a.end();
    auto b_end = b.end();
    // Places the last element of the shorter part in the longer one. after(x, y): x goes behind y.
    const auto step = [&](const auto& short_begin, auto& short_end, const auto& long_begin,
                          auto& long_end, const auto& goes_behind) {
        const auto m = static_cast<std::size_t>(short_end - short_begin);
        const auto n = static_cast<std::size_t>(long_end - long_begin);
        const auto block =
            static_cast<std::ptrdiff_t>(std::size_t{1} << (std::bit_width(n / m) - 1));
        const auto& last = *std::prev(short_end);
        if (goes_behind(*(long_end - block), last)) {
            // The whole block is behind the last element.
            for (std::ptrdiff_t i = 0; i < block; ++i) {
                reversed.push_back(*--long_end);
            }
            return;
        }
        auto low = long_end - block + 1;  // the first position that can be behind
        auto high = long_end;
        while (low < high) {
            const auto middle = low + (high - low) / 2;
            if (goes_behind(*middle, last)) {
                high = middle;
            } else {
                low = middle + 1;
            }
        }
        while (long_end != low) {
            reversed.push_back(*--long_end);
        }
        reversed.push_back(last);
        --short_end;
    };
    while (a_end != a.begin() && b_end != b.begin()) {
        if (a_end - a.begin() <= b_end - b.begin()) {
            step(a.begin(), a_end, b.begin(), b_end,
                 [&](const T& from_b, const T& from_a) { return !goes_before(from_b, from_a); });
        } else {
            step(b.begin(), b_end, a.begin(), a_end,
                 [&](const T& from_a, const T& from_b) { return goes_before(from_b, from_a); });
        }
    }
    while (a_end != a.begin()) {
        reversed.push_back(*--a_end);
    }
    while (b_end != b.begin()) {
        reversed.push_back(*--b_end);
    }
    std::ranges::reverse(reversed);
    return reversed;
}

// Merges any number of sorted runs with a tournament of losers (5.4.1): at most ceil(lg k)
// comparisons for each element. Stable: equal elements come out in the order of their runs.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto k_way_merge(const std::vector<std::vector<T>>& runs, Less less = {},
                               Proj proj = {}) -> std::vector<T> {
    const auto goes_before = detail::before(less, proj);
    std::vector<T> out;
    if (runs.empty()) {
        return out;
    }
    std::size_t total = 0;
    std::vector<typename std::vector<T>::const_iterator> heads;
    for (const auto& run : runs) {
        heads.push_back(run.begin());
        total += run.size();
    }
    const auto beats = [&](std::size_t i, std::size_t j) {
        if (heads[i] == runs[i].end() || heads[j] == runs[j].end()) {
            return heads[i] != runs[i].end() || (heads[j] == runs[j].end() && i < j);
        }
        // One comparison decides, the lower run winning a tie.
        return i < j ? !goes_before(*heads[j], *heads[i]) : goes_before(*heads[i], *heads[j]);
    };
    out.reserve(total);
    detail::LoserTree tournament(runs.size(), beats);
    while (out.size() < total) {
        out.push_back(*heads.at(tournament.winner())++);
        tournament.replay(beats);
    }
    return out;
}

// Splits a sequence into sorted runs with room for `memory` elements (5.4.1). The runs are about
// 2 * memory long for random input, and there is one run when every element has fewer than `memory`
// greater ones before it. k_way_merge of the runs is a stable sort. domain_error for
// memory = 0.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto replacement_selection(const std::vector<T>& values, std::size_t memory,
                                         Less less = {}, Proj proj = {})
    -> Result<std::vector<std::vector<T>>> {
    if (memory == 0) {
        return make_error<std::vector<std::vector<T>>>(MathError::domain_error);
    }
    const auto goes_before = detail::before(less, proj);
    struct Entry {
        std::size_t run;
        std::size_t at;
    };
    // The heap keeps the entry to write next in front: by run, then value, then arrival.
    const auto later = [&](const Entry& x, const Entry& y) {
        if (x.run != y.run) {
            return x.run > y.run;
        }
        if (goes_before(values[y.at], values[x.at])) {
            return true;
        }
        return !goes_before(values[x.at], values[y.at]) && x.at > y.at;
    };
    std::vector<Entry> heap;
    std::size_t next = 0;
    for (; next < std::min(memory, values.size()); ++next) {
        heap.push_back({0, next});
    }
    std::ranges::make_heap(heap, later);
    std::vector<std::vector<T>> runs;
    while (!heap.empty()) {
        std::ranges::pop_heap(heap, later);
        const Entry out = heap.back();
        heap.pop_back();
        if (out.run >= runs.size()) {
            runs.emplace_back();
        }
        runs.back().push_back(values[out.at]);
        if (next < values.size()) {
            const bool fits = !goes_before(values[next], values[out.at]);
            heap.push_back({fits ? out.run : out.run + 1, next++});
            std::ranges::push_heap(heap, later);
        }
    }
    return runs;
}

// What a merge on simulated tapes did.
template <class T>
struct TapeMerge {
    std::vector<T> values;
    std::size_t phases{};         // a phase ends when an input tape becomes empty
    std::size_t dummy_runs{};     // empty runs added to reach a perfect distribution
    std::size_t elements_moved{};  // elements written during the merging
};

// Runs on each of tapes - 1 input tapes of a perfect polyphase distribution of the given level
// (5.4.2): 1, 0, ..., 0 at level 0. domain_error for fewer than 3 tapes; overflow for more than
// kMaxTapes or when a number does not fit.
inline constexpr std::size_t kMaxTapes = 4096;
[[nodiscard]] auto polyphase_distribution(std::size_t level, std::size_t tapes)
    -> Result<std::vector<std::uint64_t>>;

// How runs are laid out before a polyphase merge: for each input tape its real and dummy runs.
struct PolyphaseLayout {
    std::vector<std::vector<std::size_t>> runs;  // indices of the runs on each tape
    std::vector<std::size_t> dummies;
};
// Spreads `runs` runs and the dummies needed over tapes - 1 tapes (5.4.2). domain_error for fewer
// than 3 tapes; overflow for more than kMaxTapes tapes or 2^24 runs.
[[nodiscard]] auto polyphase_layout(std::size_t runs, std::size_t tapes) -> Result<PolyphaseLayout>;

// Polyphase merging of sorted runs on `tapes` simulated tapes (5.4.2): each phase merges from all
// tapes but one onto that one, until the shortest is empty. Not stable. domain_error for fewer than
// 3 tapes; overflow as for polyphase_layout.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto polyphase_merge(const std::vector<std::vector<T>>& runs, std::size_t tapes,
                                   Less less = {}, Proj proj = {}) -> Result<TapeMerge<T>> {
    return polyphase_layout(runs.size(), tapes).transform([&](const PolyphaseLayout& layout) {
        TapeMerge<T> report;
        // A tape is a queue of runs; an empty optional stands for a dummy run.
        using Tape = std::deque<std::optional<std::vector<T>>>;
        std::vector<Tape> tape;
        for (std::size_t i = 0; i < layout.runs.size(); ++i) {
            tape.emplace_back(layout.dummies.at(i), std::nullopt);
            report.dummy_runs += layout.dummies.at(i);
            for (const std::size_t r : layout.runs[i]) {
                tape.back().emplace_back(runs.at(r));
            }
        }
        const auto is_empty = [](const Tape& t) { return t.empty(); };
        const auto left = [&] {
            return std::ranges::fold_left(tape, std::size_t{0},
                                          [](std::size_t n, const Tape& t) { return n + t.size(); });
        };
        while (left() > 1) {
            ++report.phases;
            Tape output;
            while (std::ranges::none_of(tape, is_empty)) {
                std::vector<std::vector<T>> inputs;
                for (Tape& t : tape) {
                    if (t.front()) {
                        inputs.push_back(std::move(*t.front()));
                    }
                    t.pop_front();
                }
                if (inputs.empty()) {
                    output.emplace_back(std::nullopt);
                    continue;
                }
                output.emplace_back(k_way_merge(inputs, std::ref(less), std::ref(proj)));
                report.elements_moved += output.back()->size();
            }
            *std::ranges::find_if(tape, is_empty) = std::move(output);
        }
        for (Tape& t : tape) {
            if (!t.empty() && t.front()) {
                report.values = std::move(*t.front());
            }
        }
        return report;
    });
}

// The same for the cascade merge (5.4.3), in which one pass merges from all input tapes until the
// shortest is empty, then from the others onto that one, and so on; the last tape stays as it is.
// Better than the polyphase merge from about six tapes on. Same errors.
[[nodiscard]] auto cascade_distribution(std::size_t level, std::size_t tapes)
    -> Result<std::vector<std::uint64_t>>;
[[nodiscard]] auto cascade_layout(std::size_t runs, std::size_t tapes) -> Result<PolyphaseLayout>;
// `phases` counts the passes.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto cascade_merge(const std::vector<std::vector<T>>& runs, std::size_t tapes,
                                 Less less = {}, Proj proj = {}) -> Result<TapeMerge<T>> {
    return cascade_layout(runs.size(), tapes).transform([&](const PolyphaseLayout& layout) {
        TapeMerge<T> report;
        using Tape = std::deque<std::optional<std::vector<T>>>;  // an empty optional is a dummy run
        std::vector<Tape> tape;  // the longest first
        for (std::size_t i = 0; i < layout.runs.size(); ++i) {
            tape.emplace_back(layout.dummies.at(i), std::nullopt);
            report.dummy_runs += layout.dummies.at(i);
            for (const std::size_t r : layout.runs[i]) {
                tape.back().emplace_back(runs.at(r));
            }
        }
        while (std::ranges::fold_left(tape, std::size_t{0}, [](std::size_t n, const Tape& t) { return n + t.size(); }) > 1) {
            ++report.phases;
            std::vector<Tape> written;
            for (; !tape.empty(); tape.pop_back()) {
                if (tape.size() == 1) {
                    written.push_back(std::move(tape.back()));
                    continue;
                }
                Tape output;
                while (!tape.back().empty()) {
                    std::vector<std::vector<T>> inputs;
                    for (Tape& t : tape) {
                        if (t.front()) {
                            inputs.push_back(std::move(*t.front()));
                        }
                        t.pop_front();
                    }
                    if (inputs.empty()) {
                        output.emplace_back(std::nullopt);
                        continue;
                    }
                    output.emplace_back(k_way_merge(inputs, std::ref(less), std::ref(proj)));
                    report.elements_moved += output.back()->size();
                }
                written.push_back(std::move(output));
            }
            tape = std::move(written);
        }
        for (Tape& t : tape) {
            if (!t.empty() && t.front()) {
                report.values = std::move(*t.front());
            }
        }
        return report;
    });
}

struct ExternalSortOptions {
    std::size_t memory{1024};  // elements held at once while the runs are made
    std::size_t tapes{6};
};

// Replacement selection followed by a polyphase merge, both simulated in memory. Not stable.
// domain_error for no memory or fewer than 3 tapes; overflow as for polyphase_layout.
template <class T, class Less = std::ranges::less, class Proj = std::identity>
    requires Mergeable<T, Less, Proj>
[[nodiscard]] auto external_sort(const std::vector<T>& values, ExternalSortOptions options,
                                 Less less = {}, Proj proj = {}) -> Result<TapeMerge<T>> {
    return replacement_selection(values, options.memory, std::ref(less), std::ref(proj))
        .and_then([&](const std::vector<std::vector<T>>& runs) {
            return polyphase_merge(runs, options.tapes, std::ref(less), std::ref(proj));
        });
}

// ---- Gap sequences for shell_sort ------------------------------------------------------------
// Each is descending, ends in 1, and has no gap of n or more except the 1.

[[nodiscard]] auto halving_gaps(std::size_t n) -> std::vector<std::size_t>;    // n/2, n/4, ...
[[nodiscard]] auto hibbard_gaps(std::size_t n) -> std::vector<std::size_t>;    // 2^k - 1
[[nodiscard]] auto pratt_gaps(std::size_t n) -> std::vector<std::size_t>;      // 2^p 3^q
[[nodiscard]] auto ternary_gaps(std::size_t n) -> std::vector<std::size_t>;    // (3^k - 1) / 2
[[nodiscard]] auto sedgewick_gaps(std::size_t n) -> std::vector<std::size_t>;  // 1 5 19 41 109 ...
// Ciura's measured gaps 1 4 10 23 57 132 301 701, continued by a factor of 9/4.
[[nodiscard]] auto ciura_gaps(std::size_t n) -> std::vector<std::size_t>;

// ---- Sorting networks (5.3.4) ----------------------------------------------------------------

inline constexpr std::size_t kMaxLines = 4096;         // lines of a constructed network
inline constexpr std::size_t kMaxZeroOneLines = 24;    // lines for the zero-one check

// Compares lines `low` and `high` and leaves the lesser on `low`.
struct Comparator {
    std::size_t low{};
    std::size_t high{};
    auto operator==(const Comparator&) const -> bool = default;
};
struct Network {
    std::size_t lines{};
    std::vector<Comparator> comparators;
    auto operator==(const Network&) const -> bool = default;
};

// Batcher's merge exchange, for any number of lines. It uses the fewest comparators possible for
// up to 8 lines. overflow above kMaxLines.
[[nodiscard]] auto merge_exchange_network(std::size_t lines) -> Result<Network>;
// Batcher's bitonic sorter with every comparator pointing the same way; for a number of lines
// that is not a power of two, the next larger one without its last lines.
[[nodiscard]] auto bitonic_network(std::size_t lines) -> Result<Network>;
// Neighbours only, alternately from line 0 and line 1: n(n-1)/2 comparators in n steps.
[[nodiscard]] auto odd_even_transposition_network(std::size_t lines) -> Result<Network>;
// The fewest comparators possible, for up to 10 lines: 0 1 3 5 9 12 16 19 25 29 from 1 line on.
// not_implemented for more.
[[nodiscard]] auto optimal_network(std::size_t lines) -> Result<Network>;

// The steps needed when comparators on different lines act together. domain_error for a comparator
// that is not between two different lines of the network, overflow above kMaxLines lines, as in the
// functions below.
[[nodiscard]] auto network_depth(const Network& network) -> Result<std::size_t>;
// Whether it sorts every input. By the zero-one principle the 2^n inputs of zeros and ones decide
// it. not_implemented above kMaxZeroOneLines lines.
[[nodiscard]] auto sorts_everything(const Network& network) -> Result<bool>;

// Runs a network on a range of as many elements as it has lines; domain_error otherwise, or for a
// bad comparator.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Sortable<R, Less, Proj>
auto run_network(const Network& network, R&& range, Less less = {}, Proj proj = {})
    -> Result<void> {
    using D = std::ranges::range_difference_t<R>;
    if (std::cmp_not_equal(std::ranges::distance(range), network.lines)) {
        return make_error<void>(MathError::domain_error);
    }
    return network_depth(network).transform([&](std::size_t) {
        const auto goes_before = detail::before(less, proj);
        const auto first = std::ranges::begin(range);
        for (const auto& [low, high] : network.comparators) {
            const auto a = first + static_cast<D>(low);
            const auto b = first + static_cast<D>(high);
            if (goes_before(*b, *a)) {
                std::ranges::iter_swap(a, b);
            }
        }
    });
}

// ---- Inversions (5.1.1) ----------------------------------------------------------------------

// The pairs of positions i < j whose elements are in the wrong order.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Comparable<R, Less, Proj>
[[nodiscard]] auto count_inversions(R&& range, Less less = {}, Proj proj = {}) -> std::uint64_t {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    std::vector<std::ranges::iterator_t<R>> order;
    for (auto i = first; i != first + std::ranges::distance(range); ++i) {
        order.push_back(i);
    }
    std::uint64_t count = 0;
    std::vector<std::ranges::iterator_t<R>> merged(order.size());
    const auto n = std::ssize(order);
    for (std::ptrdiff_t width = 1; width < n; width *= 2) {
        auto out = merged.begin();
        for (std::ptrdiff_t start = 0; start < n; start += 2 * width) {
            const auto middle = order.begin() + std::min(start + width, n);
            const auto end = order.begin() + std::min(start + 2 * width, n);
            auto i = order.begin() + start;
            auto j = middle;
            while (i != middle || j != end) {
                if (i == middle || (j != end && goes_before(**j, **i))) {
                    // Everything left in the first part stands before *j and goes after it.
                    count += static_cast<std::uint64_t>(middle - i);
                    *out++ = *j++;
                } else {
                    *out++ = *i++;
                }
            }
        }
        order.swap(merged);
    }
    return count;
}

// For a permutation of 0 .. n-1, how many greater elements stand to the left of each value v.
// Entry v is at most n - 1 - v. domain_error when it is not a permutation.
[[nodiscard]] auto inversion_table(std::span<const std::size_t> permutation)
    -> Result<std::vector<std::size_t>>;
// The permutation with that table: the inverse of inversion_table. domain_error when an entry is
// too large.
[[nodiscard]] auto from_inversion_table(std::span<const std::size_t> table)
    -> Result<std::vector<std::size_t>>;
// The sum of the positions j, counted from 1, where element j exceeds element j + 1. It is
// distributed over the permutations of n elements as the number of inversions is.
template <class R, class Less = std::ranges::less, class Proj = std::identity>
    requires Comparable<R, Less, Proj>
[[nodiscard]] auto major_index(R&& range, Less less = {}, Proj proj = {}) -> std::uint64_t {
    const auto goes_before = detail::before(less, proj);
    const auto first = std::ranges::begin(range);
    std::uint64_t sum = 0;
    for (std::ranges::range_difference_t<R> j = 1; j < std::ranges::distance(range); ++j) {
        sum += goes_before(*(first + j), *(first + (j - 1))) ? static_cast<std::uint64_t>(j) : 0;
    }
    return sum;
}

// ---- How many comparisons are needed (5.3.1) -------------------------------------------------

// Comparisons of binary insertion at worst: the sum of ceil(lg k) for k = 1 .. n. overflow when it
// does not fit in 64 bits.
[[nodiscard]] auto binary_insertion_comparisons(std::uint64_t n) -> Result<std::uint64_t>;
// Comparisons of merge insertion at worst: the sum of ceil(lg(3k/4)). overflow for n > 10^7.
[[nodiscard]] auto merge_insertion_comparisons(std::uint64_t n) -> Result<std::uint64_t>;
// ceil(lg n!): no method can do with fewer in every case. Exact; overflow for n > 5000.
[[nodiscard]] auto comparison_lower_bound(std::uint64_t n) -> Result<std::uint64_t>;
// The least number of comparisons that suffices for every input of n elements, known for n <= 22
// (merge insertion attains it); not_implemented above that.
[[nodiscard]] auto minimum_comparisons(std::uint64_t n) -> Result<std::uint64_t>;

// ---- Counting the work -----------------------------------------------------------------------

struct WorkCount {
    std::uint64_t comparisons{};
    std::uint64_t moves{};  // constructions and assignments of an element; an exchange is three
    auto operator==(const WorkCount&) const -> bool = default;
};

// An element that counts its moves and copies.
template <class T>
class Tracked {
public:
    Tracked(T value, WorkCount& work) : value_(std::move(value)), work_(work) {}
    Tracked(const Tracked& o) : value_(o.value_), work_(o.work_) { ++work_.get().moves; }
    Tracked(Tracked&& o) noexcept : value_(std::move(o.value_)), work_(o.work_) {
        ++work_.get().moves;
    }
    auto operator=(const Tracked& o) -> Tracked& {
        value_ = o.value_;
        ++work_.get().moves;
        return *this;
    }
    auto operator=(Tracked&& o) noexcept -> Tracked& {
        value_ = std::move(o.value_);
        ++work_.get().moves;
        return *this;
    }
    ~Tracked() = default;
    [[nodiscard]] auto value() const -> const T& { return value_; }

private:
    T value_;
    std::reference_wrapper<WorkCount> work_;
};

template <class T>
struct Measured {
    std::vector<T> values;  // as the sorter left them
    WorkCount work;
};

// Runs sorter(elements, less) on a copy of the values and counts its work:
//
//   measure(v, [](auto& r, auto less) { sorting::heap_sort(r, less); }).work.comparisons
template <class T, class Sorter, class Less = std::ranges::less>
[[nodiscard]] auto measure(const std::vector<T>& values, Sorter sorter, Less less = {})
    -> Measured<T> {
    WorkCount work;
    std::vector<Tracked<T>> elements;
    elements.reserve(values.size());
    for (const T& v : values) {
        elements.emplace_back(v, work);
    }
    work = {};
    sorter(elements, [&work, &less](const Tracked<T>& a, const Tracked<T>& b) -> bool {
        ++work.comparisons;
        return std::invoke(less, a.value(), b.value());
    });
    Measured<T> out{.values = {}, .work = work};
    for (const auto& e : elements) {
        out.values.push_back(e.value());
    }
    return out;
}

}  // namespace nimblecas::sorting
