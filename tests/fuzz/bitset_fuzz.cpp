// Fuzz tests for nimblecas.bitset (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every operation is compared with a std::set of the indices.

import std;
import nimblecas.bitset;
import nimblecas.core;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::size_t>;
using Set = std::set<std::size_t>;

auto make(const Codes& codes, std::size_t capacity) -> std::pair<Bitset, Set> {
    Bitset bits{capacity};
    Set set;
    for (const std::size_t code : codes) {
        if (capacity == 0) {
            break;
        }
        const std::size_t i = code % capacity;
        if (code / capacity % 4 == 3) {
            bits.reset(i);
            set.erase(i);
        } else {
            bits.set(i);
            set.insert(i);
        }
    }
    return {std::move(bits), std::move(set)};
}

auto matches(const Bitset& bits, const Set& set) -> bool {
    const std::size_t n = bits.capacity();
    if (bits.count() != set.size() || bits.any() == set.empty() ||
        bits.none() != set.empty() || bits.all() != (set.size() == n) ||
        bits.first_set() != (set.empty() ? n : *set.begin()) ||
        !std::ranges::equal(bits.set_bits(), set) || bits.word_count() != n / 64 + (n % 64 != 0)) {
        return false;
    }
    return std::ranges::all_of(std::views::iota(std::size_t{0}, n),
                               [&](std::size_t i) { return bits.test(i) == set.contains(i); });
}

auto algebra(const Codes& first, const Codes& second, std::size_t capacity) -> fuzz::Verdict {
    const auto [a, sa] = make(first, capacity);
    const auto [b, sb] = make(second, capacity);
    if (!matches(a, sa) || !matches(b, sb) || (a == b) != (sa == sb)) {
        return "built";
    }
    Set both;
    Set either;
    Set one;
    Set less;
    std::ranges::set_intersection(sa, sb, std::inserter(both, both.end()));
    std::ranges::set_union(sa, sb, std::inserter(either, either.end()));
    std::ranges::set_symmetric_difference(sa, sb, std::inserter(one, one.end()));
    std::ranges::set_difference(sa, sb, std::inserter(less, less.end()));
    const auto check = [&](const Result<Bitset>& made, auto in_place, const Set& want) {
        Bitset copy = a;
        in_place(copy, b);
        return made && matches(*made, want) && copy == *made;
    };
    if (!check(a.and_with(b), [](Bitset& x, const Bitset& y) { x.and_inplace(y); }, both) ||
        !check(a.or_with(b), [](Bitset& x, const Bitset& y) { x.or_inplace(y); }, either) ||
        !check(a.xor_with(b), [](Bitset& x, const Bitset& y) { x.xor_inplace(y); }, one) ||
        !check(a.andnot_with(b), [](Bitset& x, const Bitset& y) { x.andnot_inplace(y); }, less)) {
        return "operation";
    }
    Bitset full = a;
    full.set_all();
    if (full.count() != capacity || !full.all()) {
        return "set_all";
    }
    full.clear();
    return full.none() && full == Bitset{capacity} ? fuzz::pass() : fuzz::Verdict{"clear"};
}

auto mismatch(std::size_t n, std::size_t m) -> fuzz::Verdict {
    const Bitset a{n};
    const Bitset b{m};
    for (const auto& r : {a.and_with(b), a.or_with(b), a.xor_with(b), a.andnot_with(b)}) {
        if (r.has_value() != (n == m)) {
            return "capacity check";
        }
    }
    return Bitset{} == Bitset{0} ? fuzz::pass() : fuzz::Verdict{"empty"};
}

}  // namespace

auto main() -> int {
    const auto size = fuzz::mapped(fuzz::integers(0, 200),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto codes = fuzz::vectors_of(size, 0, 40);
    // Sizes past the limit are cut to it; building one takes 128 MiB, so they are rare.
    const auto wild = fuzz::mixed(size, fuzz::Arbitrary<std::size_t>::make(), 0.03);
    return fuzz::Suite("fuzz: nimblecas.bitset", 150)
        .function("Bitset",
                  [](std::size_t n) {
                      Bitset bits{n};
                      if (bits.capacity() > 0) {
                          bits.set(bits.capacity() - 1);
                          bits.set(0);
                          bits.reset(0);
                      }
                      bits.clear();
                      return bits.capacity() == std::min(n, kMaxBitsetCapacity) &&
                             bits.word_count() == bits.capacity() / 64 + (bits.capacity() % 64 != 0);
                  },
                  wild)
        .law("algebra", algebra, codes, codes, size)
        .law("mismatch", mismatch, size, size)
        .run();
}
