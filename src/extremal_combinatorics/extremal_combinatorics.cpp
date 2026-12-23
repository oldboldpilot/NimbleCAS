// How large something can be before a pattern must appear.
// @author Olumuyiwa Oluwasanmi

module nimblecas.extremal_combinatorics;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;

namespace nimblecas::extremal_combinatorics {

namespace {

constexpr std::size_t kMostSets = 20000;
constexpr std::size_t kMostToCompare = 5000;
constexpr std::size_t kMostNumbers = std::size_t{1} << 20;

auto number(std::uint64_t x) -> BigInt { return BigInt::from_u64(x); }
auto is_even(const BigInt& x) -> bool { return x.limbs().empty() || x.limbs().front() % 2 == 0; }
auto choose(std::uint64_t n, std::uint64_t k) -> Result<BigInt> {
    if (k > n) {
        return number(0);
    }
    Result<BigInt> out = number(1);
    for (std::uint64_t i = 1; i <= std::min(k, n - k); ++i) {
        out = out.and_then([&](const BigInt& x) { return (x * number(n - i + 1)).divide(number(i)); });
    }
    return out;
}
// The sets in ascending order, if they are a family.
auto sorted(const Family& family) -> Result<Family> {
    std::size_t numbers = 0;
    for (const Set& s : family) {
        numbers = s.size() > kMostNumbers ? kMostNumbers + 1 : numbers + s.size();
        if (family.size() > kMostSets || numbers > kMostNumbers) {
            return make_error<Family>(MathError::overflow);
        }
    }
    Family out = family;
    std::ranges::for_each(out, [](Set& s) { std::ranges::sort(s); });
    const bool good = std::ranges::all_of(out, [](const Set& s) { return std::ranges::adjacent_find(s) == s.end(); }) && std::set<Set>(out.begin(), out.end()).size() == out.size();
    return good ? Result<Family>{std::move(out)} : make_error<Family>(MathError::domain_error);
}
auto all_pairs(const Family& family, const auto& rule) -> Result<bool> {
    if (family.size() > kMostToCompare) {
        return make_error<bool>(MathError::overflow);
    }
    return sorted(family).transform([&](const Family& sets) {
        for (std::size_t i = 0; i < sets.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                if (!rule(sets[i], sets[j])) {
                    return false;
                }
            }
        }
        return true;
    });
}
auto meet(const Set& a, const Set& b) -> bool {
    for (auto x = a.begin(), y = b.begin(); x != a.end() && y != b.end();) {
        if (*x == *y) {
            return true;
        }
        *x < *y ? ++x : ++y;
    }
    return false;
}

}  // namespace

// ---- Graphs ------------------------------------------------------------------------------------

auto turan_number(std::uint64_t n, std::uint64_t r) -> Result<BigInt> {
    if (r == 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // All pairs but those inside of the parts, of which n % r have one vertex more than the others.
    const std::uint64_t small = n / r;
    const std::uint64_t large = n % r;
    const auto twice = [](std::uint64_t x) { return x == 0 ? number(0) : number(x) * number(x - 1); };
    return (twice(n) - number(large) * twice(small + (large > 0 ? 1 : 0)) - number(r - large) * twice(small)).divide(number(2));
}
auto turan_graph(std::size_t n, std::size_t r) -> Result<Graph> {
    return turan_number(n, r).and_then([&](const BigInt& count) {
        if (n > Graph::kMaxVertices || count > number(Graph::kMaxEdges)) {
            return make_error<Graph>(MathError::overflow);
        }
        std::vector<Edge> edges;
        for (std::size_t a = 0; r > 1 && a < n; ++a) {
            for (std::size_t b = a + 1; b < n; ++b) {
                if (a % r != b % r) {
                    edges.push_back({.from = a, .to = b});
                }
            }
        }
        return Graph::make(n, std::move(edges));
    });
}
auto ramsey_upper_bound(std::span<const std::size_t> sizes) -> Result<BigInt> {
    if (sizes.empty() || std::ranges::contains(sizes, 0U)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // One entry for each smaller case; a colour with the size 1 is there at once, and one with
    // the size 2 may as well not be used.
    constexpr std::size_t kMostCells = std::size_t{1} << 18;
    std::vector<std::size_t> stride;
    std::size_t cells = 1;
    for (const std::size_t s : sizes) {
        if (s > kMostCells / cells) {
            return make_error<BigInt>(MathError::overflow);
        }
        stride.push_back(cells);
        cells *= s;
    }
    std::vector<BigInt> bound;
    bound.reserve(cells);
    for (std::size_t cell = 0; cell < cells; ++cell) {
        std::vector<std::size_t> open;  // colours with the size 3 or more
        std::size_t last = 1;
        bool trivial = false;
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            const std::size_t s = cell / stride[i] % sizes[i] + 1;
            trivial = trivial || s == 1;
            if (s > 2) {
                open.push_back(i);
                last = s;
            }
        }
        if (trivial || open.empty()) {
            bound.push_back(number(trivial ? 1 : 2));
            continue;
        }
        if (open.size() == 1) {
            bound.push_back(number(last));
            continue;
        }
        // A vertex has at most bound - 1 edges of each colour, where the bound is that of the case
        // with one less in this colour.
        BigInt edges = number(0);
        bool odd_colour = false;
        for (const std::size_t i : open) {
            const BigInt& b = bound.at(cell - stride[i]);
            edges = edges + b - number(1);
            odd_colour = odd_colour || is_even(b);
        }
        // With edges + 1 vertices each would have just as many in each colour as it may. An odd number of
        // vertices with an odd number of edges each cannot be: then one vertex less is enough.
        bound.push_back(edges + number(is_even(edges) && odd_colour ? 1 : 2));
    }
    return bound.back();
}

// ---- Shadows -----------------------------------------------------------------------------------

auto binomial_cascade(std::uint64_t m, std::uint64_t k) -> Result<std::vector<std::uint64_t>> {
    using Out = std::vector<std::uint64_t>;
    if (k == 0 || k > 10000) {
        return make_error<Out>(k == 0 ? MathError::domain_error : MathError::overflow);
    }
    Result<Out> out = Out{};
    for (std::uint64_t left = m; out && left > 0; --k) {
        if (k == 1) {
            out->push_back(left);
            break;
        }
        BigInt best = number(1);
        const auto at_most = [&](std::uint64_t a) {
            // Stops as soon as the product is too large: it grows with each step up to the half.
            BigInt x = number(1);
            for (std::uint64_t i = 1; i <= std::min(k, a - k); ++i) {
                x = (x * number(a - i + 1)).divide(number(i)).value_or(x);
                if (x > number(left)) {
                    return false;
                }
            }
            best = x;
            return true;
        };
        // The greatest a with C(a, k) <= left: at least k, and soon passed for a large k. For k > 1 it
        // is below 2^33.
        std::uint64_t low = k;
        std::uint64_t high = k + 1;
        while (at_most(high)) {
            low = high;
            high = k + 2 * (high - k);
        }
        while (high - low > 1) {
            const std::uint64_t middle = low + (high - low) / 2;
            (at_most(middle) ? low : high) = middle;
        }
        (void)at_most(low);
        out->push_back(low);
        // best is at most left, so two words of 32 bits hold it.
        left -= std::ranges::fold_right(best.limbs(), std::uint64_t{0}, [](std::uint64_t word, std::uint64_t sum) { return sum << 32 | word; });
    }
    return out;
}
auto least_shadow(std::uint64_t m, std::uint64_t k) -> Result<BigInt> {
    return binomial_cascade(m, k).and_then([&](const std::vector<std::uint64_t>& cascade) {
        Result<BigInt> sum = number(0);
        for (std::uint64_t i = k; const std::uint64_t a : cascade) {
            --i;
            sum = sum.and_then([&](const BigInt& s) { return choose(a, i).transform([&](const BigInt& c) { return s + c; }); });
        }
        return sum;
    });
}
auto compressed_family(std::uint64_t m, std::uint64_t k) -> Result<Family> {
    if (k == 0) {
        return make_error<Family>(MathError::domain_error);
    }
    if (m > kMostSets || k > kMostNumbers || m * k > kMostNumbers) {
        return make_error<Family>(MathError::overflow);
    }
    Family out;
    Set now(static_cast<std::size_t>(k));
    std::ranges::iota(now, std::size_t{0});
    while (out.size() < m) {
        out.push_back(now);
        // The first number that can go up by one does so, and those before it go back.
        std::size_t i = 0;
        while (i + 1 < now.size() && now[i] + 1 == now.at(i + 1)) {
            now[i] = i;
            ++i;
        }
        ++now[i];
    }
    return out;
}
auto shadow(const Family& family) -> Result<Family> {
    return sorted(family).and_then([](const Family& sets) -> Result<Family> {
        std::set<Set> out;
        std::size_t work = 0;
        for (const Set& s : sets) {
            work += s.size() * s.size();
            if (s.size() > 4096 || work > std::size_t{1} << 26) {
                return make_error<Family>(MathError::overflow);
            }
            for (const std::size_t x : s) {
                Set smaller = s;
                std::erase(smaller, x);
                out.insert(std::move(smaller));
            }
        }
        return Family(out.begin(), out.end());
    });
}

// ---- Families ----------------------------------------------------------------------------------

auto is_antichain(const Family& family) -> Result<bool> {
    return all_pairs(family, [](const Set& a, const Set& b) { return !std::ranges::includes(a, b) && !std::ranges::includes(b, a); });
}
auto is_intersecting(const Family& family) -> Result<bool> {
    return all_pairs(family, meet);
}
auto lubell_sum(const Family& family, std::size_t n) -> Result<BigRational> {
    if (n > 10000) {
        return make_error<BigRational>(MathError::overflow);
    }
    return sorted(family).and_then([&](const Family& sets) {
        if (std::ranges::any_of(sets, [&](const Set& s) { return !s.empty() && s.back() >= n; })) {
            return make_error<BigRational>(MathError::domain_error);
        }
        std::map<std::size_t, std::uint64_t> of_size;
        std::ranges::for_each(sets, [&](const Set& s) { ++of_size[s.size()]; });
        Result<BigRational> sum = BigRational::from_int(0);
        for (const auto& [k, count] : of_size) {
            sum = sum.and_then([&](const BigRational& s) {
                return choose(n, k).and_then([&](const BigInt& c) { return BigRational::make(number(count), c); }).transform([&](const BigRational& x) { return s.add(x); });
            });
        }
        return sum;
    });
}
auto largest_intersecting(std::uint64_t n, std::uint64_t k) -> Result<BigInt> {
    if (k == 0 || k > n) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > 10000) {
        return make_error<BigInt>(MathError::overflow);
    }
    // If two sets always meet, all of them; else those with one common number.
    return 2 * k > n ? choose(n, k) : choose(n - 1, k - 1);
}
auto find_sunflower(const Family& family, std::size_t petals) -> Result<std::optional<Sunflower>> {
    using Out = std::optional<Sunflower>;
    if (petals < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    return sorted(family).transform([&](Family sets) {
        std::vector<std::size_t> places(sets.size());
        std::ranges::iota(places, std::size_t{0});
        Set kernel;
        while (places.size() >= petals) {
            // Disjoint sets, as many as come along.
            std::set<std::size_t> covered;
            std::vector<std::size_t> chosen;
            for (const std::size_t p : places) {
                if (std::ranges::none_of(sets[p], [&](std::size_t x) { return covered.contains(x); })) {
                    covered.insert(sets[p].begin(), sets[p].end());
                    chosen.push_back(p);
                }
            }
            if (chosen.size() >= petals) {
                chosen.resize(petals);
                std::ranges::sort(kernel);
                return Out{Sunflower{.petals = std::move(chosen), .kernel = std::move(kernel)}};
            }
            // Every set has one of the numbers that are covered: the most frequent one is in many.
            std::map<std::size_t, std::size_t> often;
            for (const std::size_t p : places) {
                std::ranges::for_each(sets[p], [&](std::size_t x) { ++often[x]; });
            }
            if (often.empty()) {
                break;
            }
            const std::size_t x = std::ranges::max_element(often, {}, [](const auto& entry) { return entry.second; })->first;
            kernel.push_back(x);
            std::erase_if(places, [&](std::size_t p) { return !std::ranges::binary_search(sets[p], x); });
            std::ranges::for_each(places, [&](std::size_t p) { std::erase(sets[p], x); });
        }
        return Out{};
    });
}
auto sunflower_bound(std::uint64_t k, std::uint64_t petals) -> Result<BigInt> {
    if (petals < 2) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (k > 1000) {
        return make_error<BigInt>(MathError::overflow);
    }
    BigInt out = number(1);
    for (std::uint64_t i = 1; i <= k; ++i) {
        out = out * number(i) * number(petals - 1);
    }
    return out;
}

}  // namespace nimblecas::extremal_combinatorics
