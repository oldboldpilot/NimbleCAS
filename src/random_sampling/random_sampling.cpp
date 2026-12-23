// Samples, shuffles and draws from a list of weights.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_sampling;

import std;
import nimblecas.core;
import nimblecas.rng;

namespace nimblecas::sampling {

namespace {

auto identity(std::size_t n) -> Result<Indices> {
    return n > kMostItems ? make_error<Indices>(MathError::overflow) : Result<Indices>{std::views::iota(std::size_t{0}, n) | std::ranges::to<Indices>()};
}
auto draw_below(Rng& rng, std::uint64_t bound) -> std::size_t { return static_cast<std::size_t>(uniform_below(rng, bound).value_or(0)); }

auto check_sample(std::size_t n, std::size_t k) -> Result<void> {
    if (k > n) {
        return make_error<void>(MathError::domain_error);
    }
    return k > kMostItems ? make_error<void>(MathError::overflow) : Result<void>{};
}

}  // namespace

auto uniform_below(Rng& rng, std::uint64_t bound) -> Result<std::uint64_t> {
    if (bound == 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    const std::uint64_t surplus = (std::uint64_t{0} - bound) % bound;  // 2^64 modulo the bound
    std::uint64_t x = rng.next_u64();
    while (x < surplus) {
        x = rng.next_u64();
    }
    return x % bound;
}

auto random_permutation(Rng& rng, std::size_t n) -> Result<Indices> {
    return identity(n).transform([&](Indices p) {
        shuffle_in_place(p, rng);
        return p;
    });
}

auto random_cycle(Rng& rng, std::size_t n) -> Result<Indices> {
    return identity(n).transform([&](Indices p) {
        for (std::size_t last = n; last-- > 1;) {
            std::swap(p.at(last), p.at(draw_below(rng, last)));
        }
        return p;
    });
}

auto random_derangement(Rng& rng, std::size_t n) -> Result<Indices> {
    if (n == 1) {
        return make_error<Indices>(MathError::domain_error);
    }
    return identity(n).transform([&](const Indices& start) {
        // The entries are final from the end on, so most failures show early.
        Indices p = start;
        for (std::size_t left = n; left > 0;) {
            std::swap(p.at(left - 1), p.at(draw_below(rng, left)));
            if (p.at(left - 1) == left - 1) {
                p = start;
                left = n;
            } else {
                --left;
            }
        }
        return p;
    });
}

auto selection_sample(Rng& rng, std::size_t n, std::size_t k) -> Result<Indices> {
    if (std::uint64_t{n} > std::uint64_t{1} << 32) {  // std::size_t may have 32 bits
        return make_error<Indices>(MathError::overflow);
    }
    return check_sample(n, k).transform([&] {
        Indices chosen;
        for (std::size_t i = 0; chosen.size() < k; ++i) {
            // k - chosen of the n - i numbers left are still wanted.
            if (draw_below(rng, n - i) < k - chosen.size()) {
                chosen.push_back(i);
            }
        }
        return chosen;
    });
}

auto floyd_sample(Rng& rng, std::size_t n, std::size_t k) -> Result<Indices> {
    return check_sample(n, k).transform([&] {
        std::set<std::size_t> chosen;
        for (std::size_t last = n - k; last < n; ++last) {
            if (!chosen.insert(draw_below(rng, std::uint64_t{last} + 1)).second) {
                chosen.insert(last);
            }
        }
        return chosen | std::ranges::to<Indices>();
    });
}

auto AliasTable::make(std::span<const double> weights) -> Result<AliasTable> {
    if (weights.size() > kMostItems) {
        return make_error<AliasTable>(MathError::overflow);
    }
    const double sum = std::ranges::fold_left(weights, 0.0, std::plus{});
    if (!(sum > 0) || !std::isfinite(sum) || std::ranges::any_of(weights, [](double w) { return !(w >= 0); })) {
        return make_error<AliasTable>(MathError::domain_error);
    }
    const auto n = static_cast<double>(weights.size());
    std::vector<Column> columns(weights.size());
    std::vector<double> left;  // what is still to be placed of each number, in columns
    Indices low;
    Indices high;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        left.push_back(weights[i] / sum * n);
        (left.back() < 1 ? low : high).push_back(i);
    }
    while (!low.empty() && !high.empty()) {
        const std::size_t poor = low.back();
        const std::size_t rich = high.back();
        low.pop_back();
        columns[poor] = {.share = left[poor], .other = rich};
        left[rich] -= 1 - left[poor];
        if (left[rich] < 1) {
            high.pop_back();
            low.push_back(rich);
        }
    }
    // Rounding can leave a few in either list. They fill their columns, but a weight of 0 must not
    // come: its column goes to the greatest weight.
    const auto most = static_cast<std::size_t>(std::ranges::max_element(weights) - weights.begin());
    for (const std::size_t i : low) {
        columns[i] = {.share = weights[i] > 0 ? 1.0 : 0.0, .other = most};
    }
    return AliasTable(std::move(columns));
}

auto AliasTable::draw(Rng& rng) const -> std::size_t {
    const std::size_t i = draw_below(rng, columns_.size());
    return rng.next_unit() < columns_[i].share ? i : columns_[i].other;
}

auto AliasTable::probability(std::size_t i) const -> double {
    double columns = 0;
    for (std::size_t c = 0; c < columns_.size(); ++c) {
        columns += (c == i ? columns_[c].share : 0) + (columns_[c].other == i ? 1 - columns_[c].share : 0);
    }
    return columns / static_cast<double>(columns_.size());
}

}  // namespace nimblecas::sampling
