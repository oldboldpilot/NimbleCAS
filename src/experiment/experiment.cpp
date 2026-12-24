// Design construction and power.
// @author Olumuyiwa Oluwasanmi
module nimblecas.experiment;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto below(Rng& rng, std::size_t n) -> std::size_t {
    return std::min(static_cast<std::size_t>(rng.next_unit() * static_cast<double>(n)), n - 1);
}

[[nodiscard]] auto permutation(Rng& rng, std::size_t n) -> std::vector<std::size_t> {
    std::vector<std::size_t> out(n);
    std::iota(out.begin(), out.end(), std::size_t{0});
    for (std::size_t i = n; i > 1; --i) {
        const std::size_t last = i - 1;
        std::swap(out[last], out[below(rng, i)]);
    }
    return out;
}

[[nodiscard]] auto choose(std::size_t n, std::size_t k) -> std::size_t {
    std::size_t out = 1;
    for (std::size_t i = 0; i < k; ++i) {
        out = out * (n - i) / (i + 1);
    }
    return out;
}

// Depth first over the blocks in lexicographic order.
struct Search {
    std::vector<std::vector<std::size_t>> subsets;
    std::vector<std::size_t> used;  // replications so far
    std::vector<std::vector<std::size_t>> pairs;
    std::vector<std::vector<std::size_t>> blocks;
    std::size_t r{};
    std::size_t lambda{};
    std::size_t b{};
    long budget{};

    [[nodiscard]] auto fits(const std::vector<std::size_t>& s) const -> bool {
        for (auto i = s.begin(); i != s.end(); ++i) {
            if (used[*i] >= r) {
                return false;
            }
            for (auto j = std::next(i); j != s.end(); ++j) {
                if (pairs[*i][*j] >= lambda) {
                    return false;
                }
            }
        }
        return true;
    }
    auto apply(const std::vector<std::size_t>& s, bool add) -> void {
        for (auto i = s.begin(); i != s.end(); ++i) {
            add ? ++used[*i] : --used[*i];
            for (auto j = std::next(i); j != s.end(); ++j) {
                add ? ++pairs[*i][*j] : --pairs[*i][*j];
            }
        }
    }
    [[nodiscard]] auto run() -> bool {
        if (blocks.size() == b) {
            return true;
        }
        // The smallest pair still short. Every earlier pair is complete, so the next block in
        // lexicographic order starts with exactly these two.
        std::size_t first = 0;
        std::size_t second = 1;
        while (pairs[first][second] >= lambda) {
            if (++second == used.size()) {
                ++first;
                second = first + 1;
            }
        }
        // Sorted sets: those starting with the pair are contiguous.
        std::vector<std::size_t> from{first, second};
        if (!blocks.empty() && from < blocks.back()) {
            from = blocks.back();
        }
        for (auto it = std::ranges::lower_bound(subsets, from);
             it != subsets.end() && (*it)[0] == first && (*it)[1] == second; ++it) {
            const auto& s = *it;
            // The budget counts the sets examined, so that it bounds the time.
            if (--budget < 0) {
                return false;
            }
            if (!fits(s)) {
                continue;
            }
            apply(s, true);
            blocks.push_back(s);
            if (run()) {
                return true;
            }
            blocks.pop_back();
            apply(s, false);
        }
        return false;
    }
};

// Orbits of k-sets under the rotation of the first `modulus` points, the others fixed. A design
// made of whole orbits needs its balance checked on one pair of each pair orbit only.
struct Orbits {
    std::vector<std::vector<std::vector<std::size_t>>> blocks;
    std::vector<std::vector<std::size_t>> cover;  // of each representative pair, per orbit
    std::size_t classes{};
};

[[nodiscard]] auto orbits_of(const std::vector<std::vector<std::size_t>>& subsets, std::size_t v,
                             std::size_t modulus) -> Orbits {
    const auto rotate = [modulus](std::vector<std::size_t> s) {
        for (std::size_t& x : s) {
            if (x < modulus) {
                const std::size_t next = x + 1;
                x = next % modulus;
            }
        }
        std::ranges::sort(s);
        return s;
    };
    std::vector<std::vector<std::size_t>> representatives;
    std::set<std::vector<std::size_t>> seen;
    for (std::size_t a = 0; a < v; ++a) {
        for (std::size_t b = a + 1; b < v; ++b) {
            std::vector<std::size_t> pair{a, b};
            if (seen.contains(pair)) {
                continue;
            }
            representatives.push_back(pair);
            while (seen.insert(pair).second) {
                pair = rotate(pair);
            }
        }
    }
    Orbits out;
    out.classes = representatives.size();
    seen.clear();
    for (const auto& first : subsets) {
        std::vector<std::vector<std::size_t>> orbit;
        for (auto s = first; seen.insert(s).second; s = rotate(s)) {
            orbit.push_back(s);
        }
        if (orbit.empty()) {
            continue;
        }
        std::vector<std::size_t> cover;
        for (const auto& pair : representatives) {
            cover.push_back(static_cast<std::size_t>(std::ranges::count_if(
                orbit, [&](const auto& s) { return std::ranges::includes(s, pair); })));
        }
        out.blocks.push_back(std::move(orbit));
        out.cover.push_back(std::move(cover));
    }
    return out;
}

// Picks orbits, repeats allowed, until every pair class is covered exactly lambda times.
[[nodiscard]] auto fill(const Orbits& orbits, std::vector<std::size_t>& deficit,
                        std::vector<std::size_t>& chosen, std::size_t last_class,
                        std::size_t last_orbit, long& budget) -> bool {
    const auto short_of =
        std::ranges::find_if(deficit, [](std::size_t d) { return d > 0; });
    if (short_of == deficit.end()) {
        return true;
    }
    const auto target = static_cast<std::size_t>(short_of - deficit.begin());
    for (std::size_t o = target == last_class ? last_orbit : 0; o < orbits.cover.size(); ++o) {
        const auto& cover = orbits.cover[o];
        if (cover[target] == 0) {
            continue;
        }
        if (--budget < 0) {
            return false;
        }
        const bool fits = std::ranges::all_of(
            std::views::zip(cover, deficit),
            [](const auto& pair) { return std::get<0>(pair) <= std::get<1>(pair); });
        if (!fits) {
            continue;
        }
        for (const auto& [d, c] : std::views::zip(deficit, cover)) {
            d -= c;
        }
        chosen.push_back(o);
        if (fill(orbits, deficit, chosen, target, o, budget)) {
            return true;
        }
        chosen.pop_back();
        for (const auto& [d, c] : std::views::zip(deficit, cover)) {
            d += c;
        }
    }
    return false;
}

[[nodiscard]] auto optional_of(const Result<double>& v) -> std::optional<double> {
    return v ? std::optional<double>{*v} : std::nullopt;
}

[[nodiscard]] auto level_ok(double alpha) -> bool { return alpha > 0.0 && alpha < 1.0; }

[[nodiscard]] auto normal_cdf_of(double z) -> double {
    return 0.5 * std::erfc(-z / std::numbers::sqrt2);
}

[[nodiscard]] auto upper_point(const std::function<std::optional<double>(double)>& sf,
                               double alpha) -> std::optional<double> {
    double hi = 1.0;
    for (;;) {
        const auto v = sf(hi);
        if (!v || hi > 1e300) {
            return std::nullopt;
        }
        if (*v <= alpha) {
            break;
        }
        hi *= 2.0;
    }
    double lo = 0.0;
    for (int i = 0; i < 200; ++i) {
        const double mid = 0.5 * (lo + hi);
        const auto v = sf(mid);
        if (!v) {
            return std::nullopt;
        }
        (*v > alpha ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

// The smallest n >= least with power(n) >= target.
[[nodiscard]] auto smallest(const std::function<Result<double>(std::size_t)>& power,
                            std::size_t least, double target) -> Result<std::size_t> {
    constexpr std::size_t limit = 10'000'000;
    std::size_t lo = least;  // below the answer unless it is the answer
    std::size_t hi = least;
    bool reached = false;
    return try_repeat([&] { return !reached; }, [&] {
        return power(hi).and_then([&](double v) -> Result<void> {
            reached = v >= target;
            if (!reached && hi == limit) {
                return make_error<void>(MathError::undefined_value);
            }
            if (!reached) {
                lo = hi + 1;
                hi = std::min(2 * hi, limit);
            }
            return {};
        });
    }).and_then([&] { return try_repeat([&] { return lo < hi; }, [&]() -> Result<void> {
        const std::size_t mid = lo + (hi - lo) / 2;
        return power(mid).transform([&](const auto& v) {
            if (v >= target) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        });
    }); }).transform([&] { return lo; });
}

}  // namespace

auto full_factorial(std::span<const std::size_t> levels) -> Result<RealMatrix> {
    std::size_t runs = 1;
    for (const std::size_t l : levels) {
        if (l == 0 || l > 100000 || runs * l > 1'000'000) {
            return make_error<RealMatrix>(MathError::domain_error);
        }
        runs *= l;
    }
    if (levels.empty() || levels.size() > 100) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    RealMatrix out(runs, levels.size());
    for (std::size_t i = 0; i < runs; ++i) {
        std::size_t rest = i;
        auto level = levels.begin();
        for (double& v : out.row(i)) {
            v = static_cast<double>(rest % *level);
            rest /= *level++;
        }
    }
    return out;
}

auto fractional_factorial(std::size_t base_factors, std::span<const DesignWord> generators)
    -> Result<FractionalFactorial> {
    using Out = FractionalFactorial;
    const std::size_t k = base_factors + generators.size();
    if (base_factors == 0 || base_factors > 16 || generators.size() > 12 || k > 31) {
        return make_error<Out>(MathError::domain_error);
    }
    for (const auto& g : generators) {
        if (g.factors == 0 || g.factors >= (1U << base_factors) ||
            (g.sign != 1 && g.sign != -1)) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    Out out;
    out.design = RealMatrix(std::size_t{1} << base_factors, k);
    for (std::size_t i = 0; i < out.design.rows(); ++i) {
        const auto row = out.design.row(i);
        std::size_t bit = 0;
        for (double& v : row.first(base_factors)) {
            v = (i >> bit++ & 1U) != 0 ? 1.0 : -1.0;
        }
        auto added = row.begin() + static_cast<std::ptrdiff_t>(base_factors);
        for (const auto& g : generators) {
            double v = g.sign;
            for (std::size_t j = 0; j < base_factors; ++j) {
                if ((g.factors >> j & 1U) != 0) {
                    v *= row[j];
                }
            }
            *added++ = v;
        }
    }
    // Each generator gives the word (its factors and the added one) = identity.
    std::vector<DesignWord> words{{0, 1}};
    std::size_t added = base_factors;
    for (const auto& g : generators) {
        const std::uint32_t word = g.factors | (1U << added++);
        const std::size_t before = words.size();
        for (std::size_t i = 0; i < before; ++i) {
            words.push_back({words[i].factors ^ word, words[i].sign * g.sign});
        }
    }
    words.erase(words.begin());
    for (const auto& w : words) {
        const auto length = static_cast<std::size_t>(std::popcount(w.factors));
        out.resolution = out.resolution == 0 ? length : std::min(out.resolution, length);
    }
    out.defining_relation = std::move(words);
    return out;
}

auto effect_aliases(const FractionalFactorial& design, std::uint32_t effect)
    -> Result<std::vector<DesignWord>> {
    using Out = std::vector<DesignWord>;
    const std::size_t k = design.design.cols();
    if (k == 0 || k > 31 || effect >= (1U << k)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    for (const auto& w : design.defining_relation) {
        out.push_back({effect ^ w.factors, w.sign});
    }
    return out;
}

auto latin_square(std::size_t order, std::uint64_t seed) -> Result<SquareDesign> {
    if (order == 0 || order > 1000) {
        return make_error<SquareDesign>(MathError::domain_error);
    }
    Rng rng = Rng::seeded(seed);
    const auto rows = permutation(rng, order);
    const auto columns = permutation(rng, order);
    const auto symbols = permutation(rng, order);
    SquareDesign out;
    for (const std::size_t r : rows) {
        std::vector<std::size_t> line;
        for (const std::size_t c : columns) {
            const std::size_t sum = r + c;
            const std::size_t symbol = sum % order;
            line.push_back(symbols[symbol]);
        }
        out.push_back(std::move(line));
    }
    return out;
}

auto balanced_incomplete_blocks(std::size_t v, std::size_t k) -> Result<BlockDesign> {
    if (v > 16 || k < 2 || k >= v) {
        return make_error<BlockDesign>(MathError::domain_error);
    }
    // Large blocks are the complements of small ones, which are far easier to find.
    if (2 * k > v && v - k >= 2) {
        return balanced_incomplete_blocks(v, v - k).transform([v](const BlockDesign& small) {
            BlockDesign out;
            for (const auto& block : small.blocks) {
                std::vector<std::size_t> rest;
                for (std::size_t i = 0; i < v; ++i) {
                    if (!std::ranges::binary_search(block, i)) {
                        rest.push_back(i);
                    }
                }
                out.blocks.push_back(std::move(rest));
            }
            const std::size_t count = small.blocks.size();
            out.replications = count - small.replications;
            out.lambda = count + small.lambda - 2 * small.replications;
            return out;
        });
    }
    if (v - k == 1) {
        BlockDesign out{{}, v - 1, v - 2};
        for (std::size_t skip = v; skip-- > 0;) {
            std::vector<std::size_t> block;
            for (std::size_t i = 0; i < v; ++i) {
                if (i != skip) {
                    block.push_back(i);
                }
            }
            out.blocks.push_back(std::move(block));
        }
        return out;
    }
    Search search;
    for (std::uint32_t mask = 0; mask < (1U << v); ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) != k) {
            continue;
        }
        std::vector<std::size_t> s;
        for (std::size_t i = 0; i < v; ++i) {
            if ((mask >> i & 1U) != 0) {
                s.push_back(i);
            }
        }
        search.subsets.push_back(std::move(s));
    }
    std::ranges::sort(search.subsets);
    const std::size_t full = choose(v - 2, k - 2);
    // Rotations of all the points, and of all but one.
    const std::array<Orbits, 2> cyclic{orbits_of(search.subsets, v, v),
                                       orbits_of(search.subsets, v, v - 1)};
    int tries = 12;  // bounds the time when nothing small is found
    for (std::size_t lambda = 1; lambda < full && tries > 0; ++lambda) {
        const std::size_t top = lambda * (v - 1);
        if (top % (k - 1) != 0) {
            continue;
        }
        const std::size_t r = top / (k - 1);
        // Fisher's inequality: at least as many blocks as treatments.
        if (v * r % k != 0 || v * r / k < v || v * r / k > 1000) {
            continue;
        }
        --tries;
        for (const Orbits& orbits : cyclic) {
            std::vector<std::size_t> deficit(orbits.classes, lambda);
            std::vector<std::size_t> chosen;
            long budget = 100'000;
            if (fill(orbits, deficit, chosen, orbits.classes, 0, budget)) {
                BlockDesign out{{}, r, lambda};
                for (const std::size_t o : chosen) {
                    out.blocks.append_range(orbits.blocks[o]);
                }
                return out;
            }
        }
        search.used.assign(v, 0);
        search.pairs.assign(v, std::vector<std::size_t>(v, 0));
        search.blocks.clear();
        search.r = r;
        search.lambda = lambda;
        search.b = v * r / k;
        search.budget = 20'000;
        if (search.run()) {
            return BlockDesign{std::move(search.blocks), r, lambda};
        }
    }
    if (search.subsets.size() > 20000) {
        return make_error<BlockDesign>(MathError::not_converged);
    }
    return BlockDesign{std::move(search.subsets), choose(v - 1, k - 1), full};
}

auto central_composite(std::size_t factors, std::size_t center_points,
                       std::optional<double> alpha) -> Result<RealMatrix> {
    if (factors < 2 || factors > 12 || center_points > 1000 ||
        (alpha && !(*alpha > 0.0 && std::isfinite(*alpha)))) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    const std::size_t corners = std::size_t{1} << factors;
    const double distance = alpha.value_or(std::pow(static_cast<double>(corners), 0.25));
    RealMatrix out(corners + 2 * factors + center_points, factors);
    for (std::size_t i = 0; i < corners; ++i) {
        std::size_t bit = 0;
        for (double& v : out.row(i)) {
            v = (i >> bit++ & 1U) != 0 ? 1.0 : -1.0;
        }
    }
    for (std::size_t j = 0; j < factors; ++j) {
        const std::size_t at = corners + 2 * j;
        out.set(at, j, -distance);
        out.set(at + 1, j, distance);
    }
    return out;
}

auto box_behnken(std::size_t factors, std::size_t center_points) -> Result<RealMatrix> {
    if (factors < 3 || center_points > 1000) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    if (factors > 5) {
        return make_error<RealMatrix>(MathError::not_implemented);
    }
    RealMatrix out(2 * factors * (factors - 1) + center_points, factors);
    std::size_t run = 0;
    for (std::size_t a = 0; a < factors; ++a) {
        for (std::size_t b = a + 1; b < factors; ++b) {
            for (const auto& [x, y] : {std::pair{-1.0, -1.0}, std::pair{1.0, -1.0},
                                       std::pair{-1.0, 1.0}, std::pair{1.0, 1.0}}) {
                out.set(run, a, x);
                out.set(run, b, y);
                ++run;
            }
        }
    }
    return out;
}

auto d_optimal(const RealMatrix& candidates, std::size_t runs, std::uint64_t seed,
               std::size_t restarts) -> Result<OptimalDesign> {
    using Out = OptimalDesign;
    const std::size_t n = candidates.rows();
    const std::size_t p = candidates.cols();
    if (n == 0 || n > 2000 || p == 0 || p > 30 || runs < p || runs > 500 || restarts == 0 ||
        restarts > 100 || !candidates.finite()) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto information = [&](std::span<const std::size_t> chosen) {
        RealMatrix m(p, p);
        for (const std::size_t i : chosen) {
            const auto row = candidates.row(i);
            for (std::size_t a = 0; a < p; ++a) {
                const auto line = m.row(a);
                for (std::size_t b = 0; b < p; ++b) {
                    line[b] += row[a] * row[b];
                }
            }
        }
        return m;
    };
    const Rng base = Rng::seeded(seed);
    std::optional<Out> best;
    for (std::size_t r = 0; r < restarts; ++r) {
        Rng rng = base.split(r);
        std::vector<std::size_t> chosen;
        for (std::size_t i = 0; i < runs; ++i) {
            chosen.push_back(below(rng, n));
        }
        // Replace runs one at a time until the start is not singular.
        for (std::size_t tries = 0; tries < 50 * runs && !spd_log_determinant(information(chosen));
             ++tries) {
            chosen[below(rng, runs)] = below(rng, n);
        }
        auto value = spd_log_determinant(information(chosen));
        if (!value) {
            continue;
        }
        for (int step = 0; step < 10000; ++step) {
            const auto inverse = spd_inverse(information(chosen));
            if (!inverse) {
                break;
            }
            // d(x, y) = x' M^-1 y for every candidate and every run.
            const auto half = real_product(candidates, *inverse);
            if (!half) {
                break;
            }
            const auto cross = [&](std::size_t x, std::size_t y) {
                const auto a = half->row(x);
                const auto b = candidates.row(y);
                return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
            };
            Values variance(n);
            for (std::size_t x = 0; x < n; ++x) {
                variance[x] = cross(x, x);
            }
            double gain = 1e-9;
            std::size_t out_run = runs;
            std::size_t in = n;
            for (std::size_t i = 0; i < runs; ++i) {
                const std::size_t old = chosen[i];
                for (std::size_t x = 0; x < n; ++x) {
                    const double c = cross(x, old);
                    // det(new) / det(old) - 1
                    const double delta =
                        variance[x] - (variance[x] * variance[old] - c * c) - variance[old];
                    if (delta > gain) {
                        gain = delta;
                        out_run = i;
                        in = x;
                    }
                }
            }
            if (out_run == runs) {
                break;
            }
            auto next = chosen;
            next[out_run] = in;
            const auto after = spd_log_determinant(information(next));
            if (!after || !(*after > *value)) {
                break;
            }
            chosen = std::move(next);
            value = after;
        }
        if (!best || *value > best->log_determinant) {
            std::ranges::sort(chosen);
            best = Out{std::move(chosen), *value};
        }
    }
    if (!best) {
        return make_error<Out>(MathError::undefined_value);
    }
    // A determinant of a numerically singular matrix is rounding noise. The columns are scaled
    // first, so that units do not count.
    RealMatrix m = information(best->runs);
    Values scale;
    for (std::size_t a = 0; a < p; ++a) {
        scale.push_back(std::sqrt(m.at(a, a)));
    }
    for (std::size_t a = 0; a < p; ++a) {
        for (std::size_t b = 0; b < p; ++b) {
            m.set(a, b, m.at(a, b) / (scale[a] * scale[b]));
        }
    }
    const auto spectrum = symmetric_eigen(m);
    if (!spectrum || !(spectrum->values.back() > 1e-9 * spectrum->values.front())) {
        return make_error<Out>(MathError::undefined_value);
    }
    return *best;
}

namespace {

// log Phi(z), also where Phi underflows.
[[nodiscard]] auto log_normal_cdf(double z) -> double {
    if (z > -30.0) {
        return std::log(normal_cdf_of(z));
    }
    const double r = 1.0 / (z * z);
    return -0.5 * z * z - std::log(-z) - 0.5 * std::log(2.0 * std::numbers::pi) +
           std::log1p(-r * (1.0 - r * (3.0 - 15.0 * r)));
}

// exp(y) - 1 - y
[[nodiscard]] auto exp_rest(double y) -> double {
    if (std::abs(y) > 0.25) {
        return std::expm1(y) - y;
    }
    double term = 0.5 * y * y;
    double sum = 0.0;
    for (int k = 3; k < 18; ++k) {
        sum += term;
        term *= y / k;
    }
    return sum;
}

// The place in [lo, hi] where `right`, true from some point on, begins to hold.
[[nodiscard]] auto crossing(const std::function<bool(double)>& right, double lo, double hi)
    -> double {
    for (int i = 0; i < 60; ++i) {
        const double middle = 0.5 * (lo + hi);
        (right(middle) ? hi : lo) = middle;
    }
    return 0.5 * (lo + hi);
}

// P(F <= f), or P(F > f), for f > 0.
[[nodiscard]] auto noncentral_f_tail(double f, double df1, double df2, double noncentrality,
                                     bool upper) -> Result<double> {
    // A Poisson(noncentrality / 2) mixture of incomplete beta functions, summed outward from
    // the mode.
    const double ratio = df2 / df1 / f;
    const double log_ratio = std::log(df2) - std::log(df1) - std::log(f);
    const double half = 0.5 * noncentrality;
    const auto mode = static_cast<std::int64_t>(half);
    const auto weight = [half](std::int64_t j) {
        if (j == 0) {
            return std::exp(-half);
        }
        if (half == 0.0) {
            return 0.0;
        }
        const double dj = static_cast<double>(j);
        return std::exp(-deviance_term(dj, half, dj - half) - log_gamma_correction(dj)) /
               std::sqrt(2.0 * std::numbers::pi * dj);
    };
    // The lower tail falls with j, the upper one rises. Each direction stops when what is left
    // cannot change the sum, so that small values keep their relative accuracy.
    double total = 0.0;
    return try_for_each(std::array{std::int64_t{1}, std::int64_t{-1}}, [&](const std::int64_t step) -> Result<void> {
        const bool falls = upper == (step < 0);
        std::int64_t j = step > 0 ? mode : mode - 1;
        bool done = false;
        return try_repeat([&] { return !done && j >= 0; }, [&]() -> Result<void> {
            const double w = weight(j);
            return betainc_ratio_tails(0.5 * df1 + static_cast<double>(j), 0.5 * df2,
                                                   ratio, log_ratio).and_then([&](const auto& tails) -> Result<void> {
                const double v = upper ? tails.upper : tails.lower;
                total += w * v;
                const double count = step > 0 ? 1.0 + half : static_cast<double>(j);
                if (w * count * (falls ? v : 1.0) <= 1e-17 * total && j != mode) {
                    done = true;
                    return {};
                }
                if (w < 1e-300 || (falls && v == 0.0)) {
                    done = true;
                    return {};
                }
                j += step;
                return {};
            });
        });
    }).and_then([&]() -> Result<double> { return std::clamp(total, 0.0, 1.0); });
}

}  // namespace

auto noncentral_t_cdf(double t, double df, double noncentrality) -> Result<double> {
    if (!std::isfinite(t) || !(df >= 1.0 && df <= 1e8) || !(std::abs(noncentrality) <= 1e4)) {
        return make_error<double>(MathError::domain_error);
    }
    // P(T <= t) = E[Phi(t u - delta)] with u = sqrt(chi2_df / df). In s = log u the integrand is
    // analytic and vanishes at both ends for every df, so that the trapezoid rule converges
    // exponentially.
    const double log_constant = 0.5 * std::log(df / std::numbers::pi) - log_gamma_correction(0.5 * df);
    const auto log_integrand = [&](double s) {
        return log_constant - 0.5 * df * exp_rest(2.0 * s) +
               log_normal_cdf(t * std::exp(s) - noncentrality);
    };
    // It has one maximum: its slope over u, df (1 / u - u) + t phi / Phi, falls in u.
    const auto falling = [&](double s) {
        const double u = std::exp(s);
        const double z = t * u - noncentrality;
        const double hazard =
            std::exp(-0.5 * z * z - 0.5 * std::log(2.0 * std::numbers::pi) - log_normal_cdf(z));
        const double push = z < -1e8 ? -z : hazard;
        return df * (1.0 / u - u) + t * push < 0.0;
    };
    constexpr double lowest = -720.0;
    constexpr double highest = 12.0;
    const double peak = crossing(falling, lowest, highest);
    const double top = log_integrand(peak);
    if (top < -800.0) {
        return 0.0;
    }
    const double lo = crossing([&](double s) { return log_integrand(s) > top - 45.0; }, lowest, peak);
    const double hi = crossing([&](double s) { return log_integrand(s) < top - 45.0; }, peak, highest);
    // The step resolves the density, of width 1 / sqrt(2 df), and the normal factor, whose
    // argument moves by |t| u per unit of s until it is saturated.
    const double speed = std::min(std::abs(t) * std::exp(hi), std::abs(noncentrality) + 40.0);
    const double step = std::min({0.1, 0.5 / std::sqrt(2.0 * df), 0.5 / std::max(speed, 1.0)});
    const auto count = static_cast<std::size_t>((hi - lo) / step) + 1;
    double total = 0.0;
    for (std::size_t i = 0; i <= count; ++i) {
        total += std::exp(log_integrand(lo + step * static_cast<double>(i)) - top);
    }
    return std::clamp(std::exp(top + std::log(total * step)), 0.0, 1.0);
}

auto noncentral_f_cdf(double f, double df1, double df2, double noncentrality)
    -> Result<double> {
    if (!std::isfinite(f) || !(df1 > 0.0 && df1 <= 1e8) || !(df2 > 0.0 && df2 <= 1e8) ||
        !(noncentrality >= 0.0 && noncentrality <= 1e5)) {
        return make_error<double>(MathError::domain_error);
    }
    if (f <= 0.0) {
        return 0.0;
    }
    return noncentral_f_tail(f, df1, df2, noncentrality, false);
}

auto power_t_test(double effect, std::size_t n, double alpha, TDesign design, bool two_sided)
    -> Result<double> {
    if (!std::isfinite(effect) || n < 2 || n > 10'000'000 || !level_ok(alpha) || alpha < 1e-12) {
        return make_error<double>(MathError::domain_error);
    }
    const double dn = static_cast<double>(n);
    const bool one = design == TDesign::one_sample;
    const double df = one ? dn - 1.0 : 2.0 * dn - 2.0;
    const double delta = effect * std::sqrt(one ? dn : dn / 2.0);
    const auto tail = [df](double t) -> std::optional<double> {
        return optional_of(student_t_two_sided(t, df).transform([](double p) { return 0.5 * p; }));
    };
    const auto critical = upper_point(tail, two_sided ? 0.5 * alpha : alpha);
    if (!critical || (!two_sided && !(alpha < 0.5))) {
        return make_error<double>(MathError::not_implemented);
    }
    // P(T > c), by symmetry the lower tail of the mirrored statistic.
    const double c = *critical;
    return noncentral_t_cdf(-c, df, -delta).and_then([&](double upper) -> Result<double> {
        if (!two_sided) {
            return upper;
        }
        return noncentral_t_cdf(-c, df, delta).transform(
            [upper](double lower) { return std::min(upper + lower, 1.0); });
    });
}

auto power_anova(double effect, std::size_t groups, std::size_t n, double alpha)
    -> Result<double> {
    if (!(effect >= 0.0 && std::isfinite(effect)) || groups < 2 || groups > 10000 || n < 2 ||
        n > 10'000'000 || !level_ok(alpha) || alpha < 1e-12) {
        return make_error<double>(MathError::domain_error);
    }
    const double df1 = static_cast<double>(groups - 1);
    const double total = static_cast<double>(groups) * static_cast<double>(n);
    const double df2 = total - static_cast<double>(groups);
    const auto tail = [&](double f) -> std::optional<double> {
        return optional_of(f_sf(f, df1, df2));
    };
    const auto critical = upper_point(tail, alpha);
    if (!critical) {
        return make_error<double>(MathError::not_converged);
    }
    const double noncentrality = effect * effect * total;
    if (!(noncentrality <= 1e5)) {
        return make_error<double>(MathError::not_implemented);
    }
    return noncentral_f_tail(*critical, df1, df2, noncentrality, true);
}

auto power_two_proportions(double p1, double p2, std::size_t n, double alpha) -> Result<double> {
    if (!(p1 > 0.0 && p1 < 1.0 && p2 > 0.0 && p2 < 1.0) || n < 2 || n > 10'000'000 ||
        !level_ok(alpha) || alpha < 1e-12) {
        return make_error<double>(MathError::domain_error);
    }
    const auto tail = [](double z) -> std::optional<double> { return normal_cdf_of(-z); };
    const auto z = upper_point(tail, 0.5 * alpha);
    if (!z) {
        return make_error<double>(MathError::not_converged);
    }
    const double dn = static_cast<double>(n);
    const double pooled = 0.5 * (p1 + p2);
    const double null = std::sqrt(2.0 * pooled * (1.0 - pooled) / dn);
    const double other = std::sqrt((p1 * (1.0 - p1) + p2 * (1.0 - p2)) / dn);
    const double difference = std::abs(p1 - p2);
    return normal_cdf_of((difference - *z * null) / other) +
           normal_cdf_of((-difference - *z * null) / other);
}

auto sample_size_t_test(double effect, double alpha, double power, TDesign design,
                        bool two_sided) -> Result<std::size_t> {
    if (!level_ok(power) || !std::isfinite(effect) || effect == 0.0 ||
        (!two_sided && effect < 0.0)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return smallest(
        [&](std::size_t n) { return power_t_test(effect, n, alpha, design, two_sided); }, 2,
        power);
}

auto sample_size_anova(double effect, std::size_t groups, double alpha, double power)
    -> Result<std::size_t> {
    if (!level_ok(power) || !(effect > 0.0)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return smallest([&](std::size_t n) { return power_anova(effect, groups, n, alpha); }, 2,
                    power);
}

auto sample_size_two_proportions(double p1, double p2, double alpha, double power)
    -> Result<std::size_t> {
    if (!level_ok(power) || p1 == p2) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return smallest([&](std::size_t n) { return power_two_proportions(p1, p2, n, alpha); }, 2,
                    power);
}

}  // namespace nimblecas
