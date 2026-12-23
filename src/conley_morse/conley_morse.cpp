// @author Olumuyiwa Oluwasanmi

module nimblecas.conley_morse;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;
using Graph = std::vector<std::vector<std::size_t>>;

struct Interval {
    double low;
    double high;
};

// Every operation is rounded to nearest, so one step outwards holds the true result.
auto outward(double low, double high) -> Interval {
    return {std::nextafter(low, -std::numeric_limits<double>::infinity()),
            std::nextafter(high, std::numeric_limits<double>::infinity())};
}

auto times(Interval a, Interval b) -> Interval {
    const std::array<double, 4> p{a.low * b.low, a.low * b.high, a.high * b.low, a.high * b.high};
    return outward(std::ranges::min(p), std::ranges::max(p));
}

auto plus(Interval a, Interval b) -> Interval { return outward(a.low + b.low, a.high + b.high); }

// Tarjan's strongly connected components without recursion, in reverse topological order.
auto components(const Graph& g) -> std::vector<std::vector<std::size_t>> {
    constexpr std::size_t unseen = std::numeric_limits<std::size_t>::max();
    const std::size_t n = g.size();
    std::vector<std::size_t> index(n, unseen);
    std::vector<std::size_t> low(n, 0);
    std::vector<bool> held(n, false);
    std::vector<std::size_t> stack;
    std::vector<std::pair<std::size_t, std::size_t>> work;  // vertex, next edge
    std::vector<std::vector<std::size_t>> out;
    std::size_t next = 0;
    const auto enter = [&](std::size_t v) {
        index[v] = low[v] = next++;
        stack.push_back(v);
        held[v] = true;
        work.emplace_back(v, 0);
    };
    for (std::size_t root = 0; root < n; ++root) {
        if (index[root] != unseen) {
            continue;
        }
        enter(root);
        while (!work.empty()) {
            const std::size_t v = work.back().first;
            const std::size_t edge = work.back().second;
            if (edge < g[v].size()) {
                ++work.back().second;
                const std::size_t w = g[v][edge];
                if (index[w] == unseen) {
                    enter(w);
                } else if (held[w]) {
                    low[v] = std::min(low[v], index[w]);
                }
                continue;
            }
            work.pop_back();
            if (!work.empty()) {
                const std::size_t parent = work.back().first;
                low[parent] = std::min(low[parent], low[v]);
            }
            if (low[v] != index[v]) {
                continue;
            }
            std::vector<std::size_t> component;
            std::size_t w = unseen;
            while (w != v) {
                w = stack.back();
                stack.pop_back();
                held[w] = false;
                component.push_back(w);
            }
            std::ranges::sort(component);
            out.push_back(std::move(component));
        }
    }
    return out;
}

}  // namespace

auto logistic_enclosure(double r) -> BoxEnclosure {
    return [r](std::span<const double> low, std::span<const double> high, std::span<double> out_low,
               std::span<double> out_high) -> Result<void> {
        if (low.size() != 1 || high.size() != 1 || out_low.size() != 1 || out_high.size() != 1 || !(r >= 0.0)) {
            return make_error<void>(MathError::domain_error);
        }
        // x (1 - x) rises to 1/2 and falls after it, so its range is given by the ends and 1/4.
        const auto value = [](double x) { return times({x, x}, outward(1.0 - x, 1.0 - x)); };
        const Interval a = value(low.front());
        const Interval b = value(high.front());
        const bool peak = low.front() <= 0.5 && high.front() >= 0.5;
        const Interval range{std::min(a.low, b.low), peak ? 0.25 : std::max(a.high, b.high)};
        const Interval image = times({r, r}, range);
        out_low.front() = image.low;
        out_high.front() = image.high;
        return {};
    };
}

auto henon_enclosure(double a, double b) -> BoxEnclosure {
    return [a, b](std::span<const double> low, std::span<const double> high, std::span<double> out_low,
                  std::span<double> out_high) -> Result<void> {
        if (low.size() != 2 || high.size() != 2 || out_low.size() != 2 || out_high.size() != 2) {
            return make_error<void>(MathError::domain_error);
        }
        const Interval x{low.front(), high.front()};
        const Interval y{low.back(), high.back()};
        const bool through_zero = x.low <= 0.0 && x.high >= 0.0;
        const Interval ends = outward(std::min(x.low * x.low, x.high * x.high),
                                      std::max(x.low * x.low, x.high * x.high));
        const Interval square{through_zero ? 0.0 : ends.low, ends.high};
        const Interval first = plus(plus({1.0, 1.0}, times({-a, -a}, square)), y);
        const Interval second = times({b, b}, x);
        out_low.front() = first.low;
        out_high.front() = first.high;
        out_low.back() = second.low;
        out_high.back() = second.high;
        return {};
    };
}

auto morse_decomposition(const BoxEnclosure& map, std::span<const double> low, std::span<const double> high,
                         std::span<const std::size_t> divisions) -> Result<MorseDecomposition> {
    using Out = MorseDecomposition;
    const std::size_t d = low.size();
    if (!map || d == 0 || high.size() != d || divisions.size() != d) {
        return make_error<Out>(MathError::domain_error);
    }
    for (std::size_t i = 0; i < d; ++i) {
        if (!std::isfinite(low[i]) || !std::isfinite(high[i]) || !(low[i] < high[i]) || divisions[i] == 0 ||
            !std::isfinite(high[i] - low[i])) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    std::size_t total = 1;
    for (const std::size_t n : divisions) {
        if (d > 3 || n > (std::size_t{1} << 18U) / total) {
            return make_error<Out>(MathError::not_implemented);
        }
        total *= n;
    }
    // Grid lines, the same number for both boxes that share one, so that no gap is left.
    std::vector<Vec> lines(d);
    for (std::size_t i = 0; i < d; ++i) {
        for (std::size_t k = 0; k <= divisions[i]; ++k) {
            const double line =
                low[i] + (high[i] - low[i]) * (static_cast<double>(k) / static_cast<double>(divisions[i]));
            lines[i].push_back(k == divisions[i] ? high[i] : line);
        }
    }
    Graph graph(total);
    Vec a(d);
    Vec b(d);
    Vec image_low(d);
    Vec image_high(d);
    std::size_t edges = 0;
    for (std::size_t box = 0; box < total; ++box) {
        std::size_t rest = box;
        for (std::size_t i = 0; i < d; ++i) {
            const std::size_t k = rest % divisions[i];
            const std::size_t after = k + 1;
            rest /= divisions[i];
            a[i] = lines[i][k];
            b[i] = lines[i][after];
        }
        if (auto ok = map(a, b, image_low, image_high); !ok) {
            return make_error<Out>(ok.error());
        }
        std::vector<std::size_t> targets{0};
        std::size_t stride = 1;
        for (std::size_t i = 0; i < d; ++i) {
            if (!(image_low[i] <= image_high[i])) {
                return make_error<Out>(MathError::domain_error);
            }
            // The closed boxes that meet the closed image.
            const auto from = std::ranges::lower_bound(lines[i], image_low[i]);
            const auto to = std::ranges::upper_bound(lines[i], image_high[i]);
            auto first = static_cast<std::size_t>(from - lines[i].begin());
            const auto last = static_cast<std::size_t>(to - lines[i].begin());
            first = first > 0 ? first - 1 : 0;
            std::vector<std::size_t> wider;
            for (std::size_t k = first; k < std::min(last, divisions[i]); ++k) {
                if (image_high[i] < lines[i].front() || image_low[i] > lines[i].back()) {
                    break;
                }
                for (const std::size_t t : targets) {
                    wider.push_back(t + k * stride);
                }
            }
            targets = std::move(wider);
            stride *= divisions[i];
        }
        edges += targets.size();
        if (edges > (std::size_t{1} << 24U)) {
            return make_error<Out>(MathError::not_implemented);
        }
        std::ranges::sort(targets);
        graph[box] = std::move(targets);
    }
    const auto found = components(graph);
    std::vector<std::size_t> of(total, 0);
    for (std::size_t c = 0; c < found.size(); ++c) {
        for (const std::size_t v : found[c]) {
            of[v] = c;
        }
    }
    Out out;
    constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> number(found.size(), none);
    for (std::size_t c = 0; c < found.size(); ++c) {
        const std::size_t v = found[c].front();
        if (found[c].size() > 1 || std::ranges::binary_search(graph[v], v)) {
            number[c] = out.sets.size();
            out.sets.push_back({found[c]});
        }
    }
    if (out.sets.size() > 512) {
        return make_error<Out>(MathError::not_implemented);
    }
    // Components come sinks first, so what each one reaches is known when it is met.
    std::vector<std::set<std::size_t>> reach(found.size());
    for (std::size_t c = 0; c < found.size(); ++c) {
        for (const std::size_t v : found[c]) {
            for (const std::size_t w : graph[v]) {
                const std::size_t t = of[w];
                if (t == c) {
                    continue;
                }
                reach[c].insert(reach[t].begin(), reach[t].end());
                if (number[t] != none) {
                    reach[c].insert(number[t]);
                }
            }
        }
        if (number[c] != none) {
            for (const std::size_t j : reach[c]) {
                out.order.emplace_back(number[c], j);
            }
        }
    }
    return out;
}

}  // namespace nimblecas
