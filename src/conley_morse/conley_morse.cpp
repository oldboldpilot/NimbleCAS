// @author Olumuyiwa Oluwasanmi

module nimblecas.conley_morse;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;
using Graph2 = std::vector<std::vector<std::size_t>>;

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

// The components with their vertices, sinks first.
auto components(const Graph2& g, std::vector<Edge> edges) -> Result<std::vector<std::vector<std::size_t>>> {
    using Out = std::vector<std::vector<std::size_t>>;
    return Graph::make(g.size(), std::move(edges), Directedness::directed)
        .and_then(strongly_connected_components)
        .transform([](const Components& found) {
            // nimblecas.graph numbers them sources first.
            Out out(found.count);
            for (std::size_t v = 0; v < found.label.size(); ++v) {
                const std::size_t place = found.count - 1 - found.label[v];
                out[place].push_back(v);
            }
            return out;
        });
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
    Graph2 graph(total);
    Vec a(d);
    Vec b(d);
    Vec image_low(d);
    Vec image_high(d);
    std::vector<Edge> edges;
    return try_for_each(std::views::iota(0UZ, total), [&](std::size_t box) -> Result<void> {
        std::size_t rest = box;
        for (std::size_t i = 0; i < d; ++i) {
            const std::size_t k = rest % divisions[i];
            const std::size_t after = k + 1;
            rest /= divisions[i];
            a[i] = lines[i][k];
            b[i] = lines[i][after];
        }
        return map(a, b, image_low, image_high).and_then([&]() -> Result<void> {
            std::vector<std::size_t> targets{0};
            std::size_t stride = 1;
            for (std::size_t i = 0; i < d; ++i) {
                if (!(image_low[i] <= image_high[i])) {
                    return make_error<void>(MathError::domain_error);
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
            if (targets.size() > Graph::kMaxEdges - edges.size()) {
                return make_error<void>(MathError::not_implemented);
            }
            for (const std::size_t t : targets) {
                edges.push_back({box, t});
            }
            std::ranges::sort(targets);
            graph[box] = std::move(targets);
            return {};
        });
    }).and_then([&] { return components(graph, std::move(edges)); }).and_then([&](const auto& made) -> Result<Out> {
        const auto& found = made;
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
        return std::move(out);
    });
}

}  // namespace nimblecas
