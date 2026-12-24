// Adaptive sampling of curves and contouring of grids.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plot;

import std;
import nimblecas.core;
import nimblecas.graphics;

namespace nimblecas::plot {

namespace {

using graphics::Point;

constexpr std::size_t kMaxSamples = 100'000;

// The spread of the middle 90% of the values, which poles do not dominate.
auto typical_spread(std::vector<double> values) -> double {
    std::erase_if(values, [](double v) { return !usable(v); });
    if (values.empty()) {
        return 1.0;
    }
    std::ranges::sort(values);
    const std::size_t cut = values.size() / 20;
    const std::size_t top = values.size() - 1 - cut;
    const double spread = values[top] - values[cut];
    return spread > 0.0 ? spread : std::max(1.0, std::abs(values[cut]) * 1e-6);
}

class Sampler {
public:
    Sampler(const Function& f, double spread, std::size_t depth) : f_(f), spread_(spread), depth_(depth) {}

    std::vector<Points> pieces;

    auto start(double x, double y) -> void {
        cut();
        add(x, y);
    }
    auto cut() -> void { open_ = false; }

    // Appends the graph over (l, r], whose ends are known.
    auto interval(double l, double fl, double r, double fr, std::size_t level) -> void {
        const double m = 0.5 * l + 0.5 * r;
        if (level < depth_ && m > l && m < r && samples_ < kMaxSamples) {
            const double fm = f_(m);
            ++samples_;
            const bool a = usable(fl);
            const bool b = usable(fm);
            const bool c = usable(fr);
            const bool mixed = (a || b || c) && !(a && b && c);
            const bool bends = a && b && c && std::abs(fm - (0.5 * fl + 0.5 * fr)) > 0.002 * spread_;
            if (mixed || bends) {
                interval(l, fl, m, fm, level + 1);
                interval(m, fm, r, fr, level + 1);
                return;
            }
        }
        if (!usable(fr)) {
            cut();
            return;
        }
        if (!usable(fl) || jumps(l, fl, r, fr)) {
            cut();
        }
        add(r, fr);
    }

private:
    const Function& f_;
    double spread_;
    std::size_t depth_;
    std::size_t samples_{0};
    bool open_{false};

    auto add(double x, double y) -> void {
        if (!usable(y)) {
            return;
        }
        if (!open_) {
            pieces.emplace_back();
            open_ = true;
        }
        pieces.back().push_back({x, y});
    }

    // Whether the step between the ends stays large however far the interval is halved.
    auto jumps(double l, double fl, double r, double fr) -> bool {
        const double small = 0.02 * spread_;
        for (int i = 0; i < 48 && std::abs(fr - fl) > small; ++i) {
            const double m = 0.5 * l + 0.5 * r;
            if (!(m > l && m < r)) {
                return true;
            }
            const double fm = f_(m);
            if (!usable(fm)) {
                return true;
            }
            if (std::abs(fm - fl) > std::abs(fr - fm)) {
                r = m;
                fr = fm;
            } else {
                l = m;
                fl = fm;
            }
        }
        return std::abs(fr - fl) > small;
    }
};

}  // namespace

auto sample_function(const Function& f, double a, double b, const SampleOptions& options)
    -> Result<std::vector<Points>> {
    if (!usable(a) || !usable(b) || !(a < b) || options.initial < 2 || options.initial > 5000 ||
        options.depth > 16 || options.exclusions.size() > 1000) {
        return make_error<std::vector<Points>>(MathError::domain_error);
    }
    // The parts between the exclusions, each stopping short of them.
    std::vector<double> holes;
    std::ranges::copy_if(options.exclusions, std::back_inserter(holes), [&](double x) { return x >= a && x <= b; });
    std::ranges::sort(holes);
    const double margin = (b - a) * 1e-9;
    std::vector<std::pair<double, double>> parts;
    double from = a;
    for (const double hole : holes) {
        if (hole - margin > from) {
            parts.emplace_back(from, hole - margin);
        }
        from = std::max(from, hole + margin);
    }
    if (from < b) {
        parts.emplace_back(from, b);
    }

    const auto intervals = static_cast<double>(options.initial);
    std::vector<double> probe;
    for (std::size_t i = 0; i <= options.initial; ++i) {
        probe.push_back(f(std::lerp(a, b, static_cast<double>(i) / intervals)));
    }
    Sampler sampler(f, typical_spread(std::move(probe)), options.depth);
    for (const auto& [lo, hi] : parts) {
        const auto count = static_cast<std::size_t>(std::clamp(std::ceil((hi - lo) / (b - a) * intervals), 2.0, intervals));
        double x = lo;
        double y = f(x);
        sampler.start(x, y);
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? hi : std::lerp(lo, hi, static_cast<double>(i) / static_cast<double>(count));
            if (!(next > x)) {
                continue;
            }
            const double value = f(next);
            sampler.interval(x, y, next, value, 0);
            x = next;
            y = value;
        }
        sampler.cut();
    }
    return std::move(sampler.pieces);
}

auto Grid::at(std::size_t column, std::size_t row) const -> double {
    const std::size_t index = row * columns + column;
    return values[index];
}
auto Grid::x(std::size_t column) const -> double {
    return std::lerp(x0, x1, static_cast<double>(column) / static_cast<double>(columns - 1));
}
auto Grid::y(std::size_t row) const -> double {
    return std::lerp(y0, y1, static_cast<double>(row) / static_cast<double>(rows - 1));
}

auto sample_grid(const Field& f, double x0, double x1, double y0, double y1, std::size_t columns, std::size_t rows)
    -> Result<Grid> {
    if (!usable(x0) || !usable(x1) || !usable(y0) || !usable(y1) || !(x0 < x1) || !(y0 < y1) || columns < 2 ||
        rows < 2) {
        return make_error<Grid>(MathError::domain_error);
    }
    if (columns > kMaxGrid || rows > kMaxGrid) {
        return make_error<Grid>(MathError::not_implemented);
    }
    Grid out{x0, x1, y0, y1, columns, rows, {}};
    out.values.reserve(columns * rows);
    for (std::size_t j = 0; j < rows; ++j) {
        for (std::size_t i = 0; i < columns; ++i) {
            out.values.push_back(f(out.x(i), out.y(j)));
        }
    }
    return out;
}

auto settled(Grid grid, std::span<const double> levels) -> Grid {
    double least = std::numeric_limits<double>::infinity();
    double most = -least;
    for (const double v : grid.values) {
        least = usable(v) ? std::min(least, v) : least;
        most = usable(v) ? std::max(most, v) : most;
    }
    const auto slack = [](double differences, double a, double b) {
        return 1e-12 * differences + 1e-15 * std::max(std::abs(a), std::abs(b));
    };
    // The largest difference to the points around one.
    const auto around = [&grid](std::size_t i, std::size_t j, double v) {
        double out = 0.0;
        for (std::size_t n = j - std::min<std::size_t>(j, 1); n <= std::min(j + 1, grid.rows - 1); ++n) {
            for (std::size_t m = i - std::min<std::size_t>(i, 1); m <= std::min(i + 1, grid.columns - 1); ++m) {
                const double other = grid.at(m, n);
                out = usable(other) ? std::max(out, std::abs(other - v)) : out;
            }
        }
        return out;
    };
    std::vector<double> values = grid.values;
    auto value = values.begin();
    for (std::size_t j = 0; j < grid.rows; ++j) {
        for (std::size_t i = 0; i < grid.columns; ++i, ++value) {
            const double v = *value;
            if (!usable(v)) {
                continue;
            }
            const auto above = std::ranges::lower_bound(levels, v);
            for (const auto& near : {above, above == levels.begin() ? above : std::ranges::prev(above)}) {
                if (near != levels.end() && std::abs(v - *near) <= slack(most - least, v, *near) &&
                    std::abs(v - *near) <= slack(around(i, j, v), v, *near)) {
                    *value = *near;
                }
            }
        }
    }
    grid.values = std::move(values);
    return grid;
}

auto contour_lines(const Grid& given, double level) -> Result<std::vector<Segment>> {
    if (given.columns < 2 || given.rows < 2 || given.columns > kMaxGrid || given.rows > kMaxGrid ||
        given.values.size() != given.columns * given.rows || !usable(level) || !usable(given.x0) || !usable(given.x1) ||
        !usable(given.y0) || !usable(given.y1)) {
        return make_error<std::vector<Segment>>(MathError::domain_error);
    }
    const Grid grid = settled(given, std::array{level});
    std::vector<Segment> out;
    for (std::size_t j = 0; j + 1 < grid.rows; ++j) {
        for (std::size_t i = 0; i + 1 < grid.columns; ++i) {
            // Corners anticlockwise from the lower left; side k joins corner k to the next.
            const std::array<double, 4> z{grid.at(i, j), grid.at(i + 1, j), grid.at(i + 1, j + 1), grid.at(i, j + 1)};
            if (!std::ranges::all_of(z, usable)) {
                continue;
            }
            const std::array<Point, 4> corner{{{grid.x(i), grid.y(j)},
                                               {grid.x(i + 1), grid.y(j)},
                                               {grid.x(i + 1), grid.y(j + 1)},
                                               {grid.x(i), grid.y(j + 1)}}};
            std::array<std::optional<Point>, 4> cross;
            std::size_t crossings = 0;
            for (std::size_t k = 0; k < 4; ++k) {
                const std::size_t n = (k + 1) % 4;
                if ((z.at(k) >= level) != (z.at(n) >= level)) {
                    const double t = std::clamp((level - z.at(k)) / (z.at(n) - z.at(k)), 0.0, 1.0);
                    cross.at(k) = Point{std::lerp(corner.at(k).x, corner.at(n).x, t),
                                        std::lerp(corner.at(k).y, corner.at(n).y, t)};
                    ++crossings;
                }
            }
            if (crossings == 2) {
                Segment segment{};
                std::size_t used = 0;
                for (const auto& p : cross) {
                    if (p) {
                        segment.at(used++) = *p;
                    }
                }
                // The line can only touch the cell, at a corner that is on the level.
                if (segment.front() != segment.back()) {
                    out.push_back(segment);
                }
            } else if (crossings == 4) {
                std::array<double, 4> w{};
                double largest = 0.0;
                for (std::size_t k = 0; k < 4; ++k) {
                    w.at(k) = z.at(k) - level;
                    largest = std::max(largest, std::abs(w.at(k)));
                }
                for (double& v : w) {
                    v /= largest;
                }
                // The value at the saddle point has the sign of (w0 w2 - w1 w3) over
                // (w0 + w2 - w1 - w3), which is positive when corners 0 and 2 are the upper ones.
                const bool first_up = z.at(0) >= level;
                const double saddle = (w.at(0) * w.at(2) - w.at(1) * w.at(3)) * (first_up ? 1.0 : -1.0);
                const bool centre_up = saddle >= -1e-12;  // a tie, up to rounding, is above
                // With the centre on the side of corner 0, the lines cut off corners 1 and 3.
                std::array<Segment, 2> pieces{};
                if (centre_up == first_up) {
                    pieces = {{{*cross.at(0), *cross.at(1)}, {*cross.at(2), *cross.at(3)}}};
                } else {
                    pieces = {{{*cross.at(3), *cross.at(0)}, {*cross.at(1), *cross.at(2)}}};
                }
                std::ranges::copy_if(pieces, std::back_inserter(out), [](const Segment& s) { return s.front() != s.back(); });
            }
        }
    }
    return out;
}

}  // namespace nimblecas::plot
