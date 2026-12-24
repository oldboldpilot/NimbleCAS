// Functions of a complex variable, and the sets of z -> z^2 + c.
// @author Olumuyiwa Oluwasanmi

module nimblecas.field_plots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fractals;
import nimblecas.graphics;
import nimblecas.planar_systems;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::field_plots {

using graphics::Color;
using graphics::Point;
using graphics::Style;
using Complex = std::complex<double>;

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kHole = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kGrid = 121;

auto usable(double v) -> bool { return std::abs(v) <= 1e300; }
auto usable(Complex z) -> bool { return usable(z.real()) && usable(z.imag()); }

auto sampled_part(const ComplexFunction& f, const Area& area, ComplexPart part) -> Result<plot::Grid> {
    return plot::sample_grid(
        [&](double x, double y) {
            const Complex w = f({x, y});
            return usable(w) ? part_of(part, w) : kHole;
        },
        area.x0, area.x1, area.y0, area.y1, kGrid, kGrid);
}

auto on_the_plane(const Options& options) -> Options {
    Options o = options;
    o.x_label = o.x_label.empty() ? "Re" : o.x_label;
    o.y_label = o.y_label.empty() ? "Im" : o.y_label;
    return o;
}

}  // namespace

auto part_of(ComplexPart part, Complex z) -> double {
    switch (part) {
        case ComplexPart::real: return z.real();
        case ComplexPart::imaginary: return z.imag();
        case ComplexPart::modulus: return std::hypot(z.real(), z.imag());
        case ComplexPart::argument: return std::atan2(z.imag(), z.real());
        case ComplexPart::log_modulus: return std::log(std::hypot(z.real(), z.imag()));
    }
    return kHole;
}

// --- Numbers ------------------------------------------------------------------------------------------------

auto complex_list_plot(std::span<const ComplexSeries> series, bool unit_circle, const Options& options) -> Result<Scene> {
    std::size_t count = 0;
    bool good = !series.empty();
    for (const ComplexSeries& s : series) {
        count += s.values.size();
        good = good && std::ranges::all_of(s.values, [](Complex z) { return usable(z); });
    }
    return require_that(good && count > 0)
        .and_then([&] { return require_that(count <= plot::kMaxData / 2 && series.size() <= 64, MathError::not_implemented); })
        .and_then([&] {
            const Color faint = plot::theme(options.dark).ink;
            const Style axis = Style::stroked({faint.r, faint.g, faint.b, 120}, 1.0);
            plot::ShapeLayer layer;
            double left = 0.0;
            double right = 0.0;
            double low = 0.0;
            double high = 0.0;
            const auto take = [&](double x, double y) {
                left = std::min(left, x);
                right = std::max(right, x);
                low = std::min(low, y);
                high = std::max(high, y);
            };
            std::size_t i = 0;
            std::vector<plot::DataShape> marks;
            for (const ComplexSeries& s : series) {
                const Color color = plot::series_color(i++);
                plot::Points line;
                for (const Complex z : s.values) {
                    take(z.real(), z.imag());
                    marks.emplace_back(plot::DataDisc{{z.real(), z.imag()}, 3.2, Style::filled(color)});
                    line.push_back({z.real(), z.imag()});
                }
                if (s.joined && line.size() >= 2) {
                    marks.emplace_back(plot::DataPolygon{std::move(line), Style::stroked(color, 1.4), false});
                }
                if (!s.label.empty()) {
                    layer.legend.push_back({s.label, color});
                }
            }
            if (unit_circle) {
                plot::Points circle;
                for (int k = 0; k < 180; ++k) {
                    circle.push_back({std::cos(kPi * k / 90.0), std::sin(kPi * k / 90.0)});
                }
                take(-1.0, -1.0);
                take(1.0, 1.0);
                layer.shapes.emplace_back(plot::DataPolygon{std::move(circle), axis});
            }
            // The axes stand out a little, and the plot ends with them.
            const double x_room = right > left ? 0.06 * (right - left) : 1.0;
            const double y_room = high > low ? 0.06 * (high - low) : 1.0;
            layer.tight = true;
            layer.shapes.emplace_back(plot::DataPolygon{{{left - x_room, 0.0}, {right + x_room, 0.0}}, axis, false});
            layer.shapes.emplace_back(plot::DataPolygon{{{0.0, low - y_room}, {0.0, high + y_room}}, axis, false});
            layer.shapes.append_range(marks);
            return plot::Plot(on_the_plane(options)).shapes(std::move(layer)).render();
        });
}

auto complex_array_plot(std::span<const std::vector<Complex>> rows, const Options& options) -> Result<Scene> {
    const std::size_t width = rows.empty() ? 0 : rows.front().size();
    return require_that(width > 0 && std::ranges::all_of(rows, [width](const auto& r) { return r.size() == width; }))
        .and_then([&] { return require_that(width <= 1000 && rows.size() <= 1000, MathError::not_implemented); })
        .and_then([&] {
            plot::DataImage image{0.5, static_cast<double>(width) + 0.5, 0.5, static_cast<double>(rows.size()) + 0.5, width, rows.size(), {}};
            for (const Complex z : rows | std::views::join) {
                image.pixels.push_back(plot::domain_color(z));
            }
            plot::ShapeLayer layer;
            layer.shapes.emplace_back(std::move(image));
            layer.tight = true;
            Options o = options;
            const auto numbers = [](std::size_t count, bool down) {
                std::vector<plot::Tick> ticks;
                for (std::size_t k = 0; k < count; k += (count + 11) / 12) {
                    ticks.push_back({static_cast<double>(down ? count - k : k + 1), std::format("{}", k + 1)});
                }
                return ticks;
            };
            // The first row stands at the top.
            o.y_ticks = o.y_ticks.empty() ? numbers(rows.size(), true) : o.y_ticks;
            o.x_ticks = o.x_ticks.empty() ? numbers(width, false) : o.x_ticks;
            return plot::Plot(o).shapes(std::move(layer)).render();
        });
}

// --- Lines of equal value -------------------------------------------------------------------------------------

auto complex_contour_plot(const ComplexFunction& f, const Area& area, ComplexPart part, std::vector<double> levels, bool filled,
                          const Options& options) -> Result<Scene> {
    return require_that(static_cast<bool>(f))
        .and_then([&] { return sound_area(area); })
        .and_then([&] { return sampled_part(f, area, part); })
        .and_then([&](plot::Grid grid) -> Result<Scene> {
            const auto range = usual_range(grid.values);
            if (!range) {
                return make_error<Scene>(MathError::domain_error);
            }
            if (levels.empty()) {
                const auto [lo, hi] = *range;
                for (const plot::Tick& t : plot::linear_ticks(lo, lo < hi ? hi : lo + 1.0, 12).value_or(std::vector<plot::Tick>{})) {
                    levels.push_back(t.value);
                }
                // Values beyond the levels count as the last ones, which keeps the colours for the rest.
                for (double& v : grid.values) {
                    v = std::isnan(v) ? v : std::clamp(v, lo, hi);
                }
            }
            if (part == ComplexPart::argument && !filled) {
                return argument_lines(f, area, levels, options);
            }
            plot::Plot out(on_the_plane(options));
            return (filled ? out.filled_contour(std::move(grid), std::move(levels)) : out.contour(std::move(grid), std::move(levels))).render();
        });
}

namespace {

// A layer with the lines where a grid has each of the levels.
auto add_lines(plot::ShapeLayer& layer, const plot::Grid& grid, double level, Color color,
               const std::function<bool(Point)>& wanted) -> void {
    for (const auto& [a, b] : plot::contour_lines(grid, level).value_or(std::vector<plot::Segment>{})) {
        if (!wanted || (wanted(a) && wanted(b))) {
            layer.shapes.emplace_back(plot::DataPolygon{{a, b}, Style::stroked(color, 1.2), false});
        }
    }
}

}  // namespace

auto argument_lines(const ComplexFunction& f, const Area& area, std::span<const double> levels, const Options& options) -> Result<Scene> {
    // Where arg f = a, f e^(-i a) is real and positive: the sign of the imaginary part changes without a jump.
    plot::ShapeLayer layer;
    layer.tight = true;
    layer.values = {-kPi, kPi};
    for (const double level : levels) {
        const Complex turn{std::cos(level), -std::sin(level)};
        const auto turned = [&](Complex z) { return f(z) * turn; };
        const auto grid = sampled_part(turned, area, ComplexPart::imaginary);
        const Color color = plot::colormap(options.colormap, (level + kPi) / (2.0 * kPi)).value_or(Color{});
        add_lines(layer, grid.value_or(plot::Grid{}), 0.0, color, [&](Point p) {
            const Complex w = turned({p.x, p.y});
            return w.real() > 0.0 && std::abs(w.imag()) <= 0.5 * w.real();
        });
    }
    // The corners give the axes their limits when there is no line.
    layer.shapes.emplace_back(plot::DataPolygon{{{area.x0, area.y0}, {area.x1, area.y1}}, {}, false});
    return plot::Plot(on_the_plane(options)).shapes(std::move(layer)).render();
}

auto conformal_net_plot(const ComplexFunction& f, const Area& area, std::size_t lines, const Options& options) -> Result<Scene> {
    return require_that(static_cast<bool>(f) && lines >= 2)
        .and_then([&] { return require_that(lines <= 60, MathError::not_implemented); })
        .and_then([&] { return sound_area(area); })
        .and_then([&] { return zip_results(sampled_part(f, area, ComplexPart::real), sampled_part(f, area, ComplexPart::imaginary)); })
        .and_then(unpacked([&](const plot::Grid& re, const plot::Grid& im) -> Result<Scene> {
            plot::ShapeLayer layer;
            layer.tight = true;
            layer.legend = {{"Re f", plot::series_color(0)}, {"Im f", plot::series_color(3)}};
            layer.shapes.emplace_back(plot::DataPolygon{{{area.x0, area.y0}, {area.x1, area.y1}}, {}, false});
            const auto a = usual_range(re.values);
            const auto b = usual_range(im.values);
            if (!a || !b) {
                return make_error<Scene>(MathError::domain_error);
            }
            // The same distance between the levels of both, so that the net has squares. It is chosen from the middle nine
            // tenths of the values, so that a pole does not take all lines.
            const auto middle = [](const std::vector<double>& values) {
                std::vector<double> v;
                std::ranges::copy_if(values, std::back_inserter(v), [](double x) { return usable(x); });
                std::ranges::sort(v);
                const auto cut = static_cast<std::ptrdiff_t>(v.size() / 20);
                return *std::next(v.rbegin(), cut) - *std::next(v.begin(), cut);
            };
            const double span = std::max(a->back() - a->front(), b->back() - b->front());
            const double usual = std::min(1.4 * std::max(middle(re.values), middle(im.values)), span);
            const double step = usual > 0.0 ? usual / static_cast<double>(lines) : span > 0.0 ? span / static_cast<double>(lines) : 1.0;
            for (const auto& [grid, range, color] : {std::tuple{std::cref(re), *a, plot::series_color(0)}, std::tuple{std::cref(im), *b, plot::series_color(3)}}) {
                const double first = std::ceil(range.front() / step - 1e-9);
                for (std::size_t i = 0; i <= 8 * lines; ++i) {  // counted: k + 1 can be k for values that hardly differ
                    const double level = (first + static_cast<double>(i)) * step;
                    if (level <= range.back() + 1e-9 * step) {
                        add_lines(layer, grid.get(), level, color, {});
                    }
                }
            }
            return plot::Plot(on_the_plane(options)).shapes(std::move(layer)).render();
        }));
}

auto conformal_map_plot(const ComplexFunction& f, const Area& area, std::size_t n, const Options& options) -> Result<Scene> {
    return require_that(static_cast<bool>(f) && n >= 2)
        .and_then([&] { return require_that(n <= 60, MathError::not_implemented); })
        .and_then([&] { return sound_area(area); })
        .and_then([&] {
            plot::Plot out(on_the_plane(options));
            constexpr int kSteps = 160;
            std::vector<double> xs;
            std::vector<double> ys;
            plot::ShapeLayer layer;
            layer.legend = {{"images of Re z = c", plot::series_color(0)}, {"images of Im z = c", plot::series_color(3)}};
            std::vector<plot::Points> pieces;
            const auto trace = [&](Complex from, Complex to, Color color) {
                plot::Points piece;
                const auto end = [&] {
                    if (piece.size() >= 2) {
                        layer.shapes.emplace_back(plot::DataPolygon{piece, Style::stroked(color, 1.2), false});
                    }
                    piece.clear();
                };
                for (int k = 0; k <= kSteps; ++k) {
                    const double t = static_cast<double>(k) / kSteps;
                    const Complex w = f({std::lerp(from.real(), to.real(), t), std::lerp(from.imag(), to.imag(), t)});
                    if (usable(w)) {
                        piece.push_back({w.real(), w.imag()});
                        xs.push_back(w.real());
                        ys.push_back(w.imag());
                    } else {
                        end();
                    }
                }
                end();
            };
            for (std::size_t k = 0; k < n; ++k) {
                const double t = static_cast<double>(k) / static_cast<double>(n - 1);
                const double x = std::lerp(area.x0, area.x1, t);
                const double y = std::lerp(area.y0, area.y1, t);
                trace({x, area.y0}, {x, area.y1}, plot::series_color(0));
                trace({area.x0, y}, {area.x1, y}, plot::series_color(3));
            }
            return require_that(!layer.shapes.empty()).and_then([&] {
                // Images near a pole run far out; the axes show the rest.
                Options o = on_the_plane(options);
                for (const auto& [values, lo, hi] : {std::tuple{std::ref(xs), std::ref(o.x_min), std::ref(o.x_max)},
                                                     std::tuple{std::ref(ys), std::ref(o.y_min), std::ref(o.y_max)}}) {
                    const auto range = usual_range(values.get()).value_or(std::array{0.0, 1.0});
                    const double pad = 0.03 * (range.back() - range.front());
                    if (pad > 0.0) {
                        lo.get() = lo.get().value_or(range.front() - pad);
                        hi.get() = hi.get().value_or(range.back() + pad);
                    }
                }
                return plot::Plot(o).shapes(std::move(layer)).render();
            });
        });
}

auto complex_region_plot(const std::function<bool(Complex)>& inside, const Area& area, const Options& options) -> Result<Scene> {
    return require_that(static_cast<bool>(inside)).and_then([&] { return sound_area(area); }).and_then([&] {
        return plot::Plot(on_the_plane(options))
            .region([&](double x, double y) { return inside({x, y}); }, area.x0, area.x1, area.y0, area.y1)
            .render();
    });
}

// --- Over a real variable -----------------------------------------------------------------------------------------

auto re_im_plot(const ComplexCurve& f, double a, double b, const Options& options) -> Result<Scene> {
    return require_that(static_cast<bool>(f)).and_then([&] {
        return plot::Plot(options)
            .function([&](double x) { return f(x).real(); }, a, b, "Re")
            .function([&](double x) { return f(x).imag(); }, a, b, "Im")
            .render();
    });
}

auto abs_arg_plot(const ComplexCurve& f, double a, double b, const Options& options) -> Result<Scene> {
    return require_that(f && usable(a) && usable(b) && a < b).and_then([&] {
        constexpr int kSteps = 480;
        plot::ShapeLayer layer;
        std::vector<double> heights;
        std::optional<std::pair<double, Complex>> before;
        plot::Points line;
        std::vector<plot::DataShape> lines;
        const auto end = [&] {
            if (line.size() >= 2) {
                lines.emplace_back(plot::DataPolygon{line, Style::stroked(plot::theme(options.dark).ink, 1.4), false});
            }
            line.clear();
        };
        for (int k = 0; k <= kSteps; ++k) {
            const double x = std::lerp(a, b, static_cast<double>(k) / kSteps);
            const Complex w = f(x);
            const double size = part_of(ComplexPart::modulus, w);
            if (!usable(w) || !usable(size)) {
                before.reset();
                end();
                continue;
            }
            heights.push_back(size);
            line.push_back({x, size});
            if (before) {
                const auto& [x0, w0] = *before;
                // The turn of the middle: of the sum of the two directions.
                const double turn = part_of(ComplexPart::argument, 0.5 * w0 + 0.5 * w) / (2.0 * kPi);
                const Color color = plot::colormap("hsv", turn - std::floor(turn)).value_or(Color{});
                layer.shapes.emplace_back(plot::DataPolygon{{{x0, 0.0}, {x0, part_of(ComplexPart::modulus, w0)}, {x, size}, {x, 0.0}},
                                                            {.fill = color, .stroke = color, .width = 0.4, .dash = {}}});
            }
            before = std::pair{x, w};
        }
        end();
        layer.shapes.append_range(lines);
        return require_that(!heights.empty()).and_then([&] {
            Options o = options;
            o.x_min = o.x_min.value_or(a);
            o.x_max = o.x_max.value_or(b);
            o.y_min = o.y_min.value_or(0.0);
            const auto range = usual_range(heights).value_or(std::array{0.0, 1.0});
            if (range.back() > 0.0 && range.back() < std::ranges::max(heights)) {
                o.y_max = o.y_max.value_or(range.back());  // a pole
            }
            return plot::Plot(o).shapes(std::move(layer)).render();
        });
    });
}

// --- Iterated maps ---------------------------------------------------------------------------------------------------

namespace {

auto escape_plot(const std::function<Result<Membership>(double, double)>& ask, const Area& area, const IterationOptions& how,
                 const Options& options) -> Result<Scene> {
    std::size_t rows = 0;
    return sound_area(area)
        .and_then([&] { return require_that(how.iterations >= 1 && how.columns >= 16); })
        .and_then([&] {
            rows = rows_for(area, options, std::min<std::size_t>(how.columns, 1000));
            return require_that(how.columns <= 1000 && how.iterations <= 10'000 &&
                                    static_cast<double>(how.columns) * static_cast<double>(rows) * static_cast<double>(how.iterations) <= 2e8,
                                MathError::not_implemented);
        })
        .and_then([&] {
            const auto pixel = [&](std::size_t k) -> Result<Color> {
                const std::size_t row = k / how.columns;
                const double x = std::lerp(area.x0, area.x1, (static_cast<double>(k % how.columns) + 0.5) / static_cast<double>(how.columns));
                const double y = std::lerp(area.y1, area.y0, (static_cast<double>(row) + 0.5) / static_cast<double>(rows));
                return ask(x, y).transform([&](const Membership& m) {
                    if (m.in_set != DynamicsVerdict::refuted) {
                        return graphics::kBlack;
                    }
                    // The colours turn twice in each fourfold of the steps.
                    const double t = std::log2(1.0 + static_cast<double>(m.iterations)) / 2.0;
                    const double part = t - 2.0 * std::floor(t / 2.0);
                    return plot::colormap(options.colormap, 0.15 + 0.85 * (part < 1.0 ? part : 2.0 - part)).value_or(Color{});
                });
            };
            return try_transform(std::views::iota(std::size_t{0}, how.columns * rows), pixel);
        })
        .and_then([&](std::vector<Color> pixels) {
            plot::ShapeLayer layer;
            layer.tight = true;
            layer.shapes.emplace_back(plot::DataImage{area.x0, area.x1, area.y0, area.y1, how.columns, rows, std::move(pixels)});
            return plot::Plot(on_the_plane(options)).shapes(std::move(layer)).render();
        });
}

}  // namespace

auto mandelbrot_plot(const Area& area, const IterationOptions& how, const Options& options) -> Result<Scene> {
    return escape_plot([&](double x, double y) { return mandelbrot_membership(x, y, how.iterations); }, area, how, options);
}

auto julia_plot(Complex c, const Area& area, const IterationOptions& how, const Options& options) -> Result<Scene> {
    return require_that(usable(c)).and_then([&] {
        return escape_plot([&](double x, double y) { return julia_membership(c.real(), c.imag(), x, y, how.iterations); }, area, how, options);
    });
}

}  // namespace nimblecas::field_plots
