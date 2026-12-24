// The implementation of nimblecas.control_plots.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_plots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.linear_systems;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::control_plots {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Point;
using graphics::Style;
using lti::Complex;
using plot::series_color;

constexpr double kPi = std::numbers::pi;
constexpr std::size_t kPoints = 500;

auto demand(bool right, MathError error = MathError::domain_error) -> Result<void> { return right ? Result<void>{} : make_error<void>(error); }

auto faint(const Options& o) -> Color {
    const Color ink = plot::theme(o.dark).ink;
    return {ink.r, ink.g, ink.b, 90};
}
auto dashed(Color c, double width = 1.0) -> Style { return {.fill = {}, .stroke = c, .width = width, .dash = {4.0, 3.0}}; }

struct Frame {
    double left;
    double right;
    double low;
    double high;
};
// Wider or higher, so that a plot with equal units fills its page. `beside` pixels are taken by a legend.
auto filling(Frame f, const Options& o, double beside) -> Frame {
    const double shape = std::max(o.width - 60.0 - beside, 40.0) / std::max(o.height - 60.0 - (o.title.empty() ? 0.0 : 22.0), 40.0);
    const double wide = f.right - f.left;
    const double tall = f.high - f.low;
    const double x = std::max(0.5 * (tall * shape - wide), 0.0);
    const double y = std::max(0.5 * (wide / shape - tall), 0.0);
    return {f.left - x, f.right + x, f.low - y, f.high + y};
}

struct Roots {
    std::vector<Complex> poles;
    std::vector<Complex> zeros;
};
auto roots_of(const TransferFunction& g) -> Result<Roots> {
    return zip_results(lti::poles(g), lti::zeros(g)).transform(unpacked([](std::vector<Complex> p, std::vector<Complex> z) {
        return Roots{std::move(p), std::move(z)};
    }));
}

// Frequencies, evenly spaced on a logarithmic axis.
auto frequencies(std::span<const Complex> roots, double dt, const FrequencyOptions& how) -> Result<std::vector<double>> {
    double least = std::numeric_limits<double>::infinity();
    double most = 0.0;
    for (const Complex r : roots) {
        // In discrete time the frequency whose exponential has the direction of the root, or its distance from 1.
        const double size = dt > 0.0 ? std::max(std::abs(std::arg(r)), std::min(std::abs(r - 1.0), kPi)) / dt : std::abs(r);
        if (size > 1e-9 && size < 1e12) {
            least = std::min(least, size);
            most = std::max(most, size);
        }
    }
    const double end = dt > 0.0 ? kPi / dt * (1.0 - 1e-9) : std::numeric_limits<double>::infinity();
    const double lo = how.omega_min.value_or(most > 0.0 ? 0.1 * least : dt > 0.0 ? 1e-2 * end : 1e-2);
    const double hi = std::min(how.omega_max.value_or(dt > 0.0 ? end : most > 0.0 ? 10.0 * most : 1e2), end);
    return demand(lo > 0.0 && lo < hi && hi <= 1e200).transform([&] {
        std::vector<double> out;
        const double a = std::log10(lo);
        const double b = std::log10(hi);
        for (std::size_t i = 0; i < kPoints; ++i) {
            out.push_back(i == 0 ? lo : i + 1 == kPoints ? hi : std::pow(10.0, std::lerp(a, b, static_cast<double>(i) / static_cast<double>(kPoints - 1))));
        }
        return out;
    });
}
auto frequencies_of(const TransferFunction& g, const FrequencyOptions& how) -> Result<std::vector<double>> {
    return roots_of(g).and_then([&](Roots r) {
        r.poles.append_range(r.zeros);
        return frequencies(r.poles, g.dt, how);
    });
}

// The frequencies at which the system has a size: not those that meet a pole or a zero on the axis.
auto with_a_size(const TransferFunction& g, std::vector<double> omegas) -> Result<std::vector<double>> {
    const TransferFunction prompt{g.num, g.den, g.dt};
    std::erase_if(omegas, [&](double w) {
        return lti::evaluate(prompt, g.dt > 0.0 ? std::polar(1.0, w * g.dt) : Complex{0.0, w}).value_or(Complex{}) == Complex{};
    });
    return demand(omegas.size() >= 2, MathError::undefined_value).transform([&] { return std::move(omegas); });
}

auto line_of(plot::Points points, Style style) -> plot::DataPolygon { return {std::move(points), std::move(style), false}; }

// Every 45 or 90 degrees, as the range needs it.
auto degree_ticks(double lo, double hi) -> std::vector<plot::Tick> {
    const double step = hi - lo > 720.0 ? 180.0 : hi - lo > 200.0 ? 90.0 : hi - lo > 70.0 ? 45.0 : 0.0;
    std::vector<plot::Tick> out;
    for (double k = std::floor(lo / std::max(step, 1.0)); step > 0.0 && k * step <= hi + step && out.size() < 60; k += 1.0) {
        out.push_back({k * step, plot::short_number(k * step)});
    }
    return out;
}
// Limits that end on ticks.
auto settle(Options& o, double lo, double hi) -> void {
    const auto ticks = degree_ticks(lo, hi);
    if (ticks.size() >= 2 && !o.y_min && !o.y_max) {
        o.y_min = std::min(ticks.front().value, lo);
        o.y_max = std::max(ticks.back().value, hi);
        o.y_ticks = ticks;
    }
}

// One plot above another, with their axes at one place.
auto stacked(const Scene& upper, const Scene& lower, const Options& options) -> Result<Scene> {
    return plot::blank_page(options).transform([&](Scene page) {
        const double top = options.title.empty() ? 0.0 : 22.0;
        page.elements.clear();
        plot::put_label(page, {.at = {options.width / 2.0, 20.0}, .text = options.title, .size = 14.0, .color = plot::theme(options.dark).ink, .anchor = Anchor::middle});
        graphics::Group first{.elements = upper.elements, .transform = graphics::Affine::translate(0.0, top), .clip = {}};
        graphics::Group second{.elements = lower.elements, .transform = graphics::Affine::translate(0.0, top + upper.height), .clip = {}};
        page.add(std::move(first));
        page.add(std::move(second));
        return page;
    });
}

// The complex plane with equal units.
auto framed(plot::ShapeLayer layer, const Frame& f, const Options& options) -> Result<Scene> {
    Options o = options;
    o.true_shape = true;
    o.x_label = o.x_label.empty() ? "Re" : o.x_label;
    o.y_label = o.y_label.empty() ? "Im" : o.y_label;
    o.x_min = o.x_min.value_or(f.left);
    o.x_max = o.x_max.value_or(f.right);
    o.y_min = o.y_min.value_or(f.low);
    o.y_max = o.y_max.value_or(f.high);
    return plot::Plot(o).shapes(std::move(layer)).render();
}

// The magnitude with |s - r| replaced by the larger of the frequency and |r|.
auto straight_magnitude(const TransferFunction& g, const Roots& r, double omega) -> double {
    double db = 20.0 * std::log10(std::abs(g.num.back() / g.den.back()));
    for (const Complex z : r.zeros) {
        db += 20.0 * std::log10(std::max(omega, std::abs(z)));
    }
    for (const Complex p : r.poles) {
        db -= 20.0 * std::log10(std::max(omega, std::abs(p)));
    }
    return db;
}

}  // namespace

auto bode_plot(const TransferFunction& g, const FrequencyOptions& how, const Options& options) -> Result<Scene> {
    return demand(!how.asymptotes || g.dt == 0.0, MathError::not_implemented)
        .and_then([&] { return zip_results(roots_of(g), frequencies_of(g, how)); })
        .and_then(unpacked([&](const Roots& roots, const std::vector<double>& omegas) {
            return with_a_size(g, omegas).and_then([&](const auto& seen) { return lti::bode(g, seen); }).and_then([&](const std::vector<lti::BodePoint>& points) {
                plot::ShapeLayer size;
                plot::ShapeLayer turn;
                plot::Points magnitudes;
                plot::Points phases;
                double low = std::numeric_limits<double>::infinity();
                double high = -low;
                for (const lti::BodePoint& p : points) {
                    if (std::isfinite(p.magnitude_db)) {
                        magnitudes.push_back({p.omega, p.magnitude_db});
                    }
                    phases.push_back({p.omega, p.phase_deg});
                    low = std::min(low, p.phase_deg);
                    high = std::max(high, p.phase_deg);
                }
                if (how.asymptotes) {
                    plot::Points straight;
                    std::ranges::transform(omegas, std::back_inserter(straight), [&](double w) { return Point{w, straight_magnitude(g, roots, w)}; });
                    size.shapes.emplace_back(line_of(std::move(straight), dashed(series_color(1), 1.4)));
                }
                const auto inside = [&](double w) { return w >= omegas.front() && w <= omegas.back(); };
                const double middle = std::sqrt(omegas.front()) * std::sqrt(omegas.back());
                if (how.margins && !magnitudes.empty()) {
                    const lti::Margins margins = lti::margins(g).value_or(lti::Margins{});
                    const auto mark = [&](plot::ShapeLayer& layer, double w, double from, double to, const std::string& text) {
                        layer.shapes.emplace_back(line_of({{w, from}, {w, to}}, Style::stroked(series_color(3), 1.6)));
                        layer.shapes.emplace_back(plot::DataDisc{{w, from}, 2.5, Style::filled(series_color(3))});
                        const bool left = w > middle;
                        layer.shapes.emplace_back(plot::DataText{.at = {w, from}, .text = text, .size = 9.0, .anchor = left ? Anchor::end : Anchor::start,
                                                                 .color = series_color(3), .shift = {left ? -6.0 : 6.0, -5.0}});
                    };
                    // The least of each, as the margins have it.
                    for (const auto& c : margins.phase_crossovers) {
                        if (inside(c.omega) && c.gain_factor > 0.0 && margins.gain_margin == c.gain_factor) {
                            const double db = 20.0 * std::log10(c.gain_factor);
                            mark(size, c.omega, -db, 0.0, std::format("gain margin {} dB", plot::short_number(db, 3)));
                        }
                    }
                    for (const auto& c : margins.gain_crossovers) {
                        if (inside(c.omega) && margins.phase_margin_deg == c.phase_margin_deg) {
                            const double at = lti::bode(g, std::array{omegas.front(), c.omega})
                                                  .transform([](const auto& two) { return two.back().phase_deg; })
                                                  .value_or(c.phase_margin_deg - 180.0);
                            mark(turn, c.omega, at, at - c.phase_margin_deg, std::format("phase margin {}°", plot::short_number(c.phase_margin_deg, 3)));
                            low = std::min(low, at - c.phase_margin_deg);
                            high = std::max(high, at - c.phase_margin_deg);
                        }
                    }
                }
                size.shapes.emplace_back(line_of({{omegas.front(), 0.0}, {omegas.back(), 0.0}}, Style::stroked(faint(options), 0.8)));
                size.shapes.emplace_back(line_of(std::move(magnitudes), Style::stroked(series_color(0), 1.8)));
                turn.shapes.emplace_back(line_of(std::move(phases), Style::stroked(series_color(0), 1.8)));
                Options upper = options;
                upper.title.clear();
                upper.x_label.clear();
                upper.x_scale = plot::ScaleKind::logarithmic;
                upper.x_min = omegas.front();
                upper.x_max = omegas.back();
                upper.left_margin = std::max(options.left_margin, 58.0);
                upper.y_label = "dB";
                const double height = options.height - (options.title.empty() ? 0.0 : 22.0);
                Options lower = upper;
                upper.height = std::floor(0.52 * height);
                lower.height = height - upper.height;
                lower.y_label = "degrees";
                lower.y_min.reset();
                lower.y_max.reset();
                lower.y_ticks.clear();
                lower.x_label = options.x_label.empty() ? "frequency" : options.x_label;
                settle(lower, low, high);
                return zip_results(plot::Plot(upper).shapes(std::move(size)).render(), plot::Plot(lower).shapes(std::move(turn)).render())
                    .and_then(unpacked([&](const Scene& a, const Scene& b) { return stacked(a, b, options); }));
            });
        }));
}

auto nichols_plot(const TransferFunction& g, const FrequencyOptions& how, const Options& options) -> Result<Scene> {
    return frequencies_of(g, how)
        .and_then([&](const std::vector<double>& omegas) { return with_a_size(g, omegas); })
        .and_then([&](const std::vector<double>& omegas) { return lti::nichols(g, omegas); })
        .and_then([&](const std::vector<lti::NicholsPoint>& points) {
            plot::Points curve;
            double left = -180.0;
            double right = -180.0;
            double low = -20.0;
            double high = 20.0;
            for (const lti::NicholsPoint& p : points) {
                if (std::isfinite(p.magnitude_db)) {
                    curve.push_back({p.phase_deg, p.magnitude_db});
                    left = std::min(left, p.phase_deg);
                    right = std::max(right, p.phase_deg);
                    low = std::max(std::min(low, p.magnitude_db), -60.0);
                    high = std::min(std::max(high, p.magnitude_db), 60.0);
                }
            }
            // A dead time turns the phase without end: at most ten turns are shown on each side.
            left = 90.0 * std::floor(std::max(left, -3600.0) / 90.0 - 0.1);
            right = 90.0 * std::ceil(std::min(right, 3600.0) / 90.0 + 0.1);
            plot::ShapeLayer layer;
            // The open loop t / (1 - t) for t = m e^(i a) on a circle of the closed loop.
            for (const double db : {-20.0, -12.0, -6.0, -3.0, -1.0, 0.5, 1.0, 3.0, 6.0, 12.0}) {
                const double m = std::pow(10.0, db / 20.0);
                plot::Points line;
                double before = 0.0;
                for (int k = 1; k < 360; ++k) {
                    const Complex t = std::polar(m, -kPi * k / 180.0);
                    const Complex open = t / (1.0 - t);
                    double phase = std::arg(open) * 180.0 / kPi;
                    phase = phase > 0.0 ? phase - 360.0 : phase;
                    phase += 360.0 * std::round((before - phase) / 360.0) * (k > 1 ? 1.0 : 0.0);
                    before = phase;
                    line.push_back({phase, 20.0 * std::log10(std::abs(open))});
                }
                // The picture repeats after a turn.
                for (double shift = 360.0 * std::floor(left / 360.0); shift <= right + 360.0; shift += 360.0) {
                    plot::Points moved;
                    std::ranges::transform(line, std::back_inserter(moved), [shift](Point p) { return Point{p.x + shift, p.y}; });
                    layer.shapes.emplace_back(line_of(std::move(moved), Style::stroked(faint(options), 0.7)));
                }
                const auto top = std::ranges::max_element(line, {}, &Point::y);
                // Those of the small magnitudes are apart near a phase of 0, the closed ones at their tops.
                const Point at = db < 0.0 ? line.at(9) : *top;
                for (double shift = -720.0; shift <= 720.0; shift += 360.0) {
                    if (at.x + shift > left && at.x + shift < right && at.y > low && at.y < high) {
                        layer.shapes.emplace_back(plot::DataText{.at = {at.x + shift, at.y}, .text = plot::short_number(db) + " dB", .size = 8.0, .color = faint(options), .shift = {0.0, -2.0}});
                    }
                }
            }
            for (double x = -180.0 + 360.0 * std::ceil((left + 180.0) / 360.0); x <= right; x += 360.0) {
                layer.shapes.emplace_back(plot::DataCross{{x, 0.0}, 4.0, Style::stroked(series_color(3), 2.0)});
            }
            layer.shapes.emplace_back(line_of(std::move(curve), Style::stroked(series_color(0), 1.8)));
            Options o = options;
            o.x_label = o.x_label.empty() ? "phase in degrees" : o.x_label;
            o.y_label = o.y_label.empty() ? "dB" : o.y_label;
            o.x_min = o.x_min.value_or(left);
            o.x_max = o.x_max.value_or(right);
            o.y_min = o.y_min.value_or(10.0 * std::floor(low / 10.0));
            o.y_max = o.y_max.value_or(10.0 * std::ceil(high / 10.0));
            o.x_ticks = o.x_ticks.empty() ? degree_ticks(left, right) : o.x_ticks;
            return plot::Plot(o).shapes(std::move(layer)).render();
        });
}

auto nyquist_plot(const TransferFunction& g, const Options& options) -> Result<Scene> {
    return zip_results(lti::nyquist(g), roots_of(g)).and_then(unpacked([&](const lti::NyquistData& data, const Roots& roots) {
        const bool discrete = g.dt > 0.0;
        double most = 0.0;
        for (const Complex v : data.values) {
            most = std::isfinite(std::abs(v)) ? std::max(most, std::abs(v)) : most;
        }
        // With a pole on the boundary the curve runs far out; then the part that shows how it passes -1 counts.
        const bool endless = std::ranges::any_of(roots.poles, [&](Complex p) {
            return discrete ? std::abs(std::abs(p) - 1.0) < 1e-6 : std::abs(p.real()) < 1e-6 * std::max(1.0, std::abs(p));
        });
        return demand(!data.values.empty()).and_then([&] {
            const double reach = std::max(1.6, endless ? std::min(most, 4.0) : most);
            double left = -1.2;
            double right = 0.3;
            double low = -0.6;
            double high = 0.6;
            plot::Points curve;
            for (const Complex v : data.values) {
                if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) {
                    continue;
                }
                curve.push_back({v.real(), v.imag()});
                if (std::abs(v) <= reach) {
                    left = std::min(left, v.real());
                    right = std::max(right, v.real());
                    low = std::min(low, v.imag());
                    high = std::max(high, v.imag());
                }
            }
            plot::ShapeLayer layer;
            plot::Points circle;
            for (int k = 0; k <= 180; ++k) {
                circle.push_back({std::cos(kPi * k / 90.0), std::sin(kPi * k / 90.0)});
            }
            layer.shapes.emplace_back(line_of(std::move(circle), dashed(faint(options), 0.8)));
            layer.legend = {{std::format("around -1: {}", data.encirclements), series_color(3)},
                            {std::format("unstable: {}, closed {}", data.open_loop_unstable, data.closed_loop_unstable), series_color(0)}};
            const double pad = 0.05 * std::max(right - left, high - low);
            const Frame f = filling({left - pad, right + pad, low - pad, high + pad}, options, plot::legend_width(layer.legend, options.width));
            layer.shapes.emplace_back(line_of({{f.left, 0.0}, {f.right, 0.0}}, Style::stroked(faint(options), 0.8)));
            layer.shapes.emplace_back(line_of({{0.0, f.low}, {0.0, f.high}}, Style::stroked(faint(options), 0.8)));
            // Arrows at equal parts of the length that is seen.
            const double size = 0.03 * std::max(right - left, high - low);
            const auto seen = [&](Point p) { return p.x >= left && p.x <= right && p.y >= low && p.y <= high; };
            double length = 0.0;
            for (const auto& [a, b] : curve | std::views::adjacent<2>) {
                length += seen(a) && seen(b) ? std::hypot(b.x - a.x, b.y - a.y) : 0.0;
            }
            double walked = 0.0;
            double next = length / 12.0;
            for (const auto& [a, b] : curve | std::views::adjacent<2>) {
                const double step = std::hypot(b.x - a.x, b.y - a.y);
                if (!seen(a) || !seen(b) || !(step > 0.0)) {
                    continue;
                }
                walked += step;
                if (walked >= next) {
                    next += length / 6.0;
                    const Point d{(b.x - a.x) / step, (b.y - a.y) / step};
                    layer.shapes.emplace_back(plot::DataPolygon{{b,
                                                                 {b.x - size * d.x - 0.5 * size * d.y, b.y - size * d.y + 0.5 * size * d.x},
                                                                 {b.x - size * d.x + 0.5 * size * d.y, b.y - size * d.y - 0.5 * size * d.x}},
                                                                Style::filled(series_color(0))});
                }
            }
            layer.shapes.emplace_back(line_of(std::move(curve), Style::stroked(series_color(0), 1.6)));
            layer.shapes.emplace_back(plot::DataCross{{-1.0, 0.0}, 4.5, Style::stroked(series_color(3), 2.2)});
            return framed(std::move(layer), f, options);
        });
    }));
}

auto singular_value_plot(const StateSpace& system, const FrequencyOptions& how, const Options& options) -> Result<Scene> {
    const std::size_t rows = system.c.rows;
    const std::size_t columns = system.b.cols;
    return demand(!how.asymptotes, MathError::not_implemented)
        .and_then([&] { return lti::validate(system); })
        .and_then([&] { return demand(rows > 0 && columns > 0); })
        .and_then([&] { return demand(rows <= 12 && columns <= 12, MathError::not_implemented); })
        .and_then([&] { return lti::poles(system); })
        .and_then([&](const std::vector<Complex>& poles) { return frequencies(poles, system.dt, how); })
        .and_then([&](const std::vector<double>& omegas) {
            const std::size_t count = std::min(rows, columns);
            std::vector<plot::Points> lines(count);
            const auto at = [&](double omega) {
                return lti::frequency_response(system, omega)
                    .and_then([&](const std::vector<Complex>& h) {
                        // The singular values of [Re -Im; Im Re] are those of the complex matrix, each twice.
                        lti::RealMatrix both = lti::zeros(2 * rows, 2 * columns);
                        for (std::size_t i = 0; i < rows; ++i) {
                            for (std::size_t j = 0; j < columns; ++j) {
                                const Complex v = h.at(i * columns + j);
                                both.ref(i, j) = v.real();
                                both.ref(i + rows, j + columns) = v.real();
                                both.ref(i, j + columns) = -v.imag();
                                both.ref(i + rows, j) = v.imag();
                            }
                        }
                        return lti::thin_svd(both);
                    })
                    .transform([&](const lti::SingularValues& s) {
                        for (std::size_t k = 0; k < count; ++k) {
                            if (s.s.at(2 * k) > 0.0) {
                                lines.at(k).push_back({omega, 20.0 * std::log10(s.s.at(2 * k))});
                            }
                        }
                    })
                    // A pole at this frequency: the line goes on at the next one.
                    .or_else([](MathError why) { return demand(why == MathError::undefined_value, why); });
            };
            return try_for_each(omegas, at).and_then([&] {
                plot::ShapeLayer layer;
                std::size_t k = 0;
                for (plot::Points& line : lines) {
                    if (line.size() >= 2) {
                        layer.shapes.emplace_back(line_of(std::move(line), Style::stroked(series_color(k), 1.8)));
                    }
                    ++k;
                }
                Options o = options;
                o.x_scale = plot::ScaleKind::logarithmic;
                o.x_min = omegas.front();
                o.x_max = omegas.back();
                o.x_label = o.x_label.empty() ? "frequency" : o.x_label;
                o.y_label = o.y_label.empty() ? "dB" : o.y_label;
                return plot::Plot(o).shapes(std::move(layer)).render();
            });
        });
}

// --- Roots -----------------------------------------------------------------------------------------------------

namespace {

// Room for all roots, and for 0, or the unit circle in discrete time.
auto frame_of(const Roots& roots, double dt, const Options& options, double beside) -> Frame {
    Frame f = dt > 0.0 ? Frame{-1.0, 1.0, -1.0, 1.0} : Frame{0.0, 0.0, 0.0, 0.0};
    for (const auto& list : {roots.poles, roots.zeros}) {
        for (const Complex r : list) {
            f = {std::min(f.left, r.real()), std::max(f.right, r.real()), std::min(f.low, r.imag()), std::max(f.high, r.imag())};
        }
    }
    const double size = std::max({f.right - f.left, f.high - f.low, 1e-6});
    const double pad = (dt > 0.0 ? 0.12 : 0.35) * (size > 1e-6 ? size : 1.0);
    return filling({f.left - pad, f.right + pad, f.low - pad, f.high + pad}, options, beside);
}

auto draw_plane(plot::ShapeLayer& layer, const Frame& f, double dt, bool damping, const Options& options) -> void {
    const Style axis = Style::stroked(faint(options), 0.9);
    layer.shapes.emplace_back(line_of({{f.left, 0.0}, {f.right, 0.0}}, axis));
    layer.shapes.emplace_back(line_of({{0.0, f.low}, {0.0, f.high}}, axis));
    if (dt > 0.0) {
        plot::Points circle;
        for (int k = 0; k <= 180; ++k) {
            circle.push_back({std::cos(kPi * k / 90.0), std::sin(kPi * k / 90.0)});
        }
        layer.shapes.emplace_back(line_of(std::move(circle), axis));
        return;
    }
    if (!damping || f.left >= 0.0) {
        return;
    }
    for (const double ratio : {0.2, 0.4, 0.6, 0.8}) {
        // The roots of damping d lie where -Re / |r| = d.
        const Point way{-ratio, std::sqrt(1.0 - ratio * ratio)};
        const double length = std::min(f.left / way.x, f.high / way.y);
        for (const double side : {1.0, -1.0}) {
            layer.shapes.emplace_back(line_of({{0.0, 0.0}, {length * way.x, side * length * way.y}}, dashed(faint(options), 0.7)));
        }
        layer.shapes.emplace_back(plot::DataText{.at = {0.93 * length * way.x, 0.93 * length * way.y}, .text = plot::short_number(ratio), .size = 8.0, .color = faint(options), .shift = {4.0, 9.0}});
    }
}

auto draw_roots(plot::ShapeLayer& layer, const Roots& roots) -> void {
    for (const Complex p : roots.poles) {
        layer.shapes.emplace_back(plot::DataCross{{p.real(), p.imag()}, 4.5, Style::stroked(series_color(3), 2.0)});
    }
    for (const Complex z : roots.zeros) {
        layer.shapes.emplace_back(plot::DataDisc{{z.real(), z.imag()}, 4.5, Style::stroked(series_color(0), 2.0)});
    }
}

}  // namespace

auto pole_zero_plot(const TransferFunction& g, const LocusOptions& how, const Options& options) -> Result<Scene> {
    return roots_of(g).and_then([&](const Roots& roots) {
        plot::ShapeLayer layer;
        layer.legend = {{"poles", series_color(3)}, {"zeros", series_color(0)}};
        const Frame f = frame_of(roots, g.dt, options, plot::legend_width(layer.legend, options.width));
        draw_plane(layer, f, g.dt, how.damping, options);
        draw_roots(layer, roots);
        return framed(std::move(layer), f, options);
    });
}

auto root_locus_plot(const TransferFunction& g, const LocusOptions& how, const Options& options) -> Result<Scene> {
    return demand(!how.gain_max || (*how.gain_max > 0.0 && *how.gain_max <= 1e100))
        .and_then([&] { return roots_of(g); })
        .and_then([&](const Roots& roots) {
            const Frame f = frame_of(roots, g.dt, options, 0.0);
            // A gain at which roots have moved by about the size of the picture: |den| / |num| at a point that far out.
            const double far = std::max({std::abs(f.left), std::abs(f.right), std::abs(f.low), std::abs(f.high)});
            const double typical = lti::evaluate(g, Complex{0.3 * far, far}).transform([](Complex v) { return 1.0 / std::max(std::abs(v), 1e-100); }).value_or(1.0);
            const double most = how.gain_max.value_or(30.0 * std::min(typical, 1e90));
            std::vector<double> gains{0.0};
            for (int k = 0; k <= 160; ++k) {
                gains.push_back(k == 160 ? most : most * std::pow(10.0, -7.0 * (1.0 - k / 160.0)));
            }
            return lti::root_locus(g, gains).and_then([&](const lti::RootLocus& locus) {
                plot::ShapeLayer layer;
                draw_plane(layer, f, g.dt, how.damping, options);
                if (locus.asymptote_centroid) {
                    for (const double angle : locus.asymptote_angles_deg) {
                        const double a = angle * kPi / 180.0;
                        const double x = *locus.asymptote_centroid;
                        layer.shapes.emplace_back(line_of({{x, 0.0}, {x + 4.0 * far * std::cos(a), 4.0 * far * std::sin(a)}}, dashed(series_color(1), 1.0)));
                    }
                }
                std::size_t k = 0;
                for (const auto& branch : locus.branches) {
                    plot::Points line;
                    for (const Complex r : branch) {
                        // Far beyond the frame only the direction matters.
                        const double size = std::abs(r);
                        const Complex p = size > 100.0 * far ? r * (100.0 * far / size) : r;
                        line.push_back({p.real(), p.imag()});
                    }
                    const Color color = std::array{series_color(0), series_color(2), series_color(4), series_color(5)}.at(k++ % 4);
                    if (line.size() >= 2) {
                        layer.shapes.emplace_back(line_of(std::move(line), Style::stroked(color, 1.8)));
                    }
                }
                draw_roots(layer, roots);
                return framed(std::move(layer), f, options);
            });
        });
}

}  // namespace nimblecas::control_plots
