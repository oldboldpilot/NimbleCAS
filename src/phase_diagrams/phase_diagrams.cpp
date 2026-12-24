// Implementation of nimblecas.phase_diagrams.
// @author Olumuyiwa Oluwasanmi

module nimblecas.phase_diagrams;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.plot;

namespace nimblecas::phase_diagrams {

namespace {

using graphics::Point;
using graphics::Style;
using plot::series_color;

auto demand(bool right, MathError error = MathError::domain_error) -> Result<void> { return right ? Result<void>{} : make_error<void>(error); }
auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }

// --- One substance ------------------------------------------------------------------------------------------------------------

constexpr double kAtmosphere = 101325.0;

// ln p = a + b / T + c ln T.
struct BoilingCurve {
    double a{0.0};
    double b{0.0};
    double c{0.0};
    [[nodiscard]] auto log_pressure(double t) const -> double { return a + b / t + c * std::log(t); }
};
auto boiling_curve(const Substance& s) -> BoilingCurve {
    const double t3 = s.triple_temperature;
    const double tc = s.critical_temperature;
    const double rise = std::log(s.critical_pressure / s.triple_pressure);
    BoilingCurve out;
    if (s.boiling_temperature > 0.0) {
        // Two equations for b and c, from the differences to the triple point.
        const double tb = s.boiling_temperature;
        const double p = 1.0 / tc - 1.0 / t3;
        const double q = std::log(tc / t3);
        const double u = 1.0 / tb - 1.0 / t3;
        const double v = std::log(tb / t3);
        const double w = std::log(kAtmosphere / s.triple_pressure);
        const double left = p * v;
        const double right = q * u;
        const double determinant = left - right;
        out.b = (rise * v - q * w) / determinant;
        out.c = (p * w - u * rise) / determinant;
    } else {
        out.b = rise / (1.0 / tc - 1.0 / t3);
    }
    out.a = std::log(s.triple_pressure) - out.b / t3 - out.c * std::log(t3);
    return out;
}

auto checked(const Substance& s) -> Result<void> {
    const bool ordered = positive(s.triple_temperature) && positive(s.triple_pressure) && std::isfinite(s.critical_temperature) && std::isfinite(s.critical_pressure) &&
                         s.critical_temperature > s.triple_temperature * 1.001 && s.critical_pressure > s.triple_pressure * 1.001 && positive(s.sublimation_heat) &&
                         std::isfinite(s.melting_slope) && s.melting_slope != 0.0;
    const bool boils = s.boiling_temperature == 0.0 ||
                       (s.boiling_temperature > s.triple_temperature * 1.001 && s.boiling_temperature < s.critical_temperature * 0.999 && s.triple_pressure < kAtmosphere && s.critical_pressure > kAtmosphere);
    return demand(ordered && boils).and_then([&] {
        // The three points must lie on a curve that rises all the way.
        const BoilingCurve c = boiling_curve(s);
        const auto slope = [&](double t) { return c.c - c.b / t; };
        return demand(slope(s.triple_temperature) > 0.0 && slope(s.critical_temperature) > 0.0);
    });
}

auto sublimation_pressure(const Substance& s, double t) -> double {
    return s.triple_pressure * std::exp(-s.sublimation_heat / kGasConstant * (1.0 / t - 1.0 / s.triple_temperature));
}
// The temperature of the melting curve at a pressure above the triple point.
auto melting_temperature(const Substance& s, double p) -> double { return s.triple_temperature + (p - s.triple_pressure) / s.melting_slope; }

// --- Two components -------------------------------------------------------------------------------------------------------------

auto checked(std::span<const SolutionPhase> phases) -> Result<void> {
    return demand(phases.size() <= kMaxPhases, MathError::not_implemented).and_then([&] {
        return demand(!phases.empty() && std::ranges::all_of(phases, [](const SolutionPhase& p) {
            const auto good = [&](std::size_t i) { return std::isfinite(p.heat.at(i)) && std::abs(p.heat.at(i)) < 1e9 && (p.heat.at(i) == 0.0 || (positive(p.temperature.at(i)) && p.temperature.at(i) < 1e6)); };
            return good(0) && good(1) && std::isfinite(p.interaction) && std::abs(p.interaction) < 1e9;
        }));
    });
}

// Everything divided by R T, in the variable u = ln(x / (1 - x)), in which both ends are far away.
struct Curve {
    double first{0.0};   // h_A (1 - T / T_A) / R T
    double second{0.0};
    double mix{0.0};     // w / R T
    [[nodiscard]] auto energy(double u) const -> double {
        const double x = 1.0 / (1.0 + std::exp(-u));
        const double y = 1.0 / (1.0 + std::exp(u));
        return y * first + x * second + x * std::log(x) + y * std::log(y) + mix * x * y;
    }
    // The chemical potentials, and their derivatives with respect to u.
    struct Potentials {
        double first, second, first_slope, second_slope;
    };
    [[nodiscard]] auto potentials(double u) const -> Potentials {
        const double x = 1.0 / (1.0 + std::exp(-u));
        const double y = 1.0 / (1.0 + std::exp(u));
        return {first + std::log(y) + mix * x * x, second + std::log(x) + mix * y * y, -x + 2.0 * mix * x * x * y, y - 2.0 * mix * y * y * x};
    }
};
auto curves_at(std::span<const SolutionPhase> phases, double t) -> std::vector<Curve> {
    const double unit = kGasConstant * t;
    return phases | std::views::transform([&](const SolutionPhase& p) {
               const auto part = [&](std::size_t i) { return p.heat.at(i) == 0.0 ? 0.0 : p.heat.at(i) * (1.0 - t / p.temperature.at(i)) / unit; };
               return Curve{part(0), part(1), p.interaction / unit};
           }) |
           std::ranges::to<std::vector>();
}

constexpr double kEnd = 24.0;   // of u: a mole fraction of 4e-11
constexpr double kStep = 0.02;
constexpr int kCount = 2401;

struct Corner {
    double x;
    double g;
    double u;
    std::size_t phase;
};

// The lower convex hull of the samples of all curves, by rising x.
auto hull_of(std::span<const Curve> curves) -> std::vector<Corner> {
    std::vector<Corner> all;
    for (int i = 0; i < kCount; ++i) {
        const double u = -kEnd + kStep * i;
        const double x = 1.0 / (1.0 + std::exp(-u));
        // Only the lowest curve can be on the hull; of equal ones the first.
        Corner best{x, std::numeric_limits<double>::infinity(), u, 0};
        for (std::size_t k = 0; k < curves.size(); ++k) {
            const double g = curves[k].energy(u);
            if (g < best.g - 1e-13) {
                best = {x, g, u, k};
            }
        }
        all.push_back(best);
    }
    std::vector<Corner> hull;
    for (const Corner& c : all) {
        while (hull.size() >= 2) {
            const Corner& b = hull.back();
            const Corner& a = hull.at(hull.size() - 2);
            // b lies on or above the line from a to c.
            const double left = (b.g - a.g) * (c.x - a.x);
            const double right = (c.g - a.g) * (b.x - a.x);
            if (left < right) {
                break;
            }
            hull.pop_back();
        }
        hull.push_back(c);
    }
    return hull;
}

// Both chemical potentials equal, from a guess; nothing when Newton's method leaves the neighbourhood.
auto balanced(const Curve& one, const Curve& two, double u, double v) -> std::optional<std::pair<double, double>> {
    const double u0 = u;
    const double v0 = v;
    for (int round = 0; round < 40; ++round) {
        const auto a = one.potentials(u);
        const auto b = two.potentials(v);
        const double f = a.first - b.first;
        const double g = a.second - b.second;
        const double left = a.first_slope * b.second_slope;
        const double right = b.first_slope * a.second_slope;
        const double determinant = right - left;
        const double du = (-f * -b.second_slope - -b.first_slope * -g) / determinant;
        const double dv = (a.first_slope * -g - a.second_slope * -f) / determinant;
        if (!std::isfinite(du) || !std::isfinite(dv)) {
            return std::nullopt;
        }
        u += du;
        v += dv;
        if (std::abs(u - u0) > 0.5 || std::abs(v - v0) > 0.5) {
            return std::nullopt;
        }
        if (std::abs(du) < 1e-12 && std::abs(dv) < 1e-12) {
            return std::pair{u, v};
        }
    }
    return std::nullopt;
}

auto fields_of(std::span<const SolutionPhase> phases, double t) -> std::vector<TwoPhase> {
    const std::vector<Curve> curves = curves_at(phases, t);
    const std::vector<Corner> hull = hull_of(curves);
    std::vector<TwoPhase> out;
    for (std::size_t i = 0; i + 1 < hull.size(); ++i) {
        const Corner& a = hull[i];
        const Corner& b = hull.at(i + 1);
        // Neighbouring samples of one curve are one phase; anything else is a line that touches at two places.
        if (a.phase == b.phase && b.u - a.u < 1.5 * kStep) {
            continue;
        }
        const auto fine = balanced(curves[a.phase], curves[b.phase], a.u, b.u);
        const double u = fine ? fine->first : a.u;
        const double v = fine ? fine->second : b.u;
        TwoPhase field{1.0 / (1.0 + std::exp(-u)), 1.0 / (1.0 + std::exp(-v)), a.phase, b.phase};
        if (!(field.from < field.to)) {
            field.from = a.x;
            field.to = b.x;
        }
        // The far ends stand for the pure components.
        field.from = a.u <= -kEnd + kStep / 2.0 ? 0.0 : field.from;
        field.to = b.u >= kEnd - kStep / 2.0 ? 1.0 : field.to;
        out.push_back(field);
    }
    return out;
}

using Signature = std::vector<std::pair<std::size_t, std::size_t>>;
auto signature(const std::vector<TwoPhase>& fields) -> Signature {
    return fields | std::views::transform([](const TwoPhase& f) { return std::pair{f.first, f.second}; }) | std::ranges::to<std::vector>();
}

// The temperatures between which the same fields follow each other, falling: rows of a table, with the changes found by halving.
struct Row {
    double temperature;
    std::vector<TwoPhase> fields;
};
constexpr std::size_t kRows = 401;

auto rows_of(std::span<const SolutionPhase> phases, double low, double high) -> std::vector<Row> {
    std::vector<Row> out;
    for (std::size_t i = 0; i < kRows; ++i) {
        const double t = std::lerp(high, low, static_cast<double>(i) / static_cast<double>(kRows - 1));
        Row row{t, fields_of(phases, t)};
        if (!out.empty() && signature(out.back().fields) != signature(row.fields)) {
            Row above = out.back();
            Row below = row;
            for (int k = 0; k < 50 && above.temperature - below.temperature > 1e-12 * above.temperature; ++k) {
                const double middle = 0.5 * (above.temperature + below.temperature);
                Row between{middle, fields_of(phases, middle)};
                (signature(between.fields) == signature(above.fields) ? above : below) = std::move(between);
            }
            out.push_back(std::move(above));
            out.push_back(std::move(below));
        }
        out.push_back(std::move(row));
    }
    return out;
}

// Whether two rows are the two sides of one change.
auto is_change(const Row& above, const Row& below) -> bool { return signature(above.fields) != signature(below.fields); }

// Three phases at a change: one side has two fields that meet in a phase, the other the field between the outer ones.
auto three_phases(const Row& one, const Row& other) -> std::optional<Invariant> {
    for (std::size_t i = 0; i + 1 < one.fields.size(); ++i) {
        const TwoPhase& a = one.fields[i];
        const TwoPhase& b = one.fields.at(i + 1);
        const double gap = b.from - a.to;
        for (const TwoPhase& c : other.fields) {
            if (a.second == b.first && c.first == a.first && c.second == b.second && gap < 1e-3 && std::abs(c.from - a.from) < 1e-3 && std::abs(c.to - b.to) < 1e-3 && a.to - a.from > 1e-9 && b.to - b.from > 1e-9) {
                return Invariant{one.temperature, {a.first, a.second, b.second}, {a.from, 0.5 * (a.to + b.from), b.to}};
            }
        }
    }
    return std::nullopt;
}

auto invariants_of(const std::vector<Row>& rows) -> std::vector<Invariant> {
    std::vector<Invariant> out;
    for (std::size_t i = 0; i + 1 < rows.size(); ++i) {
        if (is_change(rows[i], rows.at(i + 1))) {
            const auto found = three_phases(rows[i], rows.at(i + 1));
            const auto turned = found ? found : three_phases(rows.at(i + 1), rows[i]);
            if (turned) {
                out.push_back(*turned);
            }
        }
    }
    return out;
}

auto open_line(plot::Points points, Style style) -> plot::DataPolygon { return {std::move(points), std::move(style), false}; }

// --- Names in fields -------------------------------------------------------------------------------------------------------------

// A place in each connected field of a table of numbers that is far from all others: (column, row) with the number of the field. Fields
// that are too small for a name are left out.
struct Place {
    std::size_t field;
    double column;
    double row;
    double room;
};
auto places_in(const std::vector<std::size_t>& table, std::size_t columns, std::size_t rows) -> std::vector<Place> {
    std::vector<std::size_t> part(table.size(), 0);
    std::vector<Place> out;
    std::size_t parts = 0;
    const auto index = [columns](std::size_t c, std::size_t r) { return r * columns + c; };
    for (std::size_t start = 0; start < table.size(); ++start) {
        if (part[start] != 0) {
            continue;
        }
        ++parts;
        std::vector<std::size_t> cells{start};
        part[start] = parts;
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const std::size_t c = cells[i] % columns;
            const std::size_t r = cells[i] / columns;
            const auto visit = [&](std::size_t next) {
                if (part[next] == 0 && table[next] == table[start]) {
                    part[next] = parts;
                    cells.push_back(next);
                }
            };
            if (c > 0) {
                visit(index(c - 1, r));
            }
            if (c + 1 < columns) {
                visit(index(c + 1, r));
            }
            if (r > 0) {
                visit(index(c, r - 1));
            }
            if (r + 1 < rows) {
                visit(index(c, r + 1));
            }
        }
        const auto ours = [&](std::size_t c, std::size_t r) { return part.at(index(c, r)) == parts; };
        // The widest run of cells in a row that has the field above and below it too; whole numbers, so ties are ties everywhere.
        std::size_t best = 0;
        Place place{table[start], 0.0, 0.0, 0.0};
        for (std::size_t r = 1; r + 1 < rows; ++r) {
            std::size_t run = 0;
            for (std::size_t c = 0; c <= columns; ++c) {
                const bool inside = c < columns && ours(c, r) && ours(c, r - 1) && ours(c, r + 1);
                if (inside) {
                    ++run;
                    continue;
                }
                // How far the field goes up and down in the middle of the run.
                if (run > 0) {
                    const std::size_t middle = c - 1 - (run - 1) / 2;
                    std::size_t tall = 0;
                    while (tall < r && r + tall + 1 < rows && ours(middle, r - tall - 1) && ours(middle, r + tall + 1)) {
                        ++tall;
                    }
                    const std::size_t score = std::min(run, std::size_t{30}) * std::min(tall + 1, std::size_t{8});
                    if (score > best) {
                        best = score;
                        place.column = static_cast<double>(c) - static_cast<double>(run) / 2.0;
                        place.row = static_cast<double>(r) + 0.5;
                        place.room = static_cast<double>(run);
                    }
                }
                run = 0;
            }
        }
        if (best > 0) {
            out.push_back(place);
        }
    }
    return out;
}

}  // namespace

auto boundary_pressure(const Substance& s, Boundary boundary, double t) -> Result<double> {
    return checked(s).and_then([&] { return demand(positive(t)); }).and_then([&]() -> Result<double> {
        const double t3 = s.triple_temperature;
        switch (boundary) {
            case Boundary::sublimation: return demand(t <= t3).transform([&] { return sublimation_pressure(s, t); });
            case Boundary::boiling: return demand(t >= t3 && t <= s.critical_temperature).transform([&] { return std::exp(boiling_curve(s).log_pressure(t)); });
            case Boundary::melting: return demand((t - t3) * s.melting_slope >= 0.0).transform([&] { return s.triple_pressure + s.melting_slope * (t - t3); });
        }
        return make_error<double>(MathError::domain_error);
    });
}

auto phase_at(const Substance& s, double t, double p) -> Result<Phase> {
    return checked(s).and_then([&] { return demand(positive(t) && positive(p)); }).transform([&] {
        const bool solid = p >= s.triple_pressure ? t < melting_temperature(s, p) : p > sublimation_pressure(s, t);
        if (solid) {
            return Phase::solid;
        }
        if (t >= s.critical_temperature) {
            return p >= s.critical_pressure ? Phase::supercritical : Phase::gas;
        }
        return t > s.triple_temperature || p >= s.triple_pressure
                   ? (p > std::exp(boiling_curve(s).log_pressure(std::max(t, s.triple_temperature))) ? Phase::liquid : Phase::gas)
                   : Phase::gas;
    });
}

auto substance_diagram(const Substance& s, const plot::Options& options) -> Result<graphics::Scene> {
    return checked(s).and_then([&] {
        plot::Options o = options;
        o.y_scale = plot::ScaleKind::logarithmic;
        o.title = o.title.empty() ? s.name : o.title;
        o.x_label = o.x_label.empty() ? "temperature in K" : o.x_label;
        o.y_label = o.y_label.empty() ? "pressure in Pa" : o.y_label;
        const double t3 = s.triple_temperature;
        const double tc = s.critical_temperature;
        const double left = o.x_min.value_or(std::max(t3 - 0.5 * (tc - t3), 0.6 * t3));
        const double right = o.x_max.value_or(tc + 0.35 * (tc - left));
        const double bottom = o.y_min.value_or(std::max(sublimation_pressure(s, std::clamp(left, 1e-3 * t3, t3)), 1e-6 * s.triple_pressure));
        const double top = o.y_max.value_or(100.0 * s.critical_pressure);
        return demand(positive(left) && left < right && positive(bottom) && bottom < top && std::isfinite(right) && std::isfinite(top)).and_then([&] {
            o.x_min = left;
            o.x_max = right;
            o.y_min = bottom;
            o.y_max = top;
            const graphics::Color ink = plot::theme(o.dark).ink;
            plot::ShapeLayer layer;
            constexpr int count = 200;
            const auto curve = [&](double from, double to, const auto& pressure, std::size_t color) {
                plot::Points points;
                for (int i = 0; i <= count; ++i) {
                    const double t = std::lerp(from, to, static_cast<double>(i) / count);
                    points.push_back({t, pressure(t)});
                }
                layer.shapes.emplace_back(open_line(std::move(points), Style::stroked(series_color(color), 2.0)));
            };
            const BoilingCurve boiling = boiling_curve(s);
            curve(std::min(left, t3), t3, [&](double t) { return std::max(sublimation_pressure(s, t), bottom * 1e-3); }, 0);
            curve(t3, tc, [&](double t) { return std::exp(boiling.log_pressure(t)); }, 1);
            // The melting curve by pressure, because it is steep.
            plot::Points melting;
            for (int i = 0; i <= count; ++i) {
                const double p = s.triple_pressure * std::pow(std::max(top / s.triple_pressure, 1.0), static_cast<double>(i) / count);
                melting.push_back({melting_temperature(s, p), p});
            }
            layer.shapes.emplace_back(open_line(std::move(melting), Style::stroked(series_color(2), 2.0)));
            const graphics::Color faint{ink.r, ink.g, ink.b, 110};
            const Style dashed{.fill = {}, .stroke = faint, .width = 1.0, .dash = {4.0, 3.0}};
            layer.shapes.emplace_back(open_line({{tc, s.critical_pressure}, {tc, top}}, dashed));
            layer.shapes.emplace_back(open_line({{tc, s.critical_pressure}, {right, s.critical_pressure}}, dashed));
            for (const auto& [t, p, name] : {std::tuple{t3, s.triple_pressure, std::string_view{"triple point"}}, std::tuple{tc, s.critical_pressure, std::string_view{"critical point"}}}) {
                layer.shapes.emplace_back(plot::DataDisc{.at = {t, p}, .radius = 3.5, .style = Style::filled(ink)});
                layer.shapes.emplace_back(plot::DataText{.at = {t, p}, .text = std::string{name}, .size = 10.0, .anchor = graphics::Anchor::start, .color = ink, .shift = {7.0, 12.0}});
            }
            // The names of the phases, where a table of the phases has the most room.
            constexpr std::size_t columns = 80;
            constexpr std::size_t rows = 60;
            std::vector<std::size_t> table;
            const double decades = std::log(top / bottom);
            for (std::size_t r = 0; r < rows; ++r) {
                for (std::size_t c = 0; c < columns; ++c) {
                    const double t = left + (static_cast<double>(c) + 0.5) / static_cast<double>(columns) * (right - left);
                    const double p = bottom * std::exp((static_cast<double>(r) + 0.5) / static_cast<double>(rows) * decades);
                    table.push_back(static_cast<std::size_t>(phase_at(s, t, p).value_or(Phase::gas)));
                }
            }
            constexpr std::array<std::string_view, 4> names{"solid", "liquid", "gas", "supercritical"};
            for (const Place& place : places_in(table, columns, rows)) {
                const std::string_view name = names.at(place.field);
                if (place.room * (o.width - 80.0) / static_cast<double>(columns) > graphics::text_width(name, 13.0) + 4.0) {
                    layer.shapes.emplace_back(plot::DataText{.at = {left + place.column / static_cast<double>(columns) * (right - left), bottom * std::exp(place.row / static_cast<double>(rows) * decades)},
                                                             .text = std::string{name}, .size = 13.0, .color = ink});
                }
            }
            return plot::Plot(o).shapes(std::move(layer)).render();
        });
    });
}

auto equilibria(std::span<const SolutionPhase> phases, double t) -> Result<std::vector<TwoPhase>> {
    return checked(phases).and_then([&] { return demand(positive(t) && t < 1e6); }).transform([&] { return fields_of(phases, t); });
}

auto stable_phase(std::span<const SolutionPhase> phases, double x, double t) -> Result<std::optional<std::size_t>> {
    return demand(x >= 0.0 && x <= 1.0).and_then([&] { return equilibria(phases, t); }).transform([&](const std::vector<TwoPhase>& fields) -> std::optional<std::size_t> {
        for (const TwoPhase& f : fields) {
            if (x < f.from) {
                return f.first;
            }
            if (x <= f.to) {
                return std::nullopt;
            }
        }
        if (!fields.empty()) {
            return fields.back().second;
        }
        // One phase from end to end: the lowest anywhere.
        const std::vector<Curve> curves = curves_at(phases, t);
        const auto lowest = std::ranges::min_element(curves, {}, [](const Curve& c) { return c.energy(0.0); });
        return static_cast<std::size_t>(lowest - curves.begin());
    });
}

auto invariants(std::span<const SolutionPhase> phases, double low, double high) -> Result<std::vector<Invariant>> {
    return checked(phases).and_then([&] { return demand(positive(low) && low < high && high < 1e6); }).transform([&] { return invariants_of(rows_of(phases, low, high)); });
}

auto mixture_diagram(std::span<const SolutionPhase> phases, const std::array<std::string, 2>& components, const plot::Options& options) -> Result<graphics::Scene> {
    return checked(phases).and_then([&] {
        plot::Options o = options;
        double least = std::numeric_limits<double>::infinity();
        double most = 0.0;
        for (const SolutionPhase& p : phases) {
            for (const std::size_t i : {std::size_t{0}, std::size_t{1}}) {
                if (p.heat.at(i) != 0.0) {
                    least = std::min(least, p.temperature.at(i));
                    most = std::max(most, p.temperature.at(i));
                }
            }
        }
        for (const SolutionPhase& p : phases) {
            // Without any heat there is only the top of a gap of miscibility.
            if (!std::isfinite(least) && p.interaction > 0.0) {
                most = p.interaction / (2.0 * kGasConstant);
                least = most;
            }
        }
        const double low = o.y_min.value_or(0.6 * least);
        const double high = o.y_max.value_or(1.08 * most);
        return demand(positive(low) && low < high && high < 1e6).and_then([&] {
            o.x_min = o.x_min.value_or(0.0);
            o.x_max = o.x_max.value_or(1.0);
            o.y_min = low;
            o.y_max = high;
            o.x_label = o.x_label.empty() ? "mole fraction of " + components.at(1) : o.x_label;
            o.y_label = o.y_label.empty() ? "temperature in K" : o.y_label;
            const graphics::Color ink = plot::theme(o.dark).ink;
            const std::vector<Row> rows = rows_of(phases, low, high);
            plot::ShapeLayer layer;
            // The ends of each field, as long as the same fields follow each other.
            for (std::size_t begin = 0; begin < rows.size();) {
                std::size_t end = begin + 1;
                while (end < rows.size() && !is_change(rows.at(end - 1), rows[end])) {
                    ++end;
                }
                for (std::size_t f = 0; f < rows[begin].fields.size(); ++f) {
                    plot::Points from;
                    plot::Points to;
                    for (std::size_t i = begin; i < end; ++i) {
                        from.push_back({rows[i].fields[f].from, rows[i].temperature});
                        to.push_back({rows[i].fields[f].to, rows[i].temperature});
                    }
                    layer.shapes.emplace_back(open_line(std::move(from), Style::stroked(series_color(rows[begin].fields[f].first), 1.8)));
                    layer.shapes.emplace_back(open_line(std::move(to), Style::stroked(series_color(rows[begin].fields[f].second), 1.8)));
                }
                begin = end;
            }
            for (const Invariant& three : invariants_of(rows)) {
                layer.shapes.emplace_back(open_line({{three.composition.front(), three.temperature}, {three.composition.back(), three.temperature}}, Style::stroked(ink, 1.4)));
                layer.shapes.emplace_back(plot::DataDisc{.at = {three.composition.at(1), three.temperature}, .radius = 3.0, .style = Style::filled(ink)});
                layer.shapes.emplace_back(plot::DataText{.at = {0.5 * (three.composition.at(1) + three.composition.at(2)), three.temperature}, .text = plot::short_number(three.temperature) + " K", .size = 10.0, .color = ink, .shift = {0.0, -5.0}});
            }
            // The names of the fields: one phase, or two.
            constexpr std::size_t columns = 100;
            constexpr std::size_t lines = 60;
            const std::size_t kinds = phases.size() + 1;
            std::vector<std::size_t> table;
            for (std::size_t r = 0; r < lines; ++r) {
                const double t = std::lerp(low, high, (static_cast<double>(r) + 0.5) / static_cast<double>(lines));
                const std::vector<TwoPhase> fields = fields_of(phases, t);
                const std::size_t only = stable_phase(phases, 0.5, t).value_or(std::nullopt).value_or(0);
                for (std::size_t c = 0; c < columns; ++c) {
                    const double x = (static_cast<double>(c) + 0.5) / static_cast<double>(columns);
                    std::size_t what = kinds * (fields.empty() ? only : fields.back().second) + phases.size();
                    for (const TwoPhase& f : fields) {
                        if (x < f.from) {
                            what = kinds * f.first + phases.size();
                            break;
                        }
                        if (x <= f.to) {
                            what = kinds * std::min(f.first, f.second) + std::max(f.first, f.second);
                            break;
                        }
                    }
                    table.push_back(what);
                }
            }
            for (const Place& place : places_in(table, columns, lines)) {
                const std::size_t one = place.field / kinds;
                const std::size_t two = place.field % kinds;
                const std::string& first = phases[one].name;
                const std::string name = two == phases.size() ? first : one == two ? first + " + " + first : first + " + " + phases[two].name;
                if (!first.empty() && place.room * (o.width - 80.0) / static_cast<double>(columns) > graphics::text_width(name, 12.0) + 4.0) {
                    layer.shapes.emplace_back(plot::DataText{.at = {place.column / static_cast<double>(columns), std::lerp(low, high, place.row / static_cast<double>(lines))}, .text = name, .size = 12.0, .color = ink});
                }
            }
            return plot::Plot(o).shapes(std::move(layer)).render();
        });
    });
}

}  // namespace nimblecas::phase_diagrams
