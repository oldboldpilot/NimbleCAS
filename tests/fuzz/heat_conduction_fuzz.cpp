// Fuzz tests for nimblecas.heat_conduction (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.heat_conduction;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(const Result<double>& a, const Result<double>& b, double relative) -> bool { return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= relative * std::max(std::abs(x), std::abs(y)); })).value_or(false); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }

auto layers(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto shape = static_cast<BodyShape>(s.below(3));
    const double a = real(s, 0.1, 1);
    const double b = a + real(s, 0.01, 1);
    const double c = b + real(s, 0.01, 1);
    const double k = std::pow(10, real(s, -2, 3));
    const double size = real(s, 0.1, 10);
    const auto r = [&](double x, double y) { return layer_resistance(shape, x, y, k, size).value_or(std::nan("")); };
    // Two layers of one material are one. A thin layer is flat: dr / (k A).
    const std::array both{r(a, b), r(b, c)};
    const double area = shape == BodyShape::plate ? size : shape == BodyShape::cylinder ? 2 * std::numbers::pi * a * size : 4 * std::numbers::pi * a * a;
    if (!near(series_resistance(both), r(a, c), 1e-12) || !near(r(a, a * (1 + 1e-6)), a * 1e-6 / (k * area), 1e-5)) {
        return "layers";
    }
    const double h = real(s, 1, 100);
    const auto film = film_resistance(h, area);
    if (!film) { return "film_resistance gives an error"; }
    const std::array three{r(a, b), *film, *film};
    const auto p = parallel_resistance(three);
    if (!p) { return "parallel_resistance gives an error"; }
    if (!near(1 / *p, 1 / r(a, b) + 2 * h * area, 1e-12) || *p > *film) {
        return "parallel";
    }
    // Around the critical radius the resistance of insulation and film is least.
    if (shape == BodyShape::plate) {
        return holds(!critical_insulation_radius(shape, k, h), "a plate");
    }
    const auto rc = critical_insulation_radius(shape, k, h);
    if (!rc) { return "critical_insulation_radius gives an error"; }
    const auto whole = [&](double x) {
        const double outside = shape == BodyShape::cylinder ? 2 * std::numbers::pi * x * size : 4 * std::numbers::pi * x * x;
        return r(*rc / 2, x) + film_resistance(h, outside).value_or(std::nan(""));
    };
    return holds(whole(*rc) <= whole(*rc * 1.1) && whole(*rc) <= whole(*rc * 0.9), "the critical radius");
}
auto sources(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto shape = static_cast<BodyShape>(s.below(3));
    const double size = real(s, 0.1, 2);
    const double q = real(s, -1e4, 1e4);
    const double k = real(s, 0.1, 100);
    const double x = size * real(s, 0.1, 0.9);
    const auto at = [&](double r) { return source_temperature(shape, size, q, k, 20, r).value_or(std::nan("")); };
    // T'' + n T' / x = -q / k
    const double h = size * 1e-3;
    const double n = static_cast<double>(shape);
    const double left = (at(x + h) - 2 * at(x) + at(x - h)) / (h * h) + n / x * (at(x + h) - at(x - h)) / (2 * h);
    return holds(std::abs(left + q / k) < 1e-5 * (std::abs(q / k) + 20 / size / size) && at(size) == 20 && !source_temperature(shape, size, q, k, 20, size * 1.1), "the equation");
}
auto shapes(double a, double b, double c) -> fuzz::Verdict {
    using enum ShapeFactor;
    // Symmetric in the two cylinders; a longer distance gives less heat between them, an eccentric place more.
    const auto pair = shape_factor(two_cylinders, a, b, (a + b) / 2 + c);
    if (!pair) { return "shape_factor gives an error"; }
    const bool two = near(*pair, shape_factor(two_cylinders, b, a, (a + b) / 2 + c), 1e-12) && *pair > shape_factor(two_cylinders, a, b, (a + b) / 2 + 2 * c).value_or(std::nan(""));
    const double outer = a + b;
    const auto shape_factor_result = shape_factor(eccentric, a, outer, 0.4 * b);
    const auto shape_factor_result_2 = shape_factor(eccentric, a, outer, 0);
    if (!shape_factor_result || !shape_factor_result_2) { return "shape_factor gives an error"; }
    const bool inside = *shape_factor_result > *shape_factor_result_2 && !shape_factor(eccentric, a, outer, 0.5 * b + 1e-9);
    // Deep bodies: a sphere alone has 2 pi a.
    const bool deep = near(shape_factor(buried_sphere, a, 1e6 * a), 2 * std::numbers::pi * a, 1e-6) && !shape_factor(buried_sphere, a, a / 2);
    const auto shape_factor_result_3 = shape_factor(disk_on_medium, a);
    if (!shape_factor_result_3) { return "shape_factor gives an error"; }
    const bool scale = near(shape_factor(disk_on_medium, 2 * a), 2 * *shape_factor_result_3, 1e-15) && shape_factor(cube_edge, a).has_value() && shape_factor(cube_corner, a).has_value();
    return holds(two && inside && deep && scale && shape_factor(buried_cylinder, a, a + b, 10 * a + c).has_value(), "a shape");
}
auto fins(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    Fin fin{.shape = static_cast<FinShape>(s.below(4)), .length = real(s, 0.005, 0.2), .thickness = real(s, 0.0005, 0.005), .base_radius = real(s, 0.005, 0.1), .conductivity = real(s, 20, 400), .coefficient = real(s, 5, 500)};
    const auto p = fin_performance(fin);
    if (!p) {
        return "no fin";
    }
    if (!(p->efficiency > 0) || p->efficiency > 1 + 1e-12 || !near(p->heat, p->efficiency * fin.coefficient * p->area, 1e-12)) {
        return "the efficiency";
    }
    // The heat grows with length and conductivity. A ring on a large tube is a straight fin.
    Fin longer = fin;
    longer.length *= 1.2;
    Fin better = fin;
    better.conductivity *= 1.5;
    const auto fin_performance_result = fin_performance(longer);
    if (!fin_performance_result) { return "fin_performance gives an error"; }
    if (fin_performance_result->heat < p->heat * (1 - 1e-10)) {
        return "longer or better";
    }
    const auto fin_performance_result_2 = fin_performance(better);
    if (!fin_performance_result_2) { return "fin_performance gives an error"; }
    if (fin_performance_result_2->heat < p->heat * (1 - 1e-10)) {
        return "longer or better";
    }
    fin.shape = FinShape::annular;
    fin.base_radius = 1e5;
    const auto fin_performance_result_3 = fin_performance(fin);
    if (!fin_performance_result_3) { return "fin_performance gives an error"; }
    const double ring = fin_performance_result_3->efficiency;
    fin.shape = FinShape::straight;
    const auto fin_performance_result_4 = fin_performance(fin);
    if (!fin_performance_result_4) { return "fin_performance gives an error"; }
    const double flat = fin_performance_result_4->efficiency;
    const auto all = finned_surface_efficiency(p->area, p->area * 1.5, std::min(1.0, p->efficiency));
    if (!all) { return "finned_surface_efficiency gives an error"; }
    return holds(near(ring, flat, 1e-5) && near(*all, (p->efficiency + 0.5) / 1.5, 1e-10), "the limit");
}
auto profiles(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto tip = static_cast<FinTip>(s.below(4));
    const double m = real(s, 0.1, 30);
    const double length = real(s, 0.1, 3);
    const double value = real(s, 0, 2);
    const double x = length * real(s, 0.1, 0.9);
    const auto at = [&](double y) { return fin_temperature(tip, m, length, y, value).value_or(std::nan("")); };
    // u'' = m^2 u, u(0) = 1, and the heat is -u'(0) / m.
    const double h = 1e-3 / m;
    const double size = std::abs(at(x)) + 1e-9;
    const double slope = (-3 * at(0) + 4 * at(h) - at(2 * h)) / (2 * h);
    const double back = (3 * at(length) - 4 * at(length - h) + at(length - 2 * h)) / (2 * h * m);
    const double wanted = tip == FinTip::infinite ? -at(length) : tip == FinTip::insulated ? 0 : tip == FinTip::convective ? -value * at(length) : back;
    return fin_heat(tip, m, length, value).transform([&](const auto& got) -> fuzz::Verdict { return holds(std::abs((at(x + h) - 2 * at(x) + at(x - h)) / (h * h * m * m) - at(x)) < 1e-5 * size && near(at(0), 1, 1e-14) && std::abs(-slope / m - got) < 1e-4 * (1 + got) &&
                     std::abs(back - wanted) < 1e-5 * (1 + std::abs(at(length)) + std::abs(at(length - h))) && (tip != FinTip::fixed || near(at(length), value, 1e-12)),
                 "the fin equation"); }).value_or(fuzz::Verdict{"fin_heat gives an error"});
}

auto bodies(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto shape = static_cast<BodyShape>(s.below(3));
    const double biot = s.chance(0.1) ? std::numeric_limits<double>::infinity() : std::pow(10, real(s, -4, 6));
    const auto roots = transient_roots(shape, biot, 6);
    if (!roots || roots->size() != 6 || !std::ranges::is_sorted(*roots, std::ranges::less_equal{}) || !(roots->front() > 0) || std::abs(roots->back() - roots->at(4) - std::numbers::pi) > 0.7) {
        return "the roots";
    }
    const double fo = std::pow(10, real(s, -3, 0.5));
    const double x = real(s, 0.05, 0.95);
    const auto at = [&](double f, double y) { return transient_response(shape, biot, f, y); };
    const auto here = at(fo, x);
    if (!here) { return "at gives an error"; }
    if (here->temperature < -1e-9 || here->temperature > 1 + 1e-9 || here->heat < -1e-9 || here->heat > 1 + 1e-9) {
        return "the maximum principle";
    }
    // u_t = u_xx + n u_x / x, and the heat rate is n + 1 times the slope at the surface, Bi u.
    const double h = 0.02 * std::min(std::sqrt(fo), 1.0) * std::min(x, 1 - x);
    const double k = 0.01 * fo;
    const double n = static_cast<double>(shape);
    const auto at_result = at(fo + k, x);
    const auto at_result_2 = at(fo - k, x);
    if (!at_result || !at_result_2) { return "at gives an error"; }
    const double rate = (at_result->temperature - at_result_2->temperature) / (2 * k);
    const auto at_result_3 = at(fo, x + h);
    const auto at_result_4 = at(fo, x - h);
    if (!at_result_3 || !at_result_4) { return "at gives an error"; }
    const double curve = (at_result_3->temperature - 2 * here->temperature + at_result_4->temperature) / (h * h) + n / x * (at_result_3->temperature - at_result_4->temperature) / (2 * h);
    if (std::abs(rate - curve) > 0.02 * (std::abs(rate) + 1 / std::sqrt(fo)) + 1e-9 / (h * h)) {
        return std::format("the heat equation: {} and {}", rate, curve);
    }
    if (!std::isinf(biot) && biot < 1e3) {
        const auto at_result_5 = at(fo + k, 0);
        const auto at_result_6 = at(fo - k, 0);
        if (!at_result_5 || !at_result_6) { return "at gives an error"; }
        const double flow = (at_result_5->heat - at_result_6->heat) / (2 * k);
        const auto at_result_7 = at(fo, 1);
        if (!at_result_7) { return "at gives an error"; }
        if (!near(flow, (n + 1) * biot * at_result_7->temperature, 3e-3) && std::abs(flow) > 1e-6) {
            return "the balance of heat";
        }
    }
    if (biot < 0.05) {
        // With the length volume / surface = 1 / (n + 1).
        const auto lumped = lumped_response(biot / (n + 1), fo * (n + 1) * (n + 1));
        if (!lumped) { return "lumped_response gives an error"; }
        const auto at_result_8 = at(fo, 0.5);
        if (!at_result_8) { return "at gives an error"; }
        if (std::abs(*lumped - at_result_8->temperature) > 0.5 * biot) {
            return "a lumped body";
        }
    }
    if (fo < 0.2) { return fuzz::pass(); }
    return heisler_response(shape, biot, fo, x).transform([&](const auto& value) -> fuzz::Verdict { return holds(std::abs(value.temperature - here->temperature) < 0.03, "the first term"); }).value_or(fuzz::Verdict{"heisler_response gives an error"});
}
auto half_spaces(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const HalfSpace body{.conductivity = std::pow(10, real(s, -1, 2)), .diffusivity = std::pow(10, real(s, -7, -4))};
    const double time = std::pow(10, real(s, 0, 5));
    const double depth = std::sqrt(body.diffusivity * time);
    const double x = depth * real(s, 0, 4);
    const double h = body.conductivity / depth * std::pow(10, real(s, -3, 3));
    const auto film = half_space_film(body, h, x, time);
    const auto jump = half_space_jump(body, x, time);
    const auto flux = half_space_flux(body, 1000, x, time);
    if (!film || !jump || !flux) { return "half_space_film, half_space_jump or half_space_flux gives an error"; }
    if (*film < 0 || *film > *jump + 1e-15 || *flux < 0) {
        return "the bounds";
    }
    // A strong film is a jump. At the surface -k T' = h (1 - T) and -k T' = flux.
    const double e = 1e-4 * std::min(depth, body.conductivity / h);
    const auto slope = [&](auto f) { return (-3 * f(0.0) + 4 * f(e) - f(2 * e)) / (2 * e) * body.conductivity; };
    const auto by_film = [&](double y) { return half_space_film(body, h, y, time).value_or(std::nan("")); };
    const auto by_flux = [&](double y) { return half_space_flux(body, 1000, y, time).value_or(std::nan("")); };
    const auto contact = contact_temperature(body, 10, body, 30);
    if (!contact) { return "contact_temperature gives an error"; }
    return half_space_film(body, 1e12 * body.conductivity / depth, x, time).transform([&](const auto& value) -> fuzz::Verdict { return holds(near(value + 1, *jump + 1, 1e-11) && std::abs(-slope(by_film) - h * (1 - by_film(0))) < 1e-4 * h && near(-slope(by_flux), 1000, 1e-4) &&
                     near(*contact, 20, 1e-14),
                 "the boundary"); }).value_or(fuzz::Verdict{"half_space_film gives an error"});
}
auto numbers(double h, double l, double k) -> fuzz::Verdict {
    return zip_results(biot_number(h, l, k), fourier_number(h, k, l)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(near(first * k, h * l, 1e-14) && near(second * l * l, h * k, 1e-14) && !biot_number(-h, l, k) && !fourier_number(h, -k, l), "a number"); })).value_or(fuzz::Verdict{"biot_number or fourier_number gives an error"});
}
auto hostile(double a, double b, double c, std::int64_t i) -> fuzz::Verdict {
    const auto fine = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const auto kind = static_cast<std::uint8_t>(i);
    const auto shape = static_cast<BodyShape>(kind % 4);
    const auto fin = fin_performance({static_cast<FinShape>(kind % 5), a, b, c, a, b});
    const auto r = transient_response(shape, a, b, 0.5);
    const auto f = heisler_response(shape, a, b, c);
    const auto tip = static_cast<FinTip>(kind % 5);
    return holds(fine(layer_resistance(shape, a, b, c)) && fine(film_resistance(a, b)) && fine(series_resistance(std::array{a, b})) && fine(parallel_resistance(std::array{a, b, c})) && fine(critical_insulation_radius(shape, a, b)) &&
                     fine(source_temperature(shape, a, b, c, a, b)) && fine(shape_factor(static_cast<ShapeFactor>(kind), a, b, c)) && (!fin || std::isfinite(fin->heat)) && fine(finned_surface_efficiency(a, b, c)) &&
                     fine(fin_temperature(tip, a, b, c, a)) && fine(fin_heat(tip, a, b, c)) && fine(biot_number(a, b, c)) && fine(fourier_number(a, b, c)) && fine(lumped_response(a, b)) && fine(half_space_jump({a, b}, c, a)) &&
                     fine(half_space_flux({a, b}, c, a, b)) && fine(half_space_film({a, b}, c, a, b)) && fine(contact_temperature({a, b}, c, {b, c}, a)) && (!r || std::isfinite(r->temperature)) && (!f || std::isfinite(f->heat)) &&
                     !transient_roots(shape, 1, 0) && !transient_roots(shape, 1, 1001) && !series_resistance({}) && !parallel_resistance({}),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    const auto size = fuzz::reals(0.01, 10);
    return fuzz::Suite("fuzz: nimblecas.heat_conduction")
        .function("layer_resistance", layers, seeds)
        .function("film_resistance", layers, seeds)
        .function("series_resistance", layers, seeds)
        .function("parallel_resistance", layers, seeds)
        .function("critical_insulation_radius", layers, seeds)
        .function("source_temperature", sources, seeds)
        .function("shape_factor", shapes, size, size, size)
        .function("fin_performance", fins, seeds)
        .function("finned_surface_efficiency", fins, seeds)
        .function("fin_temperature", profiles, seeds)
        .function("fin_heat", profiles, seeds)
        .function("biot_number", numbers, size, size, size)
        .function("fourier_number", numbers, size, size, size)
        .function("lumped_response", bodies, seeds)
        .function("transient_roots", bodies, seeds)
        .function("transient_response", bodies, seeds)
        .function("heisler_response", bodies, seeds)
        .function("half_space_jump", half_spaces, seeds)
        .function("half_space_flux", half_spaces, seeds)
        .function("half_space_film", half_spaces, seeds)
        .function("contact_temperature", half_spaces, seeds)
        .law("any argument", hostile, any, any, any, fuzz::integers(0, 9))
        .run();
}
