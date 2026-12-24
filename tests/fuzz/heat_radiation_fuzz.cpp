// Fuzz tests for nimblecas.heat_radiation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.heat_radiation;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(const Result<double>& a, const Result<double>& b, double relative) -> bool { return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= relative * std::max(std::abs(x), std::abs(y)); })).value_or(false); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }

// The integral of the spectral power over a band, by Gauss's rule with 3 points on 200 parts in the logarithm of the wavelength.
auto spectrum(double lo, double width, double temperature) -> fuzz::Verdict {
    const double hi = lo * width;
    const double step = std::log(width) / 200;
    double sum = 0;
    for (int i = 0; i < 200; ++i) {
        for (const auto& [node, weight] : std::array<std::pair<double, double>, 3>{{{-std::sqrt(0.6), 5.0 / 18}, {0, 8.0 / 18}, {std::sqrt(0.6), 5.0 / 18}}}) {
            const double at = lo * std::exp((i + 0.5 + node / 2) * step);
            const auto spectral_power_result = spectral_power(at, temperature);
            if (!spectral_power_result) { return "spectral_power gives an error"; }
            sum += weight * step * at * *spectral_power_result;
        }
    }
    const auto part = band_fraction(lo, hi, temperature);
    const auto all = blackbody_power(temperature);
    if (!part || !all) { return "band_fraction or blackbody_power gives an error"; }
    const auto band_fraction_result = band_fraction(0, lo, temperature);
    const auto band_fraction_result_2 = band_fraction(hi, std::numeric_limits<double>::infinity(), temperature);
    if (!band_fraction_result || !band_fraction_result_2) { return "band_fraction gives an error"; }
    const double rest = *band_fraction_result + *part + *band_fraction_result_2;
    return holds(std::abs(sum - *part * *all) <= 1e-9 * *all && std::abs(rest - 1) < 1e-14, "the integral of the spectrum");
}
auto peak(double temperature, double factor) -> fuzz::Verdict {
    const auto at = peak_wavelength(temperature);
    if (!at) { return "peak_wavelength gives an error"; }
    return zip_results(spectral_power(*at, temperature), spectral_power(*at * factor, temperature)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(first * (1 + 1e-12) >= second && !peak_wavelength(-temperature), "the greatest power"); })).value_or(fuzz::Verdict{"spectral_power gives an error"});
}
auto power(double t, double u) -> fuzz::Verdict {
    return blackbody_power(t).transform([&](const auto& value) -> fuzz::Verdict { return holds(near(blackbody_power(t * u), value * u * u * u * u, 1e-13) && !blackbody_power(-t), "the fourth power"); }).value_or(fuzz::Verdict{"blackbody_power gives an error"});
}

// A box: each face sees the five others.
auto box(double a, double b, double c) -> fuzz::Verdict {
    const auto perpendicular = [](double edge, double one, double two) { return perpendicular_rectangles_view(edge, one, two).value_or(std::nan("")); };
    const auto parallel_rectangles_view_result = parallel_rectangles_view(a, b, c);
    if (!parallel_rectangles_view_result) { return "parallel_rectangles_view gives an error"; }
    const double sum = *parallel_rectangles_view_result + 2 * perpendicular(a, b, c) + 2 * perpendicular(b, a, c);
    return holds(std::abs(sum - 1) < 1e-9 && near(perpendicular(a, b, c) * b, perpendicular(a, c, b) * c, 1e-8) && near(parallel_rectangles_view(a, b, c), parallel_rectangles_view(b, a, c), 1e-9), "a closed box");
}
auto disks(double a, double b, double c) -> fuzz::Verdict {
    const auto f = coaxial_disks_view(a, b, c);
    if (!f) { return "coaxial_disks_view gives an error"; }
    // A small disk sees a large one by the sine of the half angle, squared.
    const auto small = coaxial_disks_view(1e-6 * b, b, c);
    if (!small) { return "coaxial_disks_view gives an error"; }
    // Two disks inside of a common sphere: the view factor is the part of its area that the other cap has.
    const double x = (b * b - a * a + c * c) / (2 * c);  // the distance of the first disk from the center
    const double radius = std::hypot(a, x);
    const double cap = 2 * std::numbers::pi * radius * (radius - (c - x));
    // F from disk to disk is that from cap to cap: cap2 / sphere, over the part of the first disk's radiation.
    const double cap1 = 2 * std::numbers::pi * radius * (radius - x);
    const double exact = cap1 * cap / (4 * std::numbers::pi * radius * radius) / (std::numbers::pi * a * a);
    return coaxial_disks_view(b, a, c).transform([&](const auto& value) -> fuzz::Verdict { return holds(*f > 0 && *f <= 1 && near(*f * a * a, value * b * b, 1e-12) && near(*small, b * b / (b * b + c * c), 1e-9) && (radius > 1e3 * std::min(a, b) || near(*f, exact, 1e-6)), "disks"); }).value_or(fuzz::Verdict{"coaxial_disks_view gives an error"});
}
// The sides of a convex polygon with corners on an ellipse: every side sees the others only.
auto polygon(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<double> angles;
    for (std::uint64_t i = 0, n = 3 + s.below(5); i < n; ++i) {
        angles.push_back(2 * std::numbers::pi * (static_cast<double>(i) + real(s, 0.1, 0.9)) / static_cast<double>(n));
    }
    const double flat = real(s, 0.2, 2);
    std::vector<std::pair<PlanePoint, PlanePoint>> sides;
    for (std::size_t i = 0; const double angle : angles) {
        const double next = angles.at(++i % angles.size());
        sides.push_back({PlanePoint{std::cos(angle), flat * std::sin(angle)}, PlanePoint{std::cos(next), flat * std::sin(next)}});
    }
    std::vector<std::vector<double>> view;
    std::vector<RadiatingSurface> surfaces;
    for (const auto& [i, one] : std::views::enumerate(sides)) {
        view.emplace_back();
        surfaces.push_back({.area = std::hypot(one.first.front() - one.second.front(), one.first.back() - one.second.back()), .emissivity = real(s, 0.05, 1), .temperature = real(s, 0, 2000)});
        for (const auto& [j, two] : std::views::enumerate(sides)) {
            view.back().push_back(i == j ? 0 : segment_view(one.first, one.second, two.first, two.second).value_or(-1));
        }
        if (std::abs(std::ranges::fold_left(view.back(), 0.0, std::plus<>{}) - 1) > 1e-12) {
            return "a closed polygon";
        }
    }
    const auto first = solve_enclosure(surfaces, view);
    if (!first) {
        return "no solution";
    }
    const auto blackbody_power_result = blackbody_power(2000);
    if (!blackbody_power_result) { return "blackbody_power gives an error"; }
    const double scale = 1e-11 * *blackbody_power_result;
    double total = 0;
    for (const auto& [surface, got] : std::views::zip(surfaces, *first)) {
        total += got.heat;
        // The heat through the resistance of the surface.
        const auto blackbody_power_result_2 = blackbody_power(*surface.temperature);
        if (!blackbody_power_result_2) { return "blackbody_power gives an error"; }
        if (std::abs(got.heat * (1 - surface.emissivity) - surface.emissivity * surface.area * (*blackbody_power_result_2 - got.radiosity)) > scale) {
            return "the heat of a surface";
        }
    }
    // The heats of some surfaces in place of their temperatures: the same state.
    auto mixed = surfaces;
    for (const auto& [surface, got] : std::views::zip(mixed, *first) | std::views::drop(1)) {
        if (s.below(2) == 0) {
            surface.temperature.reset();
            surface.heat = got.heat;
        }
    }
    // Where a temperature is near 0 K, rounding can lead below it.
    const auto second = solve_enclosure(mixed, view);
    const bool warm = std::ranges::all_of(surfaces, [](const RadiatingSurface& r) { return *r.temperature > 100; });
    const bool same = second ? std::ranges::equal(*first, *second, [&](const auto& a, const auto& b) { return std::abs(a.radiosity - b.radiosity) <= 1e2 * scale && (a.temperature < 100 || near(a.temperature, b.temperature, 1e-6)); }) : !warm;
    return holds(std::abs(total) <= scale && same, "the enclosure");
}
auto pairs(double e1, double e2, double t1, double t2, double size) -> fuzz::Verdict {
    // A convex surface of area 1 inside of another one.
    const RadiatingSurface inner{.area = 1, .emissivity = e1, .temperature = t1};
    const RadiatingSurface outer{.area = size, .emissivity = e2, .temperature = t2};
    const auto q = two_surface_exchange(inner, outer, 1);
    if (!q) { return "two_surface_exchange gives an error"; }
    const std::array surfaces{inner, outer};
    const auto r = solve_enclosure(surfaces, {{0, 1}, {1 / size, 1 - 1 / size}});
    if (!r) { return "solve_enclosure gives an error"; }
    const auto blackbody_power_result = blackbody_power(2000);
    if (!blackbody_power_result) { return "blackbody_power gives an error"; }
    const double scale = 1e-11 * *blackbody_power_result;
    // A shield as black as the plates halves the flow; the coefficient gives the heat of a small surface.
    const RadiatingSurface second{.area = 1, .emissivity = e1, .temperature = t2};
    const auto bare = shielded_plates(inner, second, {});
    const auto h = radiation_coefficient(e1, t1, t2);
    if (!bare || !h) { return "shielded_plates or radiation_coefficient gives an error"; }
    return zip_results(blackbody_power(t1), blackbody_power(t2)).transform(unpacked([&](const auto& first, const auto& second_value) -> fuzz::Verdict { return holds(std::abs(*q - r->front().heat) <= scale && std::abs(*q + r->back().heat) <= scale * size && near(shielded_plates(inner, second, std::array{e1}), *bare / 2, 1e-12) &&
                     std::abs(*h * (t1 - t2) - e1 * (first - second_value)) <= scale && near(*bare, two_surface_exchange(inner, second, 1), 1e-10) && !two_surface_exchange(outer, inner, 1 / size * 1.01 + 0.01),
                 "two surfaces"); })).value_or(fuzz::Verdict{"blackbody_power gives an error"});
}
auto hostile(double a, double b, double c, double d, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto fine = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const auto share = [&](const Result<double>& r) { return !r || (*r >= 0 && *r <= 1 + 1e-9); };
    const RadiatingSurface one{.area = a, .emissivity = std::abs(b), .temperature = c};
    const RadiatingSurface two{.area = b, .emissivity = 0.5, .heat = d};
    const std::array surfaces{one, two};
    const auto r = solve_enclosure(surfaces, s.below(2) == 0 ? std::vector<std::vector<double>>{{0, 1}, {1, 0}} : std::vector<std::vector<double>>{{a}, {b, c}});
    const bool solved = !r || std::ranges::all_of(*r, [](const SurfaceRadiation& x) { return std::isfinite(x.temperature) && std::isfinite(x.heat) && std::isfinite(x.radiosity); });
    return holds(solved && fine(blackbody_power(a)) && fine(spectral_power(a, b)) && fine(peak_wavelength(a)) && share(band_fraction(a, b, c)) && share(parallel_rectangles_view(a, b, c)) && share(perpendicular_rectangles_view(a, b, c)) &&
                     share(coaxial_disks_view(a, b, c)) && share(segment_view({a, b}, {c, d}, {b, c}, {d, a})) && fine(two_surface_exchange(one, two, d)) && fine(two_surface_exchange(one, one, d)) && fine(shielded_plates(one, one, std::array{a})) &&
                     fine(radiation_coefficient(a, b, c)) && !solve_enclosure({}, {}),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    using fuzz::reals;
    const auto size = reals(0.05, 20);
    const auto part = reals(0.02, 1);
    const auto warm = reals(0, 2000);
    return fuzz::Suite("fuzz: nimblecas.heat_radiation")
        .function("blackbody_power", power, reals(1, 5000), reals(0.1, 5))
        .function("spectral_power", spectrum, reals(1e-7, 1e-5), reals(1.1, 20), reals(200, 6000))
        .function("band_fraction", spectrum, reals(1e-7, 1e-5), reals(1.1, 20), reals(200, 6000))
        .function("peak_wavelength", peak, reals(1, 6000), reals(0.2, 5))
        .function("parallel_rectangles_view", box, size, size, size)
        .function("perpendicular_rectangles_view", box, size, size, size)
        .function("coaxial_disks_view", disks, size, size, size)
        .function("segment_view", polygon, seeds)
        .function("solve_enclosure", polygon, seeds)
        .function("two_surface_exchange", pairs, part, part, warm, warm, reals(1, 20))
        .function("shielded_plates", pairs, part, part, warm, warm, reals(1, 20))
        .function("radiation_coefficient", pairs, part, part, warm, warm, reals(1, 20))
        .law("any argument", hostile, any, any, any, any, seeds)
        .run();
}
