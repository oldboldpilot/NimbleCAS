// Fuzz tests for nimblecas.control_plots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Plots of arbitrary systems are refused or sound, and the curves of a Bode plot are read back from the scene and compared
// with the transfer function.

import std;
import nimblecas.control_plots;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.linear_systems;
import nimblecas.plot;
import nimblecas.scene_fuzz;

using namespace nimblecas;
using namespace nimblecas::control_plots;
using namespace nimblecas::scene_fuzz;
using nimblecas::graphics::Point;
using Complex = std::complex<double>;

namespace {

auto coefficients(fuzz::Source& s, std::size_t most) -> std::vector<double> {
    std::vector<double> out(1 + s.below(most));
    std::ranges::generate(out, [&] { return s.chance(0.02) ? any_number(s, 1e6) : std::round((s.unit() - 0.3) * 20.0) / 4.0; });
    return out;
}
auto any_system(fuzz::Source& s) -> TransferFunction {
    auto num = coefficients(s, 4);
    auto den = coefficients(s, 5);
    const double dt = s.chance(0.7) ? 0.0 : 0.1;
    // Now and then one that no check has seen.
    return s.chance(0.05) ? TransferFunction{num, den, dt} : lti::make_transfer(num, den, dt, s.chance(0.9) ? 0.0 : 0.3).value_or(TransferFunction{{1.0}, {1.0, 1.0}});
}

auto draw(fuzz::Source& s, std::uint64_t kind) -> Result<Scene> {
    Options o = any_options(s);
    const TransferFunction g = any_system(s);
    const auto bound = [&] { return s.chance(0.1) ? std::optional{any_number(s, 30.0)} : std::nullopt; };
    FrequencyOptions how;
    how.omega_min = bound();
    how.omega_max = bound();
    how.margins = s.chance(0.5);
    how.asymptotes = s.chance(0.3);
    LocusOptions locus;
    locus.gain_max = bound();
    locus.damping = s.chance(0.5);
    switch (kind) {
        case 0: return bode_plot(g, how, o);
        case 1: return nichols_plot(g, how, o);
        case 2: return nyquist_plot(g, o);
        case 3: return root_locus_plot(g, locus, o);
        case 4: return pole_zero_plot(g, locus, o);
        default: {
            const std::size_t states = 1 + s.below(3);
            const std::size_t inputs = 1 + s.below(2);
            const auto matrix = [&](std::size_t rows, std::size_t columns) {
                std::vector<std::vector<double>> out(rows, std::vector<double>(columns));
                for (double& v : out | std::views::join) {
                    v = std::round((s.unit() - 0.6) * 16.0) / 4.0;
                }
                return lti::from_rows(out).value_or(lti::RealMatrix{});
            };
            const auto a = matrix(states, states);
            const auto b = matrix(states, inputs);
            const auto c = matrix(2, states);
            how.asymptotes = false;
            return singular_value_plot({a, b, c, matrix(2, inputs)}, how, o);
        }
    }
}

auto any_plot(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source first(static_cast<std::uint64_t>(seed));
    fuzz::Source second(static_cast<std::uint64_t>(seed));
    const std::uint64_t kind = first.below(6);
    std::ignore = second.below(6);
    const auto made = draw(first, kind);
    if (made != draw(second, kind)) {
        return "the same input gave two scenes";
    }
    // What the page allows for coefficients near the ends of a double.
    if (made == std::unexpected(MathError::overflow) || made == std::unexpected(MathError::undefined_value)) {
        return fuzz::skip();
    }
    return sound_scene(made);
}

// The curve of the magnitude, read back from the page, is |g(i w)|.
auto bode_shows_the_system(double gain, double p, double q) -> fuzz::Verdict {
    const TransferFunction g{{gain}, {p * q, p + q, 1.0}};
    Options o;
    o.width = 600;
    o.height = 500;
    o.y_min = -300;
    o.y_max = 100;
    const auto scene = bode_plot(g, {.omega_min = 0.01, .omega_max = 100, .margins = false}, o);
    if (!scene) {
        return "refused";
    }
    // The upper plot is the first group, with its data in a group of its own.
    const auto upper = scene->elements.empty() ? std::nullopt : get_ref<graphics::Group>(scene->elements.at(scene->elements.size() - 2).shape);
    if (!upper) {
        return "no plot";
    }
    Scene inner;
    inner.elements = upper->get().elements;
    const auto data = data_of(inner);
    if (!data) {
        return "no curve";
    }
    const Reader read{data->area, -2, 2, -300, 100};
    const auto lines = polygons_of(data->elements);
    const auto curve = std::ranges::find_if(lines, [](const graphics::Polygon& l) { return l.points.size() > 100; });
    if (curve == lines.end()) {
        return "no curve";
    }
    for (const Point& corner : curve->points) {
        const Point at = read(corner);
        const Complex s{0.0, std::pow(10.0, at.x)};
        const double db = 20.0 * std::log10(std::abs(gain / ((s + p) * (s + q))));
        if (std::abs(db - at.y) > 1e-6) {
            return std::format("{} dB at {}, not {}", at.y, s.imag(), db);
        }
    }
    return fuzz::pass();
}

auto of_kind(std::uint64_t kind) -> std::function<Result<std::size_t>(std::int64_t)> {
    return [kind](std::int64_t seed) {
        fuzz::Source s(static_cast<std::uint64_t>(seed));
        return draw(s, kind).transform([](const Scene& scene) { return scene.elements.size(); });
    };
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto rate = fuzz::reals(0.05, 20.0);
    return fuzz::Suite("nimblecas.control_plots")
        .law("plots_are_sound", any_plot, seeds)
        .law("bode_shows_the_system", bode_shows_the_system, rate, rate, rate)
        .function("bode_plot", of_kind(0), seeds)
        .function("nichols_plot", of_kind(1), seeds)
        .function("nyquist_plot", of_kind(2), seeds)
        .function("root_locus_plot", of_kind(3), seeds)
        .function("pole_zero_plot", of_kind(4), seeds)
        .function("singular_value_plot", of_kind(5), seeds)
        .run();
}
