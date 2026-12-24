// Fuzz tests for nimblecas.wave_mechanics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.wave_mechanics;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

constexpr double pi = std::numbers::pi;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto close(double a, double b, double absolute, double relative = 0.0) -> bool {
    return std::abs(a - b) <= absolute + relative * std::max(std::abs(a), std::abs(b));
}
auto count(std::int64_t n) -> double { return static_cast<double>(n); }
auto show(double a, double b) -> std::string { return std::format("{} and {}", a, b); }

// x^2/2 + g x^4 + c x: moving, adding a constant and changing the units; order; the error estimate.
auto levels(double g, double c, double shift, double scale) -> fuzz::Verdict {
    const auto v = [=](double x) { return x * x / 2 + g * x * x * x * x + c * x; };
    const auto base = bound_states(v, -9, 9, 4);
    const auto moved = bound_states([=](double x) { return v(x - shift) + shift; }, -9 + shift, 9 + shift, 4);
    // y = scale x: the energies are divided by scale^2 where V is.
    const auto scaled = bound_states([=](double y) { return v(y / scale) / scale / scale; }, -9 * scale, 9 * scale, 4,
                                     {.accuracy = 1e-9 / scale / scale});
    if (!base || !moved || !scaled) {
        return "refused";
    }
    double before = -1e300;
    for (const auto& [a, b, s] : std::views::zip(*base, *moved, *scaled)) {
        if (!(a.energy > before) || !close(a.energy, b.energy - shift, 1e-8, 1e-8) || !close(a.energy, s.energy * scale * scale, 1e-8, 1e-8)) {
            return std::format("levels {}, {}, {}", a.energy, b.energy - shift, s.energy * scale * scale);
        }
        before = a.energy;
    }
    // The oscillator with the linear term alone is exact.
    const auto plain = bound_states([=](double x) { return x * x / 2 + c * x; }, -11, 11, 2);
    return holds(plain && close(plain->at(1).energy, 1.5 - c * c / 2, 1e-8), "a moved oscillator");
}
// A box has the levels (n pi / width)^2 / (2 mass): high ones have several nodes in one step.
auto box(double width, double mass, std::int64_t number) -> fuzz::Verdict {
    const auto found = bound_states([](double) { return 1.0; }, 0, width, number, {.mass = mass});
    if (!found) {
        return "refused";
    }
    for (const auto& [n, s] : std::views::zip(std::views::iota(1), *found)) {
        if (const double want = 1 + std::pow(n * pi / width, 2) / 2 / mass; !close(s.energy, want, 1e-9, 1e-9)) {
            return std::format("level {}: {}", n, show(s.energy, want));
        }
    }
    return fuzz::pass();
}
auto well(double depth, double width, double mass) -> fuzz::Verdict {
    const auto exact = finite_well_levels(depth, width, mass);
    if (!exact || exact->empty()) {
        return "a well has a level";
    }
    // Each solves its equation: the angle of the wave at the edge fits the decay outside.
    for (const auto& [n, e] : std::views::zip(std::views::iota(0), *exact)) {
        const double k = std::sqrt(2 * mass * (e + depth));
        const double kappa = std::sqrt(-2 * mass * e);
        const double wrong = std::remainder(k * width / 2 - std::atan2(kappa, k) - n * pi / 2, pi);
        if (!(e > -depth && e <= 0) || std::abs(wrong) > 1e-6) {
            return std::format("level {} at {}: {}", n, e, wrong);
        }
    }
    const double z0 = std::sqrt(2 * mass * depth) * width / 2;
    if (static_cast<double>(exact->size()) != std::ceil(z0 / (pi / 2))) {
        return "the number of levels";
    }
    // Where the lowest one decays within the walls, the numerical solution agrees.
    const double reach = 12 / std::sqrt(-2 * mass * exact->front());
    const auto v = [&](double x) { return std::abs(x) < width / 2 ? -depth : 0.0; };
    const auto found = bound_states(v, -width / 2 - reach, width / 2 + reach, 1, {.mass = mass, .breakpoints = {-width / 2, width / 2}});
    return holds(found && close(found->front().energy, exact->front(), 1e-7, 1e-7), "the numerical level");
}
auto radial(double z, std::int64_t n, std::int64_t l) -> fuzz::Verdict {
    if (l >= n) {
        return holds(!hydrogen_radial(z, n, l, 1), "l >= n");
    }
    const double radius = (4 * count(n * n) + 30 * count(n)) / z;
    const auto found = radial_bound_states([z](double r) { return -z / r; }, l, radius, n - l, {.accuracy = 1e-8});
    const auto exact = hydrogen_level(z, n);
    if (!exact) { return "hydrogen_level gives an error"; }
    if (!found || !close(found->back().energy, *exact, 1e-6, 1e-6)) {
        return std::format("hydrogen: {} and {}", found ? found->back().energy : 0, *exact);
    }
    // The function is normalized and <1/r> = Z / n^2.
    double norm = 0.0;
    double inverse = 0.0;
    constexpr int steps = 4000;
    const double h = radius / steps;
    for (int i = 1; i < steps; ++i) {
        const double r = i * h;
        const auto hydrogen_radial_result = hydrogen_radial(z, n, l, r);
        if (!hydrogen_radial_result) { return "hydrogen_radial gives an error"; }
        const double value = *hydrogen_radial_result * r;
        norm += value * value * h;
        inverse += value * value / r * h;
    }
    return holds(close(norm, 1, 1e-4) && close(inverse, z / count(n * n), 0, 1e-3), std::format("norm {}, <1/r> {}", norm, inverse));
}
auto wave(double g, std::int64_t n) -> fuzz::Verdict {
    const auto v = [g](double x) { return x * x / 2 + g * x * x * x * x; };
    const auto states = bound_states(v, -9, 9, n + 1);
    if (!states) {
        return "refused";
    }
    const double e = states->back().energy;
    const auto w = wave_function(v, -9, 9, e, 1200);
    if (!w) {
        return "no wave function";
    }
    std::int64_t nodes = 0;
    double last = 0.0;
    for (const double p : w->psi) {
        if (std::abs(p) > 1e-6) {
            nodes += last != 0.0 && (p < 0) != (last < 0) ? 1 : 0;
            last = p;
        }
    }
    // Virial theorem: 2 <T> = <x V'>, so E = <V + x V' / 2>.
    const auto one = expectation_value(*w, [](double) { return 1.0; });
    const auto energy = expectation_value(*w, [&](double x) { return v(x) + (x * x + 4 * g * x * x * x * x) / 2; });
    return holds(nodes == n && one && close(*one, 1, 1e-12) && energy && close(*energy, e, 1e-4, 1e-4),
                 std::format("{} nodes, energy {} for {}", nodes, energy.value_or(0), e));
}
auto oscillator(std::int64_t n, double x) -> fuzz::Verdict {
    const auto at = [&](double y) { return oscillator_function(n, y); };
    const auto p = at(x);
    const auto q = at(-x);
    if (!p || !q || !close(*p, n % 2 == 0 ? *q : -*q, 1e-15)) {
        return "parity";
    }
    double norm = 0.0;
    const double reach = std::sqrt(2 * count(n) + 1) + 6;
    for (double y = -reach; y < reach; y += 0.02) {
        const auto at_result = at(y);
        if (!at_result) { return "at gives an error"; }
        norm += 0.02 * std::pow(*at_result, 2);
    }
    return holds(close(norm, 1, 1e-10) && std::abs(*p) <= 0.7512, std::format("norm {}", norm));
}
auto special_wells(double depth, double a, double mass) -> fuzz::Verdict {
    const auto morse = morse_levels(depth, a, mass);
    const auto sech = poschl_teller_levels(depth, mass);
    if (!morse || !sech || static_cast<double>(sech->size()) != std::ceil(depth) || !std::ranges::is_sorted(*morse) || !std::ranges::is_sorted(*sech)) {
        return "the lists";
    }
    if (depth < 2) {
        return fuzz::pass();
    }
    const auto found = bound_states([=](double x) { return -depth * (depth + 1) / 2 / mass / std::pow(std::cosh(x), 2); }, -14, 14, 1, {.mass = mass});
    if (!found || !close(found->front().energy, sech->front(), 1e-7, 1e-7)) {
        return show(found ? found->front().energy : 0, sech->front());
    }
    if (morse->empty() || std::sqrt(2 * mass * depth) / a < 1.5) {
        return fuzz::pass();
    }
    const double width = 1 / a;
    const auto numeric = bound_states([=](double x) { return depth * std::pow(1 - std::exp(-a * x), 2); }, -3 * width, 26 * width, 1, {.mass = mass});
    return holds(numeric && close(numeric->front().energy, morse->front(), 1e-5, 1e-5), show(numeric ? numeric->front().energy : 0, morse->front()));
}
// Random barriers: flux, the same transmission from both sides, a second path for two pieces.
auto barrier(double v1, double v2, double w1, double w2, double energy) -> fuzz::Verdict {
    const auto v = [=](double x) { return x < 0 ? 0.0 : x < w1 ? v1 : x < w1 + w2 ? v2 : 0.0; };
    const auto mirrored = [=](double x) { return v(w1 + w2 - x); };
    const double end = w1 + w2;
    const auto s = scatter(v, -1, end + 1, energy, {.breakpoints = {0, w1, end}});
    const auto r = scatter(mirrored, -1, end + 1, energy, {.breakpoints = {0, w2, end}});
    if (!s || !r) {
        return "refused";
    }
    using cd = std::complex<double>;
    // The matrix method for constant pieces, with complex wave numbers.
    const std::array<double, 4> heights{0.0, v1, v2, 0.0};
    const std::array<double, 4> positions{0.0, w1, end, end};
    cd forward = 1.0;
    cd backward = 0.0;
    for (int i = 2; i >= 0; --i) {
        const cd k = std::sqrt(cd{2 * (energy - heights.at(static_cast<std::size_t>(i)))});
        const cd next = std::sqrt(cd{2 * (energy - heights.at(static_cast<std::size_t>(i) + 1))});
        const cd ii{0.0, 1.0};
        const double x = positions.at(static_cast<std::size_t>(i));
        const cd value = forward * std::exp(ii * next * x) + backward * std::exp(-ii * next * x);
        const cd slope = next * (forward * std::exp(ii * next * x) - backward * std::exp(-ii * next * x));
        forward = (value + slope / k) / 2.0 * std::exp(-ii * k * x);
        backward = (value - slope / k) / 2.0 * std::exp(ii * k * x);
    }
    const double want = 1 / std::norm(forward);
    const auto exact = scatter_amplitudes(v, -1, end + 1, energy, {.breakpoints = {0, w1, end}});
    const bool near_top = std::abs(energy - v1) < 1e-3 || std::abs(energy - v2) < 1e-3;
    const bool amplitudes = exact.transform([&](const ScatteringAmplitudes& f) {
        return std::abs(std::norm(f.transmitted) - s->transmission) < 1e-8 && std::abs(std::norm(f.reflected_right) - s->reflection) < 1e-8 && (near_top || (std::abs(f.transmitted - 1.0 / forward) < 1e-7 && std::abs(f.reflected_left - backward / forward) < 1e-7));
    }) == true;
    if (!amplitudes) {
        return "the amplitudes";
    }
    return holds(close(s->transmission + s->reflection, 1, 1e-9) && close(s->transmission, r->transmission, 1e-9, 1e-8) &&
                     (std::abs(energy - v1) < 1e-3 || std::abs(energy - v2) < 1e-3 || close(s->transmission, want, 1e-8, 1e-7)),
                 show(s->transmission, want));
}
// A sphere of constant potential for every l, by the condition at its edge in closed form for l = 0, and
// independence of the radius where the solution is joined.
auto shifts(double depth, std::int64_t l, double k, double outer) -> fuzz::Verdict {
    const auto v = [depth](double r) { return r < 1 ? -depth : 0.0; };
    const auto near_edge = phase_shift(v, l, k, 1);
    const auto far = phase_shift(v, l, k, 1 + outer, 0, {.breakpoints = {1}});
    if (!near_edge || !far || std::abs(std::remainder(*near_edge - *far, pi)) > 1e-6) {
        return std::format("at the edge {}, outside {}", near_edge.value_or(9), far.value_or(9));
    }
    if (l > 0) {
        return fuzz::pass();
    }
    // The wave number inside is imaginary where a barrier is higher than the energy.
    const double q = std::sqrt(std::abs(k * k + 2 * depth));
    const bool under = k * k + 2 * depth < 0;
    const double sine = q == 0 ? 1.0 : (under ? std::sinh(q) : std::sin(q)) / q;
    const double want = std::atan2(k * sine, under ? std::cosh(q) : std::cos(q)) - k;
    const auto hard = phase_shift(v, 0, k, 1 + outer, 1);
    return holds(std::abs(std::remainder(*near_edge - want, pi)) < 1e-7 && hard && std::abs(std::remainder(*hard + k, pi)) < 1e-7,
                 show(*near_edge, want));
}
// The integral of the differential cross section, and the optical theorem.
auto sections(double a, double b, double c, double k) -> fuzz::Verdict {
    const std::array d{a, b, c};
    const auto total = total_cross_section(d, k);
    constexpr int steps = 200;
    double sum = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double theta = pi * i / steps;
        const auto differential_cross_section_result = differential_cross_section(d, k, theta);
        if (!differential_cross_section_result) { return "differential_cross_section gives an error"; }
        sum += (i == 0 || i == steps ? 1 : i % 2 == 0 ? 2 : 4) * std::sin(theta) * *differential_cross_section_result;
    }
    sum *= 2 * pi * pi / steps / 3;
    return holds(total && close(*total, sum, 1e-12, 1e-6), show(total.value_or(0), sum));
}
// Mathieu's equation has the free limit; a period may start anywhere; two periods give cos 2q.
auto bloch(double height, double start, double energy) -> fuzz::Verdict {
    const auto v = [height](double x) { return height * std::cos(2 * pi * x); };
    const auto one = bloch_cosine(v, 0, 1, energy);
    const auto moved = bloch_cosine(v, start, start + 1, energy);
    const auto two = bloch_cosine(v, 0, 2, energy);
    return holds(one && moved && two && close(*one, *moved, 1e-7, 1e-7) && close(*two, 2 * *one * *one - 1, 1e-6, 1e-6),
                 std::format("{}, {}, {}", one.value_or(0), moved.value_or(0), two.value_or(0)));
}
// V = |x|^p: the action has a closed form in Gamma functions.
auto semiclassical(double p, double energy, std::int64_t n) -> fuzz::Verdict {
    const auto v = [p](double x) { return std::pow(std::abs(x), p); };
    const auto closed = [p](double e) {
        return 2 * std::numbers::sqrt2 * std::pow(e, 0.5 + 1 / p) * std::sqrt(pi) / 2 * std::exp(std::lgamma(1 + 1 / p) - std::lgamma(1.5 + 1 / p));
    };
    const auto action = wkb_action(v, -40, 40, energy, true, {.breakpoints = {0}});
    const auto level = wkb_level(v, -40, 40, n, {.breakpoints = {0}});
    const auto none = wkb_action(v, -40, 40, energy, false, {.breakpoints = {0}});
    return holds(action && close(*action, closed(energy), 1e-6, 1e-6) && level && close(closed(*level), (count(n) + 0.5) * pi, 1e-5, 1e-5) && none && *none > 0,
                 show(action.value_or(0), closed(energy)));
}
// Against the exact root of the characteristic polynomial of a 3 x 3 matrix.
auto perturbation(double a, double b, double c, double d) -> fuzz::Verdict {
    const std::array levels{0.0, 1.0, 2.5};
    const std::vector<std::vector<double>> w{{a, b, c}, {b, d, a}, {c, a, b}};
    const auto e = perturbation_series(levels, w, 0, 12);
    if (!e) {
        return "refused";
    }
    const double g = 0.02;
    double sum = 0.0;
    double power = g;
    for (const double term : *e) {
        sum += term * power;
        power *= g;
    }
    const double x = g * a - sum;
    const double y = 1 + g * d - sum;
    const double z = 2.5 + g * b - sum;
    const double det = x * (y * z - g * g * a * a) - g * b * (g * b * z - g * g * a * c) + g * c * (g * g * a * b - y * g * c);
    return holds(std::abs(det) < 1e-11 && close(e->front(), a, 0), std::format("the determinant is {}", det));
}
auto evolution(double height, double time_step, std::int64_t steps, std::int64_t points) -> fuzz::Verdict {
    const auto v = [height](double x) { return height * std::sin(5 * x); };
    std::vector<std::complex<double>> psi;
    for (std::int64_t i = 1; i <= points; ++i) {
        psi.push_back(std::polar(1.0, count(i * i)));
    }
    const auto later = evolve_wave(v, 0, 1, psi, time_step, steps);
    const auto back = later.and_then([&](const auto& p) { return evolve_wave(v, 0, 1, p, -time_step, steps); });
    if (!back) {
        return "refused";
    }
    double norm = 0.0;
    double wrong = 0.0;
    for (const auto& [a, b, c] : std::views::zip(psi, *later, *back)) {
        norm += std::norm(b);
        wrong = std::max(wrong, std::abs(a - c));
    }
    return holds(close(norm, count(points), 1e-9, 1e-9) && wrong < 1e-8, std::format("norm {}, back {}", norm, wrong));
}
auto hostile(double a, double b, double c) -> fuzz::Verdict {
    const auto finite = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const auto v = [c](double x) { return c * x; };
    return holds(finite(hydrogen_level(a, 3, b)) && finite(hydrogen_radial(a, 4, 1, b)) && finite(oscillator_function(30, a)) &&
                     finite(total_cross_section(std::array{a, b}, c)) && finite(differential_cross_section(std::array{a, b}, c, a)) &&
                     finite(phase_shift(v, 1, std::abs(a), std::abs(b))) && finite(bloch_cosine(v, a, b, 1)),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto wild = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.wave_mechanics", 25)
        .function("bound_states", levels, reals(0, 2), reals(-1, 1), reals(-5, 5), reals(0.3, 3))
        .function("bound_states", box, reals(0.5, 10), reals(0.5, 2), integers(1, 150))
        .function("finite_well_levels", well, reals(0.5, 40), reals(0.5, 4), reals(0.5, 2))
        .function("radial_bound_states", radial, reals(0.5, 4), integers(1, 5), integers(0, 5))
        .function("hydrogen_level", radial, reals(0.5, 4), integers(1, 5), integers(0, 5))
        .function("hydrogen_radial", radial, reals(0.5, 4), integers(1, 5), integers(0, 5))
        .function("wave_function", wave, reals(0, 1), integers(0, 8))
        .function("expectation_value", wave, reals(0, 1), integers(0, 8))
        .function("oscillator_function", oscillator, integers(0, 200), reals(-20, 20))
        .function("morse_levels", special_wells, reals(0.5, 12), reals(0.3, 2), reals(0.5, 2))
        .function("poschl_teller_levels", special_wells, reals(0.5, 12), reals(0.3, 2), reals(0.5, 2))
        .function("scatter", barrier, reals(-5, 5), reals(-5, 5), reals(0.1, 2), reals(0.1, 2), reals(0.1, 6))
        .function("scatter_amplitudes", [](double height, double width, double energy, double mass) {
            return scatter_amplitudes([=](double x) { return x > 0 && x < width ? height : 0.0; }, -1, width + 1, energy, {.mass = mass, .breakpoints = {0, width}}).transform([](const ScatteringAmplitudes& s) { return s.transmitted + s.reflected_left + s.reflected_right; });
        }, reals(-5, 5), reals(-1, 2), reals(-1, 6), reals(0.1, 3))
        .function("phase_shift", shifts, reals(-3, 6), integers(0, 6), reals(0.1, 5), reals(0.1, 3))
        .function("total_cross_section", sections, reals(-3, 3), reals(-3, 3), reals(-3, 3), reals(0.1, 5))
        .function("differential_cross_section", sections, reals(-3, 3), reals(-3, 3), reals(-3, 3), reals(0.1, 5))
        .function("bloch_cosine", bloch, reals(-20, 20), reals(0, 1), reals(-10, 40))
        .function("wkb_action", semiclassical, reals(1, 6), reals(0.5, 8), integers(0, 6))
        .function("wkb_level", semiclassical, reals(1, 6), reals(0.5, 8), integers(0, 6))
        .function("perturbation_series", perturbation, reals(-1, 1), reals(-1, 1), reals(-1, 1), reals(-1, 1))
        .function("evolve_wave", evolution, reals(-50, 50), reals(0.001, 0.1), integers(0, 40), integers(1, 40))
        .law("any numbers", hostile, wild, wild, wild)
        .run();
}
