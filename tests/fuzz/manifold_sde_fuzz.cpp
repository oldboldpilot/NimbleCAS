// Fuzz tests for nimblecas.manifold_sde (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.linear_systems;
import nimblecas.manifold_sde;
import nimblecas.ratpoly.rational;
import nimblecas.rng;
import nimblecas.stochastic_calculus;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }

// Fields that turn along the level sets of g = a x^2 + b y^2 + c x y - d, times any factor, stay on g = 0; one with a
// part g V stays too; a constant push does not.
auto level_sets(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t factor, bool ito) -> fuzz::Verdict {
    const Expr x = s("x");
    const Expr y = s("y");
    const Expr g = n(a) * x * x + n(b) * y * y + n(c) * x * y - n(3);
    const Expr gx = n(2 * a) * x + n(c) * y;
    const Expr gy = n(2 * b) * y + n(c) * x;
    const Expr turn = n(factor) + x;
    Sde sde{.variables = {"x", "y"}, .drift = {g * y, g}, .noise = {{gy * turn, n(0)}, {-gx * turn, g * x}}, .alpha = ratio(1, 2)};
    if (ito) {
        const auto convert_integral_result = convert_integral(sde, Rational{});
        if (!convert_integral_result) { return "convert_integral gives an error"; }
        sde = *convert_integral_result;
    }
    const auto stays = stays_on_level_set(sde, g);
    const auto rates = level_rates(sde, g);
    if (!rates) { return "level_rates gives an error"; }
    if (stays != true || rates->size() != 3 || !testing::same_values(rates->at(1), n(0)) || !testing::same_values(rates->at(0), g * (y * gx + gy))) {
        return "tangent fields";
    }
    sde.drift.front() = sde.drift.front() + n(1);
    return holds(stays_on_level_set(sde, g) == false, "a push off the set");
}
auto spheres(std::int64_t dimension) -> fuzz::Verdict {
    std::vector<std::string> names;
    for (std::int64_t i = 0; i < dimension; ++i) {
        names.push_back(std::format("x{}", i));
    }
    const auto sde = sphere_brownian_motion(names);
    const auto rate = sphere_decay_rate(static_cast<std::size_t>(dimension), 1);
    if (dimension < 2) {
        return holds(!sde && !rate, "no sphere");
    }
    Expr g = n(-1);
    std::ranges::for_each(names, [&](const std::string& v) { g = g + s(v) * s(v); });
    // A linear harmonic f has L f = - rate f on the sphere: L f + rate f has the factor g.
    const auto image = generator(*sde, s("x0"));
    if (!image) { return "generator gives an error"; }
    const Expr excess = *image + n(dimension - 1) / n(2) * s("x0");
    Expr last = n(1);
    std::ranges::for_each(names | std::views::drop(1), [&](const std::string& v) { last = last - s(v) * s(v); });
    const auto on_sphere = substitute(excess, s("x0"), Expr::power(last, n(1) / n(2)));
    return holds(stays_on_level_set(*sde, g) == true && rate == static_cast<double>(dimension - 1) / 2 && testing::same_values(on_sphere, n(0), 0.3), "the generator");
}
auto steps(std::vector<double> x, double step, std::uint64_t seed) -> fuzz::Verdict {
    auto rng = Rng::seeded(seed);
    const double size = std::sqrt(std::inner_product(x.begin(), x.end(), x.begin(), 0.0));
    if (size > 0.1) {
        std::ranges::for_each(x, [&](double& v) { v /= size; });
    }
    const auto y = draw_sphere_step(x, step, rng);
    if (x.size() < 2 || size <= 0.1 || step <= 0.0) {
        return holds(!y, "arguments");
    }
    return holds(y && y->size() == x.size() && std::abs(std::inner_product(y->begin(), y->end(), y->begin(), 0.0) - 1.0) < 1e-14, "on the sphere");
}
auto distance(const lti::RealMatrix& a, const lti::RealMatrix& b) -> double {
    double most = 0.0;
    for (const auto& [x, y] : std::views::zip(a.entries(), b.entries())) {
        most = std::max(most, std::abs(x - y));
    }
    return a.rows() == b.rows() && a.cols() == b.cols() ? most : 1e300;
}
auto rotations(std::int64_t dimension, std::uint64_t seed, double t) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(dimension);
    const auto basis = rotation_generators(size);
    if (!basis) { return "rotation_generators gives an error"; }
    auto rng = Rng::seeded(seed);
    // A drift in the algebra.
    lti::RealMatrix drift = lti::zeros(size, size);
    for (const auto& b : *basis) {
        const auto add_result = lti::add(drift, b, rng.next_unit());
        if (!add_result) { return "add gives an error"; }
        drift = *add_result;
    }
    const GroupEquation equation{.drift = drift, .noise = *basis};
    const auto y = draw_group_end(equation, lti::identity(size), t + 0.1, 5, rng);
    if (!y) { return "draw_group_end gives an error"; }
    const auto transpose_result = lti::transpose(*y).and_then([&](const auto& value) { return lti::multiply(*y, value); });
    if (!transpose_result) { return "transpose gives an error"; }
    if (distance(*transpose_result, lti::identity(size)) > 1e-13) {
        return "not orthogonal";
    }
    // Steps without noise compose, as the flow does; the means are a semigroup.
    const std::vector<double> none(basis->size(), 0.0);
    const auto twice = group_step(equation, *y, t, none).and_then([&](const auto& value) { return group_step(equation, value, 0.3, none); });
    const auto mean = zip_results(group_mean(equation, t), group_mean(equation, 0.3)).and_then(unpacked([&](const auto& first, const auto& second) { return lti::multiply(first, second); }));
    if (!twice || !mean) { return "group_step or zip_results gives an error"; }
    // Without noise the mean is the step.
    return zip_results(group_step(equation, *y, t + 0.3, none), group_mean(equation, t + 0.3), group_mean({.drift = drift, .noise = {}}, t), group_step(equation, lti::identity(size), t, none)).transform(unpacked([&](const auto& first, const auto& second, const auto& third, const auto& fourth) -> fuzz::Verdict { return holds(distance(*twice, first) < 1e-12 && distance(*mean, second) < 1e-12 &&
                     distance(third, fourth) < 1e-13 &&
                     basis->size() == size * (size - 1) / 2,
                 "a semigroup"); })).value_or(fuzz::Verdict{"group_step or group_mean gives an error"});
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto nonzero = fuzz::integers(1, 3);
    return fuzz::Suite("fuzz: nimblecas.manifold_sde", 40)
        .function("level_rates", level_sets, nonzero, nonzero, small, small, fuzz::Arbitrary<bool>::make())
        .function("stays_on_level_set", level_sets, nonzero, nonzero, small, small, fuzz::Arbitrary<bool>::make())
        .function("sphere_brownian_motion", spheres, fuzz::integers(0, 4))
        .function("sphere_decay_rate", spheres, fuzz::integers(0, 4))
        .function("draw_sphere_step", steps, fuzz::vectors_of(fuzz::reals(-1, 1), 0, 5), fuzz::reals(-0.5, 30), seeds)
        .function("rotation_generators", rotations, fuzz::integers(1, 5), seeds, fuzz::reals(0, 2))
        .function("group_mean", rotations, fuzz::integers(1, 5), seeds, fuzz::reals(0, 2))
        .function("group_step", rotations, fuzz::integers(1, 5), seeds, fuzz::reals(0, 2))
        .function("draw_group_end", rotations, fuzz::integers(1, 5), seeds, fuzz::reals(0, 2))
        .run();
}
