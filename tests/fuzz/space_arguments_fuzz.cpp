// Fuzz tests for nimblecas.space_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A field, a surface and a condition in space have the values of the same arithmetic.

import std;
import nimblecas.core;
import nimblecas.space_plot;
import nimblecas.library;
import nimblecas.space_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"x", "z", "x*y", "t", "u - v", "x + y < z", "box", "counts", "values", "vectors", "lo", "hi"});

auto value_of(std::string_view text) -> Value { return Library{}.evaluate(text).value_or(Value{}); }

auto arithmetic(double x, double y, double z) -> fuzz::Verdict {
    const auto space = Conversion<std::function<bool(space_plot::Vec3)>>::from(Value{std::string{"x^2 + y^2 < z"}});
    const auto scalar = Conversion<space_plot::Scalar3>::from(value_of("x - y*z"));
    const auto field = Conversion<space_plot::VectorField3>::from(value_of("[y - z, x*z, 2]"));
    const auto patch = Conversion<space_plot::Patch3>::from(value_of("[v, u, u - v]"));
    const auto curve = Conversion<space_plot::Curve3>::from(value_of("[w, 1, w^2]"));
    if (!space || !scalar || !field || !patch || !curve) {
        return "not read";
    }
    if (std::invoke(*space, space_plot::Vec3{x, y, z}) != (x * x + y * y < z)) {
        return "a condition";
    }
    const auto near = [](double a, double b) { return std::abs(a - b) <= 1e-12 * std::max(1.0, std::abs(b)); };
    const auto f = std::invoke(*field, space_plot::Vec3{x, y, z});
    const auto p = std::invoke(*patch, x, y);
    const auto c = std::invoke(*curve, x);
    return near(std::invoke(*scalar, space_plot::Vec3{x, y, z}), x - y * z) && near(f.x, y - z) && near(f.y, x * z) && f.z == 2.0 && p.x == y && p.y == x &&
                   near(p.z, x - y) && c.x == x && c.y == 1.0 && near(c.z, x * x)
               ? fuzz::pass()
               : fuzz::Verdict{"a function"};
}
// A table of a linear function is that function in its box and has no value outside.
auto tables(double x, double y, double z) -> fuzz::Verdict {
    const auto scalar = Conversion<space_plot::Scalar3>::from(value_of("{box: [[0, 0, 0], [1, 1, 1]], counts: [2, 2, 2], values: [0, 1, 2, 3, 4, 5, 6, 7]}"));
    if (!scalar) {
        return "not read";
    }
    const double v = std::invoke(*scalar, space_plot::Vec3{x, y, z});
    const auto within = [](double t) { return t >= 0.0 && t <= 1.0; };
    const bool inside = within(x) && within(y) && within(z);
    return inside ? (std::abs(v - (x + 2.0 * y + 4.0 * z)) < 1e-12 ? fuzz::pass() : fuzz::Verdict{std::format("{}", v)})
                  : (std::isnan(v) ? fuzz::pass() : fuzz::Verdict{"a value outside"});
}
auto anything(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Value v = value_fuzz::any_value(s, kWords);
    const space_plot::Vec3 at{s.unit(), s.unit(), s.unit()};
    if (const auto f = Conversion<space_plot::Scalar3>::from(v)) {
        std::ignore = std::invoke(*f, at);
    }
    if (const auto f = Conversion<space_plot::VectorField3>::from(v)) {
        std::ignore = std::invoke(*f, at);
    }
    if (const auto f = Conversion<space_plot::Patch3>::from(v)) {
        std::ignore = std::invoke(*f, 0.5, 0.5);
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.space_arguments", 600)
        .law("arithmetic", arithmetic, fuzz::reals(-3, 3), fuzz::reals(-3, 3), fuzz::reals(-3, 9))
        .law("tables", tables, fuzz::reals(-0.2, 1.2), fuzz::reals(-0.2, 1.2), fuzz::reals(-0.2, 1.2))
        .law("anything", anything, seeds)
        .run();
}
