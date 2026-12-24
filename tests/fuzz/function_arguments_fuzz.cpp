// Fuzz tests for nimblecas.function_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// An expression has the value of the same arithmetic, a condition holds where its comparisons do.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.function_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"x", "y", "u", "x + y", "x*y - 1", "sin(x)", "x < y", "x < 1 and (y > 0", "z", "1/x", "(x < y or x > 1) and y < 2", "q(x)"});

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();

auto value_of(std::string_view text) -> Value { return Library{}.evaluate(text).value_or(Value{}); }
auto near(double a, double b) -> bool { return std::abs(a - b) <= 1e-12 * std::max(1.0, std::abs(b)); }

auto conditions(double x, double y) -> fuzz::Verdict {
    const Value text{std::string{"(x < y or x + y >= 1) and -2 < x*y <= 3"}};
    const bool expected = (x < y || x + y >= 1.0) && -2.0 < x * y && x * y <= 3.0;
    const auto plane = Conversion<std::function<bool(double, double)>>::from(text);
    const auto general = point_condition(text, 2);
    if (!plane || !general) {
        return "not read";
    }
    return std::invoke(*plane, x, y) == expected && std::invoke(*general, std::array{x, y}) == expected ? fuzz::pass() : fuzz::Verdict{"another answer"};
}
auto functions(double x, double y) -> fuzz::Verdict {
    const auto one = Conversion<std::function<double(double)>>::from(value_of("r^2 - 3*r"));
    const auto two = Conversion<std::function<double(double, double)>>::from(value_of("u - 2*v"));
    const auto map = Conversion<std::function<std::complex<double>(std::complex<double>)>>::from(value_of("i*z + 1"));
    const auto curve = Conversion<std::function<std::complex<double>(double)>>::from(value_of("t + i*t^2"));
    const auto disc = Conversion<std::function<bool(std::complex<double>)>>::from(Value{std::string{"abs(z) < 2"}});
    const auto several = point_functions(value_of("[t*s, s, 1/s]"), 3, 2);
    if (!one || !two || !map || !curve || !disc || !several || several->size() != 3) {
        return "not read";
    }
    const std::complex<double> z{x, y};
    const auto w = std::invoke(*map, z);
    const auto c = std::invoke(*curve, x);
    const std::array at{x, y};  // s and t
    const bool inside = std::abs(z) < 2.0;
    const bool edge = std::abs(std::abs(z) - 2.0) < 1e-9;
    const double inverse = std::invoke(several->back(), at);
    return near(std::invoke(*one, x), x * x - 3.0 * x) && near(std::invoke(*two, x, y), x - 2.0 * y) && near(w.real(), 1.0 - y) && near(w.imag(), x) &&
                   near(c.real(), x) && near(c.imag(), x * x) && (edge || std::invoke(*disc, z) == inside) && near(std::invoke(several->front(), at), x * y) &&
                   (x == 0.0 ? std::isnan(inverse) : near(inverse, 1.0 / x))
               ? fuzz::pass()
               : fuzz::Verdict{"another value"};
}
// Whatever is given is refused, or gives as many functions as asked for, which can be called anywhere.
auto anything(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Value v = value_fuzz::any_value(s, kWords);
    const std::size_t count = s.below(4);
    const std::size_t variables = s.below(5);
    const std::vector<double> at(variables, s.chance(0.2) ? kNone : s.unit());
    const auto several = point_functions(v, count, variables);
    if (several && (several->size() != count || (count > 0 && (variables < 1 || variables > 3)))) {
        return "another number of functions";
    }
    if (several) {
        std::ranges::for_each(*several, [&](const PointFunction& f) { std::ignore = f(at); });
    }
    if (const auto holds = point_condition(v, variables)) {
        std::ignore = std::invoke(*holds, at);
    }
    if (const auto f = Conversion<std::function<double(double, double)>>::from(v)) {
        std::ignore = std::invoke(*f, 0.5, kNone);
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.function_arguments", 600)
        .law("point_condition", conditions, fuzz::reals(-3, 3), fuzz::reals(-3, 3))
        .law("point_functions", functions, fuzz::reals(-3, 3), fuzz::reals(-3, 3))
        .law("anything", anything, seeds)
        .run();
}
