// Fuzz tests for nimblecas.scalar_root (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.scalar_root;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// A strictly increasing function with a chosen zero, of very different shapes.
auto monotone(double root, double below, double above, std::int64_t shape) -> fuzz::Verdict {
    int calls = 0;
    const auto f = [&](double x) -> Result<double> {
        ++calls;
        const double d = x - root;
        switch (shape) {
            case 0:
                return d;
            case 1:
                return std::expm1(d);
            case 2:
                return std::cbrt(d);
            case 3:
                return d * d * d + 1e-3 * d;
            default:
                return std::atan(1e6 * d);
        }
    };
    const auto x = bracketed_zero(f, root - below, root + above);
    const auto rough = bracketed_zero(f, root - below, root + above, 0.01);
    return holds(x && std::abs(*x - root) <= 1e-15 * std::abs(root) + 1e-300 && calls < (std::abs(root) > 1e-6 ? 200 : 4400) && rough && std::abs(*rough - root) <= 0.0101, "the zero");
}
auto anything(double lo, double hi, double level) -> fuzz::Verdict {
    const auto f = [=](double x) -> Result<double> { return std::atan(x) - level; };
    const auto x = bracketed_zero(f, lo, hi);
    const bool good = std::isfinite(lo) && std::isfinite(hi) && lo < hi && std::atan(lo) <= level && level <= std::atan(hi);
    if (x.has_value() != good) {
        return "the bracket";
    }
    return holds(!x || (*x >= lo && *x <= hi && !bracketed_zero(f, hi, lo) && !bracketed_zero(f, lo, hi, -1) && !bracketed_zero({}, lo, hi)), "the place");
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.scalar_root")
        .function("bracketed_zero", monotone, fuzz::reals(-50, 50), fuzz::reals(0.01, 20), fuzz::reals(0.01, 20), fuzz::integers(0, 4))
        .law("any bracket", anything, any, any, fuzz::reals(-2, 2))
        .run();
}
