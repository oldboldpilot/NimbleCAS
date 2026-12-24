// Fuzz tests for nimblecas.layer_potentials (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The field of a point source on the other side of a random curve is found again from its boundary data of each kind, from its values and slopes together, and the
// kernels of the domain are symmetric and obey their conditions.

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.fuzz;
import nimblecas.layer_potentials;
import nimblecas.product_green;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(const std::string& name, F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).or_else([&](MathError e) { return Result<fuzz::Verdict>{std::format("{}: where a value was due: {}", name, to_string_view(e))}; }).value_or(std::nullopt);
}
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

struct Case {
    ClosedCurve curve;
    Z sigma;
    bool outside = false;
    PlaneVector x{};       // in the domain
    PlaneVector source{};  // beyond the curve
    PlaneVector other{};   // in the domain
    std::string text;
};
auto case_from(fuzz::Source& s) -> Case {
    const double c1 = unit(s) - 0.5;
    const double c2 = unit(s) - 0.5;
    const std::array amplitudes{0.1 * unit(s), 0.15 * (2 * unit(s) - 1), 0.1 * (2 * unit(s) - 1)};
    const bool ellipse = s.chance(0.5);
    const double a = 1 + 0.4 * unit(s);
    const auto curve = ellipse ? ellipse_curve({c1, c2}, a, 1) : star_curve({c1, c2}, 1.1, amplitudes);
    // One in ten has a complex wave number: its functions of Bessel take ten times as long as the others.
    const std::uint64_t kind = s.below(10);
    const double size = 0.3 + 8 * unit(s);
    const double angle = kPi * (2 * unit(s) - 1);
    const auto place = [&](double from, double to) {
        const double r = from + (to - from) * unit(s);
        const double t = 2 * kPi * unit(s);
        return PlaneVector{c1 + r * std::cos(t), c2 + r * std::sin(t)};
    };
    Case c{.curve = curve.value_or(ClosedCurve{}), .sigma = kind < 3 ? Z{} : kind < 6 ? Z{size} : kind < 9 ? Z{-size} : std::polar(size, angle), .outside = s.chance(0.5)};
    c.x = c.outside ? place(1.8, 3) : place(0, 0.5);
    c.other = c.outside ? place(1.8, 3) : place(0, 0.5);
    c.source = c.outside ? place(0, 0.4) : place(2, 3);
    c.text = std::format("{} {} sigma {} {}", ellipse ? "ellipse" : "star", c.outside ? "outside" : "inside", c.sigma.real(), c.sigma.imag());
    return c;
}
auto distance(const PlaneVector& a, const PlaneVector& b) -> double { return std::hypot(a.front() - b.front(), a.back() - b.back()); }

auto fields(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s);
    const auto field = [&](const PlaneVector& p) { return helmholtz_free(2, c.sigma, distance(p, c.source)).value_or(1e300); };
    const auto slope = [&](double t) {
        const PlaneVector p = c.curve.point(t);
        const PlaneVector v = c.curve.velocity(t);
        const double speed = std::hypot(v.front(), v.back());
        const double along = ((p.front() - c.source.front()) * v.back() - (p.back() - c.source.back()) * v.front()) / speed;
        return -2 * kPi * along * helmholtz_free(4, c.sigma, distance(p, c.source)).value_or(1e300);
    };
    const auto value = [&](double t) { return field(c.curve.point(t)); };
    const Z here = field(c.x);
    const double size = 1e-8 * (0.1 + std::abs(here));
    // For sigma = 0 outside, the field grows like a logarithm, which the formula for falling fields does not know.
    const bool grows = c.sigma == 0.0 && c.outside;
    if (!grows) {
        if (const auto v = checked(c.text, [&](Z u, Z zero) { return verdict(std::abs(u - here) < size && std::abs(zero) < 1e-8, std::format("{}: from both data {} for {}, beyond {}", c.text, u.real(), here.real(), std::abs(zero))); }, from_cauchy_data(c.curve, c.sigma, c.outside, value, slope, c.x, 128), from_cauchy_data(c.curve, c.sigma, c.outside, value, slope, c.outside ? PlaneVector{c.source.front() + 0.05, c.source.back()} : PlaneVector{c.source.front() + 0.1, c.source.back()}, 128))) {
            return v;
        }
    }
    const double film = 0.2 + 2 * unit(s);
    const double sign = c.outside ? -1 : 1;
    // One kind of condition for each case: a solution costs some thousand functions of Bessel.
    const std::array kinds{DomainEnd{}, DomainEnd{.kind = EndCondition::slope}, DomainEnd{.kind = EndCondition::film, .film = film}};
    const DomainEnd e = kinds.at(grows ? 1 + s.below(2) : s.below(3));
    const auto u = CurveSolution::make({.curve = c.curve, .sigma = c.sigma, .outside = c.outside, .condition = e, .data = [&](double t) { return e.kind == EndCondition::value ? value(t) : sign * slope(t) + e.film * value(t); }}, s.below(8) == 0 ? 128 : 64);
    if (u.transform([](const CurveSolution&) { return true; }) == std::unexpected(MathError::domain_error)) {
        return fuzz::skip();  // an eigenvalue
    }
    const bool open = c.sigma == 0.0 && !c.outside && e.kind == EndCondition::slope;
    const Z shift = open ? field(c.other) - u.and_then([&](const CurveSolution& k) { return k.at(c.other); }).value_or(0.0) : Z{};
    const double worst = u.transform([](const CurveSolution& k) { return k.change(); }).value_or(0.0);
    if (const auto v = checked(c.text, [&](Z found) { return verdict(std::abs(found + shift - here) < 10 * size + 100 * worst, std::format("{} kind {}: {} for {}, change {}", c.text, static_cast<int>(e.kind), (found + shift).real(), here.real(), worst)); }, u.and_then([&](const CurveSolution& k) { return k.at(c.x); }))) {
        return v;
    }
    return fuzz::pass();
}

auto kernels(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Case c = case_from(s);
    const DomainEnd e = c.sigma == 0.0 || s.chance(0.5) ? DomainEnd{} : DomainEnd{.kind = EndCondition::film, .film = 0.5 + unit(s)};
    if (distance(c.x, c.other) < 0.05) {
        return fuzz::skip();
    }
    // Mostly 64 points and one of the two questions, since each kernel is a solution of its own; the finer ones ask the cheaper question.
    const bool fine = s.below(8) == 0;
    const std::size_t points = fine ? 128 : 64;
    const auto kernel = [&](const PlaneVector& x, const PlaneVector& y) { return curve_green(c.curve, c.sigma, c.outside, e, x, y, points); };
    const auto g = kernel(c.x, c.other);
    if (g == std::unexpected(MathError::domain_error) || g.transform([](Z v) { return std::abs(v) > 100; }) == true) {
        return fuzz::skip();
    }
    if (fine || s.chance(0.6)) {
        const double allowed = fine ? 1e-8 : 1e-5;
        return checked(c.text, [&](Z a, Z b) { return verdict(std::abs(a - b) < allowed * (0.1 + std::abs(a)), std::format("{}: {} and {}", c.text, a.real(), b.real())); }, g, kernel(c.other, c.x));
    }
    // Close to the curve, where it is 0 or balanced.
    const double t = 2 * kPi * unit(s);
    const PlaneVector p = c.curve.point(t);
    const PlaneVector v = c.curve.velocity(t);
    const double speed = std::hypot(v.front(), v.back());
    const double side = c.outside ? 1 : -1;
    const auto close = [&](double depth) { return kernel({p.front() + side * depth * v.back() / speed, p.back() - side * depth * v.front() / speed}, c.other); };
    return checked(c.text, [&](Z one, Z two, Z three, Z four) {
        // The value on the curve, and the slope against the normal of the domain, by the cubic through four points. Closer ones cost thousands of functions of Bessel.
        const Z edge = 4.0 * one - 6.0 * two + 4.0 * three - four;
        const Z inward = (-13.0 / 3 * one + 9.5 * two - 7.0 * three + 11.0 / 6 * four) / 0.04;
        const Z rest = e.kind == EndCondition::value ? edge : -inward + e.film * edge;
        return verdict(std::abs(rest) < 0.02 * (0.1 + std::abs(inward)), std::format("{}: at the curve {}", c.text, std::abs(rest)));
    }, close(0.04), close(0.08), close(0.12), close(0.16));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-2, 1, true), fuzz::any_real(), 0.1);
    const ClosedCurve egg = ellipse_curve({0.0, 0.0}, 1.5, 1.0).value_or(ClosedCurve{});
    const auto wave = [](double t) { return Z{std::cos(t)}; };
    const auto points = fuzz::one_of(std::vector<std::int64_t>{16, 32, 0, 7, 1000});
    return fuzz::Suite("nimblecas.layer_potentials", 20)
        .function("ellipse_curve", [](double a, double b, double t) { return ellipse_curve({0.0, 0.0}, a, b).transform([&](const ClosedCurve& c) { return c.point(t).front(); }); }, number, number, fuzz::reals(0.0, 6.0))
        .function("star_curve", [](double a, double b, double t) { return star_curve({0.0, 0.0}, a, std::array{b}).transform([&](const ClosedCurve& c) { return c.velocity(t).front(); }); }, fuzz::magnitudes(-2, 1, true), fuzz::reals(-1.5, 1.5), fuzz::reals(0.0, 6.0))
        .function("encloses", [=](double a, double b) { return encloses(egg, {a, b}); }, number, number)
        .function("single_layer", [=](double re, double im, double a, std::int64_t n) { return single_layer(egg, {re, im}, wave, {a, 0.3}, static_cast<std::size_t>(n)); }, number, number, number, points)
        .function("double_layer", [=](double re, double im, double a, std::int64_t n) { return double_layer(egg, {re, im}, wave, {a, 0.3}, static_cast<std::size_t>(n)); }, number, number, number, points)
        .function("from_cauchy_data", [=](double re, double a, bool outside) { return from_cauchy_data(egg, re, outside, wave, wave, {a, 0.3}); }, number, number, fuzz::one_of(std::vector<bool>{false, true}))
        .function("CurveSolution::make", [=](double re, double im, std::int64_t kind, std::int64_t n) { return CurveSolution::make({.curve = egg, .sigma = {re, im}, .condition = {static_cast<EndCondition>(kind), 1.0}, .data = wave}, static_cast<std::size_t>(n)).transform([](const CurveSolution& s) { return s.change(); }); }, number, number, fuzz::integers(0, 3), points)
        .function("CurveSolution::at", [=](double re, double a) { return CurveSolution::make({.curve = egg, .sigma = re, .data = wave}, 32).and_then([&](const CurveSolution& s) { return s.at({a, 0.2}); }); }, number, number)
        .function("CurveSolution::defect", [=](double g) { return CurveSolution::make({.curve = egg, .condition = {.kind = EndCondition::slope}, .data = [g](double) { return Z{g}; }}, 32).transform([](const CurveSolution& s) { return s.defect(); }); }, number)
        .function("CurveSolution::change", [=](double re) { return CurveSolution::make({.curve = egg, .sigma = re, .outside = true, .data = wave}, 32).transform([](const CurveSolution& s) { return s.change(); }); }, number)
        .function("curve_green", [=](double re, double a, bool outside) { return curve_green(egg, re, outside, {}, {a, 0.2}, {0.1, 0.4}, 32); }, number, number, fuzz::one_of(std::vector<bool>{false, true}))
        .law("fields", fields, seeds)
        .law("kernels", kernels, seeds)
        .run();
}
