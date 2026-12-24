// Tests for nimblecas.analytic_continuation: values that follow from the definitions of the functions, and
// curves whose genus is known.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.complex_expressions;
import nimblecas.contour_integrals;
import nimblecas.analytic_continuation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;
using Places = std::vector<std::size_t>;
using std::numbers::pi;

auto f(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
auto near(C a, C b, double tolerance = 1e-12) -> bool { return std::abs(a - b) <= tolerance; }
auto turn(C centre, double radius, double start = 0.0, double turns = 1.0) -> Result<Contour> { return Contour::arc(centre, radius, start, 2 * pi * turns); }
auto genus_of(std::string_view p) -> int {
    return algebraic_monodromy(f(p), "z", "w").transform([](const AlgebraicMonodromy& m) { return m.genus.value_or(-2); }).value_or(-9);
}

auto paths(TestContext& t) -> void {
    t.with(turn(0.0, 2.0, 0.0, 3.0), "turn gives a value", [&](const auto& value) {
        const auto ln = continue_along(f("ln(z)"), "z", value);
        t.expect(ln && near(ln->start, std::log(2.0)) && near(ln->end, C{std::log(2.0), 6 * pi}) && ln->sheets == std::vector<int>{3}, "ln three times round 0");
    });
    t.with(turn(0.0, 4.0), "turn gives a value", [&](const auto& value) {
        const auto root = continue_along(f("sqrt(z)"), "z", value);
        t.expect(root && near(root->end, -2.0) && root->sheets == std::vector<int>{1}, "sqrt changes its sign");
    });
    t.with(turn(0.0, 2.0), "turn gives a value", [&](const auto& value) {
        const auto both = continue_along(f("sqrt(z^2 - 1)"), "z", value);
        t.expect(both && near(both->end, std::sqrt(3.0)), "round both points of sqrt(z^2 - 1)");
    });
    // Round z = 1 atanh gains -pi i, round -1 it gains pi i; atan at i likewise pi and -pi.
    t.with(turn(1.0, 1.0, pi), "turn gives a value", [&](const auto& value) {
        const auto atanh = continue_along(f("atanh(z)"), "z", value);
        t.expect(atanh && near(atanh->start, 0.0) && near(atanh->end, C{0.0, -pi}), "atanh round 1");
    });
    t.with(turn(1.0, 1.0, pi), "turn gives a value", [&](const auto& value) {
        const auto asin = continue_along(f("asin(z)"), "z", value);
        t.expect(asin && near(asin->end, pi), "asin round 1 is pi - asin");
    });
    t.with(turn(0.0, 1.0), "turn gives a value", [&](const auto& value) {
        const auto power = continue_along(f("z^i"), "z", value);
        t.expect(power && near(power->end, std::exp(-2 * pi)), "z^i");
    });
    // Large arguments and points on the cuts start with the value of eval_complex (from mpmath, 40 digits).
    const auto start = [&](std::string_view text, C from) {
        return Contour::line(from, from + C{1.0, 1.0}).and_then([&](const Contour& c) { return continue_along(f(text), "z", c); }).transform([](const Continuation& c) { return c.start; }).value_or(C{std::nan(""), 0.0});
    };
    t.expect(near(start("asin(z)", {1.0, 1e9}), {1e-9, 21.416413017506358}) && near(start("acos(z)", {-1e9, 1.0}), {pi - 1e-9, -21.416413017506358}) &&
                 near(start("asinh(z)", {-1e6, 2.0}), {-14.508657738526469, 2e-6}) && near(start("acosh(z)", {-1e9, 1.0}), {21.416413017506358, pi - 1e-9}), "large arguments");
    for (const auto& [name, from] : std::vector<std::pair<std::string, C>>{{"asin(z)", 2.0}, {"asin(z)", -2.0}, {"acos(z)", 2.0}, {"atanh(z)", 2.0}, {"atanh(z)", -2.0}, {"acosh(z)", -2.0}, {"atan(z)", {0.0, 2.0}}, {"atan(z)", {0.0, -2.0}}, {"asinh(z)", {0.0, 2.0}}, {"asinh(z)", {0.0, -2.0}}}) {
        t.expect(near(start(name, from), eval_complex(f(name), {{"z", from}}).value_or(0.0)), std::format("{} from the cut at {} {}", name, from.real(), from.imag()));
    }
    // 1/ln z has a pole at 1 on the first sheet only.
    t.expect_that(turn(0.0, 1.0, pi / 2, -0.5), [&](const auto& value) {
        return continue_along(f("1/ln(z)"), "z", value) == std::unexpected(MathError::domain_error);
    }, "a pole on the path");
    t.with(turn(0.0, 1.0, 0.1, 1.5), "turn gives a value", [&](const auto& value) {
        const auto second = continue_along(f("1/ln(z)"), "z", value);  // passes 1 with ln = 2 pi i
        t.expect(second && near(second->end, 1.0 / C{0.0, 0.1 + 3 * pi}), "no pole on the second sheet");
    });
    t.expect_that(zip_results(Contour::line(-1.0, 1.0), turn(0.0, 1.0)), [&](const auto& made) {
        const auto& [first, second] = made;
        return continue_along(f("ln(z)"), "z", first) == std::unexpected(MathError::domain_error) && continue_along(f("abs(z)"), "z", second) == std::unexpected(MathError::not_implemented) && continue_along(f("2^z"), "z", second) == std::unexpected(MathError::not_implemented);
    }, "refused");
}

auto cuts(TestContext& t) -> void {
    t.with(turn(0.0, 1.0), "turn gives a value", [&](const auto& value) {
        const auto ln = cut_crossings(f("ln(z)"), "z", value);
        t.expect(ln && ln->size() == 1 && near(ln->front().point, -1.0) && near(ln->front().jump, C{0.0, -2 * pi}), "ln");
    });
    t.with(turn(0.0, 2.0, 0.1), "turn gives a value", [&](const auto& value) {
        const auto root = cut_crossings(f("sqrt(z^2 - 1)"), "z", value);  // the cut [-1, 1] and the imaginary axis
        t.expect(root && root->size() == 2 && near(root->front().point, C{0.0, 2.0}) && near(root->front().jump, C{0.0, -2 * std::sqrt(5.0)}), "sqrt(z^2 - 1)");
    });
    // The inner logarithm jumps at -1/2 and the outer one, whose argument is then negative, at 1/2.
    t.with(turn(0.0, 0.5, 0.1), "turn gives a value", [&](const auto& value) {
        const auto nested = cut_crossings(f("ln(ln(z))"), "z", value);
        t.expect(nested && nested->size() == 2 && near(nested->front().point, -0.5) && near(nested->back().point, 0.5) && near(nested->back().jump, C{0.0, 2 * pi}), "ln(ln(z))");
    });
    // z^3 is real on six rays, which this line crosses near 0.
    const auto rays = Contour::line({0.01, -1.0}, {0.01, 1.0}).and_then([](const Contour& c) { return cut_crossings(f("ln(z^3 - 1)"), "z", c); });
    t.expect(rays && rays->size() == 3 && near(rays->at(1).point, 0.01) && near(rays->front().point, C{0.01, -0.01 * std::sqrt(3.0)}), "three crossings close together");
    t.with(turn(0.0, 1.0), "turn gives a value", [&](const auto& value) {
        const auto none = cut_crossings(f("sqrt(z)^2 + exp(z)"), "z", value);
        t.expect(none && none->empty(), "a jump that cancels");
    });
    t.with(turn(0.0, 1.0), "turn gives a value", [&](const auto& value) {
        const auto two = cut_crossings(f("ln(z) + ln(z - 1/2)"), "z", value);
        t.expect(two && two->size() == 1 && near(two->front().jump, C{0.0, -4 * pi}), "two cuts in one place");
    });
}

auto curves(TestContext& t) -> void {
    t.expect_that(turn(0.0, 1.0, 0.3), [&](const auto& value) { return root_permutation(f("w^2 - z"), "z", "w", value) == Places{1, 0}; }, "a square root");
    t.expect_that(turn(3.0, 1.0), [&](const auto& value) { return root_permutation(f("w^2 - z"), "z", "w", value) == Places{0, 1}; }, "no point inside");
    t.expect_that(turn(0.0, 1.0), [&](const auto& value) { return root_permutation(f("w^2 - z^2"), "z", "w", value) == Places{0, 1}; }, "two lines");
    t.with(Contour::arc(0.0, 1.0, 0.0, 2 * pi), "arc gives a value", [&](const auto& value) {
        const auto cube = continue_roots(f("w^3 - z"), "z", "w", value);
        t.expect(cube && std::ranges::all_of(std::views::zip(cube->start, cube->end), [](const auto& p) { return near(std::get<1>(p) / std::get<0>(p), std::polar(1.0, 2 * pi / 3)); }), "a cube root turns by a third");
    });
    t.expect_that(Contour::line(-1.0, 1.0), [&](const auto& value) { return !continue_roots(f("w^2 - z"), "z", "w", value); }, "roots that meet");
    t.expect(genus_of("w^2 - z") == 0 && genus_of("w^2 - z^3 + z") == 1 && genus_of("w^2 - z^5 + z + 1") == 2 && genus_of("w^2 - z^6 + 1") == 2, "hyperelliptic curves");
    t.expect(genus_of("w^4 + z^4 - 1") == 3 && genus_of("w^3 + z^3 - 1") == 1, "the curves of Fermat");
    t.expect(genus_of("w^3*z + z^3 + w") == 3, "Klein's quartic");
    t.expect(genus_of("w^2 - z^2*(z + 1)") == 0 && genus_of("w^5 - w - z") == 0, "rational curves");
    const auto split = algebraic_monodromy(f("w^2 - z^2"), "z", "w");
    t.expect(split && !split->connected && !split->genus && split->branch_points.empty(), "a curve of two parts");
    const auto quintic = algebraic_monodromy(f("w^5 - w - z"), "z", "w");
    t.expect(quintic && quintic->branch_points.size() == 4 && quintic->connected && std::ranges::all_of(quintic->branch_points, [](const BranchLoop& l) {
                 return near(std::pow(l.point, 4), 256.0 / 3125, 1e-10) && std::ranges::count_if(std::views::enumerate(l.permutation), [](const auto& e) { return std::cmp_not_equal(std::get<0>(e), std::get<1>(e)); }) == 2;
             }), "four transpositions of w^5 - w = z");
    t.expect(algebraic_monodromy(f("(w - z)^2"), "z", "w") == std::unexpected(MathError::domain_error) &&
                 algebraic_monodromy(f("z^2 + 1"), "z", "w") == std::unexpected(MathError::domain_error) &&
                 algebraic_monodromy(f("w^2 - sin(z)"), "z", "w") == std::unexpected(MathError::domain_error), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.analytic_continuation").test("paths", paths).test("cuts", cuts).test("curves", curves).run(); }
