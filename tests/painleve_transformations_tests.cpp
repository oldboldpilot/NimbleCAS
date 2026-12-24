// Tests for nimblecas.painleve_transformations. The solutions with a closed form are those of DLMF 32.8. For the others the
// solver of nimblecas.painleve carries a point and its image to another z, where the image of the one has to be the other.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.painleve;
import nimblecas.painleve_transformations;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance * std::abs(b); }
auto at(PainleveEquation e, double z, double w, double slope) -> PainleveState { return {e, {z, w, slope}}; }
auto is(int number, double alpha, double beta, double gamma, double delta) {
    return [=](const PainleveState& s) {
        const auto& e = s.equation;
        const auto same = [](double a, double b) { return std::abs(a - b) <= 4e-16 * std::abs(b); };
        return e.number == number && same(e.alpha, alpha) && same(e.beta, beta) && same(e.gamma, gamma) && same(e.delta, delta);
    };
}
auto has(double value, double slope, double tolerance = 4e-16) {
    return [=](const PainleveState& s) { return close(s.point.value, value, tolerance) && close(s.point.derivative, slope, tolerance); };
}

auto closed_forms(TestContext& t) -> void {
    // II: 0 -> -1/z -> 1/z - 3z^2 / (z^3 + 4), here at z = 2: 1/2 - 1 = -1/2 with the derivative -1/4 - (6z (z^3 + 4) - 9 z^4) / (z^3 + 4)^2 = -1/4.
    t.expect_that(painleve_backlund(at({2}, 2.0, 0.0, 0.0), 0), has(-0.5, 0.25), "alpha = 1");
    t.expect_that(painleve_backlund(at({2}, 2.0, 0.0, 0.0), 0), is(2, 1.0, 0.0, 0.0, 0.0), "the parameter 1");
    t.expect_that(painleve_backlund(at({2, 1.0}, 2.0, -0.5, 0.25), 0), has(-0.5, -0.25), "alpha = 2");
    t.expect_that(painleve_backlund(at({2, 2.0}, 2.0, -0.5, -0.25), 1), has(-0.5, 0.25), "alpha = 2 and back");
    // III: (z + k) / (z + k + 1) for (2k + 3, 1 - 2k, 1, -1) (32.8.13). For k = 1 at z = 1: 2/3 and 1/9.
    t.expect_that(painleve_backlund(at({3, 5.0, -1.0, 1.0, -1.0}, 1.0, 2.0 / 3.0, 1.0 / 9.0), 3), is(3, 3.0, -3.0, 1.0, -1.0), "(alpha, beta) - (2, 2)");
    // IV: -2z for (0, -2) -> w_1^+ = (w' - w^2 - 2zw - 2) / (2w) = 1/z with alpha = 2.
    t.expect_that(painleve_backlund(at({4, 0.0, -2.0}, 0.5, -1.0, -2.0), 0), is(4, 2.0, -2.0, 0.0, 0.0), "the parameters of 1 / z");
    t.expect_that(painleve_backlund(at({4, 0.0, -2.0}, 0.5, -1.0, -2.0), 0), has(2.0, -4.0), "1 / z");
    // V: k z + mu for (1/2, -mu^2 / 2, k (2 - mu), -k^2 / 2) with k = 1, mu = 3 at z = 2, and its inverse.
    t.expect_that(painleve_symmetry(at({5, 0.5, -4.5, -1.0, -0.5}, 2.0, 5.0, 1.0), PainleveSymmetry::inverted), has(0.2, -0.04), "1 / w of V");
    t.expect_that(painleve_symmetry(at({5, 0.5, -4.5, -1.0, -0.5}, 2.0, 5.0, 1.0), PainleveSymmetry::inverted), is(5, 4.5, -0.5, 1.0, -0.5), "the parameters of 1 / w");
    // VI: k z for (mu, -mu k^2, 1/2, 1/2 - mu (k - 1)^2) with k = 2, mu = 1 at z = 3: at 1/3 the constant 2.
    t.expect_that(painleve_symmetry(at({6, 1.0, -4.0, 0.5, -0.5}, 3.0, 6.0, 2.0), PainleveSymmetry::reciprocal), has(2.0, 0.0), "w / z at 1 / z");
    t.expect_that(painleve_symmetry(at({6, 1.0, -4.0, 0.5, -0.5}, 3.0, 6.0, 2.0), PainleveSymmetry::complementary), has(-5.0, 2.0), "1 - w at 1 - z");
}

// Whether the map takes the solution through `start` to a solution.
template <class Map>
auto connects(const PainleveState& start, double z, Map map) -> Result<bool> {
    const auto end = painleve(start.equation, start.point, z).transform([&](const PainlevePath& p) { return PainleveState{start.equation, p.end}; });
    return zip_results(map(start), end.and_then(map)).and_then([](const auto& v) {
        const auto& [first, last] = v;
        return painleve(first.equation, first.point, last.point.z).transform([&](const PainlevePath& p) {
            return close(p.end.value, last.point.value, 1e-11) && close(p.end.derivative, last.point.derivative, 1e-10) && first.equation.alpha == last.equation.alpha && first.equation.beta == last.equation.beta;
        });
    });
}
auto holds(const Result<bool>& r) -> bool { return r == true; }

auto along_a_solution(TestContext& t) -> void {
    const std::array states{at({2, 0.75}, 0.5, 0.25, -0.5), at({3, 0.5, -1.25, 1.0, -1.0}, 1.0, 1.5, 0.25), at({4, 0.25, -1.5}, 0.5, 1.25, -0.75), at({5, 1.5, -0.75, 0.5, -0.5}, 1.0, 2.5, 0.5),
                            at({6, 0.75, -1.25, 0.5, -0.25}, 0.5, 1.75, 0.5)};
    for (const PainleveState& s : states) {
        const double z = s.point.z + 0.125;
        for (const int i : std::views::iota(0, painleve_backlund_count(s.equation.number))) {
            t.expect(holds(connects(s, z, [i](const PainleveState& x) { return painleve_backlund(x, i); })), std::format("equation {}, index {}", s.equation.number, i));
        }
        for (const auto symmetry : {PainleveSymmetry::negated, PainleveSymmetry::inverted, PainleveSymmetry::reflected, PainleveSymmetry::reciprocal, PainleveSymmetry::complementary}) {
            const auto r = connects(s, z, [symmetry](const PainleveState& x) { return painleve_symmetry(x, symmetry); });
            const bool exists = painleve_symmetry(s, symmetry).has_value();
            t.expect(exists ? holds(r) : !r, std::format("equation {}, symmetry {}", s.equation.number, static_cast<int>(symmetry)));
        }
    }
}

auto refusals(TestContext& t) -> void {
    const auto domain = MathError::domain_error;
    const PainleveState two = at({2, 0.75}, 0.5, 0.25, -0.5);
    t.expect_error(painleve_backlund(two, 2), domain, "no index 2");
    t.expect_error(painleve_backlund(two, -1), domain, "no index -1");
    t.expect_error(painleve_backlund(at({1}, 0.5, 0.25, -0.5), 0), domain, "the first equation");
    t.expect_error(painleve_symmetry(two, PainleveSymmetry::inverted), domain, "1 / w of II");
    t.expect_error(painleve_symmetry(two, static_cast<PainleveSymmetry>(12)), domain, "no symmetry");
    t.expect_error(painleve_backlund(at({3, 1.0, 1.0, 2.0, -1.0}, 1.0, 1.0, 1.0), 0), domain, "gamma = 2 in III");
    t.expect_error(painleve_backlund(at({4, 1.0, 1.0}, 1.0, 1.0, 1.0), 0), domain, "beta > 0 in IV");
    t.expect_error(painleve_backlund(at({5, 1.0, -1.0, 1.0, 1.0}, 1.0, 2.0, 1.0), 0), domain, "delta = 1 in V");
    t.expect_error(painleve_backlund(at({6, 1.0, -1.0, 1.0, 1.0}, 0.5, 2.0, 1.0), 0), domain, "delta = 1 in VI");
    t.expect_error(painleve_backlund(at({6, 1.0, -1.0, 1.0, 0.25}, 0.5, 0.5, 1.0), 0), domain, "w = z in VI");
    // w = 0 at z = 0 for alpha = 0 with w' = 0: 2 w^2 + 2 w' + z = 0, the pole of -1 / z.
    t.expect_error(painleve_backlund(at({2}, 0.0, 0.0, 0.0), 0), domain, "a pole of the image");
    t.expect(painleve_backlund_count(1) == 0 && painleve_backlund_count(6) == 16, "the number of transformations");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.painleve_transformations").test("closed forms", closed_forms).test("along a solution", along_a_solution).test("refusals", refusals).run();
}
