// Tests for nimblecas.singular_green. References: mpmath 1.3 with 30 digits for the functions of Airy, the parabolic cylinder and
// Ferrers; closed forms in one and three dimensions; the panels of nimblecas.numerical_green between two circles.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.numerical_green;
import nimblecas.railway;
import nimblecas.singular_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

auto line(TestContext& t) -> void {
    t.expect(near(airy_green(1, -2), {-0.17524247847101908313, 0.096655811786944305991}) && near(airy_green(-2, 1), {-0.17524247847101908313, 0.096655811786944305991}), "Airy");
    t.expect(near(airy_green(150, 151), 1.9157932973468973676e-7), "Airy where one factor is above and one below the range of double");
    t.expect(near(oscillator_green({0.25, 0.5}, 1.5, -0.5), {0.07315307589255893752, -0.098996268079828261199}) && near(oscillator_green(-1.25, -2, 0.75), -0.94163312880248095486) && near(oscillator_green(0.25, 60, 60.5), 4.7591135197644041135e-9), "oscillator");
    t.expect(oscillator_green(-1.5, 0, 1) == kDomain && oscillator_green(std::numeric_limits<double>::quiet_NaN(), 0, 1) == kDomain && !airy_green(std::numeric_limits<double>::infinity(), 1), "eigenvalues and no numbers");
}

auto between_poles(TestContext& t) -> void {
    t.expect(near(legendre_green(0.75, 0, 0.5, -0.25), -0.68113212236847597913) && near(legendre_green({-0.5, 2.0}, 1.5, 0.5, -0.25), 0.029627322042499906652), "Ferrers");
    t.expect(legendre_green(2, 0, 0.1, 0.2) == kDomain && legendre_green(0.5, 0, 1.0, 0.2) == kDomain && legendre_green(0.5, -1, 0.5, 0.2) == kDomain && legendre_zero_green(1, 0) == kDomain, "refused");
    // Near an eigenvalue the resolvent is the projection over the distance, and then the generalized function.
    const double nu = 1e-6;
    t.expect(legendre_green(nu, 0, 0.3, -0.6).transform([&](Z g) { return std::abs(g + 0.5 / (nu * (nu + 1)) - (std::numbers::ln2 - 0.5 - (std::log(1.6) + std::log(1.3)) / 2)) < 1e-5; }) == true && legendre_zero_green(0.3, -0.6).transform([](double g) { return std::abs(g - (std::numbers::ln2 - 0.5 - (std::log(1.6) + std::log(1.3)) / 2)) < 1e-15; }) == true, "the zero mode taken out");
}

auto radial(TestContext& t) -> void {
    // Three dimensions, l = 0: sinh(k r<) exp(-k r>) / (k r s), and waves.
    t.expect(near(radial_green({.dimension = 3, .sigma = 4.0}, 0.5, 1.5), std::sinh(1.0) * std::exp(-3.0) / (2 * 0.75)) && near(radial_green({.dimension = 3, .sigma = -4.0}, 1.5, 0.5), std::sin(1.0) * std::exp(Z{0, 3.0}) / (2 * 0.75)), "outgoing");
    t.expect(near(radial_green({.dimension = 1, .sigma = 4.0}, 0.5, 1.5), std::cosh(1.0) * std::exp(-3.0) / 2), "even functions on the line");
    // Laplace: r^l s^-(l+n-2) / (2 l + n - 2), and the logarithm in the plane.
    t.expect(near(radial_green({.dimension = 3, .angular = 2.0}, 0.5, 2.0), 0.25 / 8.0 / 5) && near(radial_green({.dimension = 2}, 0.5, 2.0), -std::log(2.0)) && near(radial_green({.dimension = 2, .angular = 1.5}, 1.0, 4.0), 1.0 / 8 / 3), "powers");
    // In the disc of radius 2 with the value 0: (r^l / (2 l)) (s^-l - s^l / 4^l).
    t.expect(near(radial_green({.dimension = 2, .angular = 3.0, .outer = 2.0}, 0.5, 1.0), 0.125 / 6 * (1 - 1.0 / 64)) && near(radial_reflection({.dimension = 2, .angular = 3.0, .outer = 2.0}, 0.5, 1.0), -0.125 / 6 / 64), "disc");
    t.expect(near(radial_green({.dimension = 2, .outer = 2.0}, 0.5, 1.0), std::log(2.0)) && near(radial_green({.dimension = 2, .inner = 0.5}, 1.0, 3.0), std::log(2.0)), "logarithms with ends");
    t.expect(near(radial_green({.dimension = 2, .inner = 0.5}, 1.5, 3.0), std::log(3.0)) && near(radial_green({.dimension = 2, .inner = 0.5}, 3.0, 1.5), std::log(3.0)) && near(radial_green({.dimension = 1, .inner = 0.5}, 1.5, 3.0), 1.0), "bounded outside");
    // The slope in the source at the end of the disc: -G' s = the kernel of Poisson for one harmonic, (r / R)^l.
    t.expect(near(radial_green({.dimension = 2, .angular = 3.0, .outer = 2.0}, 0.5, 2.0, 1), -std::pow(0.25, 3) / 2), "Poisson");
    t.expect(radial_green({.dimension = 2, .outer = 2.0, .at_outer = {.value = 0.0, .slope = 1.0}}, 0.5, 1.0) == kDomain && radial_green({.dimension = 2, .outer = 2.0}, 0.5, 2.5) == kDomain && radial_green({.dimension = 0}, 1, 2) == kDomain && radial_green({.dimension = 2}, 1, 2, 2) == kDomain, "no Green function");
}

auto between_circles(TestContext& t) -> void {
    // -u'' - u'/r + (m^2/r^2 + sigma) u on (1, 3) with u' = u / 2 at 1 and u = 0 at 3; the other kernel is for delta(r - s).
    const Z sigma{-6.0, 0.5};
    const double m = 2;
    const NumericalProblem ring{.op = {[=](double r) { return m * m / (r * r) + sigma; }, [](double r) { return Z{-1 / r}; }, [](double) { return Z{-1.0}; }}, .from = 1, .to = 3, .points = {1, 3}, .conditions = {{.weights = {{-0.5, 1.0}, {}}}, {.weights = {{}, {1.0}}}}, .breaks = {}};
    const RadialProblem problem{.dimension = 2, .angular = m, .sigma = sigma, .inner = 1, .outer = 3, .at_inner = {.value = -0.5, .slope = 1.0}};
    for (const auto& [r, s] : {std::pair{1.4, 2.5}, std::pair{2.9, 1.1}, std::pair{2.0, 2.0}}) {
        const auto want = NumericalGreen::make(ring).and_then([&](const NumericalGreen& g) { return g.value(r, s); });
        t.with(want, "panels", [&](Z w) { t.expect(near(radial_green(problem, r, s), w / s, 1e-11), "the same by panels"); });
        const auto free = radial_green({.dimension = 2, .angular = m, .sigma = sigma}, r, s);
        t.expect(zip_results(free, radial_reflection(problem, r, s), radial_green(problem, r, s)).transform(unpacked([](Z a, Z b, Z c) { return std::abs(a + b - c) < 1e-14; })) == true, "free and reflected");
    }
    // An angular number far above the range of the functions in double: about (r< / r>)^l / (2 l) (r s)^0.
    t.expect(near(radial_green({.dimension = 2, .angular = 400.0, .sigma = 1.0}, 0.9, 1.0), std::pow(0.9, 400) / 800, 1e-3), "large angular numbers");
}

auto by_recurrence(TestContext& t) -> void {
    // The same as one by one with 512 bits, for real, complex and wave numbers, in the ring, the disc and outside.
    const double far = std::numeric_limits<double>::infinity();
    for (const Z sigma : {Z{}, Z{4.0}, Z{-9.0}, Z{-3.0, 2.0}, Z{50.0, -120.0}}) {
        for (const auto& [n, inner, outer] : {std::tuple{2, 1.0, 3.0}, std::tuple{3, 0.0, 3.0}, std::tuple{4, 1.0, far}, std::tuple{3, 1.0, 3.0}, std::tuple{2, 0.0, 3.0}}) {
            const RadialProblem p{.dimension = n, .sigma = sigma, .inner = inner, .outer = outer, .at_inner = {.value = 1.0, .slope = -0.5}, .at_outer = {.value = 0.3, .slope = 1.0}};
            t.with(radial_reflections(p, 1.4, 2.5, 60), "reflections", [&](const std::vector<Z>& all) {
                bool same = all.size() == 60;
                for (const std::size_t l : {0U, 1U, 7U, 59U}) {
                    RadialProblem one = p;
                    one.angular = static_cast<double>(l);
                    same = same && near(radial_reflection(one, 1.4, 2.5), all[l], 1e-11);
                }
                t.expect(same, "the same one by one");
            });
        }
    }
    // Carriers: (r / 3)^l in the disc, and sinh(k r) / r over its value at the end of a ball.
    t.expect(radial_carriers({.dimension = 2, .outer = 3.0}, 1.5, true, 5).transform([](const auto& v) { return std::abs(v[3] - 0.125) < 1e-14 && v[0] == 1.0; }) == true && radial_carriers({.dimension = 3, .sigma = 4.0, .outer = 3.0}, 1.5, true, 1).transform([](const auto& v) { return std::abs(v[0] - std::sinh(3.0) / 1.5 / (std::sinh(6.0) / 3)) < 1e-14; }) == true, "from outside");
    t.expect(radial_carriers({.dimension = 3, .sigma = -4.0, .inner = 1.0}, 2.0, false, 1).transform([](const auto& v) { return std::abs(v[0] - std::exp(Z{0, 2.0}) / 2.0) < 1e-14; }) == true && radial_carriers({.dimension = 2, .inner = 1.0, .outer = 3.0}, 2.0, false, 1).transform([](const auto& v) { return std::abs(v[0] - std::log(1.5) / std::log(3.0)) < 1e-14; }) == true, "from inside");
    t.expect(!radial_carriers({.dimension = 2, .inner = 1.0}, 2.0, true, 1) && !radial_reflections({.dimension = 2, .inner = 1.0}, 2.0, 3.0, 0) && !radial_reflections({.dimension = 2, .inner = 1.0}, 2.0, 0.5, 3), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.singular_green").test("line", line).test("between poles", between_poles).test("radial", radial).test("between circles", between_circles).test("by recurrence", by_recurrence).run(); }
