// Tests for nimblecas.zeta_functions. Reference values are from mpmath with 30 digits, and for complex a from a
// separate Euler-Maclaurin sum there.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.diophantine;
import nimblecas.zeta_functions;
import nimblecas.testing;

using namespace nimblecas;
using diophantine::DirichletCharacter;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
// chi(g^j) = exp(2 pi i m j / (p - 1)) for the primitive root g of the prime p.
auto generated(std::uint64_t p, std::uint64_t g, std::uint64_t m) -> DirichletCharacter {
    DirichletCharacter chi{p, p - 1, std::vector<std::optional<std::uint64_t>>(static_cast<std::size_t>(p))};
    std::uint64_t v = 1;
    for (std::uint64_t j = 0; j + 1 < p; ++j) {
        chi.exponents.at(static_cast<std::size_t>(v)) = j * m % (p - 1);
        v = v * g % p;
    }
    return chi;
}
// The Jacobi symbol (a / f) for the product f of the odd primes.
auto symbol(std::uint64_t f) -> DirichletCharacter {
    DirichletCharacter chi{f, 2, std::vector<std::optional<std::uint64_t>>(static_cast<std::size_t>(f))};
    for (const auto& [index, e] : chi.exponents | std::views::enumerate) {
        const auto a = static_cast<std::uint64_t>(index);
        int sign = 1;
        std::uint64_t rest = f;
        for (std::uint64_t p = 3; rest > 1; p += 2) {
            for (; rest % p == 0; rest /= p) {
                // a is a square modulo p, or not, or 0.
                const bool square = std::ranges::any_of(std::views::iota(std::uint64_t{1}, p), [&](std::uint64_t b) { return b * b % p == a % p; });
                sign = a % p == 0 ? 0 : square ? sign : -sign;
            }
        }
        if (sign != 0) {
            e = sign > 0 ? 0 : 1;
        }
    }
    return chi;
}
auto hurwitz(TestContext& t) -> void {
    near(t, complex_hurwitz_zeta({2.0, 0.0}, {0.25, 0.0}), {17.19732915450711074, 0.0}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({-1.5, 0.0}, {1.75, 0.0}), {-0.6285850279056158629, 0.0}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({0.5, 14.125}, {1.0, 0.0}), {0.001241729185213751035, -0.007606731335613055511}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({3.0, 1.0}, {-2.5, 0.5}), {19.62543929020503653, -20.44031216951576512}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({0.5, -40.0}, {2.0, 7.0}), {-2.105027879023446625e-20, 7.635238404179344688e-20}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({-20.0, 0.0}, {0.75, 0.0}), {-84.21265834784321669, 0.0}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({30.0, 0.0}, {3.5, 0.0}), {4.766395617666825643e-17, 0.0}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({1.0000000009313226, 0.0}, {0.5, 0.0}), {1073741825.963510027, 0.0}, "complex_hurwitz_zeta");
    near(t, complex_hurwitz_zeta({-3.0, 14.0625}, {0.0625, 0.0}), {-14.76039655266617362, -6.724348099469189074}, "complex_hurwitz_zeta");
}
auto polylogarithms(TestContext& t) -> void {
    near(t, polylog_of_order({2.5, 0.0}, {0.75, 0.0}), {0.8949966202588642979, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({2.5, 0.0}, {2.0, 0.0}), {2.789660332382777144, -1.363803700539352794}, "polylog_of_order");
    near(t, polylog_of_order({2.0, 0.0}, {2.0, 0.0}), {2.467401100272339655, -2.177586090303602131}, "polylog_of_order");
    near(t, polylog_of_order({0.5, 0.0}, {-30.0, 0.0}), {-1.993151729379675133, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({1.0, 1.0}, {0.5, 0.75}), {0.3267027951675639639, 1.331942225621305815}, "polylog_of_order");
    near(t, polylog_of_order({-2.5, 3.0}, {-4.0, -0.5}), {2.904278226525065104, 2.654426340596117156}, "polylog_of_order");
    near(t, polylog_of_order({3.0, 0.0}, {0.0, 1.0}), {-0.1126928346712119643, 0.9689461462593693805}, "polylog_of_order");
    near(t, polylog_of_order({1.0, 0.0}, {3.0, 1.0}), {-0.8047189562170501873, 2.677945044588987122}, "polylog_of_order");
    near(t, polylog_of_order({-3.0, 0.0}, {2.5, 0.0}), {8.518518518518518519, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({0.0, 0.0}, {3.0, 0.0}), {-1.5, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({35.0, 0.0}, {0.984375, 0.0}), {0.9843750000282014602, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({1.5, 0.0}, {1.0, 0.0}), {2.612375348685488343, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({0.5, 2.0}, {1000000.0, 0.0}), {0.1620725654486545045, 10.45456604685474061}, "polylog_of_order");
    near(t, polylog_of_order({2.0, 0.0}, {0.9999999999990905, 0.0}), {1.644934066822100394, 0.0}, "polylog_of_order");
    near(t, polylog_of_order({40.0, 0.0}, {-1.0, 0.0}), {-0.9999999999990905054, 0.0}, "polylog_of_order");
    near(t, periodic_zeta(0.375, {2.0, 0.0}), {-0.6682544646570919898, 0.5238893539615938492}, "periodic_zeta");
    near(t, periodic_zeta(-1.25, {0.5, 3.0}), {0.2109473061334381039, -0.6720001541481872045}, "periodic_zeta");
    near(t, periodic_zeta(0.5, {1.0, 0.0}), {-0.6931471805599453094, 0.0}, "periodic_zeta");
    near(t, periodic_zeta(3, {2.5, 0.0}), {1.34148725725091718, 0.0}, "periodic_zeta");
    near(t, periodic_zeta(0.125, {-1.0, 0.0}), {-1.707106781186547524, 0.0}, "periodic_zeta");
    near(t, periodic_zeta(0.0625, {33.0, 0.0}), {0.9238795325936048885, 0.3826834324474080014}, "periodic_zeta");
}
auto large_orders(TestContext& t) -> void {
    near(t, complex_hurwitz_zeta(400.0, 1.0), 1.0, "zeta(400)");
    near(t, polylog_of_order(20.0, 5.0), {5.00002387831471762, -2.182054400942151422e-13}, "Li_20");
    near(t, polylog_of_order(45.0, -30.0), -29.99999999997442047, "Li_45");
    near(t, polylog_of_order(18.0, -1.0), -0.9999961878696101135, "Li_18(-1)");
    near(t, polylog_of_order(24.5, {1.01, 0.25}), {1.010000040361542366, 0.2500000212856922711}, "Li_24.5");
}
// By the formula of Abel and Plana with the exponential integral, and by its integral along a turned ray.
auto lerch(TestContext& t) -> void {
    near(t, complex_lerch_phi({1.5, 0.5}, 2.0, 1.5), {0.534915986352150068, 0.4628749866182425028}, "complex_lerch_phi");
    near(t, complex_lerch_phi(-3.0, {0.5, 2.0}, 0.25), {-3.149871331144848787, 0.148229730812470505}, "complex_lerch_phi");
    near(t, complex_lerch_phi({-2.0, 1.0}, {-2.5, 1.0}, {0.75, -0.5}), {-0.01039325824581843721, -0.06713765576730259199}, "complex_lerch_phi");
    near(t, complex_lerch_phi({0.75, 0.25}, 1.5, -1.25), {-1.123228497909557731, 7.626846122299244742}, "complex_lerch_phi");
    near(t, complex_lerch_phi(-1.0, 1.0, 0.5), {1.570796326794896619, 0.0}, "complex_lerch_phi");
    near(t, complex_lerch_phi({20.0, 5.0}, 2.5, 1.25), {-0.01958288132757100647, 0.2687181104573497673}, "complex_lerch_phi");
    near(t, complex_lerch_phi(-1.0, 1.0, 0.5), std::numbers::pi / 2.0, "4 arctan(1) / 2");
    near(t, complex_lerch_phi(2.0, 1.0, 1.0), {0.0, -std::numbers::pi / 2.0}, "on the cut, from below");
    near(t, complex_lerch_phi({2.0, 1e-300}, 1.0, 1.0), {0.0, std::numbers::pi / 2.0}, "above the cut");
    near(t, complex_lerch_phi(-5.0, 0.0, 2.0), 1.0 / 6.0, "1 / (1 - z)");
    near(t, complex_lerch_phi(1.0, 3.0, 2.0), complex_hurwitz_zeta(3.0, 2.0).value_or(0.0), "z = 1");
    near(t, complex_lerch_phi(1e20, {0.0, 0.0}, 1.5), -1e-20, "a large z");
    const auto domain = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    t.expect(complex_lerch_phi(0.5, 2.0, -3.0) == domain && complex_lerch_phi(1.0, 0.5, 2.0) == domain && complex_lerch_phi({0.0, std::nan("")}, 2.0, 1.0) == domain, "no value");
    t.expect(complex_lerch_phi(-1.0, 300.0, 1.0) == large && complex_lerch_phi(-1.0, 2.0, {0.0, 2000.0}) == large && complex_lerch_phi(-1.0, 2.0, -5000.5) == large, "large arguments");
}
auto characters(TestContext& t) -> void {
    near(t, dirichlet_l({1.0, 0.0}, generated(5, 2, 1)), {0.8648062659772099672, 0.2041530661383851462}, "dirichlet_l");
    near(t, dirichlet_l({0.5, 6.25}, generated(7, 3, 2)), {3.012128298864331915, 1.138663424767307114}, "dirichlet_l");
    near(t, dirichlet_l({-2.5, 0.0}, generated(11, 2, 3)), {5.426034680895412033, -7.935483926402943693}, "dirichlet_l");
    near(t, dirichlet_l({-1.0, 0.0}, generated(5, 2, 1)), {0.0, 0.0}, "dirichlet_l");
    near(t, dirichlet_l({4.0, 0.0}, generated(13, 2, 11)), {1.049503171674963352, -0.04391687781063347384}, "dirichlet_l");
    near(t, dirichlet_l({1.0, 0.0}, symbol(3)), {0.6045997880780726169, 0.0}, "dirichlet_l");
    near(t, dirichlet_l({0.5, 0.0}, symbol(15)), {1.847029343067510823, 0.0}, "dirichlet_l");
    near(t, dirichlet_l({0.0, 0.0}, symbol(21)), {0.0, 0.0}, "dirichlet_l");
    near(t, dirichlet_l({-1.5, 20.0}, symbol(3)), {56.57713509765782927, -63.94325051865674389}, "dirichlet_l");
    near(t, dirichlet_l({2.0, 0.0}, symbol(9)), {1.462163614976201277, 0.0}, "dirichlet_l");
    near(t, dirichlet_l({12.0, 0.0}, symbol(45)), {0.9997559188931407661, 0.0}, "dirichlet_l");
}
auto special_values(TestContext& t) -> void {
    const double pi = std::numbers::pi;
    near(t, complex_hurwitz_zeta(2.0, 1.0), pi * pi / 6.0, "zeta(2)");
    t.expect(complex_hurwitz_zeta(-4.0, 1.0) == Complex{} && complex_hurwitz_zeta(0.0, 0.5) == Complex{} && complex_hurwitz_zeta(0.0, 0.25) == Complex{0.25} && complex_hurwitz_zeta(-6.0, 0.5) == Complex{}, "exact zeros");
    t.expect(polylog_of_order(2.5, 0.0) == Complex{} && polylog_of_order(2.0, 0.75).transform([](Complex v) { return v.imag() == 0.0; }).value_or(false), "polylogarithms that are real");
    near(t, dirichlet_l(1.0, symbol(3)), pi / std::sqrt(27.0), "L(1) modulo 3", 1e-15);
    // The trivial zeros, and at 0 the factor of a prime that the primitive character does not have.
    t.expect(dirichlet_l(-1.0, symbol(3)) == Complex{} && dirichlet_l(-2.0, symbol(21)) == Complex{} && dirichlet_l(0.0, symbol(21)) == Complex{} && dirichlet_l(0.0, symbol(9)) == Complex{}, "zeros of L");
    near(t, dirichlet_l(-1.0, diophantine::dirichlet_character(1, 0).value_or(DirichletCharacter{})), -1.0 / 12.0, "modulus 1");
}
auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(complex_hurwitz_zeta(1.0, 0.5) == domain && complex_hurwitz_zeta(2.0, -3.0) == domain && complex_hurwitz_zeta(nan, 0.5) == domain, "zeta(s, a)");
    t.expect(polylog_of_order(1.0, 1.0) == domain && polylog_of_order(2.0, nan) == domain && periodic_zeta(2.0, 0.5) == domain && periodic_zeta(nan, 2.0) == domain, "Li_s and F");
    t.expect(dirichlet_l(1.0, symbol(9)) == domain && dirichlet_l(2.0, DirichletCharacter{}) == domain && dirichlet_l(2.0, DirichletCharacter{2, 1, {std::nullopt, 3}}) == domain, "L");
    t.expect(complex_hurwitz_zeta(-100.0, 1.25) == large && complex_hurwitz_zeta(1e4, 0.5) == large && polylog_of_order(60.5, 2.0) == large && polylog_of_order(301.0, 2.0) == large && dirichlet_l(990.0, symbol(45)) == large, "large arguments");
    t.expect(complex_hurwitz_zeta(900.0, 1e-3) == std::unexpected(MathError::overflow), "overflow");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.zeta_functions").test("zeta(s, a)", hurwitz).test("polylogarithms", polylogarithms).test("large orders", large_orders).test("Lerch", lerch).test("characters", characters).test("special values", special_values).test("refusals", refusals).run();
}
