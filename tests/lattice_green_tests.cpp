// Tests for nimblecas.lattice_green. References: mpmath 1.3 by integrals of functions of Bessel in time and by one integral over the zone, the formulas of Joyce and
// Watson, closed forms for the chain, and Economou, Green's Functions in Quantum Physics, chapter 5.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.lattice_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using Cell = std::vector<int>;
using enum LatticeKind;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;

auto near(const Result<Z>& got, Z want, double error = 1e-13) -> bool {
    return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(0.01, std::abs(want)); }) == true;
}
auto value(const LatticeValue& v) -> Z { return v.value; }
auto at(LatticeKind kind, Z energy, const Cell& n, double amplitude = 1.0, double site = 0.0) -> Result<Z> {
    return nearest_neighbours(kind, amplitude, site).and_then([&](const TightBinding& l) { return lattice_green(l, energy, n); }).transform(value);
}
auto pair(int d, Z energy, const Cell& n, bool same, double amplitude = 1.0) -> Result<Z> { return bipartite_green(d, amplitude, energy, n, same).transform(value); }

auto one_dimension(TestContext& t) -> void {
    // exp(-i k |n|) / (2 i sin k) for E = 2 cos k, whose velocity is -2 sin k, and x^|n| / sqrt(E^2 - 4) outside with x = (E - sqrt(E^2 - 4)) / 2.
    const double k = 1.1;
    const Z wave = std::polar(1.0, -3 * k) / Z{0, 2 * std::sin(k)};
    t.expect(near(at(chain, 2 * std::cos(k), {3}), wave) && near(at(chain, 2 * std::cos(k), {-3}), wave), "waves");
    t.expect(near(at(chain, 2.5, {2}), 0.25 / 1.5) && near(at(chain, -2.5, {1}), 0.5 / 1.5), "outside");
    t.expect(near(at(chain, 1, {40}), std::polar(1.0, -40 * kPi / 3) / Z{0, std::sqrt(3.0)}, 1e-11), "far away");
    // A negative amplitude and a shift: the Laplacian -u(n-1) + 2 u(n) - u(n+1), whose energy is 3 above the middle.
    t.expect(near(at(chain, 5, {1}, -1, 2), -(3 - std::sqrt(5.0)) / 2 / std::sqrt(5.0)) && near(onsite_green(chain, -1, 2, 5), 1 / std::sqrt(5.0)), "Laplacian");
    t.expect(near(onsite_green(chain, 1, 0, 1), Z{0, -1 / std::sqrt(3.0)}) && near(onsite_green(chain, 1, 0, -1), Z{0, -1 / std::sqrt(3.0)}) && onsite_green(chain, 1, 0, 2) == kDomain, "closed form");
}

auto planes(TestContext& t) -> void {
    t.expect(near(at(square, 5, {0, 0}), 0.254049840024265) && near(onsite_green(square, 1, 0, 5), 0.254049840024265) && near(onsite_green(square, 1, 0, -5), -0.254049840024265), "above the band");
    const Z inside{0.254049840004, -0.445825794977};
    t.expect(near(at(square, 1, {0, 0}), inside, 1e-9) && near(onsite_green(square, 1, 0, 1), inside, 1e-9), "inside");
    t.expect(near(at(square, 1, {1, 2}), {0.067465720897, 0.163707067557}, 1e-9) && near(at(square, -3, {2, 0}), {0.138742189043, -0.053894197528}, 1e-9), "other sites");
    t.expect(near(at(triangular, {1, 0.5}, {0, 0}), {0.158242949224248, -0.266668690726223}), "triangular");
    t.expect(near(at(triangular, {1, 0.5}, {1, 2}), {0.0600571039975419, -0.00492611365574011}) && near(at(triangular, {1, -0.5}, {-1, -2}), {0.0600571039975419, 0.00492611365574011}), "triangular, other sites");
    // Next to the edge the closed form keeps its digits: K(m) goes like log(4 / sqrt(1 - m)), with 1 - m = 5e-10.
    t.expect(near(onsite_green(square, 1, 0, 4 + 1e-9), std::log(4 / std::sqrt(5e-10)) / (2 * kPi), 1e-7) && onsite_green(square, 1, 0, 4) == kDomain && onsite_green(square, 1, 0, 0) == kDomain, "van Hove");
}

auto space(TestContext& t) -> void {
    t.expect(near(at(cubic, 7, {0, 0, 0}), 0.170523806948531) && near(onsite_green(cubic, 1, 0, 7), 0.170523806948531), "simple cubic");
    t.expect(near(onsite_green(cubic, 1, 0, 6), 0.252731009858663) && near(onsite_green(cubic, -1, 6, 0), -0.252731009858663), "the integral of Watson");
    t.expect(near(at(cubic, {1, 0.5}, {0, 0, 0}), {0.0938374507372397, -0.395719519266923}, 1e-9) && near(at(cubic, {1, 0.5}, {1, 0, 2}), {0.0177570688335039, 0.0110744581713626}, 1e-9), "complex energies");
    t.expect(near(at(body_centered, 9, {0, 0, 0}), 0.129724234901011) && near(onsite_green(body_centered, 1, 0, 9), 0.129724234901011), "body centered");
    t.expect(near(onsite_green(body_centered, 1, 0, {2, 1.5}), at(body_centered, {2, 1.5}, {0, 0, 0}).value_or(0.0), 1e-9), "body centered, two ways");
    t.expect(near(at(face_centered, {1, 3}, {1, 0, 1}), {0.0059651959238377576, 0.00956842236801395}, 1e-11), "face centered");
    t.expect(onsite_green(face_centered, 1, 0, 20) == std::unexpected(MathError::not_implemented) && onsite_green(cubic, 1, 0, 1) == std::unexpected(MathError::not_implemented), "no closed form");
}

auto two_sites(TestContext& t) -> void {
    // The row of (E - H) G = 1 for a site A of the honeycomb lattice, which has 3 neighbours alike, and of that of diamond with 4.
    for (const Z energy : {Z{0.7, 0.6}, Z{-0.7, 0.6}, Z{4.5, 0}, Z{-4.5, 0}}) {
        for (const int d : {2, 3}) {
            const Cell origin(static_cast<std::size_t>(d));
            const auto rest = pair(d, energy, origin, true).and_then([&](Z g) { return pair(d, energy, origin, false).transform([&](Z b) { return energy * g - (d + 1.0) * b; }); });
            t.expect(near(rest, 1.0, 1e-9), std::format("neighbours in {} dimensions at {} {}", d, energy.real(), energy.imag()));
        }
    }
    // The chain with a double cell: A(n) is the site 2 n and B(n) the site 2 n + 1, so that B(0) and A(2) are 3 apart.
    t.expect(near(pair(1, 0.6, {2}, true), at(chain, 0.6, {4}).value_or(0.0), 1e-9) && near(pair(1, -0.6, {2}, false), at(chain, -0.6, {3}).value_or(0.0), 1e-9), "the chain in two ways");
    t.expect(near(pair(2, -0.75, {0, 0}, true).transform([](Z g) { return Z{g.imag()}; }), pair(2, 0.75, {0, 0}, true).value_or(0.0).imag(), 1e-9), "graphene is even");
    t.expect(pair(1, 1.0, {0}, true, 2.3e-308) == std::unexpected(MathError::overflow), "a tiny amplitude");
}

auto recursion(TestContext& t) -> void {
    // The end of a half chain: a = 0, b = 1, G = (E - sqrt(E^2 - 4)) / 2.
    const RecursionChain half{.site = {0, 0, 0}, .coupling = {1, 1}};
    t.expect(near(recursion_green(half, 2.5, true), 0.5) && near(recursion_green(half, 1, true), {0.5, -std::sqrt(3.0) / 2}) && near(recursion_green(half, {1, -1e-300}, true), {0.5, std::sqrt(3.0) / 2}), "without end");
    // Three sites: G = (E^2 - 1) / (E^3 - 2 E), and at E = 1, a level of the last two, it is 0.
    t.expect(near(recursion_green(half, 3), 8.0 / 21) && recursion_green(half, 1) == Z{} && recursion_green(half, 0) == kDomain, "three sites");
    const ApplyMatrix apply = [](std::span<const double> v) { return std::vector<double>{2 * v[0] - v[1], -v[0] + 2 * v[1] - v[2], -v[1] + 2 * v[2]}; };
    t.with(recursion_chain(apply, {2, 0, 0}, 10), "a chain", [&](const RecursionChain& c) { t.expect(c.site.size() == 3 && c.coupling.size() == 2 && std::abs(c.site[1] - 2) < 1e-14 && std::abs(c.coupling[0] - 1) < 1e-14 && near(recursion_green(c, 5), 8.0 / 21), "it ends by itself"); });
    t.with(recursion_chain(apply, {1, 0, 1}, 10), "a symmetric start", [&](const RecursionChain& c) { t.expect(c.site.size() == 2 && std::abs(c.coupling[0] - std::sqrt(2.0)) < 1e-14, "a smaller space"); });
    t.expect(recursion_chain(apply, {0, 0, 0}, 3).transform([](const RecursionChain&) { return true; }) == kDomain, "a start of 0");
    t.expect(!recursion_chain([](std::span<const double>) { return std::vector<double>{1}; }, {1, 0}, 3) && !recursion_chain(apply, {1, 0, 0}, 0) && recursion_green({}, 1) == kDomain, "refused");
}

auto any_lattice(TestContext& t) -> void {
    // Two amplitudes on a line, one of them complex: e(k) = 0.5 + 2 cos k + 2 Re((0.3 + 0.4 i) exp(-2 i k)).
    const TightBinding line{.dimension = 1, .site = 0.5, .hoppings = {{.to = {1}}, {.to = {2}, .amplitude = {0.3, 0.4}}}};
    t.expect(lattice_energy(line, std::array{0.7}).transform([](double e) { return std::abs(e - (0.5 + 2 * std::cos(0.7) + 0.6 * std::cos(1.4) + 0.8 * std::sin(1.4))) < 1e-14; }) == true, "energy");
    // (E - H) G = delta at the origin.
    const Z energy{0.4, 0.3};
    const auto g = [&](int n) { return lattice_green(line, energy, Cell{n}).transform(value).value_or(0.0); };
    const auto rest = [&](int n) { return (energy - 0.5) * g(n) - g(n - 1) - g(n + 1) - Z{0.3, 0.4} * g(n - 2) - Z{0.3, -0.4} * g(n + 2); };
    t.expect(std::abs(rest(0) - 1.0) < 1e-11 && std::abs(rest(1)) < 1e-11 && std::abs(rest(-3)) < 1e-11, "the equation");
    const auto layer = nearest_neighbours(square, 1).value_or(TightBinding{});
    t.expect(lattice_density_of_states(layer, 1).transform([](double d) { return std::abs(d - 0.445825794977 / kPi) < 1e-9; }) == true && lattice_density_of_states(layer, 5).transform([](double d) { return d < 1e-12; }) == true, "density of states");
    const auto refuses = [](const TightBinding& l) { return !lattice_green(l, 1, Cell{1}); };
    t.expect(refuses(layer) && refuses({.dimension = 1, .hoppings = {{.to = {0}}}}) && refuses({.dimension = 1, .hoppings = {{.to = {1}}, {.to = {-1}}}}) && refuses({.dimension = 4, .hoppings = {}}) && !nearest_neighbours(square, 0), "refused");
    t.expect(lattice_green(layer, 0, Cell{0, 0}).transform(value) == std::unexpected(MathError::not_converged), "the middle of the band");
    t.expect(lattice_green(layer, 1, Cell{5000, 0}).transform(value) == std::unexpected(MathError::not_converged), "too far away");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.lattice_green").test("one dimension", one_dimension).test("planes", planes).test("space", space).test("two sites", two_sites).test("recursion", recursion).test("any lattice", any_lattice).run();
}
