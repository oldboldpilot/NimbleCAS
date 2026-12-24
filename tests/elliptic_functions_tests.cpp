// Tests for nimblecas.elliptic_functions. Reference values: mpmath 1.3 with 40 digits, for the
// functions of Weierstrass from the Fourier series and products of DLMF 23.8; closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.elliptic_functions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}
template <class T, class F>
auto part(const Result<T>& r, F f) -> Result<Complex> {
    return r ? Result<Complex>{f(*r)} : make_error<Complex>(r.error());
}
auto jacobi(TestContext& t) -> void {
    near(t, part(complex_jacobi_elliptic({0.75, 0.5}, {0.5, 0.0}), [](const auto& v) { return v.sn; }), {0.751366280076449579, 0.3346986165236812438}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({0.75, 0.5}, {0.5, 0.0}), [](const auto& v) { return v.cn; }), {0.8034014081782623675, -0.3130206791824948718}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({0.75, 0.5}, {0.5, 0.0}), [](const auto& v) { return v.dn; }), {0.8908744383034654922, -0.1411429285832020133}, "complex_jacobi_elliptic");
    near(t, complex_jacobi_ratio(JacobiRatio::ns, {0.75, 0.5}, {0.5, 0.0}), {1.110544862070970119, -0.4946959143346395754}, "complex_jacobi_ratio");
    near(t, part(complex_jacobi_elliptic({2.0, -1.25}, {-1.5, 2.0}), [](const auto& v) { return v.sn; }), {-0.9745796886396470157, 0.1238995166394165535}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({2.0, -1.25}, {-1.5, 2.0}), [](const auto& v) { return v.cn; }), {-0.3973551604959817931, -0.3038841931694666359}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({2.0, -1.25}, {-1.5, 2.0}), [](const auto& v) { return v.dn; }), {-1.559065336161892741, 0.7155437183635753369}, "complex_jacobi_elliptic");
    near(t, complex_jacobi_ratio(JacobiRatio::nd, {2.0, -1.25}, {-1.5, 2.0}), {-0.5298100180374853223, -0.2431599379061874914}, "complex_jacobi_ratio");
    near(t, part(complex_jacobi_elliptic({-3.5, 0.0}, {1.75, 0.0}), [](const auto& v) { return v.sn; }), {0.5148759684260047213, -2.357748441388581649e-45}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({-3.5, 0.0}, {1.75, 0.0}), [](const auto& v) { return v.cn; }), {0.8572646832439697497, 3.496089962520926818e-45}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({-3.5, 0.0}, {1.75, 0.0}), [](const auto& v) { return v.dn; }), {-0.732174699091973289, 1.001100376630726728e-44}, "complex_jacobi_elliptic");
    near(t, complex_jacobi_ratio(JacobiRatio::sd, {-3.5, 0.0}, {1.75, 0.0}), {-0.703214641347949334, -6.394834439751651871e-45}, "complex_jacobi_ratio");
    near(t, part(complex_jacobi_elliptic({1.5, 0.25}, {0.9999999990686774, 0.0}), [](const auto& v) { return v.sn; }), {0.9152719134124054026, 0.04380217695381137859}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({1.5, 0.25}, {0.9999999990686774, 0.0}), [](const auto& v) { return v.cn; }), {0.4164875226929921161, -0.09625955191386645423}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({1.5, 0.25}, {0.9999999990686774, 0.0}), [](const auto& v) { return v.dn; }), {0.4164875235604219454, -0.09625955162373538857}, "complex_jacobi_elliptic");
    near(t, complex_jacobi_ratio(JacobiRatio::cs, {1.5, 0.25}, {0.9999999990686774, 0.0}), {0.4489809530606851508, -0.1266573281337950324}, "complex_jacobi_ratio");
    near(t, part(complex_jacobi_elliptic({1.0, 1.0}, {9.094947017729282e-13, 0.0}), [](const auto& v) { return v.sn; }), {1.298457581415717446, 0.6349639147842437313}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({1.0, 1.0}, {9.094947017729282e-13, 0.0}), [](const auto& v) { return v.cn; }), {0.8337300251306859646, -0.9888977057624496357}, "complex_jacobi_elliptic");
    near(t, part(complex_jacobi_elliptic({1.0, 1.0}, {9.094947017729282e-13, 0.0}), [](const auto& v) { return v.dn; }), {0.9999999999994166442, -7.498544701570479364e-13}, "complex_jacobi_elliptic");
    near(t, complex_jacobi_ratio(JacobiRatio::dc, {1.0, 1.0}, {9.094947017729282e-13, 0.0}), {0.4983370305555372694, 0.5910838417206413452}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::ns, {0.5, 0.75}, {0.25, -0.5}), {0.7787286306326713845, -0.82765603735936833}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::nc, {0.5, 0.75}, {0.25, -0.5}), {0.8326320327242988233, 0.2740096290002119671}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::nd, {0.5, 0.75}, {0.25, -0.5}), {1.212127966522791514, 0.2041477940786409102}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::sc, {0.5, 0.75}, {0.25, -0.5}), {0.3264658293649330346, 0.6988455570504612924}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::sd, {0.5, 0.75}, {0.25, -0.5}), {0.6000734993200372617, 0.8999312739803489582}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::cd, {0.5, 0.75}, {0.25, -0.5}), {1.386327591207637393, -0.211040781467394639}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::cs, {0.5, 0.75}, {0.25, -0.5}), {0.5487142970359839084, -1.174599342662028967}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::ds, {0.5, 0.75}, {0.25, -0.5}), {0.5128988939844584374, -0.7691953662502506903}, "complex_jacobi_ratio");
    near(t, complex_jacobi_ratio(JacobiRatio::dc, {0.5, 0.75}, {0.25, -0.5}), {0.704992727012783124, 0.1073211100905828348}, "complex_jacobi_ratio");
}
auto amplitude(TestContext& t) -> void {
    near(t, jacobi_epsilon({0.75, 0.5}, {0.5, 0.0}), {0.7487151019073284095, 0.3905149081686216019}, "jacobi_epsilon");
    near(t, jacobi_zeta({0.75, 0.5}, {0.5, 0.0}), {0.20236013401565455, 0.02627826290750569552}, "jacobi_zeta");
    near(t, jacobi_epsilon({1.0, -0.5}, {-1.5, 2.0}), {-0.03285351070434973023, -1.001681115206472107}, "jacobi_epsilon");
    near(t, jacobi_zeta({1.0, -0.5}, {-1.5, 2.0}), {-1.357147687712043756, 0.6533476971514116565}, "jacobi_zeta");
    near(t, jacobi_epsilon({2.5, 0.0}, {-0.75, 0.0}), {3.44569614698276885, 0.0}, "jacobi_epsilon");
    near(t, jacobi_zeta({2.5, 0.0}, {-0.75, 0.0}), {0.07351047128409966456, 0.0}, "jacobi_zeta");
    near(t, jacobi_amplitude(7.5, 0.75), 5.294466251128784405, "jacobi_amplitude");
    near(t, jacobi_amplitude(-20.0, -3.0), -28.96563769182303102, "jacobi_amplitude");
    near(t, jacobi_amplitude(3.0, 0.9999990463256836), 1.471306658519346557, "jacobi_amplitude");
}
auto weierstrass(TestContext& t) -> void {
    near(t, complex_weierstrass_p({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}}), {1.146063365197106315, 0.8951599694798620273}, "complex_weierstrass_p");
    near(t, complex_weierstrass_p_prime({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}}), {-2.626417464168548744, -3.517818303681649927}, "complex_weierstrass_p_prime");
    near(t, complex_weierstrass_zeta({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}}), {1.238670285566798596, 0.4088130888425634178}, "complex_weierstrass_zeta");
    near(t, complex_weierstrass_sigma({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}}), {0.7558339877381645557, -0.2522806594301786559}, "complex_weierstrass_sigma");
    near(t, part(lattice_invariants({{1.0, 0.5}, {-0.25, 1.5}}), [](const auto& v) { return v.g2; }), {-1.175969502518154504, -4.770983588474840694}, "lattice_invariants");
    near(t, part(lattice_invariants({{1.0, 0.5}, {-0.25, 1.5}}), [](const auto& v) { return v.g3; }), {-2.445085091317395642, -0.7181009255034698796}, "lattice_invariants");
    near(t, part(lattice_roots({{1.0, 0.5}, {-0.25, 1.5}}), [](const auto& v) { return v.e1; }), {0.7894309371610104687, -1.0438057948647857}, "lattice_roots");
    near(t, part(lattice_roots({{1.0, 0.5}, {-0.25, 1.5}}), [](const auto& v) { return v.e2; }), {-0.1433872578060501972, 0.6079914885802949821}, "lattice_roots");
    near(t, part(lattice_roots({{1.0, 0.5}, {-0.25, 1.5}}), [](const auto& v) { return v.e3; }), {-0.6460436793549602715, 0.4358143062844907181}, "lattice_roots");
    near(t, complex_weierstrass_p({0.125, 0.0625}, {{0.5, 0.0}, {3.125, 0.25}}), {29.5192843432211111, -40.38589131789390777}, "complex_weierstrass_p");
    near(t, complex_weierstrass_p_prime({0.125, 0.0625}, {{0.5, 0.0}, {3.125, 0.25}}), {-141.5014935380997379, 737.3482209164252494}, "complex_weierstrass_p_prime");
    near(t, complex_weierstrass_zeta({0.125, 0.0625}, {{0.5, 0.0}, {3.125, 0.25}}), {6.461393641005702828, -3.196539257038854525}, "complex_weierstrass_zeta");
    near(t, complex_weierstrass_sigma({0.125, 0.0625}, {{0.5, 0.0}, {3.125, 0.25}}), {0.1251608391844858212, 0.06275239470912646117}, "complex_weierstrass_sigma");
    near(t, part(lattice_invariants({{0.5, 0.0}, {3.125, 0.25}}), [](const auto& v) { return v.g2; }), {-386.1257705974347019, 1277.17263509524492}, "lattice_invariants");
    near(t, part(lattice_invariants({{0.5, 0.0}, {3.125, 0.25}}), [](const auto& v) { return v.g3; }), {8610.550613492570703, -3444.130126748439496}, "lattice_invariants");
    near(t, part(lattice_roots({{0.5, 0.0}, {3.125, 0.25}}), [](const auto& v) { return v.e1; }), {6.285388118669386619, 6.773236650794773301}, "lattice_roots");
    near(t, part(lattice_roots({{0.5, 0.0}, {3.125, 0.25}}), [](const auto& v) { return v.e2; }), {6.335185849666684577, 10.08868044772045331}, "lattice_roots");
    near(t, part(lattice_roots({{0.5, 0.0}, {3.125, 0.25}}), [](const auto& v) { return v.e3; }), {-12.6205739683360712, -16.86191709851522661}, "lattice_roots");
}

constexpr double kPi = std::numbers::pi;

// Zeros that a double hits exactly: half periods, and the centre of a square cell.
auto exact_zeros(TestContext& t) -> void {
    const Complex zero{};
    const WeierstrassLattice square{1.0, {0.0, 1.0}};
    const WeierstrassLattice skew{1.0, {1.0, 1.0}};
    t.expect(complex_weierstrass_p({1.0, 1.0}, square) == zero && complex_weierstrass_p({1.0, 1.0}, skew) == zero, "p at the centre of a square");
    t.expect(complex_weierstrass_p_prime({1.0, 1.0}, square) == zero && complex_weierstrass_p_prime(1.0, square) == zero && complex_weierstrass_p_prime(1.0, {1.0, {0.25, 1.5}}) == zero, "p' at half periods");
    t.expect_that(lattice_invariants(square), [&](const ComplexInvariants& g) { return g.g3 == zero; }, "g3 of a square");
    t.expect_that(lattice_invariants({{0.75, 0.5}, {-0.5, 0.75}}), [&](const ComplexInvariants& g) { return g.g3 == zero; }, "g3 of a turned square");
    t.expect_that(lattice_roots(square), [&](const LatticeRoots& e) { return e.e2 == zero && e.e1 == -e.e3; }, "the roots of a square");
}
auto special_values(TestContext& t) -> void {
    // sn(K / 2) = (1 + k')^(-1/2) with K(1/2) = Gamma(1/4)^2 / (4 sqrt(pi)).
    const double k = std::pow(std::tgamma(0.25), 2) / (4.0 * std::sqrt(kPi));
    near(t, complex_jacobi_ratio(JacobiRatio::ns, k / 2.0, 0.5), std::sqrt(1.0 + std::sqrt(0.5)), "ns(K / 2)", 2e-15);
    near(t, jacobi_amplitude(2.0 * k, 0.5), kPi, "am(2 K)", 1e-15);
    near(t, jacobi_amplitude(1.0, 1.0), std::atan(std::sinh(1.0)), "the Gudermannian", 1e-15);
    near(t, jacobi_amplitude(1e6, 1.0), kPi / 2.0, "the Gudermannian far out", 1e-15);
    near(t, jacobi_zeta(2.0, 1.0), std::tanh(2.0), "Z at m = 1", 1e-15);
    t.expect(jacobi_amplitude(3.5, 0.0) == 3.5 && jacobi_zeta(3.5, 0.0) == Complex{} && jacobi_epsilon(3.5, 0.0) == Complex{3.5}, "m = 0");
    // The lemniscatic lattice: g2 = Gamma(1/4)^8 / (256 pi^2 omega^4), g3 = 0 (23.5.4).
    const WeierstrassLattice square{{1.0, 0.0}, {0.0, 1.0}};
    near(t, part(lattice_invariants(square), [](const auto& v) { return v.g2; }), std::pow(std::tgamma(0.25), 8) / (256.0 * kPi * kPi), "g2 of the square", 1e-14);
    t.expect_that(lattice_invariants(square), [&](const auto& value) { return std::abs(value.g3) < 1e-100; }, "g3 of the square");
    // Legendre: eta1 omega3 - eta3 omega1 = i pi / 2.
    t.with(zip_results(complex_weierstrass_zeta(1.0, square), complex_weierstrass_zeta({0.0, 1.0}, square)), "complex_weierstrass_zeta gives a value", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, first * Complex{0.0, 1.0} - second, Complex{0.0, kPi / 2.0},
             "Legendre's relation", 1e-15);
    });
    t.with(lattice_from_invariants({4.0, 0.0}), "lattice_from_invariants gives a value", [&](const auto& lattice) {
        near(t, part(lattice_invariants(lattice), [](const auto& v) { return v.g2; }), 4.0, "back to g2", 1e-15);
        // omega = Gamma(1/4)^2 / (4 sqrt(2 pi)) for g2 = 1 scales by g2^(-1/4), up to a quarter turn.
        near(t, std::abs(lattice.omega1), std::pow(std::tgamma(0.25), 2) / (4.0 * std::sqrt(2.0 * kPi)), "the half period", 2e-15);
    });
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(complex_jacobi_ratio(JacobiRatio::cs, 0.0, 0.5) == domain && complex_jacobi_ratio(JacobiRatio::ns, 0.0, 0.0) == domain, "a pole");
    t.expect(complex_jacobi_ratio(JacobiRatio::cs, nan, 0.5) == domain && !complex_jacobi_elliptic(1.0, nan), "not finite");
    t.expect(jacobi_amplitude(1.0, 1.5) == domain && jacobi_amplitude(nan, 0.5) == domain, "the amplitude");
    t.expect(jacobi_epsilon(1e300, 0.5) == open && jacobi_zeta(nan, 0.5) == domain, "epsilon and zeta");
    const WeierstrassLattice lower{1.0, {0.0, -1.0}};
    const WeierstrassLattice flat{1.0, 2.0};
    const WeierstrassLattice square{1.0, {0.0, 1.0}};
    t.expect(complex_weierstrass_p(0.5, lower) == domain && complex_weierstrass_p(0.5, flat) == domain && !lattice_roots(flat) && !lattice_invariants(lower),
             "not a lattice");
    t.expect(complex_weierstrass_p(0.0, square) == domain && complex_weierstrass_zeta(0.0, square) == domain && complex_weierstrass_p_prime(0.0, square) == domain &&
                 complex_weierstrass_sigma(0.0, square) == Complex{},
             "at the origin");
    const WeierstrassLattice turned{{1.0, 2.0}, {-2.0, 1.0}};
    t.expect(complex_weierstrass_p({-4.0, 2.0}, turned) == domain && complex_weierstrass_zeta({6.0, 2.0}, turned) == domain &&
                 complex_weierstrass_sigma({6.0, 2.0}, turned) == Complex{},
             "at another lattice point");
    t.expect(!lattice_from_invariants({3.0, 1.0}) && !lattice_from_invariants({0.0, 0.0}), "no discriminant");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.elliptic_functions")
        .test("Jacobi", jacobi)
        .test("the amplitude", amplitude)
        .test("Weierstrass", weierstrass)
        .test("special values", special_values)
        .test("exact zeros", exact_zeros)
        .test("refusals", refusals)
        .run();
}
