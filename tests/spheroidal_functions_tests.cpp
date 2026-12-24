// Tests for nimblecas.spheroidal_functions. The tables are from a separate program in mpmath with 45
// digits: expansions in Ferrers and spherical Bessel functions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.spheroidal_functions;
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
auto eigenvalues(TestContext& t) -> void {
    near(t, spheroidal_lambda(0, 0, 1.0), -0.6809999448531072602, "spheroidal_lambda");
    near(t, spheroidal_lambda(3, 1, 4.0), 9.881493416554015989, "spheroidal_lambda");
    near(t, spheroidal_lambda(5, 2, -30.0), 47.34091336186709333, "spheroidal_lambda");
    near(t, spheroidal_lambda(12, 0, 400.0), -5.0648107186164687, "spheroidal_lambda");
    near(t, spheroidal_lambda(2, 2, -0.001), 6.0008571409134722, "spheroidal_lambda");
    near(t, spheroidal_lambda(1, 0, 0.0), 2.0, "spheroidal_lambda");
}
auto angular(TestContext& t) -> void {
    near(t, spheroidal_ps(0, 0, 1.0, 0.5), 1.011736722289583913, "spheroidal_ps");
    near(t, spheroidal_ps(3, 1, 4.0, -0.75), -1.881788955570724954, "spheroidal_ps");
    near(t, spheroidal_ps(5, 2, -30.0, 0.125), -5.135787487553742624, "spheroidal_ps");
    near(t, spheroidal_ps(12, 0, 400.0, 0.5), -0.1597208456442025012, "spheroidal_ps");
    near(t, spheroidal_ps(2, 2, -0.001, 0.999), 0.005997366319093980559, "spheroidal_ps");
    near(t, spheroidal_ps(1, 0, 0.0, 0.25), 0.25, "spheroidal_ps");
}
auto second_kind(TestContext& t) -> void {
    near(t, spheroidal_qs(0, 0, 1.0, 0.5), 0.4115717168443300927, "spheroidal_qs");
    near(t, spheroidal_qs(3, 1, 4.0, -0.75), -0.4343695507045446491, "spheroidal_qs");
    near(t, spheroidal_qs(5, 2, -30.0, 0.125), 16.7274960410019837, "spheroidal_qs");
    near(t, spheroidal_qs(2, 2, -0.001, 0.999), 1002.390391164411897, "spheroidal_qs");
    near(t, spheroidal_qs(1, 0, 0.0, 0.25), -0.9361467970292511646, "spheroidal_qs");
}
auto radial(TestContext& t) -> void {
    near(t, spheroidal_radial(1, 0, 0, {1.0, 0.0}, {1.5, 0.0}), 0.7589013136491579095, "spheroidal_radial");
    near(t, spheroidal_radial(2, 3, 1, {2.0, 0.0}, {1.25, 0.0}), -1.759721081169755726, "spheroidal_radial");
    near(t, spheroidal_radial(3, 2, 1, {0.25, 0.0}, {2.0, 0.5}), {-20.65556360788363117, -18.61207822960822917}, "spheroidal_radial");
    near(t, spheroidal_radial(4, 5, 3, {4.0, 0.0}, {-1.5, 1.0}), {-0.01938915774825442642, 2.913028063236003365}, "spheroidal_radial");
    near(t, spheroidal_radial(1, 2, 0, {-0.0, -3.0}, {0.0, 2.0}), {-0.09035925121377346998, 0.0}, "spheroidal_radial");
    near(t, spheroidal_radial(2, 1, 1, {-0.0, -1.0}, {0.0, 1.5}), {-0.5292507600952131888, 0.0}, "spheroidal_radial");
    near(t, spheroidal_radial(3, 4, 0, {0.0, 2.0}, {1.5, -1.0}), {0.07910094613418905255, 0.1217194418282638581}, "spheroidal_radial");
    near(t, spheroidal_radial(2, 0, 0, {5.0, 0.0}, {40.0, 0.0}), -0.002206000765231845566, "spheroidal_radial");
}

auto special_values(TestContext& t) -> void {
    t.expect(spheroidal_lambda(7, 3, 0.0) == 56.0, "gamma = 0");
    near(t, spheroidal_ps(1, 0, 0.0, 0.625), 0.625, "P_1");
    near(t, spheroidal_ps(1, 1, 0.0, 0.6), -0.8, "P_1^1");
    near(t, spheroidal_qs(0, 0, 0.0, 0.5), std::atanh(0.5), "Q_0");
    t.expect(spheroidal_ps(3, 1, 9.0, 1.0) == 0.0 && spheroidal_ps(3, 0, 9.0, 0.0) == 0.0, "zeros");
    // For large z the functions are the spherical Bessel functions, up to terms of the order 1 / z.
    const Complex h = spheroidal_radial(3, 0, 0, 1.0, 1e4).value_or(Complex{});
    near(t, h, std::polar(1e-4, 1e4 - 0.5 * std::numbers::pi), "S^(3) at 1e4", 1e-3);
    // S^(3) = S^(1) + i S^(2).
    const Complex sum = spheroidal_radial(1, 2, 1, 3.0, 1.5).value_or(Complex{}) + Complex{0.0, 1.0} * spheroidal_radial(2, 2, 1, 3.0, 1.5).value_or(Complex{});
    near(t, spheroidal_radial(3, 2, 1, 3.0, 1.5), sum, "30.11.6", 1e-15);
}

// 30.6: Ps by its series of Legendre functions, and Qs by a Taylor integration from the cut.
auto complex_argument(TestContext& t) -> void {
    near(t, complex_spheroidal_ps(2, 1, 4.0, {1.5, 0.5}), {3.844128911869826834, 1.373940970314620223}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(2, 1, 4.0, {1.5, 0.5}), {-0.4137265004348492651, 0.5087929309685205605}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(3, 2, -9.0, {-2.0, -1.0}), {611.3342444251843972, 37.9627673753399494}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(3, 2, -9.0, {-2.0, -1.0}), {45.17675462825688828, 2.810700926022434939}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(4, 0, 16.0, {0.25, 2.0}), {715.4909083316437896, -1076.613467521098671}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(4, 0, 16.0, {0.25, 2.0}), {-14.92916344488778389, -9.921572981491640807}, "complex_spheroidal_qs");
    near(t, complex_spheroidal_ps(1, 1, -2.5, {2.0, 0.0}), {4.155312550070764956, 0.0}, "complex_spheroidal_ps");
    near(t, complex_spheroidal_qs(1, 1, -2.5, {2.0, 0.0}), {2.017866767428363777, 0.0}, "complex_spheroidal_qs");
    // Q_2^1(2) and Q_3^2 of DLMF 14.3.7.
    near(t, complex_spheroidal_qs(2, 1, 0.0, 2.0), {-0.06494578651818185, 0.0}, "gamma = 0", 1e-15);
    near(t, complex_spheroidal_qs(3, 2, 0.0, {0.5, 1.5}), {0.062359003521822717, 0.10614104610608018}, "gamma = 0", 1e-15);
    // Qs is real beyond 1, which fixes the coefficient of Ps in its values on the cut (30.6.5).
    t.expect_that(complex_spheroidal_qs(5, 3, 40.0, {1.5, 1e-300}), [](Complex v) { return std::abs(v.imag()) < 1e-100 * std::abs(v); }, "real on (1, inf)");
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(complex_spheroidal_ps(2, 1, 4.0, 1.0) == domain && complex_spheroidal_qs(2, 1, 4.0, -3.0) == domain && complex_spheroidal_qs(1, 2, 4.0, {0.0, 1.0}) == domain, "the cut");
    t.expect(complex_spheroidal_qs(40, 0, 4.0, {10.0, 3.0}) == std::unexpected(MathError::not_implemented), "Qs far from the cut");
}

// Another program in mpmath: eigenvectors followed from gamma = 0 in 1200 steps, and sums of Ferrers, Legendre and Bessel functions.
struct ComplexAngular {
    int m;
    int n;
    Complex gamma2;
    double x;
    Complex lambda;
    Complex value;
};
auto complex_gamma(TestContext& t) -> void {
    constexpr std::array angular = std::to_array<ComplexAngular>({
        {0, 0, {1, 1}, 0.5, {-0.66765185551217180145, -0.69534649915637743713}, {1.0137259153509165226, 0.0095731434855469467281}},
        {1, 3, {-10, 15}, -0.75, {16.068696137832466187, -8.3744431089634782933}, {-2.086543144204203545, -0.90866271570039926766}},
        {2, 5, {30, -20}, 0.125, {13.262182249951333526, 11.473337169310800168}, {-6.8846609007073549711, 0.52739186981958875885}},
        {0, 4, {0, 60}, 0.3, {21.782292477329450278, -32.888048448289010037}, {0.052307342962131952512, -0.28150334518661138277}},
        {1, 1, {-25, -5}, 0.9, {17.642890196582244535, 2.1394297548014370256}, {-1.3653272421980945749, -0.13052314075150450487}},
        {0, 0, {0, 20}, 0.25, {2.4548442232360050212, -16.817624608422787153}, {1.4151630655582278874, 0.14690615286552681279}},
        {0, 1, {8, 30}, -0.6, {3.6835891198193470274, -19.71425661329908944}, {-0.96119962732272827355, 0.1655977963123765469}},
        {3, 7, {2, -50}, 0.45, {54.667578524610958746, 28.565192392347725254}, {146.18528242018184697, 16.243547190550908088}},
    });
    std::ranges::for_each(angular, [&](const ComplexAngular& r) {
        near(t, complex_spheroidal_lambda(r.n, r.m, r.gamma2), r.lambda, std::format("lambda({}, {}, {} + {} i)", r.n, r.m, r.gamma2.real(), r.gamma2.imag()));
        near(t, spheroidal_ps_of_complex_gamma(r.n, r.m, r.gamma2, r.x), r.value, std::format("Ps({}, {}, {} + {} i)", r.n, r.m, r.gamma2.real(), r.gamma2.imag()));
    });
    near(t, complex_spheroidal_ps(2, 1, Complex{4, 3}, {1.5, 0.5}), {5.93022174433638121, 0.23368139357661614034}, "Ps off the cut");
    near(t, complex_spheroidal_ps(3, 2, Complex{-9, 6}, {-2, -1}), {1091.6560152554808947, -1062.740525791805489}, "Ps in the lower half plane");
    near(t, complex_spheroidal_ps(4, 0, Complex{5, -16}, {0.25, 2}), {-196.72458728049514573, 63.589572533718733894}, "Ps near the imaginary axis");
    near(t, spheroidal_radial(1, 0, 0, {1, 0.5}, 1.5), {0.79391998793208159153, -0.22874959356524699935}, "S^(1)");
    near(t, spheroidal_radial(2, 3, 1, {2, -1}, {4, 1}), {-0.10967557273305240382, 0.30558333118229659431}, "S^(2)");
    near(t, spheroidal_radial(3, 2, 1, {0.25, 0.25}, {5, -2}), {-0.37208933359370301446, -0.45403924849301994954}, "S^(3)");
    near(t, spheroidal_radial(4, 5, 3, {4, 2}, {3.5, 1}), {-1595.0352640366812237, 864.78344040557303338}, "S^(4)");
    near(t, spheroidal_radial(1, 4, 2, {-1, 3}, {1.5, -1}), {-1.719809396065424787, -2.2708664414267500909}, "S^(1) for Re gamma < 0");
    t.expect(complex_spheroidal_lambda(3, 1, 4.0) == spheroidal_lambda(3, 1, 4.0).transform([](double v) { return Complex{v}; }), "real gamma^2");
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(complex_spheroidal_lambda(1, 0, {std::nan(""), 1}) == domain && spheroidal_ps_of_complex_gamma(1, 0, {1, 1}, 1.5) == domain && spheroidal_qs_of_complex_gamma(1, 0, {1, 1}, 1.0) == domain && spheroidal_radial(1, 0, 0, 0.0, 2.0) == domain, "domains");
}

// From another program in mpmath: sums of Legendre and spherical Bessel functions with 250 digits.
struct Angular {
    Spheroid kind;
    int m;
    int n;
    double c;
    double eta;
    double lambda;
    double value;
};
struct Radial {
    Spheroid kind;
    int k;
    int m;
    int n;
    double c;
    double xi;
    double value;
};
auto flammer(TestContext& t) -> void {
    using enum Spheroid;
    constexpr std::array angular = std::to_array<Angular>({
        {oblate, 0, 0, 1, 0.5, -0.34860239947026908948, 1.0441336969542285131},
        {oblate, 0, 3, 10, 0.1, -45.483917646256647981, -0.16213912267211720408},
        {oblate, 0, 0, 12, 0.3, -121.02281507287342682, 13.939658404543991906},
        {oblate, 0, 0, 15, 0.0, -196.01789899677850474, 1.0},
        {oblate, 0, 0, 15, 0.7, -196.01789899677850474, 10519.256600286107296},
        {oblate, 0, 0, 20, -0.95, -361.01317439737161069, 45168259.254387900391},
        {oblate, 0, 1, 20, 0.5, -361.01317439737155906, 383.50890630202579604},
        {oblate, 1, 1, 20, 0.999, -322.0541982735960219, 2587253.4442875324178},
        {oblate, 0, 2, 35.5, 0.25, -1052.3623248320275642, -843.46035945495219532},
        {oblate, 3, 4, 100, 0.6, -9204.0410348865825793, 4.8424701899317663631e+24},
        {oblate, 0, 0, 300, 0.9, -89401.000836124500937, 4.7794954061300985385e+116},
        {oblate, 0, 0, 300, 0.001, -89401.000836124500937, 1.0450345318611286334},
        {oblate, 12, 40, 30, -0.4, 1238.7014886544469515, 572419909604653020.42},
        {oblate, 0, 120, 40, 0.37, 13725.498004190144338, 0.064358556396471599735},
        {prolate, 0, 0, 1, 0.0, 0.31900005514689273978, 1.0},
        {prolate, 0, 1, 5, 0.5, 12.91170324504383976, 0.31036643299778063134},
        {prolate, 0, 0, 60, 0.4, 59.24680776004834141, 0.0071267696877432004458},
        {prolate, 2, 30, 25, -0.8, 1254.0558040823607337, 141.79733474265315508},
        {prolate, 0, 3, 300, 0.05, 2093.2279218594137323, -0.025883386861533368071},
        {prolate, 15, 17, 8, 0.2, 314.1584747095186988, 30734905182054495.352},
    });
    std::ranges::for_each(angular, [&](const Angular& r) {
        near(t, flammer_lambda(r.kind, r.n, r.m, r.c), r.lambda, std::format("flammer_lambda({}, {}, {})", r.n, r.m, r.c));
        near(t, flammer_angular(r.kind, r.n, r.m, r.c, r.eta), r.value, std::format("flammer_angular({}, {}, {}, {})", r.n, r.m, r.c, r.eta));
    });
    constexpr std::array radial = std::to_array<Radial>({
        {oblate, 1, 0, 0, 1, 0.0, 0.895646984596884663},
        {oblate, 1, 0, 0, 1, 1e-9, 0.8956469845968846629},
        {oblate, 1, 0, 0, 30, 0.5, -0.011551621412448829534},
        {oblate, 1, 2, 4, 0.0001, 0.3, 2.6858654568216656153e-20},
        {oblate, 1, 12, 14, 5, 2, 0.0077111685836738434995},
        {oblate, 2, 0, 0, 30, 3.5, -0.00027949948074188152863},
        {oblate, 2, 0, 0, 1, 0.0, -1.25233607446546471},            // from the integral of the Wronskian
        {prolate, 1, 0, 0, 0.0001, 2, 0.99999999444444445402},
        {prolate, 1, 0, 0, 20, 30, 0.00058976914897051938976},
        {prolate, 1, 0, 3, 60, 1.5, 0.011497412113100711043},
        {prolate, 2, 0, 25, 10, 4, 0.021644089903710572484},
        {prolate, 2, 1, 1, 100, 2.5, -4.1595008164720503007e-6},
        {prolate, 2, 0, 0, 1, 1.0000000001, -12.189434990639244657},  // from the integral of the Wronskian
    });
    std::ranges::for_each(radial, [&](const Radial& r) { near(t, flammer_radial(r.kind, r.k, r.n, r.m, r.c, r.xi), r.value, std::format("flammer_radial({}, {}, {}, {}, {})", r.k, r.n, r.m, r.c, r.xi), 5e-16); });
    t.expect(flammer_radial(oblate, 1, 1, 0, 1.0, 0.0) == 0.0 && flammer_angular(prolate, 2, 1, 0.0, 0.0) == 0.0, "zeros of odd functions");
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(flammer_lambda(oblate, 1, 2, 1.0) == domain && flammer_lambda(oblate, 1, 0, -1.0) == domain && flammer_angular(oblate, 1, 0, 1.0, 1.0) == domain, "domains");
    t.expect(flammer_radial(prolate, 1, 1, 0, 1.0, 1.0) == domain && flammer_radial(oblate, 3, 1, 0, 1.0, 1.0) == domain && flammer_radial(oblate, 1, 1, 0, 0.0, 1.0) == domain && flammer_radial(oblate, 1, 1, 0, 1.0, -0.5) == domain, "domains of the radial functions");
    t.expect(flammer_lambda(oblate, 301, 0, 1.0) == std::unexpected(MathError::not_implemented) && flammer_radial(prolate, 1, 0, 0, 300.0, 1e3) == std::unexpected(MathError::not_implemented), "too large");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    t.expect(spheroidal_lambda(1, 2, 1.0) == domain && spheroidal_lambda(1, -1, 1.0) == domain && spheroidal_lambda(1, 0, nan) == domain, "lambda");
    t.expect(spheroidal_ps(1, 0, 1.0, 1.5) == domain && spheroidal_qs(1, 0, 1.0, 1.0) == domain && spheroidal_qs(1, 0, 1.0, nan) == domain, "Ps and Qs");
    t.expect(spheroidal_radial(0, 0, 0, 1.0, 2.0) == domain && spheroidal_radial(5, 0, 0, 1.0, 2.0) == domain && spheroidal_radial(1, 0, 0, 0.0, 2.0) == domain, "kind and gamma");
    t.expect(spheroidal_radial(1, 0, 0, 1.0, 0.5) == domain, "z on the cut");
    t.expect(spheroidal_lambda(301, 0, 1.0) == missing && spheroidal_lambda(0, 0, 2e5) == missing && spheroidal_radial(1, 0, 0, 1.0, 2e5) == missing, "too large");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spheroidal_functions")
        .test("eigenvalues", eigenvalues)
        .test("angular", angular)
        .test("flammer", flammer)
        .test("complex gamma", complex_gamma)
        .test("second kind", second_kind)
        .test("radial", radial)
        .test("special values", special_values)
        .test("complex argument", complex_argument)
        .test("refusals", refusals)
        .run();
}
