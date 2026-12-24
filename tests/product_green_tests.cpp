// Tests for nimblecas.product_green. References: closed forms by images and by the conformal map of the strip (Duffy, Green's Functions with
// Applications, 2nd ed., chapter 5); Carslaw and Jaeger, Conduction of Heat in Solids, 2.4 and 2.5; Timoshenko and Woinowsky-Krieger, Theory of
// Plates and Shells, table 23 (0.01160 for a square plate on supports with a force in the middle); the largest value 0.0736713 for -Delta u = 1 on the square
// (its series, summed with 30 digits); single series for wave guides.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.product_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr DomainEnd kValue{};
constexpr DomainEnd kSlope{.kind = EndCondition::slope};
constexpr auto film(double h) -> DomainEnd { return {.kind = EndCondition::film, .film = h}; }

auto near(const Result<Z>& got, Z want, double error = 1e-13) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }
auto near(const Result<double>& got, double want, double error = 1e-13) -> bool { return near(got.transform([](double v) { return Z{v}; }), Z{want}, error); }
auto laplace(const ProductDomain& d, const Point& x, const Point& s, SourceAxis axis = std::nullopt) -> Result<Z> { return product_green(d, 0.0, x, s, axis); }

auto images(TestContext& t) -> void {
    const Point x{0.5, 0.2, 1.0};
    const Point s{0.1, -0.3, 0.4};
    const double r = std::sqrt(0.16 + 0.25 + 0.36);
    const double far = std::sqrt(0.16 + 0.25 + 1.96);
    t.expect(near(laplace({WholeLine{}, WholeLine{}, HalfLine{kValue}}, x, s), (1 / r - 1 / far) / (4 * kPi)) && near(laplace({WholeLine{}, WholeLine{}, HalfLine{kSlope}}, x, s), (1 / r + 1 / far) / (4 * kPi)), "half space");
    t.expect(near(laplace({WholeLine{}, WholeLine{}}, {0.3, 0.4}, {0, 0}), std::log(2) / (2 * kPi)) && near(laplace({WholeLine{}}, {3}, {1}), -1) && near(laplace({HalfLine{kSlope}}, {3}, {1}), -3) && near(laplace({WholeLine{}, HalfLine{kSlope}}, {3, 1}, {0, 3}), -(std::log(13) + std::log(25)) / (4 * kPi)), "where nothing decays");
    // Turned about, on the other side of the origin, far along a circle, and a source on the wall.
    t.expect(near(laplace({WholeLine{}}, {-3}, {-1}), -1) && near(laplace({PeriodicLine{1.0}}, {-7.7}, {5.8}), 0.125 - 0.25 + 1.0 / 12) && laplace({HalfLine{kValue}}, {1}, {0}) == Z{0.0} && laplace({HalfLine{kValue}}, {-1}, {1}) == kDomain, "other arguments");
    t.expect(near(laplace({HalfLine{kValue}, HalfLine{kSlope}}, {1, 1}, {2, 3}), -(std::log(5) + std::log(17) - std::log(13) - std::log(25)) / (4 * kPi)), "quadrant");
    // Waves over a wall, and their derivative at the wall: the kernel of Poisson.
    const auto wave = [](double d) { return std::exp(Z{0, 2 * d}) / (4 * kPi * d); };
    t.expect(near(product_green({WholeLine{}, WholeLine{}, HalfLine{kValue}}, -4, x, s), wave(r) - wave(far)), "waves over a wall");
    t.expect(near(product_poisson_kernel({WholeLine{}, HalfLine{kValue}}, 0, Point{1.0, 2.0}, {.axis = 1}, Point{0.0, 0.0}), 2 / (kPi * 5)), "Poisson's kernel of the half plane");
    // Waves on a half plane with a film: mpmath, the function of Hankel and its images along a line.
    t.expect(near(product_green({HalfLine{film(3)}, WholeLine{}}, -4, Point{0.5, 0.4}, Point{1.25, 0}), {-0.180403238509307, 0.164470139055163}, 1e-10), "waves and a film");
    t.expect(product_green({HalfLine{film(1e-5)}}, -4, Point{0.5}, Point{1.25}) == std::unexpected(MathError::not_converged), "a film that is hardly felt");
    // A film on a half line: (exp(-k |x - s|) + (k - h) / (k + h) exp(-k (x + s))) / (2 k).
    t.expect(near(product_green({HalfLine{film(3)}}, 4, Point{0.5}, Point{1.25}), (std::exp(-1.5) - 0.2 * std::exp(-3.5)) / 4) && near(laplace({HalfLine{film(2)}}, {0.5}, {1.25}), 1.0) && near(product_green({HalfLine{film(3)}}, -4, Point{0.5}, Point{1.25}), {-0.499208292534430056, 0.026778237035743872}, 1e-11), "film");
    t.expect(image_sources({Interval{1.0, kValue, kSlope}}, Point{0.25}, Point{0.5}, 2.0).transform([](const std::vector<ImageSource>& i) { return i.size() == 4 && i.front().weight == 1 && i[1].point.front() == -0.5 && i[1].weight == -1 && i[2].point.front() == 1.5 && i[2].weight == 1; }) == true, "a list of images");
}

auto bounded(TestContext& t) -> void {
    t.expect(near(laplace({Interval{2.0, kValue, kValue}}, {0.5}, {1.2}), 0.5 * 0.8 / 2) && near(laplace({Interval{1.0, film(2), kValue}}, {0.25}, {0.5}), 1.5 * 0.5 / 3) && near(laplace({Interval{1.0, kSlope, kSlope}}, {0.3}, {0.8}), 1.0 / 3 - 0.8 + 0.365) && near(laplace({PeriodicLine{1.0}}, {0.3}, {0.8}), 0.125 - 0.25 + 1.0 / 12), "one coordinate");
    // The strip 0 < y < 1: log((cosh(pi x) - cos(pi (y + y'))) / (cosh(pi x) - cos(pi (y - y')))) / (4 pi).
    const auto strip = [](double x, double y, double z) { return std::log((std::cosh(kPi * x) - std::cos(kPi * (y + z))) / (std::cosh(kPi * x) - std::cos(kPi * (y - z)))) / (4 * kPi); };
    t.expect(near(laplace({WholeLine{}, Interval{1.0, kValue, kValue}}, {0.01, 0.3}, {0.0, 0.31}), strip(0.01, 0.3, 0.31)) && near(laplace({WholeLine{}, Interval{1.0, kValue, kValue}}, {2.5, 0.3}, {0.0, 0.7}), strip(2.5, 0.3, 0.7), 1e-12), "strip");
    // The square and the plate, with a force and a point in the middle.
    const ProductDomain square{Interval{1.0, kValue, kValue}, Interval{1.0, kValue, kValue}};
    t.expect(near(solve_on_product(square, 0, [](std::span<const double>) { return 1.0; }, {}, Point{0.5, 0.5}).transform([](const DomainSolution& v) { return v.value; }), 0.07367135328, 1e-8), "a loaded membrane");
    t.expect(near(product_green_power(square, 2, 0, Point{0.5, 0.5}, Point{0.5, 0.5}), 0.01160, 1e-3) && product_green_power(square, 1, 0, Point{0.5, 0.5}, Point{0.5, 0.5}) == kDomain, "a plate");
    // One coordinate with a closed form, the other by its series.
    const auto guide = [](Z sigma, double x, double y, double z) {
        Z sum;
        for (int n = 1; n < 120; ++n) {
            const Z k = std::sqrt(sigma + n * n * kPi * kPi - Z{0, 1e-300});
            sum += 2 * std::sin(n * kPi * y) * std::sin(n * kPi * z) * std::exp(-k * std::abs(x)) / (2.0 * k);
        }
        return sum;
    };
    t.expect(near(product_green({WholeLine{}, Interval{1.0, kValue, kValue}}, {-30, 0}, Point{0.4, 0.3}, Point{0.0, 0.6}), guide({-30, -1e-13}, 0.4, 0.3, 0.6), 1e-11), "a wave guide with waves");
    t.expect(near(product_green({WholeLine{}, Interval{1.0, kValue, kValue}}, {-3, 4}, Point{0.4, 0.3}, Point{0.0, 0.6}), guide({-3, 4}, 0.4, 0.3, 0.6), 1e-11), "a wave guide with damping");
    const Z k{5.0, -0.1};
    t.expect(near(product_green({Interval{1.0, kValue, kValue}}, -k * k, Point{0.7}, Point{0.4}), std::sin(k * 0.4) * std::sin(k * 0.3) / (k * std::sin(k)), 1e-12), "waves on a string");
}

auto refusals(TestContext& t) -> void {
    const ProductDomain square{Interval{1.0, kValue, kValue}, Interval{1.0, kValue, kValue}};
    t.expect(product_green(square, -2 * kPi * kPi, Point{0.3, 0.2}, Point{0.5, 0.6}) == kDomain || product_green(square, -2 * kPi * kPi, Point{0.3, 0.2}, Point{0.5, 0.6}).transform([](Z v) { return std::abs(v) > 1e10; }) == true, "an eigenvalue");
    t.expect(laplace(square, {0.3, 0.2}, {0.3, 0.2}) == kDomain && laplace(square, {0.3, 1.2}, {0.3, 0.2}) == kDomain && laplace(square, {0.3}, {0.3, 0.2}) == kDomain && laplace({}, {}, {}) == kDomain && laplace({Interval{0.0, kValue, kValue}}, {0}, {0}) == kDomain && laplace({HalfLine{film(-1)}}, {1}, {2}) == kDomain, "no domains and points outside");
    // Complex times: mpmath by the sum over the eigenfunctions, and by the formula with erfc for a wall with a film.
    const std::complex<double> later{0.01, 0.05};
    t.expect(near(product_evolution_kernel({Interval{1.0, kValue, kValue}}, later, Point{0.3}, Point{0.8}), {1.15785488811932903, 0.782131477100309681}, 1e-12), "an interval");
    t.expect(near(product_evolution_kernel({Interval{1.0, kSlope, film(2)}}, later, Point{0.3}, Point{0.8}), {0.408256231496551406, 0.238528694072693251}, 1e-12), "an interval with a film");
    t.expect(near(product_evolution_kernel({HalfLine{film(3)}}, later, Point{0.3}, Point{0.8}), {0.823460888581653202, 0.141892267284952225}, 1e-12), "a half line with a film");
    t.expect(product_evolution_kernel(square, {0.0, 1.0}, Point{0.3, 0.2}, Point{0.5, 0.6}) == kDomain && product_evolution_kernel(square, {1e-14, 1.0}, Point{0.3, 0.2}, Point{0.5, 0.6}) == std::unexpected(MathError::not_converged), "no damping");
    t.expect(product_schroedinger(square, 1, 1, Point{0.3, 0.2}, Point{0.5, 0.6}) == kDomain && product_heat_kernel(square, 0, Point{0.3, 0.2}, Point{0.5, 0.6}) == kDomain && !image_sources({HalfLine{film(1)}}, Point{1.0}, Point{2.0}, 9), "no such kernels");
    t.expect(has_zero_mode({PeriodicLine{}, Interval{1.0, kSlope, kSlope}}) && !has_zero_mode(square) && !has_zero_mode({WholeLine{}}) && !has_zero_mode({}), "zero modes");
}

auto in_time(TestContext& t) -> void {
    // The rod with ends at 0, sum of 2 sin sin exp(-n^2 pi^2 t), and a wall with a film.
    double sum = 0;
    for (int n = 1; n < 40; ++n) {
        sum += 2 * std::sin(n * kPi * 0.3) * std::sin(n * kPi * 0.6) * std::exp(-n * n * kPi * kPi * 0.05);
    }
    t.expect(near(product_heat_kernel({Interval{1.0, kValue, kValue}}, 0.05, Point{0.3}, Point{0.6}), sum) && near(product_heat_kernel({Interval{1.0, kValue, kValue}}, 0.4, Point{0.3}, Point{0.6}), 2 * std::sin(0.3 * kPi) * std::sin(0.6 * kPi) * std::exp(-0.4 * kPi * kPi) + 2 * std::sin(0.6 * kPi) * std::sin(1.2 * kPi) * std::exp(-1.6 * kPi * kPi)), "rod");
    // The surface is held at 1: erfc(x / (2 sqrt t)). A rod that is hot on its left half.
    const HeatData hot_wall{.initial = {}, .source = {}, .boundary = [](const DomainFace&, std::span<const double>, double) { return 1.0; }};
    t.expect(near(heat_on_product({HalfLine{kValue}}, 2, hot_wall, 0.5, Point{1.0}), std::erfc(0.5), 1e-11), "a wall that is made hot");
    // Heat 2 flows into the wall: 2 (2 sqrt(t / pi) exp(-x^2 / 4 t) - x erfc(x / (2 sqrt t))).
    const HeatData flow{.initial = {}, .source = {}, .boundary = [](const DomainFace&, std::span<const double>, double) { return 2.0; }};
    t.expect(near(heat_on_product({HalfLine{kSlope}}, 1, flow, 1, Point{1.0}), 2 * (2 * std::sqrt(1 / kPi) * std::exp(-0.25) - std::erfc(0.5)), 1e-11), "a wall that is heated");
    const HeatData even{.initial = [](std::span<const double> y) { return std::cos(kPi * y.front()); }, .source = [](std::span<const double>, double u) { return 3 * u * u; }, .boundary = {}};
    t.expect(near(heat_on_product({Interval{1.0, kSlope, kSlope}}, 0.1, even, 2, Point{0.25}), std::sqrt(0.5) * std::exp(-0.2 * kPi * kPi) + 8, 1e-11), "an initial state and a source");
    // A blow on a string that is held at both ends comes back turned over.
    const auto pulse = [](double u) { return u > 0 && u < 0.1 ? 1.0 : 0.0; };
    t.expect(near(product_wave({Interval{1.0, kValue, kValue}}, {}, pulse, 0.5, Point{0.5}, Point{0.3}), 0.05, 1e-9) && near(product_wave({Interval{1.0, kValue, kValue}}, {}, pulse, 1.0, Point{0.5}, Point{0.3}), 0.0, 1e-9), "string");
    t.expect(near(product_wave({WholeLine{}, WholeLine{}, HalfLine{kValue}}, {}, [](double) { return 1.0; }, 1.2, Point{0, 0, 1}, Point{0, 0, 0.5}), 1 / (2 * kPi), 1e-12), "an echo that has not come yet");
    t.expect(near(product_schroedinger({HalfLine{kValue}}, 0.5, 1, Point{1.0}, Point{2.0}), std::sqrt(Z{0, -1} / (2 * kPi)) * (std::exp(Z{0, 0.5}) - std::exp(Z{0, 4.5}))), "a wall for a particle");
    t.expect(dirichlet_heat_bounds(2, 0.01, 0.1, 0.5).transform([](const KernelBounds& b) { return b.lower > 0.99 * b.upper && b.upper > 0; }) == true && !dirichlet_heat_bounds(2, 0, 0.1, 0.5) && !dirichlet_heat_bounds(2, 1, 0.1, 0), "bounds");
}

auto free_boundary(TestContext& t) -> void {
    // -Delta u = 1 with the flux -1/4 through each side of the square has a solution; with the flux 0 it has none.
    const ProductDomain square{Interval{1.0, kSlope, kSlope}, Interval{1.0, kSlope, kSlope}};
    const auto one = [](std::span<const double>) { return 1.0; };
    const auto out = [](const DomainFace&, std::span<const double>) { return -0.25; };
    // u = -(x^2 - x) / 4 - (y^2 - y) / 4 less its mean.
    const auto u = solve_on_product(square, 0, one, out, Point{0.5, 0.5});
    t.expect(near(u.transform([](const DomainSolution& v) { return v.value; }), 0.125 - 1.0 / 12, 1e-10) && u.transform([](const DomainSolution& v) { return std::abs(v.defect) < 1e-11; }) == true, "balanced");
    t.expect(solve_on_product(square, 0, one, {}, Point{0.5, 0.5}).transform([](const DomainSolution& v) { return std::abs(v.value) < 1e-11 && std::abs(v.defect - 1) < 1e-11; }) == true, "not balanced");
    t.expect(!solve_on_product({WholeLine{}, WholeLine{}}, 0, one, {}, Point{0.5, 0.5}) && !solve_on_product(square, -1, one, {}, Point{0.5, 0.5}), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.product_green").test("images", images).test("bounded", bounded).test("refusals", refusals).test("in time", in_time).test("free boundary", free_boundary).run(); }
