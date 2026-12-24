// Tests for nimblecas.tensor_green. References: Kim and Karrila, Microhydrodynamics, sections 2.4 and 6.1; Love, Mathematical Theory of
// Elasticity, sections 130 and 135; Johnson, Contact Mechanics, sections 3.2 and 3.6; Blake 1971. Each value follows from the formula by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.linear_systems;
import nimblecas.matrix_functions;
import nimblecas.railway;
import nimblecas.tensor_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto is(const Result<RealMatrix>& m, const std::vector<double>& want, double error = 1e-15) -> bool {
    return m.transform([&](const RealMatrix& a) { return a.entries().size() == want.size() && std::ranges::equal(a.entries(), want, [&](double x, double y) { return std::abs(x - y) < error; }); }) == true;
}
auto refused(const auto& r, MathError e = MathError::domain_error) -> bool { return r.transform([](const auto&) { return true; }) == std::unexpected(e); }

auto static_tensors(TestContext& t) -> void {
    // On the axis at r = 2: (1/r + 1/r) / (8 pi m) along the force and half of that across.
    t.expect(is(stokes_tensor(1, std::array{2.0, 0.0, 0.0}), {1 / (8 * kPi), 0, 0, 0, 1 / (16 * kPi), 0, 0, 0, 1 / (16 * kPi)}), "Stokes in space");
    t.expect(is(stokes_tensor(1, std::array{std::numbers::e, 0.0}), {0, 0, 0, -1 / (4 * kPi)}), "Stokes in the plane");
    // Kelvin with Poisson's ratio 1/4: (2 / r + x x / r^3) / (12 pi m).
    t.expect(is(kelvin_tensor({1, 0.25}, std::array{2.0, 0.0, 0.0}), {1.5 / (12 * kPi), 0, 0, 0, 1 / (12 * kPi), 0, 0, 0, 1 / (12 * kPi)}), "Kelvin in space");
    t.expect(is(kelvin_tensor({2, 0.25}, std::array{std::numbers::e, 0.0}), {-1 / (12 * kPi), 0, 0, -2 / (12 * kPi)}), "Kelvin in the plane");
    t.expect(stokes_pressure(std::array{0.0, 2.0, 0.0}).transform([](const std::vector<double>& p) { return std::abs(p[1] - 1 / (16 * kPi)) < 1e-16 && p[0] == 0; }) == true, "pressure");
    t.expect(is(traction_tensor(0.5, std::array{2.0, 0.0, 0.0}, std::array{1.0, 0.0, 0.0}), {-3 / (16 * kPi), 0, 0, 0, 0, 0, 0, 0, 0}), "stress of the flow of Stokes");
    t.expect(is(traction_tensor(0.25, std::array{2.0, 0.0}, std::array{0.0, 1.0}), {0, -0.5 / (6 * kPi), 0.5 / (6 * kPi), 0}), "stress across");
    t.expect(refused(kelvin_tensor({1, 0.6}, std::array{1.0, 0.0})) && refused(kelvin_tensor({1, 0.2}, std::array{0.0, 0.0})) && refused(kelvin_tensor({1, 0.2}, std::array{1.0})) && refused(stokes_tensor(0, std::array{1.0, 0.0})) && refused(traction_tensor(0.2, std::array{1.0, 0.0}, std::array{2.0, 0.0})), "refused");
}

auto with_time_and_stream(TestContext& t) -> void {
    // Along the axis of the force only pressure waves reach far: exp(i k r) / (4 pi (lambda + 2 m) r) and terms of the order 1 / r^2.
    const auto far = elastic_wave_tensor({1, 0.25}, 1, 1, std::array{1000.0, 0.0, 0.0});
    const double kp = std::sqrt(1.0 / 3);
    t.expect(far.transform([&](const ZMatrix& g) { return std::abs(g(0, 0) - std::exp(Z{0, 1000 * kp}) / (12000 * kPi)) < 1e-6 && std::abs(g(1, 1) - std::exp(Z{0, 1000}) / (4000 * kPi)) < 1e-6; }) == true, "far waves");
    // Brinkman across the force, far away: only the pressure drives the flow, u = -grad p / drag.
    t.expect(brinkman_tensor(1, 4, std::array{20.0, 0.0, 0.0}).transform([](const ZMatrix& g) { return std::abs(g(0, 0) - 2 / (4 * kPi * 4 * 8000)) < 1e-15 && std::abs(g(1, 1) + 1 / (4 * kPi * 4 * 8000)) < 1e-15; }) == true, "far in a porous medium");
    // Oseen in the wake on the axis: the kernel is 1 / (4 pi m r) along the stream.
    t.expect(oseen_tensor(1, 2, std::array{1.0, 0.0, 0.0}, std::array{3.0, 0.0, 0.0}).transform([](const RealMatrix& g) { return std::abs(g.at(0, 0) - 1 / (12 * kPi)) < 1e-15 && std::abs(g.at(1, 1) - (1 / 3.0 - 0.0) / (8 * kPi)) < 1e-15; }) == true, "in the wake");
    // Before the body, at k r = 3: with q = 6 the function (1 - exp(-q)) / q.
    const double a = -std::expm1(-6.0) / 6;
    t.expect(oseen_tensor(1, 2, std::array{1.0, 0.0, 0.0}, std::array{-3.0, 0.0, 0.0}).transform([&](const RealMatrix& g) { return std::abs(g.at(0, 0) - 2 * a / 3 / (8 * kPi)) < 1e-15; }) == true, "before it");
    // Next to the axis of the wake a series takes over where k (r - x) is 0.001, without a step.
    const auto off_axis = [](double distance) { return oseen_tensor(1, 2, std::array{1.0, 0.0, 0.0}, std::array{3.0, std::sqrt(6 * distance + distance * distance), 0.0}); };
    t.expect(zip_results(off_axis(0.0009999), off_axis(0.0010001)).transform(unpacked([](const RealMatrix& a, const RealMatrix& b) { return std::ranges::equal(a.entries(), b.entries(), [](double u, double v) { return std::abs(u - v) < 1e-5; }) && std::abs(a.at(2, 2) - b.at(2, 2)) < 1e-7; })) == true, "no step in the wake");
    t.expect(refused(oseen_tensor(1, 1, std::array{0.0, 0.0}, std::array{1.0, 0.0})) && refused(oseen_tensor(1, 1, std::array{1.0, 0.0, 0.0}, std::array{1.0, 0.0})) && refused(brinkman_tensor(1, 0, std::array{1.0, 0.0})) && refused(elastic_wave_tensor({}, 1, 0, std::array{1.0, 0.0})), "refused");
}

auto half_spaces(TestContext& t) -> void {
    // Boussinesq: a normal force sinks the point at the depth 2 below it by (2 (1 - v) + 1) / (4 pi m r), and the surface by (1 - v) / (2 pi m r).
    t.expect(is(surface_load_tensor({1, 0.25}, std::array{0.0, 0.0, 2.0}), {(1 + 0.5 * 0.5) / (8 * kPi), 0, 0, 0, (1 + 0.5 * 0.5) / (8 * kPi), 0, 0, 0, 2.5 / (8 * kPi)}), "under the load");
    t.expect(is(surface_load_tensor({1, 0.25}, std::array{2.0, 0.0, 0.0}), {(1 + 1) / (8 * kPi), 0, -0.5 / (8 * kPi), 0, 1.5 / (8 * kPi), 0, 0.5 / (8 * kPi), 0, 1.5 / (8 * kPi)}), "on the surface");
    // Mindlin and Melan: the formulas in mpmath with 30 digits, where the equation, the free surface and the relation of Betti were checked by differences.
    const ElasticSolid rock{1.3, 0.3};
    t.expect(is(half_space_tensor(rock, std::array{0.4, -0.3, 0.9}, std::array{0.0, 0.0, 0.7}), {0.121955145704160607, -0.0168886040918889069, 0.014079792945750206, -0.0168886040918889069, 0.112103459983892078, -0.0105598447093126545, 0.00965499836382387169, -0.0072412487728679038, 0.137843489363939701}), "Mindlin");
    t.expect(is(half_space_tensor(rock, std::array{1.4, 0.9}, std::array{1.0, 0.7}), {0.0744374535776233626, 0.0173390632773537530, 0.0222696329672355840, 0.117646940389902639}), "Melan");
    // With the force on the surface it is the tensor of Boussinesq and Cerruti, and far below the surface that of Kelvin.
    const std::array place{0.5, -0.7, 0.8};
    t.expect(zip_results(half_space_tensor(rock, place, std::array{0.0, 0.0, 0.0}), surface_load_tensor(rock, place)).transform(unpacked([](const RealMatrix& a, const RealMatrix& b) { return a.minus(b).norm1() < 1e-15; })) == true, "a load on the surface");
    t.expect(zip_results(half_space_tensor(rock, std::array{0.5, -0.7, 1e8 + 1}, std::array{0.0, 0.0, 1e8}), kelvin_tensor(rock, std::array{0.5, -0.7, 1.0})).transform(unpacked([](const RealMatrix& a, const RealMatrix& b) { return a.minus(b).norm1() < 1e-8; })) == true, "deep inside");
    t.expect(refused(half_space_tensor(rock, place, place)) && refused(half_space_tensor(rock, place, std::array{0.0, 0.0, -1.0})) && refused(half_space_tensor(rock, place, std::array{0.0, 1.0})) && refused(half_space_tensor({1, 0.6}, place, std::array{0.0, 0.0, 1.0})), "refused inside");
    // Blake: far from the wall as without it, at rest on it.
    t.expect(is(wall_stokes_tensor(1, std::array{0.3, 0.2, 0.0}, std::array{0.0, 0.0, 1.0}), std::vector<double>(9)), "at the wall");
    t.expect(is(wall_stokes_tensor(1, std::array{2.0, 0.0, 1e6}, std::array{0.0, 0.0, 1e6}), {1 / (8 * kPi), 0, 0, 0, 1 / (16 * kPi), 0, 0, 0, 1 / (16 * kPi)}, 1e-6), "far from the wall");
    t.expect(refused(wall_stokes_tensor(1, std::array{0.0, 0.0, -1.0}, std::array{0.0, 0.0, 1.0})) && refused(wall_stokes_tensor(1, std::array{0.0, 0.0, 1.0}, std::array{0.0, 0.0, 1.0})) && refused(surface_load_tensor({}, std::array{0.0, 0.0, 0.0})) && refused(surface_load_tensor({}, std::array{1.0, 0.0})), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.tensor_green").test("static tensors", static_tensors).test("with time and stream", with_time_and_stream).test("half spaces", half_spaces).run(); }
