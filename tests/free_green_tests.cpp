// Tests for nimblecas.free_green. References: Morse and Feshbach, Methods of Theoretical Physics, chapter 7; Polyanin and Nazaikinskii,
// Handbook of Linear Partial Differential Equations (2nd ed.); values of the functions of Bessel at 1 and 2 from DLMF 10 and mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.linear_systems;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr double kK0 = 0.42102443824070833;   // K_0(1)
constexpr double kK1 = 0.60190723019723458;   // K_1(1)
constexpr double kJ0 = 0.76519768655796655;   // J_0(1), Y_0(1), J_1(1), I_0(1), I_1(1)
constexpr double kY0 = 0.088256964215676957;
constexpr double kJ1 = 0.44005058574493352;
constexpr double kI0 = 1.2660658777520083;
constexpr double kI1 = 0.56515910399248503;

auto near(const Result<double>& got, double want, double error = 2e-15) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto near(const Result<Z>& got, Z want, double error = 2e-15) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

auto static_kernels(TestContext& t) -> void {
    t.expect(near(laplace_free(1, 3), -1.5) && near(laplace_free(2, 2), -std::log(2) / (2 * kPi)) && near(laplace_free(3, 2), 1 / (8 * kPi)) && near(laplace_free(4, 2), 1 / (16 * kPi * kPi)) && near(laplace_free(5, 1), 1 / (8 * kPi * kPi)), "Laplace");
    t.expect(near(biharmonic_free(1, 2), 8.0 / 12) && near(biharmonic_free(2, 2), 4 * std::log(2) / (8 * kPi)) && near(biharmonic_free(3, 2), -2 / (8 * kPi)) && near(biharmonic_free(4, 2), -std::log(2) / (8 * kPi * kPi)) && near(biharmonic_free(5, 2), 1 / (32 * kPi * kPi)), "two Laplacians");
    t.expect(near(riesz_free(3, 2, 2), 1 / (8 * kPi)) && near(riesz_free(3, 1, 2), 1 / (8 * kPi * kPi)) && near(riesz_free(1, 0.5, 4), 0.5 / std::sqrt(2 * kPi)), "Riesz");
    t.expect(laplace_free(2, 0) == kDomain && laplace_free(0, 1) == kDomain && laplace_free(101, 1) == kDomain && riesz_free(1, 1, 1) == kDomain && biharmonic_free(4, 0) == kDomain && laplace_free(3, -1) == kDomain && laplace_free(100, 1e-9) == std::unexpected(MathError::overflow), "refused");
}

auto with_a_wave_number(TestContext& t) -> void {
    t.expect(near(helmholtz_free(1, 4, 0.5), std::exp(-1) / 4) && near(helmholtz_free(2, 4, 0.5), kK0 / (2 * kPi)) && near(helmholtz_free(3, 4, 0.5), std::exp(-1) / (2 * kPi)) && near(helmholtz_free(4, 4, 0.5), 2 / 0.5 * kK1 / (4 * kPi * kPi)), "Yukawa");
    t.expect(near(helmholtz_free(1, -4, 0.5), Z{0, 0.25} * std::exp(Z{0, 1})) && near(helmholtz_free(2, -4, 0.5), Z{0, 0.25} * Z{kJ0, kY0}) && near(helmholtz_free(3, -4, 0.5), std::exp(Z{0, 1}) / (2 * kPi)), "outgoing waves");
    // A little damping leads to the same limit, from one side only.
    t.expect(near(helmholtz_free(2, {-4, -1e-9}, 0.5), Z{0, 0.25} * Z{kJ0, kY0}, 1e-8) && near(helmholtz_free(5, {-4, -1e-9}, 0.5), helmholtz_free(5, -4, 0.5).value_or(0.0), 1e-8), "the limit of damping");
    t.expect(near(resolvent_power_free(3, 2, 4, 0.5), std::exp(-1) / (16 * kPi)) && near(resolvent_power_free(1, 1, 4, 0), 0.25) && near(resolvent_power_free(3, 2, 4, 0), 1 / (16 * kPi)) && resolvent_power_free(3, 1.5, 4, 0) == kDomain, "powers");
}

auto diffusion(TestContext& t) -> void {
    t.expect(near(heat_free(1, 2, 0.5, 2), std::exp(-1) / std::sqrt(4 * kPi)) && near(heat_free(3, 2, 0.5, 2), std::exp(-1) / std::pow(4 * kPi, 1.5)) && heat_free(1, 1, -1, 1) == 0.0 && heat_free(1, 1, 0, 0) == kDomain, "heat");
    t.expect(near(schroedinger_free(1, 0.5, 2, 2), std::exp(Z{0, 1 - kPi / 4}) / std::sqrt(4 * kPi)) && near(schroedinger_free(2, 0.5, -2, 2), Z{0, 1} * std::exp(Z{0, -1}) / (4 * kPi)) && schroedinger_free(1, 0.5, 0, 1) == kDomain, "Schroedinger");
    // Downstream of a source in a stream: exp(v (x - r) / (2 D)) / (4 pi D r).
    t.expect(near(advection_free(0.5, std::array{2.0, 0.0, 0.0}, 0, std::array{3.0, 0.0, 0.0}), 1 / (6 * kPi)) && near(advection_free(0.5, std::array{2.0, 0.0, 0.0}, 0, std::array{0.0, 3.0, 0.0}), std::exp(-6) / (6 * kPi)) && near(advection_free(1, std::array{2.0}, 0, std::array{-1.0}), std::exp(-2) / 2) && near(advection_free(1, std::array{0.0, 0.0}, 0, std::array{0.0, 2.0}), -std::log(2) / (2 * kPi)), "a stream");
    t.expect(near(advection_free(1e-3, std::array{2.0, 0.0}, 0, std::array{3.0, 0.0}), 1 / std::sqrt(4 * kPi * 1e-3 * 3 * 2), 1e-4), "a thin wake");
    // A = diag(4, 1): x is measured in units of 2.
    t.expect(near(anisotropic_free({2, 2, {4, 0, 0, 1}}, 0.0, std::array{4.0, 0.0}), -std::log(2) / (4 * kPi)) && near(anisotropic_free({2, 2, {2, 1, 1, 2}}, 4.0, std::array{0.5, -0.5}), kK0 * 0.0 + helmholtz_free(2, 4, std::sqrt(0.5)).value_or(0.0) / std::sqrt(3)), "crystals");
    t.expect(anisotropic_free({2, 2, {1, 2, 2, 1}}, 0.0, std::array{1.0, 0.0}) == kDomain && anisotropic_free({2, 2, {1, 0.5, 0, 1}}, 0.0, std::array{1.0, 0.0}) == kDomain, "no positive matrix");
}

auto waves(TestContext& t) -> void {
    const auto is = [](const Result<RetardedValue>& g, double shell, double inside) { return g.transform([&](const RetardedValue& v) { return std::abs(v.shell - shell) <= 1e-15 * std::abs(shell) && std::abs(v.inside - inside) <= 4e-15 * std::abs(inside); }) == true; };
    t.expect(is(wave_free(1, {.speed = 2}, 1, 1), 0, 1) && is(wave_free(2, {.speed = 2}, 1, 1), 0, 1 / (kPi * std::sqrt(3))) && is(wave_free(3, {.speed = 2}, 1, 1), 1 / (4 * kPi), 0) && is(wave_free(1, {.speed = 2}, 1, 3), 0, 0), "waves");
    // Klein and Gordon at c t = 5, r = 3 with xi = 4 and m xi = 1.
    const WaveMedium heavy{.mass = 1.0 / 16};
    t.expect(is(wave_free(1, heavy, 5, 3), 0, kJ0 / 2) && is(wave_free(2, heavy, 5, 3), 0, std::cos(1) / (8 * kPi)) && is(wave_free(3, heavy, 5, 3), 1 / (12 * kPi), -kJ1 / (64 * kPi)), "Klein and Gordon");
    // The telegraph: damping 1/2 gives the rate 1/4 and the growth 1/4.
    const WaveMedium line{.damping = 0.5};
    t.expect(is(wave_free(1, line, 5, 3), 0, std::exp(-1.25) * kI0 / 2) && is(wave_free(3, line, 5, 3), std::exp(-0.75) / (12 * kPi), std::exp(-1.25) * kI1 / (64 * kPi)), "telegraph");
    // A source that is switched on: in three dimensions the field follows it with a delay, on the line it is c / 2 times its integral.
    const auto step = [](double) { return 3.0; };
    t.expect(near(wave_of_source(3, {.speed = 2}, step, 5, 4), 3 / (16 * kPi), 1e-12) && near(wave_of_source(1, {.speed = 2}, step, 5, 4), 9.0, 1e-12) && near(wave_of_source(2, {.speed = 2}, step, 5, 4), 3 / (2 * kPi) * std::acosh(2.5), 1e-11) && wave_of_source(3, {.speed = 2}, step, 1, 4) == 0.0, "sources");
    t.expect(wave_free(4, {}, 1, 1) == std::unexpected(MathError::domain_error) || !wave_free(4, {}, 1, 1), "four dimensions");
    t.expect(!wave_free(3, {}, 1, 0) && !wave_free(1, {.speed = 0}, 1, 1) && !wave_free(1, {.damping = -1}, 1, 1) && wave_of_source(1, {}, {}, 1, 1) == kDomain, "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.free_green").test("static kernels", static_kernels).test("with a wave number", with_a_wave_number).test("diffusion", diffusion).test("waves", waves).run(); }
