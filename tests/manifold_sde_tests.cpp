// Tests for nimblecas.manifold_sde. The expected values are worked by hand from the generators.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.linear_systems;
import nimblecas.ratpoly.rational;
import nimblecas.rng;
import nimblecas.stochastic_calculus;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_points;
import nimblecas.manifold_sde;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using testing::expect_values;

namespace {

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto spheres(TestContext& t) -> void {
    t.with(sphere_brownian_motion({"x", "y", "z"}), "sphere_brownian_motion gives a value", [&](const auto& sphere) {
        t.expect(stays_on_level_set(sphere, e("x^2 + y^2 + z^2 - 1")) == true, "it stays on the sphere of radius 1");
        t.expect(stays_on_level_set(sphere, e("x^2 + y^2 + z^2 - 2")) == false, "but not on that of radius sqrt(2)");
        t.with(convert_integral(sphere, Rational{}), "convert_integral gives a value", [&](const auto& ito) {
            // On the sphere the drift is -(n - 1) x / 2 = -x; off it there is a factor.
            const auto drift = substitute(ito.drift.front(), Expr::symbol("z"), e("(1 - x^2 - y^2)^(1/2)"));
            expect_values(t, drift, "-x", "the drift in the form of Ito", 0.5);
        });
        // The same equation read as one of Ito leaves the sphere.
        auto wrong = sphere;
        wrong.alpha = Rational{};
        t.expect(stays_on_level_set(wrong, e("x^2 + y^2 + z^2 - 1")) == false, "the form of the integral matters");
        t.expect(sphere_decay_rate(3, 1) == 1.0 && sphere_decay_rate(3, 2) == 3.0 && sphere_decay_rate(2, 3) == 4.5, "l (l + n - 2) / 2");
        t.expect(!sphere_decay_rate(1, 1) && !sphere_brownian_motion({"x"}) && !sphere_brownian_motion({"x", "x"}), "no sphere");
        t.expect(stays_on_level_set(sphere, e("2")) == std::unexpected(MathError::domain_error), "a constant");
    });
}
auto walks(TestContext& t) -> void {
    // The mean of the height over 20000 walks to the time 1/2 in 20 steps, against exp(-1/2).
    auto rng = Rng::seeded(8);
    double sum = 0.0;
    double squares = 0.0;
    const double count = 20000;
    for (int k = 0; k < 20000; ++k) {
        std::vector<double> x{0.0, 0.0, 1.0};
        for (int i = 0; i < 20; ++i) {
            t.with(draw_sphere_step(x, 0.025, rng), "draw_sphere_step gives a value", [&](const auto& value) {
                x = value;
            });
        }
        sum += x.back();
        squares += x.back() * x.back();
    }
    const double mean = sum / count;
    const double error = std::sqrt((squares / count - mean * mean) / count);
    // The mean of one step is exp(-h) up to h^2 / 3, so the bias at 1/2 is below 0.005.
    t.expect(std::abs(mean - std::exp(-0.5)) < 0.005 + 4 * error, std::format("height {} +- {}", mean, error));
    // P_2: (3 E z^2 - 1) / 2 = exp(-3/2).
    t.expect(std::abs(1.5 * squares / count - 0.5 - std::exp(-1.5)) < 0.02, "the second harmonic");
}
auto groups(TestContext& t) -> void {
    t.with(rotation_generators(3), "rotation_generators gives a value", [&](const auto& value) {
        const GroupEquation rotations{.drift = lti::zeros(3, 3), .noise = value};
        t.with(group_mean(rotations, 0.7), "group_mean gives a value", [&](const auto& mean) {
            t.expect(std::abs(mean.at(1, 1) - std::exp(-0.7)) < 1e-14 && std::abs(mean.at(0, 1)) < 1e-14, "the mean rotation is exp(-t)");
        });
        // Rotations of the plane commute: the step is a turn by the angle dw.
        t.with(rotation_generators(2), "rotation_generators gives a value", [&](const auto& value) {
            const GroupEquation plane{.drift = lti::zeros(2, 2), .noise = value};
            t.with(group_step(plane, lti::identity(2), 1.0, std::vector<double>{0.5}), "group_step gives a value", [&](const auto& turn) {
                t.expect(std::abs(turn.at(0, 1) - std::sin(0.5)) < 1e-15 && std::abs(turn.at(0, 0) - std::cos(0.5)) < 1e-15, "a turn");
            });
            auto rng = Rng::seeded(4);
            double sum = 0.0;
            for (int k = 0; k < 4000; ++k) {
                t.with(draw_group_end(rotations, lti::identity(3), 0.7, 10, rng), "draw_group_end gives a value", [&](const auto& value) {
                    sum += value.at(0, 0);
                });
            }
            t.expect(std::abs(sum / 4000 - std::exp(-0.7)) < 0.03 + 0.02, std::format("the mean of the draws {}", sum / 4000));
            t.expect(!group_mean(rotations, -1.0) && !group_step(rotations, lti::identity(2), 1.0, std::vector<double>(3, 0.0)) && !draw_group_end(plane, lti::identity(2), 1.0, 0, rng) &&
                         !rotation_generators(0) && !group_mean({}, 1.0), "arguments");
        });
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.manifold_sde").test("spheres", spheres).test("walks", walks).test("groups", groups).run();
}
