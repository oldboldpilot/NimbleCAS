// Tests for nimblecas.confluent_heun. The table comes from a separate mpmath program: the series written out for every form,
// and a numerical solution of the equation along the line with 25 digits. The special values are functions with other
// definitions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.confluent_heun;
import nimblecas.hypergeometric_functions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

auto close(Complex got, Complex want, double tolerance) -> bool { return std::abs(got - want) <= tolerance * std::abs(want); }
auto near(TestContext& t, const Result<ConfluentHeunPoint>& got, Complex value, Complex derivative, std::string_view what, double tolerance = 4e-16) -> void {
    t.expect_that(got, [&](const ConfluentHeunPoint& p) { return close(p.value, value, tolerance) && close(p.derivative, derivative, tolerance); }, what);
}

auto table(TestContext& t) -> void {
    near(t, confluent_heun_at_zero({ConfluentHeunForm::confluent, 1.5, {2.0, 1.0}, 0.75, 1.25, -0.5}, -2.0), {6.09205944250277185, 1.519505580830210242}, {-3.296814920303348132, -1.725830127229275832}, "confluent");
    near(t, confluent_heun_at_zero({ConfluentHeunForm::confluent, -1.0, 0.5, {0.5, 1.0}, 2.0, 1.0}, {2.0, 1.0}), {0.796244505710877598, 1.884418383643660877}, {-0.7756195755185705875, -0.0397145563957540202}, "confluent");
    near(t, confluent_heun_at_zero({ConfluentHeunForm::biconfluent, 2.0, 1.5, 0.5, {1.0, -1.0}, 0.0}, {1.5, 1.0}), {-39.33488238467402384, -390.0192866142729466}, {-382.5409716834300203, -935.3879689399945404}, "biconfluent");
    near(t, confluent_heun_at_zero({ConfluentHeunForm::triconfluent, 1.0, 2.0, {-1.0, 0.5}, 0.0, 0.0}, 1.5), {0.9943550932871624568, -0.01834906023422728898}, {-0.7511668117672294615, 0.09199921565076326963}, "triconfluent");
    near(t, confluent_heun({ConfluentHeunForm::doubly_confluent, 0.5, {1.0, 1.0}, 1.5, -1.0, 0.0}, {0.5, 1.0, -1.0}, {3.0, 1.0}), {-0.247325925338195899, -0.5507384015631021873}, {-0.1696546988548569256, 0.2019183092520432668}, "doubly_confluent");
    near(t, confluent_heun({ConfluentHeunForm::confluent, 1.0, 3.0, 1.0, -0.5, 2.0}, {2.0, {0.0, 1.0}, 0.5}, {4.0, -1.0}), {-0.06761228249003669087, 0.1553558777378697119}, {0.1267196116659871136, -0.1169616303446354495}, "confluent");
}

auto special_values(TestContext& t) -> void {
    // delta = 0 and q = alpha: M(alpha / epsilon, gamma, -epsilon z).
    t.expect_that(zip_results(confluent_heun_at_zero({ConfluentHeunForm::confluent, 1.0, 1.0, 1.5, 0.0, 2.0}, {0.5, 1.0}), olver_m(0.5, 1.5, {-1.0, -2.0})),
                  [](const auto& v) { return close(std::get<0>(v).value, std::get<1>(v) * std::tgamma(1.5), 1e-15); }, "Kummer's function");
    // epsilon = alpha = 0: F(a, b; gamma; z) with a b = -q and a + b + 1 = gamma + delta.
    t.expect_that(zip_results(confluent_heun_at_zero({ConfluentHeunForm::confluent, -0.375, 0.0, 1.25, 1.0, 0.0}, {-1.0, 2.0}), olver_f(0.5, 0.75, 1.25, {-1.0, 2.0})),
                  [](const auto& v) { return close(std::get<0>(v).value, std::get<1>(v) * std::tgamma(1.25), 1e-15); }, "Gauss's function");
    // gamma = q = 0 in the biconfluent form is Hermite's equation in z + delta: (z + 1)^2 - 1 for alpha = 2.
    near(t, confluent_heun({ConfluentHeunForm::biconfluent, 0.0, 2.0, 0.0, 1.0}, {1.0, 3.0, 4.0}, {2.0, 1.0}), {7.0, 6.0}, {6.0, 2.0}, "He_2");
    // q = alpha = 0: constants, and exp(1 / z - z) = -W for the derivative in the doubly-confluent form with gamma = 0.
    near(t, confluent_heun({ConfluentHeunForm::doubly_confluent, 0.0, 0.0, 0.0, 1.0}, {1.0, 5.0, 0.0}, {2.0, 2.0}), 5.0, 0.0, "a constant");
    t.expect_that(confluent_heun({ConfluentHeunForm::doubly_confluent, 0.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, 2.0), [](const auto& p) { return close(p.derivative, std::exp(-1.5), 1e-15); }, "exp(1 / z - z)");
    near(t, confluent_heun_at_zero({ConfluentHeunForm::confluent, 3.0, 1.0, 1.5, 1.0, 1.0}, 0.0), 1.0, -2.0, "z = 0");
}

auto refusals(TestContext& t) -> void {
    const ConfluentHeunEquation simple{ConfluentHeunForm::confluent, 1.0, 1.0, 1.5, 1.0, 1.0};
    const ConfluentHeunEquation bi{ConfluentHeunForm::biconfluent, 1.0, 1.0, 2.0, 1.0};
    const double nan = std::nan("");
    t.expect_error(confluent_heun_at_zero(simple, 1.0), MathError::domain_error, "at a singular point");
    t.expect_error(confluent_heun_at_zero(simple, 2.0), MathError::domain_error, "a singular point on the line");
    t.expect_error(confluent_heun(simple, {{0.5, -1.0}, 1.0, 1.0}, {1.5, 1.0}), MathError::domain_error, "a singular point on an oblique line");
    t.expect_error(confluent_heun_at_zero(simple, {2.0, 1e-300}), MathError::not_implemented, "a singular point next to the line");
    t.expect_error(confluent_heun_at_zero(bi, 1.0), MathError::domain_error, "gamma = 2");
    t.expect_error(confluent_heun_at_zero({ConfluentHeunForm::confluent, 1.0, 1.0, -1.0, 1.0, 1.0}, 0.5), MathError::domain_error, "gamma = -1");
    t.expect_error(confluent_heun_at_zero({ConfluentHeunForm::doubly_confluent, 1.0, 1.0, 1.0, 1.0}, 0.5), MathError::domain_error, "an irregular singular point");
    t.expect_error(confluent_heun_at_zero({ConfluentHeunForm::triconfluent, 1.0, 1.0, 1.0, 1.0}, 0.5), MathError::domain_error, "a parameter without a place");
    t.expect_error(confluent_heun_at_zero({static_cast<ConfluentHeunForm>(9)}, 0.5), MathError::domain_error, "no form");
    t.expect_error(confluent_heun(simple, {0.5, nan, 1.0}, 0.25), MathError::domain_error, "not finite");
    t.expect_error(confluent_heun({ConfluentHeunForm::triconfluent, 1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, 1e6), MathError::not_implemented, "far away");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.confluent_heun").test("table", table).test("special values", special_values).test("refusals", refusals).run();
}
