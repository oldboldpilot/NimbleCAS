// Tests for nimblecas.quantum_stochastic. The decaying atom and the Weyl operators are the first examples of
// Parthasarathy, "An Introduction to Quantum Stochastic Calculus"; the values are worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.complex;
import nimblecas.cmatrix;
import nimblecas.quantum_stochastic;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto c(std::int64_t re, std::int64_t im = 0, std::int64_t d = 1) -> Complex { return Complex::make(Rational::make(re, d).value_or(Rational::from_int(-987654321)), Rational::make(im, d).value_or(Rational::from_int(-987654321))); }
auto m(std::vector<std::vector<Complex>> rows) -> ComplexMatrix { return ComplexMatrix::from_rows(std::move(rows)).transform([&](const auto& value) -> ComplexMatrix { return value; }).value_or(ComplexMatrix{}); }
auto scalar(Complex v) -> ComplexMatrix { return m({{v}}); }
// dN_ab for one channel and a system of dimension 1.
auto unit(std::size_t a, std::size_t b) -> QuantumDifferential {
    OperatorBlock block(2, std::vector<ComplexMatrix>(2, scalar(c(0))));
    block.at(a).at(b) = scalar(c(1));
    return {.coefficients = block};
}

auto table(TestContext& t) -> void {
    const auto time = unit(0, 0);
    const auto creation = unit(1, 0);
    const auto annihilation = unit(0, 1);
    const auto exchange = unit(1, 1);
    const QuantumDifferential zero{.coefficients = OperatorBlock(2, std::vector<ComplexMatrix>(2, scalar(c(0))))};
    t.expect(quantum_ito_product(annihilation, creation) == time, "dA dA+ = dt");
    t.expect(quantum_ito_product(creation, annihilation) == zero, "dA+ dA = 0");
    t.expect(quantum_ito_product(exchange, creation) == creation && quantum_ito_product(annihilation, exchange) == annihilation && quantum_ito_product(exchange, exchange) == exchange, "the exchange");
    t.expect(quantum_ito_product(time, creation) == zero && quantum_ito_product(annihilation, annihilation) == zero, "the others");
    t.expect(quantum_adjoint(creation) == annihilation && quantum_adjoint(exchange) == exchange, "adjoints");
}
// An atom of two levels, 0 the upper one, that decays at the rate 1 into the field.
auto atom() -> OpenSystem {
    return {.scattering = {{ComplexMatrix::identity(2)}}, .coupling = {m({{c(0), c(0)}, {c(1), c(0)}})}, .hamiltonian = m({{c(3), c(0)}, {c(0), c(0)}})};
}
auto systems(TestContext& t) -> void {
    t.with(unitary_equation(atom()), "unitary_equation gives a value", [&](const auto& f) {
        t.expect(f.coefficients.front().front() == m({{c(-1, -6, 2), c(0)}, {c(0), c(0)}}) && f.coefficients.at(1).at(1) == ComplexMatrix::zero(2, 2), "the equation");
        t.expect(is_unitary_equation(f) == true && open_system(f) == atom(), "and back");
    });
    const auto upper = m({{c(1), c(0)}, {c(0), c(0)}});
    t.expect(heisenberg_generator(atom(), upper) == m({{c(-1), c(0)}, {c(0), c(0)}}), "the upper level decays");
    const auto mixed = m({{c(1, 0, 2), c(1, 0, 2)}, {c(1, 0, 2), c(1, 0, 2)}});
    t.expect(master_equation(atom(), mixed) == m({{c(-1, 0, 2), c(-1, -6, 4)}, {c(-1, 6, 4), c(1, 0, 2)}}), "the coherence decays at half the rate");
    // The Weyl operator: dW = (z dA+ - conj(z) dA - |z|^2 / 2 dt) W.
    const OpenSystem weyl{.scattering = {{scalar(c(1))}}, .coupling = {scalar(c(1, 2))}, .hamiltonian = scalar(c(0))};
    t.with(unitary_equation(weyl), "unitary_equation gives a value", [&](const auto& w) {
        t.expect(w.coefficients.front().front() == scalar(c(-5, 0, 2)) && w.coefficients.front().back() == scalar(c(-1, 2)), "a displacement");
    });
    // Two displacements add, with the phase Im(conj(z2) z1) as energy.
    const OpenSystem other{.scattering = {{scalar(c(1))}}, .coupling = {scalar(c(3))}, .hamiltonian = scalar(c(0))};
    t.with(series_connection(weyl, other), "series_connection gives a value", [&](const auto& both) {
        t.expect(both.coupling.front() == scalar(c(4, 2)) && both.hamiltonian == scalar(c(6)), "two displacements");
    });
    const OpenSystem closed{.scattering = {}, .coupling = {}, .hamiltonian = m({{c(0), c(0, -1)}, {c(0, 1), c(0)}})};
    t.expect_that(unitary_equation(closed), [&](const auto& value) {
        return is_unitary_equation(value) == true && heisenberg_generator(closed, upper) == m({{c(0), c(-1)}, {c(-1), c(0)}});
    }, "no channel");
}
auto refusals(TestContext& t) -> void {
    auto bad = atom();
    bad.hamiltonian = m({{c(0), c(1)}, {c(0), c(0)}});
    const auto wrong = std::unexpected(MathError::domain_error);
    t.expect(unitary_equation(bad) == wrong && heisenberg_generator(bad, ComplexMatrix::identity(2)) == wrong, "H is not its adjoint");
    bad = atom();
    bad.scattering = {{m({{c(1), c(1)}, {c(0), c(1)}})}};
    t.expect(unitary_equation(bad) == wrong, "S is not unitary");
    t.expect(open_system(unit(1, 0)) == wrong && is_unitary_equation(unit(1, 0)) == false, "not unitary");
    t.expect(is_unitary_equation({}) == wrong && quantum_flow(unit(0, 0), ComplexMatrix::identity(2)) == wrong && master_equation({}, {}) == wrong, "sizes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.quantum_stochastic").test("table", table).test("systems", systems).test("refusals", refusals).run();
}
