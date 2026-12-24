// Tests for nimblecas.quantum_states. Reference values: hand derivations from the definitions, the
// textbook states (Bell, Werner), and Sommerfeld's formula evaluated with mpmath at 30 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.quantum_states;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using cd = std::complex<double>;

namespace {

constexpr cd i_unit{0.0, 1.0};
auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
auto matrix(const std::vector<std::vector<cd>>& rows) -> StateMatrix { return StateMatrix::from_rows(rows).value_or(StateMatrix{}); }
auto same(const StateMatrix& a, const StateMatrix& b) -> double { return add(a, b.scaled(-1)).transform([&](const auto& value) -> double { return value.size(); }).value_or(std::nan("")); }
auto bell() -> StateMatrix { return pure_state(std::array<cd, 4>{1, 0, 0, 1}).value_or(StateMatrix{}); }
// p |Phi+><Phi+| + (1 - p) / 4.
auto werner(double p) -> StateMatrix { return add(bell().scaled(p), StateMatrix::identity(4).scaled((1 - p) / 4)).value_or(StateMatrix{}); }

auto matrices(TestContext& t) -> void {
    const auto y = matrix({{0, -i_unit}, {i_unit, 0}});
    t.with(hermitian_spectrum(y), "hermitian_spectrum gives a value", [&](const auto& s) {
        near(t, s.values.at(0), -1, 1e-15, "Pauli y");
    });
    t.with(hermitian_function(y, [](double e) { return std::polar(1.0, -e * std::numbers::pi / 4); }), "hermitian_function gives a value", [&](const auto& half) {
        const double r = std::numbers::sqrt2 / 2;
        near(t, same(half, matrix({{r, -r}, {r, r}})), 0, 1e-15, "a rotation by pi/2");
    });
    t.with(tensor_product(y, y), "tensor_product gives a value", [&](const auto& value) {
        near(t, value.at(0, 3).real(), -1, 0, "y x y");
    });
    t.expect(!hermitian_spectrum(matrix({{0, 1}, {0, 0}})), "not Hermitian");
    // To the shared matrix and back.
    t.expect(StateMatrix::from_matrix(y.matrix()) == Result<StateMatrix>{y} && y.matrix() == DenseMatrix(2, 2, {0, -i_unit, i_unit, 0}), "the same entries");
    t.expect_error(StateMatrix::from_matrix(DenseMatrix(2, 3)), MathError::domain_error, "not square");
    t.expect_error(StateMatrix::from_matrix(DenseMatrix(513, 513)), MathError::overflow, "dimension 513");
    t.expect_error(StateMatrix::from_rows({{1, 2}, {3}}), MathError::domain_error, "rows of unequal length");
    // The state (|01> + 2 |10>) / sqrt 5 has the coefficients 2 / sqrt 5 and 1 / sqrt 5.
    t.with(schmidt_coefficients(std::array<cd, 4>{0, 1 / std::sqrt(5.0), 2 / std::sqrt(5.0), 0}, 2, 2), "schmidt_coefficients gives a value", [&](const auto& c) {
        near(t, c.at(0), 2 / std::sqrt(5.0), 1e-15, "the larger coefficient");
        near(t, c.at(1), 1 / std::sqrt(5.0), 1e-15, "the smaller one");
    });
}
auto states(TestContext& t) -> void {
    const auto rho = matrix({{0.75, 0}, {0, 0.25}});
    near(t, von_neumann_entropy(rho), 2 - 0.75 * std::log2(3.0), 1e-15, "entropy");
    near(t, purity(rho), 0.625, 1e-15, "purity");
    t.with(von_neumann_entropy(rho), "von_neumann_entropy gives a value", [&](const auto& value) {
        near(t, relative_entropy(rho, StateMatrix::identity(2).scaled(0.5)), 1 - value, 1e-15, "to the mixed state");
    });
    t.with(pure_state(std::array<cd, 2>{1, 1}), "pure_state gives a value", [&](const auto& plus) {
        near(t, fidelity(rho, plus), 0.5, 1e-14, "<+|rho|+>");
        near(t, trace_distance(matrix({{1, 0}, {0, 0}}), plus), std::numbers::sqrt2 / 2, 1e-15, "sqrt(1 - F)");
        // H = diag(0, 1), T = 1/ln 3: weights 3/4 and 1/4.
        t.with(thermal_state(matrix({{0, 0}, {0, 1}}), 1 / std::log(3.0)), "thermal_state gives a value", [&](const auto& value) {
            near(t, same(value, rho), 0, 1e-15, "thermal");
        });
        t.expect(!relative_entropy(plus, matrix({{1, 0}, {0, 0}})) && !purity(matrix({{2, 0}, {0, -1}})), "infinite, or not a state");
    });
}
auto entanglement(TestContext& t) -> void {
    near(t, concurrence(bell()), 1, 1e-12, "Bell");
    near(t, entanglement_of_formation(bell()), 1, 1e-10, "one ebit");
    near(t, negativity(bell(), 2, 2), 0.5, 1e-14, "negativity");
    near(t, mutual_information(bell(), 2, 2), 2, 1e-12, "mutual information");
    // Werner: C = (3p - 1)/2 and N = C/2 above p = 1/3, and 0 below.
    near(t, concurrence(werner(0.8)), 0.7, 1e-12, "Werner");
    near(t, negativity(werner(0.8), 2, 2), 0.35, 1e-13, "Werner");
    near(t, concurrence(werner(0.3)), 0, 0, "separable");
    t.with(schmidt_coefficients(std::array<cd, 6>{3, 0, 0, 0, 4, 0}, 2, 3), "schmidt_coefficients gives a value", [&](const auto& s) {
        near(t, s.at(0), 0.8, 1e-15, "Schmidt");
        near(t, s.at(1), 0.6, 1e-15, "Schmidt");
    });
}
auto channels(TestContext& t) -> void {
    t.with(pure_state(std::array<cd, 2>{1, 1}), "pure_state gives a value", [&](const auto& plus) {
        t.with(depolarizing_channel(1).and_then([&](const auto& value) { return apply_channel(value, plus); }), "depolarizing_channel gives a value", [&](const auto& got) {
            near(t, same(got, StateMatrix::identity(2).scaled(0.5)), 0, 1e-15, "all lost");
        });
        t.with(amplitude_damping_channel(0.36).and_then([&](const auto& value) { return apply_channel(value, plus); }), "amplitude_damping_channel gives a value", [&](const auto& got) {
            near(t, same(got, matrix({{0.68, 0.4}, {0.4, 0.32}})), 0, 1e-15, "damping");
        });
        t.with(phase_damping_channel(0.36).and_then([&](const auto& value) { return apply_channel(value, plus); }), "phase_damping_channel gives a value", [&](const auto& got) {
            near(t, same(got, matrix({{0.5, 0.4}, {0.4, 0.5}})), 0, 1e-15, "dephasing");
        });
        t.with(choi_matrix({StateMatrix::identity(2)}), "choi_matrix gives a value", [&](const auto& value) {
            near(t, value.at(0, 3).real(), 1, 0, "Choi");
        });
        t.expect(!apply_channel({StateMatrix::identity(2), StateMatrix::identity(2)}, plus), "not a channel");
    });
}
auto dynamics(TestContext& t) -> void {
    const auto z = matrix({{1, 0}, {0, -1}});
    t.with(pure_state(std::array<cd, 2>{1, 1}), "pure_state gives a value", [&](const auto& plus) {
        // exp(-i z t): the off-diagonal turns by exp(-2 i t).
        t.with(evolve_state(z, plus, 0.7), "evolve_state gives a value", [&](const auto& value) {
            near(t, std::abs(value.at(0, 1) - 0.5 * std::polar(1.0, -1.4)), 0, 1e-15, "precession");
        });
        // Decay at rate g: population exp(-g t), coherence exp(-g t / 2).
        const std::array jumps{matrix({{0, 1}, {0, 0}}).scaled(std::sqrt(0.3))};
        t.with(lindblad_evolve(z, jumps, plus, 2), "lindblad_evolve gives a value", [&](const auto& later) {
            near(t, later.at(1, 1).real(), 0.5 * std::exp(-0.6), 1e-14, "decay");
            near(t, std::abs(later.at(0, 1) - 0.5 * std::exp(-0.3) * std::polar(1.0, -4.0)), 0, 1e-14, "decoherence");
        });
        t.with(lindblad_steady_state(z, jumps), "lindblad_steady_state gives a value", [&](const auto& value) {
            near(t, same(value, matrix({{1, 0}, {0, 0}})), 0, 1e-12, "the ground state");
        });
    });
    t.expect(!lindblad_steady_state(z, {}), "more than one steady state");
}
// H = a X + b Z with the rates up and down between the levels. The Bloch equations give
// z = (up - down) / G (16 b^2 + G^2) / (16 b^2 + G^2 + 8 a^2) with G = up + down, x = -4 b y / G and
// y = -4 a G z / (16 b^2 + G^2).
auto weak_damping(TestContext& t) -> void {
    const double a = 0.7;
    const double b = 0.3;
    for (const double rate : {1.0, 1e-3, 1e-6, 5e-7, 2e-7, 1e-7}) {
        const std::array jumps{matrix({{0, std::sqrt(rate)}, {0, 0}}), matrix({{0, 0}, {std::sqrt(rate / 3), 0}})};
        const double both = rate + rate / 3;
        const double turn = 16 * b * b + both * both;
        const double z = 0.5 * turn / (turn + 8 * a * a);
        const double y = -4 * a * both * z / turn;
        const double x = -4 * b * y / both;
        const auto rho = lindblad_steady_state(matrix({{b, a}, {a, -b}}), jumps);
        t.expect(rho.has_value(), std::format("rate {}: solved", rate));
        if (rho) {
            near(t, same(*rho, matrix({{(1 + z) / 2, cd{x, -y} / 2.0}, {cd{x, y} / 2.0, (1 - z) / 2}})), 0, 1e-7, std::format("rate {}", rate));
        }
    }
    const std::array lost{matrix({{0, 1e-9}, {0, 0}})};
    t.expect(lindblad_steady_state(matrix({{b, a}, {a, -b}}), lost) == std::unexpected(MathError::domain_error), "a rate of 1e-18 is not told from 0");
}
// The squares of these amplitudes are outside the range of double.
auto extreme_amplitudes(TestContext& t) -> void {
    const auto want = matrix({{0.2, 0.4}, {0.4, 0.8}});
    for (const double scale : {1e-320, 1e-200, 1e-160, 1.0, 1e160, 8e307}) {
        const auto rho = pure_state(std::array<cd, 2>{scale, 2 * scale});
        const double tolerance = scale < 1e-300 ? 1e-3 : 1e-15;  // few digits are left in a subnormal
        t.expect(rho && same(*rho, want) <= tolerance, std::format("amplitudes near {}", scale));
    }
    t.expect(!pure_state(std::array<cd, 2>{0, 0}) && !pure_state(std::array<cd, 2>{1, std::numeric_limits<double>::infinity()}), "refused");
}
auto particles(TestContext& t) -> void {
    t.with(zip_results(fermion_annihilation(2, 0), fermion_annihilation(2, 1)), "fermion_annihilation gives a value", [&](const auto& made) {
        const auto& [c0, c1] = made;
        t.with(zip_results(multiply(c0, c1), multiply(c1, c0)).and_then(unpacked([&](const auto& first, const auto& second) { return add(first, second); })), "zip_results gives a value", [&](const auto& value) {
            near(t, value.size(), 0, 0, "they anticommute");
        });
    });
    // Hopping: single-particle levels -1 and 1, so the energies are -1, 0, 0, 1.
    t.with(fermion_quadratic(matrix({{0, 1}, {1, 0}})).and_then([&](const auto& value) { return hermitian_spectrum(value); }), "fermion_quadratic gives a value", [&](const auto& s) {
        near(t, s.values.at(0), -1, 1e-15, "hopping");
        near(t, s.values.at(3), 1, 1e-15, "hopping");
    });
    t.with(boson_annihilation(5), "boson_annihilation gives a value", [&](const auto& value) {
        near(t, value.at(3, 4).real(), 2, 0, "sqrt 4");
    });
    t.with(dirac_gamma(5), "dirac_gamma gives a value", [&](const auto& g) {
        auto product = StateMatrix::identity(4).scaled(i_unit);
        for (const int mu : {0, 1, 2, 3}) {
            t.with(dirac_gamma(mu).and_then([&](const auto& value) { return multiply(product, value); }), "dirac_gamma gives a value", [&](const auto& got) {
                product = got;
            });
        }
        near(t, same(product, g), 0, 0, "gamma5 = i g0 g1 g2 g3");
    });
    // Sommerfeld: Z = 1, 1s: sqrt(1 - alpha^2) - 1. Z = 92, 1s and 2p1/2.
    constexpr double alpha = 7.2973525643e-3;
    near(t, dirac_hydrogen_level(1, 1, 1), -alpha * alpha / (1 + std::sqrt(1 - alpha * alpha)), 1e-20, "1s");
    near(t, dirac_hydrogen_level(92, 1, 1), std::sqrt(1 - std::pow(92 * alpha, 2)) - 1, 1e-15, "uranium");
    t.expect(!dirac_hydrogen_level(138, 1, 1) && !dirac_gamma(4) && !fermion_annihilation(2, 2), "refused");
    t.with(dirac_spinor(3, {0, 0, 4}, true), "dirac_spinor gives a value", [&](const auto& u) {
        near(t, u.at(0).real(), std::sqrt(8.0), 1e-15, "sqrt(E + m)");
        near(t, u.at(2).real(), std::sqrt(2.0), 1e-15, "p / sqrt(E + m)");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.quantum_states")
        .test("matrices", matrices)
        .test("states", states)
        .test("entanglement", entanglement)
        .test("channels", channels)
        .test("dynamics", dynamics)
        .test("weak_damping", weak_damping)
        .test("extreme_amplitudes", extreme_amplitudes)
        .test("particles", particles)
        .run();
}
