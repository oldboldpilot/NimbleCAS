// Tests for nimblecas.robust_control. The levels come from SLICOT (slycot 0.7.1: sb10ad, sb10dd, ab13md) and from
// the linear matrix inequalities of Gahinet and Apkarian solved with cvxpy 1.10 and Clarabel; the least H2 norms
// from a minimization over all controllers of order 3 with scipy 1.18.1.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_matrix;
import nimblecas.linear_systems;
import nimblecas.robust_control;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::design;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Rows = std::vector<std::vector<double>>;
using Complex = std::complex<double>;
constexpr double kInf = std::numeric_limits<double>::infinity();

auto close(double a, double b, double relative) -> bool { return std::abs(a - b) <= relative * std::abs(b); }

auto plant(const Rows& a, const Rows& d, double dt = 0.0) -> Result<ControlledPlant> {
    return zip_results(lti::from_rows(a), lti::from_rows({{1, 0, 0}, {0, 0.5, 1}, {1, 0, 0.5}}), lti::from_rows({{1, 0, 0}, {0, 0, 0}, {0, 1, 1}}), lti::from_rows(d))
        .and_then(unpacked([&](const RealMatrix& am, const RealMatrix& b, const RealMatrix& c, const RealMatrix& dm) { return lti::make_state_space(am, b, c, dm, dt); }))
        .transform([](const lti::StateSpace& s) { return ControlledPlant{.system = s, .controls = 1, .measurements = 1}; });
}
const Rows kContinuous{{-1, 2, 0}, {0.5, 1, -1}, {0, 1, -2}};
const Rows kDiscrete{{0.9, 0.2, 0}, {-0.1, 1.1, 0.3}, {0, 0.1, 0.5}};
const Rows kDirect{{0.2, 0.1, 0}, {0.3, 0.4, 1}, {0.1, 1, 0.3}};

// The norm that the design states is the one of the loop closed with its controller.
auto consistent(const ControlledPlant& p, const ControllerDesign& d) -> bool {
    return close_loop(p, d.controller).and_then([](const lti::StateSpace& s) { return lti::hinf_norm(s); }).transform([&](const lti::HinfNorm& h) { return close(h.norm, d.norm, 1e-6); }).value_or(false);
}

auto h_infinity(TestContext& t) -> void {
    const auto check = [&](const Result<ControlledPlant>& given, double level, std::string_view what) {
        t.with(given, what, [&](const ControlledPlant& p) {
            t.expect_that(hinf_controller(p, 1e-7), [&](const ControllerDesign& d) { return close(d.level, level, 1e-5) && d.norm <= d.level * (1.0 + 1e-6) && consistent(p, d); },
                          std::format("{}: the least level", what));
            t.expect_that(hinf_controller_at(p, 2.0 * level), [&](const ControllerDesign& d) { return d.norm < 2.0 * level && consistent(p, d); }, std::format("{}: a level twice as high", what));
            t.expect(!hinf_controller_at(p, 0.999 * level), std::format("{}: below the least level", what));
        });
    };
    check(plant(kContinuous, kDirect), 2.36502, "continuous");
    check(plant(kDiscrete, kDirect, 1.0), 5.15160, "discrete");
    // Nothing from w to z in the third column of D12: rank 0.
    t.with(plant(kContinuous, {{0.2, 0.1, 0}, {0.3, 0.4, 0}, {0.1, 1, 0.3}}), "without D12", [&](const ControlledPlant& p) {
        t.expect_error(hinf_controller(p), MathError::domain_error, "D12 without full rank");
    });
}

auto h_two(TestContext& t) -> void {
    const auto norm = [](const ControlledPlant& p, const ControllerDesign& d) { return close_loop(p, d.controller).and_then([](lti::StateSpace s) {
        s.d = s.dt > 0.0 ? s.d : RealMatrix(s.d.rows(), s.d.cols());
        return lti::h2_norm(s);
    }); };
    t.with(plant(kDiscrete, kDirect, 1.0), "discrete", [&](const ControlledPlant& p) {
        t.expect_that(h2_controller(p), [&](const ControllerDesign& d) { return close(d.norm, 1.8949058687671, 1e-9) && close(norm(p, d).value_or(0.0), d.norm, 1e-9); }, "discrete time");
    });
    // D11 = -D12 g D21 with g = -1/2: only that feedback makes the norm finite.
    t.with(plant(kContinuous, {{0, 0, 0}, {0.05, 0.5, 1}, {0.1, 1, 0.3}}), "continuous", [&](const ControlledPlant& p) {
        t.expect_that(h2_controller(p), [&](const ControllerDesign& d) { return close(d.norm, 3.0748814805176, 1e-9) && close(norm(p, d).value_or(0.0), d.norm, 1e-9); }, "continuous time");
    });
    t.with(plant(kContinuous, kDirect), "continuous", [&](const ControlledPlant& p) { t.expect_error(h2_controller(p), MathError::domain_error, "a direct term that no feedback removes"); });
}

auto shapes(TestContext& t) -> void {
    t.with(plant(kContinuous, kDirect), "plant", [&](ControlledPlant p) {
        const auto wrong = lti::make_state_space(RealMatrix(1, 1), RealMatrix(1, 2), RealMatrix(1, 1), RealMatrix(1, 2)).and_then([&](const lti::StateSpace& k) { return close_loop(p, k); });
        t.expect_error(wrong, MathError::domain_error, "a controller with two inputs");
        // u = K y with K = 1 / D22 has no solution.
        const auto singular = lti::make_state_space(RealMatrix(1, 1), RealMatrix(1, 1), RealMatrix(1, 1), RealMatrix(1, 1, {1.0 / 0.3})).and_then([&](const lti::StateSpace& k) { return close_loop(p, k); });
        t.expect_error(singular, MathError::domain_error, "a loop without a solution");
        p.controls = 3;
        t.expect_error(h2_controller(p), MathError::domain_error, "no input left for w");
        p.controls = 0;
        t.expect_error(hinf_controller(p), MathError::domain_error, "no controls");
    });
}

// --- mu ------------------------------------------------------------------------------------------

using Blocks = std::vector<UncertaintyBlock>;
constexpr auto kReal = Uncertainty::real_repeated;
constexpr auto kNumber = Uncertainty::complex_repeated;
constexpr auto kFull = Uncertainty::full;

auto example() -> DenseMatrix {
    const Complex i{0.0, 1.0};
    return DenseMatrix(4, 4, {1.0 + 0.5 * i, 0.3, -0.2 * i, 0.4, 0.2, -0.8 + 0.1 * i, 0.5, 0.1 * i, 0.7 * i, 0.2, 0.6, -0.3, 0.1, 0.4 * i, 0.2, 0.9 - 0.2 * i});
}
// A perturbation of the size 1/lower, of the shape of the blocks, for which 1 - m delta has a kernel.
auto proves(const DenseMatrix& m, const Blocks& blocks, const MuResult& r) -> bool {
    const DenseMatrix& d = r.perturbation;
    if (d.rows() != m.rows()) {
        return false;
    }
    std::size_t at = 0;
    bool shaped = true;
    for (const UncertaintyBlock& b : blocks) {
        for (std::size_t i = 0; i < m.rows(); ++i) {
            for (std::size_t j = at; j < at + b.size; ++j) {
                const bool inside = i >= at && i < at + b.size;
                const bool scalar = i == j ? d.at(i, j) == d.at(at, at) : d.at(i, j) == 0.0;
                shaped = shaped && (inside ? b.kind == kFull || (scalar && (b.kind == kNumber || d.at(i, j).imag() == 0.0)) : d.at(i, j) == 0.0);
            }
        }
        at += b.size;
    }
    // Both numbers through the real matrix of twice the size.
    const auto values = [](const DenseMatrix& a) {
        const std::size_t n = a.rows();
        RealMatrix e(2 * n, 2 * n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                e(i, j) = e(n + i, n + j) = a.at(i, j).real();
                e(n + i, j) = a.at(i, j).imag();
                e(i, n + j) = -a.at(i, j).imag();
            }
        }
        return lti::thin_svd(e).transform([](const lti::SingularValues& s) { return std::pair{s.s.front(), s.s.back()}; }).value_or(std::pair{0.0, 1.0});
    };
    return shaped && close(values(d).first, 1.0 / r.lower, 1e-10) && values(DenseMatrix::identity(m.rows()).plus(m.times(d), -1.0)).second < 1e-9;
}

auto bounds(TestContext& t) -> void {
    const DenseMatrix m = example();
    struct Case {
        Blocks blocks;
        double upper;  // of ab13md, which stops within about 1e-3
        std::string_view what;
    };
    for (const Case& c : {Case{{{kFull, 1}, {kFull, 1}, {kFull, 1}, {kFull, 1}}, 1.4958651, "four numbers"}, Case{{{kFull, 2}, {kFull, 2}}, 1.5132506, "two full blocks"},
                          Case{{{kReal, 1}, {kReal, 1}, {kFull, 2}}, 1.3703783, "two real numbers and a full block"},
                          Case{{{kReal, 1}, {kReal, 1}, {kReal, 1}, {kReal, 1}}, 1.2701614, "four real numbers"},
                          Case{{{kReal, 1}, {kNumber, 1}, {kReal, 1}, {kFull, 1}}, 1.3008438, "real and complex numbers"}}) {
        t.with(mu(m, c.blocks), c.what, [&](const MuResult& r) {
            t.expect(r.upper <= c.upper * (1.0 + 1e-6) && r.upper >= c.upper * (1.0 - 5e-3), std::format("{}: upper bound {} against {}", c.what, r.upper, c.upper));
            t.expect(r.lower <= r.upper && proves(m, c.blocks, r), std::format("{}: lower bound {}", c.what, r.lower));
        });
    }
    // Up to three full blocks the scalings reach mu (Packard and Doyle 1993).
    t.expect_that(mu(m, Blocks{{kFull, 2}, {kFull, 2}}), [](const MuResult& r) { return r.lower >= r.upper * (1.0 - 1e-6); }, "two full blocks: the bounds meet");
    t.expect_that(mu(m, Blocks{{kFull, 4}}), [&](const MuResult& r) { return close(r.lower, r.upper, 1e-9); }, "one full block: the largest singular value");
}

auto repeated(TestContext& t) -> void {
    // One number repeated for the whole matrix: the spectral radius; a real one: the largest real eigenvalue.
    // m = [2 5; 0 -3] has -3 and 2, and [1 2; -2 1] has 1 +- 2i.
    const DenseMatrix triangular(2, 2, {2.0, 5.0, 0.0, -3.0});
    const DenseMatrix turning(2, 2, {1.0, 2.0, -2.0, 1.0});
    const auto both = [&](const DenseMatrix& m, const Blocks& b, double value, std::string_view what) {
        t.expect_that(mu(m, b), [&](const MuResult& r) { return close(r.upper, value, 1e-5) && close(r.lower, value, 1e-9) && proves(m, b, r); }, what);
    };
    both(triangular, {{kNumber, 2}}, 3.0, "spectral radius");
    both(triangular, {{kReal, 2}}, 3.0, "largest real eigenvalue");
    both(turning, {{kNumber, 2}}, std::sqrt(5.0), "a complex pair");
    t.expect_that(mu(turning, Blocks{{kReal, 2}}), [](const MuResult& r) { return r.lower == 0.0 && r.perturbation.rows() == 0 && r.upper < 1e-3; }, "no real perturbation");
    t.expect_that(mu(DenseMatrix(3, 3), Blocks{{kReal, 1}, {kFull, 2}}), [](const MuResult& r) { return r.lower == 0.0 && r.upper == 0.0; }, "the zero matrix");
    t.expect_error(mu(turning, Blocks{{kFull, 1}}), MathError::domain_error, "blocks that do not fill the matrix");
    t.expect_error(mu(turning, Blocks{{kFull, 3}}), MathError::domain_error, "a block that is too large");
    t.expect_error(mu(DenseMatrix::identity(21), Blocks{{kFull, 21}}), MathError::not_implemented, "21 rows");
}

auto ranges(TestContext& t) -> void {
    // 1 / (s^2 + s/10 + 1): the peak is 2 / (z sqrt(4 - z^2)) with z = 1/10, at w^2 = 1 - z^2/2.
    const auto resonance = zip_results(lti::from_rows({{0, 1}, {-1, -0.1}}), lti::from_rows({{0}, {1}}), lti::from_rows({{1, 0}}), lti::from_rows({{0}}))
        .and_then(unpacked([](const RealMatrix& a, const RealMatrix& b, const RealMatrix& c, const RealMatrix& d) { return lti::make_state_space(a, b, c, d); }));
    t.with(resonance, "system", [&](const lti::StateSpace& s) {
        const double peak = 2.0 / (0.1 * std::sqrt(4.0 - 0.01));
        t.expect_that(mu_over_range(s, Blocks{{kFull, 1}}, 0.0, kInf, 1e-3), [&](const MuPeak& p) {
            return close(p.lower, peak, 1e-9) && close(p.frequency, std::sqrt(1.0 - 0.005), 1e-4) && p.upper >= peak && p.upper <= peak * 1.0011;
        }, "the peak over all frequencies");
        // 1 / (1 - w^2 + ...) is real only at 0, where it is 1, and at infinity.
        t.expect_that(mu_over_range(s, Blocks{{kReal, 1}}, 0.0, kInf, 1e-2), [](const MuPeak& p) { return close(p.lower, 1.0, 1e-9) && p.frequency == 0.0 && p.upper >= 1.0 && p.upper < 1.5; },
                      "a real number: only the static gain counts");
        t.expect_that(mu_over_range(s, Blocks{{kReal, 1}}, 0.5, 2.0, 1e-2), [](const MuPeak& p) { return p.lower == 0.0 && p.upper < 0.2; }, "a real number away from 0");
        t.expect_error(mu_over_range(s, Blocks{{kFull, 1}}, 2.0, 1.0), MathError::domain_error, "an empty range");
        // Sampled with a hold, the peak lies between the same frequencies.
        t.with(lti::c2d(s, 0.5, lti::Discretization::tustin), "discrete", [&](const lti::StateSpace& z) {
            t.expect_that(mu_over_range(z, Blocks{{kFull, 1}}, 0.0, std::numbers::pi / 0.5, 1e-3), [&](const MuPeak& p) {
                return close(p.lower, peak, 1e-9) && close(p.frequency, 4.0 * std::atan(std::sqrt(0.995) / 4.0), 1e-4) && p.upper <= peak * 1.0011;
            }, "Tustin's map keeps the peak");
        });
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.robust_control")
        .test("H-infinity", h_infinity)
        .test("H2", h_two)
        .test("shapes", shapes)
        .test("bounds of mu", bounds)
        .test("repeated numbers", repeated)
        .test("ranges of frequencies", ranges)
        .run();
}
