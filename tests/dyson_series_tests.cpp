// Tests for nimblecas.dyson_series. References: matrices of two states by hand, the known exponential of two coupled levels, and the T-matrix of two delta potentials
// from nimblecas.point_interactions, which is computed another way.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.dyson_series;
import nimblecas.point_interactions;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);

using Rows = std::vector<std::vector<Z>>;

auto matrix(const Rows& rows) -> DenseMatrix { return DenseMatrix::from_rows(rows).value_or(DenseMatrix{}); }
auto close(const DenseMatrix& a, const DenseMatrix& b, double error = 1e-14) -> bool {
    return a.rows() == b.rows() && a.cols() == b.cols() && std::ranges::all_of(a.minus(b).entries(), [&](Z d) { return std::abs(d) <= error; });
}
auto near(const Result<DenseMatrix>& got, const DenseMatrix& want, double error = 1e-14) -> bool { return got.transform([&](const DenseMatrix& v) { return close(v, want, error); }) == true; }
auto near(const Result<DenseMatrix>& got, const Rows& want, double error = 1e-14) -> bool { return near(got, matrix(want), error); }
auto sum_of(const std::vector<DenseMatrix>& terms) -> DenseMatrix {
    return std::ranges::fold_left(terms | std::views::drop(1), terms.front(), [](const DenseMatrix& sum, const DenseMatrix& t) { return sum.plus(t); });
}

// Two levels 1 and -1 coupled by 0.5, at E = 3: G0 = diag(1/2, 1/4), det(E - H) = 8 - 1/4.
const DenseMatrix kFree = matrix({{0.5, 0.0}, {0.0, 0.25}});
const DenseMatrix kCoupling = matrix({{0.0, 0.5}, {0.5, 0.0}});

auto two_levels(TestContext& t) -> void {
    const DenseMatrix green = matrix({{4 / 7.75, 0.5 / 7.75}, {0.5 / 7.75, 2 / 7.75}});
    t.expect(near(resolvent_matrix(matrix({{1.0, 0.5}, {0.5, -1.0}}), 3), green) && near(dyson_green(kFree, kCoupling), green), "the whole Green function");
    // T = V / (1 - 1/32) on and off the diagonal: V G0 V = diag(1/16, 1/8).
    t.expect(near(transition_matrix(kFree, kCoupling), {{0.0625 / 0.96875, 0.5 / 0.96875}, {0.5 / 0.96875, 0.125 / 0.96875}}), "the T-matrix");
    t.expect(resolvent_matrix(matrix({{1.0, 0.0}, {0.0, 2.0}}), 1) == kDomain && dyson_green(kFree, matrix({{1.0}})) == kDomain && transition_matrix({}, {}) == kDomain && resolvent_matrix(matrix({{1.0, 2.0}}), 1) == kDomain && resolvent_matrix(DenseMatrix(1, 1, {std::numeric_limits<double>::infinity()}), 1) == kDomain, "refused");
}

auto series(TestContext& t) -> void {
    // G0 V has the eigenvalues +-sqrt(1/32).
    t.expect(born_radius(kFree, kCoupling).transform([](double r) { return std::abs(r - std::sqrt(1.0 / 32)) < 1e-15; }) == true, "the radius");
    t.expect(born_terms(kFree, kCoupling, 2).transform([](const auto& all) { return all.size() == 3 && close(all[0], kCoupling) && close(all[1], matrix({{0.0625, 0.0}, {0.0, 0.125}})) && close(all[2], matrix({{0.0, 1.0 / 64}, {1.0 / 64, 0.0}})); }) == true, "the first terms");
    t.expect(near(born_terms(kFree, kCoupling, 30).transform(sum_of), transition_matrix(kFree, kCoupling).value_or(DenseMatrix{})) && near(dyson_terms(kFree, kCoupling, 30).transform(sum_of), dyson_green(kFree, kCoupling).value_or(DenseMatrix{})), "their sums");
    t.expect(born_terms(kFree, kCoupling, -1) == kDomain && dyson_terms(kFree, kCoupling, 1001) == kDomain, "orders");
}

auto delta_potentials(TestContext& t) -> void {
    // On the line G0 between the centers is -i m / k exp(i k |x - y|) and V the matrix of the strengths.
    const double k = 1.3;
    const Z own = Z{0, -1 / k};
    const Z other = own * std::polar(1.0, k * 0.75);
    const PointInteractions p{.centers = {{0}, {0.75}}, .strengths = {-2, 0.5}};
    t.with(point_t_matrix(p, k * k / 2), "centers", [&](const DenseMatrix& want) { t.expect(near(transition_matrix(matrix({{own, other}, {other, own}}), matrix({{-2.0, 0.0}, {0.0, 0.5}})), want), "two centers"); });
}

auto in_time(TestContext& t) -> void {
    // Without H0 the terms are (-i g t)^n / n! times 1 or the coupling.
    const double x = 0.5 * 0.8;
    t.expect(time_ordered_terms(DenseMatrix(2, 2), kCoupling, 0.8, 3).transform([&](const auto& all) {
        return all.size() == 4 && close(all[0], matrix({{1.0, 0.0}, {0.0, 1.0}})) && close(all[1], matrix({{0.0, Z{0, -x}}, {Z{0, -x}, 0.0}})) && close(all[2], matrix({{-x * x / 2, 0.0}, {0.0, -x * x / 2}})) && close(all[3], matrix({{0.0, Z{0, x * x * x / 6}}, {Z{0, x * x * x / 6}, 0.0}}));
    }) == true, "terms");
    // Two levels +-1 coupled by g = 0.5: the amplitude of the other one is -i g sin(w t) / w with w = sqrt(1 + g^2), for a long time too.
    const double w = std::sqrt(1.25);
    const double time = 6;
    t.expect(time_ordered_terms(matrix({{1.0, 0.0}, {0.0, -1.0}}), kCoupling, time, 40).transform(sum_of).transform([&](const DenseMatrix& u) { return std::abs(u(0, 1) - Z{0, -0.5 * std::sin(w * time) / w}) < 1e-13 && std::abs(u(0, 0) - Z{std::cos(w * time), -std::sin(w * time) / w}) < 1e-13; }) == true, "Rabi");
    t.expect(time_ordered_terms(kCoupling, kCoupling, 1, 256) == kDomain && time_ordered_terms(kCoupling, matrix({{1.0}}), 1, 1) == kDomain && time_ordered_terms(kCoupling, kCoupling, -1, 0).has_value(), "sizes");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.dyson_series").test("two levels", two_levels).test("series", series).test("delta potentials", delta_potentials).test("in time", in_time).run(); }
