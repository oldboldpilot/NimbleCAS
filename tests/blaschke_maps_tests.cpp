// Tests for nimblecas.blaschke_maps with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The maps are checked against direct products and the theory (degree n has n - 1 critical points); Nevanlinna-Pick against Pick's theorem.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.testing;
import nimblecas.blaschke_maps;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using C = std::complex<double>;
auto make(std::vector<C> zeros, C rotation = {1.0, 0.0}) -> FiniteBlaschke { return blaschke(std::move(zeros), rotation).value_or(FiniteBlaschke{}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.blaschke_maps")
        .test("maps",
              [](TestContext& t) {
                  const auto b = make({{0.5, 0.0}, {0.0, 0.3}});
                  t.expect_eq(blaschke_degree(b), std::size_t{2}, "degree 2");
                  // B(0) = rotation * product (-a_k) = (-0.5)(-0.3 i) = 0.15 i.
                  t.expect_that(blaschke_value(b, {0.0, 0.0}), [](C v) { return std::abs(v - C{0.0, 0.15}) < 1e-14; }, "B(0)");
                  // On the circle |B| = 1.
                  t.expect_that(blaschke_value(b, {std::cos(1.0), std::sin(1.0)}), [](C v) { return std::abs(std::abs(v) - 1.0) < 1e-13; }, "the circle goes to the circle");
                  t.expect_that(blaschke_value(make({{0.5, 0.0}}), {0.5, 0.0}), [](C v) { return std::abs(v) < 1e-14; }, "B at its zero is 0");
                  t.expect_error(blaschke({{1.0, 0.0}}), MathError::domain_error, "a zero on the circle");
                  t.expect_error(blaschke({{0.5, 0.0}}, {2.0, 0.0}), MathError::domain_error, "a rotation not of modulus 1");
                  t.expect_error(blaschke_value(b, {std::numeric_limits<double>::infinity(), 0.0}), MathError::domain_error, "not finite");
              })
        .test("derivative_and_critical",
              [](TestContext& t) {
                  const auto b = make({{0.5, 0.0}, {-0.5, 0.0}});
                  // B(z) = (z^2 - 1/4)/(1 - z^2/4); B'(0) = 0 by symmetry, the single critical point.
                  t.expect_that(blaschke_derivative(b, {0.0, 0.0}), [](C v) { return std::abs(v) < 1e-12; }, "B'(0) = 0");
                  t.with(blaschke_critical_points(b), "critical points", [&](const std::vector<C>& c) {
                      t.expect(c.size() == 1 && std::abs(c.front()) < 1e-9, "one, at the origin");
                  });
                  // A degree-1 Blaschke product has no critical point.
                  t.expect_eq(blaschke_critical_points(make({{0.3, 0.1}})).transform([](const auto& v) { return v.size(); }), std::size_t{0}, "degree 1: none");
                  // A degree-3 product has two critical points, both inside.
                  t.with(blaschke_critical_points(make({{0.5, 0.0}, {0.0, 0.5}, {-0.4, 0.2}})), "degree 3", [&](const std::vector<C>& c) {
                      t.expect(c.size() == 2 && std::ranges::all_of(c, [](C z) { return std::abs(z) < 1.0; }), "two inside the disc");
                  });
                  // Each critical point really is a zero of B'.
                  t.with(blaschke_critical_points(b), "a critical point", [&](const std::vector<C>& c) {
                      t.expect_that(blaschke_derivative(b, c.front()), [](C v) { return std::abs(v) < 1e-9; }, "B' = 0 there");
                  });
              })
        .test("composition",
              [](TestContext& t) {
                  const auto outer = make({{0.4, 0.0}});
                  const auto inner = make({{0.0, 0.3}, {-0.2, 0.0}});
                  const C z{0.1, 0.2};
                  t.expect_that(zip_results(blaschke_compose(outer, inner, z), blaschke_value(inner, z).and_then([&](C w) { return blaschke_value(outer, w); })),
                                [](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) < 1e-14; }, "B_outer(B_inner(z))");
                  t.expect_that(blaschke_compose(outer, inner, {std::cos(2.0), std::sin(2.0)}), [](C v) { return std::abs(std::abs(v) - 1.0) < 1e-12; }, "the circle stays on the circle");
              })
        .test("nevanlinna_pick",
              [](TestContext& t) {
                  const std::array<C, 2> points{C{0.0, 0.0}, C{0.5, 0.0}};
                  // Data from a Blaschke product is always solvable, and when there are n points from a degree < n product, uniquely.
                  const auto b = make({{0.3, 0.0}});
                  const std::array<C, 2> on_b{blaschke_value(b, points[0]).value_or(C{}), blaschke_value(b, points[1]).value_or(C{})};
                  t.expect_that(nevanlinna_pick(points, on_b), [](const NevanlinnaPick& p) { return p.solvable && p.unique && p.degree == 1; }, "two points of a degree-1 product: unique, degree 1");
                  // A single point to a value gives the Pick matrix 1 x 1, positive, so solvable but not unique (many interpolants).
                  t.expect_that(nevanlinna_pick(std::array<C, 1>{C{0.0, 0.0}}, std::array<C, 1>{C{0.5, 0.0}}), [](const NevanlinnaPick& p) { return p.solvable && !p.unique; }, "one point: solvable, not unique");
                  // Sending 0 to 0 and 0.5 to a value of modulus > the Schwarz-Pick bound is not solvable.
                  t.expect_that(nevanlinna_pick(points, std::array<C, 2>{C{0.0, 0.0}, C{0.9, 0.0}}), [](const NevanlinnaPick& p) { return !p.solvable; }, "beyond Schwarz-Pick: not solvable");
                  t.expect_that(pick_matrix(points, on_b), [](const auto& m) { return m.size() == 2 && std::abs(m[0][1] - std::conj(m[1][0])) < 1e-14; }, "the Pick matrix is Hermitian");
                  t.expect_error(nevanlinna_pick(points, std::array<C, 2>{C{0.0, 0.0}, C{1.5, 0.0}}), MathError::domain_error, "a value outside the disc");
                  t.expect_error(pick_matrix(std::array<C, 2>{C{0.2, 0.0}, C{0.2, 0.0}}, std::array<C, 2>{C{}, C{}}), MathError::domain_error, "two equal points");
              })
        .run();
}
