// Tests for nimblecas.convex_gauge. The values follow by hand: the cube and the cross polytope are polar to each other,
// and the 3-norm of (3, 4, 5) is 6 because 27 + 64 + 125 = 216.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.reader;
import nimblecas.complex_expressions;
import nimblecas.convex_gauge;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto matrix_of_rows(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }

auto q(std::int64_t n, std::int64_t d = 1) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }
auto v(std::initializer_list<std::int64_t> numbers) -> RationalVector { return numbers | std::views::transform(Rational::from_int) | std::ranges::to<RationalVector>(); }
auto is(const Result<std::optional<Expr>>& r, std::string_view want) -> bool {
    return r && *r && real_form(**r) == parse(want).and_then([](const Expr& e) { return real_form(e); });
}
auto infinite(const Result<std::optional<Expr>>& r) -> bool { return r && !*r; }

const HalfSpaces kCube{{v({1, 0, 0}), v({-1, 0, 0}), v({0, 1, 0}), v({0, -1, 0}), v({0, 0, 1}), v({0, 0, -1})}, v({1, 1, 1, 1, 1, 1})};
const HalfSpaces kWedge{{v({1, 1}), v({-1, 0}), v({0, -1})}, v({2, 0, 0})};  // a triangle with a corner at 0

auto polytopes(TestContext& t) -> void {
    t.expect(is(minkowski_gauge(kCube, v({2, -5, 3})), "5") && is(support_value(kCube, v({2, -5, 3})), "10"), "the cube");
    const auto octahedron = polar_body(kCube);
    t.expect(octahedron && is(minkowski_gauge(*octahedron, v({2, -5, 3})), "10") && is(support_value(*octahedron, v({2, -5, 3})), "5"), "and its polar set");
    t.expect(is(minkowski_gauge(kWedge, v({1, 3})), "2") && infinite(minkowski_gauge(kWedge, v({-1, 3}))), "0 on the boundary");
    t.expect(infinite(support_value(HalfSpaces{{v({1, 0})}, v({1})}, v({0, 1}))), "a half plane");
    t.expect(is(minkowski_gauge(PointHull{{v({4, 0}), v({0, 4}), v({-1, -1})}}, v({1, 1})), "1/2") && infinite(minkowski_gauge(PointHull{{v({1, 0})}}, v({0, 1}))), "hulls");
    const auto corners = polytope_corners(kWedge);
    t.expect(corners == std::vector<RationalVector>{v({0, 0}), v({0, 2}), v({2, 0})}, "corners of the triangle");
    t.expect(polytope_corners(kCube).transform([](const auto& c) { return c.size(); }) == 8UZ, "corners of the cube");
    const auto facets = octahedron.and_then([](const ConvexBody& b) { return hull_facets(std::get<PointHull>(b)); });
    t.expect(facets && facets->rows.size() == 8 && std::ranges::contains(facets->rows, v({1, -1, 1})), "facets of the octahedron");
    // 20 rows in 8 dimensions: 125970 choices of 8 rows.
    HalfSpaces many;
    for (std::size_t k = 0; k < 20; ++k) {
        RationalVector row = v({0, 0, 0, 0, 0, 0, 0, 0});
        row.at(k / 2 % 8) = Rational::from_int(k % 2 == 0 ? 1 : -1);
        many.rows.push_back(row);
        many.bounds.push_back(Rational::from_int(static_cast<std::int64_t>(k / 16) + 1));
    }
    t.expect(polytope_corners(many) == std::unexpected(MathError::not_implemented), "too many choices of rows");
    t.expect(!hull_facets(PointHull{{v({1, 0}), v({0, 1})}}) && polytope_corners(HalfSpaces{{v({1, 0})}, v({1})}).error_or(MathError::overflow) == MathError::domain_error, "unbounded");
    t.expect(polar_body(kWedge).error_or(MathError::overflow) == MathError::not_implemented, "an unbounded polar set");
}

auto round_bodies(TestContext& t) -> void {
    const QuadricBody ellipse{matrix_of_rows({v({2, 1}), v({1, 3})})};
    t.expect(is(minkowski_gauge(ellipse, v({1, 1})), "sqrt(7)") && is(support_value(ellipse, v({1, 1})), "sqrt(3/5)"), "an ellipse");
    t.expect(is(minkowski_gauge(NormBall{3, q(3)}, v({3, -4, 5})), "6"), "the 3-norm");
    t.expect(is(support_value(NormBall{2, q(3)}, v({1, 1})), "2^(2/3)"), "its dual, the 3/2-norm");
    t.expect(is(minkowski_gauge(NormBall{2, std::nullopt}, v({3, -4})), "4") && is(support_value(NormBall{2, std::nullopt}, v({3, -4})), "7"), "the maximum norm");
    t.expect(is(minkowski_gauge(NormBall{2, q(2)}, v({3, -4})), "5") && is(minkowski_gauge(NormBall{2, q(3)}, v({0, 0})), "0"), "Euclid's norm, and 0");
    const auto refused = [](const ConvexBody& b, const RationalVector& x) { return minkowski_gauge(b, x).error_or(MathError::overflow) == MathError::domain_error; };
    t.expect(refused(NormBall{2, q(1, 2)}, v({1, 1})) && refused(QuadricBody{matrix_of_rows({v({1, 2}), v({2, 1})})}, v({1, 1})) &&
                 refused(QuadricBody{matrix_of_rows({v({2, 1}), v({0, 2})})}, v({1, 1})) && refused(kCube, v({1, 1})) && refused(HalfSpaces{{v({1})}, v({-1})}, v({1})) &&
                 refused(PointHull{{v({1}), v({1, 2})}}, v({1})),
             "no convex body");
}

auto norms(TestContext& t) -> void {
    t.expect(is_norm_gauge(kCube) == true && is_norm_gauge(kWedge) == false && is_norm_gauge(NormBall{4, q(5, 2)}) == true, "norms");
    t.expect(is_norm_gauge(PointHull{{v({1, 0}), v({0, 1}), v({-1, -1})}}) == false, "a triangle around 0 is not symmetric");
    t.expect(is_norm_gauge(PointHull{{v({1, 1}), v({-1, -1})}}) == false && is_norm_gauge(PointHull{{v({1, 1}), v({-1, -1}), v({1, 0}), v({-1, 0})}}) == true, "a segment and a parallelogram");
}

auto membership(TestContext& t) -> void {
    const auto disc = [](std::span<const double> x) { return std::hypot(x[0], x[1]) <= 2.0; };
    const auto g = gauge_from_membership(disc, std::vector<double>{3.0, 4.0});
    t.expect(g && g->lower <= 2.5 * (1 + 1e-15) && g->upper >= 2.5 * (1 - 1e-15) && g->upper - g->lower < 3e-12, "a disc of radius 2");
    const auto strip = [](std::span<const double> x) { return std::abs(x[0]) <= 1.0; };
    t.expect(gauge_from_membership(strip, std::vector<double>{0.0, 1.0}).transform([](const GaugeBounds& b) { return b.lower; }) == 0.0, "along a strip");
    t.expect(gauge_from_membership([](std::span<const double> x) { return x[0] <= 0.0; }, std::vector<double>{1.0}).error_or(MathError::overflow) == MathError::not_converged &&
                 gauge_from_membership([](std::span<const double> x) { return x[0] > 1.0; }, std::vector<double>{1.0}).error_or(MathError::overflow) == MathError::domain_error,
             "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.convex_gauge").test("polytopes", polytopes).test("round bodies", round_bodies).test("norms", norms).test("membership", membership).run(); }
