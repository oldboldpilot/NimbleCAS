// Tests for nimblecas.clifford_blades with known answers, worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_blades;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto cl(std::size_t p, std::size_t q = 0, std::size_t z = 0) -> CliffordAlgebra { return CliffordAlgebra::make({p, q, z}).value_or(CliffordAlgebra{}); }
auto ex(const CliffordAlgebra& a, const std::map<std::uint32_t, std::int64_t>& terms, std::int64_t denominator = 1) -> E {
    std::map<std::uint32_t, BigRational> exact;
    for (const auto& [m, v] : terms) {
        exact.emplace(m, r(v, denominator));
    }
    return E::from_terms(a, exact).value_or(E{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.clifford_blades")
        .test("which_elements_are_blades",
              [](TestContext& t) {
                  const auto a = cl(4);
                  t.expect(!is_blade(ex(a, {{3, 1}, {12, 1}})), "e12 + e34");
                  t.expect(is_blade(ex(a, {{3, 1}, {5, 1}, {6, 1}})), "e12 + e13 + e23: every bivector of three dimensions");
                  t.expect(is_blade(ex(a, {{0, 5}})) && !is_blade(ex(a, {})), "5, but not 0");
                  t.expect(!is_blade(ex(a, {{0, 1}, {1, 1}})), "1 + e1");
                  t.expect(is_blade(ex(a, {{7, 1}, {14, 2}})), "a vector times I");
              })
        .test("factors",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_eq(blade_factors(ex(a, {{3, 1}, {5, 1}, {6, 1}})), std::vector{ex(a, {{1, 1}, {2, 1}}), ex(a, {{1, -1}, {4, 1}})}, "(e1 + e2) ^ (e3 - e1)");
                  t.with(orthogonal_blade_factors(ex(a, {{3, 1}, {5, 1}, {6, 1}})), "orthogonal ones", [&](const std::vector<E>& v) {
                      t.expect(v.size() == 2 && v.front().multiply(v.back()) == ex(a, {{3, 1}, {5, 1}, {6, 1}}), "their product");
                  });
                  t.expect_error(blade_factors(ex(a, {{0, 2}})), MathError::domain_error, "a number has none");
                  t.expect_eq(blade_space(ex(a, {{3, 7}})), std::vector<std::vector<BigRational>>{{r(1), r(0), r(0)}, {r(0), r(1), r(0)}}, "the plane e12");
                  t.expect_eq(blade_of_space(a, {{r(1), r(0), r(0)}, {r(2), r(0), r(0)}}), ex(a, {{1, 1}}), "a line from two vectors");
                  t.expect_eq(blade_of_space(a, {}), ex(a, {{0, 1}}), "no vectors");
                  t.expect_error(blade_of_space(a, {{r(1)}}), MathError::domain_error, "one component");
              })
        .test("join_and_meet",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_eq(blade_meet(ex(a, {{3, 2}}), ex(a, {{6, -3}})), ex(a, {{2, 1}}), "the planes e12 and e23 meet in e2");
                  t.expect_eq(blade_join(ex(a, {{3, 2}}), ex(a, {{6, -3}})), ex(a, {{7, 1}}), "and span the space");
                  t.expect_eq(blade_meet(ex(a, {{1, 1}}), ex(a, {{2, 1}})), ex(a, {{0, 1}}), "two lines");
                  t.expect_eq(blade_join(ex(a, {{3, 1}}), ex(a, {{1, 1}, {2, 1}})), ex(a, {{3, 1}}), "a line in a plane");
                  t.expect_error(blade_meet(ex(cl(4), {{3, 1}, {12, 1}}), ex(cl(4), {{1, 1}})), MathError::domain_error, "no blade");
                  // The same in a null space.
                  t.expect_eq(blade_meet(ex(cl(0, 0, 3), {{3, 1}}), ex(cl(0, 0, 3), {{6, 1}})), ex(cl(0, 0, 3), {{2, 1}}), "without a form");
              })
        .test("projection",
              [](TestContext& t) {
                  const auto a = cl(3);
                  const E v = ex(a, {{1, 1}, {2, 2}, {4, 3}});
                  t.expect_eq(project_onto_blade(v, ex(a, {{3, 5}})), ex(a, {{1, 1}, {2, 2}}), "onto e12");
                  t.expect_eq(reject_from_blade(v, ex(a, {{3, 5}})), ex(a, {{4, 3}}), "the rest");
                  t.expect_eq(reflect_in_blade(v, ex(a, {{3, 5}})), ex(a, {{1, 1}, {2, 2}, {4, -3}}), "in the mirror e12");
                  t.expect_eq(project_onto_blade(ex(a, {{1, 1}}), ex(a, {{1, 1}, {2, 1}})), ex(a, {{1, 1}, {2, 1}}, 2), "onto the diagonal");
                  t.expect_error(project_onto_blade(v, ex(cl(3), {})), MathError::domain_error, "onto 0");
                  t.expect_error(project_onto_blade(ex(cl(1, 1), {{1, 1}}), ex(cl(1, 1), {{1, 1}, {2, 1}})), MathError::division_by_zero, "onto a null line");
              })
        .run();
}
