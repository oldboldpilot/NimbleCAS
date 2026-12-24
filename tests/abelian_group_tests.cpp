// Known answers for nimblecas.abelian_group. Sources: hand derivations (the textbook examples
// below can be checked by determinantal divisors) and the structure theorem.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.abelian_group;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::abelian;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto vec(std::initializer_list<std::int64_t> c) -> Vector {
    Vector out;
    for (const std::int64_t v : c) {
        out.push_back(n64(v));
    }
    return out;
}
auto group(std::size_t n, const std::vector<Vector>& relations) -> Result<AbelianGroup> {
    return AbelianGroup::from_relations(n, relations);
}
auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const std::int64_t v : c) {
        out.push_back(BigRational::from_int(v));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}
auto matrix(const std::vector<std::vector<std::int64_t>>& rows) -> BigMatrix {
    std::vector<std::vector<BigRational>> out;
    for (const auto& row : rows) {
        out.emplace_back();
        for (const std::int64_t v : row) {
            out.back().push_back(BigRational::from_int(v));
        }
    }
    return BigMatrix::from_rows(std::move(out)).value_or(BigMatrix{});
}
auto order_of(const AbelianGroup& g, const Vector& x) -> std::optional<BigInt> {
    return g.element_order(x).value_or(std::optional<BigInt>{});
}
auto same(const std::vector<BigRationalPoly>& a, const std::vector<BigRationalPoly>& b) -> bool {
    return std::ranges::equal(a, b, [](const auto& x, const auto& y) { return x.is_equal(y); });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.abelian_group")
        .test("decomposition",
              [](TestContext& t) {
                  // Determinantal divisors 2, 4 and 624, so the factors are 2, 2 and 156.
                  t.with(group(3, {vec({2, 4, 4}), vec({-6, 6, 12}), vec({10, 4, 16})}), "group gives a value", [&](const auto& g) {
                      t.expect(g.invariant_factors() == vec({2, 2, 156}), "invariant factors");
                      t.expect(g.order() == n64(624), "order");
                      t.expect(g.exponent() == n64(156), "exponent");
                      t.expect(g.elementary_divisors() == vec({2, 2, 3, 4, 13}), "prime powers");
                      t.expect(g.to_string() == "Z/2 + Z/2 + Z/156", "string");
                      t.with(group(4, {vec({4, 0, 0, 0}), vec({0, 6, 0, 0})}), "group gives a value", [&](const auto& h) {
                          t.expect(h.to_string() == "Z/2 + Z/12 + Z^2", "Z/4 + Z/6 + Z^2");
                          t.expect(h.rank() == 2 && !h.is_finite() && !h.is_trivial(), "infinite");
                          t.expect(!h.order() && !h.exponent(), "no order");
                      });
                      t.expect_that(group(2, {vec({1, 0}), vec({5, 1})}), [&](const auto& value) { return value.is_trivial(); }, "trivial");
                      t.expect(AbelianGroup{}.to_string() == "0", "no generators");
                      t.expect_that(group(1, {}), [&](const auto& value) { return value.to_string() == "Z"; }, "Z");
                      t.expect_that(AbelianGroup::from_orders(vec({2, 3})), [&](const auto& value) { return value.to_string() == "Z/6"; }, "CRT");
                      t.expect_that(zip_results(AbelianGroup::from_orders(vec({4, 6}), 1), group(3, {vec({2, 0, 0}), vec({0, 12, 0})})), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.is_isomorphic_to(second);
                      }, "isomorphic");
                      t.expect_that(zip_results(AbelianGroup::from_orders(vec({4})), AbelianGroup::from_orders(vec({2, 2}))), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return !first.is_isomorphic_to(second);
                      }, "Z/4 and Z/2 + Z/2");
                      t.expect(!AbelianGroup::from_orders(vec({0})), "order 0");
                      t.expect(!AbelianGroup::from_relations(2, {vec({1})}), "short relation");
                      t.expect(AbelianGroup::from_relations(501, {}) ==
                                   std::unexpected(MathError::not_implemented),
                               "limit");
                      t.expect(g.generators() == 3 && g.relations().size() == 3, "as given");
                  });
              })
        .test("elements",
              [](TestContext& t) {
                  t.with(group(2, {vec({4, 0}), vec({0, 6})}), "group gives a value", [&](const auto& g) {  // Z/2 + Z/12
                      t.expect(order_of(g, vec({1, 0})) == std::optional{n64(4)}, "order 4");
                      t.expect(order_of(g, vec({1, 1})) == std::optional{n64(12)}, "order 12");
                      t.expect(order_of(g, vec({0, 0})) == std::optional{n64(1)}, "identity");
                      t.expect_that(group(1, {}), [&](const auto& value) { return order_of(value, vec({3})) == std::optional<BigInt>{}; }, "infinite");
                      t.expect(g.is_zero(vec({8, -6})) == true, "zero");
                      t.expect(g.equal(vec({5, 1}), vec({1, 7})) == true, "equal");
                      const auto c = g.coordinates(vec({1, 1}));
                      t.expect_that(c, [&](const auto& got) { return g.element(got).transform([&](const auto& value) { return g.equal(value, vec({1, 1})) == true; }).value_or(false); }, "round trip");
                      t.expect(!g.coordinates(vec({1})) && !g.element(vec({1})), "lengths");
                      t.expect_that(g.quotient({vec({1, 0})}), [&](const auto& value) { return value.to_string() == "Z/6"; }, "quotient");
                      t.expect_that(g.subgroup({vec({0, 2})}), [&](const auto& value) { return value.to_string() == "Z/3"; }, "subgroup");
                      t.expect_that(g.subgroup({vec({2, 3}), vec({0, 6})}), [&](const auto& value) { return value.to_string() == "Z/2"; }, "dependent");
                      t.expect_that(group(1, {}).and_then([&](const auto& value) { return direct_sum(g, value); }), [&](const auto& got) {
                          return got.to_string() == "Z/2 + Z/12 + Z";
                      }, "sum");
                  });
              })
        .test("homomorphisms",
              [](TestContext& t) {
                  t.with(zip_results(group(1, {vec({12})}), group(1, {vec({18})})), "group gives a value", [&](const auto& made) {
                      const auto& [z12, z18] = made;
                      t.with(Homomorphism::make(z12, z18, {vec({3})}), "1 -> 3 is well defined", [&](const auto& f) {
                          t.expect(!Homomorphism::make(z12, z18, {vec({1})}), "1 -> 1 is not");
                          t.expect(f.apply(vec({5})) == vec({15}), "apply");
                          t.expect_that(f.kernel(), [&](const auto& value) { return value.to_string() == "Z/2"; }, "kernel");
                          t.expect_that(f.image(), [&](const auto& value) { return value.to_string() == "Z/6"; }, "image");
                          t.expect_that(f.cokernel(), [&](const auto& value) { return value.to_string() == "Z/3"; }, "cokernel");
                          t.expect(f.is_injective() == false && f.is_surjective() == false &&
                                       f.is_isomorphism() == false,
                                   "neither");
                          const auto x = f.preimage(vec({15}));
                          t.expect_that(x, [&](const auto& got) { return got && f.apply(*got).and_then([&](const auto& back) { return z18.equal(back, vec({15})); }) == true; }, "pre");
                          const auto none = f.preimage(vec({1}));
                          t.expect(none && !*none, "not in the image");
                          t.expect(f.source().to_string() == "Z/12" && f.target().to_string() == "Z/18",
                                   "ends");
                          t.with(group(1, {}), "group gives a value", [&](const auto& z) {
                              const auto twice = Homomorphism::make(z, z, {vec({2})});
                              t.expect(twice->is_injective() == true && twice->is_surjective() == false,
                                       "doubling");
                          });
                          t.with(zip_results(group(1, {vec({6})}), group(2, {vec({2, 0}), vec({0, 3})})), "group gives a value", [&](const auto& made) {
                              const auto& [first, second] = made;
                              const auto crt = Homomorphism::make(first,
                                                                  second,
                                                                  {vec({1, 1})});
                              t.expect(crt && crt->is_isomorphism() == true, "Chinese remainders");
                          });
                          const auto gens = f.kernel_generators();
                          t.expect(gens && !gens->empty() &&
                                       std::ranges::all_of(*gens,
                                                           [&](const Vector& k) {
                                                               return f.apply(k).transform([&](const auto& value) { return z18.is_zero(value) ==
                                                                      true; }).value_or(false);
                                                           }),
                                   "kernel generators");
                          t.expect(!f.apply(vec({1, 2})) && !f.preimage(vec({})), "lengths");
                      });
                  });
              })
        .test("polynomial_modules",
              [](TestContext& t) {
                  // diag(2, 2, 3): invariant factors x - 2 and (x - 2)(x - 3).
                  const auto a = matrix({{2, 0, 0}, {0, 2, 0}, {0, 0, 3}});
                  t.with(PolynomialModule::from_matrix(a), "invariant factors", [&](const auto& m) {
                      t.expect(same(m.invariant_factors(), {poly({-2, 1}), poly({6, -5, 1})}), "invariant factors");
                      t.expect(m.dimension() == std::size_t{3} && m.rank() == 0, "dimension");
                      t.expect(m.annihilator().is_equal(poly({6, -5, 1})), "minimal polynomial");
                      const auto parts = m.elementary_divisors();
                      const std::vector<ElementaryDivisor> want{
                          {poly({-3, 1}), 1}, {poly({-2, 1}), 1}, {poly({-2, 1}), 1}};
                      t.expect(parts && std::ranges::equal(*parts, want,
                                                           [](const auto& x, const auto& y) {
                                                               return x.is_equal(y);
                                                           }),
                               "elementary divisors");
                  });
                  t.expect(rational_canonical(a) ==
                               matrix({{2, 0, 0}, {0, 0, -6}, {0, 1, 5}}),
                           "canonical form");
                  const auto jordan = matrix({{2, 1}, {0, 2}});
                  t.expect(are_similar(jordan, matrix({{2, 0}, {0, 2}})) == false, "Jordan");
                  t.expect(are_similar(jordan, matrix({{2, 0}, {7, 2}})) == true, "similar");
                  t.expect(are_similar(jordan, a) == false, "sizes");
                  // Coprime cyclic summands merge: Q[x]/(x) + Q[x]/(x - 1) is cyclic.
                  t.with(PolynomialModule::from_relations(2, {{poly({0, 1}), poly({})}, {poly({}), poly({-1, 1})}}), "merged", [&](const auto& two) {
                      t.expect(same(two.invariant_factors(), {poly({0, -1, 1})}), "merged");
                      t.with(PolynomialModule::from_relations(2, {{poly({0, 2}), poly({})}}), "a free summand", [&](const auto& free) {
                          t.expect(free.rank() == 1 &&
                                   same(free.invariant_factors(), {poly({0, 1})}), "a free summand");
                          t.expect(!free.dimension() && free.annihilator().is_zero(), "not torsion");
                          t.expect(PolynomialModule{}.annihilator().is_equal(poly({1})), "zero module");
                          t.expect(!free.is_isomorphic_to(two), "different");
                      });
                  });
                  t.expect(!PolynomialModule::from_relations(2, {{poly({1})}}), "length");
                  t.expect(!PolynomialModule::from_matrix(matrix({{1, 2}})), "not square");
              })
        .run();
}
