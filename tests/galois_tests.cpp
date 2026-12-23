// Known answers for nimblecas.galois. The groups were computed by sympy 1.14
// (sympy.polys.numberfields.galoisgroups.galois_group; its M20 is F20); the discriminants are the
// classical formulas for binomials and trinomials.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.permutation_group;
import nimblecas.galois;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::galois;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto ints(std::initializer_list<std::int64_t> c) -> std::vector<BigInt> {
    std::vector<BigInt> out;
    for (const std::int64_t v : c) {
        out.push_back(n64(v));
    }
    return out;
}
auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const std::int64_t v : c) {
        out.push_back(BigRational::from_int(v));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}
struct Case {
    BigRationalPoly f;
    std::string_view name;
    std::int64_t order;
    bool solvable;
};
auto check(TestContext& t, const std::vector<Case>& cases) -> void {
    for (const auto& c : cases) {
        const auto g = galois_group(c.f);
        t.expect(g && g->name == c.name && g->order == n64(c.order) && g->solvable == c.solvable &&
                     g->group.order() == g->order && !g->proof.empty(),
                 std::format("{} is {} (got {})", c.f.to_string(), c.name,
                             g ? g->name : std::string{to_string_view(g.error())}));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.galois")
        .test("low_degrees",
              [](TestContext& t) {
                  check(t, {{poly({5, 1}), "1", 1, true},
                            {poly({-2, 0, 1}), "C2", 2, true},
                            {poly({-2, 0, 0, 1}), "S3", 6, true},
                            {poly({-1, -3, 0, 1}), "C3", 3, true},
                            {poly({1, -4, 4, 1}), "S3", 6, true}});
              })
        .test("quartics",
              [](TestContext& t) {
                  check(t, {{poly({-2, 0, 0, 0, 1}), "D4", 8, true},
                            {poly({1, 0, 0, 0, 1}), "V4", 4, true},
                            {poly({1, 0, -10, 0, 1}), "V4", 4, true},
                            {poly({1, 1, 1, 1, 1}), "C4", 4, true},
                            {poly({2, 0, 4, 0, 1}), "C4", 4, true},
                            {poly({5, 5, 0, 0, 1}), "C4", 4, true},
                            {poly({3, 3, 0, 0, 1}), "D4", 8, true},
                            {poly({12, 8, 0, 0, 1}), "A4", 12, true},
                            {poly({-1, -1, 0, 0, 1}), "S4", 24, true},
                            {poly({-3, 3, -4, -1, 1}), "S4", 24, true}});
              })
        .test("quintics",
              [](TestContext& t) {
                  check(t, {{poly({-1, -1, 0, 0, 0, 1}), "S5", 120, false},
                            {poly({16, 20, 0, 0, 0, 1}), "A5", 60, false},
                            {poly({-2, 0, 0, 0, 0, 1}), "F20", 20, true},
                            {poly({12, 15, 0, 0, 0, 1}), "F20", 20, true},
                            {poly({12, -5, 0, 0, 0, 1}), "D5", 10, true},
                            {poly({44, 11, 0, 0, 0, 1}), "D5", 10, true},
                            {poly({1, 3, -3, -4, 1, 1}), "C5", 5, true},
                            {poly({979, 2310, -55, -110, 0, 1}), "C5", 5, true},
                            {poly({-25, 0, 50, -25, 0, 1}), "C5", 5, true},
                            {poly({-1, 0, 1, 0, 0, 1}), "S5", 120, false},
                            {poly({2, 1, -4, 3, 1, 1}), "S5", 120, false}});
                  t.expect(is_solvable_by_radicals(poly({-1, -1, 0, 0, 0, 1})) == false, "x^5-x-1");
                  t.expect(is_solvable_by_radicals(poly({-2, 0, 0, 0, 0, 1})) == true, "x^5-2");
              })
        .test("rational_coefficients",
              [](TestContext& t) {
                  // (x/2)^3 - 2, scaled.
                  const auto f = BigRationalPoly::from_coeffs(
                      {BigRational::from_int(-2), BigRational::from_int(0),
                       BigRational::from_int(0),
                       *BigRational::make(n64(1), n64(8))});
                  t.expect(integral_form(f) == ints({-16, 0, 0, 1}), "integral form");
                  const auto g = galois_group(f);
                  t.expect(g && g->name == "S3" && g->polynomial == ints({-16, 0, 0, 1}) &&
                               g->discriminant == n64(-6912),
                           "S3");
                  const auto half = BigRationalPoly::from_coeffs(
                      {*BigRational::make(n64(-1), n64(2)), BigRational::from_int(0),
                       BigRational::from_int(1)});
                  t.expect(integral_form(half) == ints({-2, 0, 1}), "x^2 - 1/2");
              })
        .test("pieces",
              [](TestContext& t) {
                  // disc(x^n + a x + b) for n = 5: 5^5 b^4 + 4^4 a^5.
                  t.expect(discriminant(ints({3, 2, 0, 0, 0, 1})) == n64(3125 * 81 + 256 * 32),
                           "trinomial");
                  t.expect(discriminant(ints({-2, 0, 0, 1})) == n64(-108), "x^3 - 2");
                  t.expect(discriminant(ints({7, 1})) == n64(1), "linear");
                  // The roots 1, 2, 3: x1 x2 takes the values 2, 3, 6.
                  t.expect(resolvent(ints({-6, 11, -6, 1}), {{1, 1, 0}}) ==
                               ints({-36, 36, -11, 1}),
                           "resolvent");
                  t.expect(integer_roots(ints({-36, 36, -11, 1})) == ints({2, 3, 6}), "roots");
                  t.expect(integer_roots(ints({0, 0, -4, 0, 1})) == ints({-2, 0, 2}), "repeated");
                  t.expect(is_irreducible(poly({4, 0, 0, 0, 1})) == false,
                           "x^4 + 4 (Sophie Germain)");
                  t.expect(is_irreducible(poly({1, 0, 0, 0, 1})) == true, "x^4 + 1");
                  t.expect(is_irreducible(poly({1, 1, 0, 0, 0, 1})) == false,
                           "x^5+x+1 = (x^2+x+1)(x^3-x^2+1)");
                  t.expect(is_irreducible(poly({2, 3, 1})) == false, "(x+1)(x+2)");
              })
        .test("errors",
              [](TestContext& t) {
                  t.expect(galois_group(poly({1})) == std::unexpected(MathError::domain_error), "constant");
                  t.expect(galois_group(poly({})) == std::unexpected(MathError::domain_error), "zero");
                  t.expect(galois_group(poly({4, 0, 0, 0, 1})) == std::unexpected(MathError::domain_error),
                           "reducible");
                  t.expect(galois_group(poly({1, 0, 0, 0, 0, 0, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "degree 6");
                  t.expect(!discriminant(ints({1, 2})), "not monic");
                  t.expect(!resolvent(ints({-2, 0, 1}), {{1}}), "exponent count");
                  t.expect(!resolvent(ints({-2, 0, 1}), {{5, 0}}), "exponent size");
                  t.expect(!integer_roots(ints({1, 2})), "not monic");
              })
        .run();
}
