// Known answers for nimblecas.numberfield. Discriminants, indices and the (f, e) of the primes
// were computed by sympy 1.14 (round_two, prime_decomp). Class numbers and fundamental units of
// quadratic fields were computed by Dirichlet's analytic class number formula and by a search for
// the least solution of t^2 - D u^2 = +-4. x^3 + x^2 - 2x + 8 is Dedekind's example of an index divisor.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.numberfield;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::nf;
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
using Shape = std::vector<std::pair<std::size_t, std::size_t>>;  // (f, e)

auto shape(const Field& k, std::int64_t p) -> Shape {
    Shape out;
    if (const auto primes = k.factor_prime(n64(p))) {
        for (const auto& q : *primes) {
            out.emplace_back(q.residue_degree, q.ramification);
        }
    }
    return out;
}

struct Ring {
    std::vector<BigInt> f;
    std::int64_t disc;
    std::int64_t index;
    std::array<Shape, 4> primes;  // above 2, 3, 5, 7
};

auto rings() -> std::vector<Ring> {
    return {
        {ints({8, -2, 1, 1}), -503, 2,
         {Shape{{1, 1}, {1, 1}, {1, 1}}, {{3, 1}}, {{1, 1}, {2, 1}}, {{3, 1}}}},
        {ints({-2, 0, 0, 1}), -108, 1, {Shape{{1, 3}}, {{1, 3}}, {{1, 1}, {2, 1}}, {{3, 1}}}},
        {ints({-10, 0, 0, 1}), -300, 3, {Shape{{1, 3}}, {{1, 1}, {1, 2}}, {{1, 3}}, {{3, 1}}}},
        {ints({-1, -1, 0, 1}), -23, 1,
         {Shape{{3, 1}}, {{3, 1}}, {{1, 1}, {2, 1}}, {{1, 1}, {2, 1}}}},
        {ints({-12, 0, 0, 1}), -972, 2, {Shape{{1, 3}}, {{1, 3}}, {{1, 1}, {2, 1}}, {{3, 1}}}},
        {ints({-19, 0, 0, 1}), -1083, 3,
         {Shape{{1, 1}, {2, 1}}, {{1, 1}, {1, 2}}, {{1, 1}, {2, 1}}, {{3, 1}}}},
        {ints({1, -2, -1, 1}), 49, 1, {Shape{{3, 1}}, {{3, 1}}, {{3, 1}}, {{1, 3}}}},
        {ints({-12, 0, 0, 0, 1}), -1728, 16,
         {Shape{{1, 4}}, {{1, 4}}, {{4, 1}}, {{2, 1}, {2, 1}}}},
        {ints({9, 0, 0, 0, 1}), 2304, 9,
         {Shape{{1, 4}}, {{2, 2}}, {{1, 1}, {1, 1}, {1, 1}, {1, 1}}, {{2, 1}, {2, 1}}}},
        {ints({-1, -1, 0, 0, 0, 1}), 2869, 1,
         {Shape{{2, 1}, {3, 1}}, {{5, 1}}, {{5, 1}}, {{2, 1}, {3, 1}}}},
        {ints({-175, 0, 0, 1}), -33075, 5,
         {Shape{{1, 1}, {2, 1}}, {{1, 3}}, {{1, 3}}, {{1, 3}}}},
    };
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.numberfield")
        .test("rings_of_integers",
              [](TestContext& t) {
                  for (const auto& r : rings()) {
                      const auto k = Field::make(r.f);
                      t.expect(k && k->discriminant() == n64(r.disc) && k->index() == n64(r.index),
                               std::format("disc {}", r.disc));
                      if (!k) {
                          continue;
                      }
                      for (std::size_t i = 0; i < 4; ++i) {
                          const std::array<std::int64_t, 4> p{2, 3, 5, 7};
                          t.expect(shape(*k, p.at(i)) == r.primes.at(i),
                                   std::format("disc {} above {}", r.disc, p.at(i)));
                      }
                  }
              })
        .test("signatures_and_bounds",
              [](TestContext& t) {
                  const auto k = Field::make(ints({-2, 0, 0, 1}));
                  t.expect(k && k->signature() == Signature{1, 1} && k->unit_rank() == 1, "cbrt 2");
                  // (4/pi) (3!/27) sqrt 108 = 2.94
                  t.expect(k && k->minkowski_bound() == n64(2), "Minkowski");
                  const auto z = Field::cyclotomic(5);
                  t.expect(z && z->signature() == Signature{0, 2} && z->discriminant() == n64(125) &&
                               z->torsion_order() == std::size_t{10},
                           "zeta 5");
                  const auto seven = Field::cyclotomic(7);
                  t.expect(seven && seven->discriminant() == n64(-16807) &&
                               seven->index() == n64(1),
                           "zeta 7");
                  const auto eight = Field::cyclotomic(8);
                  t.expect(eight && eight->discriminant() == n64(256) &&
                               eight->torsion_order() == std::size_t{8},
                           "zeta 8");
                  const auto i = Field::quadratic(n64(-1));
                  t.expect(i && i->discriminant() == n64(-4) &&
                               i->torsion_order() == std::size_t{4},
                           "Q(i)");
                  const auto w = Field::quadratic(n64(-3));
                  t.expect(w && w->discriminant() == n64(-3) && w->index() == n64(2) &&
                               w->torsion_order() == std::size_t{6},
                           "Q(sqrt -3)");
              })
        .test("elements",
              [](TestContext& t) {
                  t.with(Field::make(ints({-2, 0, 0, 1})), "make gives a value", [&](const auto& k) {
                      t.with(k.element(ints({1, 1, 0})), "element gives a value", [&](const auto& a) {  // 1 + cbrt 2
                          t.expect(k.norm(a) == BigRational::from_int(3), "norm");
                          t.expect(k.trace(a) == BigRational::from_int(3), "trace");
                          const auto c = k.characteristic_polynomial(a);
                          t.expect(c && *c == std::vector<BigRational>{BigRational::from_int(-3),
                                                                       BigRational::from_int(3),
                                                                       BigRational::from_int(-3),
                                                                       BigRational::from_int(1)},
                                   "(x-1)^3 - 2");
                          const auto inverse = k.inverse(a);
                          t.expect(inverse && k.multiply(a, *inverse) == k.element(ints({1, 0, 0})),
                                   "inverse");
                          t.expect(inverse && k.is_integral(*inverse) == false, "not a unit");
                      });
                  });
              })
        .test("ideals",
              [](TestContext& t) {
                  // Q(sqrt -5): 6 = 2 * 3 = (1 + s)(1 - s) splits into four primes.
                  t.with(Field::quadratic(n64(-5)), "quadratic gives a value", [&](const auto& k) {
                      t.with(zip_results(k.element(ints({2, 0})), k.element(ints({1, 1}))), "element gives a value", [&](const auto& made) {
                          const auto& [two, plus] = made;
                          t.with(k.ideal({two, plus}), "ideal gives a value", [&](const auto& p) {
                              t.expect(k.norm(p) == BigRational::from_int(2), "norm of (2, 1+s)");
                              t.expect(k.product(p, p) == k.ideal({two}), "(2, 1+s)^2 = (2)");
                              const auto inverse = k.inverse(p);
                              t.expect(inverse && k.product(p, *inverse) == k.unit_ideal(), "inverse");
                              t.expect_that(k.element(ints({1, 0})), [&](const auto& value) {
                                  return k.contains(p, plus) == true && k.contains(p, value) == false;
                              }, "membership");
                              t.expect_that(k.element(ints({3, 0})).and_then([&](const auto& value) { return k.ideal({value}); }), [&](const auto& got) {
                                  return k.sum(p, got) == k.unit_ideal();
                              }, "coprime");
                          });
                          t.with(k.element(ints({6, 0})).and_then([&](const auto& value) { return k.ideal({value}); }), "element gives a value", [&](const auto& got) {
                              const auto six = k.factor(got);
                              t.expect(six && six->size() == 3 && six->front().exponent == 2,
                                       "(6) = p^2 q q'");
                          });
                          const auto different = k.different();
                          t.expect(different && k.norm(*different) == BigRational::from_int(20),
                                   "norm of the different");
                          // (1/2) is p^-2.
                          t.with(k.inverse(two).and_then([&](const auto& value) { return k.ideal({value}); }), "inverse gives a value", [&](const auto& got) {
                              const auto half = k.factor(got);
                              t.expect(half && half->size() == 1 && half->front().exponent == -2, "1/2");
                          });
                      });
                  });
              })
        .test("quadratic_class_groups",
              [](TestContext& t) {
                  const std::vector<std::pair<std::int64_t, std::int64_t>> imaginary{
                      {-1, 1},  {-3, 1},   {-7, 1},   {-2, 1},   {-15, 2},  {-5, 2},
                      {-23, 3}, {-47, 5},  {-71, 7},  {-21, 4},  {-26, 6},  {-163, 1},
                      {-231, 12}, {-105, 8}, {-1365, 16}};
                  const std::vector<std::pair<std::int64_t, std::int64_t>> real{
                      {5, 1},  {2, 1},  {3, 1},   {13, 1},  {6, 1},    {10, 2},
                      {15, 2}, {65, 2}, {229, 3}, {79, 3},  {94, 1},   {1129, 9}};
                  for (const auto& cases : {imaginary, real}) {
                      for (const auto& [d, h] : cases) {
                          t.with(Field::quadratic(n64(d)), "quadratic gives a value", [&](const auto& value) {
                              const auto g = value.class_group();
                              t.expect(g && g->order == n64(h), std::format("h of sqrt {}", d));
                          });
                      }
                  }
                  t.with(Field::quadratic(n64(-21)), "quadratic gives a value", [&](const auto& value) {
                      const auto four = value.class_group();
                      t.expect(four && four->invariant_factors == ints({2, 2}), "C2 x C2");
                  });
                  t.with(Field::quadratic(n64(-14)), "quadratic gives a value", [&](const auto& value) {
                      const auto cyclic = value.class_group();
                      t.expect(cyclic && cyclic->invariant_factors == ints({4}), "C4");
                  });
              })
        .test("fundamental_units",
              [](TestContext& t) {
                  const auto check = [&t](std::int64_t d, std::int64_t a, std::int64_t b,
                                          std::int64_t den, int norm, double regulator) {
                      t.with(Field::quadratic(n64(d)), "quadratic gives a value", [&](const auto& value) {
                          const auto u = value.fundamental_unit();
                          t.expect(u &&
                                       u->unit == Element{*BigRational::make(n64(a), n64(den)),
                                                          *BigRational::make(n64(b), n64(den))} &&
                                       u->norm == norm && std::abs(u->regulator - regulator) < 1e-10,
                                   std::format("unit of sqrt {}", d));
                      });
                  };
                  check(5, 1, 1, 2, -1, 0.48121182505960347);
                  check(2, 1, 1, 1, -1, 0.8813735870195429);
                  check(3, 2, 1, 1, 1, 1.3169578969248166);
                  check(13, 3, 1, 2, -1, 1.1947632172871094);
                  check(94, 2143295, 221064, 1, 1, 15.271002103031183);
              })
        .test("class_number_one_in_higher_degree",
              [](TestContext& t) {
                  for (const auto& f : {ints({-2, 0, 0, 1}), ints({-1, -1, 0, 1}),
                                        ints({1, -2, -1, 1}), ints({1, 1, 1, 1, 1})}) {
                      t.with(Field::make(f), "make gives a value", [&](const auto& value) {
                          const auto g = value.class_group();
                          t.expect(g && g->order == n64(1), "h = 1");
                      });
                  }
                  // Q(cbrt 11): the search finds no generator, so the class number is left open.
                  t.with(Field::make(ints({-11, 0, 0, 1})), "make gives a value", [&](const auto& value) {
                      const auto two = value.class_group();
                      t.expect(!two && two == std::unexpected(MathError::not_converged), "h = 2 stays open");
                  });
              })
        .test("errors",
              [](TestContext& t) {
                  t.expect(Field::make(ints({1, 2})) == std::unexpected(MathError::domain_error), "monic");
                  t.expect(Field::make(ints({4, 0, 0, 0, 1})) == std::unexpected(MathError::domain_error),
                           "reducible");
                  t.expect(Field::quadratic(n64(9)) == std::unexpected(MathError::domain_error), "square");
                  t.expect(Field::cyclotomic(11) == std::unexpected(MathError::not_implemented),
                           "degree 10");
                  t.with(Field::quadratic(n64(-5)), "quadratic gives a value", [&](const auto& k) {
                      t.expect(!k.fundamental_unit(), "imaginary");
                      t.expect(!k.factor_prime(n64(4)) && !k.factor_prime(n64(-3)), "not prime");
                      t.expect_that(k.element(ints({0, 0})), [&](const auto& value) { return !k.ideal({value}); }, "zero ideal");
                      t.expect(!k.element(ints({1})), "length");
                  });
                  t.expect_that(Field::make(ints({-1, -1, 0, 0, 0, 1})), [&](const auto& value) {
                      return value.torsion_order() == std::size_t{2};
                  }, "torsion with a real place");
              })
        .run();
}
