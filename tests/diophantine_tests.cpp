// Known answers for nimblecas.diophantine. Sources: OEIS by sequence number, Fermat's and
// Brouncker's Pell solutions, the reduction example of the LLL article of Lenstra, Lenstra and
// Lovasz as reproduced in Wikipedia, and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.diophantine;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::diophantine;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto bi(std::string_view s) -> BigInt { return BigInt::from_string(s).value_or(BigInt::from_i64(-987654321)); }

auto row(std::initializer_list<std::int64_t> values) -> std::vector<BigInt> {
    std::vector<BigInt> out;
    std::ranges::transform(values, std::back_inserter(out), n64);
    return out;
}
auto quadratic(int a, int b, int c, int d, int e, int f) -> Result<QuadraticSolutions> {
    return solve_binary_quadratic(n64(a), n64(b), n64(c), n64(d), n64(e), n64(f));
}
auto point(std::int64_t x, std::int64_t y) -> IntegerPoint { return {n64(x), n64(y)}; }

template <class T>
auto gives(const Result<T>& got, const std::type_identity_t<T>& want) -> bool {
    return got && *got == want;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.diophantine")
        .test("hermite_form",
              [](TestContext& t) {
                  const auto h = hermite_normal_form({row({2, 3, 6, 2}), row({5, 6, 1, 6}),
                                                      row({8, 3, 1, 1})});
                  // sympy and hand reduction: the lattice has determinantal divisor 1.
                  t.expect(h && h->rank == 3, "rank");
                  t.expect(h && h->form[0] == row({1, 0, 50, -11}) &&
                               h->form[1] == row({0, 3, 28, -2}) &&
                               h->form[2] == row({0, 0, 61, -13}),
                           "form");
                  t.expect(hermite_normal_form({}) == std::unexpected(MathError::domain_error),
                           "empty");
              })
        .test("linear_systems",
              [](TestContext& t) {
                  const auto s = solve_linear({row({6, 10, 15})}, row({1}));
                  t.expect(s && *s && (*s)->kernel.size() == 2, "6x + 10y + 15z = 1");
                  t.expect(solve_linear({row({6, 10})}, row({1})) ==
                               Result<std::optional<LinearSolution>>{std::nullopt},
                           "gcd does not divide");
                  t.expect(solve_linear({row({1, 1}), row({1, 1})}, row({1, 2})) ==
                               Result<std::optional<LinearSolution>>{std::nullopt},
                           "inconsistent");
                  const auto unique = solve_linear({row({2, 1}), row({1, 1})}, row({5, 3}));
                  t.expect(unique && *unique && (*unique)->particular == row({2, 1}) &&
                               (*unique)->kernel.empty(),
                           "unique solution");
              })
        .test("pell",
              [](TestContext& t) {
                  // OEIS A002350 and A002349.
                  const std::array<std::array<std::int64_t, 3>, 8> table{
                      {{2, 3, 2}, {3, 2, 1}, {5, 9, 4}, {13, 649, 180}, {29, 9801, 1820},
                       {46, 24335, 3588}, {53, 66249, 9100}, {97, 62809633, 6377352}}};
                  for (const auto& [d, x, y] : table) {
                      t.expect(pell_fundamental(n64(d)) == point(x, y), "A002350");
                  }
                  t.expect(pell_fundamental(n64(61)) == point(1766319049, 226153980), "D = 61");
                  t.expect(pell_fundamental(n64(109)) ==
                               IntegerPoint{bi("158070671986249"), bi("15140424455100")},
                           "D = 109");
                  t.expect(gives(pell_negative(n64(13)), std::optional{point(18, 5)}), "D = 13");
                  t.expect(gives(pell_negative(n64(3)), std::optional<IntegerPoint>{}), "D = 3");
                  t.expect(pell_fundamental(n64(49)) == std::unexpected(MathError::domain_error),
                           "square");
                  // x^2 - 10 y^2 = 9 has three classes, (7, 2), (13, 4) and (3, 0).
                  const auto s = pell_general(n64(10), n64(9));
                  t.expect(s && s->unit == point(19, 6) && s->seeds.size() == 3, "three classes");
                  t.expect_that(pell_general(n64(3), n64(-1)), [&](const auto& value) { return value.seeds.empty(); }, "no solution");
                  t.expect_that(pell_general(n64(7), n64(0)), [&](const auto& value) { return value.seeds.size() == 1; }, "N = 0");
              })
        .test("binary_quadratics",
              [](TestContext& t) {
                  const auto circle = quadratic(1, 0, 1, 0, 0, -25);
                  t.expect(circle && circle->points.size() == 12 && circle->families.empty(),
                           "x^2 + y^2 = 25");
                  const auto hyperbola = quadratic(0, 1, 0, 0, 0, -6);
                  t.expect(hyperbola && hyperbola->points.size() == 8, "x y = 6");
                  const auto squares = quadratic(1, 0, -1, 0, 0, -15);
                  t.expect(squares && squares->points.size() == 8, "x^2 - y^2 = 15");
                  const auto lines = quadratic(1, 0, -4, 0, 0, 0);
                  t.expect(lines && lines->families.size() == 2, "x = +-2 y");
                  const auto parabola = quadratic(1, 0, 0, 0, -1, 0);
                  t.expect(parabola && !parabola->families.empty(), "y = x^2");
                  const auto none = quadratic(1, 0, 1, 0, 0, -3);
                  t.expect(none && *none == QuadraticSolutions{}, "x^2 + y^2 = 3");
                  t.expect_that(quadratic(0, 0, 0, 0, 0, 0), [&](const auto& value) { return value.every_pair; }, "0 = 0");
                  // x^2 - 2 y^2 = 1: (+-1, 0), (+-3, +-2), ...
                  const auto pell = quadratic(1, 0, -2, 0, 0, -1);
                  t.expect(pell && pell->hyperbolic.has_value(), "Pell");
                  if (pell && pell->hyperbolic) {
                      const auto& h = *pell->hyperbolic;
                      bool found = false;
                      for (std::size_t s = 0; s < h.seeds.size(); ++s) {
                          for (std::int64_t n = -3; n <= 3; ++n) {
                              const auto p = h.at(s, n);
                              found = found || p == Result<IntegerPoint>{point(577, 408)};
                          }
                      }
                      t.expect(found, "(577, 408)");
                  }
                  t.expect(quadratic(20000, 0, 0, 0, 0, 0) ==
                               std::unexpected(MathError::overflow),
                           "size guard");
              })
        .test("sums_of_squares",
              [](TestContext& t) {
                  t.expect_that(sum_of_two_squares(n64(25)), [&](const auto& value) { return value.has_value(); }, "25");
                  t.expect(sum_of_two_squares(n64(21)) ==
                               Result<std::optional<std::array<BigInt, 2>>>{std::nullopt},
                           "21");
                  t.expect_that(sum_of_two_squares(n64(1000000009)), [&](const auto& value) { return value.has_value(); }, "a prime");
                  t.expect(sum_of_three_squares(n64(28)) ==
                               Result<std::optional<std::array<BigInt, 3>>>{std::nullopt},
                           "28 = 4 * 7");
                  // OEIS A004018 and A000118.
                  const std::array<std::int64_t, 10> r2{4, 4, 0, 4, 8, 0, 0, 4, 4, 8};
                  const std::array<std::int64_t, 10> r4{8, 24, 32, 24, 48, 96, 64, 24, 104, 144};
                  for (std::size_t i = 0; i < r2.size(); ++i) {
                      const BigInt n = n64(static_cast<std::int64_t>(i) + 1);
                      t.expect(two_squares_count(n) == n64(r2[i]), "r_2");
                      t.expect(four_squares_count(n) == n64(r4[i]), "r_4");
                  }
                  t.expect(sum_of_two_squares(n64(-1)) ==
                               std::unexpected(MathError::domain_error),
                           "negative");
              })
        .test("pythagoras",
              [](TestContext& t) {
                  const auto triples = primitive_pythagorean_triples(100);
                  // OEIS A101931: 16 primitive triples with hypotenuse up to 100.
                  t.expect(triples && triples->size() == 16, "16 triples");
                  t.expect(triples && triples->front() ==
                                          PythagoreanTriple{n64(3), n64(4), n64(5)},
                           "3 4 5");
                  t.expect(gives(pythagorean_parameters(n64(8), n64(6), n64(10)), std::optional{PythagoreanParameters{n64(2), n64(1), n64(2)}}),
                           "8 6 10");
                  t.expect(gives(pythagorean_parameters(n64(1), n64(2), n64(3)), std::optional<PythagoreanParameters>{}),
                           "not a triple");
              })
        .test("coins",
              [](TestContext& t) {
                  t.expect(frobenius_number({3, 5}) == std::int64_t{7}, "3 5");
                  t.expect(frobenius_number({6, 9, 20}) == std::int64_t{43}, "McNuggets");
                  t.expect(frobenius_number({1, 7}) == std::int64_t{-1}, "coin 1");
                  t.expect(frobenius_gaps({3, 5}) == n64(4), "Sylvester");
                  t.expect(frobenius_number({4, 6}) == std::unexpected(MathError::domain_error),
                           "gcd 2");
                  t.expect(gives(coin_representation({6, 9, 20}, 43), std::optional<std::vector<std::uint64_t>>{}),
                           "43");
                  t.expect(gives(coin_representation({4, 6}, 10), std::optional{std::vector<std::uint64_t>{1, 1}}),
                           "10 = 4 + 6");
              })
        .test("cyclotomic",
              [](TestContext& t) {
                  t.expect(cyclotomic_polynomial(1) == row({-1, 1}), "Phi_1");
                  t.expect(cyclotomic_polynomial(12) == row({1, 0, -1, 0, 1}), "Phi_12");
                  // Phi_105 is the first with a coefficient -2, at degree 7.
                  const auto phi = cyclotomic_polynomial(105);
                  t.expect(phi && phi->size() == 49 && (*phi)[7] == n64(-2), "Phi_105");
              })
        .test("characters",
              [](TestContext& t) {
                  // The quadratic character modulo 5 has Gauss sum sqrt 5 = 1 + 2 z + 2 z^4.
                  bool seen = false;
                  for (std::uint64_t i = 0; i < 4; ++i) {
                      const auto chi = dirichlet_character(5, i);
                      if (!chi || character_order(*chi) != std::uint64_t{2}) {
                          continue;
                      }
                      seen = true;
                      t.expect(character_conductor(*chi) == std::uint64_t{5}, "primitive");
                      const auto g = gauss_sum(*chi, n64(1));
                      const auto square = cyclotomic_multiply(*g, *g);
                      t.expect(square == cyclotomic_reduce(g->order, row({5})), "g^2 = 5");
                  }
                  t.expect(seen, "found");
                  t.with(dirichlet_character(12, 0), "conductor 1", [&](const auto& principal) {
                      t.expect(character_conductor(principal) == std::uint64_t{1}, "conductor 1");
                      t.expect(gives(character_value(principal, n64(4)), std::optional<std::uint64_t>{}),
                               "chi(4) = 0");
                  });
                  t.expect(dirichlet_character(12, 4) ==
                               std::unexpected(MathError::domain_error),
                           "phi(12) = 4");
              })
        .test("lattices",
              [](TestContext& t) {
                  const auto r = lll_reduce({row({1, 1, 1}), row({-1, 0, 2}), row({3, 5, 6})});
                  t.expect(r && (*r)[0] == row({0, 1, 0}) && (*r)[1] == row({1, 0, 1}) &&
                               (*r)[2] == row({-1, 0, 2}),
                           "the Wikipedia example");
                  const auto v = shortest_vector({row({201, 37}), row({1648, 297})});
                  t.expect(v && (*v == row({1, 32}) || *v == row({-1, -32})), "Gauss reduction");
                  t.expect(lll_reduce({row({1, 2}), row({2, 4})}) ==
                               std::unexpected(MathError::domain_error),
                           "dependent");
              })
        .test("many_coins",
              [](TestContext& t) {
                  // Before, at most 100 coins. 1000, 1001, ..., 1999: every amount from 1000 on.
                  std::vector<std::uint64_t> many(1000);
                  std::ranges::iota(many, std::uint64_t{1000});
                  t.expect(frobenius_number(many) == std::int64_t{999}, "a thousand coins");
                  // Two coins: a b - a - b (Sylvester).
                  t.expect(frobenius_number({1'000'003, 1'000'033}) == std::int64_t{1'000'003} * 1'000'033 - 1'000'003 - 1'000'033, "large coins");
              })
        .run();
}
