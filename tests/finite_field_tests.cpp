// Known answers for nimblecas.finite_field. Sources: FIPS 197 section 4 (the AES field GF(2^8)),
// OEIS A001037 (irreducible polynomials over F_2), sympy 1.14 factor_list and primitive_root for
// prime fields, and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.finite_field;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::gf;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto whole_number(std::string_view text) -> BigInt { return BigInt::from_string(text).value_or(BigInt::from_i64(-987654321)); }

using u64 = std::uint64_t;
using Words = std::vector<u64>;

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto field(u64 p, std::size_t n) -> Result<Field> { return Field::extension(p, n); }
auto byte(const Field& f, int v) -> Element { return f.from_index(n64(v)).transform([&](const auto& value) -> Element { return value; }).value_or(Element{}); }
auto index(const Field& f, const Result<Element>& a) -> std::int64_t {
    const auto i = a ? f.index_of(*a) : make_error<BigInt>(a.error());
    return i ? std::stoll(i->to_string()) : -1;
}
// A polynomial over the prime field, constant term first.
auto poly(const PolynomialRing& r, std::initializer_list<std::int64_t> c) -> FieldPoly {
    return r.from_integers(std::vector<std::int64_t>(c)).transform([&](const auto& value) -> FieldPoly { return value; }).value_or(FieldPoly{});
}
auto factors_as(const PolynomialRing& r, const FieldPoly& f, std::int64_t leading,
                const std::vector<std::pair<FieldPoly, std::size_t>>& want) -> bool {
    const auto got = r.factor(f);
    return got && got->leading == r.field().from_integer(leading) &&
           std::ranges::equal(got->factors, want, [](const PolyFactor& a, const auto& b) {
               return a.factor == b.first && a.multiplicity == b.second;
           });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.finite_field")
        .test("moduli",
              [](TestContext& t) {
                  t.expect_that(field(2, 1), [&](const auto& value) { return value.modulus() == Words{0, 1}; }, "GF(2)");
                  t.expect_that(field(2, 4), [&](const auto& value) { return value.modulus() == Words{1, 1, 0, 0, 1}; }, "x^4+x+1");
                  t.expect_that(field(2, 8), [&](const auto& value) { return value.modulus() == Words{1, 1, 0, 1, 1, 0, 0, 0, 1}; }, "AES");
                  t.expect_that(field(3, 2), [&](const auto& value) { return value.modulus() == Words{1, 0, 1}; }, "x^2+1 over F_3");
                  t.expect_that(field(5, 2), [&](const auto& value) { return value.modulus() == Words{2, 0, 1}; }, "x^2+2 over F_5");
                  t.expect_that(field(3, 2), [&](const auto& value) { return value.order() == n64(9); }, "9 elements");
                  t.expect(Field::extension(4, 2) == std::unexpected(MathError::domain_error), "p = 4");
                  t.expect(Field::extension(2, 0) == std::unexpected(MathError::domain_error), "n = 0");
                  t.expect(Field::extension(2, 129) == std::unexpected(MathError::overflow), "n = 129");
                  t.expect(Field::extension(4294967311ULL, 1) == std::unexpected(MathError::overflow), "p");
                  t.expect(!Field::with_modulus(2, {1, 0, 1}), "(x+1)^2 is not irreducible");
                  t.expect(!Field::with_modulus(3, {1, 0, 2}), "not monic");
                  t.expect(!Field::with_modulus(3, {4, 0, 1}), "coefficient out of range");
                  // x^4 + c is reducible for every c when p = 3 mod 4: the fallback search.
                  const auto large = Field::extension(4294967291ULL, 4);
                  t.expect(large && large->degree() == 4, "large characteristic");
              })
        .test("aes_field",
              [](TestContext& t) {
                  t.with(field(2, 8), "field gives a value", [&](const Field& f) {
                      t.expect(index(f, f.multiply(byte(f, 0x57), byte(f, 0x83))) == 0xc1, "57.83");
                      t.expect(index(f, f.multiply(byte(f, 0x57), byte(f, 0x13))) == 0xfe, "57.13");
                      t.expect(index(f, f.inverse(byte(f, 0x53))) == 0xca, "1/53");
                      t.expect(index(f, f.add(byte(f, 0x57), byte(f, 0x83))) == 0xd4, "57+83");
                      t.expect(index(f, f.subtract(byte(f, 0x57), byte(f, 0x83))) == 0xd4, "57-83");
                      t.expect(index(f, f.negate(byte(f, 0x57))) == 0x57, "-57");
                      t.expect(index(f, f.divide(byte(f, 0xc1), byte(f, 0x83))) == 0x57, "c1/83");
                      t.expect(f.element_order(f.generator()) == n64(51), "order of x");
                      t.expect(f.element_order(byte(f, 3)) == n64(255), "order of 3");
                      t.expect(f.is_primitive(byte(f, 3)) == true, "3 is primitive");
                      t.expect(f.is_primitive(byte(f, 2)) == false, "x is not");
                      t.expect(f.is_primitive(f.zero()) == false, "0 is not");
                      t.expect(index(f, f.primitive_element()) == 3, "least primitive");
                      const auto log = f.discrete_log(byte(f, 3), byte(f, 0x57));
                      t.expect(log && *log && **log == n64(98), "log_3 57");
                      // x has order 51, and 3 does not lie in the subgroup it generates.
                      const auto outside = f.discrete_log(byte(f, 2), byte(f, 3));
                      t.expect(outside && !*outside, "not a power");
                      const auto zero = f.discrete_log(byte(f, 2), f.zero());
                      t.expect(zero && !*zero, "0 is not a power");
                      const auto unit = f.discrete_log(f.one(), f.one());
                      t.expect(unit && *unit && (**unit).is_zero(), "log_1 1");
                      t.expect(!f.discrete_log(f.zero(), f.one()), "base 0");
                      t.expect(f.inverse(f.zero()) == std::unexpected(MathError::division_by_zero), "1/0");
                      t.expect(f.element_order(f.zero()) == std::unexpected(MathError::domain_error), "ord 0");
                      t.expect(index(f, f.power(f.zero(), n64(0))) == 1, "0^0");
                      t.expect(index(f, f.power(byte(f, 0x53), n64(-1))) == 0xca, "53^-1");
                      t.expect(!f.power(f.zero(), n64(-1)), "0^-1");
                      t.expect(!f.add(Element(7, 0), f.one()), "wrong length");
                      t.expect(!f.from_index(n64(256)), "index 256");
                  });
              })
        .test("large_groups",
              [](TestContext& t) {
                  // 2^127 - 1 is prime (Lucas, 1876).
                  t.with(field(2, 127), "field gives a value", [&](const Field& f) {
                      t.expect(f.element_order(f.generator()) == n64(2).pow(127).subtract(n64(1)),
                               "Mersenne");
                  });
                  t.with(field(2, 64), "field gives a value", [&](const Field& g) {
                      t.with(g.primitive_element(), "primitive in GF(2^64)", [&](const auto& root) {
                          const BigInt e = whole_number("12345678901234567890");
                          const auto a = g.power(root, e);
                          const auto log = a ? g.discrete_log(root, *a)
                                             : make_error<std::optional<BigInt>>(a.error());
                          // The largest prime factor of 2^64 - 1 is 6700417.
                          t.expect(log && *log && **log == e, "Pohlig-Hellman");
                      });
                  });
                  // sympy primitive_root(4294967291) = 2.
                  t.with(field(4294967291ULL, 1), "field gives a value", [&](const Field& prime) {
                      t.expect(index(prime, prime.primitive_element()) == 2, "primitive root");
                  });
                  // 2^61 - 1 is prime, and too large for the baby-step giant-step bound.
                  t.with(field(2, 61), "field gives a value", [&](const Field& big) {
                      t.expect(big.discrete_log(big.generator(), big.generator()) ==
                                   std::unexpected(MathError::not_converged),
                               "subgroup too large");
                  });
              })
        .test("galois_structure",
              [](TestContext& t) {
                  // GF(9) = F_3(i): the Frobenius is conjugation, the norm of a + bi is a^2 + b^2.
                  t.with(field(3, 2), "field gives a value", [&](const Field& f) {
                      const Element a{1, 2};
                      t.expect(f.frobenius(a) == Element{1, 1}, "conjugate");
                      t.expect(f.frobenius(a, 2) == a, "order 2");
                      t.expect(f.trace(a) == u64{2}, "trace");
                      t.expect(f.norm(a) == u64{2}, "norm 1 + 4");
                      t.expect(f.conjugates(a) == std::vector<Element>{{1, 2}, {1, 1}}, "orbit");
                      t.expect(f.minimal_polynomial(a) == Words{2, 1, 1}, "x^2 - 2x + 5");
                      t.expect(f.minimal_polynomial(Element{2, 0}) == Words{1, 1}, "x - 2");
                      t.expect(f.minimal_polynomial(f.zero()) == Words{0, 1}, "x");
                      t.expect(f.generator() == Element{0, 1}, "i");
                      t.expect(f.from_integer(-4) == Element{2, 0}, "-4");
                      t.expect(f.index_of(a) == n64(7), "index");
                      t.expect(f.contains(a) && !f.contains(Element{3, 0}), "contains");
                      t.expect(f.characteristic() == 3 && f.degree() == 2, "shape");
                  });
                  const auto given = Field::with_modulus(3, {2, 1, 1});
                  t.expect(given && given->is_primitive(given->generator()) == true,
                           "x^2+x+2 is primitive");
                  t.with(Field::with_modulus(7, {3, 1}), "with_modulus gives a value", [&](const Field& line) {
                      t.expect(line.generator() == Element{4}, "root of x + 3");
                  });
              })
        .test("irreducible_counts",
              [](TestContext& t) {
                  t.with(field(2, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing r(value);
                      // OEIS A001037.
                      const Words want{2, 1, 2, 3, 6, 9, 18, 30};
                      for (std::size_t n = 1; n <= want.size(); ++n) {
                          u64 count = 0;
                          for (u64 tail = 0; tail < (u64{1} << n); ++tail) {
                              std::vector<std::int64_t> c;
                              for (std::size_t i = 0; i < n; ++i) {
                                  c.push_back(static_cast<std::int64_t>((tail >> i) & 1U));
                              }
                              c.push_back(1);
                              t.with(r.from_integers(c), "from_integers gives a value", [&](const auto& value) {
                                  if (r.is_irreducible(value) == true) {
                                      ++count;
                                  }
                              });
                          }
                          t.expect(count == want.at(n - 1), std::format("degree {}", n));
                      }
                      t.expect(r.is_irreducible(poly(r, {1})) == false, "a constant");
                  });
              })
        .test("factoring_prime_fields",
              [](TestContext& t) {
                  t.with(field(2, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing two(value);
                      const auto p2 = [&](std::initializer_list<std::int64_t> c) {
                          return poly(two, c);
                      };
                      t.expect(factors_as(two, p2({1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}), 1,
                                          {{p2({1, 1}), 1},
                                           {p2({1, 1, 1}), 1},
                                           {p2({1, 1, 0, 0, 1}), 1},
                                           {p2({1, 0, 0, 1, 1}), 1},
                                           {p2({1, 1, 1, 1, 1}), 1}}),
                               "x^15 - 1 over F_2");
                      auto f = p2({1});
                      for (int i = 0; i < 3; ++i) {
                          t.with(two.multiply(f, p2({1, 1, 1})), "multiply gives a value", [&](const auto& value) {
                              f = value;
                          });
                      }
                      for (int i = 0; i < 4; ++i) {
                          t.with(two.multiply(f, p2({1, 1})), "multiply gives a value", [&](const auto& value) {
                              f = value;
                          });
                      }
                      t.expect(factors_as(two, f, 1, {{p2({1, 1}), 4}, {p2({1, 1, 1}), 3}}),
                               "repeated factors");
                  });
                  t.with(field(7, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing seven(value);
                      t.expect(factors_as(seven, poly(seven, {1, 0, 0, 0, 1}), 1,
                                          {{poly(seven, {1, 3, 1}), 1}, {poly(seven, {1, 4, 1}), 1}}),
                               "x^4 + 1 over F_7");
                  });
                  t.with(field(5, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing five(value);
                      t.expect(factors_as(five, poly(five, {3, 0, 2, 0, 0, 1, 1}), 1,
                                          {{poly(five, {1, 1}), 2}, {poly(five, {3, 4, 1, 4, 1}), 1}}),
                               "over F_5");
                  });
                  t.with(field(11, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing eleven(value);
                      t.expect(factors_as(eleven, poly(eleven, {4, 1, 0, 0, 0, 3}), 3,
                                          {{poly(eleven, {1, 1}), 1},
                                           {poly(eleven, {7, 1}), 1},
                                           {poly(eleven, {7, 2, 3, 1}), 1}}),
                               "over F_11");
                      t.expect(factors_as(eleven, poly(eleven, {5}), 5, {}), "a constant");
                      t.expect(!eleven.factor({}), "zero");
                  });
              })
        .test("factoring_extensions",
              [](TestContext& t) {
                  t.with(field(2, 2), "field gives a value", [&](const Field& gf4) {
                      const PolynomialRing four(gf4);
                      const Element w{0, 1};
                      const Element w2{1, 1};
                      t.expect(four.roots(poly(four, {1, 1, 1})) == std::vector<Element>{w, w2},
                               "cube roots of unity");
                      // Over GF(9), x^9 - x has every element as a root.
                      t.with(field(3, 2), "field gives a value", [&](const Field& gf9) {
                          const PolynomialRing nine(gf9);
                          const auto all = nine.roots(poly(nine, {0, -1, 0, 0, 0, 0, 0, 0, 0, 1}));
                          t.expect(all && all->size() == 9, "nine roots");
                          // (x + a)^3 = x^3 + a^3: the derivative vanishes.
                          const Element a{1, 1};
                          const FieldPoly linear{a, gf9.one()};
                          t.with(gf9.power(a, n64(3)), "power gives a value", [&](const auto& value) {
                              const FieldPoly cube{value, gf9.zero(), gf9.zero(),
                                                   gf9.one()};
                              t.expect(factors_as(nine, cube, 1, {{linear, 3}}), "a p-th power");
                              t.expect(nine.squarefree(cube) == std::vector<PolyFactor>{{linear, 3}},
                                       "squarefree");
                              t.expect_that(gf9.negate(a), [&](const auto& value) { return nine.roots(cube) == std::vector<Element>{value}; }, "one root");
                          });
                          t.expect(nine.is_irreducible(poly(nine, {1, 0, 1})) == false,
                                   "x^2+1 splits in GF(9)");
                      });
                      t.expect(four.is_irreducible(poly(four, {1, 1, 0, 1})) == true,
                               "odd degree stays irreducible");
                  });
              })
        .test("polynomial_operations",
              [](TestContext& t) {
                  t.with(field(5, 1), "field gives a value", [&](const auto& value) {
                      const PolynomialRing r(value);
                      const auto f = poly(r, {1, 2, 3});
                      const auto g = poly(r, {4, 1});
                      t.expect(r.add(f, g) == poly(r, {0, 3, 3}), "add");
                      t.expect(r.subtract(f, f) == FieldPoly{}, "subtract");
                      t.expect(r.multiply(f, g) == poly(r, {4, 4, 4, 3}), "multiply");
                      t.expect(r.divide(f, g) ==
                                   PolyDivision{poly(r, {0, 3}), poly(r, {1})},
                               "divide");
                      t.expect(r.divide(f, {}) == std::unexpected(MathError::division_by_zero), "by zero");
                      t.expect(r.gcd({}, {}) == FieldPoly{}, "gcd(0,0)");
                      t.expect_that(r.multiply(f, g), [&](const auto& value) { return r.gcd(value, g) == g; }, "gcd");
                      t.expect(r.monic(f) == poly(r, {2, 4, 1}), "monic");
                      t.expect(!r.monic({}), "monic 0");
                      t.expect(r.derivative(f) == poly(r, {2, 1}), "derivative");
                      t.expect(r.evaluate(f, {2}) == Element{2}, "f(2) = 17");
                      t.expect(r.make({{1}, {0}}) == FieldPoly{{1}}, "leading zeros");
                      t.expect(!r.make({{5}}), "out of range");
                      t.expect(r.field().characteristic() == 5, "field");
                      // Fermat: x^5 = x modulo x^2 - x.
                      t.expect(r.power_mod(poly(r, {0, 1}), n64(5), poly(r, {0, -1, 1})) ==
                                   poly(r, {0, 1}),
                               "power_mod");
                      t.expect(!r.power_mod(f, n64(-1), g), "negative exponent");
                      t.expect(r.distinct_degree(poly(r, {0, 2, 0, 1})) ==
                                   std::vector<DegreePart>{{poly(r, {0, 1}), 1},
                                                           {poly(r, {2, 0, 1}), 2}},
                               "x (x^2+2)");
                      t.expect(!r.distinct_degree(poly(r, {1, 2, 1})), "not squarefree");
                      t.expect(r.equal_degree(poly(r, {4, 0, 1}), 1) ==
                                   std::vector<FieldPoly>{poly(r, {1, 1}), poly(r, {4, 1})},
                               "x^2 - 1");
                      t.expect(!r.equal_degree(poly(r, {4, 0, 1}), 2), "wrong degree");
                      FieldPoly huge(600, Element{1});
                      t.expect(r.make(huge) == std::unexpected(MathError::overflow), "degree bound");
                  });
              })
        .run();
}
