// Known answers for nimblecas.padic. The digits, roots, Teichmueller representatives, exponentials
// and logarithms were computed independently with Python's sympy and fractions modules (exact
// rational series, then reduced modulo p^n). The Hilbert symbols (-1,-1)_2 = -1 and (2,3)_2 = -1
// are the classical ones: x^2 + y^2 = -z^2 and x^2 - 2 y^2 = 3 z^2 have no solution in Q_2.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.padic;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::padic;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto q(std::int64_t num, std::int64_t den = 1) -> BigRational {
    return BigRational::make(n64(num), n64(den)).value_or(BigRational::from_int(-987654321));
}
auto form(std::initializer_list<std::int64_t> values) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::ranges::transform(values, std::back_inserter(out), [](std::int64_t v) { return q(v); });
    return out;
}
auto poly(std::initializer_list<std::int64_t> values) -> std::vector<BigInt> {
    std::vector<BigInt> out;
    std::ranges::transform(values, std::back_inserter(out), n64);
    return out;
}
auto has_unit(const Result<Padic>& x, std::int64_t unit, std::uint64_t digits,
              std::int64_t valuation = 0) -> bool {
    return x && !x->is_zero() && x->valuation() == valuation && x->relative_precision() == digits &&
           x->unit() == n64(unit);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.padic")
        .test("construction_and_digits",
              [](TestContext& t) {
                  const auto third = Padic::from_rational(5, n64(1), n64(3), 6);
                  t.expect(third && third->digits() == std::vector<std::uint64_t>{2, 3, 1, 3, 1, 3},
                           "1/3 in Z_5");
                  const auto minus_one = Padic::from_integer(5, n64(-1), 6);
                  t.expect(minus_one && minus_one->digits() ==
                                            std::vector<std::uint64_t>(6, std::uint64_t{4}),
                           "-1 in Z_5");
                  const auto x = Padic::from_integer(3, n64(54), 4);
                  t.expect(x && x->valuation() == 3 && x->unit() == n64(2) &&
                               x->relative_precision() == 4 && x->absolute_precision() == 7,
                           "54 = 3^3 * 2");
                  const auto zero = Padic::from_integer(3, BigInt{}, 5);
                  t.expect(zero && zero->is_zero() && zero->absolute_precision() == 5 &&
                               !zero->valuation(),
                           "O(3^5)");
                  t.expect(Padic::from_integer(4, n64(1), 3) ==
                               std::unexpected(MathError::domain_error),
                           "4 is not prime");
                  t.expect(Padic::from_integer(3, n64(1), 0) ==
                               std::unexpected(MathError::domain_error),
                           "no digits");
                  t.expect(Padic::from_integer(3, n64(1), 2001) ==
                               std::unexpected(MathError::overflow),
                           "too many digits");
                  t.expect(Padic::from_rational(3, n64(1), BigInt{}, 3) ==
                               std::unexpected(MathError::division_by_zero),
                           "1/0");
              })
        .test("precision_tracking",
              [](TestContext& t) {
                  t.with(Padic::from_integer(5, n64(1), 6), "from_integer gives a value", [&](const auto& a) {  // 1 + O(5^6)
                      t.with(Padic::from_integer(5, n64(-1), 3), "from_integer gives a value", [&](const auto& b) {  // -1 + O(5^3)
                          const auto s = a.add(b);
                          // 1 + (-1) cancels to zero, known only to the smaller precision.
                          t.expect(s && s->is_zero() && s->absolute_precision() == 3, "cancellation");
                      });
                      t.with(Padic::from_integer(5, n64(26), 6), "from_integer gives a value", [&](const auto& c) {  // 26 = 1 + 5^2 + ...
                          const auto d = c.subtract(a);
                          t.expect(d && d->valuation() == 2 && d->relative_precision() == 4 &&
                                       d->absolute_precision() == 6,
                                   "26 - 1 = 25");
                      });
                  });
                  t.with(zip_results(Padic::from_integer(5, n64(25), 4), Padic::from_integer(5, n64(10), 7)), "from_integer gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const auto m = first.multiply(
                          second);
                      t.expect(m && m->valuation() == 3 && m->relative_precision() == 4 &&
                                   m->unit() == n64(2),
                               "precision of a product is the smaller");
                  });
                  t.with(zip_results(Padic::zero(5, 4), Padic::from_integer(5, n64(1), 9)), "zero and from_integer give values", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const auto z = first.add(second);
                      t.expect(z && z->absolute_precision() == 4 && z->is_zero() == false &&
                                   z->relative_precision() == 4,
                               "O(5^4) + 1");
                  });
                  t.expect_that(Padic::zero(5, 4), [&](const auto& value) { return value.inverse() == std::unexpected(MathError::division_by_zero); }, "1/O(5^4)");
                  t.expect_that(zip_results(Padic::from_integer(5, n64(1), 3), Padic::from_integer(7, n64(1), 3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.add(second) == std::unexpected(MathError::domain_error);
                  }, "two primes");
                  t.with(Padic::from_integer(5, n64(10), 5), "from_integer gives a value", [&](const auto& value) {
                      const auto inverse = value.inverse();
                      t.expect(inverse && inverse->valuation() == -1 && inverse->relative_precision() == 5,
                               "1/10");
                  });
                  t.with(Padic::from_integer(3, n64(6), 4), "from_integer gives a value", [&](const auto& value) {
                      const auto power = value.pow(-2);
                      t.expect(power && power->valuation() == -2, "6^-2");
                  });
                  t.expect_that(Padic::from_integer(3, n64(6), 4), [&](const auto& value) {
                      return value.pow(2000000000) == std::unexpected(MathError::overflow);
                  }, "huge exponent");
              })
        .test("square_roots",
              [](TestContext& t) {
                  t.with(Padic::from_integer(7, n64(2), 10), "from_integer gives a value", [&](const auto& value) {
                      const auto r = square_root(value);
                      t.expect(r && *r && (*r)->relative_precision() == 10 &&
                                   ((*r)->unit() == n64(15491487) || (*r)->unit() == n64(266983762)),
                               "sqrt 2 in Z_7");
                  });
                  t.with(Padic::from_integer(5, n64(-1), 8), "from_integer gives a value", [&](const auto& value) {
                      const auto i = square_root(value);
                      t.expect(i && *i && ((*i)->unit() == n64(110443) || (*i)->unit() == n64(280182)),
                               "sqrt -1 in Z_5");
                  });
                  t.with(Padic::from_integer(2, n64(17), 12), "from_integer gives a value", [&](const auto& value) {
                      const auto s = square_root(value);
                      t.expect(s && *s && (*s)->relative_precision() == 11 &&
                                   ((*s)->unit() == n64(279) || (*s)->unit() == n64(1769)),
                               "sqrt 17 in Z_2, one digit lost");
                  });
                  t.expect_that(Padic::from_integer(2, n64(3), 12), [&](const auto& value) {
                      return square_root(value) == Result<std::optional<Padic>>{std::nullopt};
                  }, "3 is not a square in Z_2");
                  t.expect_that(Padic::from_integer(7, n64(3), 5), [&](const auto& value) {
                      return square_root(value) == Result<std::optional<Padic>>{std::nullopt};
                  }, "3 is not a square mod 7");
                  t.expect_that(Padic::from_integer(7, n64(7), 5), [&](const auto& value) {
                      return square_root(value) == Result<std::optional<Padic>>{std::nullopt};
                  }, "odd valuation");
                  t.expect_that(Padic::from_integer(2, n64(1), 2), [&](const auto& value) {
                      return square_root(value) == std::unexpected(MathError::not_converged);
                  }, "too few digits to decide mod 8");
                  t.with(Padic::from_integer(7, n64(98), 6), "from_integer gives a value", [&](const auto& value) {
                      const auto even = square_root(value);
                      t.expect(even && *even && (*even)->valuation() == 1, "98 = 7^2 * 2: valuation 1");
                  });
              })
        .test("teichmuller",
              [](TestContext& t) {
                  t.expect_that(Padic::from_integer(5, n64(2), 6), [&](const auto& value) { return has_unit(teichmuller(value), 14557, 6); }, "omega(2) in Z_5");
                  t.expect_that(Padic::from_integer(5, n64(1), 4), [&](const auto& value) { return has_unit(teichmuller(value), 1, 4); }, "omega(1) = 1");
                  t.expect_that(Padic::from_integer(5, n64(5), 4), [&](const auto& value) {
                      return teichmuller(value) == std::unexpected(MathError::domain_error);
                  }, "a non-unit");
              })
        .test("exp_and_log",
              [](TestContext& t) {
                  t.expect_that(Padic::from_integer(7, n64(7), 7), [&](const auto& value) { return has_unit(exp(value), 3580781, 8); }, "exp(7) in Z_7");
                  t.expect_that(Padic::from_integer(5, n64(6), 8), [&](const auto& value) { return has_unit(log(value), 65986, 7, 1); }, "log(6) = 329930 mod 5^8");
                  t.expect_that(Padic::from_integer(5, n64(3), 8), [&](const auto& value) { return has_unit(log(value), 27919, 7, 1); }, "log(3) = 139595 mod 5^8");
                  t.expect_that(Padic::from_integer(3, n64(1), 5), [&](const auto& value) {
                      return exp(value) == std::unexpected(MathError::domain_error);
                  }, "exp outside its disc");
                  t.expect_that(Padic::from_integer(2, n64(2), 5), [&](const auto& value) {
                      return exp(value) == std::unexpected(MathError::domain_error);
                  }, "exp(2) diverges in Q_2");
                  // The largest prime below 2^64: the number of terms once came from a product that did not fit.
                  constexpr std::uint64_t large = 18446744073709551557ULL;
                  t.expect_that(Padic::from_integer(large, BigInt::from_u64(large), 40), [&](const auto& x) {
                      return zip_results(exp(x), x.add(x).and_then([](const Padic& twice) { return exp(twice); })).and_then(unpacked([](const Padic& one, const Padic& two) {
                          return one.multiply(one).transform([&](const Padic& square) { return two.congruent(square) == true; });
                      })).value_or(false);
                  }, "exp(2x) = exp(x)^2 for the largest prime");
                  t.expect_that(Padic::from_integer(5, n64(5), 5), [&](const auto& value) {
                      return log(value) == std::unexpected(MathError::domain_error);
                  }, "log of a non-unit");
                  t.with(Padic::from_integer(5, n64(1), 5), "from_integer gives a value", [&](const auto& value) {
                      const auto one = log(value);
                      t.expect(one && one->is_zero(), "log 1 = 0");
                  });
                  t.with(Padic::from_integer(2, n64(3), 6), "from_integer gives a value", [&](const auto& value) {
                      const auto two = log(value);
                      t.expect(two && two->absolute_precision() == 5, "log loses a digit for p = 2");
                  });
              })
        .test("hensel_and_roots",
              [](TestContext& t) {
                  t.expect(has_unit(hensel_lift(poly({1, 0, 1}), 5, n64(2), 10), 6139557, 10),
                           "x^2 + 1 from 2 mod 5");
                  t.expect(has_unit(hensel_lift(poly({1, 0, 1}), 5, n64(3), 10), 3626068, 10),
                           "x^2 + 1 from 3 mod 5");
                  t.expect(hensel_lift(poly({1, 0, 1}), 5, n64(1), 10) ==
                               std::unexpected(MathError::domain_error),
                           "1 is not a root mod 5");
                  t.expect(hensel_lift(poly({-4, 0, 1}), 2, n64(0), 10) ==
                               std::unexpected(MathError::domain_error),
                           "a double root mod p");
                  const auto cube = padic_roots(poly({-3, 0, 0, 1}), 2, 12);
                  t.expect(cube && cube->size() == 1 && has_unit(Result<Padic>{cube->front()}, 379, 12),
                           "the cube root of 3 in Z_2");
                  const auto x17 = padic_roots(poly({-17, 0, 1}), 2, 10);
                  t.expect(x17 && x17->size() == 2, "x^2 = 17 has two roots in Q_2");
                  const auto none = padic_roots(poly({-3, 0, 1}), 2, 10);
                  t.expect(none && none->empty(), "x^2 = 3 has none in Q_2");
                  const auto tiny = padic_roots(poly({-1, 0, 49}), 7, 6);
                  t.expect(tiny && tiny->size() == 2 && (*tiny)[0].valuation() == -1 &&
                               (*tiny)[1].valuation() == -1,
                           "49 x^2 = 1: roots 1/7 and -1/7");
                  const auto half = padic_roots(poly({-1, 2}), 2, 5);
                  t.expect(half && half->size() == 1 && (*half)[0].valuation() == -1, "2x = 1");
                  const auto cubic = padic_roots(poly({0, -1, 0, 1}), 3, 5);  // x^3 - x
                  t.expect(cubic && cubic->size() == 3, "x^3 - x in Z_3: 0, 1, -1");
                  const auto repeated = padic_roots(poly({1, -2, 1}), 3, 5);  // (x - 1)^2
                  t.expect(repeated && repeated->size() == 1, "a double root is listed once");
                  t.expect(padic_roots(poly({0}), 3, 5) == std::unexpected(MathError::domain_error),
                           "the zero polynomial");
                  t.expect(padic_roots(poly({1, 1}), 2000003, 5) ==
                               std::unexpected(MathError::overflow),
                           "prime too large for the residue search");
              })
        .test("hilbert_symbols",
              [](TestContext& t) {
                  t.expect(hilbert_symbol(q(-1), q(-1), 2) == -1, "(-1,-1)_2");
                  t.expect(hilbert_symbol(q(-1), q(-1), 3) == 1, "(-1,-1)_3");
                  t.expect(hilbert_symbol(q(2), q(3), 2) == -1, "(2,3)_2");
                  t.expect(hilbert_symbol(q(2), q(5), 5) == -1, "(2,5)_5");
                  t.expect(hilbert_symbol(q(5), q(5), 5) == 1, "(5,5)_5 = (5,-1)_5 = 1");
                  t.expect(hilbert_symbol(q(3), q(3), 3) == -1, "(3,3)_3 = (3,-1)_3 = -1");
                  t.expect(hilbert_symbol(q(1, 4), q(7), 2) == 1, "squares do not matter");
                  t.expect(hilbert_symbol_real(q(-1), q(-5)) == -1, "(-1,-5)_inf");
                  t.expect(hilbert_symbol_real(q(-1), q(5)) == 1, "(-1,5)_inf");
                  t.expect(hilbert_symbol(q(0), q(1), 3) == std::unexpected(MathError::domain_error),
                           "zero");
                  t.expect(hilbert_symbol(q(2), q(3), 9) == std::unexpected(MathError::domain_error),
                           "9 is not prime");
                  t.expect(is_square_in_qp(q(1, 9), 3) == true, "1/9");
                  t.expect(is_square_in_qp(q(17), 2) == true, "17 in Q_2");
                  t.expect(is_square_in_qp(q(3), 2) == false, "3 in Q_2");
                  t.expect(rational_valuation(q(18, 5), 3) == 2, "v_3(18/5)");
                  t.expect(rational_valuation(q(18, 5), 5) == -1, "v_5(18/5)");
              })
        .test("quadratic_forms",
              [](TestContext& t) {
                  t.expect(isotropic_over_q(form({1, 1, -1})) == true, "x^2 + y^2 = z^2");
                  t.expect(isotropic_over_q(form({1, 1, 1})) == false, "x^2 + y^2 + z^2");
                  t.expect(isotropic_over_q(form({1, 1, -3})) == false, "x^2 + y^2 = 3 z^2");
                  t.expect(isotropic_over_q(form({2, 3, -5})) == true, "2 + 3 = 5");
                  t.expect(isotropic_over_q(form({1, -2})) == false, "x^2 = 2 y^2");
                  t.expect(isotropic_over_q(form({1, -4})) == true, "x^2 = 4 y^2");
                  t.expect(isotropic_over_q(form({1, 1, 1, 1})) == false, "four squares");
                  t.expect(isotropic_over_q(form({1, 1, -1, -1})) == true, "hyperbolic");
                  t.expect(isotropic_over_q(form({1, 1, 1, 1, 1})) == false, "definite, five");
                  t.expect(isotropic_over_q(form({1, 1, 1, -1, 7})) == true, "five, indefinite");
                  t.expect(isotropic_over_qp(form({1, 1, 1}), 2) == false, "anisotropic at 2");
                  t.expect(isotropic_over_qp(form({1, 1, 1}), 3) == true, "isotropic at 3");
                  t.expect(isotropic_over_r(form({1, 1, 1})) == false, "definite over R");
                  // The Hasse invariant of x^2 + y^2 + z^2: (1,1)^3 = 1 everywhere.
                  t.expect(hasse_invariant(form({-1, -1, -1}), 2) == -1, "(-1,-1)^3 at 2");
                  t.expect(form_discriminant(form({2, -3, 5})) == q(-30), "discriminant");
                  t.expect(form_signature(form({2, -3, 5})) ==
                               std::pair<std::size_t, std::size_t>{2, 1},
                           "signature");
                  t.expect(equivalent_over_q(form({1, 1}), form({2, 2})) == true, "<1,1> = <2,2>");
                  t.expect(equivalent_over_q(form({1, 1}), form({1, 2})) == false, "<1,1> <> <1,2>");
                  t.expect(equivalent_over_q(form({1, -1}), form({2, -2})) == true, "hyperbolic planes");
                  t.expect(equivalent_over_q(form({1, 1, 1}), form({2, 2, 2})) == false,
                           "discriminants 1 and 8");
                  // 2^1500 is a square, so the forms are equivalent; the discriminants are too large to say so.
                  const BigRational square = BigRational::from_bigint(BigInt::from_i64(2).pow(1500));
                  t.expect_error(equivalent_over_q(form({1, 1}), {square, square}), MathError::overflow,
                                 "not decided is not a no");
                  t.expect(equivalent_over_qp(form({1, 1, 1}), form({1, 1, 3}), 3) == false,
                           "disc 1 vs 3 at 3");
                  t.expect(isotropic_over_q({}) == std::unexpected(MathError::domain_error), "empty");
                  t.expect(isotropic_over_q(form({1, 0})) == std::unexpected(MathError::domain_error),
                           "degenerate");
              })
        .run();
}
