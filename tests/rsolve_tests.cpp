// Known answers for nimblecas.rsolve. Sources: the published values of F_100 and of OEIS
// A000522, and closed forms derived by hand (stated at each case).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.evalnum;
import nimblecas.rsolve;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321));
}

auto poly(std::initializer_list<std::int64_t> low_first) -> BigRationalPoly {
    std::vector<BigRational> c;
    for (const auto v : low_first) {
        c.push_back(q(v));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

auto recurrence(std::vector<std::int64_t> c, std::vector<std::int64_t> initial,
                std::vector<ForcingTerm> forcing = {}) -> LinearRecurrence {
    LinearRecurrence r;
    for (const auto v : c) {
        r.coefficients.push_back(q(v));
    }
    for (const auto v : initial) {
        r.initial.push_back(q(v));
    }
    r.forcing = std::move(forcing);
    return r;
}

// The closed form, evaluated exactly and through its expression, against `expected`.
auto check(TestContext& t, const LinearRecurrence& r, std::function<double(std::int64_t)> expected,
           std::string_view what) -> void {
    const auto closed = solve_linear_recurrence(r);
    t.expect(closed.has_value(), std::format("{}: solved", what));
    if (!closed) {
        return;
    }
    const auto expression = closed->to_expr("n");
    t.expect(expression.has_value(), std::format("{}: expression", what));
    for (auto n = closed->valid_from; n < closed->valid_from + 12; ++n) {
        const auto want = expected(n);
        const auto exact = closed->value(n);
        const auto term = linear_nth_term(r, n);
        const auto numeric =
            expression ? eval_double(*expression, "n", static_cast<double>(n))
                       : make_error<double>(MathError::overflow);
        const auto tolerance = 1e-9 * (1.0 + std::abs(want));
        t.expect(exact && std::abs(exact->to_double() - want) <= tolerance,
                 std::format("{}: value({})", what, n));
        t.expect(term && std::abs(term->to_double() - want) <= tolerance,
                 std::format("{}: nth_term({})", what, n));
        t.expect(numeric && std::abs(*numeric - want) <= tolerance,
                 std::format("{}: expr at {}", what, n));
    }
}

auto ratio_is(TestContext& t, const BigRationalPoly& num, const BigRationalPoly& den,
              const BigRationalPoly& y_num, const BigRationalPoly& y_den, std::string_view what)
    -> void {
    const auto r = gosper(num, den);
    t.expect(r && r->summable, std::format("{}: summable", what));
    if (r && r->summable) {
        t.expect(r->y_num.multiply(y_den).is_equal(y_num.multiply(r->y_den)),
                 std::format("{}: y = {} / {}", what, r->y_num.to_string("n"),
                             r->y_den.to_string("n")));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.rsolve")
        .test("fibonacci",
              [](TestContext& t) {
                  const auto r = recurrence({1, 1}, {0, 1});
                  t.with(linear_nth_term(r, 100), "F_100", [&](const auto& f100) {
                      t.expect(f100.to_string() == "354224848179261915075", "F_100");
                      check(t, r,
                            [](std::int64_t n) {
                                const double s = std::sqrt(5.0);
                                return std::round((std::pow((1 + s) / 2, static_cast<double>(n)) -
                                                   std::pow((1 - s) / 2, static_cast<double>(n))) /
                                                  s);
                            },
                            "binet");
                      const auto closed = solve_linear_recurrence(r);
                      t.expect(closed && closed->terms.size() == 1 && closed->terms[0].radicand == q(5) &&
                                   closed->terms[0].u == q(1, 2) && closed->terms[0].v == q(1, 2) &&
                                   closed->terms[0].s == q(0) && closed->terms[0].t == q(1, 5),
                               "Binet: c = sqrt5 / 5");
                      t.expect(closed && closed->value(100) && *closed->value(100) == f100,
                               "closed form of F_100");
                  });
              })
        .test("inhomogeneous_and_resonance",
              [](TestContext& t) {
                  // Tower of Hanoi: 2^n - 1.
                  check(t, recurrence({2}, {0}, {{poly({1}), q(1)}}),
                        [](std::int64_t n) { return std::ldexp(1.0, static_cast<int>(n)) - 1; },
                        "hanoi");
                  // a_n = 2 a_{n-1} + 2^n: resonance, n 2^n.
                  check(t, recurrence({2}, {0}, {{poly({1}), q(2)}}),
                        [](std::int64_t n) {
                            return static_cast<double>(n) * std::ldexp(1.0, static_cast<int>(n));
                        },
                        "resonance");
                  // Sum of squares.
                  check(t, recurrence({1}, {0}, {{poly({0, 0, 1}), q(1)}}),
                        [](std::int64_t n) {
                            return static_cast<double>(n * (n + 1) * (2 * n + 1) / 6);
                        },
                        "squares");
              })
        .test("complex_repeated_and_zero_roots",
              [](TestContext& t) {
                  // a_n = -a_{n-2}: 1, 2, -1, -2, ...
                  check(t, recurrence({0, -1}, {1, 2}),
                        [](std::int64_t n) {
                            return std::array{1.0, 2.0, -1.0, -2.0}.at(
                                static_cast<std::size_t>(n % 4));
                        },
                        "period four");
                  // a_n = 2 a_{n-1} - 2 a_{n-2}, a = 0, 1: Im (1+i)^n.
                  check(t, recurrence({2, -2}, {0, 1}),
                        [](std::int64_t n) {
                            return std::pow(std::complex<double>{1, 1}, static_cast<int>(n)).imag();
                        },
                        "1+i");
                  // (x-1)^3: a_n = n^2.
                  check(t, recurrence({3, -3, 1}, {0, 1, 4}),
                        [](std::int64_t n) { return static_cast<double>(n * n); }, "triple root");
                  // x^2 - 3x = x (x - 3): a_0 is a transient.
                  const auto r = recurrence({3, 0}, {7, 2});
                  const auto closed = solve_linear_recurrence(r);
                  t.expect(closed && closed->valid_from == 1, "valid_from");
                  t.expect(closed && closed->value(0) == std::unexpected(MathError::domain_error),
                           "below valid_from");
                  check(t, r,
                        [](std::int64_t n) {
                            return 2.0 * std::pow(3.0, static_cast<double>(n - 1));
                        },
                        "zero root");
              })
        .test("linear_refusals",
              [](TestContext& t) {
                  // x^3 - x - 1 is irreducible: no closed form here, but the terms are exact
                  // (Perrin, OEIS A001608: a_10 = 17).
                  const auto perrin = recurrence({0, 1, 1}, {3, 0, 2});
                  t.expect(solve_linear_recurrence(perrin) == std::unexpected(MathError::not_implemented),
                           "cubic factor");
                  const auto a10 = linear_nth_term(perrin, 10);
                  t.expect(a10 && *a10 == q(17), "Perrin a_10");
                  t.expect(linear_nth_term(perrin, -1) == std::unexpected(MathError::domain_error), "n < 0");
                  t.expect(linear_nth_term(perrin, 100001) == std::unexpected(MathError::not_implemented),
                           "n too large");
                  t.expect(linear_iterate(recurrence({1}, {1, 2}), 3) ==
                               std::unexpected(MathError::domain_error),
                           "initial size");
              })
        .test("size_limits",
              [](TestContext& t) {
                  // Each of these ran for more than five seconds before it was refused.
                  LinearRecurrence r = recurrence({1, 1, 1, 1, 1, 1}, {1, 1, 1, 1, 1, 1});
                  for (auto& c : r.coefficients) {
                      c = exact_number("1/123456789012345678901");
                  }
                  t.expect(linear_iterate(r, 200) == std::unexpected(MathError::not_implemented),
                           "fraction iteration");
                  t.expect(spectral_factors(poly({148071233680000, 5, 20, 18286431, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "large coefficients");
                  // (x^2 + x + 1)^2 (x^2 - 3)(2x - 5): found without a general factorization.
                  const auto p = poly({1, 1, 1})
                                     .multiply(poly({1, 1, 1}))
                                     .multiply(poly({-3, 0, 1}))
                                     .multiply(poly({-5, 2}));
                  const auto f = spectral_factors(p);
                  t.expect(f && f->size() == 3, "linear and quadratic factors");
                  t.expect(spectral_factors(poly({1, 0, 0, 0, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "x^4 + 1");
              })
        .test("first_order",
              [](TestContext& t) {
                  // OEIS A000522: a(n) = n a(n-1) + 1: 1, 2, 5, 16, 65, 326, 1957.
                  t.with(solve_first_order({poly({1, 1}), poly({1}), poly({1}), poly({1}), 0, q(1)}), "solved", [&](const auto& s) {
                      std::int64_t n = 0;
                      for (const std::int64_t want : {1, 2, 5, 16, 65, 326, 1957}) {
                          const auto a = s.term(n++);
                          t.expect(a && *a == q(want), std::format("a({})", n - 1));
                      }
                      t.expect(s.term(-1) == std::unexpected(MathError::domain_error), "before start");
                  });
                  t.expect(solve_first_order(
                               {poly({1}), poly({-3, 1}), poly({1}), poly({1}), 0, q(1)})
                                    == std::unexpected(MathError::domain_error),
                           "pole at n = 3");
              })
        .test("system",
              [](TestContext& t) {
                  t.with(BigMatrix::from_rows({{q(1), q(1)}, {q(1), q(0)}}), "from_rows gives a value", [&](const auto& a) {
                      const std::vector<BigRational> zero{q(0), q(0)};
                      const std::vector<BigRational> initial{q(1), q(0)};
                      const auto x = linear_system_term(a, zero, initial, 100);
                      t.expect(x && x->at(1).to_string() == "354224848179261915075", "F_100");
                      // x' = x/2 + 1, x_0 = 0: 2 - 2^(1-n).
                      t.with(BigMatrix::from_rows({{q(1, 2)}}), "from_rows gives a value", [&](const auto& half) {
                          const auto y = linear_system_term(half, std::vector{q(1)}, std::vector{q(0)}, 10);
                          t.expect(y && y->at(0) == q(1023, 512), "affine");
                      });
                      t.expect(linear_system_term(a, std::vector{q(0)}, initial, 1) ==
                                   std::unexpected(MathError::domain_error),
                               "shape");
                  });
              })
        .test("master_theorem",
              [](TestContext& t) {
                  struct Case {
                      std::int64_t a, b, c, k;
                      double n, theta;
                  };
                  const double n = 4096.0;
                  const double log_n = std::log(n);
                  for (const auto& x : {Case{2, 2, 1, 0, n, n * log_n},        // merge sort
                                        Case{1, 2, 0, 0, n, log_n},            // binary search
                                        Case{3, 2, 1, 0, n, std::pow(n, std::log2(3.0))},
                                        Case{7, 2, 2, 0, n, std::pow(n, std::log2(7.0))},
                                        Case{8, 2, 1, 5, n, n * n * n},
                                        Case{2, 2, 2, 1, n, n * n * log_n}}) {
                      const auto r = master_theorem(q(x.a), q(x.b), q(x.c), x.k);
                      const auto v = r ? eval_double(r->theta, "n", x.n)
                                       : make_error<double>(MathError::domain_error);
                      t.expect(v && std::abs(*v - x.theta) <= 1e-9 * x.theta,
                               std::format("T = {} T(n/{}) + n^{} log^{}", x.a, x.b, x.c, x.k));
                  }
                  t.expect(master_theorem(q(2), q(2), q(1), -1) ==
                               std::unexpected(MathError::not_implemented),
                           "gap");
                  t.expect(master_theorem(q(1, 2), q(2), q(1), 0) ==
                               std::unexpected(MathError::domain_error),
                           "a < 1");
              })
        .test("gosper",
              [](TestContext& t) {
                  // t = n n!: T = n!, so y = 1/n.
                  ratio_is(t, poly({1, 2, 1}), poly({0, 1}), poly({1}), poly({0, 1}), "n n!");
                  // t = 1/(n(n+1)): T = -1/n, y = -(n+1).
                  ratio_is(t, poly({0, 1}), poly({2, 1}), poly({-1, -1}), poly({1}), "telescoping");
                  // t = n^2: T = n(n-1)(2n-1)/6.
                  ratio_is(t, poly({1, 2, 1}), poly({0, 0, 1}), poly({1, -3, 2}), poly({0, 6}),
                           "squares");
                  // t = n 2^n: T = (n-2) 2^n.
                  ratio_is(t, poly({2, 2}), poly({0, 1}), poly({-2, 1}), poly({0, 1}), "n 2^n");
                  // t = C(2n,n)/4^n: T = 2n t.
                  ratio_is(t, poly({1, 2}), poly({2, 2}), poly({0, 2}), poly({1}), "central");
                  // t = (-1)^n: T = -t/2.
                  ratio_is(t, poly({-1}), poly({1}), poly({-1}), poly({2}), "alternating");
                  // y = n (n^2 + n + 3) / (1 - 2n), by construction: the polynomial part of the
                  // solution has a larger degree than the right-hand side suggests.
                  ratio_is(t, poly({1, 0, 1}).multiply(poly({-1, -2})),
                           poly({5, 3, 1}).multiply(poly({1, -2})), poly({0, 3, 1, 1}),
                           poly({1, -2}), "cancelling leading terms");
                  // y = (4n/3 - 4) / (-3n/2 - 4) gives a solution of degree about 50.
                  const auto ratio = gosper(
                      BigRationalPoly::from_coeffs({q(-8), q(-1, 6)})
                          .multiply(BigRationalPoly::from_coeffs({q(-11, 2), q(-3, 2)})),
                      BigRationalPoly::from_coeffs({q(-8, 3), q(4, 3)})
                          .multiply(BigRationalPoly::from_coeffs({q(-4), q(-3, 2)})));
                  t.expect(ratio && ratio->summable, "high degree");
                  // t = (n + 1/p) 2^n: T = (n - 2 + 1/p) 2^n. A modular test for common factors
                  // that uses a p which divides the denominators must not lose the shift.
                  for (const std::int64_t p : {7LL, 998244353LL, 1000000007LL, 1000000009LL,
                                               2147483647LL}) {
                      ratio_is(t,
                               BigRationalPoly::from_coeffs({q(2).add(q(2, p)), q(2)}),
                               BigRationalPoly::from_coeffs({q(1, p), q(1)}),
                               BigRationalPoly::from_coeffs({q(1, p).subtract(q(2)), q(1)}),
                               BigRationalPoly::from_coeffs({q(1, p), q(1)}),
                               std::format("(n + 1/{}) 2^n", p));
                  }
                  // n!, 1/n and 1/n! have no hypergeometric antidifference.
                  const auto factorial = gosper(poly({1, 1}), poly({1}));
                  t.expect(factorial && !factorial->summable, "n!");
                  const auto harmonic = gosper(poly({0, 1}), poly({1, 1}));
                  t.expect(harmonic && !harmonic->summable, "harmonic");
                  const auto e = gosper(poly({1}), poly({1, 1}));
                  t.expect(e && !e->summable, "1/n!");
                  t.expect(gosper(poly({}), poly({1})) == std::unexpected(MathError::domain_error), "zero");
              })
        .run();
}
