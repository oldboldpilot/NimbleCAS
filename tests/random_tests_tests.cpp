// Known answers for nimblecas.random_tests. Sources: Park and Miller's check value for their
// generator; the C++ standard's 10000th value of ranlux24_base; an exhaustive search in
// Python for the multiplier 23 modulo 10^8 + 1; Knuth's poker probabilities of five decimal digits and the
// percentage points of the collision test for 2^14 balls in 2^20 urns (volume 2, chapter 3); the
// relation 9 x - 6 y + z = 0 of RANDU.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.random_tests;
import nimblecas.rng;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::random_tests;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
auto near(double x, double want, double tolerance) -> bool { return std::abs(x - want) <= tolerance; }
struct Good {
    Rng source = Rng::seeded(2026);
    auto next() -> std::uint64_t { return source.next_u64() >> 1; }
    [[nodiscard]] auto range() const -> std::uint64_t { return std::uint64_t{1} << 63; }
};
auto digits(Generator auto& g, std::size_t count, std::uint64_t d) -> std::vector<std::uint64_t> {
    return take_units(g, count).transform([&](const auto& value) -> std::vector<std::uint64_t> { return value | std::views::transform([&](double u) { return static_cast<std::uint64_t>(u * static_cast<double>(d)); }) |
           std::ranges::to<std::vector<std::uint64_t>>(); }).value_or(std::vector<std::uint64_t>{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.random_tests")
        .test("generators",
              [](TestContext& t) {
                  t.with(LinearCongruential::make(2147483647, 16807, 0, 1), "make gives a value", [&](auto minimal) {
                      t.with(take(minimal, 10000), "take gives a value", [&](const auto& value) {
                          t.expect_eq(value.back(), std::uint64_t{1043618065}, "Park and Miller");
                      });
                  });
                  t.with(LinearCongruential::make(2147483647, 16807, 0, 1), "make gives a value", [&](auto jump) {
                      jump.skip(10000);
                      t.expect_eq(jump.state(), std::uint64_t{1043618065}, "skip");
                  });
                  t.with(LinearCongruential::make(2147483563, 40014, 0, 19780503), "make gives a value", [&](auto seeder) {
                      t.with(take(seeder, 24), "take gives a value", [&](std::vector<std::uint64_t> first) {
                          std::ranges::for_each(first, [](std::uint64_t& x) { x %= 1U << 24; });
                          t.with(SubtractWithBorrow::make(1U << 24, 10, first, first.back() == 0), "make gives a value", [&](auto borrow) {
                              t.with(take(borrow, 10000), "take gives a value", [&](const auto& value) {
                                  t.expect_eq(value.back(), std::uint64_t{7937952}, "ranlux24_base");
                              });
                          });
                      });
                  });
                  t.with(LaggedFibonacci::make(LaggedOperation::add, 1, 63, {0, 1}), "make gives a value", [&](auto fibonacci) {
                      t.with(take(fibonacci, 80), "take gives a value", [&](const auto& value) {
                          t.expect_eq(value.back(), std::uint64_t{37889062373143906}, "Fibonacci number 81");
                      });
                  });
                  t.expect(!LinearCongruential::make(1, 0, 0, 0) && !LaggedFibonacci::make(LaggedOperation::add, 1, 8, {2, 4}) &&
                               !SubtractWithBorrow::make(10, 2, {1, 2}), "refused");
              })
        .test("theory",
              [](TestContext& t) {
                  t.expect(has_full_period(big(100), big(21), big(3)) == true && has_full_period(big(100), big(11), big(3)) == false &&
                               has_full_period(big(100), big(21), big(5)) == false, "decimal");
                  t.expect_that(zip_results(potency(big(100), big(21)), potency(big(100), big(3))), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == 2U && !second;
                  }, "potency");
                  t.with(spectral_test(BigInt::from_i64(1LL << 29), big(65539), 3), "spectral_test gives a value", [&](const auto& randu) {
                      t.expect(randu.back().nu_squared == big(118) && randu.back().merit < 0.001, "9 -6 1");
                  });
                  t.with(spectral_test(big(100000001), big(23), 6), "spectral_test gives a value", [&](const auto& lehmer) {
                      std::vector<BigInt> squares;
                      std::ranges::transform(lehmer, std::back_inserter(squares), &SpectralValue::nu_squared);
                      t.expect(squares == std::vector<BigInt>{big(530), big(530), big(530), big(530), big(447)}, "multiplier 23");
                  });
                  t.expect(!spectral_test(big(1), big(1), 2) && !spectral_test(big(9), big(4), 11), "refused");
              })
        .test("probabilities",
              [](TestContext& t) {
                  t.with(poker_probabilities(10, 5), "poker_probabilities gives a value", [&](const auto& poker) {
                      t.expect(near(poker.at(1), 0.0001, 1e-12) && near(poker.at(2), 0.0135, 1e-12) && near(poker.at(3), 0.18, 1e-12) &&
                                   near(poker.at(4), 0.504, 1e-12) && near(poker.at(5), 0.3024, 1e-12), "five digits");
                  });
                  t.with(collision_probabilities(1U << 20, 1U << 14), "collision_probabilities gives a value", [&](const auto& collisions) {
                      const auto at_most = [&](std::size_t c) { return std::ranges::fold_left(collisions | std::views::take(c + 1), 0.0, std::plus{}); };
                      t.expect(near(at_most(101), 0.009, 6e-4) && near(at_most(108), 0.043, 6e-4) && near(at_most(119), 0.244, 6e-4) &&
                                   near(at_most(126), 0.476, 6e-4) && near(at_most(134), 0.742, 6e-4) && near(at_most(145), 0.946, 6e-4) &&
                                   near(at_most(153), 0.989, 6e-4), "percentage points");
                  });
                  t.expect_that(pearson_test(std::vector<std::size_t>{10, 20}, std::vector<double>{0.5, 0.5}), [&](const auto& value) {
                      return near(value.p_value, 0.0679, 1e-4);
                  }, "one degree");
                  t.expect(!pearson_test(std::vector<std::size_t>{4, 4}, std::vector<double>{0.5, 0.5}), "too few");
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto refused = std::unexpected(MathError::overflow);
                  Good good;
                  t.expect(take(good, kHuge) == refused && take_units(good, kHuge) == refused && !Shuffled<Good>::make(good, kHuge) && !Shuffled<Good>::make(good, 0), "numbers");
                  t.expect(poker_probabilities(kHuge, kHuge) == refused && poker_probabilities(0, 1) == std::unexpected(MathError::domain_error) &&
                               coupon_probabilities(kHuge - 1, kHuge) == refused && collision_probabilities(1, kHuge) == refused, "probabilities");
                  t.expect(!serial_correlation(std::vector<double>{1.7e308, -1.7e308, -1.7e308}), "a difference that does not fit");
              })
        .test("p-values of a good generator are uniform",
              [](TestContext& t) {
                  Good good;
                  std::map<std::string, std::vector<double>> p;
                  for (int i = 0; i < 150; ++i) {
                      t.with(take_units(good, 4000), "take_units gives a value", [&](const auto& u) {
                          const auto d = digits(good, 4000, 5);
                          t.with(frequency_test(d, 5), "frequency_test gives a value", [&](const auto& value) {
                              p["frequency"].push_back(value.p_value);
                          });
                          t.with(serial_test(d, 5), "serial_test gives a value", [&](const auto& value) {
                              p["serial"].push_back(value.p_value);
                          });
                          t.with(gap_test(u, 0.2, 0.6, 7), "gap_test gives a value", [&](const auto& value) {
                              p["gap"].push_back(value.p_value);
                          });
                          t.with(poker_test(d, 5, 5), "poker_test gives a value", [&](const auto& value) {
                              p["poker"].push_back(value.p_value);
                          });
                          t.with(coupon_collector_test(d, 5, 18), "coupon_collector_test gives a value", [&](const auto& value) {
                              p["coupon"].push_back(value.p_value);
                          });
                          t.with(permutation_test(u, 4), "permutation_test gives a value", [&](const auto& value) {
                              p["permutation"].push_back(value.p_value);
                          });
                          t.with(separate_runs_test(u, 5), "separate_runs_test gives a value", [&](const auto& value) {
                              p["separate runs"].push_back(value.p_value);
                          });
                          t.with(runs_test(u), "runs_test gives a value", [&](const auto& value) {
                              p["runs"].push_back(value.p_value);
                          });
                          t.with(maximum_test(u, 5, 20), "maximum_test gives a value", [&](const auto& value) {
                              p["maximum"].push_back(value.p_value);
                          });
                          t.with(serial_correlation(u, 3), "serial_correlation gives a value", [&](const auto& value) {
                              p["correlation"].push_back(value.p_value);
                          });
                      });
                  }
                  for (auto& [name, values] : p) {
                      std::ranges::sort(values);
                      double distance = 0;  // of Kolmogorov and Smirnov
                      for (std::size_t i = 0; i < values.size(); ++i) {
                          distance = std::max(distance, std::abs(values[i] - (static_cast<double>(i) + 0.5) / 150));
                      }
                      t.expect(distance < 0.16, name);  // 1.95 / sqrt(150): a chance of about 0.001 each
                  }
              })
        .test("bad generators are found",
              [](TestContext& t) {
                  // The low bits of a generator modulo a power of two alternate.
                  t.with(LinearCongruential::make(1U << 31, 1103515245, 12345, 1), "make gives a value", [&](auto low) {
                      t.with(take(low, 4000), "take gives a value", [&](auto bits) {
                          std::ranges::for_each(bits, [](std::uint64_t& x) { x %= 2; });
                          t.expect_that(serial_test(bits, 2, 3), [&](const auto& value) { return value.p_value < 1e-9; }, "low bits");
                      });
                  });
                  // Additive generators have no neighbours x, y with a sum between them.
                  t.with(LaggedFibonacci::make(LaggedOperation::add, 1, 40, {123456789, 987654321}), "make gives a value", [&](auto additive) {
                      t.expect_that(take_units(additive, 6000).and_then([&](const auto& value) { return permutation_test(value, 3); }), [&](const auto& got) {
                          return got.p_value < 1e-9;
                      }, "Fibonacci");
                  });
                  // RANDU in cubes.
                  t.with(LinearCongruential::make(1U << 31, 65539, 0, 1), "make gives a value", [&](auto randu) {
                      const auto u = digits(randu, 3 * 16384, 100);
                      std::vector<std::uint64_t> cells;
                      for (std::size_t i = 0; i + 2 < u.size(); i += 3) {
                          cells.push_back(u[i] * 10000 + u.at(i + 1) * 100 + u.at(i + 2));
                      }
                      t.expect_that(collision_test(cells, 1000000), [&](const auto& value) { return value.at_least < 1e-9; }, "RANDU");
                  });
                  // Equidistant values have equal spacings.
                  std::vector<std::uint64_t> days;
                  for (std::uint64_t i = 0; i < 64; ++i) {
                      days.push_back(i * i * 1000 % (1U << 20));
                  }
                  t.expect_that(birthday_spacings_test(days, 1U << 20), [&](const auto& value) { return value.p_value < 1e-6; }, "squares");
                  std::vector<double> ramp(100);
                  std::iota(ramp.begin(), ramp.end(), 0.0);
                  t.expect_that(serial_correlation(ramp), [&](const auto& value) {
                      return value.coefficient > 0.9 && serial_correlation(std::vector<double>(9, 1.0)) == std::unexpected(MathError::undefined_value);
                  }, "ramp");
                  t.expect(!serial_correlation(ramp, 50) && !serial_correlation(ramp, 4 * ramp.size()) && !runs_test(std::vector<double>(100, 0.5)), "refused");
              })
        .test("L'Ecuyer's combination",
              [](TestContext& t) {
                  // The two generators of Comm. ACM 31 (1988) 742, both from 1. The first difference is 40014 - 40692 modulo 2147483563; the 10000th value
                  // from Python's integers.
                  const auto pair = zip_results(LinearCongruential::make(2147483563, 40014, 0, 1), LinearCongruential::make(2147483399, 40692, 0, 1));
                  t.with(pair, "generators", [&](const auto& both) {
                      const auto& [a, b] = both;
                      CombinedCongruential g(a, b);
                      CombinedCongruential other(b, a);
                      const auto values = take(g, 10000);
                      t.expect(g.range() == 2147483563 && values.transform([](const auto& v) { return std::pair{v.front(), v.back()}; }) == std::pair{std::uint64_t{2147482885}, std::uint64_t{2060321753}} && take(other, 10000) == values, "in either order");
                  });
              })
        .run();
}
