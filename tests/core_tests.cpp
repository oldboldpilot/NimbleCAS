// Tests for nimblecas.core: CowPtr semantics and railway-oriented Result handling.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.testing;

using nimblecas::CowPtr;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto divide(double numerator, double denominator) -> Result<double> {
    if (denominator == 0.0) {
        return nimblecas::make_error<double>(MathError::division_by_zero);
    }
    return numerator / denominator;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.core")
        .test("cow_shares_payload_until_write",
              [](TestContext& t) {
                  const auto original = CowPtr<std::vector<int>>::make(std::vector<int>{1, 2, 3});
                  auto shared = original;  // O(1) refcount bump, shares payload
                  t.expect_eq(original.use_count(), 2L, "two handles share one payload");

                  shared.write().push_back(4);  // copy-on-write detach

                  t.expect_eq(original.read().size(), std::size_t{3}, "original unchanged");
                  t.expect_eq(shared.read().size(), std::size_t{4}, "mutated copy grew");
                  t.expect_eq(original.use_count(), 1L, "handles detached after write");
              })
        .test("cow_write_when_unique_does_not_copy",
              [](TestContext& t) {
                  auto p = CowPtr<std::vector<int>>::make(std::vector<int>{10});
                  const std::weak_ptr<const std::vector<int>> before = p.operator->();  // no use_count
                  p.write().push_back(20);  // sole owner: no detach expected
                  const auto after = p.operator->();
                  t.expect(!before.owner_before(after) && !after.owner_before(before),
                           "unique payload mutated in place");
                  t.expect_eq(p.read().size(), std::size_t{2}, "value updated");
              })
        .test("result_carries_value",
              [](TestContext& t) {
                  auto r = divide(6.0, 2.0);
                  t.expect(r.has_value(), "6/2 yields a value");
                  t.expect_eq(r.value(), 3.0, "6/2 == 3");
              })
        .test("result_error_propagates_through_railway",
              [](TestContext& t) {
                  auto r = divide(1.0, 0.0).transform([](double v) { return v * 2.0; });
                  t.expect(!r.has_value(), "division by zero short-circuits the chain");
                  t.expect(r == std::unexpected(MathError::division_by_zero),
                           "error tag preserved through transform");
                  t.expect_eq(nimblecas::to_string_view(r.error()),
                              std::string_view{"division by zero"}, "error renders to text");
              })
        .test("try_transform_stops_at_the_first_error",
              [](TestContext& t) {
                  int calls = 0;
                  const auto inverse = [&](double x) {
                      ++calls;
                      return divide(1.0, x);
                  };
                  const auto all = nimblecas::try_transform(std::array{1.0, 2.0, 4.0}, inverse);
                  t.expect(all && *all == std::vector{1.0, 0.5, 0.25}, "every value in order");
                  calls = 0;
                  const auto stopped = nimblecas::try_transform(std::array{1.0, 0.0, 4.0}, inverse);
                  t.expect(!stopped && stopped == std::unexpected(MathError::division_by_zero), "the error");
                  t.expect_eq(calls, 2, "nothing runs after the error");
                  const auto none = nimblecas::try_transform(std::vector<double>{}, inverse);
                  t.expect(none && none->empty(), "an empty range");
              })
        .test("try_fold_stops_at_the_first_error",
              [](TestContext& t) {
                  const auto quotient = [](double sum, double x) { return divide(sum, x); };
                  const auto left = nimblecas::try_fold(std::array{2.0, 5.0}, 100.0, quotient);
                  t.expect(left && *left == 10.0, "(100 / 2) / 5");
                  const auto stopped = nimblecas::try_fold(std::array{2.0, 0.0, 5.0}, 100.0, quotient);
                  t.expect(!stopped && stopped == std::unexpected(MathError::division_by_zero), "the error");
                  const auto none = nimblecas::try_fold(std::vector<double>{}, 7.0, quotient);
                  t.expect(none && *none == 7.0, "an empty range gives the start");
              })
        .test("zip_results_keeps_the_first_error",
              [](TestContext& t) {
                  const auto both = nimblecas::zip_results(divide(6.0, 2.0), Result<std::string>{"a"});
                  t.expect(both && *both == std::tuple{3.0, std::string{"a"}}, "both values");
                  const auto failed = nimblecas::zip_results(
                      divide(6.0, 2.0), nimblecas::make_error<int>(MathError::overflow), divide(1.0, 0.0));
                  t.expect(!failed && failed == std::unexpected(MathError::overflow), "the first error");
                  const auto sum = nimblecas::zip_results(divide(6.0, 2.0), divide(8.0, 2.0)).transform([](const auto& pair) {
                      return std::apply(std::plus{}, pair);
                  });
                  t.expect(sum && *sum == 7.0, "3 + 4");
              })
        .run();
}
