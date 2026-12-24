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

// A number whose arithmetic fails above 100: a type with checked operations as the exact numbers are.
struct Small {
    int v{0};
    static auto make(int x) -> Result<Small> {
        return std::abs(x) > 100 ? nimblecas::make_error<Small>(MathError::overflow) : Result<Small>{Small{x}};
    }
    [[nodiscard]] auto add(const Small& o) const -> Result<Small> { return make(v + o.v); }
    [[nodiscard]] auto subtract(const Small& o) const -> Result<Small> { return make(v - o.v); }
    [[nodiscard]] auto multiply(const Small& o) const -> Result<Small> { return make(v * o.v); }
    [[nodiscard]] auto divide(const Small& o) const -> Result<Small> {
        return o.v == 0 ? nimblecas::make_error<Small>(MathError::division_by_zero) : make(v / o.v);
    }
    [[nodiscard]] auto negate() const -> Result<Small> { return make(-v); }
    auto operator==(const Small&) const -> bool = default;
};

// A number whose sums cannot fail and whose quotients can, as for BigRational.
struct Large {
    double v{0.0};
    [[nodiscard]] auto add(const Large& o) const -> Large { return {v + o.v}; }
    [[nodiscard]] auto negate() const -> Large { return {-v}; }
    [[nodiscard]] auto divide(const Large& o) const -> Result<Large> {
        return ::divide(v, o.v).transform([](double q) { return Large{q}; });
    }
    auto operator==(const Large&) const -> bool = default;
};

// Counts its copies, to show that a step hands its state on by a move.
struct Counted {
    std::shared_ptr<int> copies = std::make_shared<int>(0);
    int steps{0};
    Counted() = default;
    Counted(const Counted& o) : copies(o.copies), steps(o.steps) { ++*copies; }
    Counted(Counted&&) = default;
    auto operator=(const Counted& o) -> Counted& {
        copies = o.copies;
        steps = o.steps;
        ++*copies;
        return *this;
    }
    auto operator=(Counted&&) -> Counted& = default;
    ~Counted() = default;
};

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
                  t.expect(r == 3.0, "6/2 == 3");
              })
        .test("result_error_propagates_through_railway",
              [](TestContext& t) {
                  auto r = divide(1.0, 0.0).transform([](double v) { return v * 2.0; });
                  t.expect_error(r, MathError::division_by_zero, "error tag preserved through transform");
                  t.expect(r.transform_error(nimblecas::to_string_view) == std::unexpected(std::string_view{"division by zero"}),
                           "error renders to text");
              })
        .test("try_transform_stops_at_the_first_error",
              [](TestContext& t) {
                  int calls = 0;
                  const auto inverse = [&](double x) {
                      ++calls;
                      return divide(1.0, x);
                  };
                  const auto all = nimblecas::try_transform(std::array{1.0, 2.0, 4.0}, inverse);
                  t.expect(all == std::vector{1.0, 0.5, 0.25}, "every value in order");
                  calls = 0;
                  const auto stopped = nimblecas::try_transform(std::array{1.0, 0.0, 4.0}, inverse);
                  t.expect_error(stopped, MathError::division_by_zero, "the error");
                  t.expect_eq(calls, 2, "nothing runs after the error");
                  const auto none = nimblecas::try_transform(std::vector<double>{}, inverse);
                  t.expect(none == std::vector<double>{}, "an empty range");
              })
        .test("try_fold_stops_at_the_first_error",
              [](TestContext& t) {
                  const auto quotient = [](double sum, double x) { return divide(sum, x); };
                  const auto left = nimblecas::try_fold(std::array{2.0, 5.0}, 100.0, quotient);
                  t.expect(left == 10.0, "(100 / 2) / 5");
                  const auto stopped = nimblecas::try_fold(std::array{2.0, 0.0, 5.0}, 100.0, quotient);
                  t.expect_error(stopped, MathError::division_by_zero, "the error");
                  const auto none = nimblecas::try_fold(std::vector<double>{}, 7.0, quotient);
                  t.expect(none == 7.0, "an empty range gives the start");
              })
        .test("zip_results_keeps_the_first_error",
              [](TestContext& t) {
                  const auto both = nimblecas::zip_results(divide(6.0, 2.0), Result<std::string>{"a"});
                  t.expect(both == std::tuple{3.0, std::string{"a"}}, "both values");
                  const auto failed = nimblecas::zip_results(
                      divide(6.0, 2.0), nimblecas::make_error<int>(MathError::overflow), divide(1.0, 0.0));
                  t.expect_error(failed, MathError::overflow, "the first error");
                  const auto sum = nimblecas::zip_results(divide(6.0, 2.0), divide(8.0, 2.0)).transform([](const auto& pair) {
                      return std::apply(std::plus{}, pair);
                  });
                  t.expect(sum == 7.0, "3 + 4");
              })
        .test("try_for_each_stops_at_the_first_error",
              [](TestContext& t) {
                  std::vector<double> seen;
                  const auto keep = [&](double x) { return divide(1.0, x).transform([&](double q) { seen.push_back(q); }); };
                  t.expect(nimblecas::try_for_each(std::array{1.0, 2.0}, keep).has_value(), "no error");
                  t.expect(seen == std::vector{1.0, 0.5}, "each element once, in order");
                  t.expect_error(nimblecas::try_for_each(std::array{4.0, 0.0, 8.0}, keep), MathError::division_by_zero, "the error");
                  t.expect(seen == std::vector{1.0, 0.5, 0.25}, "nothing runs after the error");
                  t.expect(nimblecas::try_for_each(std::vector<double>{}, keep).has_value(), "an empty range");
              })
        .test("try_find_first_stops_at_a_find_or_an_error",
              [](TestContext& t) {
                  int calls = 0;
                  // The first quotient 12 / x below 4.
                  const auto small = [&](double x) {
                      ++calls;
                      return divide(12.0, x).transform([](double q) { return q < 4.0 ? std::optional{q} : std::nullopt; });
                  };
                  t.expect(nimblecas::try_find_first(std::array{1.0, 2.0, 6.0, 0.0}, small) == Result<std::optional<double>>{2.0}, "12 / 6");
                  t.expect_eq(calls, 3, "nothing runs after the find");
                  t.expect(nimblecas::try_find_first(std::array{1.0, 2.0}, small) == Result<std::optional<double>>{std::nullopt}, "nothing found is no error");
                  t.expect_error(nimblecas::try_find_first(std::array{1.0, 0.0, 6.0}, small), MathError::division_by_zero,
                                 "an error before the find");
              })
        .test("try_repeat_runs_until_the_condition_fails_or_a_step_does",
              [](TestContext& t) {
                  std::vector<int> work{3, 2, 1};
                  int sum = 0;
                  const auto empty_it = [&](int refused) {
                      return nimblecas::try_repeat([&] { return !work.empty(); }, [&]() -> Result<void> {
                          const int last = work.back();
                          work.pop_back();
                          sum += last;
                          return last == refused ? make_error<void>(MathError::domain_error) : Result<void>{};
                      });
                  };
                  t.expect(empty_it(0).has_value() && work.empty() && sum == 6, "every item once");
                  t.expect(empty_it(0).has_value() && sum == 6, "no step when the condition is false at the start");
                  work = {3, 2, 1};
                  t.expect_error(empty_it(2), MathError::domain_error, "the error of a step");
                  t.expect(work == std::vector{3} && sum == 9, "nothing runs after it");
              })
        .test("try_while_iterates_to_the_end_or_an_error",
              [](TestContext& t) {
                  // Newton for the square root of 2, from 1: 3/2, 17/12, 577/408.
                  struct Step {
                      double x;
                      int k;
                  };
                  const auto root = [](int most) {
                      return nimblecas::try_while(Step{1.0, 0}, [=](const Step& s) { return s.k < most; }, [](Step s) {
                          return divide(2.0, s.x).transform([&](double q) { return Step{(s.x + q) / 2.0, s.k + 1}; });
                      }).transform([](const Step& s) { return s.x; });
                  };
                  t.expect(root(0) == 1.0, "no step");
                  t.expect_that(root(3), [](double x) { return std::abs(x - 577.0 / 408.0) < 1e-15; }, "three steps");
                  const auto down = nimblecas::try_while(3.0, [](double) { return true; }, [](double x) { return divide(6.0, x - 3.0); });
                  t.expect_error(down, MathError::division_by_zero, "the error of the first step");
              })
        .test("the_state_is_moved_from_step_to_step",
              [](TestContext& t) {
                  const auto step = [](Counted c) -> Result<Counted> {
                      ++c.steps;
                      return c;
                  };
                  const auto one = [](const Counted& c) { return std::pair{*c.copies, c.steps}; };
                  t.expect(nimblecas::try_while(Counted{}, [](const Counted& c) { return c.steps < 5; }, step).transform(one) == std::pair{0, 5},
                           "try_while copies nothing");
                  t.expect(nimblecas::try_fold(std::views::iota(0, 5), Counted{}, [&](Counted c, int) { return step(std::move(c)); }).transform(one) ==
                               std::pair{0, 5},
                           "try_fold copies nothing");
              })
        .test("unpacked_and_assign_to",
              [](TestContext& t) {
                  const auto ratio = nimblecas::zip_results(divide(6.0, 2.0), divide(8.0, 2.0)).and_then(nimblecas::unpacked(divide));
                  t.expect(ratio == 0.75, "3 / 4");
                  double kept = 5.0;
                  t.expect(divide(1.0, 4.0).transform(nimblecas::assign_to(kept)).has_value() && kept == 0.25, "stored");
                  t.expect_error(divide(1.0, 0.0).transform(nimblecas::assign_to(kept)), MathError::division_by_zero, "the error");
                  t.expect(kept == 0.25, "an error stores nothing");
              })
        .test("arithmetic_on_the_railway",
              [](TestContext& t) {
                  const Small two{2};
                  const Small nine{9};
                  const Small zero{0};
                  t.expect(two.multiply(nine) + two == Small{20}, "2 * 9 + 2");
                  t.expect(two - two.multiply(nine) == Small{-16}, "2 - 2 * 9");
                  t.expect(nine * (nine - two.divide(two)) == Small{72}, "9 * (9 - 2 / 2)");
                  t.expect(nine.multiply(nine) / nine.subtract(two) == Small{11}, "81 / 7");
                  t.expect(-(nine.add(two) / two) == Small{-5}, "-(11 / 2)");
                  t.expect_error(nine.multiply(Small{50}) + two.divide(zero), MathError::overflow, "the left error comes first");
                  t.expect_error(two.divide(zero) + nine.multiply(Small{50}), MathError::division_by_zero, "in either order");
                  t.expect_error(two.multiply(two) / zero, MathError::division_by_zero, "the error of the operation itself");
                  const Large six{6.0};
                  t.expect(six + -six.divide(Large{4.0}) == Large{4.5}, "6 - 6 / 4 with sums that cannot fail");
                  t.expect_error(six.divide(Large{0.0}) + six, MathError::division_by_zero, "and an error before one");
              })
        .run();
}
