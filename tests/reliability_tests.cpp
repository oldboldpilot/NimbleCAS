// Known-answer tests for nimblecas.reliability.
// @author Olumuyiwa Oluwasanmi
//
// References: sums over all states of a bridge of five components written out in Python, and the formulas of MIL-HDBK-189, of
// Lawless and Nadeau and of Clopper and Pearson with the chi-squared, binomial and normal laws of SciPy 1.18.1.

import std;
import nimblecas.core;
import nimblecas.reliability;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;
using Sets = std::vector<std::vector<std::size_t>>;

auto near(double got, double want, double tolerance = 1e-12) -> bool { return std::abs(got - want) <= tolerance * std::max(1.0, std::abs(want)); }
auto relative(double got, double want) -> bool { return std::abs(got - want) <= 1e-12 * std::abs(want); }

const Values kP{0.9, 0.8, 0.7, 0.95, 0.6};

auto bridge(TestContext& t) -> void {
    // Components 0 and 1 leave the left end, 2 and 3 reach the right one, and 4 connects the middles.
    t.with(EventSystem::from_sets(5, Sets{{0, 2}, {1, 3}, {0, 4, 3}, {1, 4, 2}, {0, 1, 2}}), "the bridge", [&](const EventSystem& s) {
        t.expect_that(s.probability(kP), [](double p) { return near(p, 0.94366); }, "its reliability");
        t.expect_that(s.importance(kP),
                      [](const std::vector<EventImportance>& i) {
                          const std::vector<EventImportance> want{{0.1854, 0.1768221605239175, 0.8307017357946717, 1.0196469067248795, 0.8231778394760823},
                                                                  {0.1997, 0.16929826420532817, 0.8231778394760824, 1.0423245660513318, 0.8307017357946717},
                                                                  {0.1158, 0.08589958247673957, 0.7032193798613906, 1.0368141067757455, 0.9141004175232603},
                                                                  {0.2948, 0.29678062013860923, 0.9141004175232603, 1.015620032638874, 0.7032193798613906},
                                                                  {0.0541, 0.034397982324142186, 0.5952567662081681, 1.0229319882160945, 0.9656020176758576}};
                          return std::ranges::equal(i, want, [](const EventImportance& a, const EventImportance& b) {
                              return near(a.birnbaum, b.birnbaum) && near(a.criticality, b.criticality) && near(a.fussell_vesely, b.fussell_vesely) && near(a.achievement, b.achievement) && near(a.prevented, b.prevented);
                          });
                      },
                      "importance");
        t.expect(s.minimal_sets() == Sets{{0, 2}, {1, 3}, {0, 3, 4}, {1, 2, 4}}, "path sets");
        t.expect(s.preventing_sets() == Sets{{0, 1}, {2, 3}, {0, 3, 4}, {1, 2, 4}}, "cut sets");
        t.expect(s.happens({true, false, false, true, true}) == true && s.happens({true, false, false, true, false}) == false, "single states");
    });
    // Two of three with one common event: 3 AND (at least 2 of 0, 1, 2).
    t.with(EventSystem::from_gates(4, {{.least = 2, .inputs = {0, 1, 2}}, {.least = 2, .inputs = {4, 3}}}), "a tree", [&](const EventSystem& s) {
        t.expect(s.minimal_sets() == Sets{{0, 1, 3}, {0, 2, 3}, {1, 2, 3}} && s.preventing_sets() == Sets{{3}, {0, 1}, {0, 2}, {1, 2}}, "its sets");
        t.expect_that(s.probability(Values{0.1, 0.1, 0.1, 0.5}), [](double p) { return relative(p, 0.5 * (3.0 * 0.01 * 0.9 + 0.001)); }, "its probability");
    });
}
auto counts(TestContext& t) -> void {
    const Values want{0.00012, 0.0043, 0.0491, 0.2257, 0.4335, 0.28728};
    t.expect_that(success_count_law(kP), [&](const Values& v) { return std::ranges::equal(v, want, relative); }, "the number that works");
    t.expect_that(run_probability(kP, 2), [](double p) { return relative(p, 0.95688); }, "two in a row");
    t.expect_that(run_probability(kP, 6), [](double p) { return p == 0.0; }, "a run longer than the line");
    t.expect_that(availability(0.1, 0.9, 2.0), [](double a) { return relative(a, 0.9 + 0.1 * std::exp(-2.0)); }, "availability");
    t.expect_that(availability(0.1, 0.9, std::numeric_limits<double>::infinity()), [](double a) { return relative(a, 0.9); }, "at a late time");
}
auto repairs(TestContext& t) -> void {
    const Values ages{5.0, 40.0, 43.0, 175.0, 389.0, 712.0, 747.0, 795.0, 1299.0, 1478.0};
    const auto trend = [&](const Result<TrendTest>& r, double statistic, double p, std::string_view what) { t.expect_that(r, [&](const TrendTest& v) { return near(v.statistic, statistic) && near(v.p_value, p); }, what); };
    trend(laplace_trend_test(ages, 1500.0), -1.3269491826491826, 0.18452549336746582, "Laplace, a set time");
    trend(laplace_trend_test(ages, 1478.0), -1.910959077723714, 0.05600984000543018, "Laplace, up to a failure");
    trend(power_law_trend_test(ages, 1500.0), 37.228081483483166, 0.02197271423159328, "chi-squared, a set time");
    trend(power_law_trend_test(ages, 1478.0), 36.93257577184008, 0.0106950108330502, "chi-squared, up to a failure");
    const auto fit = [&](double end, const PowerLawFit& w) {
        t.expect_that(fit_power_law_process(ages, end),
                      [&](const PowerLawFit& f) {
                          return near(f.shape, w.shape) && near(f.scale, w.scale) && near(f.unbiased_shape, w.unbiased_shape) && near(f.lower_shape, w.lower_shape, 1e-11) &&
                                 near(f.upper_shape, w.upper_shape, 1e-11) && relative(f.rate, w.rate);
                      },
                      std::format("the growth of reliability up to {}", end));
    };
    fit(1500.0, {0.5372288660341876, 20.638930323498847, 0.4835059794307689, 0.2576221231416389, 0.9178449584622894, 0.003581525773561251});
    fit(1478.0, {0.5415273530759089, 21.03999563910356, 0.4332218824607271, 0.22285871003430938, 0.8536198134445985, 0.0036639198448978954});
    const std::vector<EventHistory> systems{{{3.0, 7.0, 7.5}, 10.0}, {{5.0}, 6.0}, {{}, 4.0}, {{3.0, 9.0}, 12.0}};
    t.expect_that(mean_cumulative_function(systems),
                  [](const std::vector<MeanCumulativePoint>& m) {
                      const std::vector<MeanCumulativePoint> want{{3.0, 4, 0.5, 0.0625}, {5.0, 3, 0.8333333333333333, 0.02546296296296297}, {7.0, 2, 1.3333333333333333, 0.15046296296296297},
                                                                  {7.5, 2, 1.8333333333333333, 0.5254629629629629}, {9.0, 2, 2.333333333333333, 0.15046296296296294}};
                      return std::ranges::equal(m, want, [](const MeanCumulativePoint& a, const MeanCumulativePoint& b) { return a.age == b.age && a.at_risk == b.at_risk && near(a.mean, b.mean) && near(a.variance, b.variance); });
                  },
                  "the mean cumulative function");
}
auto demonstrations(TestContext& t) -> void {
    t.expect(demonstration_units(0.9, 0.9) == std::int64_t{22}, "22 units without a failure");
    t.expect(demonstration_units(0.95, 0.9, 2) == std::int64_t{105}, "105 units with 2 failures");
    t.expect(demonstration_units(0.999, 0.95, 1) == std::int64_t{4742}, "4742 units with 1 failure");
    t.expect(demonstration_units(0.5, 0.75) == std::int64_t{2}, "an equality");
    const auto limits = [&](const Result<ConfidenceLimits>& r, double low, double high, std::string_view what) { t.expect_that(r, [&](const ConfidenceLimits& l) { return near(l.lower, low) && near(l.upper, high); }, what); };
    limits(proportion_limits(3, 20), 0.032070937185463715, 0.3789268265453139, "3 of 20");
    limits(proportion_limits(0, 15), 0.0, 0.218019360910534, "0 of 15");
    limits(proportion_limits(15, 15), 0.781980639089466, 1.0, "15 of 15");
    limits(rate_limits(4, 1000.0, 0.9), 0.001366318396749831, 0.009153519026637573, "4 failures up to a set time");
    limits(rate_limits(4, 1000.0, 0.9, true), 0.001366318396749831, 0.007753656527932726, "up to the fourth failure");
    limits(rate_limits(0, 1000.0, 0.9), 0.0, 0.0029957322735539894, "no failure");
}
auto refusals(TestContext& t) -> void {
    t.expect_error(EventSystem::from_gates(2, {{.least = 1, .inputs = {0, 2}}}), MathError::domain_error, "a gate that uses itself");
    t.expect_error(EventSystem::from_gates(2, {{.least = 3, .inputs = {0, 1}}}), MathError::domain_error, "three of two");
    t.expect_error(EventSystem::from_sets(2, Sets{}), MathError::domain_error, "no set");
    t.expect_error(EventSystem::from_sets(2, Sets{{0}}).and_then([](const EventSystem& s) { return s.probability(Values{0.5, 1.5}); }), MathError::domain_error, "a probability above 1");
    t.expect_error(EventSystem::from_sets(2, Sets{{0}}).and_then([](const EventSystem& s) { return s.importance(Values{0.0, 0.5}); }), MathError::undefined_value, "an impossible top");
    t.expect_error(run_probability(kP, 0), MathError::domain_error, "a run of 0");
    t.expect_error(laplace_trend_test(Values{3.0, 2.0}, 5.0), MathError::domain_error, "ages that descend");
    t.expect_error(fit_power_law_process(Values{3.0, 5.0}, 5.0), MathError::undefined_value, "one failure before the last one");
    t.expect_error(mean_cumulative_function(std::vector<EventHistory>{{{5.0}, 4.0}}), MathError::domain_error, "an event after the end");
    t.expect_error(rate_limits(0, 10.0, 0.9, true), MathError::domain_error, "a test that ended with no failure");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.reliability")
        .test("systems", bridge)
        .test("counts", counts)
        .test("repairable systems", repairs)
        .test("demonstration", demonstrations)
        .test("refusals", refusals)
        .run();
}
