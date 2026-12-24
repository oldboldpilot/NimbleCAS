// Known-answer tests for nimblecas.robust_statistics.
// @author Olumuyiwa Oluwasanmi
//
// References: SciPy 1.18.1 (trim_mean, ttest_ind with trim, median_abs_deviation), statsmodels 0.15.0 (Huber,
// qn_scale, medcouple), and the definitions written out in Python: all pairs for the Hodges-Lehmann estimates, S_n and Q_n, and
// all subsets for the minimum covariance determinant.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.robust_statistics;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

const Values kX{5.1, 4.9, 6.2, 5.8, 5.5, 5.0, 30.0, 5.3, 4.7, 5.9, 5.6, -12.0};
const Values kY{6.0, 6.4, 7.1, 6.6, 5.9, 6.8, 7.4, 6.1, 21.5};
constexpr double kInfinity = std::numeric_limits<double>::infinity();

auto near(double got, double want, double tolerance = 1e-12) -> bool { return std::abs(got - want) <= tolerance * std::max(1.0, std::abs(want)); }
auto is(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 1e-12) -> void {
    t.expect_that(got, [&](double v) { return near(v, want, tolerance); }, std::format("{}: {}", what, got.value_or(kInfinity)));
}

auto location(TestContext& t) -> void {
    const auto trimmed = [&](double share, double mean, double error, std::size_t cut) {
        t.expect_that(trimmed_mean(kX, share),
                      [&](const TrimmedMean& m) { return near(m.mean, mean) && near(m.standard_error, error) && m.trimmed == cut && m.degrees_of_freedom == static_cast<double>(11 - 2 * cut); },
                      std::format("trimmed by {}: {}", share, trimmed_mean(kX, share).transform([](const TrimmedMean& m) { return std::format("{} {} {}", m.mean, m.standard_error, m.degrees_of_freedom); }).value_or("an error")));
    };
    trimmed(0.1, 5.4, 0.18941919023591466, 1);
    trimmed(0.2, 5.3875, 0.18751984022014972, 2);
    trimmed(0.25, 5.383333333333333, 0.21826334756181323, 3);
    t.expect(winsorized(Values{3.0, -8.0, 1.0, 2.0, 50.0}, 0.2) == Values{3.0, 1.0, 1.0, 2.0, 3.0}, "winsorized in its order");
    is(t, hodges_lehmann(kX), 5.4, "Hodges-Lehmann of x");
    is(t, hodges_lehmann(kY), 6.65, "Hodges-Lehmann of y");
    is(t, hodges_lehmann(Values{-3.5}), -3.5, "Hodges-Lehmann of one value");
    is(t, hodges_lehmann_shift(kX, kY), -1.2, "the shift");
    const auto huber = [&](double tuning, double m, double s) {
        t.expect_that(huber_location_scale(kX, tuning), [&](const LocationScale& h) { return near(h.location, m) && near(h.scale, s); }, std::format("proposal 2 with {}", tuning));
    };
    huber(1.5, 5.4, 0.718919002451404);
    huber(1.0, 5.392863874965875, 0.7357748746928684);
    // One value 1e200 away is one value at the upper cut, however far it is.
    Values far = kX;
    far[6] = 1e200;
    t.expect_that(huber_location_scale(far), [](const LocationScale& h) { return near(h.location, 5.4) && near(h.scale, 0.718919002451404); }, "proposal 2 with a value of 1e200");
    // Nothing is cut: mean and standard deviation of 1, 2, 3, 4.
    t.expect_that(huber_location_scale(Values{1.0, 2.0, 3.0, 4.0}, 50.0), [](const LocationScale& h) { return near(h.location, 2.5) && near(h.scale, std::sqrt(5.0 / 3.0)); }, "without a cut");
}
auto two_samples(TestContext& t) -> void {
    const auto yuen = [&](double share, double statistic, double degrees, double p) {
        t.expect_that(yuen_test(kX, kY, share),
                      [&](const YuenTest& r) { return near(r.statistic, statistic) && near(r.degrees_of_freedom, degrees) && near(r.p_value / p, 1.0, 1e-10); }, std::format("Yuen with {}", share));
    };
    yuen(0.0, -0.7080735131248824, 17.735907095760375, 0.48810163865736605);
    yuen(0.2, -4.002020135063681, 11.605344537801361, 0.0018726291943149764);
    t.expect_error(yuen_test(Values{1.0, 1.0, 1.0}, Values{2.0, 2.0}, 0.0), MathError::undefined_value, "no variance");
}
auto scales(TestContext& t) -> void {
    is(t, median_absolute_deviation(kX), 0.6671709983275211, "MAD of x");
    is(t, median_absolute_deviation(kY), 0.741301109252801, "MAD of y");
    is(t, qn_scale(kX), 1.109572232992538, "Q_n of x");
    is(t, qn_scale(kY), 0.8876577863940311, "Q_n of y");
    is(t, sn_scale(kX), 0.8348189871862454, "S_n of x");
    is(t, sn_scale(kY), 0.715559131873926, "S_n of y");
    is(t, medcouple(kX), 0.0, "medcouple of x", 1e-14);
    is(t, medcouple(kY), 0.06666666666666761, "medcouple of y", 1e-13);
    is(t, medcouple(Values{1.0, 2.0, 2.0, 2.0, 3.0, 7.0, 9.0, 2.0, 15.0, 1.5}), 0.861904761904762, "medcouple with ties at the median");
    is(t, medcouple(Values{4.0, 4.0, 4.0}), 0.0, "medcouple of equal values");
    // Half of the values anywhere do not move the scale beyond bounds, one more does.
    Values spoiled{1.0, 2.0, 3.0, 4.0, 5.0, 1e300, 1e301, -1e300, 1e299};
    t.expect_that(median_absolute_deviation(spoiled), [](double v) { return v < 10.0; }, "4 of 9 spoiled");
    spoiled.push_back(1e302);
    t.expect_that(median_absolute_deviation(spoiled), [](double v) { return v > 1e200; }, "5 of 10 spoiled");
}
// Eight points on a cloud, four far away.
auto cloud() -> std::vector<std::vector<double>> {
    return {{1.0, 2.1}, {1.4, 2.0}, {0.7, 1.6}, {1.9, 3.1}, {2.3, 2.9}, {1.1, 1.2}, {2.0, 2.2}, {1.6, 2.7}, {8.0, -5.0}, {9.0, -4.5}, {1.3, 2.4}, {7.5, -6.0}};
}
auto covariance(TestContext& t) -> void {
    t.with(RealMatrix::from_rows(cloud()).and_then([](const RealMatrix& m) { return minimum_covariance_determinant(m); }), "the determinant", [&](const RobustCovariance& c) {
        t.expect(c.exact && c.subset == std::vector<std::size_t>{0, 1, 2, 3, 4, 7, 10}, "the subset");
        t.expect(near(c.log_determinant, -4.0675635395444605, 1e-11), "its determinant");
        t.expect(near(c.center[0], 1.4777777777777779) && near(c.center[1], 2.244444444444444), "the center");
        t.expect(near(c.covariance(0, 0), 0.2975927461627273, 1e-11) && near(c.covariance(0, 1), 0.2607771486992971, 1e-11) && near(c.covariance(1, 1), 0.4117210982993609, 1e-11),
                 "the covariance");
        const Values want{1.0851411396365194, 0.43584528201918493, 1.4283874165793182, 1.3733147205576872, 1.5148437924168112, 1.8048718248572508,
                          1.5140263392657334, 0.8443644167937431,  32.553210676001726, 34.0721980359356,  0.7970546888569541, 33.46413962625899};
        t.expect(std::ranges::equal(c.distances, want, [](double a, double b) { return near(a, b, 1e-10); }), "the distances");
    });
    std::vector<std::vector<double>> column;
    for (const auto& row : cloud()) {
        column.push_back({row.front()});
    }
    t.expect_that(RealMatrix::from_rows(column).and_then([](const RealMatrix& m) { return minimum_covariance_determinant(m); }),
                  [](const RobustCovariance& c) { return c.subset == std::vector<std::size_t>{0, 1, 3, 5, 6, 7, 10} && near(c.covariance(0, 0), 0.3165375784215637, 1e-11); }, "one column");
}
// 400 points of a lattice and 150 outliers in a heap: too many subsets to try all.
auto random_starts(TestContext& t) -> void {
    std::vector<std::vector<double>> rows;
    for (int i = 0; i < 20; ++i) {
        for (int j = 0; j < 20; ++j) {
            rows.push_back({i - 9.5, 0.5 * i + j - 14.25});
        }
    }
    for (int k = 0; k < 150; ++k) {
        rows.push_back({100.0 + 0.01 * k, -200.0 + 0.0001 * k * k});
    }
    t.with(RealMatrix::from_rows(rows).and_then([](const RealMatrix& m) { return minimum_covariance_determinant(m, {.starts = 100, .seed = 7}); }), "with outliers", [&](const RobustCovariance& c) {
        t.expect(!c.exact && c.subset.size() == 276 && c.subset.back() < 400, "only points of the lattice");
        t.expect(std::abs(c.center[0]) < 0.6 && std::abs(c.center[1]) < 0.8, "the center of the lattice");
        t.expect(std::ranges::all_of(c.distances | std::views::drop(400), [](double d) { return d > 10.0; }), "the outliers are far away");
    });
}
auto refusals(TestContext& t) -> void {
    const Values bad{1.0, std::numeric_limits<double>::quiet_NaN(), 2.0};
    t.expect_error(trimmed_mean(kX, 0.5), MathError::domain_error, "half cut at each end");
    t.expect_error(trimmed_mean(Values{1.0, 2.0, 3.0}, 0.4), MathError::domain_error, "one value stays");
    t.expect_error(hodges_lehmann(bad), MathError::domain_error, "not a number");
    t.expect_error(hodges_lehmann_shift(kX, Values{}), MathError::domain_error, "an empty sample");
    t.expect_error(huber_location_scale(kX, 0.0), MathError::domain_error, "no tuning");
    t.expect_error(huber_location_scale(Values{2.0, 2.0, 2.0}), MathError::undefined_value, "equal values");
    t.expect_error(huber_location_scale(Values{2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 7.0}, 1.0), MathError::undefined_value, "nine of ten equal");
    t.expect_error(qn_scale(Values{-1.7e308, 1.7e308}), MathError::overflow, "a range beyond a double");
    t.expect_error(huber_location_scale(Values{0.0, -1.7976931348623157e308}, 0.5), MathError::overflow, "a scale beyond a double");
    t.expect_error(medcouple(Values(4001, 1.0)), MathError::not_implemented, "too many values");
    // Seven of ten points on a line.
    std::vector<std::vector<double>> line;
    for (int i = 0; i < 7; ++i) {
        line.push_back({i * 1.0, 2.0 * i});
    }
    line.insert(line.end(), {{1.0, 9.0}, {2.0, -7.0}, {5.0, 1.0}});
    t.expect_error(RealMatrix::from_rows(line).and_then([](const RealMatrix& m) { return minimum_covariance_determinant(m); }), MathError::undefined_value, "points on a line");
    const auto cloud_matrix = RealMatrix::from_rows(cloud());
    t.expect_error(cloud_matrix.and_then([](const RealMatrix& m) { return minimum_covariance_determinant(m, {.subset = 6}); }), MathError::domain_error, "fewer than half");
    t.expect_error(minimum_covariance_determinant(RealMatrix(3, 2)), MathError::domain_error, "too few rows");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.robust_statistics")
        .test("location", location)
        .test("two samples", two_samples)
        .test("scale and skewness", scales)
        .test("covariance, all subsets", covariance)
        .test("covariance, random starts", random_starts)
        .test("refusals", refusals)
        .run();
}
