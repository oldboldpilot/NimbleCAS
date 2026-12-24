// Known-answer tests for nimblecas.spatial_statistics.
// @author Olumuyiwa Oluwasanmi
//
// References: PyKrige 1.7.3 (ordinary and universal kriging), esda 2.10.0 with libpysal 4.15.1 (Moran, Geary, local Moran, G*),
// and the definitions written out in Python with NumPy and SciPy: variograms, their fits, simple kriging, predictions without one
// point by a new system, Ripley's K with the arcs of the circles counted over two million angles, chisquare for the quadrats.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.rng;
import nimblecas.spatial_statistics;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

const Values kZ{2.1, 2.4, 3.0, 3.9, 1.8, 2.6, 3.3, 4.1, 2.2, 3.1, 3.6, 4.8};
constexpr Window kWindow{.left = 0.0, .bottom = 0.0, .right = 4.0, .top = 3.5};
auto places() -> RealMatrix { return {12, 2, {0.4, 0.3, 1.6, 0.2, 2.7, 0.9, 3.8, 0.5, 0.2, 1.5, 1.3, 1.7, 2.4, 2.1, 3.5, 1.8, 0.9, 2.8, 1.9, 3.2, 2.9, 3.4, 3.7, 2.9}}; }

auto near(double got, double want, double tolerance = 1e-12) -> bool { return std::abs(got - want) <= tolerance * std::max(1.0, std::abs(want)); }
auto all_near(const Values& got, const Values& want, double tolerance = 1e-12) -> bool {
    return std::ranges::equal(got, want, [&](double a, double b) { return near(a, b, tolerance); });
}

auto variograms(TestContext& t) -> void {
    const Values edges{0.0, 1.3, 2.0, 3.0, 4.0};
    const auto bins = [&](VariogramEstimator e, const Values& want) {
        t.expect_that(empirical_variogram(places(), kZ, edges, e),
                      [&](const std::vector<VariogramBin>& b) {
                          return all_near(b | std::views::transform(&VariogramBin::semivariance) | std::ranges::to<Values>(), want) &&
                                 all_near(b | std::views::transform(&VariogramBin::distance) | std::ranges::to<Values>(), {1.1427140042877708, 1.581170898335496, 2.435435358871929, 3.439069258507321}) &&
                                 std::ranges::equal(b | std::views::transform(&VariogramBin::pairs), std::vector<std::size_t>{14, 13, 24, 14});
                      },
                      "bins");
    };
    bins(VariogramEstimator::matheron, {0.25892857142857134, 0.3196153846153846, 0.8783333333333333, 1.562142857142857});
    bins(VariogramEstimator::cressie_hawkins, {0.37784647201018184, 0.34733695356333577, 1.1970591165846733, 2.3395068543470603});
    const auto fit = [&](VariogramKind kind, double nugget, double sill, double range, double squares, double tolerance, std::string_view what) {
        const auto f = empirical_variogram(places(), kZ, edges).and_then([&](const std::vector<VariogramBin>& b) { return fit_variogram(b, kind); });
        t.expect_that(f, [&](const VariogramFit& v) { return near(v.model.nugget, nugget, tolerance) && near(v.model.sill, sill, tolerance) && near(v.model.range, range, tolerance) && near(v.squares, squares, 1e-10); },
                      std::format("{}: {}", what, f.transform([](const VariogramFit& v) { return std::format("{} {} {} {}", v.model.nugget, v.model.sill, v.model.range, v.squares); }).value_or("an error")));
    };
    fit(VariogramKind::gaussian, 0.06209850186065322, 21.844080921722142, 12.796108952938486, 0.04067731011552476, 1e-5, "gaussian");
    fit(VariogramKind::spherical, 0.0, 7.351128009733769, 34.39069258507321, 0.5987095098667998, 1e-10, "spherical, at the largest range");
    fit(VariogramKind::matern, 0.05227583008082212, 114.01084294762798, 34.39069258507321, 0.04167541177400571, 1e-9, "matern");
    fit(VariogramKind::linear, 0.0, 1.1012898225583656, 3.439069258507321, 0.5946543225651845, 1e-12, "linear");
    t.expect_that(variogram_value({.kind = VariogramKind::spherical, .nugget = 0.5, .sill = 2.0, .range = 4.0}, 2.0), [](double v) { return near(v, 0.5 + 2.0 * 0.6875); }, "a spherical value");
}

auto kriging(TestContext& t) -> void {
    const Variogram model{.kind = VariogramKind::spherical, .nugget = 0.1, .sill = 1.5, .range = 3.0};
    const std::vector<Values> targets{{1.0, 1.0}, {2.2, 2.7}, {3.9, 0.1}};
    const auto predicts = [&](KrigingTrend trend, const Values& values, const Values& variances, std::string_view what) {
        t.with(Kriging::make(places(), kZ, model, trend, 3.0), what, [&](const Kriging& k) {
            for (std::size_t i = 0; i < targets.size(); ++i) {
                t.expect_that(k.at(targets[i]), [&](const KrigingPrediction& p) { return near(p.value, values[i], 1e-11) && near(p.variance, variances[i], 1e-11); }, std::format("{} at target {}", what, i));
            }
            t.expect_that(k.at(places().row(4)), [&](const KrigingPrediction& p) { return near(p.value, 1.8) && p.variance == 0.0; }, "a point of the data");
        });
    };
    predicts(KrigingTrend::constant, {2.203304355655349, 3.2559434807683814, 3.614104670948459}, {0.6756669847715552, 0.5757627587425993, 0.7291877076413441}, "ordinary");
    predicts(KrigingTrend::linear, {2.3284552325608776, 3.233176102529468, 3.9476147984162644}, {0.6816766542484061, 0.5819599672082154, 0.8827597536904959}, "universal");
    predicts(KrigingTrend::known, {2.2039896335352056, 3.2558730480889677, 3.5942762460195206}, {0.6756348423664401, 0.575762419200708, 0.7022772317203659}, "simple");
    t.with(Kriging::make(places(), kZ, model), "ordinary", [&](const Kriging& k) {
        const auto& out = k.left_out();
        t.expect(out.size() == 12 && near(out[0].value, 2.493742360187775, 1e-11) && near(out[0].variance, 1.187509731005665, 1e-11) && near(out[6].value, 3.3842332585505415, 1e-11) &&
                     near(out[6].variance, 0.8651281233684229, 1e-11),
                 "without one point");
    });
}

auto autocorrelation(TestContext& t) -> void {
    const auto is = [&](const Result<AutocorrelationTest>& r, double statistic, double expected, double variance, double z, std::string_view what) {
        t.expect_that(r, [&](const AutocorrelationTest& a) { return near(a.statistic, statistic) && near(a.expected, expected) && near(a.variance, variance) && near(a.z, z, 1e-11); }, what);
    };
    const auto knn = neighbour_weights(places(), 3);
    const auto band = distance_weights(places(), 1.5);
    t.expect_that(knn, [](const SpatialWeights& w) { return w.links.size() == 36 && w.links[0].to == 1 && w.links[1].to == 4 && w.links[2].to == 5 && near(w.links[2].weight, 1.0 / 3.0); }, "three neighbours");
    t.expect_that(band, [](const SpatialWeights& w) { return w.links.size() == 36 && w.links[1] == SpatialLink{.from = 0, .to = 4, .weight = 0.5}; }, "a distance");
    is(knn.and_then([](const SpatialWeights& w) { return moran_test(kZ, w); }), 0.5790344827586206, -0.09090909090909091, 0.03383693945743845, 3.642023036065627, "Moran, neighbours");
    is(band.and_then([](const SpatialWeights& w) { return moran_test(kZ, w); }), 0.6495034482758619, -0.09090909090909091, 0.04455415388363996, 3.5077583316548293, "Moran, distance");
    is(knn.and_then([](const SpatialWeights& w) { return geary_test(kZ, w); }), 0.305471264367816, 1.0, 0.037746498524031565, -3.574801103866718, "Geary, neighbours");
    is(band.and_then([](const SpatialWeights& w) { return geary_test(kZ, w); }), 0.2655593869731801, 1.0, 0.040668683527122544, -3.6418883491392386, "Geary, distance");
    t.expect_that(knn.and_then([](const SpatialWeights& w) { return moran_test(kZ, w); }), [](const AutocorrelationTest& a) { return near(a.p_value / 0.000270503859894671, 1.0, 1e-10); }, "a p-value");
    t.expect_that(knn.and_then([](const SpatialWeights& w) { return local_moran(kZ, w); }),
                  [](const std::vector<AutocorrelationTest>& a) {
                      return all_near(a | std::views::transform(&AutocorrelationTest::statistic) | std::ranges::to<Values>(),
                                      {1.0435862068965511, 0.4543448275862066, -0.06868965517241357, 0.4278620689655175, 1.3084137931034476, 0.4035862068965513, 0.05710344827586216, 0.8482758620689659,
                                       0.6662068965517235, -0.0013793103448275974, 0.4576551724137936, 1.3514482758620698});
                  },
                  "local Moran");
    t.expect_that(distance_weights(places(), 1.5, false).and_then([](const SpatialWeights& w) { return hot_spots(kZ, w); }),
                  [](const std::vector<HotSpot>& h) {
                      return all_near(h | std::views::transform(&HotSpot::z) | std::ranges::to<Values>(),
                                      {-2.1483594382370126, -1.2669812071654178, 0.8547612232480325, 1.3037053001267347, -2.4287928035875357, -1.6191952023916896, 0.7950999358860341, 2.403007967244463,
                                       -1.7541281359243297, -0.0674664667663208, 1.6866616691580116, 2.4054280889662283});
                  },
                  "hot spots");
}

auto patterns(TestContext& t) -> void {
    const Values radii{1.7, 0.8, 1.2};
    const auto k = [&](EdgeCorrection c, const Values& want, double tolerance) { t.expect_that(ripley_k(places(), kWindow, radii, c), [&](const Values& v) { return all_near(v, want, tolerance); }, "K"); };
    k(EdgeCorrection::none, {5.090909090909091, 0.0, 1.9090909090909092}, 1e-13);
    k(EdgeCorrection::translation, {8.67425107356358, 0.0, 2.888965021186406}, 1e-13);
    k(EdgeCorrection::isotropic, {8.963460360812345, 0.0, 3.193270204652333}, 1e-5);
    t.expect_that(nearest_neighbour_test(places(), kWindow), [](const NearestNeighbourTest& r) { return near(r.ratio, 1.7804116507233911) && near(r.z, 4.607210872840958); }, "Clark and Evans");
    t.expect_that(quadrat_test(places(), kWindow, 2, 3),
                  [](const QuadratTest& q) { return near(q.statistic, 2.0) && near(q.p_value, 0.8491450360846096) && q.counts == std::vector<std::size_t>{3, 1, 2, 1, 2, 3} && near(q.dispersion, 0.4); }, "quadrats");
    // Regular points deviate more than nearly all random ones; the four corners of a small square are a cluster.
    t.expect_that(randomness_test(places(), kWindow, Values{0.4, 0.8, 1.0}, 999), [](const RandomnessTest& r) { return near(r.deviation, 0.8) && r.p_value < 0.05; }, "too regular");
    // Random patterns: z of Clark and Evans has the mean 0 and the variance 1, within five standard errors for 2000 patterns.
    Rng rng = Rng::seeded(99);
    double mean = 0.0;
    double square = 0.0;
    double count = 0.0;
    for (int i = 0; i < 2000; ++i) {
        const double z = uniform_points(kWindow, 40, rng).and_then([](const RealMatrix& p) { return nearest_neighbour_test(p, kWindow); }).transform([](const NearestNeighbourTest& r) { return r.z; }).value_or(99.0);
        mean += z / 2000.0;
        square += z * z / 2000.0;
        count += poisson_points(kWindow, 3.0, rng).transform([](const RealMatrix& p) { return static_cast<double>(p.rows()); }).value_or(1e9) / 2000.0;
    }
    t.expect(std::abs(mean) < 0.12 && std::abs(square - 1.0) < 0.16, std::format("the law of z: {} {}", mean, square));
    t.expect(std::abs(count - 42.0) < 0.73, std::format("the number of a Poisson process: {}", count));
}

auto refusals(TestContext& t) -> void {
    const Variogram model{.kind = VariogramKind::exponential, .nugget = 0.0, .sill = 1.0, .range = 1.0};
    t.expect_error(empirical_variogram(places(), Values{1.0}, Values{0.0, 1.0}), MathError::domain_error, "one value");
    t.expect_error(variogram_value({.kind = VariogramKind::linear, .nugget = -1.0, .sill = 1.0, .range = 1.0}, 1.0), MathError::domain_error, "a nugget below 0");
    t.expect_error(Kriging::make(RealMatrix(2, 1, {1.0, 1.0}), Values{1.0, 2.0}, model), MathError::undefined_value, "two points at one place");
    t.expect_error(Kriging::make(RealMatrix(3, 2, {0.0, 0.0, 1.0, 1.0, 2.0, 2.0}), Values{1.0, 2.0, 4.0}, model, KrigingTrend::linear), MathError::undefined_value, "a plane over a line");
    t.expect_error(moran_test(Values{1.0, 1.0, 1.0, 1.0}, {.size = 4, .links = {{.from = 0, .to = 1, .weight = 1.0}}}), MathError::undefined_value, "equal values");
    t.expect_error(moran_test(Values{1.0, 2.0, 3.0, 4.0}, {.size = 4, .links = {{.from = 0, .to = 0, .weight = 1.0}}}), MathError::domain_error, "a link to itself");
    t.expect_error(moran_test(Values{1.0, 2.0, 3.0, 4.0}, {.size = 4, .links = {{0, 1, 1.0}, {1, 2, 1.0}, {0, 1, 1.0}}}), MathError::domain_error, "a link twice");
    t.expect_error(ripley_k(places(), kWindow, Values{3.5}, EdgeCorrection::translation), MathError::domain_error, "a radius as large as the window");
    t.expect_error(quadrat_test(places(), {.left = 0.0, .bottom = 0.0, .right = 1.0, .top = 1.0}, 2, 2), MathError::domain_error, "points outside the window");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spatial_statistics")
        .test("variograms", variograms)
        .test("kriging", kriging)
        .test("autocorrelation", autocorrelation)
        .test("patterns", patterns)
        .test("refusals", refusals)
        .run();
}
