// Tests for nimblecas.orbit_determination. The observations are of a two-body orbit integrated by
// scipy 1.16 DOP853 (rtol 3e-14) from the state at t = 0, seen from a station turning with the
// Earth; the values are those of that run.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.orbit_determination;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kMu = 398600.4418;

auto gap(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }

const State kTruth{{6600.0, 1800.0, 2600.0}, {-2.9, 6.4, 3.1}};

// Positions at -240, 0 and 240 s with the lines of sight to them.
const std::array<Vec3, 3> kWide{{{7096.7253860708715, 226.46375308857534, 1787.4160947413393},
                                 {6600, 1800, 2600},
                                 {5718.9938112487989, 3268.8306030511944, 3261.2585005867086}}};
const std::array<Sighting, 3> kSightings{
    {{-240.0, {5176.6839199410251, 955.36932406816561, 3601.3670513323905},
      {0.70071329815904937, -0.26601187302330531, -0.6619958891063451}},
     {0.0, {5159.1720230709907, 1045.8159439920701, 3601.3670513323905},
      {0.75442070677612905, 0.39489243524095163, -0.52431799680811719}},
     {240.0, {5140.0799754107929, 1135.9422514931919, 3601.3670513323905},
      {0.25889741890179874, 0.95385401909550815, -0.15210074536744686}}}};

struct Row {
    double time;
    Vec3 station;
    Vec3 station_velocity;
    double right_ascension;
    double declination;
    double range;
    double rate;
};

const std::vector<Row> kRows{
    {-300.0, {5180.8143563992971, 932.71086456274054, 3601.3670513323905}, {-0.068014357255807067, 0.37779098743247586, 0}, -0.50999999698010223, -0.73222606895254672, 3044.5765806673971, -5.2436261127039874},
    {-240.0, {5176.6839199410251, 955.36932406816561, 3601.3670513323905}, {-0.069666638384097229, 0.3774897912187628, 0}, -0.36282376103615999, -0.72347857396954907, 2740.1242008311815, -4.8824968348679878},
    {-180.0, {5172.4543864657271, 978.00949498351315, 3601.3670513323905}, {-0.071317585887202467, 0.37718136873571473, 0}, -0.18987758963698917, -0.70697507629421485, 2461.835933123637, -4.3630288169478408},
    {-120.0, {5168.1258369391626, 1000.630943909055, 3601.3670513323905}, {-0.072967168161112275, 0.37686572588744877, 0}, 0.011596853385421142, -0.67713531282944839, 2220.8224121852636, -3.6305600702172791},
    {-60.0, {5163.6983542225526, 1023.2332378034573, 3601.3670513323905}, {-0.074615353627950728, 0.3765428687163011, 0}, 0.23918570659876151, -0.62708084038327017, 2031.4360379493435, -2.636176260100962},
    {0.0, {5159.1720230709907, 1045.8159439920701, 3601.3670513323905}, {-0.076262110736580846, 0.3762128034027114, 0}, 0.48222168478327099, -0.55191399335704672, 1909.846805618723, -1.3769241288362382},
    {60.0, {5154.5469301318217, 1068.3786301752104, 3601.3670513323905}, {-0.077907407963208719, 0.3758755362651045, 0}, 0.72332820612990145, -0.45414495320905079, 1869.7204821526975, 0.054627588039486863},
    {120.0, {5149.8231639429814, 1090.9208644364364, 3601.3670513323905}, {-0.079551213811986835, 0.37553107375976924, 0}, 0.94581189253051223, -0.34567045335152929, 1916.1993418665484, 1.476251698348189},
    {180.0, {5145.0008149313053, 1113.4422152508171, 3601.3670513323905}, {-0.081193496815617064, 0.37517942248073533, 0}, 1.14039617370321, -0.24171226613260124, 2043.0614450773, 2.71104619138436},
    {240.0, {5140.0799754107929, 1135.9422514931919, 3601.3670513323905}, {-0.082834225535953029, 0.37482058915964656, 0}, 1.3057591447649106, -0.15269340215952681, 2236.074188354853, 3.676568148411469},
    {300.0, {5135.0607395808447, 1158.4205424464244, 3601.3670513323905}, {-0.084473368564601969, 0.37445458066563236, 0}, 1.445152755632868, -0.081961550687139131, 2479.0345898688479, 4.38262311129344}};

auto observations(std::initializer_list<Measurement> kinds) -> std::vector<Observation> {
    std::vector<Observation> out;
    for (const Row& r : kRows) {
        for (const Measurement kind : kinds) {
            Observation o{.time = r.time, .kind = kind, .station = r.station,
                          .station_velocity = r.station_velocity};
            if (kind == Measurement::direction) {
                o.value = r.right_ascension;
                o.value2 = r.declination;
                o.sigma = 1e-5;
            } else {
                o.value = kind == Measurement::range ? r.range : r.rate;
                o.sigma = kind == Measurement::range ? 0.01 : 1e-5;
            }
            out.push_back(o);
        }
    }
    return out;
}

auto three_positions(TestContext& t) -> void {
    const auto wide = gibbs(kWide[0], kWide[1], kWide[2], kMu, 1e-6);
    t.expect(wide && gap(*wide, kTruth.v) <= 1e-9, "Gibbs");
    const Vec3 r1{6656.6535995143158, 1671.6425518087656, 2537.4753531663255};
    const Vec3 r3{6540.6619042679231, 1927.6253176643984, 2661.4671208555915};
    const auto close = herrick_gibbs(r1, kTruth.r, r3, -20.0, 0.0, 20.0, kMu, 1e-6);
    t.expect(close && gap(*close, kTruth.v) <= 1e-7, "Herrick-Gibbs");
    const auto refused = gibbs({6601.0, 1798.0, 2599.0}, kTruth.r, {6599.0, 1802.0, 2601.0}, kMu, 0.1);
    t.expect(!refused && refused == std::unexpected(MathError::not_implemented), "too close for Gibbs");
    t.expect(!herrick_gibbs(kWide[0], kWide[1], kWide[2], -240, 0, 240, kMu, 1e-6), "too far apart");
    t.expect(!gibbs(kWide[0], kWide[1], {0.0, 0.0, 9000.0}, kMu, 1e-6), "not in a plane");
}

auto angles_only(TestContext& t) -> void {
    const auto contains = [](const Result<std::vector<State>>& found) {
        return found && std::ranges::any_of(*found, [](const State& s) {
                   return gap(s.r, kTruth.r) <= 1e-5 && gap(s.v, kTruth.v) <= 1e-8;
               });
    };
    t.expect(contains(gauss_angles(kSightings, kMu)), "Gauss");
    t.expect(contains(laplace_angles(kSightings, kMu)), "Laplace");
    const auto r = double_r(kSightings, 2500.0, 2000.0, kMu, false);
    t.expect(r && gap(r->r, kTruth.r) <= 1e-5 && gap(r->v, kTruth.v) <= 1e-8, "double r");
    auto flat = kSightings;
    flat[0].direction = {1.0, 0.0, 0.0};
    flat[1].direction = {1.0, 1.0, 0.0};
    flat[2].direction = {0.0, 1.0, 0.0};
    t.expect(!gauss_angles(flat, kMu), "coplanar lines of sight");
}

auto least_squares(TestContext& t) -> void {
    const State guess{{6610.0, 1790.0, 2610.0}, {-2.89, 6.41, 3.09}};
    for (const auto& data : {observations({Measurement::direction}),
                             observations({Measurement::range, Measurement::range_rate}),
                             observations({Measurement::direction, Measurement::range})}) {
        const auto fit = batch_least_squares(data, guess, 0.0, kMu, 30);
        t.expect(fit && gap(fit->state.r, kTruth.r) <= 1e-5 && gap(fit->state.v, kTruth.v) <= 1e-8, "fit");
        t.expect(fit && fit->rms < 1e-3, "residuals");
    }
    // Halving every sigma halves the standard deviations.
    auto data = observations({Measurement::direction, Measurement::range});
    const auto one = batch_least_squares(data, guess, 0.0, kMu, 30);
    for (Observation& o : data) {
        o.sigma *= 0.5;
    }
    const auto two = batch_least_squares(data, guess, 0.0, kMu, 30);
    t.expect(one && two && std::abs(two->covariance[0][0] / one->covariance[0][0] - 0.25) < 1e-6, "covariance");
    t.expect(one && one->covariance[0][0] > 0.0 && one->covariance[0][1] == one->covariance[1][0] ||
                 (one && std::abs(one->covariance[0][1] - one->covariance[1][0]) <= 1e-9 * one->covariance[0][0]),
             "symmetric");
    t.expect(!batch_least_squares(std::span{data}.first(2), guess, 0.0, kMu, 30), "too few");
}

auto filters(TestContext& t) -> void {
    for (const Filter filter : {Filter::extended, Filter::unscented}) {
        const State start = *propagate(kTruth, -300.0, kMu);
        State guess = start;
        guess.r[0] += 5.0;
        guess.v[1] -= 0.005;
        Matrix6 p{};
        for (std::size_t i = 0; i < 3; ++i) {
            p.at(i).at(i) = 100.0;
            p.at(3 + i).at(3 + i) = 1e-4;
        }
        auto estimate = orbit_estimate(guess, p);
        double time = -300.0;
        for (const Observation& o : observations({Measurement::direction, Measurement::range})) {
            if (!estimate) {
                break;
            }
            estimate = orbit_predict(*estimate, o.time - time, kMu, {}, filter);
            time = o.time;
            if (estimate) {
                const auto updated = orbit_update(*estimate, o, filter);
                estimate = updated ? Result<kalman::KalmanState>{updated->state}
                                   : make_error<kalman::KalmanState>(updated.error());
            }
        }
        const State last = *propagate(kTruth, 300.0, kMu);
        t.expect(estimate.has_value(), "filter runs");
        if (estimate) {
            const double error = gap({estimate->x[0], estimate->x[1], estimate->x[2]}, last.r);
            std::println("  filter {}: {} km", static_cast<int>(filter), error);
            t.expect(error < 0.1, "converges");
        }
    }
}

// Directions and readings by hand, for a triangle of sides 3, 4 and 5.
auto readings(TestContext& t) -> void {
    const double pi = std::numbers::pi;
    t.expect_that(line_of_sight_direction(pi / 6.0, pi / 4.0), [](const Vec3& v) { return gap(v, {std::sqrt(6.0) / 4.0, std::sqrt(2.0) / 4.0, std::sqrt(0.5)}) <= 1e-15; }, "right ascension and declination");
    const State state{{4.0, 5.0, 7.0}, {1.0, 0.0, 2.0}};
    const auto reads = [&](Measurement kind, double first, double second) {
        Observation o{};
        o.kind = kind;
        o.station = {1.0, 1.0, 7.0};  // 3 and 4 away
        o.station_velocity = {0.0, 1.0, 0.0};
        t.expect_that(predicted_observation(state, o), [&](const std::array<double, 2>& v) { return std::abs(v[0] - first) <= 1e-15 && std::abs(v[1] - second) <= 1e-15; }, "a reading");
    };
    reads(Measurement::range, 5.0, 0.0);
    reads(Measurement::range_rate, (3.0 * 1.0 + 4.0 * -1.0) / 5.0, 0.0);
    reads(Measurement::direction, std::atan2(4.0, 3.0), 0.0);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.orbit_determination")
        .test("three positions", three_positions)
        .test("angles only", angles_only)
        .test("batch least squares", least_squares)
        .test("filters", filters)
        .test("readings", readings)
        .run();
}
