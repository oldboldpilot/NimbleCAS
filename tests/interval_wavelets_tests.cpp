// Tests for nimblecas.interval_wavelets: the published edge filters, orthogonality, polynomials up to the ends, refusals.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.interval_wavelets;
import nimblecas.testing;
import nimblecas.wavelet_design;
import nimblecas.wavelets.filters;

using namespace nimblecas;
using namespace nimblecas::interval_wavelets;
using testing::TestContext;
using testing::TestSuite;

namespace {

using RV = std::vector<double>;

auto largest_difference(std::span<const double> a, std::span<const double> b) -> double {
    return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0, [](double x, double y) { return std::max(x, y); }, [](double x, double y) { return std::abs(x - y); });
}

// Edge filters with ten digits from src/Filters/{Interior,Left,Right}.jl of github.com/robertdj/IntervalWavelets.jl.
struct Published {
    RV low;
    bool over_root{};  // the table has the taps times sqrt(2)
    std::vector<RV> left;
    std::vector<RV> right;
};
auto tables() -> std::vector<Published> {
    return {
        {.low = {0.482962913145, 0.836516303738, 0.224143868042, -0.129409522551}, .over_root = false,
         .left = {{0.6033325119, 0.6908955318, -0.3983129977}, {0.3751746045e-1, 0.4573276599, 0.8500881025, 0.2238203570, -0.1292227434}},
         .right = {{0.8705087534, 0.4348969980, 0.2303890438}, {-0.1942334074, 0.1901514184, 0.3749553316, 0.7675566693, 0.4431490496}}},
        {.low = {.332670552950, .806891509311, .459877502118, -.135011020010, -.085441273882, .035226291882}, .over_root = false,
         .left = {{0.3888997639, -0.8820782813e-1, -0.8478413085, 0.3494874367}, {-0.6211483178, 0.5225273932, -0.2000080031, 0.3378673486, -0.3997707705, 0.1648201297}, {-0.9587863831e-2, 0.3712255319e-3, 0.3260097101, 0.8016481645, 0.4720552620, -0.1400420809, -0.8542510010e-1, 0.3521962365e-1}},
         .right = {{0.9096849943, 0.3823606559, 0.1509872153, 0.5896101069e-1}, {-0.2904078511, 0.4189992290, 0.4969643721, 0.4907578307, 0.4643627674, 0.1914505442}, {0.8183541840e-1, -0.1587582156, -0.9124735623e-1, 0.6042558204e-3, 0.7702933610e-1, 0.5200601778, 0.7642591993, 0.3150938230}}},
        {.low = {0.045570345896, -0.0178247014417, -0.140317624179, 0.421234534204, 1.13665824341, 0.703739068656, -0.0419109651251, -0.107148901418}, .over_root = true,
         .left = {{0.9097539258, 0.4041658894, 0.8904031866e-1, -0.1198419201e-1, -0.3042908414e-1}, {-0.2728514077, 0.5090815232, 0.6236424434, 0.4628400863, 0.2467476417, -0.1766953329e-1, -0.4517364549e-1}, {0.1261179286, -0.2308557268, -0.5279923525e-1, 0.2192651713, 0.4634807211, 0.7001197140, 0.4120325790, -0.2622276250e-1, -0.6704069413e-1}, {-0.2907980427e-1, 0.5992807229e-1, 0.6176427778e-2, -0.4021099904e-1, -0.3952587013e-1, -0.5259906257e-1, 0.3289494480, 0.7966378967, 0.4901130336, -0.2943287768e-1, -0.7524762313e-1}},
         .right = {{0.9154705188, 0.3919142810, 0.5947771124e-1, -0.2519180851e-1, 0.6437934569e-1}, {-0.2191626469, 0.4488001781, 0.7540005084, 0.3937758157, -0.1581338944, -0.1614201190e-1, 0.4126840881e-1}, {0.1290078289e-1, -0.1390716006, 0.2921367950e-1, 0.4606168537, 0.8164119742, 0.2986473346, -0.1027663536, -0.1257488211e-1, 0.3214874197e-1}, {-0.6775603652e-2, 0.1913244129e-1, -0.1770918425e-1, -0.6765916174e-1, -0.3023588481e-1, 0.4977920821, 0.8039495996, 0.2977111011, -0.9910804055e-1, -0.1259895190e-1, 0.3221027840e-1}}},
        {.low = {0.0276321529578, -0.0298424998687, -0.247951362613, 0.0234789231361, 0.89658164838, 1.02305296689, 0.281990696854, -0.0553441861166, 0.0417468644215, 0.0386547959548}, .over_root = true,
         .left = {{0.9302490657, 0.3488878121, 0.1098578445, 0.2701025958e-1, 0.7897329608e-2, 0.7300852033e-2}, {-0.3099501188, 0.5987214008, 0.6208411495, 0.3720164550, 0.1451060379, 0.6263262144e-2, 0.1687072021e-1, 0.1562115518e-1}, {0.1138401479, -0.3641831811, 0.1228916167e-1, 0.4117590210, 0.5954973448, 0.5457944280, 0.1756416185, -0.1751671276e-1, 0.2376581050e-1, 0.2200554624e-1}, {-0.4098816981e-1, 0.1431055982, -0.6777711666e-1, -0.1740980466, -0.9559132536e-1, 0.1512981220, 0.6357421629, 0.6823643465, 0.1963091141, -0.3301996982e-1, 0.2833562039e-1, 0.2623688365e-1}, {0.7965029532e-2, -0.2796122002e-1, 0.1706238600e-1, 0.2928655475e-1, 0.2857806991e-2, -0.4686793277e-1, -0.1702677471, 0.3028147873e-1, 0.6351733467, 0.7207789094, 0.1995469939, -0.3864256419e-1, 0.2947288315e-1, 0.2728991267e-1}},
         .right = {{0.6629994791, 0.5590853114, -0.3638895712, -0.3190292420, -0.8577516141e-1, 0.7938922949e-1}, {-0.1615976602, 0.7429922432, 0.5771521705, 0.2773360273, 0.1530007177e-1, -0.1063942878, -0.1216769629e-1, 0.1126647052e-1}, {0.2576681838, -0.3995181391e-1, 0.1290658921e-1, 0.4163708782, 0.6469374504, 0.5608421202, 0.4995700940e-2, -0.1569482750, -0.2009485730e-1, 0.1860648984e-1}, {-0.8955158953e-1, 0.3895616532e-1, 0.4751157158e-2, -0.6596188737e-1, 0.1520881337e-1, 0.2466644601, 0.7199998123, 0.6131240289, 0.1537319456e-1, -0.1721947543, -0.2083858871e-1, 0.1929513523e-1}, {0.1546583496e-1, -0.6559247482e-2, 0.2728093541e-2, 0.1830645747e-1, 0.1708296448e-1, 0.2156026058e-1, -0.3692524465e-1, 0.2045334663, 0.7233635779, 0.6327590443, 0.1649999072e-1, -0.1751674471, -0.2109311508e-1, 0.1953080958e-1}}},
    };
}
auto agrees(const RealMatrix& got, const std::vector<RV>& want) -> bool {
    if (got.rows() != want.size()) {
        return false;
    }
    for (std::size_t k = 0; k < want.size(); ++k) {
        const auto row = got.row(k);
        const bool same = largest_difference(row.first(want[k].size()), want[k]) < 1e-9;
        if (!same || !std::ranges::all_of(row | std::views::drop(want[k].size()), [](double x) { return x == 0.0; })) {
            return false;
        }
    }
    return true;
}
auto published_filters(TestContext& t) -> void {
    for (Published p : tables()) {
        std::ranges::for_each(p.low, [&p](double& x) { x /= p.over_root ? std::numbers::sqrt2 : 1.0; });
        t.with(interval_bank(p.low), std::format("a filter of {} taps", p.low.size()), [&](const IntervalBank& bank) {
            t.expect(agrees(bank.left.low, p.left), std::format("the left edge for {} moments", bank.moments));
            t.expect(agrees(bank.right.low, p.right), std::format("the right edge for {} moments", bank.moments));
        });
    }
}

// The rows of the transform of n numbers, level 1: the images of the unit vectors are its columns.
auto transform_matrix(const IntervalBank& bank, std::size_t n) -> RealMatrix {
    RealMatrix columns(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        RV unit(n);
        unit[j] = 1.0;
        std::ignore = interval_decompose(unit, bank, 1, EndValues::coefficients).transform([&](const wavelet_design::Pyramid& p) {
            std::ranges::copy(p.approx, columns.row(j).begin());
            std::ranges::copy(p.details.front(), columns.row(j).last(n / 2).begin());
        });
    }
    return columns;
}
auto orthogonal(TestContext& t) -> void {
    const auto check = [&t](const Result<wavelets::FilterBank>& filters, std::string_view what) {
        t.with(filters.and_then([](const wavelets::FilterBank& f) { return interval_bank(f.analysis_lo); }), what, [&](const IntervalBank& bank) {
            for (const std::size_t n : {4 * bank.moments, 4 * bank.moments + 6}) {
                const RealMatrix w = transform_matrix(bank, n);
                t.expect(largest_difference(w.times(w.transposed()).entries(), RealMatrix::identity(n).entries()) < 1e-14, std::format("{} on {} numbers", what, n));
            }
        });
    };
    for (int order = 1; order <= 10; ++order) {
        check(wavelets::daubechies(order), std::format("daubechies {}", order));
    }
    for (int order = 4; order <= 8; ++order) {
        check(wavelets::symlet(order), std::format("symlet {}", order));
    }
}

// Haar needs no edge functions: the edge filters are the filter itself.
auto haar(TestContext& t) -> void {
    const double r = std::numbers::sqrt2 / 2;
    t.with(interval_bank(RV{r, r}), "Haar", [&](const IntervalBank& bank) {
        t.expect(largest_difference(bank.left.low.entries(), RV{r, r}) < 1e-15 && largest_difference(bank.right.low.entries(), RV{r, r}) < 1e-15, "low");
        t.expect(largest_difference(bank.left.high.entries(), RV{r, -r}) < 1e-15 && largest_difference(bank.right.high.entries(), RV{-r, r}) < 1e-15, "high");
        t.with(interval_decompose(RV{1, 3, 4, 8}, bank, 1, EndValues::samples), "by hand", [&](const wavelet_design::Pyramid& p) {
            t.expect(largest_difference(p.approx, RV{4 * r, 12 * r}) < 1e-14 && largest_difference(p.details.front(), RV{-2 * r, -4 * r}) < 1e-14, "4 numbers");
            t.expect(p.lengths == std::vector<std::size_t>{4}, "the length");
        });
    });
}

// Samples of x^(N-1) on 32 points: every detail is 0, also at the ends, on both levels. x^N has details.
auto polynomials(TestContext& t) -> void {
    for (const int order : {2, 3, 4}) {
        const auto details = [&](int degree) {
            RV x(64);
            std::ranges::generate(x, [degree, i = 0] mutable { return std::pow((i++ - 20) / 32.0, degree); });
            return wavelets::daubechies(order)
                .and_then([](const wavelets::FilterBank& f) { return interval_bank(f.analysis_lo); })
                .and_then([&x](const IntervalBank& bank) { return interval_decompose(x, bank, 2, EndValues::samples); })
                .transform([](const wavelet_design::Pyramid& p) {
                    return std::ranges::max(p.details | std::views::join | std::views::transform([](double d) { return std::abs(d); }));
                });
        };
        t.expect_that(details(order - 1), [](double most) { return most < 1e-12; }, std::format("degree {} for {} moments", order - 1, order));
        t.expect_that(details(order), [](double most) { return most > 1e-5; }, std::format("degree {} for {} moments", order, order));
    }
}

auto refusals(TestContext& t) -> void {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    t.expect_error(interval_bank(RV{}), MathError::domain_error, "no taps");
    t.expect_error(interval_bank(RV{0.5, 0.5, 0.5}), MathError::domain_error, "an odd length");
    t.expect_error(interval_bank(RV{nan, 0.5}), MathError::domain_error, "no number");
    t.expect_error(interval_bank(RV{0.5, 0.5}), MathError::domain_error, "not of norm 1");
    t.expect_error(interval_bank(RV{-std::numbers::sqrt2 / 2, -std::numbers::sqrt2 / 2}), MathError::domain_error, "the sum is negative");
    t.expect_error(interval_bank(RV{0, 0, 0, 0}), MathError::domain_error, "a singular equation");
    t.expect_error(interval_bank(RV(22, 0.1)), MathError::not_implemented, "11 moments");
    t.expect_error(wavelets::coiflet(1).and_then([](const wavelets::FilterBank& f) { return interval_bank(f.analysis_lo); }), MathError::domain_error, "a coiflet");
    t.expect(interval_levels(64, 2) == 4 && interval_levels(24, 3) == 2 && interval_levels(7, 1) == 0 && interval_levels(8, 0) == 0 && interval_levels(6, 2) == 0, "levels");
    t.with(wavelets::daubechies(2).and_then([](const wavelets::FilterBank& f) { return interval_bank(f.analysis_lo); }), "2 moments", [&](IntervalBank bank) {
        const RV x(16, 1.0);
        t.expect_error(interval_decompose(x, bank, 0, EndValues::samples), MathError::domain_error, "no level");
        t.expect_error(interval_decompose(x, bank, 3, EndValues::samples), MathError::domain_error, "too many levels");
        t.expect_error(interval_decompose(RV(16, nan), bank, 1, EndValues::samples), MathError::domain_error, "a signal without numbers");
        t.expect_error(interval_decompose(RV(16, 1.7e308), bank, 1, EndValues::coefficients), MathError::overflow, "a large signal");
        t.with(interval_decompose(x, bank, 2, EndValues::samples), "a pyramid", [&](wavelet_design::Pyramid p) {
            ++p.lengths.front();
            t.expect_error(interval_reconstruct(p, bank, EndValues::samples), MathError::domain_error, "a length that is not twice the next one");
            --p.lengths.front();
            t.expect(interval_reconstruct(p, bank, EndValues::samples).has_value(), "the pyramid itself");
            p.details.front().pop_back();
            t.expect_error(interval_reconstruct(p, bank, EndValues::samples), MathError::domain_error, "a detail too few");
        });
        t.expect_error(interval_reconstruct({}, bank, EndValues::samples), MathError::domain_error, "an empty pyramid");
        bank.left.high = RealMatrix{};
        t.expect_error(interval_decompose(x, bank, 1, EndValues::samples), MathError::domain_error, "a damaged bank");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.interval_wavelets")
        .test("published filters", published_filters)
        .test("orthogonal", orthogonal)
        .test("Haar", haar)
        .test("polynomials", polynomials)
        .test("refusals", refusals)
        .run();
}
