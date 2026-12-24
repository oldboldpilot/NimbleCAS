// Tests for nimblecas.level_units. References: the sources named in the interface; the sun has the absolute bolometric magnitude 4.74 and
// the apparent one -26.832 by IAU 2015 resolution B2; the others follow from the definitions by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.level_units;
import nimblecas.quantities;
import nimblecas.testing;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::levels;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kSyntax = std::unexpected(MathError::syntax_error);
constexpr auto kLarge = std::unexpected(MathError::overflow);

auto near(const Result<double>& got, double want, double error = 1e-12) -> bool {
    return got.transform([&](double x) { return std::abs(x - want) <= error * std::max(1.0, std::abs(want)); }).value_or(false);
}
auto level(std::string_view quantity, std::string_view unit) -> Result<double> {
    return zip_results(units::UnitTable::standard().parse_quantity(quantity), level_unit(unit)).and_then(unpacked([](const Quantity& q, const LevelUnit& u) { return level_of(q, u); }));
}
auto read(std::string_view text, std::string_view unit) -> Result<double> {
    return zip_results(read_level(text), units::UnitTable::standard().parse(unit)).and_then(unpacked([](const Quantity& q, const units::Unit& u) { return quantities::value_in(q, u); }));
}
auto convert(double x, std::string_view from, std::string_view to) -> Result<double> {
    return zip_results(level_unit(from), level_unit(to)).and_then(unpacked([&](const LevelUnit& a, const LevelUnit& b) { return convert_level(x, a, b); }));
}
auto combined(std::vector<double> levels, std::string_view unit) -> Result<double> {
    return level_unit(unit).and_then([&](const LevelUnit& u) { return combined_level(levels, u); });
}

auto from_quantities(TestContext& t) -> void {
    t.expect(near(level("1 W", "dBm"), 30) && near(level("2 mW", "dBm"), 3.010299956639812) && near(level("10 V", "dBV"), 20) && near(level("1 V", "dBu"), 2.218487496163564) && near(level("1 V", "dBuV"), 120) && near(level("100", "B"), 2), "electrical");
    t.expect(near(level("1 Pa", "dB_SPL"), 93.97940008672037) && near(level("20 uPa", "dB_SPL"), 0) && near(level("1 Pa", "dB_SPL_water"), 120) && near(level("1 W/m^2", "dB_SIL"), 120) && near(level("1 mW", "dB_SWL"), 90), "sound");
    t.expect(near(level("1e-7 mol/L", "pH"), 7) && near(level("0.1 mmol/L", "pH"), 4) && near(level("0.25 mm", "phi"), 2) && near(level("36.31 Jy", "mag_AB"), 5) && near(level("3.828e26 W", "mag_bol_absolute"), 4.74, 1e-5) && near(level("1361 W/m^2", "mag_bol"), -26.832, 1e-5), "pH, grains, magnitudes");
    t.expect(near(level("3/2", "cent"), 701.9550008653874) && near(level("2", "semitone"), 12) && near(level("1000", "decade"), 3) && near(level("1 mm^6/m^3", "dBZ"), 0) && near(level("100 m^2", "dBsm"), 20), "intervals, radar");
    t.expect(level("0 W", "dBm") == kDomain && level("-1 W", "dBm") == kDomain && level("1 V", "dBm") == kDomain && level("1 W", "dBq") == kSyntax, "refused");
    t.expect(level_unit_names().size() == 27 && std::ranges::all_of(level_unit_names(), [](const std::string& n) { return level_unit(n).transform([&](const LevelUnit& u) { return u.name == n; }).value_or(false); }), "every name");
}

auto to_quantities(TestContext& t) -> void {
    t.expect(near(read("-30 dBm", "uW"), 1) && near(read("  4   dBu ", "V"), 1.227652987984) && near(read("7.4 pH", "nmol/L"), 39.810717055349734) && near(read("94 dB_SPL", "Pa"), 1.0023744672545447) && near(read("1 Np", "1"), std::numbers::e) && near(read("-1 phi", "mm"), 2), "read");
    t.expect(read_level("7.4") == kSyntax && read_level("dB") == kSyntax && read_level("") == kSyntax && read_level("1 2 dB") == kSyntax && read_level("x dB") == kSyntax && read_level("1e5 dB") == kLarge && read_level("-1e5 dB") == kLarge, "not read");
}

auto between_units(TestContext& t) -> void {
    t.expect(near(convert(1, "Np", "dB_root"), 8.685889638065037) && near(convert(1, "Np", "dB"), 8.685889638065037) && near(convert(20, "dB", "Np"), 2.302585092994046) && near(convert(0, "dBW", "dBm"), 30) && near(convert(1e6, "dBm", "dBW"), 999970) && near(convert(0, "dBV", "dBu"), 2.218487496163564) && near(convert(5, "mag", "dB"), -20) && near(convert(1, "octave", "cent"), 1200) && near(convert(1, "decade", "octave"), 3.321928094887362), "converted");
    t.expect(convert(1, "dBm", "dBV") == kDomain && convert(std::numeric_limits<double>::infinity(), "dB", "Np") == kDomain && convert(1e308, "octave", "cent") == kLarge, "refused");
    // A ratio over 2 for powers and one over 3 for amplitudes: 10 lg(6/2) with an amplitude ratio of sqrt(6) is 20 lg(sqrt(6)/3).
    const auto over = [](std::int64_t n, bool root) { return LevelUnit{.name = "own", .multiplier = root ? 20.0 : 10.0, .base = LogarithmBase::ten, .reference = {.number = BigRational::from_int(n), .unit = {}}, .root_power = root}; };
    t.expect(near(convert_level(10 * std::log10(3.0), over(2, false), over(3, true)), 20 * std::log10(std::sqrt(6.0) / 3)) && near(convert_level(20 * std::log10(std::sqrt(6.0) / 3), over(3, true), over(2, false)), 10 * std::log10(3.0)), "units of the user, of two kinds");
    const auto huge = units::read_number("1e300");
    const auto tiny = units::read_number("1e-300");
    t.expect(near(zip_results(huge, tiny).and_then(unpacked([](const BigRational& h, const BigRational& s) { return level_of({.number = s, .unit = {}}, LevelUnit{.name = "own", .multiplier = 10, .base = LogarithmBase::ten, .reference = {.number = h, .unit = {}}, .root_power = false}); })), -6000), "a ratio below the range of double");
    t.expect(convert_level(1, over(0, false), over(1, false)) == kDomain && convert_level(1, over(1, false), over(-1, false)) == kDomain && quantity_at_level(1, LevelUnit{.name = "none", .multiplier = 0, .base = LogarithmBase::e, .reference = {}, .root_power = false}) == kDomain, "no units");
}

auto sums(TestContext& t) -> void {
    t.expect(near(combined({60, 60}, "dB_SPL"), 63.010299956639813) && near(combined({3, 3, 3, 3}, "dBm"), 9.020599913279624) && near(combined({1, 1}, "mag_AB"), 1 - 2.5 * std::log10(2.0)) && near(combined({5000, -5000}, "dBm"), 5000) && near(combined({5000, -5000}, "mag"), -5000) && near(combined({1, 1}, "Np"), 1 + std::numbers::ln2 / 2), "sources together");
    t.expect(combined({}, "dBm") == kDomain && combined({1, std::numeric_limits<double>::quiet_NaN()}, "dBm") == kDomain, "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.level_units").test("from quantities", from_quantities).test("to quantities", to_quantities).test("between units", between_units).test("sums", sums).run();
}
