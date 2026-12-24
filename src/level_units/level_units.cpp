// NimbleCAS logarithmic units.
// @author Olumuyiwa Oluwasanmi

module nimblecas.level_units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.quantities;
import nimblecas.units;

namespace nimblecas::levels {
namespace {

using enum LogarithmBase;

struct Row {
    std::string_view name;
    double multiplier;
    LogarithmBase base;
    std::string_view reference;
    bool root_power = false;
};
constexpr std::array kRows{
    Row{"B", 1, ten, "1"}, Row{"dB", 10, ten, "1"}, Row{"dB_root", 20, ten, "1", true}, Row{"Np", 1, e, "1", true}, Row{"mag", -2.5, ten, "1"},
    Row{"dBW", 10, ten, "1 W"}, Row{"dBm", 10, ten, "1 mW"}, Row{"dBf", 10, ten, "1 fW"}, Row{"dBsm", 10, ten, "1 m^2"}, Row{"dBZ", 10, ten, "1 mm^6/m^3"},
    Row{"dBV", 20, ten, "1 V", true}, Row{"dBmV", 20, ten, "1 mV", true}, Row{"dBuV", 20, ten, "1 uV", true}, Row{"dBu", 20, ten, "0.774596669241483377 V", true},
    Row{"dB_SPL", 20, ten, "20 uPa", true}, Row{"dB_SPL_water", 20, ten, "1 uPa", true}, Row{"dB_SIL", 10, ten, "1 pW/m^2"}, Row{"dB_SWL", 10, ten, "1 pW"},
    Row{"pH", -1, ten, "1 mol/L"}, Row{"phi", -1, two, "1 mm"},
    Row{"mag_AB", -2.5, ten, "3631 Jy"}, Row{"mag_bol", -2.5, ten, "2.518021002e-8 W/m^2"}, Row{"mag_bol_absolute", -2.5, ten, "3.0128e28 W"},
    Row{"octave", 1, two, "1"}, Row{"semitone", 12, two, "1"}, Row{"cent", 1200, two, "1"}, Row{"decade", 1, ten, "1"},
};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto finite(double x, MathError error = MathError::overflow) -> Result<double> {
    return require(std::isfinite(x), error).transform([&] { return x; });
}
auto logarithm(double x, LogarithmBase base) -> double { return base == two ? std::log2(x) : base == ten ? std::log10(x) : std::log(x); }
auto exponential(double x, LogarithmBase base) -> double { return base == two ? std::exp2(x) : base == ten ? std::pow(10.0, x) : std::exp(x); }
auto check(const LevelUnit& unit) -> Result<void> {
    return require(std::isfinite(unit.multiplier) && unit.multiplier != 0.0 && unit.reference.number.sign() > 0 && unit.reference.unit.offset.is_zero());
}

}  // namespace

auto level_unit(std::string_view name) -> Result<LevelUnit> {
    const auto row = std::ranges::find(kRows, name, &Row::name);
    return require(row != kRows.end(), MathError::syntax_error)
        .and_then([&] { return units::UnitTable::standard().parse_quantity(row->reference); })
        .transform([&](Quantity reference) {
            return LevelUnit{.name = std::string{name}, .multiplier = row->multiplier, .base = row->base, .reference = std::move(reference), .root_power = row->root_power};
        });
}
auto level_unit_names() -> std::vector<std::string> {
    return kRows | std::views::transform([](const Row& r) { return std::string{r.name}; }) | std::ranges::to<std::vector<std::string>>();
}

auto level_of(const Quantity& x, const LevelUnit& unit) -> Result<double> {
    return check(unit)
        .and_then([&] { return zip_results(quantities::value_in(x, unit.reference.unit), finite(unit.reference.number.to_double())); })
        .and_then(unpacked([&](double value, double reference) {
            // Two logarithms, as the ratio may not fit a double; the ratio, if it does, has the smaller error near level 0.
            const double ratio = value / reference;
            const bool fits = std::isnormal(ratio);
            return require(value > 0.0).and_then([&] { return finite(unit.multiplier * (fits ? logarithm(ratio, unit.base) : logarithm(value, unit.base) - logarithm(reference, unit.base))); });
        }));
}
auto quantity_at_level(double level, const LevelUnit& unit) -> Result<Quantity> {
    return check(unit)
        .and_then([&] { return finite(level, MathError::domain_error); })
        .and_then([&](double l) {
            const double value = unit.reference.number.to_double() * exponential(l / unit.multiplier, unit.base);
            return require(std::isnormal(value), MathError::overflow).and_then([&] { return units::exact_number_of(value); });
        })
        .transform([&](BigRational number) { return Quantity{.number = std::move(number), .unit = unit.reference.unit}; });
}
auto convert_level(double level, const LevelUnit& from, const LevelUnit& to) -> Result<double> {
    const bool other_kind = from.root_power != to.root_power;
    const double power = !other_kind ? 1.0 : from.root_power ? 2.0 : 0.5;
    const Quantity one{.number = BigRational::from_int(1), .unit = {}};
    return check(from)
        .and_then([&] { return finite(level, MathError::domain_error); })
        .and_then([&](double) { return require(!other_kind || from.reference.unit.dimension.empty()); })
        .and_then([&] { return zip_results(level_of(from.reference, to), other_kind ? level_of(one, to) : Result<double>{0.0}); })
        .and_then(unpacked([&](double shift, double of_one) {
            // The logarithms add, without the quantity, which may not fit a double.
            const double factor = to.multiplier / from.multiplier * (from.base == to.base ? 1.0 : logarithm(exponential(1.0, from.base), to.base));
            return finite(power * (shift + level * factor) + (1.0 - power) * of_one);
        }));
}
auto combined_level(std::span<const double> levels, const LevelUnit& unit) -> Result<double> {
    return check(unit).and_then([&] { return require(!levels.empty() && std::ranges::all_of(levels, [](double l) { return std::isfinite(l); })); }).and_then([&] {
        const double multiplier = unit.root_power ? unit.multiplier / 2 : unit.multiplier;
        // Over the greatest power, so that no term overflows.
        const double top = multiplier > 0.0 ? std::ranges::max(levels) : std::ranges::min(levels);
        const double sum = std::ranges::fold_left(levels, 0.0, [&](double s, double l) { return s + exponential((l - top) / multiplier, unit.base); });
        return finite(top + multiplier * logarithm(sum, unit.base));
    });
}
auto read_level(std::string_view text) -> Result<Quantity> {
    const auto words = text | std::views::split(' ') | std::views::transform([](const auto& w) { return std::string_view{w}; }) | std::views::filter([](std::string_view w) { return !w.empty(); }) |
                       std::ranges::to<std::vector<std::string_view>>();
    return require(words.size() == 2, MathError::syntax_error)
        .and_then([&] { return zip_results(units::read_number(words.front()), level_unit(words.back())); })
        .and_then(unpacked([](const BigRational& number, const LevelUnit& unit) { return quantity_at_level(number.to_double(), unit); }));
}

}  // namespace nimblecas::levels
