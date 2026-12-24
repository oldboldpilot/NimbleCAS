// Fuzz tests for nimblecas.level_units (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A level gives its quantity and the quantity its level, conversion agrees with the way over the quantity, twice a quantity is a step
// that does not depend on it, and sources add in any order.

import std;
import nimblecas.bigrational;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.level_units;
import nimblecas.quantities;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::levels;

namespace {

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto near(double a, double b, double size) -> bool { return std::abs(a - b) <= 1e-12 * (std::abs(a) + std::abs(b) + size); }
auto unit_at(std::int64_t i) -> LevelUnit {
    const auto names = level_unit_names();
    const std::size_t at = static_cast<std::size_t>(i) % names.size();
    return level_unit(names[at]).value_or(LevelUnit{});
}

// x is a number of decades.
auto there_and_back(std::int64_t i, double x) -> fuzz::Verdict {
    const LevelUnit unit = unit_at(i);
    const double level = x * unit.multiplier;
    const auto q = quantity_at_level(level, unit);
    const auto twice = q.transform([](Quantity a) {
        a.number = a.number.add(a.number);
        return a;
    });
    const auto back = [&](const Result<Quantity>& a) { return a.and_then([&](const Quantity& b) { return level_of(b, unit); }); };
    const auto written = read_level(std::format("{} {}", level, unit.name));
    return checked([&](const Quantity& a, const Quantity& r, double same, double more) {
        const double size = std::abs(unit.multiplier);
        const double step = unit.multiplier * (unit.base == LogarithmBase::two ? 1.0 : unit.base == LogarithmBase::e ? std::numbers::ln2 : std::log10(2.0));
        return verdict(a == r && near(same, level, size) && near(more, level + step, size), unit.name);
    }, q, written, back(q), back(twice));
}

auto conversion(std::int64_t i, std::int64_t j, double x) -> fuzz::Verdict {
    const LevelUnit from = unit_at(i);
    const LevelUnit to = unit_at(j);
    const double level = x * from.multiplier;
    const auto there = convert_level(level, from, to);
    if (from.reference.unit.dimension != to.reference.unit.dimension || (from.root_power != to.root_power && !from.reference.unit.dimension.empty())) {
        return verdict(there == std::unexpected(MathError::domain_error), "levels of different things");
    }
    const auto over = quantity_at_level(level, from).and_then([&](const Quantity& q) { return level_of(q, to); });
    const double power = from.root_power == to.root_power ? 1 : from.root_power ? 2 : 0.5;
    return checked([&](double direct, double way, double back) { return verdict(near(direct, power * way, std::abs(to.multiplier)) && near(back, level, std::abs(from.multiplier)), from.name + " in " + to.name); }, there, over, there.and_then([&](double l) { return convert_level(l, to, from); }));
}

auto together(std::int64_t i, double x, double y, double z) -> fuzz::Verdict {
    const LevelUnit unit = unit_at(i);
    const std::array levels{x * unit.multiplier, y * unit.multiplier, z * unit.multiplier};
    const std::array others{levels[2], levels[0], levels[1]};
    const auto two = combined_level(std::span{levels}.first(2), unit);
    const auto nested = two.and_then([&](double l) { return combined_level(std::array{l, levels[2]}, unit); });
    const auto powers = try_transform(levels, [&](double l) { return quantity_at_level(l, unit); }).and_then([&](const std::vector<Quantity>& q) {
        const double own = unit.root_power ? 2 : 1;
        const double sum = std::ranges::fold_left(q, 0.0, [&](double s, const Quantity& a) { return s + std::pow(a.number.to_double() / unit.reference.number.to_double(), own); });
        return units::exact_number_of(std::pow(sum, 1 / own) * unit.reference.number.to_double());
    }).and_then([&](const BigRational& n) { return level_of({.number = n, .unit = unit.reference.unit}, unit); });
    return checked([&](double all, double turned, double in_steps, double by_power) { const double size = 10 * std::abs(unit.multiplier); return verdict(near(all, turned, size) && near(all, in_steps, size) && near(all, by_power, size), unit.name); }, combined_level(levels, unit), combined_level(others, unit), nested, powers);
}

}  // namespace

auto main() -> int {
    const auto index = fuzz::integers(0, 100);
    const auto decades = fuzz::magnitudes(-3, 1, true);
    // The caller's own, good and bad.
    const auto own = [](double multiplier, std::int64_t n, std::int64_t base) { return LevelUnit{.name = "own", .multiplier = multiplier, .base = static_cast<LogarithmBase>(base), .reference = {.number = BigRational::from_int(n), .unit = {}}, .root_power = n % 2 == 0}; };
    const auto bases = fuzz::integers(0, 3);
    return fuzz::Suite("nimblecas.level_units", 200)
        .function("level_unit", [](const std::string& name) { return level_unit(name); }, fuzz::mixed(fuzz::one_of(level_unit_names()), fuzz::any_string(4), 0.5))
        .function("level_unit_names", [](std::int64_t) { return level_unit_names(); }, index)
        .function("level_of", [=](double x, double m, std::int64_t n, std::int64_t b) { return units::exact_number_of(x).and_then([&](const BigRational& q) { return level_of({.number = q, .unit = {}}, own(m, n, b)); }); }, fuzz::any_real(), fuzz::any_real(), fuzz::integers(-2, 9), bases)
        .function("quantity_at_level", [=](double x, double m, std::int64_t n, std::int64_t b) { return quantity_at_level(x, own(m, n, b)); }, fuzz::any_real(), fuzz::any_real(), fuzz::integers(-2, 9), bases)
        .function("convert_level", [=](double x, double m, std::int64_t n, std::int64_t b) { return convert_level(x, own(m, n, b), unit_at(n + 2)); }, fuzz::any_real(), fuzz::any_real(), fuzz::integers(-2, 9), bases)
        .function("combined_level", [=](double x, double m, std::int64_t n, std::int64_t b) { return combined_level(std::array{x, m}, own(m, n, b)); }, fuzz::any_real(), fuzz::any_real(), fuzz::integers(-2, 9), bases)
        .function("read_level", [](const std::string& t) { return read_level(t); }, fuzz::mixed(fuzz::one_of(std::vector<std::string>{"1 dB", "1e999 dB", " -3   Np ", "3 pH pH", "1/0 dB"}), fuzz::any_string(8), 0.5))
        .law("there_and_back", there_and_back, index, decades)
        .law("conversion", conversion, index, index, decades)
        .law("together", together, index, decades, decades, decades)
        .run();
}
