// NimbleCAS units of measurement: the table and the reader.
// @author Olumuyiwa Oluwasanmi

module nimblecas.units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;

namespace nimblecas::units {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto is_digit(char c) -> bool { return c >= '0' && c <= '9'; }
auto is_letter(char c) -> bool { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_'; }
auto takes(UnitPrefixes prefixes, const PrefixRow& row) -> bool { return prefixes == UnitPrefixes::decimal ? !row.only_data : prefixes == UnitPrefixes::data && row.for_data; }

// The text with the ASCII names of all other characters that are read.
auto in_ascii(std::string_view text) -> std::string {
    // Some have two code points: micro and mu, ohm and Omega, angstrom and A with a ring.
    constexpr auto kSigns = std::to_array<std::pair<std::string_view, std::string_view>>({
        {"\u00B0C", " degC "}, {"\u00B0F", " degF "}, {"\u00B0", " deg "}, {"\u2032", " arcmin "}, {"\u2033", " arcsec "}, {"\u00B5", "u"},
        {"\u03BC", "u"}, {"\u03A9", "ohm"}, {"\u2126", "ohm"}, {"\u00C5", "angstrom"}, {"\u212B", "angstrom"}, {"\u00B7", "*"},
        {"\u22C5", "*"}, {"\u00D7", "*"}, {"\u2212", "-"}, {"%", " percent "}, {"\u2030", " permille "}, {"\u210F", "h_bar"},
        {"\u0127", "h_bar"}, {"\u03B1", "alpha"}, {"\u03C0", "pi"}, {"\u00A0", " "}, {"\u2009", " "}, {"\u202F", " "},
    });
    constexpr std::array<std::pair<std::string_view, char>, 11> kRaised{{{"⁻", '-'}, {"⁰", '0'}, {"¹", '1'}, {"²", '2'}, {"³", '3'}, {"⁴", '4'}, {"⁵", '5'}, {"⁶", '6'}, {"⁷", '7'}, {"⁸", '8'}, {"⁹", '9'}}};
    std::string out;
    const bool angle = text.contains("°");
    bool raised = false;
    while (!text.empty()) {
        const auto starts = [&](const auto& row) { return text.starts_with(row.first); };
        if (const auto up = std::ranges::find_if(kRaised, starts); up != kRaised.end()) {
            out += raised ? "" : "^";
            out += up->second;
            text.remove_prefix(up->first.size());
            raised = true;
            continue;
        }
        raised = false;
        if (const auto sign = std::ranges::find_if(kSigns, starts); sign != kSigns.end()) {
            out += sign->second;
            text.remove_prefix(sign->first.size());
            continue;
        }
        const char c = text.front();
        text.remove_prefix(1);
        out += angle && c == '\'' ? std::string_view{" arcmin "} : angle && c == '"' ? std::string_view{" arcsec "} : std::string_view{&c, 1};
    }
    return out;
}

// The end of the number at the beginning of a text; 0 if there is none.
auto number_size(std::string_view text) -> std::size_t {
    std::size_t at = 0;
    const auto here = [&](std::string_view some) { return at < text.size() && some.contains(text[at]); };
    const auto digits = [&] {
        const std::size_t start = at;
        while (at < text.size() && is_digit(text[at])) {
            ++at;
        }
        return at > start;
    };
    at += here("+-") ? 1 : 0;
    bool any = digits();
    if (here(".")) {
        ++at;
        any = digits() || any;
    }
    if (!any) {
        return 0;
    }
    // An exponent or a fraction only if digits follow: "1 erg", "1/s".
    for (const std::string_view mark : {"eE", "/"}) {
        const std::size_t before = at;
        if (here(mark)) {
            ++at;
            at += mark == "eE" && here("+-") ? 1 : 0;
            at = digits() ? at : before;
        }
    }
    return at;
}
auto trimmed(std::string_view text) -> std::string_view {
    const auto first = text.find_first_not_of(' ');
    return first == std::string_view::npos ? std::string_view{} : text.substr(first, text.find_last_not_of(' ') - first + 1);
}

// A new part begins with a digit after a name or an exponent, outside of parentheses: "5 ft 11 in", "3 m^2 4 cm^2".
auto parts_of(std::string_view text) -> std::vector<std::string_view> {
    std::vector<std::string_view> parts;
    std::size_t start = 0;
    int depth = 0;
    char before = ' ';     // the last character that is no space
    bool apart = false;    // whether there was a space after it
    for (std::size_t at = number_size(text); at < text.size(); ++at) {
        const char c = text[at];
        depth += c == '(' ? 1 : c == ')' ? -1 : 0;
        const bool number = is_digit(c) || c == '.';
        if (number && depth == 0 && (is_letter(before) || before == ')' || (is_digit(before) && apart))) {
            parts.push_back(trimmed(text.substr(start, at - start)));
            start = at;
            at += std::max<std::size_t>(number_size(text.substr(at)), 1) - 1;
            before = ' ';
            continue;
        }
        apart = c == ' ';
        before = c == ' ' ? before : c;
    }
    parts.push_back(trimmed(text.substr(start)));
    return parts;
}

}  // namespace

// A product by descent. The weight is the number of names, counted with their powers, which bounds the size of the numbers.
class UnitReader {
public:
    UnitReader(std::string_view text, const UnitTable& table) : rest_{text}, table_{table} {}
    [[nodiscard]] auto read() -> Result<Unit> {
        return product(0).and_then([&](const Unit& u) { return require(rest_.empty(), MathError::syntax_error).transform([&] { return u; }); });
    }

private:
    auto skip() -> void { rest_.remove_prefix(std::min(rest_.find_first_not_of(' '), rest_.size())); }
    auto take(char c) -> bool {
        skip();
        const bool found = rest_.starts_with(c);
        rest_.remove_prefix(found ? 1 : 0);
        return found;
    }
    template <class F>
    auto take_while(F kind) -> std::string_view {
        const auto size = static_cast<std::size_t>(std::ranges::distance(rest_ | std::views::take_while(kind)));
        const std::string_view out = rest_.substr(0, size);
        rest_.remove_prefix(size);
        return out;
    }
    [[nodiscard]] auto at_end() -> bool {
        skip();
        return rest_.empty() || rest_.starts_with(')');
    }

    struct State {
        Unit unit;
        bool divided{};
    };
    auto product(int depth) -> Result<Unit> {
        return factor(depth)
            .and_then([&](Unit first) {
                return try_while(State{.unit = std::move(first), .divided = false}, [&](const State&) { return !at_end(); }, [&](State s) -> Result<State> {
                    const bool division = take('/');
                    if (!division) {
                        std::ignore = take('*');
                        if (s.divided) {
                            return std::unexpected(MathError::syntax_error);
                        }
                    }
                    s.divided = s.divided || division;
                    return factor(depth)
                        .and_then([&](const Unit& next) { return power_of_unit(next, Rational::from_int(division ? -1 : 1)); })
                        .and_then([&](const Unit& next) { return multiply_units(s.unit, next); })
                        .transform([&](Unit u) { return State{.unit = std::move(u), .divided = s.divided}; });
                });
            })
            .transform([](State s) { return std::move(s.unit); });
    }
    auto factor(int depth) -> Result<Unit> {
        const std::int64_t before = weight_;
        return primary(depth).and_then([&](const Unit& base) -> Result<Unit> {
            if (!take('^')) {
                return base;
            }
            return exponent().and_then([&](const Rational& p) {
                // Names with the power 0 were counted once.
                const std::int64_t size = (p.numerator() < 0 ? -p.numerator() : p.numerator()) / p.denominator();
                weight_ = before + (weight_ - before) * std::max<std::int64_t>(size, 1);
                return require(weight_ <= 200, MathError::overflow).and_then([&] { return power_of_unit(base, p); });
            });
        });
    }
    auto exponent() -> Result<Rational> {
        const bool closed = take('(');
        const bool negative = take('-');
        const auto above = integer();
        const auto below = closed && take('/') ? integer() : Result<std::int64_t>{1};
        return zip_results(above, below).and_then(unpacked([&](std::int64_t n, std::int64_t d) {
            return require(!closed || take(')'), MathError::syntax_error).and_then([&] { return require(n <= 100 && d <= 24, MathError::overflow); }).and_then([&] { return Rational::make(negative ? -n : n, d); });
        }));
    }
    auto integer() -> Result<std::int64_t> {
        skip();
        const std::string_view digits = take_while(is_digit);
        std::int64_t value = 0;
        for (const char c : digits) {
            value = std::min<std::int64_t>(10 * value + (c - '0'), 1000);
        }
        return require(!digits.empty(), MathError::syntax_error).transform([&] { return value; });
    }
    auto primary(int depth) -> Result<Unit> {
        if (take('(')) {
            return require(depth <= 50, MathError::overflow).and_then([&] { return product(depth + 1); }).and_then([&](const Unit& inside) { return require(take(')'), MathError::syntax_error).transform([&] { return inside; }); });
        }
        if (rest_.starts_with('1')) {
            rest_.remove_prefix(1);
            return Unit{};
        }
        const std::string_view name = take_while(is_letter);
        return require(++weight_ <= 200, MathError::overflow).and_then([&] { return table_.named(name); });
    }

    std::string_view rest_;
    const UnitTable& table_;
    std::int64_t weight_{};
};

auto UnitTable::parse(std::string_view text) const -> Result<Unit> {
    if (text.size() > 100'000) {
        return std::unexpected(MathError::overflow);
    }
    const std::string plain = in_ascii(text);
    return UnitReader(plain, *this).read();
}

auto UnitTable::parse_quantity(std::string_view text) const -> Result<Quantity> {
    if (text.size() > 100'000) {
        return std::unexpected(MathError::overflow);
    }
    const std::string plain = in_ascii(text);
    const auto parts = parts_of(trimmed(plain));
    const bool negative = parts.front().starts_with('-');
    // The parts after the first are added to its magnitude.
    return single(parts.front()).and_then([&](const Quantity& first) {
        return try_fold(parts | std::views::drop(1), first, [&](Quantity sum, std::string_view part) {
            return require(number_size(part) < part.size(), MathError::syntax_error).and_then([&] { return single(part); }).and_then([&](const Quantity& q) {
                return require(first.unit.offset.is_zero() && q.unit.offset.is_zero()).and_then([&] { return convert_exactly(q.number, q.unit, first.unit); }).transform([&](const BigRational& n) {
                    return Quantity{.number = negative ? sum.number.subtract(n) : sum.number.add(n), .unit = first.unit};
                });
            });
        });
    });
}
auto UnitTable::single(std::string_view text) const -> Result<Quantity> {
    const std::size_t size = number_size(text);
    const std::string_view rest = trimmed(text.substr(size));
    // "3 /s" is three times the unit "1/s".
    const std::string unit = rest.starts_with('/') ? "1" + std::string{rest} : std::string{rest};
    return require(size > 0 || !(rest.empty() || rest.starts_with('/')), MathError::syntax_error)
        .and_then([&] { return zip_results(size == 0 ? Result<BigRational>{BigRational::from_int(1)} : read_number(text.substr(0, size)), unit.empty() ? Result<Unit>{Unit{}} : UnitReader(unit, *this).read()); })
        .transform(unpacked([](BigRational number, Unit u) { return Quantity{.number = std::move(number), .unit = std::move(u)}; }));
}

auto UnitTable::named(std::string_view name) const -> Result<Unit> {
    if (const auto it = entries_->find(name); it != entries_->end()) {
        return it->second.unit;
    }
    for (const PrefixRow& prefix : prefix_rows()) {
        if (!name.starts_with(prefix.name)) {
            continue;
        }
        if (const auto it = entries_->find(name.substr(prefix.name.size())); it != entries_->end() && takes(it->second.definition.prefixes, prefix)) {
            const Unit& base = it->second.unit;
            return BigRational::from_int(prefix.base).pow(prefix.power).and_then([](const BigRational& p) { return UnitScale::of(p); }).and_then([&](const UnitScale& p) { return p.multiply(base.scale); }).transform([&](const UnitScale& scale) {
                return Unit{.names = {{.name = std::string{name}, .power = Rational::from_int(1)}}, .dimension = base.dimension, .scale = scale, .offset = {}};
            });
        }
    }
    return std::unexpected(MathError::syntax_error);
}

auto UnitTable::entry_for(const UnitDefinition& definition, const BigRational& zero) const -> Result<Entry> {
    const std::vector<NamedPower> own{{.name = definition.name, .power = Rational::from_int(1)}};
    if (definition.definition.empty()) {
        return Entry{.definition = definition, .unit = {.names = own, .dimension = {{definition.name, Rational::from_int(1)}}, .scale = {}, .offset = {}}};
    }
    return parse_quantity(definition.definition).and_then([&](const Quantity& m) {
        return require(m.unit.offset.is_zero()).and_then([&] { return UnitScale::of(m.number); }).and_then([&](const UnitScale& s) { return s.multiply(m.unit.scale); }).transform([&](const UnitScale& scale) {
            return Entry{.definition = definition, .unit = {.names = own, .dimension = m.unit.dimension, .scale = scale, .offset = zero}};
        });
    });
}

auto UnitTable::with(const UnitDefinition& definition, const BigRational& zero) const -> Result<UnitTable> {
    const std::string& name = definition.name;
    const auto known = [&](std::string_view text) { return named(text).has_value(); };
    // The same text from another prefix: "dau" of a unit "au" with prefixes and one "u".
    const auto readable = [&](const PrefixRow& p) { return takes(definition.prefixes, p) && known(std::string{p.name} + name); };
    return require(!name.empty() && name.size() <= 40 && std::ranges::all_of(name, is_letter), MathError::syntax_error)
        .and_then([&] { return require(!known(name) && std::ranges::none_of(prefix_rows(), readable)); })
        .and_then([&] { return entry_for(definition, zero); })
        .transform([&](Entry entry) {
            Entries all = *entries_;
            all.emplace(name, std::move(entry));
            UnitTable out;
            out.entries_ = std::make_shared<const Entries>(std::move(all));
            return out;
        });
}
auto UnitTable::define(std::string_view name, std::string_view definition, UnitPrefixes prefixes) const -> Result<UnitTable> {
    return require(!trimmed(definition).empty(), MathError::syntax_error).and_then([&] {
        return with({.name = std::string{name}, .definition = std::string{definition}, .prefixes = prefixes, .group = UnitGroup::user}, {});
    });
}
auto UnitTable::define_base(std::string_view name, UnitPrefixes prefixes) const -> Result<UnitTable> {
    return with({.name = std::string{name}, .definition = {}, .prefixes = prefixes, .group = UnitGroup::user}, {});
}
auto UnitTable::define_scale(std::string_view name, std::string_view definition, std::string_view zero) const -> Result<UnitTable> {
    return require(!trimmed(definition).empty(), MathError::syntax_error).and_then([&] { return read_number(zero); }).and_then([&](const BigRational& offset) {
        return with({.name = std::string{name}, .definition = std::string{definition}, .prefixes = UnitPrefixes::none, .group = UnitGroup::user}, offset);
    });
}

auto UnitTable::definitions(UnitGroup group) const -> std::vector<UnitDefinition> {
    std::vector<UnitDefinition> out;
    for (const Entry& e : *entries_ | std::views::values) {
        if (e.definition.group == group) {
            out.push_back(e.definition);
        }
    }
    return out;
}
auto UnitTable::definition_of(std::string_view name) const -> std::optional<UnitDefinition> {
    const auto it = entries_->find(name);
    return it == entries_->end() ? std::nullopt : std::optional{it->second.definition};
}

// The rows are fixed, and a test reads all of them: one that could not be read would be missing in the table.
auto UnitTable::build() -> UnitTable {
    const auto entries = std::make_shared<Entries>();
    UnitTable table;
    table.entries_ = entries;
    const auto add = [&](const UnitDefinition& definition, const BigRational& zero) {
        std::ignore = table.entry_for(definition, zero).transform([&](Entry e) { return entries->emplace(definition.name, std::move(e)).second; });
    };
    const auto row = [](std::string_view name, std::string_view definition, UnitPrefixes prefixes, UnitGroup group) {
        return UnitDefinition{.name = std::string{name}, .definition = std::string{definition}, .prefixes = prefixes, .group = group};
    };
    for (const std::string_view base : {"m", "s", "A", "K", "mol", "cd"}) {
        add(row(base, "", UnitPrefixes::decimal, UnitGroup::si), {});
    }
    add(row("bit", "", UnitPrefixes::data, UnitGroup::information), {});
    for (const std::string_view code : currency_codes()) {
        add(row(code, "", UnitPrefixes::none, UnitGroup::currency), {});
    }
    // The base unit of mass has a prefix already: "kg" is made from g.
    std::ignore = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(1000)).and_then([](const BigRational& q) { return UnitScale::of(q); }).transform([&](const UnitScale& scale) {
        const Unit gram{.names = {{.name = "g", .power = Rational::from_int(1)}}, .dimension = {{"kg", Rational::from_int(1)}}, .scale = scale, .offset = {}};
        return entries->emplace("g", Entry{.definition = row("g", "", UnitPrefixes::decimal, UnitGroup::si), .unit = gram}).second;
    });
    const auto number = [&](std::string name, const UnitScale& scale, UnitGroup group) {
        const Unit unit{.names = {{.name = name, .power = Rational::from_int(1)}}, .dimension = {}, .scale = scale, .offset = {}};
        entries->emplace(name, Entry{.definition = row(name, "", UnitPrefixes::none, group), .unit = unit});
    };
    number("pi", UnitScale::of_pi(), UnitGroup::ratio);
    for (const MeasuredConstant c : {MeasuredConstant::rydberg, MeasuredConstant::fine_structure, MeasuredConstant::electron_mass, MeasuredConstant::proton_mass, MeasuredConstant::neutron_mass, MeasuredConstant::gravitation}) {
        number(measured_value(c).name, UnitScale::of_measured(c), UnitGroup::constant);
    }
    const auto whole = [](std::int64_t p) { return Rational::from_int(p); };
    if (const auto it = entries->find("R_inf"); it != entries->end()) {
        it->second.unit.dimension = {{"m", whole(-1)}};
    }
    if (const auto it = entries->find("G_N"); it != entries->end()) {
        it->second.unit.dimension = {{"kg", whole(-1)}, {"m", whole(3)}, {"s", whole(-2)}};
    }
    for (const UnitRow& r : standard_rows()) {
        std::ignore = read_number(r.zero).transform([&](const BigRational& zero) {
            add(row(r.name, r.definition, r.prefixes, r.group), zero);
            return true;
        });
    }
    return table;
}
auto UnitTable::standard() -> const UnitTable& {
    static const UnitTable table = build();
    return table;
}

}  // namespace nimblecas::units
