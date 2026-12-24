// Implementation of nimblecas.value_fuzz.
// @author Olumuyiwa Oluwasanmi

module nimblecas.value_fuzz;

import std;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.library;
import nimblecas.library.bigrational;

namespace nimblecas::value_fuzz {

auto read_again(const Value& v) -> Value { return Library{}.evaluate(v.to_string()).value_or(Value{}); }

auto any_value(fuzz::Source& s, std::span<const std::string_view> words, int depth) -> Value {
    const auto word = [&] { return std::string{words.empty() ? std::string_view{"x"} : *std::ranges::next(words.begin(), static_cast<std::ptrdiff_t>(s.below(words.size())))}; };
    const auto whole = [&](std::int64_t low, std::uint64_t count) { return BigRational::from_int(low + static_cast<std::int64_t>(s.below(count))); };
    const std::uint64_t kind = s.below(depth > 0 ? 9 : 5);
    if (kind == 0) {
        return Value{whole(-3, 10)};
    }
    if (kind == 1) {
        const auto n = whole(-9, 40);
        return Value{n.divide(whole(1, 6)).value_or(n)};
    }
    if (kind == 2) {
        return Value{word()};
    }
    if (kind == 3) {
        return parse_value(word()).value_or(Value{});
    }
    if (kind == 4) {
        return s.chance(0.5) ? Value{s.chance(0.5)} : Value{};
    }
    const std::uint64_t size = s.below(5);
    if (kind >= 7) {
        Record fields;
        for (std::uint64_t i = 0; i < size; ++i) {
            std::string name = word();
            if (!std::ranges::contains(fields, name, &Field::name)) {
                Value value = any_value(s, words, depth - 1);
                fields.push_back({std::move(name), std::move(value)});
            }
        }
        return Value{std::move(fields)};
    }
    List items;
    // Rows of one shape, so that some matrices are read.
    const bool alike = s.chance(0.5);
    const std::uint64_t width = s.below(4);
    for (std::uint64_t i = 0; i < size; ++i) {
        if (!alike) {
            items.push_back(any_value(s, words, depth - 1));
            continue;
        }
        List row;
        while (row.size() < width) {
            row.push_back(Value{whole(-2, 6)});
        }
        items.push_back(Value{std::move(row)});
    }
    return Value{std::move(items)};
}

}  // namespace nimblecas::value_fuzz
