// The values that the pages write behind their examples, compared with those that the examples have.
// @author Olumuyiwa Oluwasanmi
//
// scripts/page_examples.py writes the calls. A value of a type that is not known here is not compared.

export module nimblecas.page_examples;

import std;
import nimblecas.testing;

export namespace nimblecas::page_examples {

// The text without spaces around it.
[[nodiscard]] auto trimmed(std::string_view text) -> std::string_view;
// The parts of "{a, {b, c}}" or "[a, b]" between its commas; nothing for a text without such brackets.
[[nodiscard]] auto parts_of(std::string_view text) -> std::optional<std::vector<std::string>>;
// Whether x is the number that the text rounds: to its digits, or for a fraction to 1e-9 relative. Nothing for a text that is no number.
[[nodiscard]] auto rounds(std::string_view text, double x) -> std::optional<bool>;
// Two texts without regard to spaces, and to quotes around the first.
[[nodiscard]] auto same_text(std::string_view expected, std::string_view actual) -> bool;

// Whether a value is what the page says; nothing when this type cannot be compared.
template <class T>
[[nodiscard]] auto agrees(std::string_view expected, const T& x) -> std::optional<bool> {
    if constexpr (std::same_as<T, bool>) {
        return expected == (x ? "true" : "false");
    } else if constexpr (std::integral<T>) {
        return same_text(expected, std::to_string(x));
    } else if constexpr (std::floating_point<T>) {
        return rounds(expected, static_cast<double>(x));
    } else if constexpr (std::convertible_to<const T&, std::string_view>) {
        return same_text(expected, std::string_view{x});
    } else if constexpr (requires { { x.has_value() } -> std::convertible_to<bool>; *x; }) {
        return x.has_value() ? agrees(expected, *x) : std::optional{false};
    } else if constexpr (requires { { x.to_string() } -> std::convertible_to<std::string>; }) {
        return same_text(expected, x.to_string());
    } else if constexpr (std::ranges::input_range<const T>) {
        const auto parts = parts_of(expected);
        if (!parts) {
            return std::nullopt;
        }
        std::size_t i = 0;
        std::optional<bool> all = true;
        for (const auto& item : x) {
            if (i == parts->size()) {
                return false;
            }
            const auto one = agrees(parts->at(i), std::remove_cvref_t<decltype(item)>(item));
            if (one == false) {
                return false;
            }
            all = one ? all : std::nullopt;
            ++i;
        }
        return i == parts->size() ? all : std::optional{false};
    } else if constexpr (requires { x.first; x.second; }) {
        const auto parts = parts_of(expected);
        if (!parts || parts->size() != 2) {
            return std::nullopt;
        }
        const auto one = agrees(parts->front(), x.first);
        const auto other = agrees(parts->back(), x.second);
        return one == false || other == false ? std::optional{false} : one && other ? std::optional{true} : std::nullopt;
    } else {
        return std::nullopt;
    }
}

// The value as text for a message.
template <class T>
[[nodiscard]] auto shown(const T& x) -> std::string {
    if constexpr (std::same_as<T, bool>) {
        return x ? "true" : "false";
    } else if constexpr (std::integral<T>) {
        return std::to_string(x);
    } else if constexpr (std::floating_point<T>) {
        return std::format("{}", static_cast<double>(x));
    } else if constexpr (std::convertible_to<const T&, std::string_view>) {
        return std::string{std::string_view{x}};
    } else if constexpr (requires { { x.has_value() } -> std::convertible_to<bool>; *x; }) {
        return x.has_value() ? shown(*x) : std::string{"no value"};
    } else if constexpr (requires { { x.to_string() } -> std::convertible_to<std::string>; }) {
        return x.to_string();
    } else if constexpr (std::ranges::input_range<const T>) {
        std::string out;
        for (const auto& item : x) {
            out += (out.empty() ? "" : ", ") + shown(std::remove_cvref_t<decltype(item)>(item));
        }
        return "{" + out + "}";
    } else {
        return "another value";
    }
}

template <class T>
auto compare(testing::TestContext& t, std::string_view place, std::string_view expected, const T& x) -> void {
    if (const auto right = agrees(expected, x)) {
        t.expect(right.value_or(false), std::format("{}: the page says {}, the value is {}", place, expected, shown(x)));
    }
}

}  // namespace nimblecas::page_examples
