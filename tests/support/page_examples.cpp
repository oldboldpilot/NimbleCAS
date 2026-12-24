// Implementation of nimblecas.page_examples.
// @author Olumuyiwa Oluwasanmi

module nimblecas.page_examples;

import std;

namespace nimblecas::page_examples {

namespace {

auto number_in(std::string_view text) -> std::optional<double> {
    std::istringstream in{std::string{text}};
    in.imbue(std::locale::classic());
    double x = 0.0;
    return in >> x && in.eof() ? std::optional{x} : std::nullopt;
}

}  // namespace

auto trimmed(std::string_view text) -> std::string_view {
    const auto first = text.find_first_not_of(' ');
    return first == std::string_view::npos ? std::string_view{} : text.substr(first, text.find_last_not_of(' ') - first + 1);
}

auto parts_of(std::string_view text) -> std::optional<std::vector<std::string>> {
    text = trimmed(text);
    const bool enclosed = text.size() >= 2 && ((text.front() == '{' && text.back() == '}') || (text.front() == '[' && text.back() == ']'));
    if (!enclosed) {
        return std::nullopt;
    }
    std::vector<std::string> out;
    const std::string_view inside = trimmed(text.substr(1, text.size() - 2));
    std::string part;
    int depth = 0;
    bool quoted = false;
    for (const char c : inside) {
        quoted = c == '"' ? !quoted : quoted;
        depth += quoted ? 0 : std::string_view{"{[("}.contains(c) ? 1 : std::string_view{")]}"}.contains(c) ? -1 : 0;
        if (c == ',' && depth == 0 && !quoted) {
            out.emplace_back(trimmed(part));
            part.clear();
        } else {
            part += c;
        }
    }
    if (!inside.empty()) {
        out.emplace_back(trimmed(part));
    }
    return out;
}

auto rounds(std::string_view text, double x) -> std::optional<bool> {
    text = trimmed(text);
    if (const auto slash = text.find('/'); slash != std::string_view::npos) {
        const auto above = number_in(text.substr(0, slash));
        const auto below = number_in(text.substr(slash + 1));
        return above && below ? std::optional{std::abs(x - *above / *below) <= 1e-9 * std::abs(*above / *below)} : std::nullopt;
    }
    const auto value = number_in(text);
    if (!value) {
        return std::nullopt;
    }
    // Half a unit of the last digit, and a little for the rounding of the tie itself. A whole number stands for itself.
    const auto e = text.find('e');
    const std::string_view digits = text.substr(0, e);
    const auto point = digits.find('.');
    const int places = point == std::string_view::npos ? 0 : static_cast<int>(digits.size() - point) - 1;
    const double power = e == std::string_view::npos ? 0.0 : number_in(text.substr(e + 1)).value_or(0.0);
    const bool whole = point == std::string_view::npos && e == std::string_view::npos;
    return std::abs(x - *value) <= (whole ? 1e-9 * std::max(1.0, std::abs(*value)) : 0.500001 * std::pow(10.0, power - places));
}

auto same_text(std::string_view expected, std::string_view actual) -> bool {
    const auto plain = [](std::string_view text) {
        std::string out;
        std::ranges::copy_if(text, std::back_inserter(out), [](char c) { return c != ' '; });
        // A list may be written with braces or with brackets.
        std::ranges::replace(out, '[', '{');
        std::ranges::replace(out, ']', '}');
        return out;
    };
    expected = trimmed(expected);
    const bool quoted = expected.size() >= 2 && expected.front() == '"' && expected.back() == '"';
    return plain(quoted ? expected.substr(1, expected.size() - 2) : expected) == plain(actual);
}

}  // namespace nimblecas::page_examples
