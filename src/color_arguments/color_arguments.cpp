// Implementation of nimblecas.color_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.color_arguments;

import std;
import nimblecas.library;
import nimblecas.graphics;

namespace nimblecas {

auto Conversion<graphics::Color>::from(const Value& v) -> std::optional<graphics::Color> {
    if (const auto parts = Conversion<std::vector<std::uint8_t>>::from(v)) {
        if (parts->size() != 3 && parts->size() != 4) {
            return std::nullopt;
        }
        return graphics::Color{parts->at(0), parts->at(1), parts->at(2), parts->size() == 4 ? parts->at(3) : std::uint8_t{255}};
    }
    static const std::map<std::string, std::uint32_t, std::less<>> names{
        {"black", 0x000000},  {"white", 0xffffff},  {"red", 0xd62728},    {"green", 0x2ca02c},   {"blue", 0x1f77b4},   {"orange", 0xff7f0e},
        {"purple", 0x9467bd}, {"brown", 0x8c564b},  {"pink", 0xe377c2},   {"gray", 0x7f7f7f},    {"grey", 0x7f7f7f},   {"olive", 0xbcbd22},
        {"cyan", 0x17becf},   {"yellow", 0xf0c808}, {"magenta", 0xcc2a8b}, {"navy", 0x1b2a5c},   {"teal", 0x008080},   {"gold", 0xd4a017},
        {"silver", 0xc0c0c0}, {"lightblue", 0x9ecae9}, {"lightgray", 0xd3d3d3}, {"lightgrey", 0xd3d3d3}, {"darkred", 0x8b0000}, {"darkgreen", 0x006400}};
    const auto opaque = [](std::uint32_t rgb) {
        const auto part = [rgb](int shift) { return static_cast<std::uint8_t>((rgb >> shift) & 0xffU); };
        return graphics::Color{part(16), part(8), part(0), 255};
    };
    const auto text = Conversion<std::string>::from(v);
    if (!text) {
        return std::nullopt;
    }
    if (const auto found = names.find(*text); found != names.end()) {
        return opaque(found->second);
    }
    if (text->size() != 7 || text->front() != '#') {
        return std::nullopt;
    }
    std::uint32_t rgb = 0;
    for (const char c : *text | std::views::drop(1)) {
        constexpr std::string_view digits = "0123456789abcdef";
        const char low = c >= 'A' && c <= 'F' ? static_cast<char>(c - 'A' + 'a') : c;
        const auto digit = digits.find(low);
        if (digit == std::string_view::npos) {
            return std::nullopt;
        }
        rgb = rgb * 16U + static_cast<std::uint32_t>(digit);
    }
    return opaque(rgb);
}
auto Conversion<graphics::Color>::to(const graphics::Color& x) -> Value {
    return Conversion<std::vector<int>>::to({x.r, x.g, x.b, x.a});
}

}  // namespace nimblecas
