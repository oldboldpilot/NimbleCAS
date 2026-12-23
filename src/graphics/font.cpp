// Metrics of Helvetica and the stroke glyphs of the rasterizer.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graphics;

import std;
import nimblecas.core;

namespace nimblecas::graphics {

namespace {

// Advance widths of Helvetica, characters 32 to 126, from Adobe's font metrics.
constexpr std::array<std::uint16_t, 95> kWidths{
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556,
    556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667,
    611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667,
    667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500,
    222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584};

// Polylines of points, two digits each: x from 0, y with the baseline at 2, the x-height at 6 and
// the capital height at 8.
constexpr std::array<std::string_view, 95> kGlyphs{
    "", "0804 0202", "0806 2826", "1218 3238 0444 0646", "47381807163504 0413324344 2129",
    "0248 08181707 08 33424232 33", "4216172837260413223244", "0806", "28161422", "08262402",
    "2428 0547 0745", "2327 0545", "0301 0302", "0545", "0203 0302", "0248",
    "123243473818070312", "152822 0242", "07183847460242", "0718384746352415 354443321203",
    "32380444", "480805354443321203", "4738180703123243443505", "084812",
    "15060718384746351504031232434435", "4535150607183847321203", "0506 0203", "0506 0301",
    "470543", "0646 0444", "074503", "0718384746252423 2222",
    "4232120103070828484644241416273634",
    "022842 1434", "02083847463505 35443302 0233", "4738180703123243", "02082847432202",
    "48080242 0535", "480802 0535", "47381807031232434525", "0802 4842 0545", "0802",
    "3833221203", "0802 4804 1542", "080242", "0208254842", "02084248", "123243473818070312",
    "02083847463505", "123243473818070312 2441", "02083847463505 2542", "473818070615354443321203",
    "0848 2822", "080312324348", "082248", "0812254248", "0842 4802", "082548 2522", "08480242",
    "28080222 0828", "0842", "08282202 2202", "062846", "0141", "0826",
    "4642 4536160503123243", "0802 0516364543321203", "4536160503123243", "4842 4536160503123243",
    "04444536160503123242", "38281712 0636", "4641301001 4536160503123243", "0802 0516364542",
    "0602 0808", "2621100001 2828", "0802 3604 1432", "0802", "0602 0516262522 2536464542",
    "0602 0516364542", "123243453616050312", "0600 0516364543321203", "4640 4536160503123243",
    "0602 04163645", "451605143443321203", "18133242 0636", "0603123243 4642", "062246",
    "0612254246", "0642 4602", "0622 4620 2210", "06460242", "38272615242332", "0901",
    "18272635242312", "0415355445"};

struct Extra {
    char32_t code;
    std::string_view strokes;
};
// The Greek letters and signs that labels of mathematics and physics use.
constexpr std::array<Extra, 28> kExtra{{
    {U'\u00B0', "172838372617"}, {U'\u00B1', "2428 0646 0242"}, {U'\u00B2', "07182837261323"},
    {U'\u00B5', "0600 0413324346"}, {U'\u00D7', "0347 0743"}, {U'\u0393', "020848"},
    {U'\u0394', "02284202"}, {U'\u03A3', "48082502 0242"}, {U'\u03A6', "2822 173746443313040617"},
    {U'\u03A9', "0212130416071838474634333242"}, {U'\u03B1', "46332212030516263342"},
    {U'\u03B2', "00071828373625 253433221203"}, {U'\u03B3', "061623 4623 2320"},
    {U'\u03B4', "3818073445341203051636"}, {U'\u03B5', "46160504 2504031242"},
    {U'\u03B8', "123243473818070312 0545"}, {U'\u03BB', "081842 2502"},
    {U'\u03BC', "0600 0413324346 4342"}, {U'\u03BD', "06224546"}, {U'\u03C0', "0646 1612 3632"},
    {U'\u03C1', "000516364544331304"}, {U'\u03C3', "4616050312324345 36"}, {U'\u03C4', "0646 262332"},
    {U'\u03C6', "1605031232434536 2720"}, {U'\u03C7', "0640 0046"}, {U'\u03C9', "16050312223324 2432434536"},
    {U'\u2212', "0545"}, {U'\u2192', "0545 2745 4523"}}};

constexpr std::string_view kUnknown = "0248 4808 0802 4248 0208";

// The plain letter under an accented Latin-1 letter, whose width it shares.
constexpr std::string_view kBase = "AAAAAAACEEEEIIIIDNOOOOOxOUUUUYPsaaaaaaaceeeeiiiionooooo+ouuuuypy";

}  // namespace

auto advance_width(char32_t c) -> double {
    if (c >= 32 && c < 127) {
        return kWidths.at(static_cast<std::size_t>(c - 32));
    }
    if (c >= 0xC0 && c <= 0xFF) {
        return advance_width(static_cast<char32_t>(kBase.at(static_cast<std::size_t>(c - 0xC0))));
    }
    return c >= 0x2E80 ? 1000.0 : 556.0;
}

auto glyph_strokes(char32_t c) -> std::string_view {
    if (c >= 32 && c < 127) {
        return kGlyphs.at(static_cast<std::size_t>(c - 32));
    }
    if (c == 0xA0) {
        return {};
    }
    if (c >= 0xC0 && c <= 0xFF) {
        return glyph_strokes(static_cast<char32_t>(kBase.at(static_cast<std::size_t>(c - 0xC0))));
    }
    const auto found = std::ranges::find(kExtra, c, &Extra::code);
    return found == kExtra.end() ? kUnknown : found->strokes;
}

auto decode_text(std::string_view text) -> std::u32string {
    std::u32string out;
    std::size_t i = 0;
    const auto byte = [&](std::size_t k) { return static_cast<unsigned>(static_cast<unsigned char>(text[k])); };
    while (i < text.size()) {
        const unsigned lead = byte(i);
        const std::size_t length = lead < 0x80 ? 1 : lead >= 0xC2 && lead < 0xE0 ? 2
                                   : lead >= 0xE0 && lead < 0xF0 ? 3 : lead >= 0xF0 && lead < 0xF5 ? 4 : 0;
        char32_t code = 0xFFFD;
        std::size_t used = 1;
        if (length == 1) {
            code = lead;
        } else if (length > 1 && text.size() - i >= length) {
            char32_t value = lead & (0x7FU >> length);
            bool good = true;
            for (std::size_t k = 1; k < length; ++k) {
                const unsigned next = byte(i + k);
                good = good && (next & 0xC0U) == 0x80U;
                value = (value << 6U) | (next & 0x3FU);
            }
            const char32_t least = length == 2 ? 0x80 : length == 3 ? 0x800 : 0x10000;
            if (good && value >= least && value <= 0x10FFFF && (value < 0xD800 || value > 0xDFFF)) {
                code = value;
                used = length;
            }
        }
        const bool control = code < 0x20 || (code >= 0x7F && code < 0xA0);
        out.push_back(control || code == 0xFFFE || code == 0xFFFF ? U'\uFFFD' : code);
        i += used;
    }
    return out;
}

auto encode_utf8(std::u32string_view text) -> std::string {
    std::string out;
    const auto put = [&out](unsigned v) { out.push_back(static_cast<char>(static_cast<unsigned char>(v))); };
    for (const char32_t c : text) {
        const auto v = static_cast<unsigned>(c);
        if (v < 0x80) {
            put(v);
        } else if (v < 0x800) {
            put(0xC0U | (v >> 6U));
            put(0x80U | (v & 0x3FU));
        } else if (v < 0x10000) {
            put(0xE0U | (v >> 12U));
            put(0x80U | ((v >> 6U) & 0x3FU));
            put(0x80U | (v & 0x3FU));
        } else {
            put(0xF0U | (v >> 18U));
            put(0x80U | ((v >> 12U) & 0x3FU));
            put(0x80U | ((v >> 6U) & 0x3FU));
            put(0x80U | (v & 0x3FU));
        }
    }
    return out;
}

auto text_width(std::string_view text, double size) -> double {
    double total = 0.0;
    for (const char32_t c : decode_text(text)) {
        total += advance_width(c);
    }
    return total * size / 1000.0;
}

auto fit_text(std::string_view text, double size, double room) -> std::string {
    if (text_width(text, size) <= room) {
        return std::string{text};
    }
    const std::u32string all = decode_text(text);
    const double dots = text_width("...", size);
    double used = dots;
    std::u32string kept;
    for (const char32_t c : all) {
        used += advance_width(c) * size / 1000.0;
        if (used > room) {
            break;
        }
        kept.push_back(c);
    }
    return dots > room ? std::string{} : encode_utf8(kept) + "...";
}

auto text_bounds(const Text& text) -> Rect {
    const double width = text_width(text.text, text.size);
    const double shift = text.anchor == Anchor::start ? 0.0 : text.anchor == Anchor::middle ? width / 2.0 : width;
    const double turn = -text.angle * std::numbers::pi / 180.0;
    const double cosine = std::cos(turn);
    const double sine = std::sin(turn);
    double left = text.at.x;
    double top = text.at.y;
    double right = text.at.x;
    double bottom = text.at.y;
    bool first = true;
    for (const double u : {-shift, width - shift}) {
        for (const double v : {-0.75 * text.size, 0.25 * text.size}) {
            const double x = text.at.x + u * cosine - v * sine;
            const double y = text.at.y + u * sine + v * cosine;
            left = first ? x : std::min(left, x);
            right = first ? x : std::max(right, x);
            top = first ? y : std::min(top, y);
            bottom = first ? y : std::max(bottom, y);
            first = false;
        }
    }
    return {left, top, right - left, bottom - top};
}

}  // namespace nimblecas::graphics
