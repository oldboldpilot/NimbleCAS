// @author Olumuyiwa Oluwasanmi

module nimblecas.render_checks;

import std;

namespace nimblecas::checks {

namespace {

auto byte_at(std::string_view s, std::size_t i) -> std::uint32_t {
    return static_cast<unsigned char>(s.at(i));
}
auto big_endian(std::string_view s, std::size_t at) -> std::uint32_t {
    std::uint32_t v = 0;
    for (const char c : s.substr(at, 4)) {
        v = (v << 8U) | static_cast<unsigned char>(c);
    }
    return v;
}

auto crc(std::string_view bytes) -> std::uint32_t {
    std::uint32_t c = 0xFFFFFFFFU;
    for (const char b : bytes) {
        c ^= static_cast<unsigned char>(b);
        for (int k = 0; k < 8; ++k) {
            c = (c >> 1U) ^ (0xEDB88320U & (0U - (c & 1U)));
        }
    }
    return ~c;
}

struct Bits {
    std::string_view data;
    std::size_t position{0};  // in bits
    bool short_of_data{false};

    auto bit() -> std::uint32_t {
        if (position / 8 >= data.size()) {
            short_of_data = true;
            return 0;
        }
        const std::uint32_t out = (byte_at(data, position / 8) >> (position % 8)) & 1U;
        ++position;
        return out;
    }
    auto number(int count) -> std::uint32_t {
        std::uint32_t v = 0;
        for (int i = 0; i < count; ++i) {
            v |= bit() << i;
        }
        return v;
    }
    // Codes are read most significant bit first.
    auto code(int count) -> std::uint32_t {
        std::uint32_t v = 0;
        for (int i = 0; i < count; ++i) {
            v = (v << 1U) | bit();
        }
        return v;
    }
};

auto fixed_symbol(Bits& in) -> std::uint32_t {
    std::uint32_t c = in.code(7);
    if (c <= 0x17) {
        return 256 + c;
    }
    c = (c << 1U) | in.bit();
    if (c >= 0x30 && c <= 0xBF) {
        return c - 0x30;
    }
    if (c >= 0xC0 && c <= 0xC7) {
        return 280 + c - 0xC0;
    }
    return 144 + ((c << 1U) | in.bit()) - 0x190;
}

}  // namespace

auto inflate(std::string_view stream) -> std::optional<std::string> {
    if (stream.size() < 6 || (byte_at(stream, 0) & 0x0FU) != 8 ||
        (byte_at(stream, 0) * 256 + byte_at(stream, 1)) % 31 != 0) {
        return std::nullopt;
    }
    Bits in{stream.substr(2, stream.size() - 6)};
    std::string out;
    bool last = false;
    while (!last) {
        last = in.bit() != 0;
        const std::uint32_t type = in.number(2);
        if (type == 0) {
            in.position = (in.position + 7) / 8 * 8;
            const std::uint32_t length = in.number(16);
            if ((in.number(16) ^ 0xFFFFU) != length) {
                return std::nullopt;
            }
            for (std::uint32_t i = 0; i < length; ++i) {
                out.push_back(static_cast<char>(in.number(8)));
            }
        } else if (type == 1) {
            for (;;) {
                const std::uint32_t symbol = fixed_symbol(in);
                if (in.short_of_data || symbol > 285) {
                    return std::nullopt;
                }
                if (symbol == 256) {
                    break;
                }
                if (symbol < 256) {
                    out.push_back(static_cast<char>(symbol));
                    continue;
                }
                const std::uint32_t l = symbol - 257;
                std::uint32_t length = 3;
                for (std::uint32_t k = 0; k < l && k < 28; ++k) {
                    length += 1U << (k < 4 ? 0 : (k - 4) / 4);
                }
                if (symbol == 285) {
                    length = 258;
                } else {
                    length += in.number(l < 4 ? 0 : static_cast<int>((l - 4) / 4));
                }
                const std::uint32_t d = in.code(5);
                if (d > 29) {
                    return std::nullopt;
                }
                std::uint32_t distance = 1;
                for (std::uint32_t k = 0; k < d; ++k) {
                    distance += 1U << (k < 2 ? 0 : (k - 2) / 2);
                }
                distance += in.number(d < 2 ? 0 : static_cast<int>((d - 2) / 2));
                if (distance > out.size()) {
                    return std::nullopt;
                }
                for (std::uint32_t i = 0; i < length; ++i) {
                    out.push_back(out.at(out.size() - distance));
                }
            }
        } else {
            return std::nullopt;
        }
        if (in.short_of_data) {
            return std::nullopt;
        }
    }
    std::uint32_t a = 1;
    std::uint32_t b = 0;
    for (const char c : out) {
        a = (a + static_cast<unsigned char>(c)) % 65521U;
        b = (b + a) % 65521U;
    }
    return big_endian(stream, stream.size() - 4) == ((b << 16U) | a) ? std::optional{out} : std::nullopt;
}

auto png_problem(std::string_view bytes) -> Problem {
    if (!bytes.starts_with("\x89PNG\r\n\x1a\n")) {
        return "no PNG signature";
    }
    std::size_t at = 8;
    std::uint32_t width = 0;
    std::uint32_t height = 0;
    std::size_t step = 0;
    std::string data;
    bool ended = false;
    while (at + 12 <= bytes.size() && !ended) {
        const std::uint32_t length = big_endian(bytes, at);
        if (bytes.size() - at - 12 < length) {
            return "a chunk runs past the end";
        }
        const std::string_view body = bytes.substr(at + 4, 4 + length);
        if (crc(body) != big_endian(bytes, at + 8 + length)) {
            return "a wrong CRC";
        }
        const std::string_view type = body.substr(0, 4);
        if (type == "IHDR") {
            width = big_endian(body, 4);
            height = big_endian(body, 8);
            step = byte_at(body, 13) == 6 ? 4 : 3;
        } else if (type == "IDAT") {
            data += body.substr(4);
        }
        ended = type == "IEND";
        at += 12 + length;
    }
    if (!ended || at != bytes.size() || width == 0 || height == 0) {
        return "a missing or misplaced chunk";
    }
    const auto raw = inflate(data);
    if (!raw) {
        return "the data does not inflate, or its Adler sum is wrong";
    }
    if (raw->size() != static_cast<std::size_t>(height) * (1 + width * step)) {
        return std::format("{} bytes for {}x{}", raw->size(), width, height);
    }
    for (std::size_t y = 0; y < height; ++y) {
        if (byte_at(*raw, y * (1 + width * step)) > 4) {
            return "an unknown filter";
        }
    }
    return std::nullopt;
}

auto xml_problem(std::string_view text) -> Problem {
    for (std::size_t i = 0; i < text.size();) {
        const std::uint32_t lead = byte_at(text, i);
        const std::size_t length = lead < 0x80 ? 1 : lead >= 0xC2 && lead < 0xE0 ? 2 : lead >= 0xE0 && lead < 0xF0 ? 3
                                   : lead >= 0xF0 && lead < 0xF5 ? 4 : 0;
        if (length == 0 || text.size() - i < length) {
            return "not UTF-8";
        }
        for (std::size_t k = 1; k < length; ++k) {
            if ((byte_at(text, i + k) & 0xC0U) != 0x80U) {
                return "not UTF-8";
            }
        }
        if (lead < 0x20 && lead != '\n' && lead != '\t') {
            return std::format("control character {}", lead);
        }
        i += length;
    }
    const auto entities_problem = [](std::string_view s) -> Problem {
        for (auto at = s.find('&'); at != std::string_view::npos; at = s.find('&', at + 1)) {
            const std::string_view rest = s.substr(at);
            if (!(rest.starts_with("&amp;") || rest.starts_with("&lt;") || rest.starts_with("&gt;") ||
                  rest.starts_with("&quot;") || rest.starts_with("&#39;") || rest.starts_with("&apos;"))) {
                return "a bare ampersand";
            }
        }
        return std::nullopt;
    };
    std::vector<std::string_view> open;
    std::size_t roots = 0;
    std::size_t at = 0;
    while (at < text.size()) {
        const auto next = text.find('<', at);
        const std::string_view between = text.substr(at, next == std::string_view::npos ? std::string_view::npos
                                                                                       : next - at);
        if (between.contains('>')) {
            return "a bare >";
        }
        if (open.empty() && between.find_first_not_of(" \n\t") != std::string_view::npos) {
            return "text outside the root";
        }
        if (const auto bad = entities_problem(between)) {
            return bad;
        }
        if (next == std::string_view::npos) {
            break;
        }
        std::size_t end = next + 1;
        bool quoted = false;
        while (end < text.size() && (quoted || text.at(end) != '>')) {
            if (text.at(end) == '"') {
                quoted = !quoted;
            } else if (text.at(end) == '<') {
                return "< inside a tag";
            }
            ++end;
        }
        if (end >= text.size()) {
            return "an unclosed tag";
        }
        std::string_view tag = text.substr(next + 1, end - next - 1);
        at = end + 1;
        if (tag.starts_with('/')) {
            if (open.empty() || open.back() != tag.substr(1)) {
                return "a wrong closing tag " + std::string{tag};
            }
            open.pop_back();
            continue;
        }
        const bool empty = tag.ends_with('/');
        if (empty) {
            tag.remove_suffix(1);
        }
        const std::string_view name = tag.substr(0, tag.find(' '));
        if (name.empty()) {
            return "a tag without a name";
        }
        std::string_view rest = tag.substr(name.size());
        std::set<std::string_view> seen;
        while (rest.find_first_not_of(' ') != std::string_view::npos) {
            rest.remove_prefix(rest.find_first_not_of(' '));
            const auto equals = rest.find("=\"");
            const auto close = equals == std::string_view::npos ? equals : rest.find('"', equals + 2);
            if (close == std::string_view::npos || !seen.insert(rest.substr(0, equals)).second) {
                return "a bad attribute in " + std::string{name};
            }
            if (const auto bad = entities_problem(rest.substr(equals + 2, close - equals - 2))) {
                return bad;
            }
            rest.remove_prefix(close + 1);
        }
        if (open.empty()) {
            ++roots;
        }
        if (!empty) {
            open.push_back(name);
        }
    }
    return open.empty() && roots == 1 ? Problem{} : Problem{"the elements do not form one tree"};
}

auto pdf_problem(std::string_view bytes) -> Problem {
    const auto number_at = [&](std::size_t at) {
        std::size_t v = 0;
        while (at < bytes.size() && bytes.at(at) >= '0' && bytes.at(at) <= '9') {
            v = v * 10 + static_cast<std::size_t>(bytes.at(at++) - '0');
        }
        return v;
    };
    if (!bytes.starts_with("%PDF-1.") || !bytes.ends_with("%%EOF\n")) {
        return "no header or no end marker";
    }
    const auto start = bytes.rfind("startxref\n");
    if (start == std::string_view::npos) {
        return "no startxref";
    }
    const std::size_t table = number_at(start + 10);
    if (table >= bytes.size() || !bytes.substr(table).starts_with("xref\n0 ")) {
        return "startxref does not point at the table";
    }
    const std::size_t count = number_at(table + 7);
    std::size_t line = bytes.find('\n', table + 7) + 1;
    for (std::size_t n = 1; n < count; ++n) {
        line += 20;
        const std::size_t offset = number_at(line);
        const std::string expected = std::format("{} 0 obj\n", n);
        if (offset >= bytes.size() || !bytes.substr(offset).starts_with(expected)) {
            return std::format("the offset of object {} is wrong", n);
        }
    }
    for (auto at = bytes.find("/Length "); at != std::string_view::npos; at = bytes.find("/Length ", at + 1)) {
        const std::size_t length = number_at(at + 8);
        const auto data = bytes.find("stream\n", at);
        if (data == std::string_view::npos || bytes.size() - data - 7 < length ||
            !bytes.substr(data + 7 + length).starts_with("\nendstream")) {
            return "a stream of the wrong length";
        }
        if (!inflate(bytes.substr(data + 7, length))) {
            return "a stream that does not inflate";
        }
    }
    return std::nullopt;
}

auto tikz_problem(std::string_view text) -> Problem {
    if (!text.starts_with("\\begin{tikzpicture}") || !text.ends_with("\\end{tikzpicture}\n")) {
        return "not one tikzpicture";
    }
    int depth = 0;
    bool escaped = false;
    for (const char c : text) {
        if (!escaped && c == '{') {
            ++depth;
        } else if (!escaped && c == '}') {
            --depth;
        }
        if (depth < 0) {
            return "a brace closes nothing";
        }
        escaped = !escaped && c == '\\';
    }
    return depth == 0 ? Problem{} : Problem{"unbalanced braces"};
}

namespace {

// The rows of a picture without their filters (PNG specification, section 9).
auto unfiltered(std::string_view data, std::size_t width, std::size_t height, std::size_t step) -> std::optional<std::string> {
    const std::size_t length = width * step;
    if (data.size() != (length + 1) * height) {
        return std::nullopt;
    }
    std::string out;
    for (std::size_t y = 0; y < height; ++y) {
        const std::string_view row = data.substr(y * (length + 1), length + 1);
        const int kind = static_cast<unsigned char>(row.front());
        const std::size_t start = out.size();
        const auto known = [&](bool there, std::size_t at) { return there ? static_cast<int>(static_cast<unsigned char>(out.at(at))) : 0; };
        for (std::size_t i = 0; i < length; ++i) {
            const int left = known(i >= step, start + i - step);
            const int above = known(y > 0, start + i - length);
            const int corner = known(i >= step && y > 0, start + i - length - step);
            const int guess = left + above - corner;
            const int a = std::abs(guess - left);
            const int b = std::abs(guess - above);
            const int c = std::abs(guess - corner);
            const int paeth = a <= b && a <= c ? left : b <= c ? above : corner;
            const int base = kind == 0 ? 0 : kind == 1 ? left : kind == 2 ? above : kind == 3 ? (left + above) / 2 : paeth;
            out.push_back(static_cast<char>(static_cast<unsigned char>((static_cast<unsigned char>(row.at(i + 1)) + base) & 0xFF)));
        }
        if (kind > 4) {
            return std::nullopt;
        }
    }
    return out;
}

}  // namespace

auto apng_frames(std::string_view bytes) -> std::optional<Played> {
    if (png_problem(bytes)) {
        return std::nullopt;  // the first picture alone must be a sound PNG
    }
    Played out;
    std::uint32_t announced = 0;
    std::uint32_t sequence = 0;
    std::size_t step = 3;
    Shown page;
    struct Control {
        std::uint32_t width, height, x, y;
        double seconds;
        bool over;
    };
    std::optional<Control> control;
    for (std::size_t at = 8; at + 12 <= bytes.size();) {
        const std::uint32_t length = big_endian(bytes, at);
        const std::string_view type = bytes.substr(at + 4, 4);
        const std::string_view body = bytes.substr(at + 8, length);
        at += length + 12;
        if (type == "IHDR") {
            page = {big_endian(body, 0), big_endian(body, 4), {}, 0.0};
            step = body.at(9) == 6 ? 4 : 3;
            page.pixels.assign(std::size_t{4} * page.width * page.height, '\0');
        } else if (type == "acTL") {
            announced = big_endian(body, 0);
            out.rounds = big_endian(body, 4);
        } else if (type == "fcTL") {
            if (body.size() != 26) {
                return std::nullopt;
            }
            const std::uint32_t parts = big_endian(body, 20) >> 16U;
            const std::uint32_t whole = big_endian(body, 20) & 0xFFFFU;
            if (big_endian(body, 0) != sequence++ || body.at(24) != 0) {
                return std::nullopt;
            }
            control = Control{big_endian(body, 4), big_endian(body, 8), big_endian(body, 12), big_endian(body, 16), static_cast<double>(parts) / (whole == 0 ? 100.0 : whole), body.at(25) == 1};
            if (control->width == 0 || control->height == 0 || control->x + control->width > page.width || control->y + control->height > page.height || control->over) {
                return std::nullopt;
            }
        } else if (type == "IDAT" || type == "fdAT") {
            const bool later = type == "fdAT";
            if (!control || (later && big_endian(body, 0) != sequence++)) {
                return std::nullopt;
            }
            const auto rows = inflate(body.substr(later ? 4 : 0)).and_then([&](const std::string& raw) { return unfiltered(raw, control->width, control->height, step); });
            if (!rows) {
                return std::nullopt;
            }
            for (std::size_t i = 0; i < rows->size() / step; ++i) {
                const std::size_t x = control->x + i % control->width;
                const std::size_t y = control->y + i / control->width;
                const std::size_t to = 4 * (y * page.width + x);
                for (std::size_t c = 0; c < 4; ++c) {
                    page.pixels.at(to + c) = c < step ? rows->at(i * step + c) : '\xFF';
                }
            }
            page.seconds = control->seconds;
            out.frames.push_back(page);
            control.reset();
        }
    }
    return out.frames.size() == announced && announced > 0 ? std::optional{std::move(out)} : std::nullopt;
}

auto golden_problem(const std::string& directory, const std::string& name, std::string_view bytes) -> Problem {
    const std::filesystem::path path = std::filesystem::path{directory} / name;
// The MSVC library marks std::getenv deprecated in favour of a function no other platform has.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
    const bool update = static_cast<bool>(std::getenv("NIMBLECAS_GOLDEN_UPDATE"));
#pragma clang diagnostic pop
    if (update) {
        std::ofstream(path, std::ios::binary) << bytes;
    }
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        return name + " is missing; run with NIMBLECAS_GOLDEN_UPDATE=1 and review it";
    }
    const std::string stored{std::istreambuf_iterator<char>{in}, std::istreambuf_iterator<char>{}};
    if (stored == bytes) {
        return std::nullopt;
    }
    const auto where = std::ranges::mismatch(stored, bytes).in1 - stored.begin();
    return std::format("{} differs at byte {} ({} bytes stored, {} made)", name, where, stored.size(), bytes.size());
}

}  // namespace nimblecas::checks
