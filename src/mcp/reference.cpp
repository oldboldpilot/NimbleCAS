// The tools of nimblecas.mcp that say what the library has: areas, features, likeness and the reference pages.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mcp;

import std;
import nimblecas.catalog;
import nimblecas.library;

namespace nimblecas {

namespace {

constexpr std::size_t kShort = 3'000;   // characters of a page in an answer to a question
constexpr std::size_t kLong = 20'000;   // the same for a section that was asked for by name
constexpr std::size_t kPages = 6;       // whose sections are compared with a question
constexpr std::size_t kLongest = 20'000;  // characters of a text to compare

auto small(std::string_view text) -> std::string {
    return text | std::views::transform([](char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c + ('a' - 'A')) : c; }) |
           std::ranges::to<std::string>();
}
auto quoted_list(const auto& texts) -> std::string {
    std::string out;
    for (const auto& text : texts) {
        out += (out.empty() ? "" : ",") + json_string(text);
    }
    return "[" + out + "]";
}
auto listed(const auto& texts, std::string_view separator = ", ") -> std::string {
    std::string out;
    for (const auto& text : texts) {
        out += out.empty() ? "" : separator;
        out += text;
    }
    return out;
}
// At most `most` characters of the text, up to the end of a line or a word.
auto cut(std::string_view text, std::size_t most) -> std::string {
    if (text.size() <= most) {
        return std::string{text};
    }
    auto at = text.rfind('\n', most);
    if (at == std::string_view::npos || at < most / 2) {
        at = std::min(text.rfind(' ', most), most);
    }
    return std::string{text.substr(0, at)} + " ...";
}

// --- The pages ---------------------------------------------------------------------------------------------

struct Section {
    std::string title;  // the title of the page for what stands before the first heading
    std::size_t begin{0};
    std::size_t size{0};
};
struct Page {
    std::string name;
    std::string text;
    std::vector<Section> sections;

    [[nodiscard]] auto body(const Section& s) const -> std::string_view { return std::string_view{text}.substr(s.begin, s.size); }
};

// "fft" for docs/reference/fft.md, "guides/physics" for docs/guides/physics.md.
auto name_of(std::string_view path) -> std::string_view {
    path.remove_prefix(path.starts_with("docs/reference/") ? 15 : 5);
    path.remove_suffix(3);
    return path;
}

auto read(const ReferenceFile& file) -> Page {
    Page out{.name = std::string{name_of(file.path)}, .text = {}, .sections = {}};
    out.text.reserve(file.bytes.size());
    for (const unsigned char byte : file.bytes) {
        if (byte != '\r') {
            out.text += static_cast<char>(byte);
        }
    }
    out.sections.push_back({.title = out.name, .begin = 0, .size = 0});
    bool fenced = false;
    std::size_t begin = 0;
    for (const auto part : out.text | std::views::split('\n')) {
        const std::string_view line{part};
        fenced = fenced != line.starts_with("```");
        const std::size_t level = std::min(line.find_first_not_of('#'), line.size());
        if (!fenced && level >= 1 && level <= 4 && line.size() > level + 1 && line.at(level) == ' ') {
            if (level == 1) {
                out.sections.front().title = line.substr(2);
            } else {
                out.sections.back().size = begin - out.sections.back().begin;
                out.sections.push_back({.title = std::string{line.substr(level + 1)}, .begin = begin, .size = 0});
            }
        }
        begin += line.size() + 1;
    }
    out.sections.back().size = out.text.size() - out.sections.back().begin;
    return out;
}

auto file_of(std::string_view name) -> std::optional<ReferenceFile> {
    auto wanted = small(name);
    for (const std::string_view prefix : {"nimblecas://reference/", "nimblecas.", "docs/reference/", "docs/"}) {
        if (wanted.starts_with(prefix)) {
            wanted.erase(0, prefix.size());
        }
    }
    if (wanted.ends_with(".md")) {
        wanted.resize(wanted.size() - 3);
    }
    const auto files = reference_files();
    const auto found = std::ranges::find_if(files, [&](const ReferenceFile& f) { return small(name_of(f.path)) == wanted; });
    if (found != files.end()) {
        return *found;
    }
    // A module whose page has another name.
    return catalog_module(wanted).and_then([&](const CatalogModule& m) -> std::optional<ReferenceFile> {
        const auto own = std::ranges::find(files, m.reference, &ReferenceFile::path);
        return own == files.end() ? std::nullopt : std::optional{*own};
    });
}

// A part of a section that is kept or left out as a whole: a row of a table, a paragraph, a piece of code.
struct Block {
    std::string text;
    std::string head;  // for a row of a table, the two lines above its first row
};
auto blocks_of(std::string_view text) -> std::vector<Block> {
    std::vector<Block> out;
    std::string head;
    std::size_t rows = 0;
    bool fenced = false;
    bool open = false;  // a paragraph or a piece of code goes on
    for (const auto part : text | std::views::split('\n')) {
        const std::string line = std::string{std::string_view{part}} + "\n";
        const bool fence = line.starts_with("```");
        if (!fenced && line.starts_with('|')) {
            open = false;
            head = rows == 0 ? line : rows == 1 ? head + line : head;
            if (++rows > 2) {
                out.push_back({.text = line, .head = head});
            }
            continue;
        }
        rows = 0;
        if (line == "\n" && !fenced) {
            open = false;
            continue;
        }
        if (!open) {
            out.push_back({});
        }
        out.back().text += line;
        open = !(fence && fenced);
        fenced = fenced != fence;
    }
    return out;
}
// The parts of a section that answer the question, in their order, when all of it is too long.
auto condensed(std::string_view section, std::string_view question) -> std::string {
    if (section.size() <= kShort) {
        return std::string{section};
    }
    const auto blocks = blocks_of(section);
    std::vector<CatalogText> texts;
    std::ranges::transform(blocks, std::back_inserter(texts), [](const Block& b) { return CatalogText{.title = {}, .body = b.text}; });
    std::set<std::size_t> kept;
    std::size_t length = 0;
    for (const auto& match : catalog_rank_texts(question, texts)) {
        const auto& block = blocks.at(match.place);
        if (length + block.text.size() + block.head.size() <= kShort) {
            length += block.text.size() + (kept.contains(match.place) ? 0 : block.head.size() / 4);
            kept.insert(match.place);
        }
    }
    if (kept.empty()) {
        return cut(section, kShort);
    }
    std::string out;
    std::string head;
    std::size_t next = 0;
    for (const std::size_t place : kept) {
        const Block& block = blocks.at(place);
        const bool same_table = !block.head.empty() && block.head == head;
        out += place == next || same_table ? "" : "...\n";
        out += block.head.empty() ? "\n" : same_table ? "" : "\n" + block.head;
        out += block.text;
        head = block.head;
        next = place + 1;
    }
    return out + (next < blocks.size() ? "...\n" : "");
}

auto uri_of(const Page& page) -> std::string { return "nimblecas://reference/" + page.name; }

auto outline(const Page& page) -> CatalogAnswer {
    const auto titles = page.sections | std::views::drop(1) | std::views::transform(&Section::title) | std::ranges::to<std::vector>();
    const std::string text = page.text.size() <= kShort
                                 ? page.text
                                 : std::format("{}\n\nSections: {}\n\nNext: read_reference with topic \"{}\" and section, one of these or "
                                               "words; the resource {} is the whole page ({} characters).",
                                               cut(page.body(page.sections.front()), kShort / 2), listed(titles, " | "), page.name,
                                               uri_of(page), page.text.size());
    return {.text = text,
            .structured = std::format(R"({{"page":{},"uri":{},"sections":{}}})", json_string(page.name), json_string(uri_of(page)),
                                      quoted_list(titles))};
}

auto one_section(const Page& page, std::string_view wanted) -> CatalogAnswer {
    const auto same = [&](const Section& s) { return small(s.title) == small(wanted); };
    auto found = std::ranges::find_if(page.sections, same);
    const bool named = found != page.sections.end();
    if (!named) {
        std::vector<CatalogText> texts;
        std::ranges::transform(page.sections, std::back_inserter(texts), [&](const Section& s) { return CatalogText{.title = s.title, .body = page.body(s)}; });
        const auto ranked = catalog_rank_texts(wanted, texts);
        if (ranked.empty()) {
            return {.text = std::format("No section of {} answers {}. Its sections: {}.", page.name, cut(wanted, 200),
                                        listed(page.sections | std::views::transform(&Section::title), " | ")),
                    .structured = {},
                    .failed = true};
        }
        found = std::ranges::next(page.sections.begin(), static_cast<std::ptrdiff_t>(ranked.front().place));
    }
    const auto body = page.body(*found);
    return {.text = std::format("{} / {}\n\n{}\n\nNext: read_reference with topic \"{}\" for the other sections.", page.name, found->title,
                                named ? cut(body, kLong) : condensed(body, wanted), page.name),
            .structured = std::format(R"({{"page":{},"section":{},"uri":{}}})", json_string(page.name), json_string(found->title),
                                      json_string(uri_of(page)))};
}

// The section of all pages that answers a question. The search of the catalogue chooses the pages.
auto answering_section(std::string_view question) -> CatalogAnswer {
    std::vector<Page> pages;
    std::set<std::string_view> seen;
    for (const auto& [entry, score] : catalog_search(question, 40)) {
        const auto page = catalog_module(entry.module_name).transform([](const CatalogModule& m) { return m.reference; }).value_or("");
        if (seen.size() < kPages && seen.insert(page).second) {
            if (const auto file = file_of(page)) {
                pages.push_back(read(*file));
            }
        }
    }
    const std::size_t of_modules = pages.size();
    for (const auto& file : reference_files()) {
        if (file.path.starts_with("docs/guides/")) {
            pages.push_back(read(file));
        }
    }
    struct Place {
        std::size_t page;
        std::size_t section;
    };
    std::vector<Place> places;
    std::vector<std::string> titles;
    std::vector<std::string_view> bodies;
    for (std::size_t p = 0; p < pages.size(); ++p) {
        for (std::size_t s = 0; s < pages.at(p).sections.size(); ++s) {
            const Section& section = pages.at(p).sections.at(s);
            places.push_back({.page = p, .section = s});
            titles.push_back(section.title + " " + pages.at(p).name);
            bodies.push_back(pages.at(p).body(section));
        }
    }
    std::vector<CatalogText> texts;
    for (const auto& [title, body] : std::views::zip(titles, bodies)) {
        texts.push_back({.title = title, .body = body});
    }
    auto ranked = catalog_rank_texts(question, texts);
    // The page of a function that answers better comes first among sections that are alike; a guide is general.
    for (auto& match : ranked) {
        match.score /= 1.0 + 0.1 * static_cast<double>(std::min(places.at(match.place).page, of_modules));
    }
    std::ranges::stable_sort(ranked, std::ranges::greater{}, &CatalogTextMatch::score);
    if (ranked.empty() || of_modules == 0) {
        return {.text = "No page answers this. Use other words, or list_areas and list_features.", .structured = {}, .failed = true};
    }
    const auto title_of = [&](const CatalogTextMatch& m) -> const std::string& {
        const Place place = places.at(m.place);
        return pages.at(place.page).sections.at(place.section).title;
    };
    const Page& page = pages.at(places.at(ranked.front().place).page);
    std::vector<std::string> others;
    std::vector<std::string> objects;
    for (const auto& match : ranked | std::views::drop(1) | std::views::take(4)) {
        const Page& other = pages.at(places.at(match.place).page);
        others.push_back(std::format("{} / {}", other.name, title_of(match)));
        objects.push_back(std::format(R"({{"page":{},"section":{}}})", json_string(other.name), json_string(title_of(match))));
    }
    return {.text = std::format("{} / {}\n\n{}\n\nAlso: {}\nNext: read_reference with topic \"{}\" and section \"{}\" for all of it.", page.name,
                                title_of(ranked.front()), condensed(bodies.at(ranked.front().place), question), listed(others, " | "),
                                page.name, title_of(ranked.front())),
            .structured = std::format(R"({{"page":{},"section":{},"uri":{},"others":[{}]}})", json_string(page.name),
                                      json_string(title_of(ranked.front())), json_string(uri_of(page)), listed(objects, ","))};
}

// --- Features ----------------------------------------------------------------------------------------------

auto names_of(const CatalogFeature& f) -> std::vector<std::string_view> {
    std::vector<std::string_view> all;
    std::vector<std::string_view> own;  // without the members of classes
    for (const std::size_t place : f.declarations) {
        const auto name = catalog_entries()[place].name;
        if (!std::ranges::contains(all, name)) {
            all.push_back(name);
            if (!name.contains("::")) {
                own.push_back(name);
            }
        }
    }
    return own.empty() ? all : own;
}
auto feature_json(const CatalogFeature& f, const std::vector<std::string_view>& names) -> std::string {
    return std::format(R"({{"area":{},"module":{},"title":{},"everyday":{},"functions":{},"page":{},"section":{}}})", json_string(f.area),
                       json_string(f.module_name), json_string(f.title), json_string(f.everyday), quoted_list(names), json_string(f.reference),
                       json_string(f.anchor));
}
auto feature_text(const CatalogFeature& f, const std::vector<std::string_view>& names) -> std::string {
    return std::format("- {}{}\n  functions: {}\n", f.title.empty() ? "all of the module" : f.title,
                       f.everyday.empty() ? "" : std::format("\n  for: {}", f.everyday), listed(names));
}

auto module_features(const std::vector<CatalogFeature>& features) -> CatalogAnswer {
    const CatalogFeature& first = features.front();
    std::string text = std::format("{} ({}): {}\nlimits: {}\npage: {}  tests: {}\n\n", first.module_name, first.area, first.summary,
                                   first.limits.empty() ? "see the page" : first.limits, first.reference,
                                   first.tests.empty() ? "none" : first.tests);
    std::vector<std::string> objects;
    for (const auto& f : features) {
        const auto names = names_of(f);
        text += feature_text(f, names);
        objects.push_back(feature_json(f, names));
    }
    return {.text = std::format("{}\nNext: describe_function with \"{}.<function>\", or read_reference with topic \"{}\".", text,
                                first.module_name, first.module_name),
            .structured = std::format(R"({{"features":[{}]}})", listed(objects, ","))};
}
auto area_features(const std::vector<CatalogFeature>& features) -> CatalogAnswer {
    std::string text = std::format("{}\n\n", features.front().area);
    std::vector<std::string> objects;
    for (const auto& module : features | std::views::chunk_by([](const auto& a, const auto& b) { return a.module_name == b.module_name; })) {
        const CatalogFeature& first = *module.begin();
        std::vector<std::string_view> titles;
        for (const auto& f : module) {
            if (!f.title.empty()) {
                titles.push_back(f.title);
            }
        }
        text += std::format("{}: {}{}\n", first.module_name, cut(first.summary, 240), titles.empty() ? "" : std::format("\n  {}", cut(listed(titles, "; "), 300)));
        objects.push_back(std::format(R"({{"module":{},"summary":{},"features":{}}})", json_string(first.module_name),
                                      json_string(first.summary), quoted_list(titles)));
    }
    return {.text = text + "\nNext: list_features with the name of a module, for its functions.",
            .structured = std::format(R"({{"modules":[{}]}})", listed(objects, ","))};
}
auto providing_features(std::string_view question) -> CatalogAnswer {
    std::string text;
    std::vector<std::string> objects;
    for (const auto& p : catalog_providers(question)) {
        std::vector<std::string_view> names;
        for (const auto& entry : p.declarations) {
            if (!std::ranges::contains(names, entry.name)) {
                names.push_back(entry.name);
            }
        }
        text += std::format("{} ({}): {}\n{}", p.feature.module_name, p.feature.area, cut(p.feature.summary, 240), feature_text(p.feature, names));
        objects.push_back(feature_json(p.feature, names));
    }
    if (objects.empty()) {
        return {.text = std::format("There is no area or module {}, and no feature answers it. list_areas has the names.", cut(question, 200)),
                .structured = {},
                .failed = true};
    }
    return {.text = text + "\nNext: describe_function with \"module.function\", or list_features with the module.",
            .structured = std::format(R"({{"features":[{}]}})", listed(objects, ","))};
}

}  // namespace

auto areas_answer() -> CatalogAnswer {
    std::string text;
    std::vector<std::string> objects;
    for (const auto& area : catalog_areas()) {
        text += std::format("{}: {}\n", area.name, listed(area.modules));
        objects.push_back(std::format(R"({{"area":{},"modules":{}}})", json_string(area.name), quoted_list(area.modules)));
    }
    return {.text = text + "\nNext: list_features with the name of an area or of a module.",
            .structured = std::format(R"({{"areas":[{}]}})", listed(objects, ","))};
}

auto features_answer(std::string_view asked) -> CatalogAnswer {
    const auto features = catalog_features_of(asked);
    return features.empty()                                    ? providing_features(asked)
           : catalog_module(asked).has_value() ? module_features(features)
                                                               : area_features(features);
}

auto similar_answer(std::string_view text, std::size_t limit) -> CatalogAnswer {
    if (text.size() > kLongest) {
        return {.text = std::format("The text has {} characters; {} are the limit.", text.size(), kLongest), .structured = {}, .failed = true};
    }
    // A name that the library has already comes first; catalog_similar leaves it out.
    const auto dot = text.rfind('.');
    std::vector<CatalogLikeness> found;
    for (const auto& entry : catalog_lookup(dot == std::string_view::npos ? text : text.substr(dot + 1))) {
        if ((dot == std::string_view::npos || entry.module_name == text.substr(0, dot)) && found.size() < limit) {
            found.push_back({.entry = entry, .likeness = 1.0});
        }
    }
    std::ranges::copy(catalog_similar(text, limit - found.size()), std::back_inserter(found));
    std::string out;
    std::vector<std::string> objects;
    const auto add = [&](const CatalogEntry& e, std::string_view likeness) {
        out += std::format("{}{}{}.{}\n  {}\n{}", likeness, likeness.empty() ? "" : "  ", e.module_name, e.name, e.signature,
                           e.description.empty() ? "" : std::format("  {}\n", cut(e.description, 300)));
        objects.push_back(std::format(R"({{"likeness":{},"module":{},"name":{},"signature":{},"description":{}}})",
                                      likeness.empty() ? "null" : likeness, json_string(e.module_name), json_string(e.name),
                                      json_string(e.signature), json_string(e.description)));
    };
    std::string next = "Next: describe_function with \"module.function\".";
    for (const auto& [entry, likeness] : found) {
        add(entry, std::format("{:.2f}", likeness));
    }
    if (found.empty()) {
        out = "No declaration is like this one. The following answer its words:\n";
        for (const auto& [entry, score] : catalog_search(text, limit)) {
            add(entry, "");
        }
        if (objects.empty()) {
            return {.text = "Nothing in the library is like this.", .structured = R"({"similar":[]})"};
        }
    } else if (found.front().likeness >= kCatalogNear) {
        next = std::format("The first may do the same: read it before you write another. {}", next);
    }
    return {.text = out + "\n" + next, .structured = std::format(R"({{"similar":[{}]}})", listed(objects, ","))};
}

auto reference_answer(std::string_view topic, std::optional<std::string_view> section) -> CatalogAnswer {
    const auto file = file_of(topic);
    if (!file) {
        return answering_section(section ? std::format("{} {}", topic.substr(0, 1000), section->substr(0, 1000)) : std::string{topic.substr(0, 1000)});
    }
    const Page page = read(*file);
    return section ? one_section(page, *section) : outline(page);
}

auto reference_page(std::string_view name) -> std::optional<ReferencePage> {
    return file_of(name).transform([](const ReferenceFile& file) {
        Page page = read(file);
        return ReferencePage{.name = page.name, .title = page.sections.front().title, .text = std::move(page.text)};
    });
}

auto reference_page_names() -> std::vector<std::string_view> {
    return reference_files() | std::views::transform([](const ReferenceFile& f) { return name_of(f.path); }) | std::ranges::to<std::vector>();
}

}  // namespace nimblecas
