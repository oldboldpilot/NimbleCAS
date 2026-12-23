// The implementation of nimblecas.catalog.
// @author Olumuyiwa Oluwasanmi

module nimblecas.catalog;

import std;

namespace nimblecas {

namespace {

// The fields of a line, separated by tabs. Missing fields are empty.
template <std::size_t N>
auto fields(std::string_view line) -> std::array<std::string_view, N> {
    std::array<std::string_view, N> out{};
    for (auto&& [field, part] : std::views::zip(out, line | std::views::split('\t'))) {
        field = std::string_view{part};
    }
    return out;
}

struct Tables {
    std::vector<CatalogModule> modules;
    std::vector<CatalogEntry> entries;
};

auto build() -> Tables {
    Tables out;
    for (const std::string_view text : catalog_records()) {
        bool first = true;
        for (const auto line : text | std::views::split('\n')) {
            const auto [a, b, c] = fields<3>(std::string_view{line});
            if (first) {
                out.modules.push_back({.name = a, .reference = b, .summary = c});
            } else {
                out.entries.push_back(
                    {.module_name = out.modules.back().name, .name = a, .signature = b, .description = c});
            }
            first = false;
        }
    }
    std::ranges::stable_sort(out.modules, {}, &CatalogModule::name);
    std::ranges::stable_sort(out.entries, {}, &CatalogEntry::module_name);
    return out;
}
auto tables() -> const Tables& {
    static const Tables value = build();
    return value;
}

auto lower(std::string_view text) -> std::string {
    return text | std::views::transform([](char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c + 32) : c; }) |
           std::ranges::to<std::string>();
}
auto words_of(std::string_view query) -> std::vector<std::string> {
    std::vector<std::string> out;
    for (const auto part : lower(query) | std::views::chunk_by([](char a, char b) {
                               const auto space = [](char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; };
                               return space(a) == space(b);
                           })) {
        std::string word = part | std::ranges::to<std::string>();
        if (word.find_first_not_of(" \t\r\n") != std::string::npos) {
            out.push_back(std::move(word));
        }
    }
    return out;
}

// What one word contributes; 0 when it occurs nowhere.
auto weight(const CatalogEntry& entry, std::string_view summary, std::string_view word) -> int {
    const std::string name = lower(entry.name);
    const std::string_view last = std::string_view{name}.substr(name.rfind(':') + 1);  // npos + 1 is 0
    if (name == word || last == word) {
        return 100;
    }
    if (last.starts_with(word)) {
        return 40;
    }
    if (name.contains(word)) {
        return 20;
    }
    const std::string module_name = lower(entry.module_name);
    if (module_name.contains(word)) {
        return module_name == word ? 15 : 8;
    }
    if (lower(entry.description).contains(word)) {
        return 5;
    }
    if (lower(entry.signature).contains(word)) {
        return 3;
    }
    return lower(summary).contains(word) ? 1 : 0;
}

}  // namespace

auto catalog_modules() -> std::span<const CatalogModule> { return tables().modules; }
auto catalog_entries() -> std::span<const CatalogEntry> { return tables().entries; }

auto catalog_module(std::string_view name) -> std::optional<CatalogModule> {
    const auto range = std::ranges::equal_range(tables().modules, name, {}, &CatalogModule::name);
    return range.empty() ? std::nullopt : std::optional{range.front()};
}
auto catalog_of(std::string_view module_name) -> std::span<const CatalogEntry> {
    return std::ranges::equal_range(tables().entries, module_name, {}, &CatalogEntry::module_name);
}
auto catalog_lookup(std::string_view name) -> std::vector<CatalogEntry> {
    return tables().entries | std::views::filter([name](const auto& e) { return e.name == name; }) |
           std::ranges::to<std::vector>();
}

auto catalog_search(std::string_view query, std::size_t limit) -> std::vector<CatalogMatch> {
    const auto words = words_of(query);
    std::vector<CatalogMatch> out;
    if (words.empty()) {
        return out;
    }
    for (const auto& module_record : tables().modules) {
        for (const auto& entry : catalog_of(module_record.name)) {
            int score = 0;
            for (const auto& word : words) {
                const int one = weight(entry, module_record.summary, word);
                score = one == 0 ? 0 : score + one;
                if (one == 0) {
                    break;
                }
            }
            if (score > 0) {
                out.push_back({.entry = entry, .score = score});
            }
        }
    }
    std::ranges::stable_sort(out, std::ranges::greater{}, &CatalogMatch::score);
    out.resize(std::min(limit, out.size()), CatalogMatch{});
    return out;
}

}  // namespace nimblecas
