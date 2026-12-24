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

auto build() -> CatalogTables {
    std::vector<std::string_view> records{std::from_range, catalog_records()};
    std::ranges::sort(records, {}, [](std::string_view record) { return record.substr(0, record.find('\t')); });
    CatalogTables out;
    for (const std::string_view text : records) {
        CatalogFeature feature;
        const std::size_t first_feature = out.features.size();
        bool first = true;
        for (const auto part : text | std::views::split('\n')) {
            const std::string_view line{part};
            if (first) {
                const auto [name, page, summary, area, tests, limits, words] = fields<7>(line);
                out.modules.push_back({.name = name, .reference = page, .summary = summary});
                out.starts.push_back(out.entries.size());
                out.page_words.push_back(words);
                feature = {.area = area, .module_name = name, .title = {}, .summary = summary, .reference = page, .anchor = {},
                           .limits = limits, .tests = tests, .everyday = {}, .declarations = {}};
                first = false;
            } else if (line.starts_with('\t')) {
                const auto [none, title, anchor, everyday] = fields<4>(line);
                feature.title = title;
                feature.anchor = anchor;
                feature.everyday = everyday;
                out.features.push_back(feature);
            } else {
                const auto [name, signature, description, number, words] = fields<5>(line);
                const std::size_t at = first_feature + (number.empty() ? 0 : static_cast<std::size_t>(number.front() - '!'));
                out.features.at(at).declarations.push_back(out.entries.size());
                out.feature_of.push_back(at);
                out.entries.push_back({.module_name = out.modules.back().name, .name = name, .signature = signature, .description = description});
                out.line_words.push_back(words);
            }
        }
    }
    out.starts.push_back(out.entries.size());
    return out;
}

}  // namespace

auto catalog_tables() -> const CatalogTables& {
    static const CatalogTables value = build();
    return value;
}

auto catalog_modules() -> std::span<const CatalogModule> { return catalog_tables().modules; }
auto catalog_entries() -> std::span<const CatalogEntry> { return catalog_tables().entries; }

auto catalog_module(std::string_view name) -> std::optional<CatalogModule> {
    const auto range = std::ranges::equal_range(catalog_tables().modules, name, {}, &CatalogModule::name);
    return range.empty() ? std::nullopt : std::optional{range.front()};
}
auto catalog_of(std::string_view module_name) -> std::span<const CatalogEntry> {
    return std::ranges::equal_range(catalog_tables().entries, module_name, {}, &CatalogEntry::module_name);
}
auto catalog_lookup(std::string_view name) -> std::vector<CatalogEntry> {
    return catalog_tables().entries | std::views::filter([name](const auto& e) { return e.name == name; }) |
           std::ranges::to<std::vector>();
}

}  // namespace nimblecas
