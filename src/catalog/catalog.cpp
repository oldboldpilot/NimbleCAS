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

}  // namespace nimblecas
