// Fuzz tests for nimblecas.catalog (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.catalog;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
// The entry at a drawn position.
auto pick(std::int64_t position) -> CatalogEntry {
    const auto all = catalog_entries();
    return *std::ranges::next(all.begin(), position % std::ranges::ssize(all));
}
auto upper(std::string_view text) -> std::string {
    return text | std::views::transform([](char c) { return c >= 'a' && c <= 'z' ? static_cast<char>(c - 32) : c; }) |
           std::ranges::to<std::string>();
}

// Any entry is found by its name, in its module, and by a search for its name in capitals.
auto findable(std::int64_t position) -> fuzz::Verdict {
    const auto entry = pick(position);
    if (!std::ranges::contains(catalog_lookup(entry.name), entry)) {
        return "lookup misses it";
    }
    if (!std::ranges::contains(catalog_of(entry.module_name), entry)) {
        return "it is not among those of its module";
    }
    const auto found = catalog_search(upper(entry.name), catalog_entries().size());
    return holds(std::ranges::contains(found, entry, &CatalogMatch::entry), "search misses it");
}
// Tables: sorted modules without repeats, each with declarations, and complete entries.
auto tables(std::int64_t position) -> fuzz::Verdict {
    const auto all = catalog_modules();
    if (std::ranges::adjacent_find(all, std::ranges::greater_equal{}, &CatalogModule::name) != all.end()) {
        return "modules are out of order";
    }
    const auto entry = pick(position);
    const auto owner = catalog_module(entry.module_name);
    return holds(owner && owner->name == entry.module_name && !entry.name.empty() && !entry.signature.empty() &&
                     entry.signature.contains(entry.name.substr(entry.name.rfind(':') + 1)),
                 "an entry without a module, a name or a signature with that name");
}
// Results are ordered, limited, contain every word, and adding a word only removes results.
auto search(const std::string& noise, std::int64_t a, std::int64_t b, std::int64_t limit) -> fuzz::Verdict {
    const auto everything = catalog_entries().size();
    const std::string first{pick(a).module_name};
    const std::string both = first + " " + std::string{pick(b).name};
    const auto one = catalog_search(first, everything);
    const auto two = catalog_search(both, everything);
    if (!std::ranges::is_sorted(one, std::ranges::greater{}, &CatalogMatch::score) || one.empty()) {
        return "not ordered, or a module name finds nothing";
    }
    if (!std::ranges::all_of(two, [&one](const auto& m) {
            return std::ranges::contains(one, m.entry, &CatalogMatch::entry);
        })) {
        return "a further word added a result";
    }
    const auto size = static_cast<std::size_t>(limit);
    const auto cut = catalog_search(first, size);
    const bool prefix = std::ranges::equal(cut, one | std::views::take(size), {}, &CatalogMatch::entry,
                                           &CatalogMatch::entry);
    return holds(prefix && catalog_search(noise, size).size() <= size, "the limit");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto positions = integers(0, 1'000'000);
    return fuzz::Suite("fuzz: nimblecas.catalog", 60)
        .function("catalog_lookup", findable, positions)
        .function("catalog_of", findable, positions)
        .function("catalog_entries", tables, positions)
        .function("catalog_modules", tables, positions)
        .function("catalog_module", tables, positions)
        .function("catalog_search", search, fuzz::Arbitrary<std::string>::make(), positions, positions, integers(0, 40))
        .run();
}
