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
    // Overloads have one place, and the words of the name alone may stand for many declarations.
    const auto found = catalog_search(std::format("{} {}", entry.module_name, entry.name), catalog_entries().size());
    return holds(std::ranges::any_of(found, [&entry](const CatalogMatch& m) {
                     return m.entry.name == entry.name && m.entry.module_name == entry.module_name;
                 }),
                 "search misses it");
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
auto same(const CatalogMatch& a, const CatalogMatch& b) -> bool { return a.entry == b.entry && a.score == b.score; }

// Results are ordered, have no name twice, and a limit cuts them and changes nothing else.
auto ordered(const std::string& question, std::size_t limit) -> fuzz::Verdict {
    const auto all = catalog_search(question, catalog_entries().size());
    const auto cut = catalog_search(question, limit);
    if (!std::ranges::is_sorted(all, std::ranges::greater{}, &CatalogMatch::score) ||
        std::ranges::any_of(all, [](const CatalogMatch& m) { return m.score <= 0; })) {
        return "not ordered, or without a score";
    }
    std::set<std::pair<std::string_view, std::string_view>> names;
    for (const auto& m : all) {
        names.emplace(m.entry.module_name, m.entry.name);
    }
    if (names.size() != all.size()) {
        return "a name twice";
    }
    return holds(std::ranges::equal(cut, all | std::views::take(limit), same), "the limit changes the results");
}
// Any bytes.
auto noise(const std::string& text, std::int64_t limit) -> fuzz::Verdict {
    return ordered(text, static_cast<std::size_t>(limit));
}
// Case, separators and repeated spaces do not matter, and a word without meaning refuses nothing.
auto forms(std::int64_t a, std::int64_t b, std::int64_t limit) -> fuzz::Verdict {
    std::string plain = std::format("{} {}", pick(a).module_name, pick(b).name);
    std::ranges::replace_if(plain, [](char c) { return c == '_' || c == ':' || c == '.'; }, ' ');
    // Capitals inside a name separate its words, so only a name without them may be written in capitals.
    if (std::ranges::any_of(plain, [](char c) { return c >= 'A' && c <= 'Z'; }) ||
        std::ranges::any_of(plain, [](char c) { return c >= '0' && c <= '9'; })) {
        return ordered(plain, static_cast<std::size_t>(limit));
    }
    std::string shouted = "  " + upper(plain) + "??";
    std::ranges::replace(shouted, ' ', '_');
    const auto one = catalog_search(plain, 20);
    if (!std::ranges::equal(one, catalog_search(shouted, 20), same)) {
        return "capitals or separators change the results of " + plain;
    }
    if (one.empty() || catalog_search(plain + " zqxjkv", 20).empty()) {
        return "nothing for " + plain;
    }
    return ordered(plain, static_cast<std::size_t>(limit));
}
// A letter lost, doubled or exchanged with the next in the longest word of a name still finds something.
auto misspelt(std::int64_t position, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::string word{pick(position).name};
    if (word.size() < 9 || word.contains("::")) {
        return fuzz::pass();
    }
    const auto at = std::ranges::next(word.begin(), 1 + static_cast<std::ptrdiff_t>(source.below(word.size() - 3)));
    switch (source.below(3)) {
        case 0: word.erase(at); break;
        case 1: word.insert(at, *at); break;
        default: std::iter_swap(at, std::next(at)); break;
    }
    return holds(!catalog_search(word, 5).empty(), "nothing for " + word);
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
        .function("catalog_search", noise, fuzz::Arbitrary<std::string>::make(), integers(0, 100))
        .law("catalog_search: forms of a question", forms, positions, positions, integers(0, 100))
        .law("catalog_search: typing errors", misspelt, positions, fuzz::Arbitrary<std::uint64_t>::make())
        .run();
}
