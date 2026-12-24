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

// Each declaration belongs to one feature, of its own module, and each module to one area.
auto registered(std::int64_t position) -> fuzz::Verdict {
    const auto entry = pick(position);
    const auto feature = catalog_feature_of(entry);
    if (!feature || feature->module_name != entry.module_name) {
        return "a declaration without a feature";
    }
    const auto all = catalog_entries();
    std::vector<std::size_t> covered;
    for (const auto& f : catalog_features_of(entry.module_name)) {
        covered.append_range(f.declarations);
    }
    std::ranges::sort(covered);
    const auto own = catalog_of(entry.module_name);
    const bool once = covered.size() == own.size() && std::ranges::equal(covered, own, {}, [all](std::size_t at) {
                          return at < all.size() ? all.subspan(at).front() : CatalogEntry{};
                      });
    const auto areas = catalog_areas();
    const auto homes = std::ranges::count_if(areas, [&](const CatalogArea& a) { return std::ranges::contains(a.modules, entry.module_name); });
    const bool listed = std::ranges::contains(catalog_features(), feature->title, &CatalogFeature::title) &&
                        std::ranges::contains(catalog_features_of(feature->area), entry.module_name, &CatalogFeature::module_name);
    return holds(once && homes == 1 && listed, "a declaration in no feature or two, or a module in no area or two");
}
auto provided(const std::string& text, std::int64_t position, std::int64_t limit) -> fuzz::Verdict {
    for (const auto& question : {text, std::string{pick(position).name}}) {
        const auto found = catalog_providers(question, static_cast<std::size_t>(limit));
        if (found.size() > static_cast<std::size_t>(limit) || std::ranges::any_of(found, [](const CatalogProvider& p) {
                return p.declarations.empty() || p.score <= 0;
            })) {
            return "a provider of nothing, or too many";
        }
    }
    return fuzz::pass();
}
// Any text; and a copy of a function under its own name is found first and is near enough for the gate.
auto alike(const std::string& text, std::int64_t position) -> fuzz::Verdict {
    const auto check = [](std::span<const CatalogLikeness> found) {
        return std::ranges::is_sorted(found, std::ranges::greater{}, &CatalogLikeness::likeness) &&
               std::ranges::all_of(found, [](const CatalogLikeness& c) { return c.likeness >= 0.45 && c.likeness <= 1.0; });
    };
    if (!check(catalog_similar(text)) || !check(catalog_similar("auto f(" + text)) || !check(catalog_similar("auto " + text + "(int) -> int"))) {
        return "a likeness out of range or out of order";
    }
    const auto entry = pick(position);
    if (entry.name.contains("::") || !entry.signature.starts_with("auto ") || entry.name.starts_with("to_string") ||
        entry.name == "validate" || entry.name == "make" || entry.name == "register_ops" || entry.name == "backend") {
        return fuzz::pass();
    }
    const auto found = catalog_similar(std::format("// {}\n{}", entry.description, entry.signature), 40);
    if (!check(found)) {
        return "a likeness out of range or out of order for " + std::string{entry.signature};
    }
    // Of overloads the first is compared, which may have another shape.
    const auto self = std::ranges::find_if(found, [&entry](const CatalogLikeness& c) {
        return c.entry.name == entry.name && c.entry.module_name == entry.module_name;
    });
    const bool overloaded = std::ranges::count_if(catalog_of(entry.module_name), [&](const CatalogEntry& e) { return e.name == entry.name; }) > 1;
    return holds(self != found.end() && (overloaded || self->likeness >= kCatalogNear), "a copy is not near: " + std::string{entry.signature});
}

// The order of the texts does not matter, and the words of a text find it.
auto ranked(std::int64_t position, std::uint64_t seed) -> fuzz::Verdict {
    const auto all = catalog_entries();
    std::vector<CatalogText> texts;
    std::uint64_t random = seed;
    for (int i = 0; i < 12; ++i) {
        random = random * 6364136223846793005U + 1442695040888963407U;
        const auto& e = *std::ranges::next(all.begin(), static_cast<std::ptrdiff_t>((random >> 33U) % all.size()));
        texts.push_back({.title = e.name, .body = e.description});
    }
    const auto entry = pick(position);
    const std::string question = std::format("{} {}", entry.name, entry.description);
    const auto found = catalog_rank_texts(question, texts);
    if (!std::ranges::is_sorted(found, std::ranges::greater{}, &CatalogTextMatch::score) || found.size() > texts.size() ||
        !std::ranges::all_of(found, [&](const CatalogTextMatch& m) { return m.place < texts.size() && std::isfinite(m.score) && m.score > 0.0; })) {
        return "out of order or out of range";
    }
    auto backward = texts;
    std::ranges::reverse(backward);
    const auto again = catalog_rank_texts(question, backward);
    if (again.size() != found.size() ||
        !std::ranges::equal(found, again, [](double a, double b) { return std::abs(a - b) <= 1e-9 * a; }, &CatalogTextMatch::score, &CatalogTextMatch::score)) {
        return "the order of the texts changes the scores";
    }
    texts.push_back({.title = entry.name, .body = entry.description});
    const auto own = catalog_rank_texts(question, texts);
    return holds(std::ranges::contains(own, texts.size() - 1, &CatalogTextMatch::place), std::format("its own text does not answer: {}", question));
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
        .function("catalog_areas", registered, positions)
        .function("catalog_features", registered, positions)
        .function("catalog_features_of", registered, positions)
        .function("catalog_feature_of", registered, positions)
        .function("catalog_providers", provided, fuzz::Arbitrary<std::string>::make(), positions, integers(0, 40))
        .function("catalog_similar", alike, fuzz::Arbitrary<std::string>::make(), positions)
        .function("catalog_rank_texts", ranked, positions, fuzz::Arbitrary<std::uint64_t>::make())
        .function("catalog_search", noise, fuzz::Arbitrary<std::string>::make(), integers(0, 100))
        .law("catalog_search: forms of a question", forms, positions, positions, integers(0, 100))
        .law("catalog_search: typing errors", misspelt, positions, fuzz::Arbitrary<std::uint64_t>::make())
        .run();
}
