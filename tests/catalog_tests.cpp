// Tests for nimblecas.catalog against declarations known to exist.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.railway;
import nimblecas.catalog;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto lookup(TestContext& t) -> void {
    const auto found = catalog_lookup("series_reversion");
    t.expect(found.size() == 1 && found.front().module_name == "umbral" &&
                 found.front().signature == "auto series_reversion(const BigPowerSeries& f) -> Result<BigPowerSeries>" &&
                 found.front().description.starts_with("The h with f(h(t)) = t"),
             "a free function, its signature and its comment");
    const auto member = catalog_lookup("RiordanArray::make");
    t.expect(member.size() == 1 && member.front().signature.starts_with("static auto make("), "a static member");
    t.expect(catalog_lookup("RiordanArray").size() == 1, "a class");
    t.expect(catalog_lookup("no_such_function").empty() && catalog_lookup("").empty(), "unknown names");
}
auto modules(TestContext& t) -> void {
    const auto umbral = catalog_module("umbral");
    t.expect(umbral && umbral->reference == "docs/reference/umbral.md" && umbral->summary.starts_with("Umbral calculus"),
             "the page and the summary");
    t.expect(!catalog_module("testing") && !catalog_module("Umbral") && !catalog_module(""), "no such module");
    t.expect(catalog_of("nothing").empty(), "nothing of an unknown module");
}
// The names of the first five results, as module.name.
auto names(std::string_view question) -> std::vector<std::string> {
    return catalog_search(question, 5) |
           std::views::transform([](const CatalogMatch& m) { return std::format("{}.{}", m.entry.module_name, m.entry.name); }) |
           std::ranges::to<std::vector>();
}
auto first(std::string_view question) -> std::string {
    const auto found = names(question);
    return found.empty() ? std::string{} : found.front();
}
auto search(TestContext& t) -> void {
    t.expect(first("series_reversion") == "umbral.series_reversion", "the exact name is first");
    t.expect(first("  RIORDAN   inverse ") == "umbral.RiordanArray::inverse", "two words, any case");
    t.expect(catalog_search("").empty() && catalog_search(" \t\n").empty() && catalog_search("zqxjkv").empty(),
             "nothing to find");
    t.expect(catalog_search("matrix", 3).size() == 3 && catalog_search("matrix", 0).empty(), "the limit");
}
// tests/catalog_questions.txt is asked by scripts/catalog.py; here is one question for each thing
// that the search understands.
auto meaning(TestContext& t) -> void {
    const auto finds = [&t](std::string_view question, std::string_view function, std::string_view what) {
        t.expect(std::ranges::contains(names(question), function), std::format("{}: {}", what, question));
    };
    finds("convex hulls", "computational_geometry.convex_hull", "separate words, plural");
    finds("mst", "graph.minimum_spanning_forest", "an abbreviation");
    finds("matrix inversion", "matrix.Matrix::inverse", "another form of the word");
    finds("number of combinations n choose k", "bigcombinatorics.binomial", "a synonym");
    finds("how do I colour a graph", "graph.optimal_colouring", "words that say little");
    finds("determinent", "bigeigen.determinant", "a typing error");
    finds("Stabilitylassification", "dynamics.StabilityClassification", "two words as one with a letter lost");
    finds("nullspace", "rational_null_space.rational_null_space", "two words written as one");
    finds("number theory", "numbertheory.crt", "one word written as two");
    finds("eigen values of a matrix", "cheigen.eigenvalues", "the same");
    // Partial matches are ranked, not refused.
    finds("voronoi zqxjkv", "computational_geometry.voronoi_edges", "a word that nothing has");
    t.expect(catalog_search(std::string(100'000, 'q')).empty(), "a very long word");
    t.expect(catalog_search(std::string(5'000, '_')).empty(), "nothing but separators");
    std::string many;
    for (int i = 0; i < 2'000; ++i) {
        many += "matrix ";
    }
    t.expect(!catalog_search(many).empty(), "many words");
}
auto overloads(TestContext& t) -> void {
    // linear_systems declares `zeros` three times.
    t.expect(catalog_lookup("zeros").size() == 3 && std::ranges::count(names("zeros"), "linear_systems.zeros") == 1,
             "one place for all overloads");
}

auto features(TestContext& t) -> void {
    const auto graphs = catalog_features_of("graphs");
    t.expect(std::ranges::any_of(graphs, [](const auto& f) { return f.module_name == "graph" && f.area == "Graphs"; }),
             "the features of an area, in any case");
    const auto structures = catalog_features_of("search_structures");
    const auto bloom = std::ranges::find(structures, "Bloom filter", &CatalogFeature::title);
    t.expect(bloom != structures.end() && bloom->area == "Algorithms and data structures" &&
                 bloom->reference == "docs/reference/search_structures.md" && bloom->anchor == "#bloom-filter" &&
                 bloom->limits.contains("2^33 bits") &&
                 bloom->tests == "tests/search_structures_tests.cpp tests/fuzz/search_structures_fuzz.cpp",
             "a feature: area, page, limits and tests");
    t.expect(bloom != structures.end() && std::ranges::any_of(bloom->declarations, [](std::size_t at) {
                 return catalog_entries().subspan(at).front().name == "BloomFilter::insert";
             }),
             "a class and its members belong to one feature");
    t.expect(catalog_features_of("").empty() && catalog_features_of("no such area").empty(), "an unknown area");
    const auto owner = catalog_feature_of(catalog_lookup("max_flow").front());
    t.expect(owner && owner->module_name == "graph", "the feature of a declaration");
    t.expect(!catalog_feature_of(CatalogEntry{.module_name = "graph", .name = "no", .signature = "", .description = ""}),
             "of one that does not exist");
    const auto providers = catalog_providers("minimum spanning tree", 3);
    t.expect(providers.size() == 3 && providers.front().feature.module_name == "graph" &&
                 providers.front().declarations.front().name == "minimum_spanning_forest",
             "who provides it");
}
auto ranking(TestContext& t) -> void {
    const std::vector<CatalogText> texts{{.title = "Limits", .body = "A matrix of at most 2000 rows."},
                                         {.title = "Eigenvalues", .body = "The spectrum of a symmetric matrix."},
                                         {.title = "Errors", .body = "domain_error for a matrix that is not square."}};
    const auto best = [&](std::string_view question) {
        const auto found = catalog_rank_texts(question, texts);
        return found.empty() ? texts.size() : found.front().place;
    };
    t.expect(best("how large can a matrix be, rows") == 0, "by a word of the body");
    t.expect(best("eigenvalue of matrices") == 1, "by the title, in another form");
    t.expect(best("square") == 2, "a word that one text has");
    t.expect(catalog_rank_texts("matrix", texts).size() == 3 && catalog_rank_texts("zqxjkv", texts).empty() && catalog_rank_texts("", texts).empty() &&
                 catalog_rank_texts("matrix", {}).empty(),
             "all with the word, and none");
}
auto likeness(TestContext& t) -> void {
    const auto first = [](std::string_view text) {
        const auto found = catalog_similar(text);
        return found.empty() ? std::string{} : std::format("{}.{}", found.front().entry.module_name, found.front().entry.name);
    };
    const auto near = [](std::string_view text) {
        const auto found = catalog_similar(text);
        return !found.empty() && found.front().likeness >= kCatalogNear;
    };
    // Two exact determinants that exist: the gate knows the pair.
    t.expect(first("bigeigen.determinant") == "homology.determinant" && near("bigeigen.determinant"), "an existing function");
    t.expect(near("auto det(const Matrix& m) -> Result<Rational>;"), "a synonym and another class of matrices");
    t.expect(first("// The Levenshtein distance of two strings.\n[[nodiscard]] auto edit_steps(std::string_view a,\n"
                   "    std::string_view b) -> std::size_t;") == "search.edit_distance",
             "a comment above the declaration");
    t.expect(first("quick_sort_parallel") == "sorting.quick_sort", "a name");
    t.expect(!near("auto wash_dishes(int plates) -> bool"), "something new");
    const auto best = [](std::string_view text) {
        const auto found = catalog_similar(text, 1, 0.0);
        return found.empty() ? 0.0 : found.front().likeness;
    };
    t.expect(best("auto determinant(const Matrix& a) -> Result<Rational>") > best("auto determinant(std::string_view a, bool b) -> void"),
             "the kinds of the parameters and of the result count");
    const auto deduced = catalog_similar("template <typename T> constexpr auto assign_to(T& target)");
    t.expect(!deduced.empty() && deduced.front().entry.name == "assign_to", "a declaration without its result type");
    t.expect(catalog_similar("").empty() && catalog_similar("some words").empty() && catalog_similar("auto (").empty() &&
                 catalog_similar("diff.differentiate", 0).empty(),
             "nothing to compare, and the limit");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.catalog")
        .test("lookup", lookup)
        .test("modules", modules)
        .test("search", search)
        .test("meaning", meaning)
        .test("overloads", overloads)
        .test("features", features)
        .test("likeness", likeness)
        .test("ranking", ranking)
        .run();
}
