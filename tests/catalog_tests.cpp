// Tests for nimblecas.catalog against declarations known to exist.
// @author Olumuyiwa Oluwasanmi

import std;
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
    finds("nullspace", "pde_analysis.rational_null_space", "two words written as one");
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

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.catalog")
        .test("lookup", lookup)
        .test("modules", modules)
        .test("search", search)
        .test("meaning", meaning)
        .test("overloads", overloads)
        .run();
}
