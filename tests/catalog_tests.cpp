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
auto search(TestContext& t) -> void {
    const auto exact = catalog_search("series_reversion");
    t.expect(!exact.empty() && exact.front().entry.name == "series_reversion", "the exact name is first");
    const auto words = catalog_search("  RIORDAN   inverse ");
    t.expect(!words.empty() && words.front().entry.name == "RiordanArray::inverse", "two words, any case");
    t.expect(catalog_search("").empty() && catalog_search(" \t\n").empty() && catalog_search("zqxjkv").empty(),
             "nothing to find");
    t.expect(catalog_search("matrix", 3).size() == 3 && catalog_search("matrix", 0).empty(), "the limit");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.catalog").test("lookup", lookup).test("modules", modules).test("search", search).run();
}
