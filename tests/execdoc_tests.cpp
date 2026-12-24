// Tests for nimblecas.execdoc: the executable document engine (Live Notebooks).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.latex;
import nimblecas.execdoc;
import nimblecas.render_checks;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.standard_library;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::simplify;
using nimblecas::to_latex;
using nimblecas::execdoc::CellResult;
using nimblecas::execdoc::DocumentCache;
using nimblecas::execdoc::run_cells;
using nimblecas::execdoc::run_document;
using nimblecas::execdoc::Session;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The canonical (simplified) form of an expected expression, for structural compare.
[[nodiscard]] auto canon(const Expr& e) -> Expr {
    auto s = simplify(e);
    return s.has_value() ? *s : e;
}

[[nodiscard]] auto contains(std::string_view haystack, std::string_view needle) -> bool {
    return haystack.contains(needle);
}

auto with_library(std::string_view cells) -> std::string {
    return run_document(std::format("```nimblecas\n{}\n```", cells), nimblecas::standard_library()).value_or("");
}

// The HTML without the marks of which cells came from a cache.
auto unmarked(std::string html) -> std::string {
    constexpr std::string_view mark = "data-from-cache=\"true\"";
    for (auto at = html.find(mark); at != std::string::npos; at = html.find(mark)) {
        html.replace(at, mark.size(), "data-from-cache=\"false\"");
    }
    return html;
}

}  // namespace

auto main() -> int {
    const Expr x = Expr::symbol("x");

    return TestSuite("nimblecas.execdoc")
        .test("a_library_runs_calls_and_binds_every_kind_of_value",
              [&](TestContext& t) {
                  Session s{nimblecas::standard_library()};
                  const auto r = s.execute_cell("data = [1, 2, 6]\nm = stats.mean(data)\nm * 2");
                  t.expect(r && !r->error && r->value && r->value->is_equivalent_to(Expr::integer(6)),
                           "a list bound to a name is an argument");
                  t.expect(s.value("data") && s.value("data")->kind() == "a list", "and stays a list");
                  const auto bad = s.execute_cell("data + 1");
                  t.expect(bad && bad->error && bad->message.contains("cannot be part of an expression"),
                           "a list is not a number");
                  const auto slope = s.execute_cell("f = x^3\ng = diff(f, x)\nx = 2\ng");
                  t.expect(slope && slope->value && slope->value->is_equivalent_to(Expr::integer(12)),
                           "diff keeps its meaning");
                  // A name defined by itself is substituted once, with a library as without.
                  const auto own = "y = y + 1\ny";
                  Session without;
                  const auto a = without.execute_cell(own);
                  const auto b = s.execute_cell(own);
                  t.expect(a && b && a->value && b->value && a->value->is_equivalent_to(*b->value), "once");
                  const auto held = s.execute_cell("h = z + 1\nz = [1]\nh");
                  t.expect(held && held->error && held->message.contains("z is a list"), "a list met later");
                  const auto lost = s.execute_cell("diff(data, x)");
                  t.expect(lost && lost->error && lost->message.contains("data is a list"), "nor in diff");
              })
        .test("plots_and_diagrams_are_inline_svg",
              [&](TestContext& t) {
                  const auto html = with_library("p = plot(sin(x)/x, x, -10, 10)\np");
                  t.expect(contains(html, "<figure class=\"ncas-figure\"><svg ") && contains(html, "</svg>"), "a figure");
                  t.expect(contains(with_library("tree_plot(a*b + 1)"), "<svg "), "a diagram");
                  t.expect(contains(with_library("[1, \"<b>\"]"), "<pre class=\"ncas-value\">[1, &quot;&lt;b&gt;&quot;]</pre>"),
                           "other values are text, escaped");
                  const auto plain = run_document("```nimblecas\nplot(sin(x), x, 0, 1)\n```");
                  t.expect(plain && !contains(*plain, "<svg"), "without a library nothing is drawn");
              })
        .test("the_message_of_a_call_is_shown",
              [&](TestContext& t) {
                  t.expect(contains(with_library("plot(a*x, x, 0, 1)"), "Error: plot: domain error"), "from the function");
                  t.expect(contains(with_library("stats.mean(1, 2, 3)"), "Error: stats.mean: takes 1 arguments, not 3"),
                           "from the library");
              })
        .test("a_document_has_the_same_bytes_on_every_platform",
              [&](TestContext& t) {
                  constexpr std::string_view document = R"(# A document

Exact: 1/3 + 1/6, a & b < c.

```nimblecas
a = 1/3 + 1/6
diff(a*x^3 + sin(x), x)
```
```nimblecas
plot(sin(x)*exp(-x/5), x, 0, 12)
```
```nimblecas
d = [1, 4, 2, 8, 5, 7]
stats.mean(d)
```
```nimblecas
line_plot(d, d)
```
```nimblecas
stats.mean(1, 2, 3)
```
)";
                  DocumentCache cache;
                  const auto& library = nimblecas::standard_library();
                  t.with(run_document(document, cache, library), "runs", [&](const std::string& html) {
                      const auto golden = std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";
                      const auto problem = nimblecas::checks::golden_problem(golden.string(), "document.html", html);
                      t.expect(!problem, problem.value_or("golden"));
                      t.expect_that(run_document(document, cache, library),
                                    [&](const std::string& again) { return again != html && unmarked(again) == html; }, "from the cache");
                  });
              })
        .test("a_cache_with_a_library_stays_true",
              [&](TestContext& t) {
                  const auto document = [](std::string_view data) {
                      return std::format("```nimblecas\nd = {}\n```\n```nimblecas\nline_plot(d, d)\n```\n"
                                         "```nimblecas\nstats.mean(d)\n```",
                                         data);
                  };
                  const auto& library = nimblecas::standard_library();
                  DocumentCache cache;
                  const auto first = run_document(document("[1, 2, 3]"), cache, library);
                  const auto again = run_document(document("[1, 2, 3]"), cache, library);
                  t.expect(first && again && unmarked(*again) == *first && again->contains("data-from-cache=\"true\""),
                           "reused, the same");
                  const auto changed = run_document(document("[1, 2, 9]"), cache, library);
                  t.expect(changed && *changed == run_document(document("[1, 2, 9]"), library).value_or(""),
                           "a changed list is read again");
                  // The same text under another library, or none, is not taken from the cache.
                  nimblecas::Library other;
                  other.add("t", "twice", [](int n) { return 2 * n; });
                  nimblecas::Library third;
                  third.add("t", "twice", [](int n) { return 3 * n; });
                  const std::string call = "```nimblecas\ntwice(5)\n```";
                  DocumentCache shared;
                  const auto two = run_document(call, shared, other);
                  const auto three = run_document(call, shared, third);
                  const auto none = run_document(call, shared);
                  t.expect(two && three && none && two->contains("\\(10\\)") && three->contains("\\(15\\)") &&
                               none->contains("twice") && !three->contains("data-from-cache=\"true\""),
                           "each library its own results");
              })
        .test("a_cache_minds_the_order_of_the_bindings",
              [&](TestContext& t) {
                  // Both first cells leave a = 2 b and b = 3, but only in the second is a bound first, and so b put into it.
                  const std::string first = "```nimblecas\nb = b\na = 2*b\nb = 3\n```\n```nimblecas\na\n```";
                  const std::string second = "```nimblecas\na = 2*b\nb = 3\n```\n```nimblecas\na\n```";
                  DocumentCache cache;
                  t.expect_that(run_document(first, cache), [](const std::string& html) { return !html.contains("\\(6\\)"); }, "b was bound before a");
                  t.expect_that(run_document(second, cache), [](const std::string& html) { return html.contains("\\(6\\)"); }, "2 * 3");
              })
        .test("single_cell_value_and_html",
              [&](TestContext& t) {
                  // A cell that binds x = 2 then evaluates x^2 + 1 -> 5.
                  Session s;
                  const auto r1 = s.execute_cell("x = 2");
                  auto r2 = s.execute_cell("x^2 + 1");
                  t.expect(r1.has_value() && r2.has_value(), "cells execute without hard failure");
                  if (r2.has_value()) {
                      t.expect(!r2->error.has_value(), "x^2 + 1 has no cell error");
                      t.expect(r2->value.has_value() &&
                                   r2->value->is_equivalent_to(Expr::integer(5)),
                               "x^2 + 1 with x=2 -> 5");
                  }
                  // The rendered document contains the result's LaTeX in \( ... \).
                  const std::string doc =
                      "# Title\n\n```nimblecas\nx = 2\nx^2 + 1\n```\n";
                  auto html = run_document(doc);
                  t.expect(html.has_value(), "run_document succeeds");
                  if (html.has_value()) {
                      const std::string frag = "\\(" + to_latex(Expr::integer(5)) + "\\)";
                      t.expect(contains(*html, frag),
                               std::format("html contains {}", frag));
                  }
              })
        .test("cross_cell_bindings_persist",
              [&](TestContext& t) {
                  Session s;
                  const auto r1 = s.execute_cell("a = 3");
                  auto r2 = s.execute_cell("a + 4");
                  t.expect(r1.has_value() && r2.has_value(), "cells execute");
                  if (r2.has_value()) {
                      t.expect(r2->value.has_value() &&
                                   r2->value->is_equivalent_to(Expr::integer(7)),
                               "a=3 in one cell, a+4 in a later cell -> 7");
                  }
                  t.expect(s.binding("a").has_value(), "binding 'a' is visible in the session");
              })
        .test("builtin_diff",
              [&](TestContext& t) {
                  Session s;
                  auto r = s.execute_cell("diff(x^3, x)");
                  t.expect(r.has_value(), "diff cell executes");
                  if (r.has_value()) {
                      const Expr expected =
                          canon(Expr::product({Expr::integer(3), x.pow(Expr::integer(2))}));
                      t.expect(!r->error.has_value(), "diff has no cell error");
                      t.expect(r->value.has_value() && r->value->is_equivalent_to(expected),
                               std::format("diff(x^3, x) -> 3 x^2 (got {})",
                                           r->value ? r->value->to_string() : "<none>"));
                  }
              })
        .test("builtin_wrong_arity_is_captured",
              [&](TestContext& t) {
                  // diff needs a differentiation variable; a single argument is an error
                  // that is captured, not thrown.
                  Session s;
                  auto r = s.execute_cell("diff(x^3)");
                  t.expect(r.has_value(), "cell returns a value-carrying result");
                  if (r.has_value()) {
                      t.expect(r->error.has_value(), "diff(x^3) records a cell error");
                  }
              })
        .test("incremental_caching_reuses_and_invalidates",
              [&](TestContext& t) {
                  const std::string doc =
                      "```nimblecas\na = 3\n```\n"
                      "```nimblecas\nb = a + 4\n```\n"
                      "```nimblecas\nc = 10\n```\n";
                  DocumentCache cache;

                  auto first = run_cells(doc, cache);
                  t.expect(first.has_value() && first->size() == 3, "3 cells on first run");
                  if (first.has_value()) {
                      const bool none_cached = std::ranges::none_of(
                          *first, [](const CellResult& r) { return r.from_cache; });
                      t.expect(none_cached, "nothing is from_cache on the first run");
                  }

                  auto second = run_cells(doc, cache);
                  t.expect(second.has_value(), "second run succeeds");
                  if (second.has_value()) {
                      const bool all_cached = std::ranges::all_of(
                          *second, [](const CellResult& r) { return r.from_cache; });
                      t.expect(all_cached, "every cell is from_cache on an identical re-run");
                  }

                  // Change the first cell: it and the downstream cell that reads `a` must
                  // re-execute; the independent `c = 10` stays cached.
                  const std::string doc2 =
                      "```nimblecas\na = 5\n```\n"
                      "```nimblecas\nb = a + 4\n```\n"
                      "```nimblecas\nc = 10\n```\n";
                  auto third = run_cells(doc2, cache);
                  t.expect(third.has_value() && third->size() == 3, "3 cells on the changed run");
                  if (third.has_value()) {
                      const auto& cells = *third;
                      t.expect(!cells[0].from_cache, "changed cell 'a' re-executes");
                      t.expect(cells[0].value.has_value() &&
                                   cells[0].value->is_equivalent_to(Expr::integer(5)),
                               "a -> 5");
                      t.expect(!cells[1].from_cache, "downstream cell 'b' re-executes");
                      t.expect(cells[1].value.has_value() &&
                                   cells[1].value->is_equivalent_to(Expr::integer(9)),
                               "b = a + 4 -> 9");
                      t.expect(cells[2].from_cache, "independent cell 'c' stays cached");
                      t.expect(cells[2].value.has_value() &&
                                   cells[2].value->is_equivalent_to(Expr::integer(10)),
                               "c -> 10");
                  }
              })
        .test("cache_invalidates_on_transitive_symbol_change",
              [&](TestContext& t) {
                  // Regression (cache-soundness): `f` is stored as the unevaluated tree x+1
                  // (x unbound at definition), so a later cell whose source is just `f`
                  // TRANSITIVELY depends on x even though x never appears in that source. A
                  // change to x upstream must invalidate the cached `f` cell, not serve a stale
                  // result.
                  const std::string doc1 =
                      "```nimblecas\nf = x + 1\n```\n"
                      "```nimblecas\nx = 5\n```\n"
                      "```nimblecas\nf\n```\n";
                  DocumentCache cache;
                  auto first = run_cells(doc1, cache);
                  t.expect(first.has_value() && first->size() == 3, "3 cells first run");
                  if (first.has_value()) {
                      t.expect((*first)[2].value.has_value() &&
                                   (*first)[2].value->is_equivalent_to(Expr::integer(6)),
                               "f resolves transitively to 6");
                  }
                  // Change ONLY x; the `f` cell's source is unchanged but it must re-execute.
                  const std::string doc2 =
                      "```nimblecas\nf = x + 1\n```\n"
                      "```nimblecas\nx = 9\n```\n"
                      "```nimblecas\nf\n```\n";
                  auto second = run_cells(doc2, cache);
                  t.expect(second.has_value() && second->size() == 3, "3 cells second run");
                  if (second.has_value()) {
                      t.expect(!(*second)[2].from_cache,
                               "transitively-dependent cell re-executes (no stale hit)");
                      t.expect((*second)[2].value.has_value() &&
                                   (*second)[2].value->is_equivalent_to(Expr::integer(10)),
                               "f -> 10 after x changes to 9 (not the stale 6)");
                  }
              })
        .test("a_statement_goes_on_while_a_bracket_is_open",
              [&](TestContext& t) {
                  const auto cells = run_cells("```nimblecas\na = [1,\n  2, \")\",\n\n  4]\nb = (1 +\n2)\nb * 2\n```\n", nimblecas::standard_library());
                  t.expect_that(cells, [](const auto& c) { return c.size() == 1 && !c.front().error && c.front().output == nimblecas::parse_value("6").value_or(nimblecas::Value{}); }, "three statements");
                  // A bracket that nobody closes takes the rest of the cell, which is then an error.
                  t.expect_that(run_cells("```nimblecas\nx = (1\n2\n```\n"), [](const auto& c) { return c.size() == 1 && c.front().error.has_value(); }, "an open bracket");
              })
        .test("cell_error_does_not_abort_document",
              [&](TestContext& t) {
                  // A malformed middle cell must be captured; the cells around it still
                  // execute and the document still renders.
                  const std::string doc =
                      "```nimblecas\nx = 2\n```\n"
                      "```nimblecas\n)(\n```\n"       // reader rejects this
                      "```nimblecas\nx + 1\n```\n";
                  auto cells = run_cells(doc);
                  t.expect(cells.has_value() && cells->size() == 3, "3 cells parsed");
                  if (cells.has_value()) {
                      const auto& c = *cells;
                      t.expect(!c[0].error.has_value(), "first cell fine");
                      t.expect(c[1].error.has_value(), "malformed cell records an error");
                      t.expect(!c[2].error.has_value() && c[2].value.has_value() &&
                                   c[2].value->is_equivalent_to(Expr::integer(3)),
                               "cell after the error still evaluates x + 1 -> 3");
                  }
                  // The whole document still renders to a string (no crash / no abort).
                  auto html = run_document(doc);
                  t.expect(html.has_value() && contains(*html, "ncas-error"),
                           "document renders with an inline error box");
              })
        .test("prose_passthrough_and_html_escaping",
              [&](TestContext& t) {
                  const std::string doc =
                      "Compare 3 < 5 & 4 > 2 in <b>prose</b>\n\n"
                      "```nimblecas\nx = 1\n```\n";
                  auto html = run_document(doc);
                  t.expect(html.has_value(), "run_document succeeds");
                  if (html.has_value()) {
                      t.expect(contains(*html, "&lt;") && contains(*html, "&amp;") &&
                                   contains(*html, "&gt;"),
                               "prose metacharacters are HTML-escaped");
                      t.expect(!contains(*html, "<b>prose</b>"),
                               "raw prose HTML is not passed through unescaped");
                  }
              })
        .run();
}
