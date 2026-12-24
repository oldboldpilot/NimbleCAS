// Fuzz tests for nimblecas.execdoc (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Documents are made of random statements, with and without a library. The same document gives
// the same HTML, a cache changes nothing but the marks of reuse, and no text of a document
// reaches the HTML as markup.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.bigint;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.execdoc;

using namespace nimblecas;
using namespace nimblecas::execdoc;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto library() -> const Library& {
    static const Library made = [] {
        Library out;
        out.add("t", "sum", [](const std::vector<BigInt>& v) {
            BigInt total = BigInt::from_i64(0);
            for (const BigInt& x : v) {
                total = total.add(x);
            }
            return total;
        });
        out.add("t", "echo", [](std::string_view s) { return std::string{s}; });
        out.add("t", "pair", [](const Value& a, const Value& b) { return Value{List{a, b}}; });
        return out;
    }();
    return made;
}

auto statement(fuzz::Source& s) -> std::string {
    constexpr std::array<std::string_view, 5> names{"a", "b", "c", "x", "data"};
    const auto name = [&] { return std::string{names.at(s.below(5))}; };
    const auto term = [&] {
        return s.chance(0.5) ? name() : std::to_string(static_cast<int>(s.below(9)) - 2);
    };
    std::string value;
    switch (s.below(10)) {
        case 0: value = term() + " + " + term(); break;
        case 1: value = term() + "^" + std::to_string(s.below(4)); break;
        case 2: value = "diff(" + term() + "*x^2, x)"; break;
        case 3: value = "[" + term() + ", " + term() + "]"; break;
        case 4: value = "sum(" + name() + ")"; break;
        case 5: value = s.chance(0.5) ? "echo(\"<script>&\")" : "\"</pre><b>\""; break;
        case 6: value = "pair(" + term() + ", " + term() + ")"; break;
        case 7: value = "sin(" + term() + ")"; break;
        case 8: value = "1/(" + term() + " - " + term() + ")"; break;
        default: value = s.chance(0.5) ? "((<" : term(); break;
    }
    return s.chance(0.6) ? name() + " = " + value : value;
}

auto document(fuzz::Source& s) -> std::string {
    std::string out;
    const std::size_t blocks = 1 + s.below(5);
    for (std::size_t i = 0; i < blocks; ++i) {
        if (s.chance(0.15)) {
            out += "<prose & \"quotes\">\n";
        }
        out += "```nimblecas\n";
        const std::size_t lines = s.below(4);
        for (std::size_t k = 0; k < lines; ++k) {
            out += statement(s) + "\n";
        }
        out += "```\n";
    }
    return out;
}

auto unmarked(std::string html) -> std::string {
    constexpr std::string_view mark = "data-from-cache=\"true\"";
    for (auto at = html.find(mark); at != std::string::npos; at = html.find(mark)) {
        html.replace(at, mark.size(), "data-from-cache=\"false\"");
    }
    return html;
}

// Two documents that often share cells, run with one cache after the other.
auto cache_changes_nothing(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const std::string first = document(s);
    std::string second = first;
    if (s.chance(0.8)) {
        const auto cell = second.find("```nimblecas\n");
        second.insert(cell + 13, statement(s) + "\n");
    }
    const bool with = s.chance(0.6);
    const auto run = [&](const std::string& text, std::optional<std::reference_wrapper<DocumentCache>> cache) {
        const auto html = !cache ? (with ? run_document(text, library()) : run_document(text))
                          : with ? run_document(text, cache->get(), library())
                                 : run_document(text, cache->get());
        return html.value_or("failed");
    };
    DocumentCache cache;
    for (const std::string& text : {first, second, first, second}) {
        const std::string cached = unmarked(run(text, cache));
        const std::string fresh = run(text, std::nullopt);
        if (cached != fresh) {
            return "with a cache: " + cached + "\nwithout: " + fresh + "\nof: " + text;
        }
        if (fresh.contains("<script") || fresh.contains("<b>") || fresh.contains("<prose")) {
            return "text of the document reached the HTML as markup";
        }
    }
    return fuzz::pass();
}

auto any_text(const std::string& text) -> fuzz::Verdict {
    const std::string wrapped = "```nimblecas\n" + text;
    const auto a = run_document(wrapped, library());
    const auto b = run_document(wrapped, library());
    return holds(a && b && *a == *b && run_document(text).has_value(), "no document, or two");
}

// A session: what is bound can be read back, and replayed into another session.
auto sessions(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Session first{library()};
    Session second{library()};
    for (int i = 0; i < 6; ++i) {
        const std::string cell = statement(s);
        const auto read = first.referenced_bindings(cell);
        // In the order of the session: what is substituted first can change a value.
        auto next = first.bindings().begin();
        for (const auto& [name, value] : read) {
            next = std::ranges::find(next, first.bindings().end(), name, &Bindings::value_type::first);
        }
        if (!read.empty() && next == first.bindings().end()) {
            return "the read-set is not in the order of the session";
        }
        const auto [result, delta] = first.execute_cell_tracked(cell);
        second.apply_bindings(delta);
        for (const auto& [name, value] : delta) {
            if (!second.value(name) || !(second.value(name)->to_string() == value.to_string())) {
                return "a replayed binding differs";
            }
        }
    }
    const bool same = std::ranges::equal(first.bindings(), second.bindings(), [](const auto& a, const auto& b) {
        return a.first == b.first && a.second.to_string() == b.second.to_string();
    });
    first.clear();
    return holds(same && first.bindings().empty(), "the sessions differ");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto text = fuzz::any_string(60);
    const auto cells = [](const std::string& s) {
        return run_cells(s).transform([](const auto& v) { return v.size(); });
    };
    return fuzz::Suite("fuzz: nimblecas.execdoc", 300)
        .law("a_cache_changes_nothing", cache_changes_nothing, seeds)
        .law("any_text_is_a_document", any_text, text)
        .law("Session::execute_cell_tracked referenced_bindings apply_bindings value bindings clear", sessions, seeds)
        .function("run_cells", cells, text)
        .function("run_document", [](const std::string& s) { return run_document(s); }, text)
        .function("Session::execute_cell",
                  [](const std::string& s) {
                      Session session;
                      return session.execute_cell(s).transform([](const CellResult& r) { return r.latex; });
                  },
                  text)
        .function("Session::binding",
                  [](const std::string& s) {
                      Session session;
                      return session.binding(s).has_value();
                  },
                  text)
        .function("DocumentCache::lookup store size clear, CachedCell::matches",
                  [](const std::string& s) {
                      DocumentCache cache;
                      cache.store(1, CachedCell{.source = s, .read_bindings = {}, .delta = {}, .result = {}});
                      const bool found = cache.lookup(1, s, {}).has_value() && !cache.lookup(1, s + " ", {}) &&
                                         !cache.lookup(1, s, {}, 7) && cache.size() == 1;
                      cache.clear();
                      return found && cache.size() == 0;
                  },
                  text)
        .run();
}
