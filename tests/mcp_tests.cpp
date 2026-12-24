// Tests for nimblecas.mcp: the messages of a session, wrong messages, and the time limit.
// @author Olumuyiwa Oluwasanmi

import std;
import fastjson;
import nimblecas.catalog;
import nimblecas.library;
import nimblecas.library.matrix;
import nimblecas.library.rational;
import nimblecas.standard_library;
import nimblecas.mcp;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto server() -> McpServer { return McpServer(standard_library()); }
auto has(TestContext& t, const std::optional<std::string>& reply, std::initializer_list<std::string_view> parts,
         std::string_view what) -> void {
    const std::string text = reply.value_or("(no reply)");
    t.expect(fastjson::parser{text}.parse().has_value() && !text.contains('\n'), std::format("{}: one line of JSON", what));
    for (const auto part : parts) {
        t.expect(text.contains(part), std::format("{}: no {} in {}", what, part, text.substr(0, 400)));
    }
}
auto evaluate(McpServer& s, std::string_view text) -> std::optional<std::string> {
    return s.handle(std::format(R"({{"jsonrpc":"2.0","id":7,"method":"tools/call","params":{{"name":"evaluate","arguments":{{"text":{}}}}}}})",
                                json_string(text)));
}

auto call(McpServer& s, std::string_view tool, std::string_view arguments) -> std::optional<std::string> {
    return s.handle(std::format(R"({{"jsonrpc":"2.0","id":7,"method":"tools/call","params":{{"name":"{}","arguments":{}}}}})", tool, arguments));
}

auto session(TestContext& t) -> void {
    auto s = server();
    has(t, s.handle(R"({"jsonrpc":"2.0","id":0,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":"t","version":"1"}}})"),
        {R"("id":0,)", R"("protocolVersion":"2025-03-26")", R"("tools":{})", R"("name":"nimblecas")"}, "initialize");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":"a\"b","method":"initialize","params":{"protocolVersion":"1999-01-01"}})"),
        {R"("id":"a\"b")", R"("protocolVersion":"2025-06-18")"}, "an unknown version");
    t.expect(!s.handle(R"({"jsonrpc":"2.0","method":"notifications/initialized"})"), "a notification has no reply");
    t.expect(!s.handle(R"({"jsonrpc":"2.0","id":1,"result":{}})"), "a response has no reply");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":2,"method":"ping"})"), {R"("result":{})"}, "ping");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":3,"method":"tools/list"})"),
        {"search_functions", "describe_function", "evaluate", "run_document", "inputSchema"}, "tools/list");
    // The list comes in parts, and has every module, page and area once.
    std::set<std::string> uris;
    std::size_t parts = 0;
    for (std::string cursor = "{}"; !cursor.empty() && parts < 100; ++parts) {
        const auto reply = s.handle(std::format(R"({{"jsonrpc":"2.0","id":4,"method":"resources/list","params":{}}})", cursor)).value_or("");
        cursor.clear();
        for (const auto item : reply | std::views::split('"')) {
            const std::string_view text{item};
            if (text.starts_with("nimblecas://")) {
                t.expect(uris.emplace(text).second, std::format("{} is there twice", text));
            }
        }
        if (const auto at = reply.find("nextCursor"); at != std::string::npos) {
            cursor = std::format(R"({{"cursor":"{}"}})", reply.substr(at + 13, reply.find('"', at + 13) - at - 13));
        }
    }
    t.expect(parts > 1 && uris.contains("nimblecas://module/umbral") && uris.contains("nimblecas://reference/umbral") &&
                 uris.contains("nimblecas://reference/guides/physics") && uris.contains("nimblecas://area/Linear%20algebra"),
             std::format("{} resources in {} parts", uris.size(), parts));
    t.expect(std::ranges::all_of(catalog_modules(), [&](const CatalogModule& m) { return uris.contains(std::format("nimblecas://module/{}", m.name)); }),
             "every module is a resource");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":4,"method":"resources/templates/list"})"), {"nimblecas://reference/{name}"}, "templates");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":5,"method":"resources/read","params":{"uri":"nimblecas://reference/umbral"}})"),
        {"text/markdown", "# `nimblecas.umbral`"}, "a page");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":5,"method":"resources/read","params":{"uri":"nimblecas://area/Linear%20algebra"}})"),
        {"eigensolve: "}, "an area");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":5,"method":"resources/read","params":{"uri":"nimblecas://module/umbral"}})"),
        {"series_reversion", "docs/reference/umbral.md"}, "a resource");
}
auto tools(TestContext& t) -> void {
    auto s = server();
    has(t, evaluate(s, "bigcombinatorics.binomial(100, 50)"),
        {R"("text":"100891344545564193334812497256")", R"("exact":true)", R"("isError":false)"}, "an exact result");
    has(t, evaluate(s, "special.riemann_zeta(2)"), {"1.644934066848226", R"("exact":false)"}, "a numeric result");
    has(t, evaluate(s, "special.digamma(\"q\")"), {R"("isError":true)", "must be a real number"}, "a wrong argument");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":8,"method":"tools/call","params":{"name":"search_functions","arguments":{"query":"differentiate","limit":3}}})"),
        {R"("name":"differentiate")", R"("callable":true)"}, "search");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":9,"method":"tools/call","params":{"name":"describe_function","arguments":{"name":"diff.differentiate"}}})"),
        {"call: diff.differentiate(<an expression>, <text, or a symbol>)", "reference: docs/reference/diff.md"}, "describe");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":9,"method":"tools/call","params":{"name":"describe_function","arguments":{"name":"plot.streamlines"}}})"),
        {R"("name":"Plot::streamlines")", R"("callable":true)", "call: plot.streamlines(<", "by name: width: a real number; height: "}, "a layer and its options");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":10,"method":"tools/call","params":{"name":"run_document","arguments":{"markdown":"# T\n```nimblecas\ndiff(x^2, x)\n```\n"}}})"),
        {"2", R"("isError":false)"}, "run_document");
}
auto catalog(TestContext& t) -> void {
    auto s = server();
    has(t, call(s, "list_areas", "{}"), {"Graphs: ", R"("area":"Linear algebra")", "Next: list_features"}, "areas");
    has(t, call(s, "list_features", R"({"of":"graphs"})"), {"graph_algorithms: ", R"("module":"planar_graphs")", R"("isError":false)"}, "an area in any case");
    has(t, call(s, "list_features", R"({"of":"fft"})"), {"functions: fft, ifft", "docs/reference/fft.md", "tests/fft_tests.cpp"}, "a module");
    has(t, call(s, "list_features", R"({"of":"shortest path between two nodes"})"), {R"("module":"graph_algorithms")", "dijkstra"}, "a question");
    has(t, call(s, "list_features", R"({"of":"zqxjkv"})"), {R"("isError":true)", "list_areas"}, "no such thing");
    has(t, call(s, "find_similar", R"({"text":"auto determinant_of(const Matrix& m) -> Result<Rational>; // the determinant of a square matrix"})"),
        {"determinant", R"("likeness":0.)", "Next: "}, "a declaration");
    has(t, call(s, "find_similar", R"({"text":"convex_hull","limit":2})"), {"convex_hull", "may do the same"}, "a name");
    has(t, call(s, "find_similar", R"({"text":"zqxjkv"})"), {"Nothing in the library", R"("similar":[])"}, "nothing is like it");
    has(t, call(s, "read_reference", R"({"topic":"fft"})"), {R"("page":"fft")", "Algorithms", "nimblecas://reference/fft"}, "a page");
    has(t, call(s, "read_reference", R"({"topic":"fft","section":"algorithms"})"), {"Cooley-Tukey", R"("section":"Algorithms")"}, "a section by its title");
    has(t, call(s, "read_reference", R"({"topic":"nimblecas.fft","section":"what happens with an infinite sample"})"), {R"("section":"Honesty boundary")", "domain_error"},
        "a section by a question");
    has(t, call(s, "read_reference", R"({"topic":"how likely is it that a cuckoo filter finds a foreign key"})"), {R"("page":"filter")", "2^-13", "Also: "},
        "a question");
    has(t, call(s, "read_reference", R"({"topic":"guides/number-theory"})"), {"# Number theory"}, "a guide");
    has(t, call(s, "read_reference", R"({"topic":"zqxjkv"})"), {R"("isError":true)"}, "no page");
    has(t, call(s, "read_reference", R"({"topic":"fft","section":"zqxjkv"})"), {R"("isError":true)", "Its sections: "}, "no section");
    // Wrong arguments are errors of the protocol.
    for (const auto& [tool, arguments] : std::to_array<std::pair<std::string_view, std::string_view>>(
             {{"list_features", "{}"}, {"list_features", R"({"of":3})"}, {"find_similar", R"({"text":["a"]})"}, {"find_similar", R"({"text":"a","limit":0})"},
              {"find_similar", R"({"text":"a","limit":2.5})"}, {"find_similar", R"({"text":"a","limit":"2"})"}, {"search_functions", R"({"query":"a","limit":101})"},
              {"read_reference", R"({"section":"a"})"}, {"read_reference", R"({"topic":"fft","section":7})"}, {"no_tool", "{}"}})) {
        has(t, call(s, tool, arguments), {"-32602"}, std::format("{} {}", tool, arguments));
    }
    for (const std::string_view cursor : {R"("x")", R"("-1")", R"("0")", R"("99999999999999999999")", "7"}) {
        has(t, s.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"resources/list","params":{{"cursor":{}}}}})", cursor)), {"-32602"}, "a wrong cursor");
    }
}
auto wrong_messages(TestContext& t) -> void {
    auto s = server();
    has(t, s.handle("{"), {"-32700", R"("id":null)"}, "not JSON");
    has(t, s.handle("[]"), {"-32600"}, "a list");
    has(t, s.handle("7"), {"-32600"}, "a number");
    has(t, s.handle(R"({"id":1,"method":"ping"})"), {"-32600", R"("id":1)"}, "no version");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":{},"method":"ping"})"), {"-32600"}, "an object as the id");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":1,"method":"nope"})"), {"-32601"}, "an unknown method");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":1,"method":"tools/call"})"), {"-32602"}, "no parameters");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"evaluate","arguments":{"text":5}}})"),
        {"-32602", "needs the text argument text"}, "a number for text");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":1,"method":"resources/read","params":{"uri":"file:///etc/passwd"}})"),
        {"-32002"}, "a file is not a resource");
    has(t, s.handle(std::string(200'000, '[')), {"error"}, "deep nesting");
    has(t, McpServer(standard_library(), {.max_message = 10}).handle(R"({"jsonrpc":"2.0"})"), {"too large"}, "size");
}
auto limits(TestContext& t) -> void {
    // Shared with the abandoned calls, so that they can be ended before the test returns.
    static std::atomic<bool> stop{false};
    static const Library library = [] {
        Library out;
        out.add("test", "wait", [](bool) {
            while (!stop.load()) {
                std::this_thread::sleep_for(std::chrono::milliseconds{5});
            }
            return 1;
        });
        out.add("test", "fail", [](bool) -> int { throw std::runtime_error("boom"); });
        out.add("test", "long", [](bool) { return std::string(5000, 'a'); });
        return out;
    }();
    McpServer s(library, {.time_limit = std::chrono::milliseconds{250}, .max_result = 1000, .max_abandoned = 2});
    has(t, evaluate(s, "test.wait(true)"), {R"("isError":true)", "No result within 250ms"}, "the time limit");
    has(t, evaluate(s, "test.fail(true)"), {R"("isError":true)", "boom"}, "an exception");
    has(t, evaluate(s, "test.long(true)"), {R"("isError":true)", "more than the limit"}, "a long result");
    has(t, evaluate(s, "test.wait(true)"), {"No result"}, "a second abandoned call");
    t.expect(s.abandoned() == 2, "two are abandoned");
    has(t, evaluate(s, "1 + 1"), {"Restart the server"}, "no third");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":2,"method":"ping"})"), {R"("result":{})"}, "the server still answers");
    stop.store(true);
    for (int i = 0; i < 400 && s.abandoned() > 0; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds{5});
    }
    has(t, evaluate(s, "1 + 1"), {R"("text":"2")"}, "work again when they have ended");
}
auto pictures(TestContext& t) -> void {
    McpServer s(standard_library(), {.time_limit = std::chrono::seconds{60}});
    has(t, evaluate(s, "plot(x^2, x, -1, 1)"),
        {R"("type":"image","data":"iVBORw0KGgo)", R"("mimeType":"image/png")", "graphic(640x480)", R"("isError":false)"},
        "a plot is an image");
    has(t, evaluate(s, "space_plot.surface(x*y, -1, 1, -1, 1, title = \"a\", camera = {azimuth: 30})"), {R"("type":"image")", R"("isError":false)"}, "options by name");
    has(t, evaluate(s, "plot.function(x, 0, 1, titel = \"a\")"), {R"("isError":true)", "there is no argument titel; the names are f, a, b"}, "a wrong name");
    has(t, s.handle(R"({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"run_document","arguments":{"markdown":"```nimblecas\ndata = [1, 2, 3]\nbar_chart(data)\n```"}}})"),
        {"<svg ", R"("isError":false)"}, "a document calls the library");
    McpServer tight(standard_library(), {.time_limit = std::chrono::seconds{60}, .max_picture = 100});
    has(t, evaluate(tight, "plot(x, x, 0, 1)"), {R"("isError":true)", "more than the limit"}, "a large picture");
}
auto strings(TestContext& t) -> void {
    t.expect(json_string("a\"\\\n\t\x01") == R"("a\"\\\n\u0009\u0001")", json_string("a\"\\\n\t\x01"));
    t.expect(json_string("\xC3\xA9\xE2\x88\x91\xF0\x9D\x94\xB8") == "\"\xC3\xA9\xE2\x88\x91\xF0\x9D\x94\xB8\"", "UTF-8 is kept");
    t.expect(json_string("\xC3") == R"("\ufffd")" && json_string("\xC0\xAF") == R"("\ufffd\ufffd")" &&
                 json_string("\xED\xA0\x80") == R"("\ufffd\ufffd\ufffd")",
             "bytes that are not UTF-8");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mcp")
        .test("session", session)
        .test("tools", tools)
        .test("catalog", catalog)
        .test("wrong_messages", wrong_messages)
        .test("limits", limits)
        .test("pictures", pictures)
        .test("strings", strings)
        .run();
}
