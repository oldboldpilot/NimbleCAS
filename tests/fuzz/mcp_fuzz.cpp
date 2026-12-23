// Fuzz tests for nimblecas.mcp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import fastjson;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.library;
import nimblecas.catalog;
import nimblecas.mcp;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto sample() -> const Library& {
    static const Library library = [] {
        Library out;
        out.add("t", "echo", [](std::string_view s) { return s; });
        out.add("t", "twice", [](const BigInt& n) { return n.add(n); });
        return out;
    }();
    return library;
}
// The text at a path of object members, reading array items at "0".
auto at(const std::string& json, std::initializer_list<std::string_view> path) -> std::optional<std::string> {
    const auto document = fastjson::parser{json}.parse();
    if (!document) {
        return std::nullopt;
    }
    auto here = std::cref(*document);
    for (const auto name : path) {
        if (here.get().is_array() && !here.get().as_array().empty()) {
            here = std::cref(here.get().as_array().front());
            continue;
        }
        if (!here.get().is_object() || !here.get().as_object().contains(std::string{name})) {
            return std::nullopt;
        }
        here = std::cref(here.get().as_object().at(std::string{name}));
    }
    return here.get().is_string() ? std::optional{std::string{here.get().as_string()}} : std::nullopt;
}
auto is_ascii(const std::string& s) -> bool {
    return std::ranges::all_of(s, [](char c) { return static_cast<unsigned char>(c) < 0x80; });
}

// The literal is one line of JSON, and reads back as the text when that is ASCII.
auto literal(const std::string& text) -> fuzz::Verdict {
    const auto json = json_string(text);
    if (json.contains('\n') || !fastjson::parser{json}.parse()) {
        return "not a line of JSON: " + json;
    }
    const auto back = at("{\"a\":" + json + "}", {"a"});
    return holds(back && (!is_ascii(text) || *back == text), "reads back differently: " + json);
}
// Any bytes get at most one line, which is valid JSON.
auto any_message(const std::string& text) -> fuzz::Verdict {
    McpServer server(sample());
    const auto reply = server.handle(text);
    return holds(!reply || (!reply->contains('\n') && fastjson::parser{*reply}.parse().has_value()),
                 "the reply is not a line of JSON");
}
// A valid request with some bytes changed.
auto damaged(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::string text =
        R"json({"jsonrpc":"2.0","id":5,"method":"tools/call","params":{"name":"evaluate","arguments":{"text":"t.twice(4)"}}})json";
    const auto changes = fuzz::integers(1, 3).draw(source);
    constexpr std::string_view bytes = "{}[]\",:0x\\ ";
    for (std::int64_t i = 0; i < changes; ++i) {
        const auto position = static_cast<std::size_t>(fuzz::integers(0, std::ranges::ssize(text) - 1).draw(source));
        text.at(position) = bytes.at(static_cast<std::size_t>(fuzz::integers(0, std::ranges::ssize(bytes) - 1).draw(source)));
    }
    return any_message(text);
}
// The text of a call arrives unchanged, the id comes back, and the result is that of the library.
auto round_trip(const std::string& text, const BigInt& n, std::int64_t id) -> fuzz::Verdict {
    McpServer server(sample());
    const auto ask = [&](const std::string& expression) {
        return server.handle(std::format(
            R"({{"jsonrpc":"2.0","id":{},"method":"tools/call","params":{{"name":"evaluate","arguments":{{"text":{}}}}}}})",
            id, json_string(expression)));
    };
    const auto twice = ask("t.twice(" + n.to_string() + ")");
    if (!twice || at(*twice, {"result", "structuredContent", "value"}) != n.add(n).to_string() ||
        !twice->contains(std::format("\"id\":{},", id)) || !twice->contains("\"exact\":true")) {
        return "a number is changed: " + twice.value_or("");
    }
    if (!is_ascii(text)) {
        return fuzz::pass();
    }
    const auto quoted = Value{text}.to_string();
    const auto echo = ask("t.echo(" + quoted + ")");
    return holds(echo && at(*echo, {"result", "content", "0", "text"}) == quoted && server.abandoned() == 0,
                 "text is changed: " + echo.value_or(""));
}
// Every declaration of the catalogue can be described and searched for, in valid JSON.
auto documented(std::int64_t position) -> fuzz::Verdict {
    const auto all = catalog_entries();
    const auto entry = *std::ranges::next(all.begin(), position % std::ranges::ssize(all));
    McpServer server(sample());
    const auto ask = [&](std::string_view tool, std::string_view parameter, const std::string& value) {
        return server.handle(std::format(
                                 R"({{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"{}","arguments":{{"{}":{}}}}}}})",
                                 tool, parameter, json_string(value)))
            .value_or("");
    };
    const auto described = ask("describe_function", "name", std::format("{}.{}", entry.module_name, entry.name));
    const auto found = ask("search_functions", "query", std::string{entry.name});
    return holds(at(described, {"result", "structuredContent", "functions", "0", "name"}) == entry.name &&
                     fastjson::parser{found}.parse().has_value() && found.contains("\"isError\":false"),
                 std::format("{}.{}: {}", entry.module_name, entry.name, described.substr(0, 200)));
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto strings = Arbitrary<std::string>::make();
    const auto seeds = Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.mcp", 400)
        .function("json_string", literal, strings)
        .law("McpServer::handle: any bytes", any_message, strings)
        .law("McpServer::handle: a damaged request", damaged, seeds)
        .law("McpServer::handle, abandoned: text and numbers arrive unchanged", round_trip, strings,
             Arbitrary<BigInt>::make(), fuzz::integers(-1'000'000'000'000, 1'000'000'000'000))
        .law("McpServer::handle: every declaration is described", documented, fuzz::integers(0, 1'000'000))
        .run();
}
