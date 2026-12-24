// Fuzz tests for nimblecas.mcp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import fastjson;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.catalog;
import nimblecas.mcp;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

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

// Any text for any tool that reads the catalogue gets an answer that is short, and points somewhere when it is one.
auto any_question(const std::string& text, std::int64_t tool) -> fuzz::Verdict {
    constexpr auto tools = std::to_array<std::pair<std::string_view, std::string_view>>(
        {{"list_features", "of"}, {"find_similar", "text"}, {"read_reference", "topic"}, {"search_functions", "query"}});
    const auto& [name, parameter] = tools.at(static_cast<std::size_t>(tool));
    McpServer server(sample());
    const auto reply = server.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"{}","arguments":{{"{}":{}}}}}}})", name,
                                                 parameter, json_string(text)))
                           .value_or("");
    const auto answer = at(reply, {"result", "content", "0", "text"});
    if (!answer || reply.contains('\n')) {
        return "no answer in one line: " + reply.substr(0, 200);
    }
    return holds(answer->size() < 40'000 && (reply.contains("\"isError\":true") || answer->contains("Next: ") || answer->size() < 100),
                 std::format("{} characters: {}", answer->size(), answer->substr(0, 200)));
}
// Words of the library in any order.
auto words_of(std::uint64_t seed) -> std::string {
    fuzz::Source source(seed);
    const auto all = catalog_entries();
    std::string out;
    const auto count = fuzz::integers(1, 6).draw(source);
    for (std::int64_t i = 0; i < count; ++i) {
        const auto& entry = *std::ranges::next(all.begin(), fuzz::integers(0, std::ranges::ssize(all) - 1).draw(source));
        out += std::format("{} ", i % 2 == 0 ? entry.name : entry.description.substr(0, 40));
    }
    return out;
}
// Each page can be read as a whole, and each section of it by its title. What the outline names is there.
auto every_section(std::int64_t position) -> fuzz::Verdict {
    const auto modules = catalog_modules();
    const auto module = *std::ranges::next(modules.begin(), position % std::ranges::ssize(modules));
    McpServer server(sample());
    const auto whole = at(server.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"resources/read","params":{{"uri":"nimblecas://reference/{}"}}}})",
                                                    module.name))
                              .value_or(""),
                          {"result", "contents", "0", "text"});
    const auto outline = server.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"read_reference","arguments":{{"topic":"{}"}}}}}})", module.name))
                             .value_or("");
    const auto document = fastjson::parser{outline}.parse();
    if (!whole || !document || outline.contains("\"isError\":true")) {
        return std::format("no page of {}", module.name);
    }
    std::size_t covered = 0;
    const auto& titles = document->as_object().at("result").as_object().at("structuredContent").as_object().at("sections").as_array();
    for (const auto& title : titles) {
        const auto text = at(server.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"read_reference","arguments":{{"topic":"{}","section":{}}}}}}})",
                                                       module.name, json_string(title.as_string())))
                                 .value_or(""),
                             {"result", "content", "0", "text"})
                              .value_or("");
        if (!text.contains(std::format("# {}", std::string_view{title.as_string()}))) {
            return std::format("{} / {}: {}", module.name, std::string_view{title.as_string()}, text.substr(0, 200));
        }
        covered += text.size();
    }
    return holds(covered + 20'000 > whole->size() || titles.size() < 2, std::format("{}: {} of {} characters", module.name, covered, whole->size()));
}
// An area and its modules say the same: each module of an area is in the list of the area, and has features.
auto areas_and_modules(std::int64_t position) -> fuzz::Verdict {
    const auto areas = catalog_areas();
    const auto area = *std::ranges::next(areas.begin(), position % std::ranges::ssize(areas));
    McpServer server(sample());
    const auto features = [&](std::string_view of) {
        return server.handle(std::format(R"({{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{{"name":"list_features","arguments":{{"of":{}}}}}}})", json_string(of)))
            .value_or("");
    };
    const auto listed = features(area.name);
    for (const auto module : area.modules) {
        if (!listed.contains(std::format("\"module\":\"{}\"", module)) || !features(module).contains(std::format("\"area\":{}", json_string(area.name)))) {
            return std::format("{} in {}", module, area.name);
        }
    }
    return fuzz::pass();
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
        .law("McpServer::handle: any text for the tools of the catalogue", any_question, strings, fuzz::integers(0, 3))
        .law("McpServer::handle: words of the library", [](std::uint64_t seed, std::int64_t tool) { return any_question(words_of(seed), tool); }, seeds,
             fuzz::integers(0, 3))
        .law("McpServer::handle: every section of a page", every_section, fuzz::integers(0, 1'000'000))
        .law("McpServer::handle: areas and modules", areas_and_modules, fuzz::integers(0, 1'000'000))
        .run();
}
