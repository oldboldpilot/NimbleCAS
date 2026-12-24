// The implementation of nimblecas.mcp.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mcp;

import std;
import fastjson;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.catalog;
import nimblecas.execdoc;
import nimblecas.graphics;

namespace nimblecas {

namespace {

using fastjson::json_value;

constexpr auto kVersions = std::to_array<std::string_view>({"2025-06-18", "2025-03-26", "2024-11-05"});  // latest first

constexpr std::string_view kInstructions =
    "NimbleCAS is an exact computer algebra system. Find a function with search_functions, read its "
    "signature and conditions with describe_function, and compute with evaluate. Names are "
    "module.function. Numbers written in text are exact and have no size limit; the field exact of a "
    "result says whether floating-point arithmetic was used. An error is an answer: it means that "
    "NimbleCAS cannot give a correct value, so do not guess one.";

constexpr std::string_view kTools = R"json([
{"name":"search_functions","description":"Search every exported function of NimbleCAS. Ask in words, such as 'convex hull' or 'solve a stiff differential equation': synonyms, abbreviations and typing errors are understood. Returns the nearest functions, best first; those that answer only a part of the question come last. 'callable' says whether evaluate can call it.","inputSchema":{"type":"object","properties":{"query":{"type":"string","description":"One or more words, such as: matrix determinant"},"limit":{"type":"integer","minimum":1,"maximum":100,"description":"Default 15"}},"required":["query"]}},
{"name":"describe_function","description":"The full signature, description, argument kinds and reference page of a function, and of all functions with that name. For a module name, everything the module exports.","inputSchema":{"type":"object","properties":{"name":{"type":"string","description":"function, module.function, Class::member or module"}},"required":["name"]}},
{"name":"evaluate","description":"Evaluate an expression or call functions. Examples: 'bigcombinatorics.binomial(100, 50)', 'diff.differentiate(x^3, x)', 'stats.mean([1, 2, 4])', '(x + 1)^2 + x'. Lists are [a, b], a matrix is a list of rows, a polynomial is the list of its coefficients with the constant term first, text is in double quotes, a record is {name: value}. Arguments with a default, and the options of a figure, can be given by name after the others: 'plot.function(sin(x)/x, -20, 20, title = \"sinc\", y_range = [-0.5, 1])'; describe_function lists them. A graph is {edges: [[0, 1], [1, 2]]}, a quantity \"3 m/s\", a contract {spot: 100, strike: 105}. A figure of the modules plot, charts, field_plots, space_plot, diagram, control_plots and draw comes back as a PNG image; draw.overlay([figure, figure]) puts layers on one page.","inputSchema":{"type":"object","properties":{"text":{"type":"string"}},"required":["text"]}},
{"name":"run_document","description":"Execute a Markdown document whose code cells are fenced as ```nimblecas and return it as HTML with the results. A cell can call every function evaluate can, bind the results to names, and draw every plot, chart and diagram, which are embedded as SVG.","inputSchema":{"type":"object","properties":{"markdown":{"type":"string"}},"required":["markdown"]}}
])json";

auto one_line(std::string_view text) -> std::string {
    return text | std::views::filter([](char c) { return c != '\n'; }) | std::ranges::to<std::string>();
}

// A member of an object; nullopt when it is absent or `v` is not an object.
auto member(const json_value& v, const std::string& name) -> std::optional<std::reference_wrapper<const json_value>> {
    if (!v.is_object()) {
        return std::nullopt;
    }
    const auto& object = v.as_object();
    const auto found = object.find(name);
    return found == object.end() ? std::nullopt : std::optional{std::cref(found->second)};
}
auto text_member(const json_value& v, const std::string& name) -> std::optional<std::string> {
    const auto found = member(v, name);
    return found && found->get().is_string() ? std::optional{std::string{found->get().as_string()}} : std::nullopt;
}

auto error_reply(std::string_view id, int code, std::string_view message) -> std::string {
    return std::format(R"({{"jsonrpc":"2.0","id":{},"error":{{"code":{},"message":{}}}}})", id, code,
                       json_string(message));
}
auto result_reply(std::string_view id, std::string_view result) -> std::string {
    return std::format(R"({{"jsonrpc":"2.0","id":{},"result":{}}})", id, result);
}

// The length of the UTF-8 sequence at the start of `s`, 0 when it is not valid.
auto utf8_length(std::string_view s) -> std::size_t {
    const auto byte = [](char c) { return static_cast<unsigned>(static_cast<unsigned char>(c)); };
    const unsigned lead = byte(s.front());
    const std::size_t length = lead < 0x80 ? 1 : lead >= 0xC2 && lead < 0xE0 ? 2 : lead >= 0xE0 && lead < 0xF0 ? 3
                               : lead >= 0xF0 && lead < 0xF5 ? 4 : 0;
    if (length == 0 || s.size() < length ||
        !std::ranges::all_of(s.substr(1, length - 1), [&](char c) { return (byte(c) & 0xC0U) == 0x80U; })) {
        return 0;
    }
    if (length > 2) {
        const unsigned second = byte(s.at(1));
        const bool overlong = (lead == 0xE0 && second < 0xA0) || (lead == 0xF0 && second < 0x90);
        const bool surrogate = lead == 0xED && second >= 0xA0;
        const bool beyond = lead == 0xF4 && second >= 0x90;
        if (overlong || surrogate || beyond) {
            return 0;
        }
    }
    return length;
}

// Whether no floating-point number occurs in the value.
auto is_exact(const Expr& e) -> bool {
    const auto all = [](const std::vector<Expr>& parts) { return std::ranges::all_of(parts, [](const Expr& p) { return is_exact(p); }); };
    return std::visit(
        [&]<class T>(const T& node) -> bool {
            if constexpr (std::same_as<T, ConstantNode>) {
                return !std::holds_alternative<double>(node.value);
            } else if constexpr (std::same_as<T, AddNode>) {
                return all(node.terms);
            } else if constexpr (std::same_as<T, MulNode>) {
                return all(node.factors);
            } else if constexpr (std::same_as<T, PowerNode>) {
                return is_exact(node.base) && is_exact(node.exponent);
            } else if constexpr (std::same_as<T, FunctionNode>) {
                return all(node.args);
            } else {
                return true;
            }
        },
        e.node().value);
}
auto is_exact(const Value& v) -> bool {
    return std::visit(
        []<class T>(const T& x) -> bool {
            if constexpr (std::same_as<T, double> || std::same_as<T, std::complex<double>>) {
                return false;
            } else if constexpr (std::same_as<T, Graphic>) {
                return false;
            } else if constexpr (std::same_as<T, Expr>) {
                return is_exact(x);
            } else if constexpr (std::same_as<T, List>) {
                return std::ranges::all_of(x, [](const Value& item) { return is_exact(item); });
            } else if constexpr (std::same_as<T, Record>) {
                return std::ranges::all_of(x, [](const Field& f) { return is_exact(f.value); });
            } else {
                return true;
            }
        },
        v.storage());
}

auto entry_json(const CatalogEntry& e, bool callable) -> std::string {
    return std::format(R"({{"module":{},"name":{},"signature":{},"description":{},"callable":{}}})",
                       json_string(e.module_name), json_string(e.name), json_string(e.signature),
                       json_string(e.description), callable);
}
auto entry_text(const CatalogEntry& e, bool callable) -> std::string {
    return std::format("{}.{}{}\n  {}\n{}", e.module_name, e.name, callable ? "" : "  (not callable from text)",
                       e.signature, e.description.empty() ? "" : std::format("  {}\n", e.description));
}
// The functions of the library that a line of the catalogue stands for: a member function that text can call, such as
// Plot3::surface, has the name of its class there.
auto forms_of(const Library& library, const CatalogEntry& e) -> std::vector<std::reference_wrapper<const LibraryFunction>> {
    const std::string_view full{e.name};
    const auto colons = full.find("::");
    const std::string_view of_class = colons == std::string_view::npos ? std::string_view{} : full.substr(0, colons);
    const std::string_view name = colons == std::string_view::npos ? full : full.substr(colons + 2);
    std::vector<std::reference_wrapper<const LibraryFunction>> out;
    for (const LibraryFunction& f : library.functions()) {
        if (f.name == name && f.module_name == e.module_name && f.class_name == of_class) {
            out.push_back(std::cref(f));
        }
    }
    return out;
}

auto joined(const std::vector<std::string>& parts, std::string_view separator) -> std::string {
    std::string out;
    for (const auto& part : parts) {
        out += (out.empty() ? "" : std::string{separator}) + part;
    }
    return out;
}

}  // namespace

auto json_string(std::string_view text) -> std::string {
    std::string out = "\"";
    while (!text.empty()) {
        const auto length = utf8_length(text);
        const char c = text.front();
        if (length == 0) {
            out += "\\ufffd";
        } else if (c == '"' || c == '\\') {
            out += '\\';
            out += c;
        } else if (c == '\n') {
            out += "\\n";
        } else if (static_cast<unsigned char>(c) < 0x20 || c == 0x7F) {
            out += std::format("\\u{:04x}", static_cast<unsigned>(static_cast<unsigned char>(c)));
        } else {
            out += text.substr(0, length);
        }
        text.remove_prefix(std::max<std::size_t>(length, 1));
    }
    return out + "\"";
}

McpServer::McpServer(const Library& library, McpOptions options) : library_(library), options_(options) {}

auto McpServer::limited(std::function<Outcome()> work) -> Outcome {
    if (running_->load() >= options_.max_abandoned) {
        return {.text = "Earlier calls that passed their time limit are still running. Restart the server.",
                .structured = {},
                .failed = true};
    }
    // The state that the caller and the worker share; whoever finds the other gone does the counting.
    struct Shared {
        std::mutex lock;
        std::condition_variable ready;
        std::optional<Outcome> outcome;
        bool given_up{false};
    };
    const auto shared = std::make_shared<Shared>();
    std::thread([shared, work = std::move(work), running = running_] {
        Outcome outcome;
        try {
            outcome = work();
        } catch (const std::exception& e) {  // such as std::bad_alloc, from the standard library
            outcome = {.text = std::format("The computation failed: {}", e.what()), .structured = {}, .failed = true};
        }
        const std::scoped_lock hold(shared->lock);
        shared->outcome = std::move(outcome);
        if (shared->given_up) {
            running->fetch_sub(1);
        }
        shared->ready.notify_one();
    }).detach();
    std::unique_lock hold(shared->lock);
    if (shared->ready.wait_for(hold, options_.time_limit, [&] { return shared->outcome.has_value(); })) {
        const std::size_t room = shared->outcome->document ? std::max(options_.max_result, options_.max_picture)
                                                           : options_.max_result;
        if (shared->outcome->text.size() + shared->outcome->structured.size() > room ||
            shared->outcome->picture.size() > options_.max_picture) {
            return {.text = std::format("The result has {} bytes, more than the limit.",
                                        shared->outcome->text.size() + shared->outcome->picture.size()),
                    .structured = {},
                    .failed = true};
        }
        return std::move(*shared->outcome);
    }
    shared->given_up = true;
    running_->fetch_add(1);
    return {.text = std::format("No result within {}. The problem may be too large for this method.",
                                options_.time_limit),
            .structured = {},
            .failed = true};
}

auto McpServer::evaluate(const std::string& text) -> Outcome {
    return limited([text, library = library_]() -> Outcome {
        const auto value = library.get().evaluate(text);
        if (!value) {
            return {.text = value.error().message, .structured = {}, .failed = true};
        }
        const auto shown = value->to_string();
        Outcome out{.text = shown,
                    .structured = std::format(R"({{"value":{},"kind":{},"exact":{}}})", json_string(shown),
                                              json_string(value->kind()), is_exact(*value)),
                    .failed = false};
        if (const auto graphic = value->get<Graphic>(); graphic && graphic->scene) {
            const auto png = graphics::to_png(*graphic->scene);
            if (!png) {
                return {.text = "the graphic cannot be drawn", .structured = {}, .failed = true};
            }
            out.picture = graphics::base64(*png);
        }
        return out;
    });
}

auto McpServer::search(std::string_view query, std::size_t limit) const -> Outcome {
    std::vector<std::string> texts;
    std::vector<std::string> objects;
    for (const auto& [entry, score] : catalog_search(query, limit)) {
        const bool callable = !forms_of(library_, entry).empty();
        texts.push_back(entry_text(entry, callable));
        objects.push_back(entry_json(entry, callable));
    }
    return {.text = texts.empty() ? "No word of this question is known here. Try other words."
                                  : joined(texts, "\n"),
            .structured = std::format(R"({{"functions":[{}]}})", joined(objects, ",")),
            .failed = false};
}

auto McpServer::describe(std::string_view name) const -> Outcome {
    std::vector<CatalogEntry> entries;
    std::string header;
    if (const auto found = catalog_module(name)) {
        header = std::format("Module {}: {}\nReference: {}\n\n", found->name, found->summary, found->reference);
        entries = catalog_of(name) | std::ranges::to<std::vector>();
    } else {
        // The module is the part before the last dot of a name that has one.
        const auto dot = name.rfind('.');
        const auto bare = dot == std::string_view::npos ? name : name.substr(dot + 1);
        entries = catalog_lookup(bare);
        for (const LibraryFunction& f : library_.get().functions()) {
            const std::string member = f.class_name + "::" + f.name;
            if (f.name == bare && !f.class_name.empty() && !std::ranges::contains(entries, member, [](const CatalogEntry& e) { return std::string{e.name}; })) {
                entries.append_range(catalog_lookup(member));
            }
        }
        if (dot != std::string_view::npos) {
            std::erase_if(entries, [&](const CatalogEntry& e) { return e.module_name != name.substr(0, dot); });
        }
    }
    if (entries.empty()) {
        return {.text = std::format("There is no function or module {}. Use search_functions.", name),
                .structured = {},
                .failed = true};
    }
    std::vector<std::string> texts;
    std::vector<std::string> objects;
    for (const auto& entry : entries) {
        const auto forms = forms_of(library_, entry);
        const bool callable = !forms.empty();
        std::string text = entry_text(entry, callable);
        if (header.empty()) {
            for (const LibraryFunction& f : forms) {
                const auto kinds = f.parameters | std::views::transform([](auto kind) { return std::string{kind}; }) |
                                   std::ranges::to<std::vector>();
                text += std::format("  call: {}.{}({})\n", f.module_name, f.name, kinds.empty() ? "" : "<" + joined(kinds, ">, <") + ">");
                if (!f.options.empty()) {
                    text += std::format("  by name: {}\n", joined(f.options, "; "));
                }
            }
            if (const auto owner = catalog_module(entry.module_name); owner && !owner->reference.empty()) {
                text += std::format("  reference: {}\n", owner->reference);
            }
        }
        texts.push_back(std::move(text));
        objects.push_back(entry_json(entry, callable));
    }
    return {.text = header + joined(texts, "\n"),
            .structured = std::format(R"({{"functions":[{}]}})", joined(objects, ",")),
            .failed = false};
}

auto McpServer::handle(std::string_view message) -> std::optional<std::string> {
    if (message.size() > options_.max_message) {
        return error_reply("null", -32600, "the message is too large");
    }
    fastjson::parser reader{message};
    const auto document = reader.parse();
    if (!document) {
        return error_reply("null", -32700, "the message is not valid JSON");
    }
    const json_value& request = *document;
    std::string id = "null";
    const auto id_member = member(request, "id");
    if (id_member && id_member->get().is_string()) {
        id = json_string(id_member->get().as_string());
    } else if (id_member && id_member->get().is_number()) {
        const double number = id_member->get().as_number();
        id = std::floor(number) == number && std::abs(number) < 9e15
                 ? std::format("{}", static_cast<std::int64_t>(number))
                 : std::format("{}", number);
    }
    const auto method = text_member(request, "method");
    const bool valid_id = !id_member || id != "null";
    if (!method || text_member(request, "jsonrpc") != "2.0" || !valid_id) {
        // A response to a request, which this server never makes, is ignored.
        const bool response = !method && request.is_object() && (member(request, "result") || member(request, "error"));
        return response ? std::nullopt : std::optional{error_reply(id, -32600, "not a JSON-RPC 2.0 request")};
    }
    if (!id_member) {
        return std::nullopt;  // a notification
    }

    const json_value none;
    const auto params_member = member(request, "params");
    const json_value& params = params_member ? params_member->get() : none;
    if (*method == "ping") {
        return result_reply(id, "{}");
    }
    if (*method == "initialize") {
        const auto wanted = text_member(params, "protocolVersion").value_or("");
        const auto version = std::ranges::contains(kVersions, wanted) ? wanted : std::string{kVersions.front()};
        return result_reply(
            id, std::format(R"({{"protocolVersion":{},"capabilities":{{"tools":{{}},"resources":{{}}}},)"
                            R"("serverInfo":{{"name":"nimblecas","title":"NimbleCAS","version":"1.0.0"}},"instructions":{}}})",
                            json_string(version), json_string(kInstructions)));
    }
    if (*method == "tools/list") {
        return result_reply(id, std::format(R"({{"tools":{}}})", one_line(kTools)));
    }
    if (*method == "resources/list") {
        std::vector<std::string> items;
        for (const auto& m : catalog_modules()) {
            items.push_back(std::format(R"({{"uri":{},"name":{},"description":{},"mimeType":"text/plain"}})",
                                        json_string(std::format("nimblecas://module/{}", m.name)), json_string(m.name),
                                        json_string(m.summary)));
        }
        return result_reply(id, std::format(R"({{"resources":[{}]}})", joined(items, ",")));
    }
    if (*method == "resources/read") {
        const auto uri = text_member(params, "uri").value_or("");
        constexpr std::string_view prefix = "nimblecas://module/";
        if (!uri.starts_with(prefix) || !catalog_module(std::string_view{uri}.substr(prefix.size()))) {
            return error_reply(id, -32002, "there is no such resource");
        }
        return result_reply(id, std::format(R"({{"contents":[{{"uri":{},"mimeType":"text/plain","text":{}}}]}})",
                                            json_string(uri),
                                            json_string(describe(std::string_view{uri}.substr(prefix.size())).text)));
    }
    if (*method != "tools/call") {
        return error_reply(id, -32601, std::format("there is no method {}", method->substr(0, 80)));
    }

    const auto tool = text_member(params, "name").value_or("");
    const auto arguments_member = member(params, "arguments");
    const json_value& arguments = arguments_member ? arguments_member->get() : none;
    const auto given = [&](std::string_view parameter) { return text_member(arguments, std::string{parameter}); };
    const auto missing = [&](std::string_view parameter) {
        return error_reply(id, -32602, std::format("{} needs the text argument {}", tool, parameter));
    };
    Outcome outcome;
    if (tool == "search_functions") {
        const auto query = given("query");
        if (!query) {
            return missing("query");
        }
        const auto limit = member(arguments, "limit");
        const double count = limit && limit->get().is_number() ? limit->get().as_number() : 15.0;
        outcome = search(*query, static_cast<std::size_t>(count >= 1.0 && count <= 100.0 ? count : 15.0));
    } else if (tool == "describe_function") {
        const auto name = given("name");
        if (!name) {
            return missing("name");
        }
        outcome = describe(*name);
    } else if (tool == "evaluate") {
        const auto text = given("text");
        if (!text) {
            return missing("text");
        }
        outcome = evaluate(*text);
    } else if (tool == "run_document") {
        const auto markdown = given("markdown");
        if (!markdown) {
            return missing("markdown");
        }
        outcome = limited([text = *markdown, library = library_]() -> Outcome {
            const auto html = execdoc::run_document(text, library.get());
            return html ? Outcome{.text = *html, .structured = {}, .failed = false, .document = true}
                        : Outcome{.text = std::string{to_string_view(html.error())}, .structured = {}, .failed = true};
        });
    } else {
        return error_reply(id, -32602, std::format("there is no tool {}", tool.substr(0, 80)));
    }
    const std::string picture =
        outcome.picture.empty()
            ? std::string{}
            : std::format(R"(,{{"type":"image","data":{},"mimeType":"image/png"}})", json_string(outcome.picture));
    return result_reply(id, std::format(R"({{"content":[{{"type":"text","text":{}}}{}]{}{},"isError":{}}})",
                                        json_string(outcome.text), picture,
                                        outcome.structured.empty() ? "" : R"(,"structuredContent":)", outcome.structured,
                                        outcome.failed));
}

}  // namespace nimblecas
