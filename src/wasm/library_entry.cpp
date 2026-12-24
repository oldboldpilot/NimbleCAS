// The whole of nimblecas.standard_library in the browser: text in, a value, a picture or a document
// out.
// @author Olumuyiwa Oluwasanmi
//
// scripts/build-wasm-slice.sh compiles this unit to nimblecas_library.js and nimblecas_library.wasm.
// They are large, so web/library-worker.js loads them in a worker, and web/library.js is what a page
// uses. embind gives them these functions:
//   nimblecas_evaluate(text)    one cell: values, calls and assignments; a Reply for the last value.
//                               Names stay bound for the cells that follow.
//   nimblecas_document(text)    a Markdown document with nimblecas cells, as HTML. A cell that has
//                               not changed since the last document is not run again. A Reply too.
//   nimblecas_functions()       "module.name(what each argument is)", one on a line
//   nimblecas_forget()          forgets the names and the document
//
// A Reply is {kind, text, latex, picture}. kind says what the value is ("an exact number", "a list"),
// or is "graphic", "nothing", "document" or "error"; text is the value as text, the HTML, or the
// message; latex is there for numbers and expressions, picture for graphics, as SVG.

#include <emscripten/bind.h>

import std;
import nimblecas.core;
import nimblecas.execdoc;
import nimblecas.graphics;
import nimblecas.animation;
import nimblecas.library;
import nimblecas.library.graphics;
import nimblecas.standard_library;

namespace {

namespace execdoc = nimblecas::execdoc;
using nimblecas::Graphic;
using nimblecas::MathError;
using nimblecas::Result;

struct Reply {
    std::string kind;
    std::string text;
    std::string latex;
    std::string picture;
};

struct State {
    execdoc::Session session{nimblecas::standard_library()};
    execdoc::DocumentCache cache;
};

auto state() -> State& {
    static State instance;
    return instance;
}

auto failure(MathError error, const std::string& message) -> Reply {
    return {.kind = "error", .text = message.empty() ? std::string{to_string_view(error)} : message, .latex = {}, .picture = {}};
}

auto drawn(const Graphic& graphic) -> Result<Reply> {
    const auto svg = graphic.animation ? nimblecas::animation::to_svg(*graphic.animation)
                     : graphic.scene   ? nimblecas::graphics::to_svg(*graphic.scene)
                                       : nimblecas::make_error<std::string>(MathError::domain_error);
    return svg.transform([](std::string picture) { return Reply{.kind = "graphic", .text = {}, .latex = {}, .picture = std::move(picture)}; });
}

auto shown(const execdoc::CellResult& cell) -> Result<Reply> {
    if (cell.error) {
        return failure(*cell.error, cell.message);
    }
    if (!cell.output) {
        return Reply{.kind = "nothing", .text = {}, .latex = {}, .picture = {}};
    }
    if (const auto graphic = cell.output->get<Graphic>()) {
        return drawn(*graphic);
    }
    return Reply{.kind = std::string{cell.output->kind()}, .text = cell.output->to_string(), .latex = cell.latex, .picture = {}};
}

auto evaluate(const std::string& text) -> Reply {
    return state().session.execute_cell(text).and_then(shown).or_else([](MathError e) -> Result<Reply> {
        return failure(e, {});
    }).value_or(Reply{});
}

auto document(const std::string& markdown) -> Reply {
    return execdoc::run_document(markdown, state().cache, nimblecas::standard_library())
        .transform([](std::string html) {
            return Reply{.kind = "document", .text = std::move(html), .latex = {}, .picture = {}};
        })
        .or_else([](MathError e) -> Result<Reply> { return failure(e, {}); })
        .value_or(Reply{});
}

auto functions() -> std::string {
    std::string out;
    for (const auto& f : nimblecas::standard_library().functions()) {
        out += std::format("{}.{}({})\n", f.module_name, f.name,
                           f.parameters | std::views::join_with(std::string_view{", "}) | std::ranges::to<std::string>());
    }
    return out;
}

auto forget() -> void { state() = State{}; }

}  // namespace

EMSCRIPTEN_BINDINGS(nimblecas_library) {
    emscripten::value_object<Reply>("Reply")
        .field("kind", &Reply::kind)
        .field("text", &Reply::text)
        .field("latex", &Reply::latex)
        .field("picture", &Reply::picture);
    emscripten::function("nimblecas_evaluate", evaluate);
    emscripten::function("nimblecas_document", document);
    emscripten::function("nimblecas_functions", functions);
    emscripten::function("nimblecas_forget", forget);
}
