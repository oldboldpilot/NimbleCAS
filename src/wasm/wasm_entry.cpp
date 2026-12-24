// NimbleCAS WebAssembly entry surface — the real symbolic + linear-algebra engine in the
// browser.
// @author Olumuyiwa Oluwasanmi
//
// The symbolic and linear-algebra modules, compiled with em++ (scripts/build-wasm-slice.sh,
// docs/architecture/wasm-build.md), behind three functions that embind gives to the `web/`
// front-end under the same names:
//   nimblecas_eval_latex(text)                     parse, simplify, LaTeX
//   nimblecas_matrix_det_latex(text)               the exact determinant of "a,b;c,d", LaTeX
//   nimblecas_sample_function_json(text, x0, x1, n)   points of y = f(x) for a plot, JSON
// embind converts a JavaScript string to a std::string and back, so no memory changes hands.
//
// They run the same exact engine as the native build. A failure comes back as a LaTeX \text{...}
// marker, or as {"error": "..."} from the sampler: never as a guess.

#include <emscripten/bind.h>

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.simplify;
import nimblecas.latex;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.evalnum;

using nimblecas::ConstantNode;
using nimblecas::eval_double;
using nimblecas::Expr;
using nimblecas::make_error;
using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::parse;
using nimblecas::Rational;
using nimblecas::Result;
using nimblecas::simplify;
using nimblecas::to_latex;

namespace {

auto eval_latex(const std::string& text) -> std::string {
    const auto parsed = parse(text);
    if (!parsed) {
        return R"(\text{parse error})";
    }
    return simplify(*parsed)
        .transform([](const Expr& e) { return to_latex(e); })
        .value_or(R"(\text{cannot evaluate})");
}

// The value of a constant leaf. A symbol, an unreduced expression or a double is no exact cell.
auto expr_to_rational(const Expr& e) -> Result<Rational> {
    const auto& node = e.node().value;
    if (!std::holds_alternative<ConstantNode>(node)) {
        return make_error<Rational>(MathError::domain_error);
    }
    return std::visit(
        [](const auto& v) -> Result<Rational> {
            using V = std::decay_t<decltype(v)>;
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return Rational::from_int(v);
            } else if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                return Rational::from_int(v.first).divide(Rational::from_int(v.second));
            } else {
                return make_error<Rational>(MathError::not_implemented);
            }
        },
        std::get<ConstantNode>(node).value);
}

auto trimmed(std::string_view text) -> std::string_view {
    const auto first = text.find_first_not_of(' ');
    return first == std::string_view::npos
               ? std::string_view{}
               : text.substr(first, text.find_last_not_of(' ') + 1 - first);
}

auto parse_cell(std::string_view text) -> Result<Rational> {
    return parse(trimmed(text)).and_then(simplify).and_then(expr_to_rational);
}

// "a,b;c,d": rows between semicolons, cells between commas, each cell an expression that reduces
// to an exact rational, such as "1/2 + 1/3".
auto parse_matrix(std::string_view text) -> Result<Matrix> {
    if (text.empty()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    std::vector<std::vector<Rational>> rows;
    for (const auto row : std::views::split(text, ';')) {
        if (row.empty()) {
            return make_error<Matrix>(MathError::domain_error);
        }
        auto& cells = rows.emplace_back();
        for (const auto cell : std::views::split(row, ',')) {
            const auto value = parse_cell(std::string_view{cell});
            if (!value) {
                return make_error<Matrix>(value.error());
            }
            cells.push_back(*value);
        }
    }
    return Matrix::from_rows(std::move(rows));
}

auto matrix_det_latex(const std::string& text) -> std::string {
    const auto matrix = parse_matrix(text);
    if (!matrix) {
        return R"(\text{matrix error})";
    }
    const auto det = matrix->determinant();
    if (!det) {
        return R"(\text{determinant error})";
    }
    return Expr::rational(det->numerator(), det->denominator())
        .transform([](const Expr& e) { return to_latex(e); })
        .value_or(R"(\text{overflow})");
}

// {"points":[[x,y],...]} at n points evenly spaced on [x0, x1], the `points` of a PlotSpec series.
// The variable is "x". A point where f has no finite value is left out.
auto sample_function_json(const std::string& text, double x0, double x1, int n) -> std::string {
    if (n < 1) {
        return R"({"error":"n must be >= 1"})";
    }
    if (!std::isfinite(x0) || !std::isfinite(x1)) {
        return R"({"error":"non-finite range"})";
    }
    const auto parsed = parse(text);
    if (!parsed) {
        return R"({"error":"parse error"})";
    }
    std::string points;
    for (const int i : std::views::iota(0, n)) {
        const double x =
            n == 1 ? x0
                   : x0 + (x1 - x0) * (static_cast<double>(i) / static_cast<double>(n - 1));
        const auto y = eval_double(*parsed, "x", x);
        if (y && std::isfinite(*y)) {
            points += std::format("{}[{},{}]", points.empty() ? "" : ",", x, *y);
        }
    }
    if (points.empty()) {
        return R"({"error":"no finite samples: unbound variable, domain error, or non-finite result"})";
    }
    return std::format(R"({{"points":[{}]}})", points);
}

}  // namespace

EMSCRIPTEN_BINDINGS(nimblecas) {
    emscripten::function("nimblecas_eval_latex", eval_latex);
    emscripten::function("nimblecas_matrix_det_latex", matrix_det_latex);
    emscripten::function("nimblecas_sample_function_json", sample_function_json);
}
