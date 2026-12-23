// Programs that run the kernels of nimblecas.jit on a GPU and compare them with its CPU
// evaluation, for random expressions. scripts/verify-generated.sh compiles and runs both.
// @author Olumuyiwa Oluwasanmi
//
//   jit_cases <seed> <expressions> <directory>
//
// writes jit_cases.cu and jit_cases.py. Each evaluates every expression at the same points. The
// allowance for a difference is a running error bound; a point where that bound cannot decide,
// next to the edge of a domain say, is left out.

import std;
import nimblecas.core;
import nimblecas.jit;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

constexpr std::size_t kPoints = 64;
constexpr double kRound = 8.0 * std::numeric_limits<double>::epsilon();  // of one operation or function
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
using Point = std::array<double, 2>;

enum class Kind : std::uint8_t { constant, x, y, sum, product, power, function };

struct Node {
    Kind kind = Kind::constant;
    double value = 0.0;
    std::string function;
    std::vector<Node> args;
};

// A value with a bound on what rounding may have done to it. `clear` is false when the bound does
// not settle the outcome; `refused` is set when a logarithm or a root had no value.
struct Bounded {
    double value = 0.0;
    double error = 0.0;
    bool clear = true;
    bool refused = false;
};

auto apply(std::string_view f, double x) -> double {
    if (f == "sin") return std::sin(x);
    if (f == "cos") return std::cos(x);
    if (f == "tan") return std::tan(x);
    if (f == "exp") return std::exp(x);
    if (f == "ln") return std::log(x);
    if (f == "sqrt") return std::sqrt(x);
    if (f == "abs") return std::abs(x);
    if (f == "sinh") return std::sinh(x);
    if (f == "cosh") return std::cosh(x);
    return std::tanh(x);
}

// An upper bound on the slope at x.
auto slope(std::string_view f, double x) -> double {
    if (f == "tan") return 1.0 + std::tan(x) * std::tan(x);
    if (f == "exp") return std::exp(x);
    if (f == "ln") return 1.0 / std::abs(x);
    if (f == "sqrt") return 0.5 / std::sqrt(std::abs(x));
    if (f == "sinh" || f == "cosh") return std::cosh(x);
    return 1.0;
}

auto unclear() -> Bounded { return {.clear = false}; }

// The result of an operation whose operands contribute `carried` to its error.
auto rounded(double value, double carried, bool refused) -> Bounded {
    if (!std::isfinite(value)) {
        return {.value = value, .refused = refused};
    }
    const double error = carried + kRound * std::abs(value) + std::numeric_limits<double>::denorm_min();
    return {.value = value, .error = error, .clear = std::abs(value) < 1e300 && error < 1e300, .refused = refused};
}

auto call(std::string_view f, const Bounded& a) -> Bounded {
    const double low = a.value - a.error;
    const double high = a.value + a.error;
    if (f == "sqrt" ? high < 0.0 : f == "ln" && high <= 0.0) {
        return {.refused = true};
    }
    if (f == "sqrt" ? low < 0.0 : f == "ln" && low <= 0.0) {
        return unclear();
    }
    const double value = apply(f, a.value);
    if (!std::isfinite(value) || a.error == 0.0) {
        return rounded(value, 0.0, a.refused);
    }
    // Twice the steepest slope seen, where the interval is short enough for that to be a bound.
    const double carried = 2.0 * std::max({slope(f, low), slope(f, a.value), slope(f, high)}) * a.error;
    return a.error <= 1e-3 && carried < 1e-3 * (1.0 + std::abs(value)) ? rounded(value, carried, a.refused)
                                                                      : unclear();
}

auto power(const Bounded& a, const Bounded& b) -> Bounded {
    const bool refused = a.refused || b.refused;
    const double value = std::pow(a.value, b.value);
    if (a.error == 0.0 && b.error == 0.0) {
        return rounded(value, 0.0, refused);
    }
    const double low = a.value - a.error;
    const double high = a.value + a.error;
    const bool whole = b.error == 0.0 && b.value == std::trunc(b.value);
    if (!std::isfinite(value) || !(low > 0.0 || (whole && (high < 0.0 || b.value >= 1.0)))) {
        return unclear();
    }
    double carried = 0.0;
    for (const double end : {low, high}) {
        const double by_base = a.error == 0.0 ? 0.0 : std::abs(b.value * std::pow(end, b.value - 1.0)) * a.error;
        const double by_exponent = b.error == 0.0 ? 0.0 : std::abs(value * std::log(end)) * b.error;
        carried = std::max(carried, 2.0 * (by_base + by_exponent));
    }
    return carried < 1e-3 * (1.0 + std::abs(value)) ? rounded(value, carried, refused) : unclear();
}

auto evaluate(const Node& node, const Point& at) -> Bounded {
    if (node.kind == Kind::constant) return {.value = node.value};
    if (node.kind == Kind::x) return {.value = at[0]};
    if (node.kind == Kind::y) return {.value = at[1]};
    const Bounded a = evaluate(node.args.front(), at);
    if (!a.clear) return unclear();
    if (node.kind == Kind::function) return call(node.function, a);
    const Bounded b = evaluate(node.args.back(), at);
    if (!b.clear) return unclear();
    const bool refused = a.refused || b.refused;
    if (node.kind == Kind::sum) return rounded(a.value + b.value, a.error + b.error, refused);
    // Infinity times something near zero, or to a power near zero.
    if (!(std::isfinite(a.value) && std::isfinite(b.value)) && (a.error > 0.0 || b.error > 0.0)) return unclear();
    if (node.kind == Kind::power) return power(a, b);
    return rounded(a.value * b.value,
                   std::abs(a.value) * b.error + std::abs(b.value) * a.error + a.error * b.error, refused);
}

auto expression(const Node& node) -> Expr {
    switch (node.kind) {
        case Kind::constant: return Expr::real(node.value);
        case Kind::x: return Expr::symbol("x");
        case Kind::y: return Expr::symbol("y");
        case Kind::function: return Expr::apply(node.function, {expression(node.args.front())});
        case Kind::sum: return Expr::sum({expression(node.args.front()), expression(node.args.back())});
        case Kind::product: return Expr::product({expression(node.args.front()), expression(node.args.back())});
        case Kind::power: break;
    }
    return Expr::power(expression(node.args.front()), expression(node.args.back()));
}

auto constant(double v) -> Node { return {.kind = Kind::constant, .value = v}; }

class Generator {
public:
    explicit Generator(std::uint64_t seed) : engine_(seed) {}

    auto node(int depth) -> Node {
        static constexpr std::array<std::string_view, 10> kFunctions{"sin",  "cos", "tan",  "exp",  "ln",
                                                                     "sqrt", "abs", "sinh", "cosh", "tanh"};
        if (depth == 0 || below(6) == 0) {
            switch (below(3)) {
                case 0: return {.kind = Kind::x};
                case 1: return {.kind = Kind::y};
                default: return constant(below(2) == 0 ? static_cast<double>(below(7)) - 3.0 : real());
            }
        }
        const std::size_t choice = below(10);
        if (choice < 5) {
            return {.kind = Kind::function,
                    .function = std::string{kFunctions.at(below(kFunctions.size()))},
                    .args = {node(depth - 1)}};
        }
        const Kind kind = choice < 7 ? Kind::sum : choice < 9 ? Kind::product : Kind::power;
        return {.kind = kind, .args = {node(depth - 1), node(depth - 1)}};
    }

    auto point() -> Point { return {coordinate(), coordinate()}; }

private:
    auto below(std::size_t n) -> std::size_t { return static_cast<std::size_t>(engine_() % n); }
    auto real() -> double { return 4.0 * static_cast<double>(engine_() >> 11U) * 0x1p-53 - 2.0; }
    auto coordinate() -> double {
        static constexpr std::array kEdges{0.0, -0.0, 1.0, -1.0, 1e-300, 1e300, -1e300, 5e-324, 710.0, -750.0};
        return below(5) == 0 ? kEdges.at(below(kEdges.size())) : 2.0 * real();
    }

    std::mt19937_64 engine_;
};

// 5/4 to the power sin(x + 5/4 to the power sin(x + ...)): each level keeps one more operand waiting.
auto tower(int levels) -> Node {
    Node out{.kind = Kind::y};
    for (int i = 0; i < levels; ++i) {
        Node inner{.kind = Kind::sum, .args = {Node{.kind = Kind::x}, std::move(out)}};
        out = {.kind = Kind::power,
               .args = {constant(1.25), Node{.kind = Kind::function, .function = "sin", .args = {std::move(inner)}}}};
    }
    return out;
}

struct Case {
    std::string name;
    std::string cuda;
    std::string triton;
    std::vector<double> want;    // NaN where there is no value
    std::vector<double> margin;  // negative where the point is left out
};

auto make_case(const Node& node, const std::string& name, std::span<const Point> points) -> Result<Case> {
    static constexpr std::array<std::string_view, 2> kNames{"x", "y"};
    return jit::FlatPolishProgram::compile(expression(node), kNames)
        .and_then([&](const jit::FlatPolishProgram& program) {
            return program.to_cuda_source(name).and_then([&](const std::string& cuda) {
                return program.to_triton_source(name).transform([&](const std::string& triton) {
                    Case out{name, cuda, triton, {}, {}};
                    for (const Point& p : points) {
                        const auto value = program.eval(p);
                        const Bounded bound = evaluate(node, p);
                        // Simplification may have removed a refusal: then nothing is compared.
                        const bool same =
                            bound.clear && value.has_value() == (std::isfinite(bound.value) && !bound.refused);
                        out.want.push_back(value.value_or(kNaN));
                        out.margin.push_back(!same ? -1.0 : value ? 4.0 * bound.error : 0.0);
                    }
                    return out;
                });
            });
        });
}

auto listed(std::span<const double> values, std::string_view nan) -> std::string {
    std::string out;
    for (const double v : values) {
        out += std::isnan(v) ? std::string{nan} : std::format("{:.17e}", v);
        out += ", ";
    }
    return out;
}

auto column(std::span<const Point> points, std::size_t which) -> std::vector<double> {
    return points | std::views::transform([which](const Point& p) { return p.at(which); }) |
           std::ranges::to<std::vector>();
}

auto cuda_program(std::span<const Case> cases, std::span<const Point> points) -> std::string {
    std::string out = "#include <cmath>\n#include <cstdio>\n#include <span>\n\n";
    for (const Case& c : cases) {
        out += c.cuda + "\n";
    }
    out += std::format("__managed__ double at_x[{0}] = {{{1}}};\n__managed__ double at_y[{0}] = {{{2}}};\n"
                       "__managed__ double result[{0}];\n__managed__ cuda::std::span<const double> columns[2];\n\n",
                       points.size(), listed(column(points, 0), "NAN"), listed(column(points, 1), "NAN"));
    out += R"(// Whether the kernel ran and wrote `want`, NaN for NaN, within the margins.
bool agrees(cudaError_t launched, std::span<const double> want, std::span<const double> margin, int which) {
    if (launched != cudaSuccess || cudaDeviceSynchronize() != cudaSuccess) {
        std::fprintf(stderr, "case %d did not run\n", which);
        return false;
    }
    for (std::size_t i = 0; i < want.size(); ++i) {
        if (margin[i] < 0.0) continue;
        const bool good = std::isnan(want[i]) ? std::isnan(result[i]) : std::abs(result[i] - want[i]) <= margin[i];
        if (!good) {
            std::fprintf(stderr, "case %d at (%.17g, %.17g): %.17g instead of %.17g, allowance %.3g\n", which,
                         at_x[i], at_y[i], result[i], want[i], margin[i]);
            return false;
        }
    }
    return true;
}

int main() {
    columns[0] = at_x;
    columns[1] = at_y;
    int wrong = 0;
)";
    for (const auto& [i, c] : std::views::enumerate(cases)) {
        out += std::format("    {{\n        static const double want[] = {{{}}};\n"
                           "        static const double margin[] = {{{}}};\n"
                           "        for (double& r : result) r = 42.0;\n        {}<<<2, {}>>>(columns, result);\n"
                           "        wrong += !agrees(cudaGetLastError(), want, margin, {});\n    }}\n",
                           listed(c.want, "NAN"), listed(c.margin, "NAN"), c.name, (points.size() + 1) / 2, i);
    }
    return out + "    return wrong == 0 ? 0 : 1;\n}\n";
}

auto triton_program(std::span<const Case> cases, std::span<const Point> points) -> std::string {
    std::string out = "import math\nimport sys\n\nimport torch\n\nnan = float(\"nan\")\n\n";
    for (const Case& c : cases) {
        out += c.triton + "\n\n";
    }
    out += std::format("at_x = [{}]\nat_y = [{}]\ncases = [\n", listed(column(points, 0), "nan"),
                       listed(column(points, 1), "nan"));
    for (const Case& c : cases) {
        out += std::format("    ({}, [{}], [{}]),\n", c.name, listed(c.want, "nan"), listed(c.margin, "nan"));
    }
    return out + R"(]
x = torch.tensor(at_x, dtype=torch.float64, device="cuda")
y = torch.tensor(at_y, dtype=torch.float64, device="cuda")
wrong = 0
for number, (kernel, want, margin) in enumerate(cases):
    result = torch.full_like(x, 42.0)
    kernel[(2,)](x, y, result, len(at_x), BLOCK_SIZE=len(at_x) // 2)
    for i, r in enumerate(result.tolist()):
        if margin[i] < 0.0:
            continue
        good = math.isnan(r) if math.isnan(want[i]) else abs(r - want[i]) <= margin[i]
        if not good:
            print("case {} at ({!r}, {!r}): {!r} instead of {!r}, allowance {:.3g}".format(
                number, at_x[i], at_y[i], r, want[i], margin[i]), file=sys.stderr)
            wrong += 1
            break
raise SystemExit(1 if wrong else 0)
)";
}

auto number(std::string_view text) -> std::optional<std::uint64_t> {
    std::uint64_t out = 0;
    for (const char c : text) {
        if (c < '0' || c > '9' || out > std::numeric_limits<std::uint64_t>::max() / 10 - 1) {
            return std::nullopt;
        }
        out = 10 * out + static_cast<std::uint64_t>(c - '0');
    }
    return text.empty() ? std::nullopt : std::optional{out};
}

}  // namespace

auto main(int argc, char** argv) -> int {
    const std::vector<std::string_view> words(argv, argv + argc);
    const auto seed = words.size() == 4 ? number(words.at(1)) : std::nullopt;
    const auto count = words.size() == 4 ? number(words.at(2)) : std::nullopt;
    if (!seed || !count || *count > 1000) {
        std::println(std::cerr, "usage: jit_cases <seed> <expressions, at most 1000> <directory>");
        return 2;
    }
    Generator generator(*seed);
    std::vector<Point> points;
    for (std::size_t i = 0; i < kPoints; ++i) {
        points.push_back(generator.point());
    }
    std::vector<Case> cases;
    const auto add = [&](const Node& node) {
        return make_case(node, std::format("jit_case_{}", cases.size()), points)
            .transform([&](Case made) { cases.push_back(std::move(made)); })
            .has_value();
    };
    // The case that a stack of a fixed size would break.
    if (!add(tower(100))) {
        std::println(std::cerr, "jit_cases: the tower does not compile");
        return 1;
    }
    for (std::uint64_t i = 0; i < *count; ++i) {
        static_cast<void>(add(generator.node(5)));  // an expression without a value everywhere is dropped
    }
    std::size_t values = 0;
    std::size_t refusals = 0;
    for (const Case& c : cases) {
        for (const auto& [want, margin] : std::views::zip(c.want, c.margin)) {
            values += static_cast<std::size_t>(margin >= 0.0 && !std::isnan(want));
            refusals += static_cast<std::size_t>(margin >= 0.0 && std::isnan(want));
        }
    }
    const std::filesystem::path directory{words.at(3)};
    std::ofstream cuda(directory / "jit_cases.cu");
    std::ofstream triton(directory / "jit_cases.py");
    cuda << cuda_program(cases, points);
    triton << triton_program(cases, points);
    std::println(std::cerr, "jit_cases: seed {}, {} expressions, {} values and {} refusals to compare", *seed,
                 cases.size(), values, refusals);
    return cuda.flush() && triton.flush() ? 0 : 1;
}
