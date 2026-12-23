// Fuzz tests for nimblecas.jit (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The kernels themselves are compiled, run and compared with eval by scripts/verify-generated.sh,
// which needs a GPU.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.jit;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;
using jit::FlatPolishProgram;

namespace {

constexpr std::array<std::string_view, 2> kNames{"x", "y"};

auto expression(std::mt19937_64& g, int depth) -> Expr {
    static constexpr std::array<std::string_view, 11> kFunctions{"sin", "cos",  "tan",  "exp",  "ln",  "log",
                                                                 "sqrt", "abs", "sinh", "cosh", "tanh"};
    if (depth == 0 || g() % 5 == 0) {
        switch (g() % 5) {
            case 0: return Expr::symbol("x");
            case 1: return Expr::symbol("y");
            case 2: return Expr::symbol(g() % 2 == 0 ? "pi" : "e");
            case 3: return Expr::integer(static_cast<std::int64_t>(g() % 7) - 3);
            default: return Expr::real(static_cast<double>(g() % 4001) / 1000.0 - 2.0);
        }
    }
    const auto a = expression(g, depth - 1);
    switch (g() % 6) {
        case 0: return Expr::sum({a, expression(g, depth - 1)});
        case 1: return Expr::product({a, expression(g, depth - 1)});
        case 2: return Expr::power(a, expression(g, depth - 1));
        default: return Expr::apply(std::string{kFunctions.at(g() % kFunctions.size())}, {a});
    }
}

// An expression and columns of points, with zero and huge values among them.
struct Case {
    Expr e;
    std::vector<double> x;
    std::vector<double> y;
};

auto draw(std::int64_t seed) -> Case {
    std::mt19937_64 g(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 11);
    const auto coordinate = [&g] {
        static constexpr std::array kEdges{0.0, -0.0, 1.0, -1.0, 1e300, -1e300, 5e-324, 710.0};
        return g() % 6 == 0 ? kEdges.at(g() % kEdges.size()) : static_cast<double>(g() % 8001) / 1000.0 - 4.0;
    };
    Case out{.e = expression(g, 5), .x = {}, .y = {}};
    const std::size_t points = g() % 40;
    for (std::size_t i = 0; i < points; ++i) {
        out.x.push_back(coordinate());
        out.y.push_back(coordinate());
    }
    return out;
}

// Where the tree has a value the program has the same one, and where the program refuses so does
// the tree. The converse fails: the tree refuses an infinity on the way, as in exp(-exp(710)).
auto eval_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto program = FlatPolishProgram::compile(c.e, kNames);
    if (!program) {
        return fuzz::skip();
    }
    if (program->arity() != 2 || program->instruction_count() == 0) {
        return "counts";
    }
    if (program->eval(c.x) && c.x.size() != 2) {
        return "accepted a point of the wrong dimension";
    }
    for (const auto& [x, y] : std::views::zip(c.x, c.y)) {
        const auto got = program->eval(std::array{x, y});
        const auto want = eval_double(c.e, {{"x", x}, {"y", y}});
        if (want && (!got || std::abs(*got - *want) > 1e-12 * (1.0 + std::abs(*want)))) {
            return std::format("at ({}, {}): {} instead of {}", x, y, got ? std::format("{}", *got) : "refused", *want);
        }
    }
    return fuzz::pass();
}

// A batch is its points one by one, with the error of the first that has no value, however it is
// divided.
auto batch_law(std::int64_t seed, std::size_t workers) -> Verdict {
    const auto c = draw(seed);
    const auto program = FlatPolishProgram::compile(c.e, kNames);
    if (!program) {
        return fuzz::skip();
    }
    Result<std::vector<double>> want = std::vector<double>{};
    for (const auto& [x, y] : std::views::zip(c.x, c.y)) {
        want = want.and_then([&](std::vector<double> done) {
            return program->eval(std::array{x, y}).transform([&](double v) {
                done.push_back(v);
                return std::move(done);
            });
        });
    }
    const std::array<std::span<const double>, 2> columns{c.x, c.y};
    if (program->eval_batch(columns) != want) {
        return "eval_batch";
    }
    const auto parts = program->eval_batch_partitioned(columns, workers);
    if (parts != (workers == 0 ? std::unexpected(MathError::domain_error) : want)) {
        return "eval_batch_partitioned";
    }
    const std::vector<double> longer(c.x.size() + 1, 1.0);
    const std::array<std::span<const double>, 2> uneven{c.x, longer};
    return program->eval_batch(uneven) || program->eval_batch_partitioned(uneven, workers) ||
                   program->eval_batch(std::span{columns}.first(1))
               ? Verdict{"accepted columns that do not fit"}
               : fuzz::pass();
}

// A name goes into the source as it is, or is refused; it never becomes something else.
auto name_law(const std::string& name) -> Verdict {
    const auto program = FlatPolishProgram::compile(Expr::symbol("x"), kNames);
    if (!program) {
        return "x does not compile";
    }
    const auto word = [](char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
    };
    const auto cuda = program->to_cuda_source(name);
    const auto triton = program->to_triton_source(name);
    if (cuda.has_value() != triton.has_value()) {
        return "one accepts it and the other does not";
    }
    if (!cuda) {
        return cuda == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"another error"};
    }
    return std::ranges::all_of(name, word) && cuda->contains("__global__ void " + name + "(cuda::") &&
                   triton->contains("\ndef " + name + "(v0_ptr")
               ? fuzz::pass()
               : Verdict{"not an identifier"};
}

auto names() -> fuzz::Domain<std::string> {
    return {.draw = [](fuzz::Source& s) {
        static constexpr std::array<std::string_view, 8> kWords{"f", "kernel", "for", "def", "tl", "_g", "n1", "a__b"};
        std::string out{kWords.at(s.below(kWords.size()))};
        if (s.chance(0.5)) {
            out += static_cast<char>(s.below(256));
        }
        return out;
    }};
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    const auto workers = fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 3, 7, 1000, std::numeric_limits<std::size_t>::max()});
    return fuzz::Suite("fuzz: nimblecas.jit", 500)
        .function("compile", eval_law, seed)
        .function("eval", eval_law, seed)
        .function("arity", eval_law, seed)
        .function("instruction_count", eval_law, seed)
        .function("eval_batch", batch_law, seed, workers)
        .function("eval_batch_partitioned", batch_law, seed, workers)
        .function("to_cuda_source", name_law, names())
        .function("to_triton_source", name_law, names())
        .function("any name", name_law, fuzz::any_string(12))
        .run();
}
