// NimbleCAS Flat Polish Notation Bytecode Evaluator (ROADMAP §5).
// @author Olumuyiwa Oluwasanmi
//
// Compiles a symbolic Expr DAG into a contiguous stack-machine instruction
// stream (Reverse-Polish / Flat Polish Notation) for fast repeated numerical
// evaluation without AST pointer chasing.
//
// HONESTY: Numerical evaluation in `double`. Unsupported functions or unbound
// symbols return MathError::not_implemented / MathError::domain_error cleanly
// on Result<T>; never guesses.

export module nimblecas.jit;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas::jit {

enum class PolishOp : std::uint8_t {
    push_const,
    load_var,
    add,
    mul,
    pow,
    fn_sin,
    fn_cos,
    fn_tan,
    fn_exp,
    fn_ln,
    fn_sqrt,
    fn_abs,
    fn_sinh,
    fn_cosh,
    fn_tanh,
};

struct PolishInstr {
    PolishOp op{PolishOp::push_const};
    std::uint32_t operand{0};  // var index for load_var, or const index for push_const
};

class FlatPolishProgram {
public:
    [[nodiscard]] static auto compile(const Expr& expr,
                                      std::span<const std::string_view> var_names)
        -> Result<FlatPolishProgram>;

    [[nodiscard]] auto eval(std::span<const double> vars) const -> Result<double>;

    [[nodiscard]] auto eval_batch(std::span<const std::span<const double>> var_columns) const
        -> Result<std::vector<double>>;

    // eval_batch in at most num_workers parts, bit-identical to it, on no more threads than the
    // machine can run at once.
    [[nodiscard]] auto eval_batch_partitioned(
        std::span<const std::span<const double>> var_columns, std::size_t num_workers) const
        -> Result<std::vector<double>>;

    // The source of a CUDA kernel, or of a Triton kernel for CUDA, that evaluates the program at
    // many points. It writes NaN exactly where eval refuses. domain_error unless the name is an
    // identifier free in C++, CUDA and Python.
    [[nodiscard]] auto to_cuda_source(std::string_view kernel_name = "nimblecas_jit_eval") const
        -> Result<std::string>;
    [[nodiscard]] auto to_triton_source(std::string_view kernel_name = "nimblecas_jit_eval") const
        -> Result<std::string>;

    [[nodiscard]] auto instruction_count() const noexcept -> std::size_t {
        return code_.size();
    }
    [[nodiscard]] auto arity() const noexcept -> std::size_t { return arity_; }

private:
    std::size_t arity_{0};
    std::vector<double> constants_;
    std::vector<PolishInstr> code_;
};

}  // namespace nimblecas::jit

namespace nimblecas::jit {
namespace {

[[nodiscard]] auto emit_expr(const Expr& expr,
                             std::span<const std::string_view> var_names,
                             std::vector<double>& constants,
                             std::vector<PolishInstr>& code) -> Result<void> {
    const ExprNode& node = expr.node();

    if (auto c = as<ConstantNode>(node.value)) {
        double val = 0.0;
        if (auto i = as<std::int64_t>((*c)->value)) {
            val = static_cast<double>(**i);
        } else if (auto d = as<double>((*c)->value)) {
            val = **d;
        } else if (auto pr = as<std::pair<std::int64_t, std::int64_t>>((*c)->value)) {
            if ((*pr)->second == 0) return make_error<void>(MathError::division_by_zero);
            val = static_cast<double>((*pr)->first) / static_cast<double>((*pr)->second);
        } else {
            return make_error<void>(MathError::not_implemented);
        }
        if (!std::isfinite(val)) return make_error<void>(MathError::undefined_value);
        const auto idx = static_cast<std::uint32_t>(constants.size());
        constants.push_back(val);
        code.push_back(PolishInstr{PolishOp::push_const, idx});
        return {};
    }

    if (auto sym = as<SymbolNode>(node.value)) {
        for (std::size_t i = 0; i < var_names.size(); ++i) {
            if (var_names[i] == (*sym)->name) {
                code.push_back(PolishInstr{PolishOp::load_var, static_cast<std::uint32_t>(i)});
                return {};
            }
        }
        if ((*sym)->name == "pi") {
            const auto idx = static_cast<std::uint32_t>(constants.size());
            constants.push_back(std::numbers::pi);
            code.push_back(PolishInstr{PolishOp::push_const, idx});
            return {};
        }
        if ((*sym)->name == "e") {
            const auto idx = static_cast<std::uint32_t>(constants.size());
            constants.push_back(std::numbers::e);
            code.push_back(PolishInstr{PolishOp::push_const, idx});
            return {};
        }
        return make_error<void>(MathError::domain_error);
    }

    if (auto add = as<AddNode>(node.value)) {
        const auto& terms = (*add)->terms;
        if (terms.empty()) {
            const auto idx = static_cast<std::uint32_t>(constants.size());
            constants.push_back(0.0);
            code.push_back(PolishInstr{PolishOp::push_const, idx});
            return {};
        }
        auto rc0 = emit_expr(terms[0], var_names, constants, code);
        if (!rc0) return rc0;
        for (std::size_t i = 1; i < terms.size(); ++i) {
            auto rci = emit_expr(terms[i], var_names, constants, code);
            if (!rci) return rci;
            code.push_back(PolishInstr{PolishOp::add, 0});
        }
        return {};
    }

    if (auto mul = as<MulNode>(node.value)) {
        const auto& factors = (*mul)->factors;
        if (factors.empty()) {
            const auto idx = static_cast<std::uint32_t>(constants.size());
            constants.push_back(1.0);
            code.push_back(PolishInstr{PolishOp::push_const, idx});
            return {};
        }
        auto rc0 = emit_expr(factors[0], var_names, constants, code);
        if (!rc0) return rc0;
        for (std::size_t i = 1; i < factors.size(); ++i) {
            auto rci = emit_expr(factors[i], var_names, constants, code);
            if (!rci) return rci;
            code.push_back(PolishInstr{PolishOp::mul, 0});
        }
        return {};
    }

    if (auto pwr = as<PowerNode>(node.value)) {
        auto rcb = emit_expr((*pwr)->base, var_names, constants, code);
        if (!rcb) return rcb;
        auto rce = emit_expr((*pwr)->exponent, var_names, constants, code);
        if (!rce) return rce;
        code.push_back(PolishInstr{PolishOp::pow, 0});
        return {};
    }

    if (auto fn = as<FunctionNode>(node.value)) {
        if ((*fn)->args.size() != 1) return make_error<void>(MathError::not_implemented);
        auto rca = emit_expr((*fn)->args[0], var_names, constants, code);
        if (!rca) return rca;
        const std::string_view name = (*fn)->name;
        if (name == "sin") code.push_back(PolishInstr{PolishOp::fn_sin, 0});
        else if (name == "cos") code.push_back(PolishInstr{PolishOp::fn_cos, 0});
        else if (name == "tan") code.push_back(PolishInstr{PolishOp::fn_tan, 0});
        else if (name == "exp") code.push_back(PolishInstr{PolishOp::fn_exp, 0});
        else if (name == "ln" || name == "log") code.push_back(PolishInstr{PolishOp::fn_ln, 0});
        else if (name == "sqrt") code.push_back(PolishInstr{PolishOp::fn_sqrt, 0});
        else if (name == "abs") code.push_back(PolishInstr{PolishOp::fn_abs, 0});
        else if (name == "sinh") code.push_back(PolishInstr{PolishOp::fn_sinh, 0});
        else if (name == "cosh") code.push_back(PolishInstr{PolishOp::fn_cosh, 0});
        else if (name == "tanh") code.push_back(PolishInstr{PolishOp::fn_tanh, 0});
        else return make_error<void>(MathError::not_implemented);
        return {};
    }

    return make_error<void>(MathError::not_implemented);
}

}  // namespace

auto FlatPolishProgram::compile(const Expr& expr,
                                std::span<const std::string_view> var_names)
    -> Result<FlatPolishProgram> {
    FlatPolishProgram prog;
    prog.arity_ = var_names.size();
    auto rc = emit_expr(expr, var_names, prog.constants_, prog.code_);
    if (!rc) return make_error<FlatPolishProgram>(rc.error());
    return prog;
}

auto FlatPolishProgram::eval(std::span<const double> vars) const -> Result<double> {
    if (vars.size() != arity_ || code_.empty()) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> stack;
    stack.reserve(16);
    for (const auto& ins : code_) {
        switch (ins.op) {
        case PolishOp::push_const:
            stack.push_back(constants_[ins.operand]);
            break;
        case PolishOp::load_var:
            stack.push_back(vars[ins.operand]);
            break;
        case PolishOp::add: {
            const double b = stack.back(); stack.pop_back();
            stack.back() += b;
            break;
        }
        case PolishOp::mul: {
            const double b = stack.back(); stack.pop_back();
            stack.back() *= b;
            break;
        }
        case PolishOp::pow: {
            const double e = stack.back(); stack.pop_back();
            stack.back() = std::pow(stack.back(), e);
            break;
        }
        case PolishOp::fn_sin:  stack.back() = std::sin(stack.back()); break;
        case PolishOp::fn_cos:  stack.back() = std::cos(stack.back()); break;
        case PolishOp::fn_tan:  stack.back() = std::tan(stack.back()); break;
        case PolishOp::fn_exp:  stack.back() = std::exp(stack.back()); break;
        case PolishOp::fn_ln:
            if (stack.back() <= 0.0) return make_error<double>(MathError::domain_error);
            stack.back() = std::log(stack.back());
            break;
        case PolishOp::fn_sqrt:
            if (stack.back() < 0.0) return make_error<double>(MathError::domain_error);
            stack.back() = std::sqrt(stack.back());
            break;
        case PolishOp::fn_abs:  stack.back() = std::abs(stack.back()); break;
        case PolishOp::fn_sinh: stack.back() = std::sinh(stack.back()); break;
        case PolishOp::fn_cosh: stack.back() = std::cosh(stack.back()); break;
        case PolishOp::fn_tanh: stack.back() = std::tanh(stack.back()); break;
        }
    }
    const double res = stack.back();
    if (!std::isfinite(res)) return make_error<double>(MathError::undefined_value);
    return res;
}

auto FlatPolishProgram::eval_batch(std::span<const std::span<const double>> var_columns) const
    -> Result<std::vector<double>> {
    if (var_columns.size() != arity_) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (arity_ == 0) {
        auto v = eval({});
        if (!v) return make_error<std::vector<double>>(v.error());
        return std::vector<double>{*v};
    }
    const std::size_t n = var_columns[0].size();
    for (const auto& col : var_columns) {
        if (col.size() != n) return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> out(n, 0.0);
    std::vector<double> row(arity_, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t v = 0; v < arity_; ++v) row[v] = var_columns[v][i];
        auto val = eval(row);
        if (!val) return make_error<std::vector<double>>(val.error());
        out[i] = *val;
    }
    return out;
}

auto FlatPolishProgram::eval_batch_partitioned(
    std::span<const std::span<const double>> var_columns, std::size_t num_workers) const
    -> Result<std::vector<double>> {
    if (num_workers == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (var_columns.size() != arity_) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (arity_ == 0) {
        return eval_batch(var_columns);
    }
    const std::size_t n = var_columns[0].size();
    for (const auto& col : var_columns) {
        if (col.size() != n) return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (n == 0) return std::vector<double>{};

    // The result does not depend on the number of parts.
    const std::size_t threads = std::max<std::size_t>(std::thread::hardware_concurrency(), 1);
    const std::size_t workers = std::min({num_workers, n, threads});
    std::vector<double> out(n, 0.0);
    std::vector<std::optional<MathError>> errors(workers);

    auto run_shard = [&](std::size_t w, std::size_t begin, std::size_t end) {
        std::vector<double> row(arity_, 0.0);
        for (std::size_t i = begin; i < end; ++i) {
            for (std::size_t v = 0; v < arity_; ++v) row[v] = var_columns[v][i];
            auto val = eval(row);
            if (!val) {
                errors[w] = val.error();
                return;
            }
            out[i] = *val;
        }
    };

#ifdef __EMSCRIPTEN__
    for (std::size_t w = 0; w < workers; ++w) {
        const std::size_t begin = (w * n) / workers;
        const std::size_t end = ((w + 1) * n) / workers;
        run_shard(w, begin, end);
    }
#else
    if (workers <= 1) {
        run_shard(0, 0, n);
    } else {
        std::vector<std::jthread> pool;
        pool.reserve(workers);
        for (std::size_t w = 0; w < workers; ++w) {
            const std::size_t begin = (w * n) / workers;
            const std::size_t end = ((w + 1) * n) / workers;
            pool.emplace_back([&, w, begin, end]() { run_shard(w, begin, end); });
        }
    }
#endif

    for (const auto& err : errors) {
        if (err.has_value()) {
            return make_error<std::vector<double>>(*err);
        }
    }
    return out;
}

namespace {

// The most operands that a program holds at once.
auto stack_depth(std::span<const PolishInstr> code) -> std::size_t {
    std::size_t depth = 0;
    std::size_t deepest = 1;
    for (const auto& instr : code) {
        using enum PolishOp;
        if (instr.op == push_const || instr.op == load_var) {
            deepest = std::max(deepest, ++depth);
        } else if (instr.op == add || instr.op == mul || instr.op == pow) {
            --depth;
        }
    }
    return deepest;
}

// Words that a kernel cannot be called: those of C++, those of Python, and names that the emitted
// source or its headers use.
constexpr std::array<std::string_view, 147> kTaken{
    "alignas", "alignof", "and", "and_eq", "asm", "auto", "bitand", "bitor", "bool", "break", "case",
    "catch", "char", "char16_t", "char32_t", "char8_t", "class", "co_await", "co_return", "co_yield",
    "compl", "concept", "const", "const_cast", "consteval", "constexpr", "constinit", "continue",
    "decltype", "default", "delete", "do", "double", "dynamic_cast", "else", "enum", "explicit",
    "export", "extern", "false", "float", "for", "friend", "goto", "if", "inline", "int", "long",
    "mutable", "namespace", "new", "noexcept", "not", "not_eq", "nullptr", "operator", "or", "or_eq",
    "private", "protected", "public", "register", "reinterpret_cast", "requires", "return", "short",
    "signed", "sizeof", "static", "static_assert", "static_cast", "struct", "switch", "template",
    "this", "thread_local", "throw", "true", "try", "typedef", "typeid", "typename", "union",
    "unsigned", "using", "virtual", "void", "volatile", "wchar_t", "while", "xor", "xor_eq",
    "False", "None", "True", "as", "assert", "async", "await", "def", "del", "elif", "except",
    "finally", "from", "global", "import", "in", "is", "lambda", "nonlocal", "pass", "raise", "with",
    "yield",
    "main", "std", "cuda", "size_t", "blockIdx", "blockDim", "threadIdx", "gridDim", "dim3",
    "vars", "out", "sin", "cos", "tan", "exp", "log", "sqrt", "fabs", "sinh", "cosh", "tanh", "pow",
    "isfinite", "triton", "tl", "libdevice", "abs", "malloc", "free", "exit", "time", "signal"};

auto usable_name(std::string_view name) -> bool {
    const auto capital = [](char c) { return c >= 'A' && c <= 'Z'; };
    const auto letter = [&](char c) { return (c >= 'a' && c <= 'z') || capital(c) || c == '_'; };
    const auto digit = [](char c) { return c >= '0' && c <= '9'; };
    return !name.empty() && letter(name.front()) &&
           std::ranges::all_of(name, [&](char c) { return letter(c) || digit(c); }) &&
           // Reserved for the implementation.
           !name.contains("__") && !(name.size() > 1 && name.front() == '_' && capital(name.at(1))) &&
           !std::ranges::contains(kTaken, name);
}

}  // namespace

auto FlatPolishProgram::to_cuda_source(std::string_view kernel_name) const -> Result<std::string> {
    if (!usable_name(kernel_name) || code_.empty()) return make_error<std::string>(MathError::domain_error);
    std::string s;
    s += "#include <cstddef>\n#include <cuda/std/span>\n\n";
    s += "// out[i] = f(vars[0][i], vars[1][i], ...), one thread for each i; NaN where f has no value.\n";
    s += "__global__ void ";
    s += kernel_name;
    s += "(cuda::std::span<const cuda::std::span<const double>> vars,\n"
         "    cuda::std::span<double> out) {\n";
    s += "    const std::size_t idx = static_cast<std::size_t>(blockIdx.x) * blockDim.x + "
         "threadIdx.x;\n";
    s += "    if (idx >= out.size()) return;\n";
    // NaN alone does not carry a refusal to the end: pow(NaN, 0) is 1 and exp(-inf) is 0.
    s += std::format("    double sp[{}];\n    int top = 0;\n    bool ok = true;\n", stack_depth(code_));
    const auto call = [&](std::string_view fn) {
        s += std::format("    sp[top - 1] = {}(sp[top - 1]);\n", fn);
    };
    for (const auto& instr : code_) {
        switch (instr.op) {
            case PolishOp::push_const:
                s += std::format("    sp[top++] = {:.17e};\n", constants_[instr.operand]);
                break;
            case PolishOp::load_var:
                s += std::format("    sp[top++] = vars[{}][idx];\n", instr.operand);
                break;
            case PolishOp::add:
                s += "    { double b = sp[--top]; sp[top - 1] += b; }\n";
                break;
            case PolishOp::mul:
                s += "    { double b = sp[--top]; sp[top - 1] *= b; }\n";
                break;
            case PolishOp::pow:
                s += "    { double b = sp[--top]; sp[top - 1] = pow(sp[top - 1], b); }\n";
                break;
            case PolishOp::fn_sin: call("sin"); break;
            case PolishOp::fn_cos: call("cos"); break;
            case PolishOp::fn_tan: call("tan"); break;
            case PolishOp::fn_exp: call("exp"); break;
            case PolishOp::fn_ln:
                s += "    ok = ok && !(sp[top - 1] <= 0.0);\n";
                call("log");
                break;
            case PolishOp::fn_sqrt:
                s += "    ok = ok && !(sp[top - 1] < 0.0);\n";
                call("sqrt");
                break;
            case PolishOp::fn_abs: call("fabs"); break;
            case PolishOp::fn_sinh: call("sinh"); break;
            case PolishOp::fn_cosh: call("cosh"); break;
            case PolishOp::fn_tanh: call("tanh"); break;
        }
    }
    s += "    out[idx] = ok && isfinite(sp[0]) ? sp[0] : __builtin_nan(\"\");\n}\n";
    return s;
}

auto FlatPolishProgram::to_triton_source(std::string_view kernel_name) const -> Result<std::string> {
    if (!usable_name(kernel_name) || code_.empty()) return make_error<std::string>(MathError::domain_error);
    std::string s;
    s += "import triton\nimport triton.language as tl\n";
    // triton.language itself has no pow, tan, sinh, cosh or tanh.
    s += "from triton.language.extra import libdevice\n\n";
    s += "# out[i] = f(v0[i], v1[i], ...) over tensors of torch.float64; NaN where f has no value.\n";
    s += "@triton.jit\ndef ";
    s += kernel_name;
    s += "(";
    for (std::size_t i = 0; i < arity_; ++i) {
        s += std::format("v{}_ptr, ", i);
    }
    s += "out_ptr, n_elements, BLOCK_SIZE: tl.constexpr):\n";
    s += "    pid = tl.program_id(0).to(tl.int64)\n";
    s += "    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)\n";
    s += "    mask = offs < n_elements\n";
    s += "    ok = tl.full([BLOCK_SIZE], True, tl.int1)\n";
    std::vector<std::string> stack;
    std::size_t next = 0;
    // Gives the value a new name and puts that on the stack.
    const auto push = [&](std::string_view value) {
        auto name = std::format("t{}", next++);
        s += std::format("    {} = {}\n", name, value);
        stack.push_back(std::move(name));
    };
    const auto pop = [&] {
        auto name = std::move(stack.back());
        stack.pop_back();
        return name;
    };
    const auto call = [&](std::string_view fn) { push(std::format("{}({})", fn, pop())); };
    for (const auto& instr : code_) {
        switch (instr.op) {
            case PolishOp::push_const:
                push(std::format("tl.full([BLOCK_SIZE], {:.17e}, tl.float64)", constants_[instr.operand]));
                break;
            case PolishOp::load_var:
                push(std::format("tl.load(v{}_ptr + offs, mask=mask, other=0.0)", instr.operand));
                break;
            case PolishOp::add:
            case PolishOp::mul: {
                const auto b = pop();
                const auto a = pop();
                push(std::format("{} {} {}", a, instr.op == PolishOp::add ? '+' : '*', b));
                break;
            }
            case PolishOp::pow: {
                const auto b = pop();
                const auto a = pop();
                push(std::format("libdevice.pow({}, {})", a, b));
                break;
            }
            case PolishOp::fn_sin: call("libdevice.sin"); break;
            case PolishOp::fn_cos: call("libdevice.cos"); break;
            case PolishOp::fn_tan: call("libdevice.tan"); break;
            case PolishOp::fn_exp: call("libdevice.exp"); break;
            case PolishOp::fn_ln:
                s += std::format("    ok = ok & ~({} <= 0.0)\n", stack.back());
                call("libdevice.log");
                break;
            case PolishOp::fn_sqrt:
                s += std::format("    ok = ok & ~({} < 0.0)\n", stack.back());
                call("libdevice.sqrt");
                break;
            case PolishOp::fn_abs: call("tl.abs"); break;
            case PolishOp::fn_sinh: call("libdevice.sinh"); break;
            case PolishOp::fn_cosh: call("libdevice.cosh"); break;
            case PolishOp::fn_tanh: call("libdevice.tanh"); break;
        }
    }
    s += std::format("    ok = ok & (tl.abs({}) <= {:.17e})\n", stack.back(), std::numeric_limits<double>::max());
    s += std::format("    tl.store(out_ptr + offs, tl.where(ok, {}, float(\"nan\")), mask=mask)\n", stack.back());
    return s;
}

}  // namespace nimblecas::jit
