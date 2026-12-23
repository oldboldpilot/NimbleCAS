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

    // Partitioned multi-worker batch evaluation (bit-identical to eval_batch).
    [[nodiscard]] auto eval_batch_partitioned(
        std::span<const std::span<const double>> var_columns, std::size_t num_workers) const
        -> Result<std::vector<double>>;

    // Ahead-of-time CUDA and Triton kernel emission from the Flat Polish bytecode.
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

    const std::size_t workers = std::min(num_workers, n);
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

}  // namespace

auto FlatPolishProgram::to_cuda_source(std::string_view kernel_name) const -> Result<std::string> {
    if (kernel_name.empty()) return make_error<std::string>(MathError::domain_error);
    std::string s;
    s += "#include <cstddef>\n#include <cuda/std/span>\n\n";
    s += "// out[i] = f(vars[0][i], vars[1][i], ...), one thread for each i.\n";
    s += "__global__ void ";
    s += kernel_name;
    s += "(cuda::std::span<const cuda::std::span<const double>> vars,\n"
         "    cuda::std::span<double> out) {\n";
    s += "    const std::size_t idx = static_cast<std::size_t>(blockIdx.x) * blockDim.x + "
         "threadIdx.x;\n";
    s += "    if (idx >= out.size()) return;\n";
    s += std::format("    double sp[{}];\n    int top = 0;\n", stack_depth(code_));
    for (const auto& instr : code_) {
        switch (instr.op) {
            case PolishOp::push_const:
                s += std::format("    sp[top++] = {:.17g};\n", constants_[instr.operand]);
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
            case PolishOp::fn_sin: s += "    sp[top - 1] = sin(sp[top - 1]);\n"; break;
            case PolishOp::fn_cos: s += "    sp[top - 1] = cos(sp[top - 1]);\n"; break;
            case PolishOp::fn_tan: s += "    sp[top - 1] = tan(sp[top - 1]);\n"; break;
            case PolishOp::fn_exp: s += "    sp[top - 1] = exp(sp[top - 1]);\n"; break;
            case PolishOp::fn_ln:  s += "    sp[top - 1] = log(sp[top - 1]);\n"; break;
            case PolishOp::fn_sqrt: s += "    sp[top - 1] = sqrt(sp[top - 1]);\n"; break;
            case PolishOp::fn_abs: s += "    sp[top - 1] = fabs(sp[top - 1]);\n"; break;
            case PolishOp::fn_sinh: s += "    sp[top - 1] = sinh(sp[top - 1]);\n"; break;
            case PolishOp::fn_cosh: s += "    sp[top - 1] = cosh(sp[top - 1]);\n"; break;
            case PolishOp::fn_tanh: s += "    sp[top - 1] = tanh(sp[top - 1]);\n"; break;
        }
    }
    s += "    out[idx] = sp[0];\n}\n";
    return s;
}

auto FlatPolishProgram::to_triton_source(std::string_view kernel_name) const -> Result<std::string> {
    if (kernel_name.empty()) return make_error<std::string>(MathError::domain_error);
    std::string s;
    s += "import triton\nimport triton.language as tl\n\n";
    s += "@triton.jit\ndef ";
    s += kernel_name;
    s += "(";
    for (std::size_t i = 0; i < arity_; ++i) {
        s += std::format("v{}_ptr, ", i);
    }
    s += "out_ptr, n_elements, BLOCK_SIZE: tl.constexpr):\n";
    s += "    pid = tl.program_id(0)\n";
    s += "    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)\n";
    s += "    mask = offs < n_elements\n";
    std::vector<std::string> stack;
    std::size_t tmp_id = 0;
    for (const auto& instr : code_) {
        switch (instr.op) {
            case PolishOp::push_const: {
                auto name = std::format("t{}", tmp_id++);
                s += std::format("    {} = tl.full([BLOCK_SIZE], {:.17g}, tl.float64)\n",
                                 name, constants_[instr.operand]);
                stack.push_back(std::move(name));
                break;
            }
            case PolishOp::load_var: {
                auto name = std::format("t{}", tmp_id++);
                s += std::format("    {} = tl.load(v{}_ptr + offs, mask=mask, other=0.0)\n",
                                 name, instr.operand);
                stack.push_back(std::move(name));
                break;
            }
            case PolishOp::add:
            case PolishOp::mul:
            case PolishOp::pow: {
                auto b = std::move(stack.back()); stack.pop_back();
                auto a = std::move(stack.back()); stack.pop_back();
                auto name = std::format("t{}", tmp_id++);
                if (instr.op == PolishOp::add) {
                    s += std::format("    {} = {} + {}\n", name, a, b);
                } else if (instr.op == PolishOp::mul) {
                    s += std::format("    {} = {} * {}\n", name, a, b);
                } else {
                    s += std::format("    {} = tl.math.pow({}, {})\n", name, a, b);
                }
                stack.push_back(std::move(name));
                break;
            }
            default: {
                auto a = std::move(stack.back()); stack.pop_back();
                auto name = std::format("t{}", tmp_id++);
                std::string fn = "tl.sin";
                switch (instr.op) {
                    case PolishOp::fn_sin: fn = "tl.sin"; break;
                    case PolishOp::fn_cos: fn = "tl.cos"; break;
                    case PolishOp::fn_tan: fn = "tl.math.tan"; break;
                    case PolishOp::fn_exp: fn = "tl.exp"; break;
                    case PolishOp::fn_ln: fn = "tl.log"; break;
                    case PolishOp::fn_sqrt: fn = "tl.sqrt"; break;
                    case PolishOp::fn_abs: fn = "tl.abs"; break;
                    case PolishOp::fn_sinh: fn = "tl.math.sinh"; break;
                    case PolishOp::fn_cosh: fn = "tl.math.cosh"; break;
                    case PolishOp::fn_tanh: fn = "tl.math.tanh"; break;
                    default: break;
                }
                s += std::format("    {} = {}({})\n", name, fn, a);
                stack.push_back(std::move(name));
                break;
            }
        }
    }
    if (!stack.empty()) {
        s += std::format("    tl.store(out_ptr + offs, {}, mask=mask)\n", stack.back());
    }
    return s;
}

}  // namespace nimblecas::jit
