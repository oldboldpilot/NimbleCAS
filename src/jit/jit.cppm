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

}  // namespace nimblecas::jit
