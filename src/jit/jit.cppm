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

    [[nodiscard]] constexpr auto instruction_count() const noexcept -> std::size_t {
        return code_.size();
    }
    [[nodiscard]] constexpr auto arity() const noexcept -> std::size_t { return arity_; }

private:
    std::size_t arity_{0};
    std::vector<double> constants_;
    std::vector<PolishInstr> code_;
};

}  // namespace nimblecas::jit
