// Expressions compiled into one straight-line program with shared subexpressions, with forward
// mode differentiation on the program and emission of C++.
// @author Olumuyiwa Oluwasanmi
//
// Double precision. nimblecas.jit compiles one expression to a stack machine; this module compiles
// many into registers, computes each distinct subexpression once, and can bind a name to an
// already compiled value, so that a chain of assignments stays one program.

export module nimblecas.tape;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas::tape {

using Node = std::uint32_t;

enum class Op : std::uint8_t {
    constant, input, add, mul, divide, power, atan2,
    sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, acosh, atanh,
    exp, log, log10, log2, sqrt, abs, sign, erf, erfc, gamma, lgamma, floor, minimum, maximum,
};

struct Instruction {
    Op op = Op::constant;
    Node a = 0;  // an operand, or for input the position among the inputs
    Node b = 0;
    double value = 0.0;  // of a constant
};

class Tape {
public:
    // Each output of the expressions over the named inputs, "pi" and "e" being known, and the
    // functions floor, min and max besides those of symbolic. domain_error
    // for an unknown symbol or function.
    [[nodiscard]] static auto compile(std::span<const Expr> outputs,
                                      std::span<const std::string> inputs) -> Result<Tape>;
    // Fills out with the outputs. domain_error when the sizes are wrong, or some value on the way
    // is not finite. work is scratch space, resized as needed.
    [[nodiscard]] auto run(std::span<const double> in, std::vector<double>& work,
                           std::span<double> out) const -> Result<void>;
    [[nodiscard]] auto input_count() const -> std::size_t { return inputs_; }
    [[nodiscard]] auto output_count() const -> std::size_t { return outputs_.size(); }
    [[nodiscard]] auto instruction_count() const -> std::size_t { return code_.size(); }
    // A C++23 function `inline void name(std::span<const double, I> in, std::span<double, O> out)`
    // computing the same; it needs <cmath>, <numbers> and <span>, or import std. It does not check
    // for values that are not finite. domain_error unless name is an identifier.
    [[nodiscard]] auto to_cpp(std::string_view name) const -> Result<std::string>;

private:
    friend class Builder;
    std::vector<Instruction> code_;
    std::vector<Node> outputs_;
    std::size_t inputs_ = 0;
};

// Builds a tape. Equal subexpressions get the same node.
class Builder {
public:
    Builder() = default;
    // The inputs, in order. `fixed` says which do not change between runs.
    explicit Builder(std::span<const std::string> inputs);

    [[nodiscard]] auto constant(double v) -> Node;
    // domain_error when there is no input or binding of that name.
    [[nodiscard]] auto named(std::string_view name) const -> Result<Node>;
    // Later expressions read `name` as this node.
    auto bind(const std::string& name, Node node) -> void;
    [[nodiscard]] auto compile(const Expr& e) -> Result<Node>;
    [[nodiscard]] auto sum(Node a, Node b) -> Node { return make(Op::add, a, b); }
    [[nodiscard]] auto product(Node a, Node b) -> Node { return make(Op::mul, a, b); }
    [[nodiscard]] auto quotient(Node a, Node b) -> Node { return make(Op::divide, a, b); }
    [[nodiscard]] auto negate(Node a) -> Node { return product(constant(-1.0), a); }
    // The derivative of `of` by the node `by`, everything not depending on `by` being constant.
    // not_implemented through gamma and lgamma.
    [[nodiscard]] auto derivative(Node of, Node by) -> Result<Node>;
    // `of` with the node `from` replaced by `to`.
    [[nodiscard]] auto replace(Node of, Node from, Node to) -> Node;
    // The inputs `of` depends on, by position, sorted.
    [[nodiscard]] auto support(Node of) const -> std::vector<std::size_t>;
    // The value at the given inputs. domain_error when it is not finite.
    [[nodiscard]] auto evaluate(Node of, std::span<const double> in) const -> Result<double>;
    // A program for these nodes only.
    [[nodiscard]] auto finish(std::span<const Node> outputs) const -> Result<Tape>;

private:
    [[nodiscard]] auto make(Op op, Node a, Node b = 0, double value = 0.0) -> Node;
    // The nodes `of` depends on, itself included, in order.
    [[nodiscard]] auto below(std::span<const Node> of) const -> std::vector<Node>;

    std::vector<Instruction> code_;
    std::map<std::tuple<Op, Node, Node, std::uint64_t>, Node> seen_;
    std::unordered_map<std::string, Node> names_;
    std::size_t inputs_ = 0;
};

}  // namespace nimblecas::tape
