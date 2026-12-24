// Fuzz tests for nimblecas.latex (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are two readers written here, one for each output language. What is printed is
// read back and evaluated with exact rationals, and must have the value of the expression. The
// LaTeX reader ignores spaces as math mode does, so digits that run together are one number.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.latex;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Value = std::optional<BigRational>;

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

class Reader {
public:
    Reader(std::string text, bool latex) : text_(std::move(text)), latex_(latex) {}

    // The whole text, or nothing where a value is undefined. `broken` marks a text that is not
    // in the language at all.
    auto read() -> Value {
        Value v = sum();
        broken_ = broken_ || at_ != text_.size();
        return v;
    }
    [[nodiscard]] auto broken() const -> bool { return broken_; }

private:
    auto eat(std::string_view token) -> bool {
        if (latex_) {
            while (at_ < text_.size() && text_.at(at_) == ' ') {
                ++at_;
            }
        }
        if (std::string_view{text_}.substr(at_).starts_with(token)) {
            at_ += token.size();
            return true;
        }
        return false;
    }

    auto peek(std::string_view token) -> bool {
        const std::size_t before = at_;
        const bool found = eat(token);
        at_ = before;
        return found;
    }

    auto require(std::string_view token) -> void { broken_ = !eat(token) || broken_; }

    static auto combine(const Value& a, const Value& b, char op) -> Value {
        if (!a || !b) {
            return std::nullopt;
        }
        if (op == '+') {
            return a->add(*b);
        }
        if (op == '-') {
            return a->subtract(*b);
        }
        if (op == '*') {
            return a->multiply(*b);
        }
        const auto ratio = a->divide(*b);
        return ratio ? Value{*ratio} : std::nullopt;
    }

    static auto raise(const Value& base, const Value& exponent) -> Value {
        if (!base || !exponent) {
            return std::nullopt;
        }
        for (std::int64_t n = -12; n <= 12; ++n) {
            if (*exponent == q(n)) {
                if (n <= 0 && base->is_zero()) {
                    return std::nullopt;
                }
                const auto power = base->pow(n);
                return power ? Value{*power} : std::nullopt;
            }
        }
        return std::nullopt;
    }

    auto digits() -> Value {
        Value v;
        while (true) {
            bool found = false;
            for (std::int64_t d = 0; d <= 9; ++d) {
                if (eat(std::to_string(d))) {
                    v = v.value_or(q(0)).multiply(q(10)).add(q(d));
                    found = true;
                    break;
                }
            }
            if (!found) {
                break;
            }
        }
        return v;
    }

    auto sum() -> Value {
        const bool negative = latex_ && eat("-");
        Value v = product();
        if (negative && v) {
            v = v->negate();
        }
        while (!broken_) {
            if (eat(latex_ ? "+" : " + ")) {
                v = combine(v, product(), '+');
            } else if (latex_ && eat("-")) {
                v = combine(v, product(), '-');
            } else {
                break;
            }
        }
        return v;
    }

    auto starts_factor() -> bool {
        for (const std::string_view token : {"x", "y", "0", "1", "2", "3", "4", "5", "6", "7",
                                             "8", "9", "\\frac", "\\left(", "\\sqrt"}) {
            if (peek(token)) {
                return true;
            }
        }
        return false;
    }

    auto product() -> Value {
        Value v = power();
        while (!broken_) {
            if (latex_) {
                if (eat("\\cdot") || starts_factor()) {
                    v = combine(v, power(), '*');
                    continue;
                }
                break;
            }
            if (eat(" * ")) {
                v = combine(v, power(), '*');
            } else if (eat(" / ")) {
                v = combine(v, power(), '/');
            } else {
                break;
            }
        }
        return v;
    }

    auto braced() -> Value {
        require("{");
        Value v = sum();
        require("}");
        return v;
    }

    auto power() -> Value {
        Value v = atom();
        if (latex_ && eat("^")) {
            v = raise(v, braced());
        }
        return v;
    }

    auto atom() -> Value {
        if (broken_) {
            return std::nullopt;
        }
        if (eat("x")) {
            return q(3);
        }
        if (eat("y")) {
            return q(5);
        }
        if (latex_) {
            if (eat("\\frac")) {
                const Value top = braced();
                return combine(top, braced(), '/');
            }
            if (eat("\\left(")) {
                Value v = sum();
                require("\\right)");
                return v;
            }
            if (const Value n = digits()) {
                return n;
            }
        } else {
            if (eat("std::pow(")) {
                const Value base = sum();
                require(", ");
                const Value exponent = sum();
                require(")");
                return raise(base, exponent);
            }
            if (eat("(")) {
                const bool negative = eat("-");
                Value v = sum();
                require(")");
                return negative && v ? Value{v->negate()} : v;
            }
            if (const Value n = digits()) {
                require(".0");
                return n;
            }
        }
        broken_ = true;
        return std::nullopt;
    }

    std::string text_;
    bool latex_;
    bool broken_{false};
    std::size_t at_{0};
};

// Expressions of the part both readers know: x, y, integers, rationals, sums, products and
// integer powers, the empty sum and product among them.
auto build(const std::vector<std::int64_t>& program) -> Expr {
    std::vector<Expr> stack{Expr::symbol("x")};
    for (const std::int64_t code : program) {
        if (code < 3) {
            stack.push_back(Expr::symbol(code == 2 ? "y" : "x"));
        } else if (code < 8) {
            stack.push_back(Expr::integer(code - 5));
        } else if (code == 8) {
            stack.push_back(*Expr::rational(-3, 4));
        } else if (code == 9) {
            stack.push_back(*Expr::rational(5, 2));
        } else if (code <= 11 && stack.size() > 1) {
            const Expr top = stack.back();
            stack.pop_back();
            const Expr other = stack.back();
            stack.back() = code == 10 ? Expr::sum({other, top}) : Expr::product({other, top});
        } else if (code <= 14) {
            const std::int64_t n = code == 12 ? -1 : code == 13 ? 2 : -3;
            stack.back() = Expr::power(stack.back(), Expr::integer(n));
        } else if (code == 15) {
            stack.back() = Expr::product({Expr::integer(-1), stack.back()});
        }
    }
    return stack.back();
}

auto reads_back(const std::vector<std::int64_t>& program) -> fuzz::Verdict {
    const Expr e = build(program);
    const auto want = fuzz::exact_value(e, q(3), q(5));
    if (!want) {
        return fuzz::skip();
    }
    const std::string latex = to_latex(e);
    Reader first{latex, true};
    const Value one = first.read();
    if (first.broken() || !one || !(*one == *want)) {
        return std::format("latex {} of {}", latex, e.to_string());
    }
    const auto code = to_cpp(e);
    if (!code) {
        return "no C++";
    }
    Reader second{*code, false};
    const Value two = second.read();
    if (second.broken() || !two || !(*two == *want)) {
        return std::format("C++ {} of {}", *code, e.to_string());
    }
    return fuzz::pass();
}

auto latex_of(const Expr& e) -> std::string { return to_latex(e); }

auto cpp_of(const Expr& e) -> Result<std::string> { return to_cpp(e); }

auto named(const std::string& name, const std::string& function, std::size_t arity)
    -> Result<std::string> {
    const std::vector<Expr> args(arity, Expr::symbol(name));
    return to_cpp(Expr::sum({Expr::apply(function, args), Expr::product({}), Expr::sum({})}));
}

// A name the output can use is accepted; a keyword is not.
auto names(const std::string& name) -> fuzz::Verdict {
    const bool usable = name == "x" || name == "_a" || name == "rate2";
    const auto got = to_cpp(Expr::symbol(name));
    return got.has_value() == usable ? fuzz::pass() : fuzz::Verdict{name};
}

}  // namespace

auto main() -> int {
    const auto words = fuzz::one_of(std::vector<std::string>{
        "x", "_a", "rate2", "int", "double", "std", "this", "xor", "2x", "a b", "", "a-b"});
    const auto functions = fuzz::one_of(std::vector<std::string>{
        "sin", "atan2", "sqrt", "abs", "ln", "gamma", "Gamma", ""});
    const auto arity = fuzz::mapped(fuzz::integers(0, 3),
                                    [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto program = fuzz::vectors_of(fuzz::integers(0, 15), 0, 16);
    return fuzz::Suite("fuzz: nimblecas.latex", 300)
        .function("to_latex", latex_of, fuzz::expressions(3))
        .function("to_cpp", cpp_of, fuzz::expressions(3))
        .function("named", named, words, functions, arity)
        .law("reads_back", reads_back, program)
        .law("names", names, words)
        .run();
}
