// Fuzz tests for nimblecas.reader (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the printer (what it writes must read back as the same tree) and a value
// computed here while the text is written, with exact rational arithmetic.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.reader;
import nimblecas.simplify;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

struct Written {
    std::string text;
    std::optional<BigRational> value;
    int level{9};  // binding power of the outermost operator; 9 for an atom
};

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto wrapped(const Written& w, int least) -> std::string {
    return w.level < least ? "(" + w.text + ")" : w.text;
}

// A stack program: each code writes an atom or joins the two texts on top with an operator.
auto write(const std::vector<std::int64_t>& program, std::int64_t x) -> Written {
    std::vector<Written> stack{{"x", q(x), 9}};
    for (const std::int64_t code : program) {
        if (code < 6) {
            if (code < 2) {
                stack.push_back({"x", q(x), 9});
            } else if (code < 4) {
                stack.push_back({std::to_string(code), q(code), 9});
            } else {
                stack.push_back({code == 4 ? "1.5" : " 0.25 ",
                                 BigRational::make(BigInt::from_u64(code == 4 ? 3 : 1),
                                                   BigInt::from_u64(code == 4 ? 2 : 4))
                                     .value_or(BigRational::from_int(-987654321)),
                                 9});
            }
            continue;
        }
        const Written right = stack.back();
        if (code == 6) {
            // Unary minus binds looser than ^ and tighter than * and /.
            stack.back() = {"-" + wrapped(right, 30),
                            right.value ? std::optional{right.value->negate()} : std::nullopt, 30};
            continue;
        }
        if (stack.size() < 2) {
            continue;
        }
        stack.pop_back();
        const Written left = stack.back();
        std::optional<BigRational> value;
        const bool both = left.value && right.value;
        switch (code) {
            case 7:
            case 8:
                if (both) {
                    value = code == 7 ? left.value->add(*right.value)
                                      : left.value->subtract(*right.value);
                }
                stack.back() = {wrapped(left, 10) + (code == 7 ? " + " : " - ") +
                                    wrapped(right, 11),
                                value, 10};
                break;
            case 9:
            case 10:
                if (both && code == 9) {
                    value = left.value->multiply(*right.value);
                } else if (both) {
                    if (const auto ratio = left.value->divide(*right.value)) {
                        value = *ratio;
                    }
                }
                stack.back() = {wrapped(left, 20) + (code == 9 ? "*" : "/") + wrapped(right, 21),
                                value, 20};
                break;
            default:
                if (both && *right.value == q(2)) {
                    value = left.value->multiply(*left.value);
                }
                stack.back() = {wrapped(left, 41) + "^2", std::nullopt, 40};
                if (left.value) {
                    stack.back().value = left.value->multiply(*left.value);
                }
                break;
        }
    }
    return stack.back();
}

auto reads(const std::vector<std::int64_t>& program, std::int64_t x) -> fuzz::Verdict {
    const Written w = write(program, x);
    const auto got = parse(w.text);
    if (!got) {
        // Dividing by the literal 0, and a fraction outside 64 bits, are honest errors.
        return got == std::unexpected(MathError::division_by_zero) || got == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}: {}", w.text,
                                               to_string_view(got.error()))};
    }
    if (!w.value) {
        return fuzz::skip();
    }
    const auto value = fuzz::exact_value(*got, q(x), BigRational{});
    return value && *value == *w.value
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} read as {}", w.text, got->to_string())};
}

// Exact expressions only: a real leaf prints as a decimal, which is read as a fraction.
auto prints(const Expr& e) -> fuzz::Verdict {
    const std::string text = e.to_string();
    const auto got = parse(text);
    if (!got) {
        return got == std::unexpected(MathError::division_by_zero) || got == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}", text)};
    }
    const auto before = fuzz::exact_value(e, q(7), q(11));
    const auto after = fuzz::exact_value(*got, q(7), q(11));
    if (before && (!after || !(*before == *after))) {
        return std::format("{} read back as {}", text, got->to_string());
    }
    const auto again = parse(got->to_string());
    return again && again->is_equivalent_to(*got)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} does not read back as itself", got->to_string())};
}

// Long texts must be read into trees shallow enough to walk.
auto long_text(const std::string& op, std::size_t count, const std::string& wrap)
    -> fuzz::Verdict {
    std::string text = "x";
    for (std::size_t i = 0; i < count; ++i) {
        text += op + "x";
    }
    for (std::size_t i = 0; i < 3 && wrap != ""; ++i) {
        text = wrap + text + ")" + op + text;
    }
    const auto got = parse(text);
    if (!got) {
        return got == std::unexpected(MathError::syntax_error) && op == "^"
                   ? fuzz::pass()
                   : fuzz::Verdict{std::format("{} times {}: refused", count, op)};
    }
    const bool walked = !got->to_string().empty() && simplify(*got).has_value();
    return walked || op == "^" ? fuzz::pass() : fuzz::Verdict{"not walked"};
}

auto read(const std::string& text) -> Result<std::string> {
    return parse(text).transform(&Expr::to_string);
}

}  // namespace

auto main() -> int {
    const auto pieces = fuzz::one_of(std::vector<std::string>{
        "x", "y", "f", "sin", "(", ")", ",", "+", "-", "*", "/", "^", " ", "0", "1", "9",
        ".", "92233720368547758", "0000000000", "@", "\t", "_a", "="});
    const auto soup = fuzz::mapped(fuzz::vectors_of(pieces, 0, 24),
                                   [](const std::vector<std::string>& parts) {
                                       std::string out;
                                       for (const std::string& part : parts) {
                                           out += part;
                                       }
                                       return out;
                                   });
    const auto program = fuzz::vectors_of(fuzz::integers(0, 11), 0, 24);
    const auto counts = fuzz::mapped(
        fuzz::mixed(fuzz::integers(0, 40), fuzz::integers(900, 12'000), 0.05),
        [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto ops = fuzz::one_of(std::vector<std::string>{"+", "-", "*", "/", "^"});
    const auto wraps = fuzz::one_of(std::vector<std::string>{"", "(", "f("});
    return fuzz::Suite("fuzz: nimblecas.reader", 300)
        .function("parse", read, soup)
        .law("reads", reads, program, fuzz::integers(-3, 3))
        .law("prints", prints, fuzz::expressions(3))
        .law("long_text", long_text, ops, counts, wraps)
        .run();
}
