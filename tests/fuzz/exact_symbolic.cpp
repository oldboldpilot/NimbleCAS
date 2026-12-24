// Implementation of nimblecas.fuzz_exact.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.symbolic;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.symbolic;

namespace nimblecas::fuzz {

namespace {

[[nodiscard]] auto draw_expression(Source& s, int depth) -> Expr {
    const auto child = [&] { return draw_expression(s, depth - 1); };
    if (depth <= 0 || s.chance(0.25)) {
        switch (s.below(6)) {
            case 0:
            case 1:
                return Expr::symbol("x");
            case 2:
                return Expr::symbol("y");
            case 3:
                return Expr::rational(static_cast<std::int64_t>(s.below(19)) - 9,
                                      static_cast<std::int64_t>(s.below(9)) + 1)
                    .value_or(Expr::integer(0));
            default:
                return Expr::integer(static_cast<std::int64_t>(s.below(13)) - 4);
        }
    }
    switch (s.below(8)) {
        case 0:
        case 1:
        case 2: {
            auto a = child();
            auto b = child();
            return Expr::sum({std::move(a), std::move(b)});
        }
        case 3:
        case 4: {
            auto a = child();
            auto b = child();
            return Expr::product({std::move(a), std::move(b)});
        }
        case 5:
            return Expr::power(child(), Expr::integer(static_cast<std::int64_t>(s.below(6)) - 2));
        case 6:
            return Expr::power(child(), child());
        default: {
            static constexpr std::array<std::string_view, 6> kNames{"sin", "cos",  "exp",
                                                                    "log", "sqrt", "atan"};
            return Expr::apply(std::string{kNames.at(s.below(kNames.size()))}, {child()});
        }
    }
}

// The parts of an expression are simpler than it.
[[nodiscard]] auto parts(const Expr& e) -> std::vector<Expr> {
    std::vector<Expr> out;
    if (e.size() > 1) {
        out = {Expr::integer(0), Expr::integer(1), Expr::symbol("x")};
    }
    std::visit(
        [&](const auto& node) {
            if constexpr (requires { node.terms; }) {
                out.append_range(node.terms);
            } else if constexpr (requires { node.factors; }) {
                out.append_range(node.factors);
            } else if constexpr (requires { node.args; }) {
                out.append_range(node.args);
            } else if constexpr (requires { node.base; node.exponent; }) {
                out.push_back(node.base);
                out.push_back(node.exponent);
            }
        },
        e.node().value);
    return out;
}

}  // namespace

auto expressions(int depth) -> Domain<Expr> {
    return {.draw = [depth](Source& s) { return draw_expression(s, depth); }, .simpler = parts};
}

}  // namespace nimblecas::fuzz
