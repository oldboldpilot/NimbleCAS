// Fuzz tests for nimblecas.square_roots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.square_roots;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto root(const Expr& e) -> Expr { return Expr::power(e, *Expr::rational(1, 2)); }

// A tower built by one operation for each number, and its value computed beside it.
struct Built {
    Expr e = num(2);
    double value = 2.0;
};
auto build(const Codes& codes) -> Built {
    Built b;
    int roots = 0;
    for (const std::int64_t code : codes) {
        const std::int64_t k = code % 11 - 5;
        const double x = static_cast<double>(k);
        switch (code / 11 % 6) {
            case 0: b = {Expr::sum({b.e, num(k)}), b.value + x}; break;
            case 1: b = {Expr::product({b.e, num(k == 0 ? 3 : k)}), b.value * (k == 0 ? 3.0 : x)}; break;
            case 2: b = {Expr::sum({b.e, root(num(k + 6))}), b.value + std::sqrt(x + 6)}; break;
            case 3: b = {Expr::power(b.e, num(-1)), 1 / b.value}; break;
            case 4: b = {Expr::power(b.e, num(2)), b.value * b.value}; break;
            default:
                if (b.value > 0 && ++roots <= 2) {
                    b = {root(b.e), std::sqrt(b.value)};
                }
        }
    }
    return b;
}
auto codes(std::size_t n) -> fuzz::Domain<Codes> { return fuzz::vectors_of(fuzz::integers(0, 65), 0, n); }

// The form has the value, is its own form, and the difference and the quotient with the start are 0 and 1.
auto one_form(const Codes& c) -> Verdict {
    const Built b = build(c);
    const auto form = square_root_form(b.e);
    if (!form || !std::isfinite(b.value) || std::abs(b.value) > 1e8 || std::abs(b.value) < 1e-6) {
        return fuzz::skip();
    }
    const auto v = eval_double(*form, "x", 0.0);
    if (v && std::abs(*v - b.value) > 1e-5 * (1 + std::abs(b.value))) {
        return b.e.to_string() + " became " + form->to_string();
    }
    if (!is_square_root_number(*form) || square_root_form(*form) != *form) {
        return "not a fixed point: " + form->to_string();
    }
    return square_root_form(Expr::sum({b.e, Expr::product({num(-1), *form})})) == num(0) &&
                   square_root_form(Expr::product({b.e, Expr::power(*form, num(-1))})) == num(1)
               ? fuzz::pass()
               : Verdict{"not equal to its form: " + b.e.to_string()};
}
// (sqrt a + sqrt b)^2 and the root of a + b + 2 sqrt(a b), which has to be taken apart.
auto denesting(std::int64_t a, std::int64_t b) -> Verdict {
    const Expr sum = Expr::sum({root(num(a)), root(num(b))});
    const Expr nested = root(Expr::sum({num(a + b), Expr::product({num(2), root(num(a * b))})}));
    return square_root_form(Expr::sum({sum, Expr::product({num(-1), nested})})) == num(0) ? fuzz::pass() : Verdict{"not taken apart"};
}
// The root of the square of t = a + b sqrt(c + d sqrt(m)) is |t|.
auto root_of_square(const Codes& c) -> Verdict {
    const std::int64_t m = std::abs(c.at(4));
    const Expr inner = Expr::sum({num(c.at(2)), Expr::product({num(c.at(3)), root(num(m))})});
    const double value = static_cast<double>(c.at(2)) + static_cast<double>(c.at(3)) * std::sqrt(static_cast<double>(m));
    if (value < 0.0) {
        return fuzz::skip();
    }
    const Expr t = Expr::sum({num(c.at(0)), Expr::product({num(c.at(1)), root(inner)})});
    const bool negative = static_cast<double>(c.at(0)) + static_cast<double>(c.at(1)) * std::sqrt(value) < 0.0;
    return square_root_form(Expr::sum({root(Expr::power(t, num(2))), Expr::product({num(negative ? 1 : -1), t})})) == num(0) ? fuzz::pass() : Verdict{t.to_string()};
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("square_roots", 400)
        .law("square_root_form, is_square_root_number", one_form, codes(6))
        .law("square_root_form of nested roots", denesting, fuzz::integers(1, 300), fuzz::integers(1, 300))
        .law("square_root_form of squares", root_of_square, fuzz::vectors_of(fuzz::integers(-9, 12), 5, 5))
        .function("square_root_form", [](const Expr& e) { return square_root_form(e); }, fuzz::expressions(3))
        .function("is_square_root_number", [](const Expr& e) { return is_square_root_number(e); }, fuzz::expressions(3))
        .run();
}
