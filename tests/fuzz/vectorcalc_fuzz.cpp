// Fuzz tests for nimblecas.vectorcalc (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Fields are polynomials held here as lists of monomials, differentiated here by the power
// rule. Every operator is compared, by exact values at a point, with what follows from that,
// and curl grad = 0 and div curl = 0 are checked.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.symbolic;
import nimblecas.vectorcalc;

using namespace nimblecas;

namespace {

struct Monomial {
    std::int64_t c;
    std::int64_t x;
    std::int64_t y;
    std::int64_t z;
};
using Poly = std::vector<Monomial>;
using Codes = std::vector<std::int64_t>;

const std::vector<std::string> kVars{"x", "y", "z"};
constexpr std::int64_t kX = 3;
constexpr std::int64_t kY = -2;

auto poly(std::int64_t code) -> Poly {
    return {{code % 7 - 3, code / 7 % 3, code / 21 % 3, code / 63 % 3},
            {code / 189 % 5 - 2, code / 945 % 2, code / 1890 % 2, 0}};
}

auto field_of(const Codes& codes) -> std::vector<Poly> {
    std::vector<Poly> out;
    for (const std::int64_t code : codes) {
        out.push_back(poly(code));
    }
    return out;
}

auto expression(const Poly& p) -> Expr {
    std::vector<Expr> terms;
    for (const Monomial& m : p) {
        terms.push_back(Expr::product(
            {Expr::integer(m.c), Expr::power(Expr::symbol("x"), Expr::integer(m.x)),
             Expr::power(Expr::symbol("y"), Expr::integer(m.y)),
             Expr::power(Expr::symbol("z"), Expr::integer(m.z))}));
    }
    return Expr::sum(std::move(terms));
}

auto expressions_of(const std::vector<Poly>& field) -> ExprVector {
    ExprVector out;
    for (const Poly& p : field) {
        out.push_back(expression(p));
    }
    return out;
}

// d/d(variable v) by the power rule.
auto derivative(const Poly& p, const std::string& v) -> Poly {
    Poly out;
    for (Monomial m : p) {
        std::int64_t& e = v == "x" ? m.x : v == "y" ? m.y : m.z;
        if (e > 0) {
            m.c *= e;
            --e;
            out.push_back(m);
        }
    }
    return out;
}

// The value at x = 3, y = -2, z = 5.
auto value(const Expr& e) -> std::optional<BigRational> {
    const auto replaced = substitute(e, Expr::symbol("z"), Expr::integer(5));
    return fuzz::exact_value(replaced, BigRational::from_int(kX), BigRational::from_int(kY));
}

auto value(const Poly& p) -> std::optional<BigRational> { return value(expression(p)); }

auto equals(const Result<Expr>& got, const Expr& want) -> bool {
    if (!got) {
        return false;
    }
    const auto a = value(*got);
    const auto b = value(want);
    return a && b && *a == *b;
}

auto equals(const Result<ExprVector>& got, const ExprVector& want) -> bool {
    return got && std::ranges::equal(*got, want, [](const Expr& a, const Expr& b) {
        return equals(Result<Expr>{a}, b);
    });
}

auto gradient_of(const Poly& p) -> std::vector<Poly> {
    std::vector<Poly> out;
    for (const std::string& v : kVars) {
        out.push_back(derivative(p, v));
    }
    return out;
}

auto minus(const Poly& a, const Poly& b) -> Expr {
    return Expr::sum({expression(a), Expr::product({Expr::integer(-1), expression(b)})});
}

auto scalar_field(std::int64_t code, const Codes& direction) -> fuzz::Verdict {
    const Poly p = poly(code);
    const Expr f = expression(p);
    const auto grad = gradient_of(p);
    if (!equals(gradient(f, kVars), expressions_of(grad))) {
        return "gradient";
    }
    std::vector<Expr> second;
    std::size_t k = 0;
    for (const std::string& v : kVars) {
        second.push_back(expression(derivative(*std::next(grad.begin(),
                                                          static_cast<std::ptrdiff_t>(k++)),
                                               v)));
    }
    if (!equals(laplacian(f, kVars), Expr::sum(second))) {
        return "laplacian";
    }
    const auto h = hessian(f, kVars);
    if (!h || h->size() != 3) {
        return "hessian";
    }
    auto row = grad.begin();
    for (const ExprVector& got : *h) {
        if (!equals(Result<ExprVector>{got}, expressions_of(gradient_of(*row++)))) {
            return "hessian entry";
        }
    }
    const auto down = gradient(f, kVars);
    if (!down) {
        return "gradient";
    }
    const auto none = curl(*down, kVars);
    if (!equals(none, ExprVector(3, Expr::integer(0)))) {
        return "curl grad is not 0";
    }
    const auto u = field_of(direction);
    std::vector<Expr> dot;
    auto component = u.begin();
    for (const Poly& g : grad) {
        dot.push_back(Expr::product({expression(g), expression(*component++)}));
    }
    return equals(directional_derivative(f, kVars, expressions_of(u)), Expr::sum(dot))
               ? fuzz::pass()
               : fuzz::Verdict{"directional derivative"};
}

auto vector_field(const Codes& codes) -> fuzz::Verdict {
    const auto field = field_of(codes);
    const Poly& p = field.at(0);
    const Poly& q = field.at(1);
    const Poly& r = field.at(2);
    const ExprVector f = expressions_of(field);
    const ExprVector want{minus(derivative(r, "y"), derivative(q, "z")),
                          minus(derivative(p, "z"), derivative(r, "x")),
                          minus(derivative(q, "x"), derivative(p, "y"))};
    const auto turned = curl(f, kVars);
    if (!equals(turned, want)) {
        return "curl";
    }
    if (!equals(divergence(*turned, kVars), Expr::integer(0))) {
        return "div curl is not 0";
    }
    if (!equals(divergence(f, kVars),
                Expr::sum({expression(derivative(p, "x")), expression(derivative(q, "y")),
                           expression(derivative(r, "z"))}))) {
        return "divergence";
    }
    const auto j = jacobian(f, kVars);
    if (!j || j->size() != 3) {
        return "jacobian";
    }
    auto row = field.begin();
    for (const ExprVector& got : *j) {
        if (!equals(Result<ExprVector>{got}, expressions_of(gradient_of(*row++)))) {
            return "jacobian entry";
        }
    }
    // d/dt of p(x, y(t)) with x = t: p_x + p_y y' + p_z z'.
    const ExprVector rates{expression(q), expression(r)};
    const Expr total = Expr::sum(
        {expression(derivative(p, "x")),
         Expr::product({expression(derivative(p, "y")), rates.front()}),
         Expr::product({expression(derivative(p, "z")), rates.back()})});
    return equals(total_derivative(expression(p), "x", {"y", "z"}, rates), total)
               ? fuzz::pass()
               : fuzz::Verdict{"total derivative"};
}

// Every operator refuses lengths that do not match.
auto lengths(std::size_t n, std::size_t m) -> fuzz::Verdict {
    const ExprVector field(n, Expr::symbol("x"));
    const std::vector<std::string> vars(m, "x");
    const auto refused = [](const auto& r) {
        return r == std::unexpected(MathError::domain_error);
    };
    const auto ok = [&](const auto& r, bool fits) { return fits ? r.has_value() : refused(r); };
    return ok(divergence(field, vars), n == m) && ok(curl(field, vars), n == 3 && m == 3) &&
                   ok(directional_derivative(Expr::symbol("x"), vars, field), n == m) &&
                   ok(total_derivative(Expr::symbol("x"), "t", vars, field), n == m)
               ? fuzz::pass()
               : fuzz::Verdict{"lengths"};
}

}  // namespace

auto main() -> int {
    const auto code = fuzz::integers(0, 3779);
    const auto three = fuzz::vectors_of(code, 3, 3);
    const auto any = fuzz::expressions(3);
    const auto vectors = fuzz::mapped(fuzz::vectors_of(code, 0, 4), [](const Codes& codes) {
        return expressions_of(field_of(codes));
    });
    const auto names = fuzz::vectors_of(
        fuzz::one_of(std::vector<std::string>{"x", "y", "z", ""}), 0, 4);
    const auto size = fuzz::mapped(fuzz::integers(0, 4),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto name = fuzz::one_of(std::vector<std::string>{"x", "y", "t", ""});
    return fuzz::Suite("fuzz: nimblecas.vectorcalc", 150)
        .function("gradient", gradient, any, names)
        .function("divergence", divergence, vectors, names)
        .function("curl", curl, vectors, names)
        .function("laplacian", laplacian, any, names)
        .function("jacobian", jacobian, vectors, names)
        .function("hessian", hessian, any, names)
        .function("directional_derivative", directional_derivative, any, names, vectors)
        .function("total_derivative",
                  [](const Expr& f, const std::string& t, const std::vector<std::string>& v,
                     const ExprVector& d) { return total_derivative(f, t, v, d); },
                  any, name, names, vectors)
        .law("scalar_field", scalar_field, code, three)
        .law("vector_field", vector_field, three)
        .law("lengths", lengths, size, size)
        .run();
}
