// Fuzz tests for nimblecas.pdeham.
// @author Olumuyiwa Oluwasanmi
//
// With hbar = -1 the result is the Taylor polynomial in t of the solution. For linear
// equations with polynomial data that is sum_k t^k L^k u0 / k!, computed here on plain
// coefficient lists, and for Burgers' equation without viscosity from u0 = c x it is the
// geometric series of c x / (1 + c t).

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.pdeham;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;

// Value of a polynomial expression in x and t.
[[nodiscard]] auto value(const Expr& e, double x, double t) -> std::optional<double> {
    const auto& node = e.node().value;
    if (const auto c = as<ConstantNode>(node)) {
        if (const auto i = as<std::int64_t>((*c)->value)) {
            return static_cast<double>(**i);
        }
        if (const auto q = as<std::pair<std::int64_t, std::int64_t>>((*c)->value)) {
            return static_cast<double>((*q)->first) / static_cast<double>((*q)->second);
        }
        return std::nullopt;
    }
    if (const auto s = as<SymbolNode>(node)) {
        return (*s)->name == "x" ? x : t;
    }
    if (const auto sum = as<AddNode>(node)) {
        double acc = 0.0;
        for (const Expr& part : (*sum)->terms) {
            const auto v = value(part, x, t);
            if (!v) {
                return v;
            }
            acc += *v;
        }
        return acc;
    }
    if (const auto product = as<MulNode>(node)) {
        double acc = 1.0;
        for (const Expr& part : (*product)->factors) {
            const auto v = value(part, x, t);
            if (!v) {
                return v;
            }
            acc *= *v;
        }
        return acc;
    }
    if (const auto power = as<PowerNode>(node)) {
        const auto base = value((*power)->base, x, t);
        const auto exponent = value((*power)->exponent, x, t);
        return base && exponent ? std::optional{std::pow(*base, *exponent)} : std::nullopt;
    }
    return std::nullopt;
}

// c_0 + c_1 x + ... as an expression.
[[nodiscard]] auto polynomial(const Ints& c) -> Expr {
    std::vector<Expr> terms{Expr::integer(0)};
    for (std::size_t p = 0; p < c.size(); ++p) {
        terms.push_back(Expr::product(
            {Expr::integer(c.at(p)),
             Expr::power(Expr::symbol("x"), Expr::integer(static_cast<std::int64_t>(p)))}));
    }
    return Expr::sum(std::move(terms));
}

[[nodiscard]] auto rat(std::int64_t v) -> Rational { return Rational::from_int(v); }

// u_t = nu u_xx + a u.
auto linear_law(std::int64_t nu, std::int64_t a, const Ints& u0, std::int64_t order)
    -> fuzz::Verdict {
    if (nu == 0 && a == 0) {
        return fuzz::skip();
    }
    const auto got = ham_reaction_diffusion(rat(nu), {rat(0), rat(a)}, polynomial(u0), rat(-1),
                                            static_cast<std::size_t>(order), "t", "x");
    if (!got) {
        return "refused";
    }
    for (const auto& [x, t] : {std::pair{1.0, 0.5}, std::pair{-2.0, 0.25}, std::pair{3.0, 1.0}}) {
        std::vector<double> c(u0.begin(), u0.end());
        double weight = 1.0;
        double sum = 0.0;
        double size = 1.0;
        for (std::int64_t k = 0; k <= order; ++k) {
            double at = 0.0;
            double power = 1.0;
            for (const double coefficient : c) {
                at += coefficient * power;
                power *= x;
            }
            sum += weight * at;
            size += std::abs(weight * at);
            std::vector<double> next(c.size(), 0.0);
            for (std::size_t p = 0; p < c.size(); ++p) {
                next.at(p) += static_cast<double>(a) * c.at(p);
                if (p >= 2) {
                    next.at(p - 2) += static_cast<double>(nu) * c.at(p) * static_cast<double>(p) *
                                      static_cast<double>(p - 1);
                }
            }
            c = next;
            weight *= t / static_cast<double>(k + 1);
        }
        const auto have = value(*got, x, t);
        if (!have || std::abs(*have - sum) > 1e-9 * size) {
            return std::format("at x = {}, t = {}: {} and {}", x, t, have.value_or(-0.5), sum);
        }
    }
    return fuzz::pass();
}

auto burgers_law(std::int64_t c, std::int64_t order) -> fuzz::Verdict {
    const auto got = ham_burgers(rat(0), polynomial({0, c}), rat(-1),
                                 static_cast<std::size_t>(order), "t", "x");
    if (!got) {
        return "refused";
    }
    const double x = 2.0;
    const double t = 0.125;
    double sum = 0.0;
    double term = static_cast<double>(c) * x;
    for (std::int64_t k = 0; k <= order; ++k) {
        sum += term;
        term *= -static_cast<double>(c) * t;
    }
    const auto have = value(*got, x, t);
    return have && std::abs(*have - sum) <= 1e-9 * (1.0 + std::abs(sum))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} and {}", have.value_or(-0.5), sum)};
}

}  // namespace

auto main() -> int {
    const auto orders = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 3, 17, 1000, std::numeric_limits<std::size_t>::max()});
    const auto names = fuzz::one_of(std::vector<std::string>{"", "t", "x"});
    const auto entry = fuzz::one_of(
        Ints{0, 1, -1, 2, std::numeric_limits<std::int64_t>::min(),
             std::numeric_limits<std::int64_t>::max()});
    const auto reaction = fuzz::vectors_of(fuzz::integers(-2, 2), 0, 11);
    const auto data = fuzz::vectors_of(fuzz::integers(-3, 3), 1, 4);

    return fuzz::Suite("fuzz: nimblecas.pdeham", 100)
        .function("ham_pde_solve",
                  [](std::int64_t nu, std::int64_t c, const Ints& f, std::size_t order,
                     const std::string& t, const std::string& x) {
                      std::vector<Rational> coefficients;
                      for (const std::int64_t v : f) {
                          coefficients.push_back(rat(v % 2));
                      }
                      const std::size_t n = order > 16 ? order : std::min<std::size_t>(order, 2);
                      return ham_pde_solve({rat(nu), rat(c), coefficients}, polynomial({1, 1}),
                                           rat(-1), n, t, x)
                          .transform([](const Expr& e) { return e.to_string(); });
                  },
                  entry, entry, reaction, orders, names, names)
        .function("ham_reaction_diffusion",
                  [](std::int64_t nu, std::int64_t hbar, std::size_t order) {
                      const std::size_t n = order > 16 ? order : std::min<std::size_t>(order, 2);
                      return ham_reaction_diffusion(rat(nu), {rat(1)}, polynomial({0, 1}),
                                                    rat(hbar), n, "t", "x")
                          .transform([](const Expr& e) { return e.to_string(); });
                  },
                  entry, entry, orders)
        .function("ham_burgers",
                  [](std::int64_t nu, std::int64_t hbar, std::size_t order) {
                      const std::size_t n = order > 16 ? order : std::min<std::size_t>(order, 2);
                      return ham_burgers(rat(nu), polynomial({0, 1}), rat(hbar), n, "t", "x")
                          .transform([](const Expr& e) { return e.to_string(); });
                  },
                  entry, entry, orders)
        .law("linear", linear_law, fuzz::integers(-3, 3), fuzz::integers(-3, 3), data,
             fuzz::integers(1, 4))
        .law("burgers", burgers_law, fuzz::integers(-3, 3), fuzz::integers(1, 4))
        .run();
}
