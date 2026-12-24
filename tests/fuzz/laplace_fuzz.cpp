// Fuzz tests for nimblecas.laplace.
// @author Olumuyiwa Oluwasanmi
//
// A transform is compared with its defining integral at s = 10, and the inverse of the
// transform with the function it came from.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.laplace;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;

// Value of an expression in the named variable, dirac and heaviside included.
[[nodiscard]] auto value(const Expr& e, std::string_view name, double x) -> std::optional<double> {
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
        return (*s)->name == name ? std::optional{x} : std::nullopt;
    }
    if (const auto sum = as<AddNode>(node)) {
        double acc = 0.0;
        for (const Expr& t : (*sum)->terms) {
            const auto v = value(t, name, x);
            if (!v) {
                return v;
            }
            acc += *v;
        }
        return acc;
    }
    if (const auto product = as<MulNode>(node)) {
        double acc = 1.0;
        for (const Expr& t : (*product)->factors) {
            const auto v = value(t, name, x);
            if (!v) {
                return v;
            }
            acc *= *v;
        }
        return acc;
    }
    if (const auto power = as<PowerNode>(node)) {
        const auto base = value((*power)->base, name, x);
        const auto exponent = value((*power)->exponent, name, x);
        return base && exponent ? std::optional{std::pow(*base, *exponent)} : std::nullopt;
    }
    if (const auto f = as<FunctionNode>(node); f && (*f)->args.size() == 1) {
        const auto v = value((*f)->args.front(), name, x);
        if (!v) {
            return v;
        }
        if ((*f)->name == "dirac") {
            return *v == 0.0 ? 1.0 : 0.0;
        }
        if ((*f)->name == "heaviside") {
            return *v >= 0.0 ? 1.0 : 0.0;
        }
        if ((*f)->name == "exp") {
            return std::exp(*v);
        }
        if ((*f)->name == "cos") {
            return std::cos(*v);
        }
        if ((*f)->name == "sin") {
            return std::sin(*v);
        }
    }
    return std::nullopt;
}

struct Term {
    std::int64_t kind;
    std::int64_t c;
    std::int64_t a;
    std::int64_t k;
};

// Kinds: 1, t, t^2, t^3, exp(a t), sin(a t), cos(a t), u(t - k), delta(t - k).
[[nodiscard]] auto expression(const Term& term) -> Expr {
    const Expr t = Expr::symbol("t");
    const Expr at = Expr::product({Expr::integer(term.a), t});
    const Expr shifted = Expr::sum({t, Expr::integer(-term.k)});
    const std::array<Expr, 9> forms{Expr::integer(1),
                                    t,
                                    Expr::power(t, Expr::integer(2)),
                                    Expr::power(t, Expr::integer(3)),
                                    Expr::apply("exp", {at}),
                                    Expr::apply("sin", {at}),
                                    Expr::apply("cos", {at}),
                                    Expr::apply("heaviside", {shifted}),
                                    Expr::apply("dirac", {shifted})};
    return Expr::product({Expr::integer(term.c), forms.at(static_cast<std::size_t>(term.kind))});
}

// The ordinary function of a term; an impulse has none.
[[nodiscard]] auto sample(const Term& term, double t) -> double {
    const double at = static_cast<double>(term.a) * t;
    const std::array<double, 9> forms{1.0,
                                      t,
                                      t * t,
                                      t * t * t,
                                      std::exp(at),
                                      std::sin(at),
                                      std::cos(at),
                                      t >= static_cast<double>(term.k) ? 1.0 : 0.0,
                                      0.0};
    return static_cast<double>(term.c) * forms.at(static_cast<std::size_t>(term.kind));
}

[[nodiscard]] auto terms_of(const Ints& v) -> std::vector<Term> {
    std::vector<Term> out;
    for (std::size_t i = 0; i + 3 < v.size(); i += 4) {
        out.push_back({std::abs(v.at(i)) % 9, v.at(i + 1) % 4, v.at(i + 2) % 4,
                       v.at(i + 3) % 3});
    }
    return out;
}

[[nodiscard]] auto sum_of(const std::vector<Term>& terms) -> Expr {
    std::vector<Expr> parts;
    for (const Term& term : terms) {
        parts.push_back(expression(term));
    }
    return Expr::sum(std::move(parts));
}

// Simpson's rule for the integral of g(t) exp(-10 t) from `from` to from + 8, beyond which the
// weight is below 1e-20 of its start.
[[nodiscard]] auto integral(const Term& term, double from) -> double {
    constexpr int steps = 4000;
    const double h = 8.0 / steps;
    double sum = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double t = from + h * i;
        const double weight = i == 0 || i == steps ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += weight * sample(term, t) * std::exp(-10.0 * t);
    }
    return sum * h / 3.0;
}

auto defining(const Ints& v) -> fuzz::Verdict {
    const auto terms = terms_of(v);
    const auto got = laplace_transform(sum_of(terms), "t", "s");
    if (!got) {
        return fuzz::skip();
    }
    double want = 0.0;
    double size = 1e-3;  // the errors of the parts add up, also where the parts cancel
    const auto add = [&](double part) {
        want += part;
        size += std::abs(part);
    };
    for (const Term& term : terms) {
        const auto start = static_cast<double>(std::max<std::int64_t>(term.k, 0));
        if (term.kind == 8) {
            add(term.k >= 0 ? static_cast<double>(term.c) * std::exp(-10.0 * static_cast<double>(term.k)) : 0.0);
        } else if (term.kind == 7) {
            add(integral(term, start));
        } else {
            add(integral(term, 0.0));
        }
    }
    const auto at = value(*got, "s", 10.0);
    if (!at || std::abs(*at - want) > 1e-7 * size) {
        return std::format("transform {} and integral {}", at.value_or(0.0), want);
    }
    return fuzz::pass();
}

auto round_trip(const Ints& v) -> fuzz::Verdict {
    auto terms = terms_of(v);
    std::erase_if(terms, [](const Term& term) { return term.kind >= 7; });
    const auto forward = laplace_transform(sum_of(terms), "t", "s");
    if (!forward) {
        return fuzz::skip();
    }
    const auto back = inverse_laplace(*forward, "s", "t");
    if (!back) {
        return fuzz::skip();
    }
    for (const double t : {0.25, 0.5, 1.0, 2.0}) {
        double want = 0.0;
        double size = 1.0;
        for (const Term& term : terms) {
            want += sample(term, t);
            size += std::abs(sample(term, t));
        }
        const auto got = value(*back, "t", t);
        if (!got || std::abs(*got - want) > 1e-8 * size) {
            return std::format("at {} it is {} and was {}", t, got.value_or(-0.5), want);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto wild = fuzz::one_of(Ints{least, -most, -100'000'000, -3, -1, 0, 1, 2, 21, 1000,
                                        100'000'000, most});
    const auto huge = fuzz::mapped(fuzz::vectors_of(wild, 2, 2), [](const Ints& v) {
        const Expr s = Expr::symbol("s");
        const Expr t = Expr::symbol("t");
        const std::array<Expr, 3> forms{
            Expr::power(t, Expr::integer(v.at(1))),
            Expr::power(Expr::sum({s, Expr::integer(v.at(0))}), Expr::integer(v.at(1))),
            Expr::power(Expr::power(s, Expr::integer(v.at(0))), Expr::integer(v.at(1)))};
        return forms.at(static_cast<std::size_t>(std::abs(v.at(0) % 3)));
    });
    const auto any = fuzz::mixed(fuzz::Arbitrary<Expr>::make(), huge, 0.5);
    const auto names = fuzz::one_of(std::vector<std::string>{"", "s", "t", "x"});
    const auto lists = fuzz::vectors_of(fuzz::integers(-20, 20), 0, 12);

    return fuzz::Suite("fuzz: nimblecas.laplace", 400)
        .function("laplace_transform",
                  [](const Expr& f, const std::string& t, const std::string& s) {
                      return laplace_transform(f, t, s).transform(
                          [](const Expr& e) { return e.to_string(); });
                  },
                  any, names, names)
        .function("inverse_laplace",
                  [](const Expr& f, const std::string& s, const std::string& t) {
                      return inverse_laplace(f, s, t).transform(
                          [](const Expr& e) { return e.to_string(); });
                  },
                  any, names, names)
        .law("defining", defining, lists)
        .law("round_trip", round_trip, lists)
        .run();
}
