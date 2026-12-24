// Fuzz tests for nimblecas.ztransform.
// @author Olumuyiwa Oluwasanmi
//
// A transform is compared with its defining series at z = 10, and the inverse of the
// transform with the sequence it came from.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ztransform;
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

[[nodiscard]] auto expression(const Term& t) -> Expr {
    const Expr n = Expr::symbol("n");
    const Expr shifted = Expr::sum({n, Expr::integer(-t.k)});
    const Expr a_n = Expr::power(Expr::integer(t.a), n);
    const std::array<Expr, 9> forms{
        Expr::integer(1),
        n,
        Expr::power(n, Expr::integer(2)),
        a_n,
        Expr::product({n, a_n}),
        Expr::apply("dirac", {shifted}),
        Expr::apply("heaviside", {shifted}),
        Expr::apply("cos", {Expr::product({Expr::integer(t.a), n})}),
        Expr::apply("sin", {Expr::product({Expr::integer(t.a), n})})};
    return Expr::product({Expr::integer(t.c), forms.at(static_cast<std::size_t>(t.kind))});
}

[[nodiscard]] auto sample(const Term& t, std::int64_t n) -> double {
    const auto x = static_cast<double>(n);
    const double a_n = std::pow(static_cast<double>(t.a), x);
    const double w = static_cast<double>(t.a) * x;
    const std::array<double, 9> forms{1.0,
                                      x,
                                      x * x,
                                      a_n,
                                      x * a_n,
                                      n == t.k ? 1.0 : 0.0,
                                      n >= t.k ? 1.0 : 0.0,
                                      std::cos(w),
                                      std::sin(w)};
    return static_cast<double>(t.c) * forms.at(static_cast<std::size_t>(t.kind));
}

[[nodiscard]] auto terms_of(const Ints& v) -> std::vector<Term> {
    std::vector<Term> out;
    for (std::size_t i = 0; i + 3 < v.size(); i += 4) {
        out.push_back({std::abs(v.at(i)) % 9, v.at(i + 1) % 4, v.at(i + 2) % 4,
                       std::abs(v.at(i + 3)) % 4});
    }
    return out;
}

auto series(const Ints& v) -> fuzz::Verdict {
    const auto terms = terms_of(v);
    std::vector<Expr> parts;
    for (const Term& t : terms) {
        parts.push_back(expression(t));
    }
    const auto got = z_transform(Expr::sum(std::move(parts)), "n", "z");
    if (!got) {
        return fuzz::skip();
    }
    const auto at = value(*got, "z", 10.0);
    double sum = 0.0;
    double weight = 1.0;
    for (std::int64_t n = 0; n < 80; ++n) {
        for (const Term& t : terms) {
            sum += sample(t, n) * weight;
        }
        weight /= 10.0;
    }
    if (!at || std::abs(*at - sum) > 1e-9 * (1.0 + std::abs(sum))) {
        return std::format("transform {} and series {}", at.value_or(0.0), sum);
    }
    return fuzz::pass();
}

auto round_trip(const Ints& v) -> fuzz::Verdict {
    const auto terms = terms_of(v);
    std::vector<Expr> parts;
    for (const Term& t : terms) {
        parts.push_back(expression(t));
    }
    const auto forward = z_transform(Expr::sum(std::move(parts)), "n", "z");
    if (!forward) {
        return fuzz::skip();
    }
    const auto back = inverse_ztransform(*forward, "z", "n");
    if (!back) {
        return fuzz::skip();
    }
    for (std::int64_t n = 0; n < 7; ++n) {
        double want = 0.0;
        for (const Term& t : terms) {
            want += sample(t, n);
        }
        // 0^n is 1 at n = 0, as std::pow has it.
        const auto got = value(*back, "n", static_cast<double>(n));
        if (!got || std::abs(*got - want) > 1e-8 * (1.0 + std::abs(want))) {
            return std::format("term {} is {} and was {}", n, got.value_or(-0.5), want);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto wild = fuzz::one_of(Ints{least, -most, -100'000'000, -3, -1, 0, 1, 2, 1000,
                                        100'000'000, most});
    const auto huge = fuzz::mapped(fuzz::vectors_of(wild, 2, 2), [](const Ints& v) {
        const Expr n = Expr::symbol("n");
        const Expr z = Expr::symbol("z");
        const std::array<Expr, 3> forms{
            Expr::apply("heaviside", {Expr::sum({n, Expr::integer(v.at(0)),
                                                 Expr::integer(v.at(1))})}),
            Expr::power(Expr::sum({z, Expr::integer(v.at(0))}), Expr::integer(v.at(1))),
            Expr::power(Expr::power(z, Expr::integer(v.at(0))), Expr::integer(v.at(1)))};
        return forms.at(static_cast<std::size_t>(std::abs(v.at(0) % 3)));
    });
    const auto any = fuzz::mixed(fuzz::Arbitrary<Expr>::make(), huge, 0.5);
    const auto names = fuzz::one_of(std::vector<std::string>{"", "n", "z", "x"});
    const auto lists = fuzz::vectors_of(fuzz::integers(-20, 20), 0, 12);

    return fuzz::Suite("fuzz: nimblecas.ztransform", 400)
        .function("z_transform",
                  [](const Expr& f, const std::string& n, const std::string& z) {
                      return z_transform(f, n, z).transform(
                          [](const Expr& e) { return e.to_string(); });
                  },
                  any, names, names)
        .function("inverse_ztransform",
                  [](const Expr& f, const std::string& z, const std::string& n) {
                      return inverse_ztransform(f, z, n).transform(
                          [](const Expr& e) { return e.to_string(); });
                  },
                  any, names, names)
        .law("series", series, lists)
        .law("round_trip", round_trip, lists)
        .run();
}
