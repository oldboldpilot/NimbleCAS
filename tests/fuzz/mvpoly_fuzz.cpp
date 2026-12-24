// Fuzz tests for nimblecas.mvpoly (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the values at rational points, computed here from the terms as given, and
// the defining properties of a quotient and of a greatest common divisor.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.mvpoly;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;
using Powers = std::vector<std::pair<std::string, std::size_t>>;
using Env = std::unordered_map<std::string, BigRational>;

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// A monomial as a caller may write it: names in any order, repeated, with zero exponents.
auto monomial(const Codes& codes) -> Monomial {
    Monomial m;
    for (const std::int64_t code : codes) {
        const std::string name = std::array<std::string, 3>{"x", "y", "z"}.at(
            static_cast<std::size_t>(code % 3));
        m.powers.emplace_back(name, static_cast<std::size_t>(code / 3 % 3));
    }
    return m;
}

auto tidy(Monomial m) -> Monomial {
    std::map<std::string, std::size_t> exponents;
    for (const auto& [name, e] : m.powers) {
        exponents[name] += e;
    }
    Monomial out;
    for (const auto& [name, e] : exponents) {
        if (e > 0) {
            out.powers.emplace_back(name, e);
        }
    }
    return out;
}

// Terms from a list of codes: a coefficient, then up to two factors of the monomial.
auto terms_of(const Codes& codes) -> std::vector<MvTerm> {
    std::vector<MvTerm> out;
    // libc++ has no views::chunk.
    for (std::span<const Codes::value_type> rest{codes}; !rest.empty();) {
        const auto part = rest.first(std::min<std::size_t>(3, rest.size()));
        const auto factors = part.subspan(1);
        out.push_back({.mon = monomial(Codes(factors.begin(), factors.end())), .coeff = q(part.front() % 5)});
        rest = rest.subspan(part.size());
    }
    return out;
}

auto polynomial(const Codes& codes) -> MvPoly { return MvPoly::from_terms(terms_of(codes)); }

auto value(const std::vector<MvTerm>& terms, const Env& env) -> BigRational {
    BigRational sum;
    for (const MvTerm& t : terms) {
        BigRational product = t.coeff;
        for (const auto& [name, e] : t.mon.powers) {
            for (std::size_t i = 0; i < e; ++i) {
                product = product.multiply(env.at(name));
            }
        }
        sum = sum.add(product);
    }
    return sum;
}

auto value(const MvPoly& p, const Env& env) -> BigRational { return value(p.terms(), env); }

auto canonical(const MvPoly& p) -> bool {
    const auto& terms = p.terms();
    return std::ranges::all_of(terms, [](const MvTerm& t) {
               return !t.coeff.is_zero() && tidy(t.mon) == t.mon;
           }) &&
           std::ranges::adjacent_find(terms, [](const MvTerm& a, const MvTerm& b) {
               return !Monomial::grevlex_greater(a.mon, b.mon);
           }) == terms.end();
}

auto ring(const Codes& first, const Codes& second, std::int64_t x, std::int64_t y,
          std::int64_t z, std::size_t n) -> fuzz::Verdict {
    const Env env{{"x", q(x)}, {"y", q(y)}, {"z", q(z)}};
    const MvPoly a = polynomial(first);
    const MvPoly b = polynomial(second);
    if (!canonical(a) || !(value(a, env) == value(terms_of(first), env))) {
        return "from_terms changed the value or is not canonical";
    }
    const BigRational va = value(a, env);
    const BigRational vb = value(b, env);
    for (const auto& [got, want] :
         {std::pair{a + b, va.add(vb)}, std::pair{a - b, va.subtract(vb)},
          std::pair{a * b, va.multiply(vb)}, std::pair{-a, va.negate()},
          std::pair{a.scalar_mul(q(x)), va.multiply(q(x))}}) {
        if (!canonical(got) || !(value(got, env) == want)) {
            return "arithmetic";
        }
    }
    MvPoly power = MvPoly::one();
    for (std::size_t i = 0; i < n; ++i) {
        power = power * a;
    }
    if (!(a.pow(n) == power)) {
        return "pow is not the repeated product";
    }
    const auto read = a.evaluate(env);
    if (!read || !(*read == va)) {
        return "evaluate";
    }
    const auto product_rule = a.partial_derivative("x") * b + a * b.partial_derivative("x");
    if (!((a * b).partial_derivative("x") == product_rule)) {
        return "product rule";
    }
    if (!a.is_zero() && !(a.monic().scalar_mul(a.leading_coeff()) == a)) {
        return "monic";
    }
    return fuzz::pass();
}

auto order(const Codes& first, const Codes& second, const Codes& third) -> fuzz::Verdict {
    const Monomial a = tidy(monomial(first));
    const Monomial b = tidy(monomial(second));
    const Monomial c = tidy(monomial(third));
    // The definition: the larger degree, then the smaller exponent in the last variable that differs.
    const auto key = [](const Monomial& m) {
        const auto e = [&m](std::string_view name) { return -static_cast<std::int64_t>(m.degree_in(name)); };
        return std::tuple{m.total_degree(), e("z"), e("y"), e("x")};
    };
    if (Monomial::grevlex(a, b) != (key(a) <=> key(b))) {
        return "not the graded reverse lexicographic order";
    }
    const bool above = Monomial::grevlex_greater(a, b);
    const bool below = Monomial::grevlex_greater(b, a);
    if ((above && below) || (!above && !below) != (a == b)) {
        return "not a total order";
    }
    if (above != Monomial::grevlex_greater(a.multiply(c), b.multiply(c))) {
        return "not compatible with multiplication";
    }
    const Monomial product = a.multiply(c);
    const auto back = product.divide_exact(c);
    return product.divisible_by(c) && back && *back == a &&
                   product.total_degree() == a.total_degree() + c.total_degree()
               ? fuzz::pass()
               : fuzz::Verdict{"division of monomials"};
}

auto division(const Codes& first, const Codes& second) -> fuzz::Verdict {
    const MvPoly a = polynomial(first);
    const MvPoly b = polynomial(second);
    if (b.is_zero()) {
        const auto none = exact_divide(a, b);
        return !none && none == std::unexpected(MathError::division_by_zero) ? fuzz::pass()
                                                                    : fuzz::Verdict{"by zero"};
    }
    const auto back = exact_divide(a * b, b);
    if (!back || !(*back == a)) {
        return "a b / b is not a";
    }
    const auto quotient = exact_divide(a, b);
    if (quotient && !(*quotient * b == a)) {
        return "a wrong quotient";
    }
    return divides(a, b) == quotient.has_value() ? fuzz::pass() : fuzz::Verdict{"divides"};
}

// gcd(g u, g v) divides both and is divided by g.
auto common(const Codes& shared, const Codes& left, const Codes& right) -> fuzz::Verdict {
    const MvPoly g = polynomial(shared);
    const MvPoly a = g * polynomial(left);
    const MvPoly b = g * polynomial(right);
    const auto got = mvgcd(a, b);
    if (!got) {
        return got == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused: {}", to_string_view(got.error()))};
    }
    if (a.is_zero() && b.is_zero()) {
        return got->is_zero() ? fuzz::pass() : fuzz::Verdict{"gcd(0, 0)"};
    }
    if (!(got->leading_coeff() == q(1))) {
        return "not monic";
    }
    if (!divides(a, *got) || !divides(b, *got)) {
        return "does not divide the inputs";
    }
    return divides(*got, g) ? fuzz::pass() : fuzz::Verdict{"misses a common factor"};
}

// In five variables and with degrees for which the heuristic gcd needs too long numbers.
auto common_of_large(const Codes& shared, const Codes& left, const Codes& right) -> fuzz::Verdict {
    const auto large = [](const Codes& codes, std::int64_t constant) {
        std::vector<MvTerm> terms{MvTerm{Monomial{}, q(constant)}};
        for (const auto& [i, code] : std::views::enumerate(codes)) {
            Monomial m;
            auto rest = static_cast<std::uint64_t>(code);
            for (const std::string name : {"a", "b", "x", "y", "z"}) {
                m.powers.emplace_back(name, rest % 5);
                rest /= 5;
            }
            terms.push_back({m, q(i % 2 == 0 ? i + 1 : -i - 2)});
        }
        return MvPoly::from_terms(std::move(terms));
    };
    const MvPoly g = large(shared, 1);
    const MvPoly a = g * large(left, 2);
    const MvPoly b = g * large(right, 3);
    return mvgcd(a, b).transform([&](const MvPoly& w) {
        return divides(a, w) && divides(b, w) && divides(w, g) ? fuzz::pass() : fuzz::Verdict{"not the greatest common divisor"};
    }).value_or(fuzz::Verdict{"refused"});
}

// The same with x^s in place of x, and between bounds with monomials in front.
auto common_of_powers(const Codes& shared, const Codes& left, const Codes& right, std::size_t s, std::size_t m) -> fuzz::Verdict {
    const auto stretched = [&](const MvPoly& p) {
        auto terms = p.terms();
        for (auto& t : terms) {
            std::ranges::for_each(t.mon.powers, [&](auto& power) { power.second *= s; });
        }
        return MvPoly::from_terms(std::move(terms));
    };
    const MvPoly g = polynomial(shared);
    const MvPoly a = g * polynomial(left);
    const MvPoly b = g * polynomial(right);
    const auto small = mvgcd(a, b);
    if (!small || a.is_zero() || b.is_zero()) {
        return fuzz::skip();
    }
    if (!(mvgcd(stretched(a), stretched(b)) == small.transform(stretched))) {
        return "powers of x^s";
    }
    const MvPoly front = MvPoly::variable("x", m) * MvPoly::variable("y", 2 * m) * stretched(a);
    const MvPoly back = MvPoly::variable("x", 3 * m) * stretched(b);
    return small.transform(stretched).and_then([&](const MvPoly& known) {
        return mvgcd(front, back).transform([&](const MvPoly& w) {
            return divides(w, MvPoly::variable("x", m) * known) && divides(front, w) && divides(back, w) ? fuzz::pass() : fuzz::Verdict{"monomials in front"};
        });
    }).value_or(fuzz::Verdict{"refused with monomials in front"});
}

// Exponents at the end of the range: refused, or right.
auto huge(std::size_t e, std::size_t f) -> fuzz::Verdict {
    const MvPoly x = MvPoly::variable("x", e);
    const MvPoly y = MvPoly::variable("x", f);
    const MvPoly product = x * y;
    constexpr std::size_t top = std::numeric_limits<std::size_t>::max();
    const std::size_t want = f > top - e ? top : e + f;  // saturating
    if (product.total_degree() != want || product.degree_in("x") != want) {
        return "the degree wrapped round";
    }
    const auto at = product.evaluate(Env{{"x", q(2)}});
    if (at.has_value() != (want <= kMaxMvExponent)) {
        return "evaluate";
    }
    const auto g = mvgcd(x, y);
    if (!(g == Result<MvPoly>{MvPoly::variable("x", std::min(e, f))})) {
        return "mvgcd of two powers";
    }
    const auto quotient = exact_divide(product, y);
    return !quotient || *quotient == x || want != e + f ? fuzz::pass()
                                                        : fuzz::Verdict{"wrong quotient"};
}

auto inspect(const Codes& codes, const std::string& name) -> std::size_t {
    const MvPoly p = polynomial(codes);
    const Monomial lead = p.leading_monomial();
    const Monomial rest = lead.without_var(name);
    return p.variables().size() + p.total_degree() + p.degree_in(name) + lead.degree_in(name) +
           rest.total_degree() + (p.is_zero() ? 1 : 0) + (p.is_constant() ? 1 : 0) +
           (lead.is_one() ? 1 : 0) + p.constant_value().to_string().size();
}

auto made(std::int64_t c, const std::string& name, std::size_t e) -> bool {
    const MvPoly p = MvPoly::constant(q(c)) + MvPoly::variable(name, e % 50) + MvPoly::zero() +
                     MvPoly::one();
    return p.evaluate(Env{{name, q(1)}}) == Result<BigRational>{q(c + 2)};
}

auto valued(const Codes& codes, std::int64_t x) -> Result<std::string> {
    return polynomial(codes)
        .evaluate(Env{{"x", q(x)}, {"y", q(1)}})
        .transform([](const BigRational& v) { return v.to_string(); });
}

// The checked forms agree with the operators, and a power with repeated multiplication.
auto checked(const Codes& a, const Codes& b, std::int64_t n) -> fuzz::Verdict {
    const MvPoly p = polynomial(a);
    const MvPoly q = polynomial(b);
    const auto product = checked_multiply(p, q);
    if (!product || !(*product == p * q)) {
        return "checked_multiply";
    }
    MvPoly want = MvPoly::one();
    for (std::int64_t i = 0; i < n; ++i) {
        want = want * p;
    }
    const auto power = checked_pow(p, static_cast<std::size_t>(n));
    return !power || *power == want ? fuzz::pass() : fuzz::Verdict{"checked_pow"};
}

}  // namespace

auto main() -> int {
    const auto code = fuzz::integers(0, 44);
    const auto codes = fuzz::vectors_of(code, 0, 12);
    const auto small = fuzz::vectors_of(code, 0, 9);
    const auto point = fuzz::integers(-4, 4);
    const auto exponent = fuzz::mixed(fuzz::mapped(fuzz::integers(0, 200), [](std::int64_t v) {
                                          return static_cast<std::size_t>(v);
                                      }),
                                      fuzz::Arbitrary<std::size_t>::make(), 0.3);
    const auto polys = fuzz::mapped(small, polynomial);
    const auto name = fuzz::one_of(std::vector<std::string>{"x", "y", "z", "w", ""});
    const auto large_codes = fuzz::vectors_of(fuzz::integers(0, 3124), 1, 5);
    const auto count = [](std::int64_t from, std::int64_t to) { return fuzz::mapped(fuzz::integers(from, to), [](std::int64_t v) { return static_cast<std::size_t>(v); }); };
    return fuzz::Suite("fuzz: nimblecas.mvpoly", 150)
        .function("exact_divide",
                  [](const Codes& a, const Codes& b) {
                      return exact_divide(polynomial(a), polynomial(b))
                          .transform([](const MvPoly& p) { return p.terms().size(); });
                  },
                  codes, codes)
        .function("divides",
                  [](const Codes& a, const Codes& b) {
                      return divides(polynomial(a), polynomial(b));
                  },
                  codes, codes)
        .function("mvgcd",
                  [](const Codes& a, const Codes& b) {
                      return mvgcd(polynomial(a), polynomial(b))
                          .transform([](const MvPoly& p) { return p.terms().size(); });
                  },
                  small, small)
        .function("evaluate", valued, codes, point)
        .function("inspect", inspect, codes, name)
        .function("made", made, point, name, exponent)
        .function("checked_multiply",
                  [](const MvPoly& a, const MvPoly& b) {
                      return checked_multiply(a, b).transform(
                          [](const MvPoly& p) { return p.terms().size(); });
                  },
                  polys, polys)
        .function("checked_pow",
                  [](const MvPoly& a, std::size_t n) {
                      return checked_pow(a, n).transform(
                          [](const MvPoly& p) { return p.terms().size(); });
                  },
                  polys, fuzz::mixed(fuzz::mapped(fuzz::integers(0, 6),
                                                 [](std::int64_t v) {
                                                     return static_cast<std::size_t>(v);
                                                 }),
                                    fuzz::Arbitrary<std::size_t>::make(), 0.3))
        .law("checked", checked, small, small, fuzz::integers(0, 4))
        .law("ring", ring, codes, codes, point, point, point,
             fuzz::mapped(fuzz::integers(0, 4),
                          [](std::int64_t v) { return static_cast<std::size_t>(v); }))
        .law("order", order, codes, codes, codes)
        .law("division", division, codes, codes)
        .law("common", common, small, small, small)
        .law("common_of_large", common_of_large, large_codes, large_codes, large_codes)
        .law("common_of_powers", common_of_powers, small, small, small, count(1, 40), count(0, 200))
        .law("huge", huge, exponent, exponent)
        .run();
}
