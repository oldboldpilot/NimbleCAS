// Implementation of nimblecas.tensor_algebra.zero: a rational normal form over exact multivariate
// polynomials, and error-bounded evaluation for the refutations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.tensor_algebra.zero;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.mvpoly;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

// --- Error-bounded evaluation ------------------------------------------------

constexpr double kUlp = 1e-15;

[[nodiscard]] auto bounded(double value, double radius) -> Result<Enclosure> {
    const double widened = radius + kUlp * std::abs(value);
    if (!std::isfinite(value) || !std::isfinite(widened)) {
        return make_error<Enclosure>(MathError::domain_error);
    }
    return Enclosure{value, widened};
}

[[nodiscard]] auto times(Enclosure a, Enclosure b) -> Result<Enclosure> {
    return bounded(a.value * b.value, std::abs(a.value) * b.radius +
                                          std::abs(b.value) * a.radius + a.radius * b.radius);
}

[[nodiscard]] auto reciprocal(Enclosure a) -> Result<Enclosure> {
    const double size = std::abs(a.value);
    if (!(size > 2.0 * a.radius)) {
        return make_error<Enclosure>(MathError::domain_error);
    }
    return bounded(1.0 / a.value, a.radius / (size * (size - a.radius)));
}

[[nodiscard]] auto integer_power(Enclosure base, std::int64_t n) -> Result<Enclosure> {
    Enclosure result{1.0, 0.0};
    for (auto k = static_cast<std::uint64_t>(n < 0 ? -n : n); k > 0; k >>= 1U) {
        if ((k & 1U) != 0) {
            auto r = times(result, base);
            if (!r) {
                return r;
            }
            result = *r;
        }
        if (k > 1) {
            auto s = times(base, base);
            if (!s) {
                return s;
            }
            base = *s;
        }
    }
    return n < 0 ? reciprocal(result) : Result<Enclosure>{result};
}

[[nodiscard]] auto exponential(Enclosure a) -> Result<Enclosure> {
    const double v = std::exp(a.value);
    return bounded(v, v * std::expm1(a.radius));
}

[[nodiscard]] auto logarithm(Enclosure a) -> Result<Enclosure> {
    if (!(a.value > 2.0 * a.radius)) {
        return make_error<Enclosure>(MathError::domain_error);
    }
    return bounded(std::log(a.value), -std::log1p(-a.radius / a.value));
}

[[nodiscard]] auto apply_bounded(std::string_view name, Enclosure a) -> Result<Enclosure> {
    const double x = a.value;
    const double r = a.radius;
    if (name == "sin") {
        return bounded(std::sin(x), r + kUlp);
    }
    if (name == "cos") {
        return bounded(std::cos(x), r + kUlp);
    }
    if (name == "exp") {
        return exponential(a);
    }
    if (name == "log" || name == "ln") {
        return logarithm(a);
    }
    if (name == "abs") {
        return bounded(std::abs(x), r);
    }
    if (name == "sqrt") {
        if (!(x > 2.0 * r)) {
            return make_error<Enclosure>(MathError::domain_error);
        }
        return bounded(std::sqrt(x), r / std::sqrt(x));
    }
    if (name == "sinh") {
        return bounded(std::sinh(x), r * std::cosh(std::abs(x) + r));
    }
    if (name == "cosh") {
        return bounded(std::cosh(x), r * std::cosh(std::abs(x) + r));
    }
    if (name == "tanh") {
        return bounded(std::tanh(x), r);
    }
    if (name == "sech") {
        return bounded(1.0 / std::cosh(x), r);
    }
    const auto ratio = [&](std::string_view top, std::string_view bottom) -> Result<Enclosure> {
        const auto n = top.empty() ? Result<Enclosure>{Enclosure{1.0, 0.0}} : apply_bounded(top, a);
        const auto d = apply_bounded(bottom, a);
        if (!n || !d) {
            return make_error<Enclosure>(MathError::domain_error);
        }
        const auto inverse = reciprocal(*d);
        return inverse ? times(*n, *inverse) : inverse;
    };
    if (name == "tan") {
        return ratio("sin", "cos");
    }
    if (name == "cot") {
        return ratio("cos", "sin");
    }
    if (name == "sec") {
        return ratio("", "cos");
    }
    if (name == "csc") {
        return ratio("", "sin");
    }
    return make_error<Enclosure>(MathError::not_implemented);
}

[[nodiscard]] auto exact_integer(const Expr& e) -> std::optional<std::int64_t> {
    if (!std::holds_alternative<ConstantNode>(e.node().value)) {
        return std::nullopt;
    }
    const auto& c = std::get<ConstantNode>(e.node().value).value;
    if (std::holds_alternative<std::int64_t>(c)) {
        return std::get<std::int64_t>(c);
    }
    if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(c)) {
        const auto [num, den] = std::get<std::pair<std::int64_t, std::int64_t>>(c);
        if (den == 1) {
            return num;
        }
    }
    return std::nullopt;
}

}  // namespace

auto enclose(const Expr& e, const Bindings& bindings) -> Result<Enclosure> {
    return std::visit(
        [&]<typename T>(const T& n) -> Result<Enclosure> {
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return std::visit(
                    []<typename V>(const V& v) -> Result<Enclosure> {
                        if constexpr (std::is_same_v<V, std::int64_t>) {
                            return bounded(static_cast<double>(v), 0.0);
                        } else if constexpr (std::is_same_v<V, double>) {
                            return bounded(v, 0.0);
                        } else {
                            return bounded(static_cast<double>(v.first) /
                                               static_cast<double>(v.second),
                                           0.0);
                        }
                    },
                    n.value);
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                if (const auto it = bindings.find(n.name); it != bindings.end()) {
                    return bounded(it->second, 0.0);
                }
                if (n.name == "pi") {
                    return bounded(std::numbers::pi, 0.0);
                }
                if (n.name == "e") {
                    return bounded(std::numbers::e, 0.0);
                }
                return make_error<Enclosure>(MathError::domain_error);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                Enclosure sum{0.0, 0.0};
                return try_for_each(n.terms, [&](const Expr& term) -> Result<void> {
                    return enclose(term, bindings).and_then([&](const auto& v) { return bounded(sum.value + v.value, sum.radius + v.radius); }).transform(assign_to(sum));
                }).and_then([&]() -> Result<Enclosure> { return std::move(sum); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                Enclosure product{1.0, 0.0};
                return try_for_each(n.factors, [&](const Expr& factor) -> Result<void> {
                    return enclose(factor, bindings).and_then([&](const auto& v) { return times(product, v); }).transform(assign_to(product));
                }).and_then([&]() -> Result<Enclosure> { return std::move(product); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return enclose(n.base, bindings).and_then([&](const auto& base) -> Result<Enclosure> {
                    if (const auto k = exact_integer(n.exponent)) {
                        if (*k > 4096 || *k < -4096) {
                            return make_error<Enclosure>(MathError::not_implemented);
                        }
                        return integer_power(base, *k);
                    }
                    return enclose(n.exponent, bindings).and_then([&](const auto& exponent) -> Result<Enclosure> {
                        return logarithm(base).and_then([&](const auto& lg) -> Result<Enclosure> {
                            const auto scaled = times(exponent, lg);
                            return scaled ? exponential(*scaled) : scaled;
                        });
                    });
                });
            } else {
                if (n.args.size() != 1) {
                    return make_error<Enclosure>(MathError::not_implemented);
                }
                const auto arg = enclose(n.args.front(), bindings);
                return arg ? apply_bounded(n.name, *arg) : arg;
            }
        },
        e.node().value);
}

namespace {

// --- The normal form -----------------------------------------------------------
//
// A value is numerator / product(factor^k). Atoms stand for symbols and function
// applications; an atom that is a root carries its square, which mentions only earlier
// atoms, so reducing from the newest atom down gives one representative in
// Q[atoms] / (s^2 - square). A zero numerator is therefore a proof.

// Monomial comparison in nimblecas.mvpoly allocates, so these are kept low: past them the
// answer is "undecided" rather than a wait.
constexpr std::size_t kMaxTerms = 600;
constexpr std::size_t kMaxWork = 40'000;       // one multiplication
constexpr std::size_t kMaxBudget = 400'000;    // all of them
constexpr std::size_t kMaxNodes = 20'000;      // of the input
constexpr std::int64_t kMaxExponent = 32;
constexpr double kMaxPowerTerms = 60;            // of a power that is expanded

using Factors = std::vector<std::pair<MvPoly, std::int64_t>>;

struct Fraction {
    MvPoly num;
    Factors den;
};

struct Atom {
    Expr expr;
    std::string name;
    std::optional<MvPoly> square;
};

[[nodiscard]] auto to_i64(const BigInt& v) -> Result<std::int64_t> {
    const auto word = v.to_i64();
    return word ? Result<std::int64_t>{*word} : make_error<std::int64_t>(MathError::overflow);
}

[[nodiscard]] auto rational_of(std::int64_t num, std::int64_t den) -> Result<BigRational> {
    return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den));
}

[[nodiscard]] auto too_big() -> std::unexpected<MathError> {
    return std::unexpected{MathError::not_implemented};
}

[[nodiscard]] auto multiply_polys(const MvPoly& a, const MvPoly& b, std::size_t& spent)
    -> Result<MvPoly> {
    const std::size_t work = a.terms().size() * b.terms().size();
    spent += work;
    if (work > kMaxWork || spent > kMaxBudget) {
        return too_big();
    }
    MvPoly out = a * b;
    if (out.terms().size() > kMaxTerms) {
        return too_big();
    }
    return out;
}

[[nodiscard]] auto power_poly(const MvPoly& a, std::int64_t n, std::size_t& spent)
    -> Result<MvPoly> {
    MvPoly out = MvPoly::one();
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, n)), [&](std::int64_t i) -> Result<void> {
        return multiply_polys(out, a, spent).transform(assign_to(out));
    }).and_then([&]() -> Result<MvPoly> { return std::move(out); });
}

class Normaliser {
public:
    [[nodiscard]] auto normal(const Expr& e) -> Result<Fraction> {
        if (e.size() > kMaxNodes || ++visits_ > kMaxNodes) {
            return too_big();
        }
        return std::visit(
            [&]<typename T>(const T& n) -> Result<Fraction> {
                if constexpr (std::is_same_v<T, ConstantNode>) {
                    return constant(n);
                } else if constexpr (std::is_same_v<T, SymbolNode>) {
                    return atom(e, std::nullopt);
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    Fraction out{};
                    return try_for_each(n.terms, [&](const Expr& term) -> Result<void> {
                        return normal(term).and_then([&](const auto& value) { return add(out, value); }).transform(assign_to(out));
                    }).and_then([&]() -> Result<Fraction> { return std::move(out); });
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    Fraction out{MvPoly::one(), {}};
                    return try_for_each(n.factors, [&](const Expr& factor) -> Result<void> {
                        return normal(factor).and_then([&](const auto& value) { return multiply(out, value); }).transform(assign_to(out));
                    }).and_then([&]() -> Result<Fraction> { return std::move(out); });
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    return power(e, n);
                } else {
                    return function(e, n);
                }
            },
            e.node().value);
    }

    // overflow for a value with a coefficient that an Expr cannot hold.
    [[nodiscard]] auto to_expr(const Fraction& f) const -> Result<Expr> {
        return named_ ? make_error<Expr>(MathError::overflow) : write(f, false);
    }

private:
    // The argument of a function atom. A coefficient too large for an Expr becomes a symbol named by
    // its exact value: equal arguments stay equal, and nothing is assumed about the others.
    template <typename T>
    [[nodiscard]] auto argument(const T& value) -> Result<Expr> {
        return write(value, true);
    }

    [[nodiscard]] auto write(const Fraction& f, bool names) const -> Result<Expr> {
        return write(f.num, names).and_then([&](auto top) -> Result<Expr> {
            std::vector<Expr> factors{std::move(top)};
            return try_for_each(f.den, [&](const auto& entry) -> Result<void> {
                const auto& [poly, k] = entry;
                return write(poly, names).transform([&](auto base) { factors.push_back(Expr::power(std::move(base), Expr::integer(-k))); });
            }).and_then([&]() -> Result<Expr> {
                const Expr product = Expr::product(std::move(factors));
                auto out = simplify(product);
                return out || !names ? out : product;
            });
        });
    }

    [[nodiscard]] auto write(const MvPoly& p, bool names) const -> Result<Expr> {
        std::vector<Expr> terms;
        for (const auto& term : p.terms()) {
            const auto num = to_i64(term.coeff.numerator());
            const auto den = to_i64(term.coeff.denominator());
            const auto coeff = num && den ? Expr::rational(*num, *den) : make_error<Expr>(MathError::overflow);
            if (!coeff && !names) {
                return coeff;
            }
            named_ = named_ || !coeff;
            std::vector<Expr> factors{
                !coeff      ? Expr::symbol(std::format("#{}/{}", term.coeff.numerator().to_string(),
                                                       term.coeff.denominator().to_string()))
                : *den == 1 ? Expr::integer(*num)
                            : *coeff};
            for (const auto& [name, k] : term.mon.powers) {
                const auto it = std::ranges::find(atoms_, name, &Atom::name);
                factors.push_back(Expr::power(it->expr, Expr::integer(static_cast<std::int64_t>(k))));
            }
            terms.push_back(Expr::product(std::move(factors)));
        }
        const Expr sum = Expr::sum(std::move(terms));
        auto out = simplify(sum);
        // The order of the terms is that of the polynomial, so inside an atom `sum` serves as well.
        return out || !names ? out : sum;
    }

    [[nodiscard]] static auto constant(const ConstantNode& c) -> Result<Fraction> {
        if (std::holds_alternative<double>(c.value)) {
            return too_big();  // a double is not exact: nothing can be proved about it
        }
        if (std::holds_alternative<std::int64_t>(c.value)) {
            return Fraction{MvPoly::constant(BigRational::from_int(std::get<std::int64_t>(c.value))),
                            {}};
        }
        const auto [num, den] = std::get<std::pair<std::int64_t, std::int64_t>>(c.value);
        return rational_of(num, den).and_then([&](const auto& value) -> Result<Fraction> { return Fraction{MvPoly::constant(value), {}}; });
    }

    // The variable standing for `e`, created on first use with the given square.
    [[nodiscard]] auto atom(const Expr& e, std::optional<MvPoly> square) -> Result<Fraction> {
        auto it = std::ranges::find_if(atoms_, [&](const Atom& a) { return a.expr == e; });
        if (it == atoms_.end()) {
            atoms_.push_back(Atom{e, std::format("v{:06}", atoms_.size()), std::move(square)});
            it = std::prev(atoms_.end());
        }
        return Fraction{MvPoly::variable(it->name), {}};
    }

    [[nodiscard]] auto reduce(MvPoly p) const -> Result<MvPoly> {
        return try_find_first(atoms_ | std::views::reverse, [&](const Atom& a) -> Result<std::optional<MvPoly>> {
            if (!a.square || p.degree_in(a.name) < 2) {
                return {};
            }
            MvPoly out;
            std::vector<MvTerm> low;
            return try_find_first(p.terms(), [&](const auto& term) -> Result<std::optional<std::optional<MvPoly>>> {
                const std::size_t k = term.mon.degree_in(a.name);
                if (k < 2) {
                    low.push_back(term);
                    return {};
                }
                Monomial rest = term.mon.without_var(a.name);
                if (k % 2 == 1) {
                    rest = rest.multiply(Monomial{{{a.name, 1}}});
                }
                return power_poly(*a.square, static_cast<std::int64_t>(k / 2), spent_).and_then([&](const auto& sq) { return multiply_polys(MvPoly::from_terms({MvTerm{rest, term.coeff}}), sq, spent_); }).and_then([&](const auto& part) -> Result<std::optional<std::optional<MvPoly>>> {
                    out = out + part;
                    if (out.terms().size() > kMaxTerms) {
                        return too_big();
                    }
                    return {};
                });
            }).and_then([&](auto settled) -> Result<std::optional<MvPoly>> {
                if (settled) {
                    return *std::move(settled);
                }
                p = out + MvPoly::from_terms(std::move(low));
                return {};
            });
        }).and_then([&](auto decided) -> Result<MvPoly> {
            if (decided) {
                return *std::move(decided);
            }
            return p;
        });
    }

    [[nodiscard]] auto product(const MvPoly& a, const MvPoly& b) const -> Result<MvPoly> {
        auto p = multiply_polys(a, b, spent_);
        return p ? reduce(std::move(*p)) : p;
    }

    // Removes denominator factors that divide the numerator. For a root s in the denominator,
    // num / s = num s / s^2.
    auto cancel(Fraction& f) const -> void {
        if (f.num.is_zero()) {
            f.den.clear();
            return;
        }
        for (auto& [factor, k] : f.den) {
            while (k > 0) {
                if (auto q = exact_divide(f.num, factor)) {
                    f.num = std::move(*q);
                    --k;
                    continue;
                }
                const auto it = std::ranges::find_if(atoms_, [&](const Atom& a) {
                    return a.square && factor == MvPoly::variable(a.name);
                });
                if (it == atoms_.end()) {
                    break;
                }
                const auto raised = product(f.num, factor);
                if (!raised) {
                    break;
                }
                auto q = exact_divide(*raised, *it->square);
                if (!q) {
                    break;
                }
                f.num = std::move(*q);
                --k;
            }
        }
        std::erase_if(f.den, [](const auto& entry) { return entry.second == 0; });
    }

    static auto exponent_of(const Factors& den, const MvPoly& factor) -> std::int64_t {
        for (const auto& [f, k] : den) {
            if (f == factor) {
                return k;
            }
        }
        return 0;
    }

    static auto raise_factor(Factors& den, const MvPoly& factor, std::int64_t k) -> void {
        for (auto& [f, have] : den) {
            if (f == factor) {
                have += k;
                return;
            }
        }
        den.emplace_back(factor, k);
    }

    [[nodiscard]] auto multiply(const Fraction& a, const Fraction& b) const -> Result<Fraction> {
        return product(a.num, b.num).and_then([&](auto num) -> Result<Fraction> {
            Fraction out{std::move(num), a.den};
            for (const auto& [f, k] : b.den) {
                raise_factor(out.den, f, k);
            }
            cancel(out);
            return std::move(out);
        });
    }

    [[nodiscard]] auto add(const Fraction& a, const Fraction& b) const -> Result<Fraction> {
        Factors common = a.den;
        for (const auto& [f, k] : b.den) {
            if (const auto have = exponent_of(common, f); have < k) {
                raise_factor(common, f, k - have);
            }
        }
        MvPoly num;
        return try_for_each(std::array{std::cref(a), std::cref(b)}, [&](const Fraction& part) -> Result<void> {
            MvPoly scaled = part.num;
            return try_for_each(common, [&](const auto& entry) -> Result<void> {
                const auto& [f, k] = entry;
                auto i = exponent_of(part.den, f);
                return try_repeat([&] { return i < k; }, [&]() -> Result<void> {
                    return product(scaled, f).transform([&](auto next) {
                        scaled = std::move(next);
                        ++i;
                    });
                });
            }).transform([&] { num = num + scaled; });
        }).and_then([&]() -> Result<Fraction> {
            if (num.terms().size() > kMaxTerms) {
                return too_big();
            }
            Fraction out{std::move(num), std::move(common)};
            cancel(out);
            return std::move(out);
        });
    }

    [[nodiscard]] auto invert(const Fraction& f) const -> Result<Fraction> {
        if (f.num.is_zero()) {
            return std::unexpected{MathError::division_by_zero};
        }
        MvPoly top = MvPoly::one();
        return try_for_each(f.den, [&](const auto& entry) -> Result<void> {
            const auto& [factor, k] = entry;
            return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, k)), [&](std::int64_t i) -> Result<void> {
                return product(top, factor).transform(assign_to(top));
            });
        }).and_then([&]() -> Result<Fraction> {
            // Split the numerator into its constant, the powers of atoms common to all terms and
            // the rest, so that later common denominators can match them one by one.
            Monomial common = f.num.leading_monomial();
            for (const auto& term : f.num.terms()) {
                Monomial next;
                for (const auto& [name, k] : common.powers) {
                    if (const auto have = std::min(k, term.mon.degree_in(name)); have > 0) {
                        next.powers.emplace_back(name, have);
                    }
                }
                common = std::move(next);
            }
            std::vector<MvTerm> rest;
            for (const auto& term : f.num.terms()) {
                rest.push_back(MvTerm{term.mon.divide_exact(common).value_or(term.mon), term.coeff});
            }
            const MvPoly remainder = MvPoly::from_terms(std::move(rest));
            return remainder.leading_coeff().reciprocal().and_then([&](const auto& scale) -> Result<Fraction> {
                Fraction out{top.scalar_mul(scale), {}};
                for (const auto& [name, k] : common.powers) {
                    out.den.emplace_back(MvPoly::variable(name), static_cast<std::int64_t>(k));
                }
                if (const MvPoly monic = remainder.monic(); !monic.is_constant()) {
                    out.den.emplace_back(monic, 1);
                }
                cancel(out);
                return std::move(out);
            });
        });
    }

    [[nodiscard]] auto integer_power(const Fraction& base, std::int64_t n) const
        -> Result<Fraction> {
        if (n > kMaxExponent || n < -kMaxExponent) {
            return too_big();
        }
        Fraction step = base;
        return (n < 0 ? invert(base).transform(assign_to(step)) : Result<void>{}).and_then([&]() -> Result<Fraction> {
            Fraction out{MvPoly::one(), {}};
            return try_for_each(std::views::iota(std::int64_t{0}) | std::views::take_while([&](std::int64_t i) { return i < (n < 0 ? -n : n); }), [&](std::int64_t i) -> Result<void> {
                return multiply(out, step).transform(assign_to(out));
            }).and_then([&]() -> Result<Fraction> { return std::move(out); });
        });
    }

    // sqrt(N / D): with D S'^2 = S^2, this is sqrt(N S') / |S|.
    [[nodiscard]] auto square_root(const Fraction& q) -> Result<Fraction> {
        MvPoly radicand = q.num;
        MvPoly divisor = MvPoly::one();
        return try_for_each(q.den, [&](const auto& entry) -> Result<void> {
            const auto& [factor, k] = entry;
            return (k % 2 == 1 ? product(radicand, factor).transform(assign_to(radicand)) : Result<void>{}).and_then([&]() -> Result<void> {
                return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, (k + 1) / 2)), [&](std::int64_t i) -> Result<void> {
                    return product(divisor, factor).transform(assign_to(divisor));
                });
            });
        }).and_then([&]() -> Result<Fraction> {
            Fraction root{};
            const auto exact = constant_root(radicand);
            const auto branch = [&]() -> Result<void> {
                if (exact) {
                    root.num = MvPoly::constant(*exact);
                } else {
                    return zip_results(argument(radicand), Expr::rational(1, 2)).and_then(unpacked([&](Expr inside, const Expr& half) {
                        return atom(Expr::power(std::move(inside), half), radicand);
                    })).transform(assign_to(root));
                }
                return {};
            };
            return branch().and_then([&]() -> Result<Fraction> {
                if (divisor == MvPoly::one()) {
                    return std::move(root);
                }
                return absolute(Fraction{divisor, {}}).and_then([&](const auto& size) -> Result<Fraction> {
                    return product(divisor, divisor).and_then([&](auto squared) { return invert(Fraction{std::move(squared), {}}); }).and_then([&](const auto& inverse) -> Result<Fraction> {
                        auto scaled = multiply(root, size);
                        return scaled ? multiply(*scaled, inverse) : scaled;
                    });
                });
            });
        });
    }

    // The square root of a constant that is a perfect square.
    [[nodiscard]] static auto constant_root(const MvPoly& p) -> std::optional<BigRational> {
        if (!p.is_constant() || p.constant_value().sign() < 0) {
            return std::nullopt;
        }
        const auto value = p.constant_value();
        const auto num = to_i64(value.numerator());
        const auto den = to_i64(value.denominator());
        if (!num || !den) {
            return std::nullopt;
        }
        const auto rn = std::llround(std::sqrt(static_cast<double>(*num)));
        const auto rd = std::llround(std::sqrt(static_cast<double>(*den)));
        if (rn > 3'000'000'000LL || rd > 3'000'000'000LL || rn * rn != *num || rd * rd != *den) {
            return std::nullopt;
        }
        const auto out = rational_of(rn, rd);
        return out ? std::optional{*out} : std::nullopt;
    }

    [[nodiscard]] auto absolute(const Fraction& u) -> Result<Fraction> {
        return argument(u).and_then([&](auto inside) -> Result<Fraction> {
            const Expr call = Expr::apply("abs", {std::move(inside)});
            if (!u.den.empty()) {
                return atom(call, std::nullopt);
            }
            return product(u.num, u.num).and_then([&](auto squared) -> Result<Fraction> { return atom(call, std::move(squared)); });
        });
    }

    // base^k, expanded where that is small, and otherwise an atom: the same one for equal bases.
    // `terms` is the number of terms that are multiplied out k times: those of the base, or for a root
    // those under it.
    [[nodiscard]] auto raise(const Fraction& base, std::int64_t k, std::size_t terms) -> Result<Fraction> {
        const auto order = static_cast<double>(k < 0 ? -(k + 1) : k);
        double expected = 1.0;  // the number of monomials of degree k in that many terms
        for (std::size_t i = 1; i < terms && expected <= kMaxPowerTerms; ++i) {
            expected *= (order + static_cast<double>(i)) / static_cast<double>(i);
        }
        // Low powers are always expanded: they are what identities are made of, and like terms meet in them.
        if (order <= 8 || (order < static_cast<double>(kMaxExponent) && expected <= kMaxPowerTerms)) {
            return integer_power(base, k);
        }
        auto inside = argument(base);
        return inside ? atom(Expr::power(std::move(*inside), Expr::integer(k)), std::nullopt)
                      : std::unexpected{inside.error()};
    }

    [[nodiscard]] auto power(const Expr& whole, const PowerNode& n) -> Result<Fraction> {
        if (const auto k = exact_integer(n.exponent)) {
            auto base = normal(n.base);
            return base ? raise(*base, *k, base->num.terms().size()) : base;
        }
        if (std::holds_alternative<SymbolNode>(n.base.node().value) &&
            std::get<SymbolNode>(n.base.node().value).name == "e") {
            auto u = normal(n.exponent);
            return u ? exponential(*u) : u;
        }
        if (std::holds_alternative<ConstantNode>(n.exponent.node().value)) {
            const auto& c = std::get<ConstantNode>(n.exponent.node().value).value;
            if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(c)) {
                const auto [num, den] = std::get<std::pair<std::int64_t, std::int64_t>>(c);
                if (den == 2) {
                    auto base = normal(n.base);
                    if (!base) {
                        return base;
                    }
                    auto root = square_root(*base);
                    return root ? raise(*root, num, base->num.terms().size()) : root;
                }
            } else if (std::holds_alternative<double>(c)) {
                return too_big();
            }
        }
        // An exponent that is a number only after evaluation, such as 2^4.
        if (!std::holds_alternative<ConstantNode>(n.exponent.node().value)) {
            const auto exponent = normal(n.exponent);
            if (exponent && exponent->den.empty() && exponent->num.is_constant()) {
                const auto value = exponent->num.constant_value();
                const auto num = to_i64(value.numerator());
                const auto den = to_i64(value.denominator());
                const auto number = num && den ? Expr::rational(*num, *den) : make_error<Expr>(MathError::overflow);
                if (number) {
                    const Expr evaluated = Expr::power(n.base, *den == 1 ? Expr::integer(*num) : *number);
                    return power(evaluated, std::get<PowerNode>(evaluated.node().value));
                }
            }
        }
        return atom(whole, std::nullopt);
    }

    // exp(sum c_i m_i) = product exp(m_i / q_i)^(p_i), so that exponentials multiply.
    [[nodiscard]] auto exponential(const Fraction& u) -> Result<Fraction> {
        const auto opaque = [&]() -> Result<Fraction> {
            return argument(u).and_then([&](auto inside) -> Result<Fraction> { return atom(Expr::apply("exp", {std::move(inside)}), std::nullopt); });
        };
        if (!u.den.empty()) {
            return opaque();
        }
        Fraction out{MvPoly::one(), {}};
        return try_find_first(u.num.terms(), [&](const auto& term) -> Result<std::optional<Fraction>> {
            const auto p = to_i64(term.coeff.numerator());
            const auto q = to_i64(term.coeff.denominator());
            if (!p || !q || *p > kMaxExponent || *p < -kMaxExponent) {
                return opaque();
            }
            return rational_of(1, *q).and_then([&](const auto& unit) { return argument(MvPoly::from_terms({MvTerm{term.mon, unit}})); }).and_then([&](auto inside) { return atom(Expr::apply("exp", {std::move(inside)}), std::nullopt); }).and_then([&](const auto& base) { return integer_power(base, *p); }).and_then([&](const auto& raised) { return multiply(out, raised); }).and_then([&](auto next) -> Result<std::optional<Fraction>> {
                out = std::move(next);
                return {};
            });
        }).and_then([&](auto decided) -> Result<Fraction> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(out);
        });
    }

    // The pair (sin u, cos u) or (sinh u, cosh u) of one sign-normalised argument. The first
    // is a free atom; the square of the second is 1 - cos^2 ... expressed in it.
    [[nodiscard]] auto pair_of(Fraction u, bool circular)
        -> Result<std::pair<Fraction, Fraction>> {
        const bool negated = !u.num.is_zero() && u.num.leading_coeff().sign() < 0;
        if (negated) {
            u.num = -u.num;
        }
        if (u.num.is_zero()) {
            return std::pair{Fraction{}, Fraction{MvPoly::one(), {}}};
        }
        return argument(u).and_then([&](const auto& inside) -> Result<std::pair<Fraction, Fraction>> {
            // sin^2 = 1 - cos^2 and cosh^2 = 1 + sinh^2.
            return atom(Expr::apply(circular ? "cos" : "sinh", {inside}), std::nullopt).and_then([&](auto base) -> Result<std::pair<Fraction, Fraction>> {
                const MvPoly square = base.num * base.num;
                return atom(Expr::apply(circular ? "sin" : "cosh", {inside}),
                                  circular ? MvPoly::one() - square : MvPoly::one() + square).and_then([&](auto other) -> Result<std::pair<Fraction, Fraction>> {
                    Fraction& odd = circular ? other : base;
                    Fraction& even = circular ? base : other;
                    if (negated) {
                        odd.num = -odd.num;
                    }
                    return std::pair{std::move(odd), std::move(even)};
                });
            });
        });
    }

    [[nodiscard]] auto circular(Fraction u) -> Result<std::pair<Fraction, Fraction>> {
        return pair_of(std::move(u), true);
    }

    [[nodiscard]] auto hyperbolic(Fraction u) -> Result<std::pair<Fraction, Fraction>> {
        return pair_of(std::move(u), false);
    }

    [[nodiscard]] auto function(const Expr& whole, const FunctionNode& n) -> Result<Fraction> {
        const std::string& name = n.name;
        if (n.args.size() != 1 || name == "Derivative") {
            return atom(whole, std::nullopt);
        }
        return normal(n.args.front()).and_then([&](const auto& u) -> Result<Fraction> {
            const auto over = [&](const Fraction& top, const Fraction& bottom) -> Result<Fraction> {
                auto inverse = invert(bottom);
                return inverse ? multiply(top, *inverse) : inverse;
            };
            const Fraction unit{MvPoly::one(), {}};
            if (name == "sin" || name == "cos" || name == "tan" || name == "cot" || name == "sec" ||
                name == "csc") {
                return circular(u).and_then([&](const auto& sc) -> Result<Fraction> {
                    const auto& [s, c] = sc;
                    if (name == "sin") {
                        return s;
                    }
                    if (name == "cos") {
                        return c;
                    }
                    if (name == "tan") {
                        return over(s, c);
                    }
                    if (name == "cot") {
                        return over(c, s);
                    }
                    return over(unit, name == "sec" ? c : s);
                });
            }
            if (name == "exp") {
                return exponential(u);
            }
            if (name == "sinh" || name == "cosh" || name == "tanh" || name == "sech") {
                return hyperbolic(u).and_then([&](const auto& hc) -> Result<Fraction> {
                    const auto& [s, c] = hc;
                    if (name == "sinh") {
                        return s;
                    }
                    if (name == "cosh") {
                        return c;
                    }
                    return name == "tanh" ? over(s, c) : over(unit, c);
                });
            }
            if (name == "sqrt") {
                return square_root(u);
            }
            if (name == "abs") {
                return absolute(u);
            }
            return argument(u).and_then([&](auto inside) -> Result<Fraction> { return atom(Expr::apply(name == "log" ? "ln" : name, {std::move(inside)}), std::nullopt); });
        });
    }

    std::vector<Atom> atoms_;
    std::size_t visits_{};
    mutable std::size_t spent_{};
    mutable bool named_ = false;  // an atom holds a symbol that stands for a number
};

auto free_symbols(const Expr& e, std::set<std::string>& out) -> void {
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                if (n.name != "pi" && n.name != "e") {
                    out.insert(n.name);
                }
            } else if constexpr (std::is_same_v<T, AddNode>) {
                for (const Expr& t : n.terms) {
                    free_symbols(t, out);
                }
            } else if constexpr (std::is_same_v<T, MulNode>) {
                for (const Expr& f : n.factors) {
                    free_symbols(f, out);
                }
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                free_symbols(n.base, out);
                free_symbols(n.exponent, out);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                for (const Expr& a : n.args) {
                    free_symbols(a, out);
                }
            }
        },
        e.node().value);
}

// Whether e is certainly nonzero at one of the sample points.
[[nodiscard]] auto refuted(const Expr& e) -> bool {
    static constexpr std::array<double, 13> kValues{0.3137,  0.7071, 1.2345,  1.8312, 2.6457,
                                                    0.5772,  3.3019, 0.1234,  4.1231, 1.0723,
                                                    -0.4142, -1.618, -0.2718};
    std::set<std::string> names;
    free_symbols(e, names);
    for (std::size_t point = 0; point < 2 * kValues.size(); ++point) {
        Bindings bindings;
        std::size_t next = point;
        for (const std::string& name : names) {
            bindings.emplace(name, kValues.at(next % kValues.size()));
            next += point < kValues.size() ? 3 : 7;
        }
        const auto v = enclose(e, bindings);
        if (v && std::abs(v->value) > v->radius) {
            return true;
        }
    }
    return false;
}

}  // namespace

auto to_string_view(Proof p) -> std::string_view {
    switch (p) {
        case Proof::yes:
            return "yes";
        case Proof::no:
            return "no";
        default:
            return "undecided";
    }
}

auto tidy(const Expr& e) -> Result<Expr> {
    return simplify(e).and_then([&](auto plain) -> Result<Expr> {
        Normaliser normaliser;
        const auto value = normaliser.normal(plain);
        if (!value) {
            return plain;
        }
        if (value->num.is_zero()) {
            return Expr::integer(0);
        }
        const auto rebuilt = normaliser.to_expr(*value);
        if (!rebuilt || rebuilt->size() >= plain.size()) {
            return plain;
        }
        return *rebuilt;
    });
}

auto prove_zero(const Expr& e) -> Result<Proof> {
    Normaliser normaliser;
    const auto value = normaliser.normal(e);
    if (value && value->num.is_zero()) {
        return Proof::yes;
    }
    if (!value && value.error() == MathError::division_by_zero) {
        return std::unexpected{value.error()};
    }
    return refuted(e) ? Proof::no : Proof::undecided;
}

auto prove_all_zero(std::span<const Expr> es) -> Result<Proof> {
    Proof out = Proof::yes;
    return try_find_first(es, [&](const Expr& e) -> Result<std::optional<Proof>> {
        return prove_zero(e).and_then([&](const auto& p) -> Result<std::optional<Proof>> {
            if (p == Proof::no) {
                return Proof::no;
            }
            if (p == Proof::undecided) {
                out = Proof::undecided;
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<Proof> {
        if (decided) {
            return *std::move(decided);
        }
        return std::move(out);
    });
}

auto substitute_symbols(const Expr& e, std::span<const std::pair<std::string, Expr>> values)
    -> Expr {
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            const auto each = [&](const std::vector<Expr>& items) {
                std::vector<Expr> out;
                out.reserve(items.size());
                for (const Expr& item : items) {
                    out.push_back(substitute_symbols(item, values));
                }
                return out;
            };
            if constexpr (std::is_same_v<T, SymbolNode>) {
                for (const auto& [name, value] : values) {
                    if (name == n.name) {
                        return value;
                    }
                }
                return e;
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                return e;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return Expr::sum(each(n.terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return Expr::product(each(n.factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return Expr::power(substitute_symbols(n.base, values),
                                   substitute_symbols(n.exponent, values));
            } else {
                return Expr::apply(n.name, each(n.args));
            }
        },
        e.node().value);
}

}  // namespace nimblecas
