// @author Olumuyiwa Oluwasanmi

module nimblecas.physical_units;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.simplify;
import nimblecas.rational_null_space;

namespace nimblecas {
namespace {

constexpr std::array<std::string_view, 7> kBase{"kg", "m", "s", "A", "K", "mol", "cd"};

template <class... Fs>
struct Overloaded : Fs... {
    using Fs::operator()...;
};

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto ten_to(std::int64_t n) -> BigRational { return whole(10).pow(n).value_or(whole(1)); }  // 10 is not 0, so it succeeds

struct UnitRow {
    std::string_view name;
    std::array<int, 7> powers{};
    std::int64_t numerator = 1;
    std::int64_t denominator = 1;
    int exponent = 0;  // the factor is numerator / denominator 10^exponent
    bool prefixes = false;
};
// The exact values are those of the SI brochure and of NIST SP 811, appendix B.
constexpr std::array kUnits{
    UnitRow{"m", {0, 1}, 1, 1, 0, true},
    UnitRow{"g", {1}, 1, 1, -3, true},
    UnitRow{"s", {0, 0, 1}, 1, 1, 0, true},
    UnitRow{"A", {0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"K", {0, 0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"mol", {0, 0, 0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"cd", {0, 0, 0, 0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"rad", {}, 1, 1, 0, true},
    UnitRow{"sr", {}, 1, 1, 0, true},
    UnitRow{"Hz", {0, 0, -1}, 1, 1, 0, true},
    UnitRow{"N", {1, 1, -2}, 1, 1, 0, true},
    UnitRow{"Pa", {1, -1, -2}, 1, 1, 0, true},
    UnitRow{"J", {1, 2, -2}, 1, 1, 0, true},
    UnitRow{"W", {1, 2, -3}, 1, 1, 0, true},
    UnitRow{"C", {0, 0, 1, 1}, 1, 1, 0, true},
    UnitRow{"V", {1, 2, -3, -1}, 1, 1, 0, true},
    UnitRow{"F", {-1, -2, 4, 2}, 1, 1, 0, true},
    UnitRow{"ohm", {1, 2, -3, -2}, 1, 1, 0, true},
    UnitRow{"S", {-1, -2, 3, 2}, 1, 1, 0, true},
    UnitRow{"Wb", {1, 2, -2, -1}, 1, 1, 0, true},
    UnitRow{"T", {1, 0, -2, -1}, 1, 1, 0, true},
    UnitRow{"H", {1, 2, -2, -2}, 1, 1, 0, true},
    UnitRow{"lm", {0, 0, 0, 0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"lx", {0, -2, 0, 0, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"Bq", {0, 0, -1}, 1, 1, 0, true},
    UnitRow{"Gy", {0, 2, -2}, 1, 1, 0, true},
    UnitRow{"Sv", {0, 2, -2}, 1, 1, 0, true},
    UnitRow{"kat", {0, 0, -1, 0, 0, 1}, 1, 1, 0, true},
    UnitRow{"L", {0, 3}, 1, 1, -3, true},
    UnitRow{"l", {0, 3}, 1, 1, -3, true},
    UnitRow{"t", {1}, 1, 1, 3, true},
    UnitRow{"bar", {1, -1, -2}, 1, 1, 5, true},
    UnitRow{"eV", {1, 2, -2}, 1602176634, 1, -28, true},
    UnitRow{"min", {0, 0, 1}, 60},
    UnitRow{"h", {0, 0, 1}, 3600},
    UnitRow{"d", {0, 0, 1}, 86400},
    UnitRow{"au", {0, 1}, 149597870700},
    UnitRow{"atm", {1, -1, -2}, 101325},
    UnitRow{"torr", {1, -1, -2}, 101325, 760},
    UnitRow{"mmHg", {1, -1, -2}, 133322387415, 1, -9},
    UnitRow{"cal", {1, 2, -2}, 4184, 1, -3},
    UnitRow{"in", {0, 1}, 254, 1, -4},
    UnitRow{"ft", {0, 1}, 3048, 1, -4},
    UnitRow{"yd", {0, 1}, 9144, 1, -4},
    UnitRow{"mi", {0, 1}, 1609344, 1, -3},
    UnitRow{"lb", {1}, 45359237, 1, -8},
    UnitRow{"oz", {1}, 45359237, 16, -8},
    UnitRow{"lbf", {1, 1, -2}, 44482216152605, 1, -13},
    UnitRow{"psi", {1, -1, -2}, 44482216152605, 64516, -5},  // lbf / in^2, and in^2 = 64516e-8 m^2
    UnitRow{"BTU", {1, 2, -2}, 105505585262, 1, -8},
    UnitRow{"hp", {1, 2, -3}, 74569987158227022, 1, -14},
    UnitRow{"degC", {0, 0, 0, 0, 1}},
    UnitRow{"degF", {0, 0, 0, 0, 1}, 5, 9},
    UnitRow{"degR", {0, 0, 0, 0, 1}, 5, 9},
};
constexpr std::array<std::pair<std::string_view, int>, 24> kPrefixes{{{"q", -30}, {"r", -27}, {"y", -24}, {"z", -21}, {"a", -18}, {"f", -15}, {"p", -12}, {"n", -9}, {"u", -6}, {"m", -3}, {"c", -2}, {"da", 1},
                                                                      {"d", -1}, {"h", 2}, {"k", 3}, {"M", 6}, {"G", 9}, {"T", 12}, {"P", 15}, {"E", 18}, {"Z", 21}, {"Y", 24}, {"R", 27}, {"Q", 30}}};

auto unit_of(const UnitRow& row, int prefix) -> Result<PhysicalUnit> {
    PhysicalUnit out;
    std::ranges::transform(row.powers, out.powers.begin(), [](int p) { return Rational::from_int(p); });
    if (row.name == "degC") {
        out.offset = whole(27315).multiply(ten_to(-2));
    } else if (row.name == "degF") {
        out.offset = whole(45967).multiply(ten_to(-2)).multiply(whole(5)).multiply(whole(9).pow(-1).value_or(whole(1)));
    }
    return whole(row.numerator).divide(whole(row.denominator)).transform([&](const BigRational& f) {
        out.factor = f.multiply(ten_to(row.exponent + prefix));
        return out;
    });
}
auto find_unit(std::string_view name) -> Result<PhysicalUnit> {
    if (const auto it = std::ranges::find(kUnits, name, &UnitRow::name); it != kUnits.end()) {
        return unit_of(*it, 0);
    }
    for (const auto& [prefix, exponent] : kPrefixes) {
        if (name.starts_with(prefix)) {
            const auto it = std::ranges::find(kUnits, name.substr(prefix.size()), &UnitRow::name);
            if (it != kUnits.end() && it->prefixes) {
                return unit_of(*it, exponent);
            }
        }
    }
    return make_error<PhysicalUnit>(MathError::syntax_error);
}

// a + scale b
auto combined(const UnitPowers& a, const UnitPowers& b, const Rational& scale) -> Result<UnitPowers> {
    Result<UnitPowers> out{std::in_place};
    for (const auto& [i, pair] : std::views::enumerate(std::views::zip(a, b))) {
        const auto& [x, y] = pair;
        const auto sum = y.multiply(scale).and_then([&](const Rational& p) { return x.add(p); });
        if (!sum) {
            return make_error<UnitPowers>(sum.error());
        }
        out->at(static_cast<std::size_t>(i)) = *sum;
    }
    return out;
}

// A unit with the number of symbols in it, counted with their powers, which bounds the size of the factor.
struct Counted {
    PhysicalUnit unit;
    std::int64_t weight = 0;
};
constexpr std::int64_t kMaxWeight = 200;

class UnitReader {
public:
    explicit UnitReader(std::string_view text) : rest_{text} {}
    auto read() -> Result<PhysicalUnit> {
        return product(0).and_then([&](const Counted& c) { return rest_.empty() ? Result<PhysicalUnit>{c.unit} : make_error<PhysicalUnit>(MathError::syntax_error); });
    }

private:
    static auto fail(MathError e = MathError::syntax_error) -> Result<Counted> { return make_error<Counted>(e); }
    auto skip() -> void {
        while (rest_.starts_with(' ')) {
            rest_.remove_prefix(1);
        }
    }
    auto take(char c) -> bool {
        skip();
        const bool found = rest_.starts_with(c);
        if (found) {
            rest_.remove_prefix(1);
        }
        return found;
    }
    // The longest beginning of the rest with characters of one kind, which is taken off.
    template <class F>
    auto take_while(F kind) -> std::string_view {
        const auto size = static_cast<std::size_t>(std::ranges::distance(rest_ | std::views::take_while(kind)));
        const std::string_view out = rest_.substr(0, size);
        rest_.remove_prefix(size);
        return out;
    }
    static auto times(const Counted& a, const Counted& b, std::int64_t power) -> Result<Counted> {
        const std::int64_t weight = a.weight + b.weight * std::abs(power);
        if (weight > kMaxWeight) {
            return fail(MathError::overflow);
        }
        if (!a.unit.offset.is_zero() || !b.unit.offset.is_zero()) {
            return fail(MathError::domain_error);
        }
        return combined(a.unit.powers, b.unit.powers, Rational::from_int(power)).and_then([&](const UnitPowers& powers) {
            return b.unit.factor.pow(power).transform([&](const BigRational& f) { return Counted{.unit = {.powers = powers, .factor = a.unit.factor.multiply(f), .offset = {}}, .weight = weight}; });
        });
    }
    auto product(int depth) -> Result<Counted> {
        auto out = factor(depth);
        bool divided = false;
        while (out) {
            skip();
            if (rest_.empty() || rest_.starts_with(')')) {
                return out;
            }
            const bool division = take('/');
            if (!division) {
                (void)take('*');
                if (divided) {
                    return fail();
                }
            }
            divided = divided || division;
            const auto next = factor(depth);
            out = next ? times(*out, *next, division ? -1 : 1) : next;
        }
        return out;
    }
    auto factor(int depth) -> Result<Counted> {
        return primary(depth).and_then([&](const Counted& base) -> Result<Counted> {
            if (!take('^')) {
                return base;
            }
            const bool negative = take('-');
            const std::string_view digits = take_while([](char c) { return c >= '0' && c <= '9'; });
            if (digits.empty()) {
                return fail();
            }
            std::int64_t power = 0;
            for (const char c : digits) {
                power = std::min<std::int64_t>(10 * power + (c - '0'), 1000);
            }
            if (power > 100) {
                return fail(MathError::overflow);
            }
            return times({}, base, negative ? -power : power);
        });
    }
    auto primary(int depth) -> Result<Counted> {
        if (take('(')) {
            if (depth > 50) {
                return fail(MathError::overflow);
            }
            return product(depth + 1).and_then([&](const Counted& inside) { return take(')') ? Result<Counted>{inside} : fail(); });
        }
        if (take('1')) {
            return Counted{};
        }
        return find_unit(take_while([](char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); })).transform([](const PhysicalUnit& u) { return Counted{.unit = u, .weight = 1}; });
    }

    std::string_view rest_;
};

struct UnitPair {
    PhysicalUnit from;
    PhysicalUnit to;
};
auto unit_pair(std::string_view from, std::string_view to) -> Result<UnitPair> {
    return parse_unit(from).and_then([&](const PhysicalUnit& a) {
        return parse_unit(to).and_then([&](const PhysicalUnit& b) { return a.powers == b.powers ? Result<UnitPair>{{.from = a, .to = b}} : make_error<UnitPair>(MathError::domain_error); });
    });
}

// --- Dimensions of expressions ---------------------------------------------------------------------

struct Measured {
    UnitPowers powers{};
    bool any = false;  // the constant 0
};
auto plain(const Measured& m) -> bool { return m.any || m.powers == UnitPowers{}; }
auto measured(const Expr& e, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured>;

auto scaled(const Measured& m, const Rational& power) -> Result<Measured> {
    return combined({}, m.powers, power).transform([&](const UnitPowers& p) { return Measured{.powers = p, .any = false}; });
}
auto rational_constant(const Expr& e) -> Result<Rational> {
    return simplify(e).and_then([](const Expr& s) -> Result<Rational> {
        const auto constant = get_ref<ConstantNode>(s.node().value);
        if (!constant) {
            return make_error<Rational>(MathError::not_implemented);
        }
        return std::visit(Overloaded{[](std::int64_t n) -> Result<Rational> { return Rational::from_int(n); },
                                     [](const std::pair<std::int64_t, std::int64_t>& q) { return Rational::make(q.first, q.second); },
                                     [](double d) {
                                         // A fraction with a small power of 2 below it is exact.
                                         const double n = d * 1024;
                                         return std::abs(n) < 1e9 && n == std::trunc(n) ? Rational::make(static_cast<std::int64_t>(n), 1024) : make_error<Rational>(MathError::not_implemented);
                                     }},
                          constant->get().value);
    });
}
auto measured_sum(const std::vector<Expr>& terms, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    Measured out{.any = true};
    for (const Expr& term : terms) {
        const auto m = measured(term, symbols);
        if (!m) {
            return m;
        }
        if (!m->any && !out.any && m->powers != out.powers) {
            return make_error<Measured>(MathError::domain_error);
        }
        out = m->any ? out : *m;
    }
    return out;
}
auto measured_product(const std::vector<Expr>& factors, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    Result<Measured> out{std::in_place};
    for (const Expr& factor : factors) {
        const auto m = measured(factor, symbols);
        if (!m) {
            return m;
        }
        const bool any = out->any || m->any;
        out = combined(out->powers, m->powers, Rational::from_int(1)).transform([&](const UnitPowers& p) { return Measured{.powers = p, .any = any}; });
        if (!out) {
            return out;
        }
    }
    return out;
}
auto measured_power(const PowerNode& node, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    return measured(node.base, symbols).and_then([&](const Measured& base) {
        return measured(node.exponent, symbols).and_then([&](const Measured& exponent) -> Result<Measured> {
            if (!plain(exponent)) {
                return make_error<Measured>(MathError::domain_error);
            }
            return plain(base) ? Result<Measured>{Measured{}} : rational_constant(node.exponent).and_then([&](const Rational& p) { return scaled(base, p); });
        });
    });
}
auto measured_function(const FunctionNode& node, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    const bool one = node.args.size() == 1;
    const std::int64_t root = one && node.name == "sqrt" ? 2 : one && node.name == "cbrt" ? 3 : one && node.name == "abs" ? 1 : 0;
    Measured last;
    for (const Expr& arg : node.args) {
        const auto m = measured(arg, symbols);
        if (!m) {
            return m;
        }
        if (root == 0 && !plain(*m)) {
            return make_error<Measured>(MathError::domain_error);
        }
        last = *m;
    }
    return root == 0 ? Result<Measured>{Measured{}} : Rational::make(1, root).and_then([&](const Rational& p) { return scaled(last, p); });
}
auto measured(const Expr& e, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    return std::visit(Overloaded{[&](const SymbolNode& s) -> Result<Measured> {
                                     const auto it = symbols.find(s.name);
                                     return it != symbols.end() ? Result<Measured>{{.powers = it->second}} : make_error<Measured>(MathError::domain_error);
                                 },
                                 [&](const ConstantNode& c) -> Result<Measured> {
                                     const bool zero = std::visit(Overloaded{[](std::int64_t n) { return n == 0; }, [](double d) { return d == 0; }, [](const auto& q) { return q.first == 0; }}, c.value);
                                     return Measured{.any = zero};
                                 },
                                 [&](const AddNode& n) { return measured_sum(n.terms, symbols); }, [&](const MulNode& n) { return measured_product(n.factors, symbols); },
                                 [&](const PowerNode& n) { return measured_power(n, symbols); }, [&](const FunctionNode& n) { return measured_function(n, symbols); }},
                      e.node().value);
}

// The table of the powers, one row for each base unit.
auto power_table(std::span<const UnitPowers> variables) -> Result<std::vector<SparseRow>> {
    std::vector<SparseRow> rows(kBase.size());
    for (std::size_t column = 0; const UnitPowers& powers : variables) {
        for (const auto& [row, p] : std::views::zip(rows, powers)) {
            const auto value = whole(p.numerator()).divide(whole(p.denominator()));
            if (!value) {
                return make_error<std::vector<SparseRow>>(value.error());
            }
            if (!value->is_zero()) {
                row.emplace(column, *value);
            }
        }
        ++column;
    }
    return rows;
}
// The multiple with integers that have no common divisor, and a positive leading one.
auto primitive(const std::vector<BigRational>& v) -> Result<std::vector<BigInt>> {
    BigRational scale = whole(1);
    for (const BigRational& x : v) {
        scale = scale.multiply(BigRational::from_bigint(x.multiply(scale).denominator()));
    }
    BigInt divisor;
    for (const BigRational& x : v) {
        divisor = BigInt::gcd(divisor, x.multiply(scale).numerator());
    }
    const auto lead = std::ranges::find_if(v, [](const BigRational& x) { return !x.is_zero(); });
    if (lead == v.end()) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    const BigRational factor = lead->sign() < 0 ? scale.negate() : scale;
    return factor.divide(BigRational::from_bigint(divisor)).transform([&](const BigRational& f) {
        return v | std::views::transform([&](const BigRational& x) { return x.multiply(f).numerator(); }) | std::ranges::to<std::vector>();
    });
}
auto good_count(std::span<const UnitPowers> variables) -> bool { return !variables.empty() && variables.size() <= 100; }

}  // namespace

auto parse_unit(std::string_view text) -> Result<PhysicalUnit> { return UnitReader(text).read(); }
auto dimension_name(const UnitPowers& powers) -> std::string {
    std::string out;
    for (const auto& [name, p] : std::views::zip(kBase, powers)) {
        if (!p.is_zero()) {
            out += std::format("{}{}{}", out.empty() ? "" : " ", name, p == Rational::from_int(1) ? "" : p.is_integer() ? std::format("^{}", p.numerator()) : std::format("^({}/{})", p.numerator(), p.denominator()));
        }
    }
    return out.empty() ? "1" : out;
}
auto conversion_factor(std::string_view from, std::string_view to) -> Result<BigRational> {
    return unit_pair(from, to).and_then([](const UnitPair& u) { return u.from.factor.divide(u.to.factor); });
}
auto convert_unit(double value, std::string_view from, std::string_view to) -> Result<double> {
    return unit_pair(from, to).and_then([&](const UnitPair& u) {
        return u.from.factor.divide(u.to.factor).and_then([&](const BigRational& ratio) {
            return u.from.offset.subtract(u.to.offset).divide(u.to.factor).and_then([&](const BigRational& shift) -> Result<double> {
                const double out = value * ratio.to_double() + shift.to_double();
                return std::isfinite(out) ? Result<double>{out} : make_error<double>(std::isfinite(value) ? MathError::overflow : MathError::domain_error);
            });
        });
    });
}

auto dimension_of(const Expr& expression, const std::map<std::string, UnitPowers>& symbols) -> Result<UnitPowers> {
    return measured(expression, symbols).transform([](const Measured& m) { return m.any ? UnitPowers{} : m.powers; });
}

auto dimensionless_groups(std::span<const UnitPowers> variables) -> Result<std::vector<std::vector<BigInt>>> {
    using Out = std::vector<std::vector<BigInt>>;
    if (!good_count(variables)) {
        return make_error<Out>(MathError::domain_error);
    }
    return power_table(variables).and_then([&](std::vector<SparseRow> rows) { return rational_null_space(std::move(rows), variables.size()); }).and_then([](const auto& basis) -> Result<Out> {
        Out out;
        for (const auto& v : basis) {
            const auto whole_numbers = primitive(v);
            if (!whole_numbers) {
                return make_error<Out>(whole_numbers.error());
            }
            out.push_back(*whole_numbers);
        }
        return out;
    });
}
auto product_formula(const UnitPowers& target, std::span<const UnitPowers> variables) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (!good_count(variables)) {
        return make_error<Out>(MathError::domain_error);
    }
    // The null vectors of the table with the target as the last column. One with an entry e there gives the exponents -v_i / e.
    std::vector<UnitPowers> all(variables.begin(), variables.end());
    all.push_back(target);
    return power_table(all).and_then([&](std::vector<SparseRow> rows) { return rational_null_space(std::move(rows), all.size()); }).and_then([](const auto& basis) -> Result<Out> {
        const auto it = std::ranges::find_if(basis, [](const auto& v) { return !v.back().is_zero(); });
        if (it == basis.end()) {
            return make_error<Out>(MathError::domain_error);
        }
        if (basis.size() > 1) {
            return make_error<Out>(MathError::undefined_value);
        }
        return it->back().negate().reciprocal().transform([&](const BigRational& f) {
            return *it | std::views::take(it->size() - 1) | std::views::transform([&](const BigRational& x) { return x.multiply(f); }) | std::ranges::to<Out>();
        });
    });
}

}  // namespace nimblecas
