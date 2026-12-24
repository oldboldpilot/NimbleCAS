// The implementation of nimblecas.elementary_tower.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary_tower;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.mvpoly;
import nimblecas.integers;
import nimblecas.diophantine;
import nimblecas.rational_null_space;
import nimblecas.root_sums;
import nimblecas.roots.real_roots;
import nimblecas.big_ball;
import nimblecas.ball_evaluation;

namespace nimblecas {
namespace {

using El = TowerElement;
using R = Result<El>;
using Differential = std::map<std::size_t, El>;  // by the index of a base generator, without zeros
using Dense = std::vector<El>;                    // a polynomial in one generator over the others, low degree first

// The terms of a product, and the pairs of terms multiplied during one reading.
constexpr std::size_t kMaxTerms = 3000;
constexpr std::size_t kMaxWork = 3'000'000;
constexpr std::size_t kMaxTakingApart = 100'000;  // of it for one square-free decomposition
constexpr std::size_t kMaxNodes = 20'000;
constexpr std::int64_t kMaxExponent = 4096;
constexpr std::int64_t kMaxLogarithms = 10'000'000;  // the factor between two logarithms
constexpr double kMaxExpanded = 64.0;     // terms of a power that is multiplied out; those up to the ninth always are
constexpr double kMaxPowerBits = 100000.0;  // of a number to a power
constexpr int kMaxRestarts = 24;
// exp(i pi/n) for greater n is not taken as a number.
constexpr std::int64_t kMaxOrder = 120;
// Where the order n is kept among the scales of the generators.
constexpr std::size_t kOrder = std::numeric_limits<std::size_t>::max();

auto refuse() -> std::unexpected<MathError> { return std::unexpected{MathError::not_implemented}; }
auto rational(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto number(const BigRational& q) -> El { return {.num = MvPoly::constant(q)}; }
auto number(std::int64_t n) -> El { return number(BigRational::from_int(n)); }
auto small(const BigInt& n) -> std::optional<std::int64_t> { return n.to_i64().and_then([](std::int64_t v) { return v >= -kMaxExponent && v <= kMaxExponent ? std::optional{v} : std::nullopt; }); }

// A constant as an expression of numbers of 64 bits.
auto big_expression(const BigInt& n) -> Expr {
    const BigInt base = BigInt::from_i64(1'000'000'000'000'000'000);
    if (const auto v = n.to_i64(); v && *v != std::numeric_limits<std::int64_t>::min()) {
        return Expr::integer(*v);
    }
    return n.divmod(base).transform([&](const auto& parts) {
        return Expr::sum({Expr::product({big_expression(parts.first), big_expression(base)}), big_expression(parts.second)});
    }).value_or(Expr::integer(0));  // the base is not 0
}
auto rational_expression(const BigRational& q) -> Expr {
    if (q.is_integer()) {
        return big_expression(q.numerator());
    }
    return Expr::product({big_expression(q.numerator()), Expr::power(big_expression(q.denominator()), Expr::integer(-1))});
}

struct Generator {
    TowerGenerator shown;
    bool base = false;      // one of the variables that differentials refer to
    bool positive = false;  // a real exponential or a root
    Differential d;
    std::optional<std::size_t> arc;               // the arctangent a, for exp(i a/degree)
    std::vector<std::vector<BigRational>> turns;  // of a root of unity of order 2n: its powers below 2n in the basis 1, t, ...
};

struct LargePower {
    El base;
    std::size_t generator = 0;
    std::int64_t exponent = 1;
};

struct SquarefreeParts {
    El constant;                                 // free of transcendental generators
    std::vector<std::pair<El, std::int64_t>> parts;  // with exponents that are not 0
};

class Reader {
public:
    Reader(const std::vector<bool>& signs, const std::optional<SymbolInterval>& interval, std::map<std::size_t, std::int64_t>& scales)
        : signs_(signs), interval_(interval), scales_(scales) {}

    [[nodiscard]] auto rescaled() const -> bool { return rescaled_; }
    [[nodiscard]] auto asked() const -> std::size_t { return questions_; }
    [[nodiscard]] auto generators() const -> std::vector<TowerGenerator> {
        return generators_ | std::views::transform([](const Generator& g) { return g.shown; }) | std::ranges::to<std::vector>();
    }
    [[nodiscard]] auto independent() const -> bool {
        // Lindemann and Weierstrass: exponentials of algebraic numbers that are linearly independent over Q; or one of pi and the
        // logarithms of rational numbers alone, by Lindemann.
        std::size_t exponentials = 0;
        std::size_t others = 0;
        for (const Generator& g : generators_) {
            const bool constant = free_of_symbols(g.shown.argument);
            exponentials += g.shown.kind == GeneratorKind::exponential && constant ? 1 : 0;
            others += (g.shown.kind == GeneratorKind::symbol && g.shown.name == pi_) || ((g.shown.kind == GeneratorKind::logarithm || g.shown.kind == GeneratorKind::arctangent) && constant) ? 1 : 0;
        }
        return certain_ && (others == 0 || (others == 1 && exponentials == 0));
    }

    // --- expressions ----------------------------------------------------------------------------------

    [[nodiscard]] auto read(const Expr& e) -> R {
        const auto [first, last] = known_.equal_range(e.structural_hash());
        for (const auto& [hash, entry] : std::ranges::subrange(first, last)) {
            if (entry.first == e) {
                return entry.second;
            }
        }
        if (++visits_ > kMaxNodes) {
            return refuse();
        }
        R out = read_node(e);
        known_.emplace(e.structural_hash(), std::pair{e, out});
        return out;
    }

    // --- the field --------------------------------------------------------------------------------------

    [[nodiscard]] auto add(const R& a, const R& b) -> R {
        return zip_results(a, b).and_then([&](const auto& both) -> R {
            const auto& [x, y] = both;
            if (x.den == y.den) {
                return made(x.num + y.num, x.den);
            }
            // Over the least common denominator, where only the common divisor of the two denominators can still cancel.
            return mvgcd(x.den, y.den).and_then([&](const MvPoly& g) {
                return zip_results(exact_divide(x.den, g), exact_divide(y.den, g)).and_then([&](const auto& own) {
                    const auto& [of_x, of_y] = own;
                    return zip_results(product(x.num, of_y), product(y.num, of_x), product(of_x, y.den)).and_then([&](const auto& p) { return cancelled(std::get<0>(p) + std::get<1>(p), std::get<2>(p), g); });
                });
            });
        });
    }
    [[nodiscard]] auto negative(const R& a) const -> R {
        return a.transform([](const El& x) { return El{.num = -x.num, .den = x.den}; });
    }
    [[nodiscard]] auto subtract(const R& a, const R& b) -> R { return add(a, negative(b)); }
    [[nodiscard]] auto multiply(const R& a, const R& b) -> R {
        return zip_results(a, b).and_then([&](const auto& both) -> R {
            const auto& [x, y] = both;
            if (x.num.is_zero() || y.num.is_zero()) {
                return El{};
            }
            return product(x.den, y.den).and_then([&](const MvPoly& den) {
                return product(x.num, y.num).and_then([&](const MvPoly& num) { return reduced(num); }).and_then([&](const El& num) {
                    return num.den == MvPoly::one() ? made(num.num, den) : product(num.den, den).and_then([&](const MvPoly& all) { return made(num.num, all); });
                });
            });
        });
    }
    [[nodiscard]] auto inverse(const R& a) -> R {
        return a.and_then([&](const El& x) -> R {
            if (x.is_zero()) {
                return make_error<El>(MathError::division_by_zero);
            }
            return multiply(El{.num = x.den}, inverse_of(x.num));
        });
    }
    [[nodiscard]] auto divide(const R& a, const R& b) -> R { return multiply(a, inverse(b)); }
    [[nodiscard]] auto power(const R& a, std::int64_t n) -> R {
        if (n < 0) {
            return power(inverse(a), -n);
        }
        return a.and_then([&](const El& x) -> R {
            if (x.num.terms().size() <= 1 && x.den.terms().size() <= 1) {
                return reduced(x.num.pow(static_cast<std::size_t>(n))).and_then([&](const El& top) { return divide(top, El{.num = x.den.pow(static_cast<std::size_t>(n))}); });
            }
            if (n > kMaxExponent) {
                return refuse();
            }
            R out = number(1);
            R square = x;
            for (std::int64_t k = n; k > 0 && out && square; k /= 2) {
                out = k % 2 == 1 ? multiply(out, square) : out;
                square = k > 1 ? multiply(square, square) : square;
            }
            return out;
        });
    }

private:
    // --- polynomials -----------------------------------------------------------------------------------

    [[nodiscard]] auto product(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
        if (a == MvPoly::one() || b == MvPoly::one()) {
            return a == MvPoly::one() ? b : a;
        }
        const std::size_t pairs = a.terms().size() * b.terms().size();
        if (!spend(pairs)) {
            return refuse();
        }
        MvPoly out = a * b;
        return out.terms().size() > kMaxTerms ? Result<MvPoly>{refuse()} : Result<MvPoly>{std::move(out)};
    }

    [[nodiscard]] auto spend(std::size_t work) -> bool {
        work_ += work;
        return work_ <= limit_;
    }
    [[nodiscard]] auto index_of(std::string_view name) const -> std::size_t {
        return static_cast<std::size_t>(std::ranges::find(generators_, name, [](const Generator& g) -> const std::string& { return g.shown.name; }) - generators_.begin());
    }
    [[nodiscard]] auto generator(std::size_t i) const -> const Generator& { return generators_.at(i); }
    [[nodiscard]] auto variable(std::size_t i) const -> El { return {.num = MvPoly::variable(generator(i).shown.name)}; }
    [[nodiscard]] static auto algebraic(const Generator& g) -> bool { return g.shown.degree > 0; }
    // The newest root in p, if there is one.
    [[nodiscard]] auto newest_root(const MvPoly& p) const -> std::optional<std::size_t> {
        std::optional<std::size_t> out;
        for (const std::string& name : p.variables()) {
            const std::size_t i = index_of(name);
            if (algebraic(generator(i)) && (!out || i > *out)) {
                out = i;
            }
        }
        return out;
    }

    // Powers of roots at or above the degree are replaced, from the newest root down.
    [[nodiscard]] auto reduced(const MvPoly& p) -> R {
        for (std::size_t i = generators_.size(); i-- > 0;) {
            const Generator& g = generator(i);
            if (!algebraic(g) || p.degree_in(g.shown.name) < g.shown.degree) {
                continue;
            }
            if (!g.turns.empty()) {
                return reduced(turned(p, g));
            }
            std::map<std::size_t, std::vector<MvTerm>> by_power;  // of the argument
            for (const MvTerm& t : p.terms()) {
                const std::size_t k = t.mon.degree_in(g.shown.name);
                const Monomial rest = t.mon.without_var(g.shown.name).multiply(MvPoly::variable(g.shown.name, k % g.shown.degree).leading_monomial());
                const std::size_t whole = k / g.shown.degree;
                by_power[whole].push_back({rest, t.coeff});
            }
            R sum = El{};
            for (auto& [k, terms] : by_power) {
                const auto part = reduced(MvPoly::from_terms(std::move(terms)));
                sum = add(sum, k == 0 ? part : multiply(part, power(g.shown.argument, static_cast<std::int64_t>(k))));
            }
            return sum;
        }
        return El{.num = p};
    }

    // The same for a root of unity.
    [[nodiscard]] static auto turned(const MvPoly& p, const Generator& g) -> MvPoly {
        std::vector<MvTerm> terms;
        for (const MvTerm& t : p.terms()) {
            const Monomial rest = t.mon.without_var(g.shown.name);
            std::size_t j = 0;
            for (const BigRational& c : g.turns.at(t.mon.degree_in(g.shown.name) % g.turns.size())) {
                if (!c.is_zero()) {
                    terms.push_back({rest.multiply(MvPoly::variable(g.shown.name, j).leading_monomial()), t.coeff.multiply(c)});
                }
                ++j;
            }
        }
        return MvPoly::from_terms(std::move(terms));
    }

    // The coefficients of p as a polynomial in the roots.
    [[nodiscard]] auto coefficients_over_roots(const MvPoly& p) const -> std::vector<MvPoly> {
        std::map<std::vector<std::pair<std::string, std::size_t>>, std::vector<MvTerm>> groups;
        for (const MvTerm& t : p.terms()) {
            std::vector<std::pair<std::string, std::size_t>> roots;
            Monomial rest = t.mon;
            for (const auto& [name, k] : t.mon.powers) {
                if (algebraic(generator(index_of(name)))) {
                    roots.emplace_back(name, k);
                    rest = rest.without_var(name);
                }
            }
            groups[roots].push_back({rest, t.coeff});
        }
        return groups | std::views::values | std::views::transform([](std::vector<MvTerm>& terms) { return MvPoly::from_terms(terms); }) | std::ranges::to<std::vector>();
    }

    // num / den in the one form, for a reduced num and a den without roots.
    [[nodiscard]] auto made(const MvPoly& num, const MvPoly& den) -> R { return cancelled(num, den, den); }
    // The same when every common factor divides `candidate`, a divisor of den.
    [[nodiscard]] auto cancelled(const MvPoly& num, const MvPoly& den, const MvPoly& candidate) -> R {
        if (num.is_zero()) {
            return El{};
        }
        const auto normal = [](const MvPoly& n, const MvPoly& d) -> R {
            return d.leading_coeff().reciprocal().transform([&](const BigRational& c) { return El{.num = n.scalar_mul(c), .den = d.scalar_mul(c)}; });
        };
        if (den.is_constant()) {
            return normal(num, den);
        }
        // A division costs a step for each pair of terms, and long numbers cost more.
        const auto size = [](const MvPoly& p) {
            return std::ranges::fold_left(p.terms(), 0UZ, [](std::size_t sum, const MvTerm& t) { return sum + 1 + static_cast<std::size_t>(t.coeff.numerator().bit_length()) / 256; });
        };
        if (!spend(size(num) * size(candidate))) {
            return refuse();
        }
        return try_fold(coefficients_over_roots(num), candidate, [](const MvPoly& so_far, const MvPoly& c) {
            return so_far.is_constant() ? Result<MvPoly>{so_far} : mvgcd(so_far, c);
        }).and_then([&](const MvPoly& shared) -> R {
            return shared.is_constant() ? normal(num, den)
                                        : zip_results(exact_divide(num, shared), exact_divide(den, shared)).and_then([&](const auto& p) { return normal(std::get<0>(p), std::get<1>(p)); });
        });
    }

    // p as a polynomial in one generator, divided by its power `from`; p has no denominator.
    [[nodiscard]] static auto dense(const MvPoly& p, const std::string& name, std::size_t from = 0) -> Dense {
        std::vector<std::vector<MvTerm>> parts(p.is_zero() ? 0 : p.degree_in(name) - from + 1);
        for (const MvTerm& t : p.terms()) {
            parts.at(t.mon.degree_in(name) - from).push_back({t.mon.without_var(name), t.coeff});
        }
        return parts | std::views::transform([](std::vector<MvTerm>& terms) { return El{.num = MvPoly::from_terms(terms)}; }) | std::ranges::to<std::vector>();
    }
    static auto trim(Dense& p) -> void {
        while (!p.empty() && p.back().is_zero()) {
            p.pop_back();
        }
    }
    [[nodiscard]] auto from_dense(const Dense& p, const El& t) -> R {
        return std::ranges::fold_left(p | std::views::reverse, R{El{}}, [&](const R& sum, const El& c) { return add(multiply(sum, t), c); });
    }
    [[nodiscard]] auto monic(const Dense& p) -> Result<Dense> {
        const R unit = p.empty() ? R{number(1)} : inverse(p.back());
        return try_transform(p, [&](const El& c) { return multiply(c, unit); });
    }
    // For b not 0.
    [[nodiscard]] auto divided(Dense a, const Dense& b) -> Result<std::pair<Dense, Dense>> {
        struct State {
            Dense rest;
            Dense quotient;  // high degree first
        };
        const R unit = inverse(b.back());
        const std::size_t steps = a.size() < b.size() ? 0 : a.size() - b.size() + 1;
        return try_fold(std::views::iota(0UZ, steps), State{std::move(a), {}}, [&](State s, std::size_t) -> Result<State> {
            return multiply(s.rest.back(), unit).and_then([&](const El& c) -> Result<State> {
                s.quotient.push_back(c);
                s.rest.pop_back();
                Result<void> done;
                for (auto&& [to, from] : std::views::zip(s.rest | std::views::reverse, b | std::views::reverse | std::views::drop(1))) {
                    done = done.and_then([&] { return subtract(to, multiply(c, from)).transform(assign_to(to)); });
                }
                return done.transform([&] { return std::move(s); });
            });
        }).transform([](State s) {
            std::ranges::reverse(s.quotient);
            trim(s.quotient);
            trim(s.rest);
            return std::pair{std::move(s.quotient), std::move(s.rest)};
        });
    }
    [[nodiscard]] auto common(const Dense& a, const Dense& b) -> Result<Dense> {
        struct Pair {
            Dense a;
            Dense b;
        };
        return try_while(Pair{a, b}, [](const Pair& p) { return !p.b.empty(); }, [&](Pair p) {
            return divided(p.a, p.b).transform([&](const auto& qr) { return Pair{std::move(p.b), qr.second}; });
        }).and_then([&](const Pair& p) { return monic(p.a); });
    }
    [[nodiscard]] auto slope(const Dense& p) -> Result<Dense> {
        Dense out;
        std::int64_t k = 0;
        for (const El& c : p | std::views::drop(1)) {
            out.push_back({.num = c.num.scalar_mul(rational(++k)), .den = c.den});
        }
        return out;
    }

    // 1 / p for a reduced p that is not 0.
    [[nodiscard]] auto inverse_of(const MvPoly& p) -> R {
        const auto root = newest_root(p);
        if (!root) {
            return p.leading_coeff().reciprocal().transform([&](const BigRational& c) { return El{.num = MvPoly::constant(c), .den = p.scalar_mul(c)}; });
        }
        // Euclid in the root over the field below it: s p = g modulo the minimal polynomial.
        const Generator& g = generator(*root);
        Dense minimal(g.shown.degree + 1);
        minimal.front() = {.num = -g.shown.argument.num, .den = g.shown.argument.den};
        if (!g.turns.empty()) {
            // t^degree is the sum of the lower powers in its row.
            std::ranges::transform(g.turns.at(g.shown.degree), minimal.begin(), [](const BigRational& c) { return number(c.negate()); });
        }
        minimal.back() = number(1);
        struct State {
            Dense r0;
            Dense r1;
            R s0;
            R s1;
        };
        const El t = variable(*root);
        return try_while(State{minimal, dense(p, g.shown.name), El{}, number(1)}, [](const State& s) { return s.r1.size() > 1; }, [&](State s) {
            return divided(s.r0, s.r1).transform([&](const auto& qr) {
                const R next = subtract(s.s0, multiply(from_dense(qr.first, t), s.s1));
                return State{std::move(s.r1), qr.second, s.s1, next};
            });
        }).and_then([&](const State& s) -> R {
            // Without a constant there, p and the minimal polynomial have a common factor: the root is of a lower degree.
            return s.r1.empty() ? R{refuse()} : divide(s.s1, s.r1.front());
        });
    }

    // --- differentials ----------------------------------------------------------------------------------

    [[nodiscard]] auto scaled(const Differential& d, const R& c) -> Result<Differential> {
        return try_fold(d, Differential{}, [&](Differential out, const auto& entry) -> Result<Differential> {
            return multiply(entry.second, c).transform([&](const El& v) {
                if (!v.is_zero()) {
                    out.emplace(entry.first, v);
                }
                return std::move(out);
            });
        });
    }
    [[nodiscard]] auto plus(Differential a, const Differential& b) -> Result<Differential> {
        return try_fold(b, std::move(a), [&](Differential out, const auto& entry) -> Result<Differential> {
            const auto have = out.find(entry.first);
            return add(have == out.end() ? El{} : have->second, entry.second).transform([&](const El& v) {
                out.erase(entry.first);
                if (!v.is_zero()) {
                    out.emplace(entry.first, v);
                }
                return std::move(out);
            });
        });
    }
    [[nodiscard]] auto differential(const El& e) -> Result<Differential> {
        std::vector<std::string> names = e.num.variables();
        names.append_range(e.den.variables());
        std::ranges::sort(names);
        const auto [f, l] = std::ranges::unique(names);
        names.erase(f, l);
        return try_fold(names, Differential{}, [&](Differential out, const std::string& name) -> Result<Differential> {
            const Generator& g = generator(index_of(name));
            if (g.d.empty()) {
                return out;
            }
            const El below{.num = e.den};
            const R partial = divide(subtract(multiply(reduced(e.num.partial_derivative(name)), below), multiply(El{.num = e.num}, El{.num = e.den.partial_derivative(name)})), multiply(below, below));
            return scaled(g.d, partial).and_then([&](const Differential& part) { return plus(std::move(out), part); });
        });
    }
    // dw / w
    [[nodiscard]] auto logarithmic(const El& w) -> Result<Differential> {
        return differential(w).and_then([&](const Differential& d) { return scaled(d, inverse(w)); });
    }

    // The rational r with target = sum r_j candidate_j, if they exist. The candidates are linearly independent over Q.
    [[nodiscard]] auto relation(const std::vector<Differential>& candidates, const Differential& target) -> Result<std::optional<std::vector<BigRational>>> {
        std::set<std::size_t> bases;
        const auto note = [&](const Differential& d) { bases.insert_range(d | std::views::keys); };
        std::ranges::for_each(candidates, note);
        note(target);
        std::vector<SparseRow> rows;
        for (const std::size_t b : bases) {
            Dense column;
            for (const Differential& d : candidates) {
                column.push_back(d.contains(b) ? d.at(b) : El{});
            }
            column.push_back(target.contains(b) ? target.at(b) : El{});
            const auto equations = matched(column);
            if (!equations) {
                return equations.transform([](const auto&) { return std::optional<std::vector<BigRational>>{}; });
            }
            rows.append_range(equations.value_or(std::vector<SparseRow>{}));
        }
        return solution_of(std::move(rows), candidates.size());
    }
    // The equations over Q for sum x_j column_j = 0: one for each monomial.
    [[nodiscard]] auto matched(const Dense& column) -> Result<std::vector<SparseRow>> {
        return try_fold(column, MvPoly::one(), [&](const MvPoly& all, const El& e) -> Result<MvPoly> {
            return e.den == MvPoly::one() ? Result<MvPoly>{all}
                                          : mvgcd(all, e.den).and_then([&](const MvPoly& g) { return exact_divide(e.den, g); }).and_then([&](const MvPoly& more) { return product(all, more); });
        }).and_then([&](const MvPoly& den) -> Result<std::vector<SparseRow>> {
            const auto before = [](const Monomial& a, const Monomial& b) { return Monomial::grevlex(a, b) < 0; };
            std::map<Monomial, SparseRow, decltype(before)> rows(before);
            return try_fold(column, 0UZ, [&](std::size_t j, const El& e) -> Result<std::size_t> {
                return exact_divide(den, e.den).and_then([&](const MvPoly& factor) { return product(e.num, factor); }).transform([&](const MvPoly& p) {
                    for (const MvTerm& t : p.terms()) {
                        rows[t.mon].emplace(j, t.coeff);
                    }
                    return j + 1;
                });
            }).transform([&](std::size_t) { return rows | std::views::values | std::ranges::to<std::vector>(); });
        });
    }
    [[nodiscard]] static auto solution_of(std::vector<SparseRow> rows, std::size_t unknowns) -> Result<std::optional<std::vector<BigRational>>> {
        return rational_null_space(std::move(rows), unknowns + 1).transform([&](const std::vector<std::vector<BigRational>>& basis) -> std::optional<std::vector<BigRational>> {
            const auto with = std::ranges::find_if(basis, [](const std::vector<BigRational>& v) { return !v.back().is_zero(); });
            if (with == basis.end()) {
                return std::nullopt;
            }
            return *with | std::views::take(unknowns) | std::views::transform([&](const BigRational& r) { return r.negate().divide(with->back()).value_or(BigRational{}); }) | std::ranges::to<std::vector>();
        });
    }

    // --- new generators ---------------------------------------------------------------------------------

    auto append(TowerGenerator shown, bool base, bool positive, Differential d) -> std::size_t {
        const std::size_t i = generators_.size();
        shown.name = std::format("g{:04}", i);
        if (base) {
            d = Differential{{i, number(1)}};
        }
        generators_.push_back({.shown = std::move(shown), .base = base, .positive = positive, .d = std::move(d)});
        return i;
    }
    [[nodiscard]] auto scale(std::size_t i) const -> std::int64_t {
        const auto it = scales_.get().find(i);
        return it == scales_.get().end() ? 1 : it->second;
    }
    // Everything is read again with generator i replaced by its q-th root.
    [[nodiscard]] auto refine(std::size_t i, std::int64_t q) -> std::unexpected<MathError> {
        scales_.get()[i] = scale(i) * q;
        rescaled_ = true;
        return refuse();
    }
    // Whether generators are raised to such powers: exp(x/1000003) and exp(x) stay apart, and `independent` is false.
    [[nodiscard]] static auto within_reach(const std::vector<BigRational>& exponents) -> bool {
        const auto below = [](const BigInt& n, std::int64_t bits) { return n.bit_length() <= bits; };
        return std::ranges::all_of(exponents, [&](const BigRational& q) { return below(q.numerator(), 20) && small(q.denominator()); });
    }
    // generator^(n/d) for a positive one, or a circular one that stands for its own power.
    [[nodiscard]] auto generator_power(std::size_t i, const BigRational& exponent) -> R {
        const auto n = exponent.numerator().to_i64();
        const auto d = small(exponent.denominator());
        if (!n || !d || !within_reach({exponent})) {
            return refuse();
        }
        return *d == 1 ? power(variable(i), *n) : R{refine(i, *d)};
    }
    [[nodiscard]] auto unit() -> std::size_t {
        const auto it = std::ranges::find(generators_, GeneratorKind::unit, [](const Generator& g) { return g.shown.kind; });
        return it != generators_.end() ? static_cast<std::size_t>(it - generators_.begin())
                                       : append({.kind = GeneratorKind::unit, .meaning = Expr::symbol("i"), .argument = number(-1), .degree = 2}, false, false, {});
    }
    // n when exp(i pi/n) is a generator, else 0.
    [[nodiscard]] auto order() const -> std::int64_t {
        const auto it = scales_.get().find(kOrder);
        return it == scales_.get().end() ? 0 : it->second;
    }
    // Everything is read again with exp(i pi/n) for a multiple n of the order.
    [[nodiscard]] auto refine_order(std::int64_t d) -> std::unexpected<MathError> {
        const std::int64_t n = std::lcm(std::max<std::int64_t>(order(), 2), d);
        if (n <= kMaxOrder) {
            scales_.get()[kOrder] = n;
            rescaled_ = true;
        }
        return refuse();
    }
    // exp(i pi k/n) for the order n.
    [[nodiscard]] auto turn(std::int64_t k) -> R {
        const std::int64_t n = order();
        const auto known = std::ranges::find_if(generators_, [](const Generator& g) { return !g.turns.empty(); });
        const Result<std::string> name = known != generators_.end() ? Result<std::string>{known->shown.name} : diophantine::cyclotomic_polynomial(static_cast<std::uint64_t>(2 * n)).transform([&](const std::vector<BigInt>& minimal) {
            const Expr angle = Expr::product({Expr::rational(1, n).value_or(Expr::integer(0)), Expr::symbol("pi")});
            const std::size_t i = append({.kind = GeneratorKind::root, .meaning = angle, .argument = number(-1), .degree = minimal.size() - 1, .circular = true}, false, false, {});
            generators_.at(i).turns = powers_modulo(minimal, 2 * n);
            return generator(i).shown.name;
        });
        return name.and_then([&](const std::string& t) { return reduced(MvPoly::variable(t, static_cast<std::size_t>((k % (2 * n) + 2 * n) % (2 * n)))); });
    }
    // t^0, ..., t^(count - 1) modulo a monic polynomial f, low degree first.
    [[nodiscard]] static auto powers_modulo(const std::vector<BigInt>& f, std::int64_t count) -> std::vector<std::vector<BigRational>> {
        std::vector<BigRational> row(f.size() - 1);
        row.front() = rational(1);
        std::vector<std::vector<BigRational>> out;
        for (std::int64_t k = 0; k < count; ++k) {
            out.push_back(row);
            const BigRational top = row.back();
            std::ranges::rotate(row, std::ranges::prev(row.end()));
            row.front() = BigRational{};
            for (auto&& [r, c] : std::views::zip(row, f)) {
                r = r.subtract(top.multiply(BigRational::from_bigint(c)));
            }
        }
        return out;
    }
    [[nodiscard]] auto imaginary() -> R { return order() == 0 ? R{variable(unit())} : turn(order() / 2); }
    // The root of a prime number that divides the order, or of 2, by the sum of Gauss; nothing for another one.
    [[nodiscard]] auto root_in_turns(const BigInt& prime) -> std::optional<R> {
        const std::int64_t n = order();
        const std::int64_t p = prime.to_i64().value_or(0);
        if (n == 0 || p <= 0 || p > n || n % (p == 2 ? 4 : p) != 0) {
            return std::nullopt;
        }
        if (p == 2) {
            return add(turn(n / 4), turn(-n / 4));
        }
        R sum = El{};
        for (std::int64_t a = 1; a < p; ++a) {
            sum = add(sum, integers::kronecker_symbol(BigInt::from_i64(a), prime).and_then([&](int s) { return multiply(number(s), turn(2 * n / p * a)); }));
        }
        // It is i sqrt(p) for p = 3 modulo 4.
        return p % 4 == 1 ? sum : multiply(sum, negative(imaginary()));
    }
    [[nodiscard]] auto symbol(const std::string& name) -> El {
        const auto [it, fresh] = symbols_.try_emplace(name, generators_.size());
        const std::size_t i = it->second;
        const std::int64_t q = scale(i);
        if (fresh) {
            // With sqrt(x) in the expressions the generator is sqrt(x), and x its square.
            const Expr e = Expr::symbol(name);
            std::ignore = append({.kind = GeneratorKind::symbol, .meaning = q == 1 ? e : Expr::power(e, Expr::rational(1, q).value_or(Expr::integer(1)))}, true, q > 1, {});
        }
        if (name == "pi") {
            pi_ = generator(i).shown.name;
        }
        return {.num = MvPoly::variable(generator(i).shown.name, static_cast<std::size_t>(q))};
    }

    // The rational value, when e is one.
    [[nodiscard]] static auto rational_of(const El& e) -> std::optional<BigRational> {
        return e.num.is_constant() && e.den.is_constant() ? std::optional{e.num.constant_value()} : std::nullopt;
    }
    [[nodiscard]] auto any_generator(const El& e, const auto& holds) const -> bool {
        const auto in = [&](const MvPoly& p) { return std::ranges::any_of(p.variables(), [&](const std::string& name) { return holds(generator(index_of(name))); }); };
        return in(e.num) || in(e.den);
    }
    // Constant: its differential is 0 and it has no function in it that could vary.
    [[nodiscard]] auto free_of_symbols(const El& e) const -> bool {
        return !any_generator(e, [&](const Generator& g) {
            const GeneratorKind kind = g.shown.kind;
            const bool varies = kind == GeneratorKind::symbol ? g.shown.name != pi_ : kind == GeneratorKind::function || kind == GeneratorKind::step;
            return varies || (g.shown.name != pi_ && kind != GeneratorKind::symbol && !free_of_symbols(g.shown.argument));
        });
    }
    // Without any transcendental generator: an algebraic number.
    [[nodiscard]] auto algebraic_number(const El& e) const -> bool {
        return !any_generator(e, [&](const Generator& g) { return !algebraic(g) || !algebraic_number(g.shown.argument); });
    }

    // exp(v); v is real, or i times a real element when `circular`.
    [[nodiscard]] auto exponential(const R& argument, bool circular) -> R {
        return argument.and_then([&](const El& v) -> R {
            if (v.is_zero()) {
                return number(1);
            }
            // exp(7 x + 7 + pi/3) = exp(7 x) exp(7 + pi/3), so that constants meet only constants.
            const El constant = constant_part(v);
            if (!constant.is_zero() && !(constant == v)) {
                return multiply(exponential(subtract(v, constant), circular), exponential(constant, circular));
            }
            return differential(v).and_then([&](const Differential& target) { return exponential_with(v, target, circular); });
        });
    }
    // The terms without symbols, when v has no denominator.
    [[nodiscard]] auto constant_part(const El& v) const -> El {
        if (!v.den.is_constant()) {
            return {};
        }
        return {.num = MvPoly::from_terms(v.num.terms() | std::views::filter([&](const MvTerm& t) { return free_of_symbols({.num = MvPoly::from_terms({t})}); }) | std::ranges::to<std::vector>())};
    }
    struct Candidate {
        std::size_t generator;
        El value;  // what stands in the exponent
    };
    [[nodiscard]] auto exponential_with(const El& v, const Differential& target, bool circular) -> R {
        if (circular) {
            std::ignore = symbol("pi");
        }
        std::vector<Candidate> candidates;
        std::vector<Differential> differentials;
        const auto offer = [&](std::size_t i, const R& value) -> Result<void> {
            return value.and_then([&](const El& x) {
                return differential(x).transform([&](const Differential& d) {
                    if (!d.empty()) {
                        candidates.push_back({i, x});
                        differentials.push_back(d);
                    }
                });
            });
        };
        Result<void> offered;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            const GeneratorKind kind = generator(i).shown.kind;
            offered = offered.and_then([&]() -> Result<void> {
                switch (kind) {
                    case GeneratorKind::exponential: return offer(i, generator(i).shown.argument);
                    case GeneratorKind::logarithm:   return offer(i, variable(i));
                    case GeneratorKind::arctangent:  return circular ? offer(i, multiply(imaginary(), variable(i))) : Result<void>{};
                    case GeneratorKind::symbol:      return circular && generator(i).shown.name == pi_ ? offer(i, multiply(imaginary(), variable(i))) : Result<void>{};
                    default:                         return {};
                }
            });
        }
        return offered.and_then([&] { return relation(differentials, target); }).and_then([&](const std::optional<std::vector<BigRational>>& r) -> R {
            const bool reached = r && within_reach(*r) && std::ranges::all_of(std::views::zip(candidates, *r), [&](const auto& pair) {
                return std::get<0>(pair).generator != index_of(pi_) || turn_within_reach(std::get<1>(pair));
            });
            if (!reached) {
                return r ? separate_exponential(v, circular) : new_exponential(v, circular);
            }
            R rest = v;
            R out = number(1);
            for (const auto& [candidate, coefficient] : std::views::zip(candidates, *r)) {
                if (!coefficient.is_zero()) {
                    rest = subtract(rest, multiply(number(coefficient), candidate.value));
                    out = multiply(out, exponential_of_candidate(candidate.generator, coefficient));
                }
            }
            return multiply(out, rest.and_then([&](const El& c) { return exponential_of_constant(c, circular); }));
        });
    }
    // exp(r u) for the logarithm, i arctangent, i pi or argument u that belongs to generator i.
    [[nodiscard]] auto exponential_of_candidate(std::size_t i, const BigRational& r) -> R {
        const TowerGenerator g = generator(i).shown;
        switch (g.kind) {
            case GeneratorKind::exponential: return generator_power(i, r);
            case GeneratorKind::logarithm:   return positive_power(g.argument, r);
            case GeneratorKind::arctangent: {
                // exp(i atan u) = (1 + i u) / sqrt(1 + u^2)
                const R radius = positive_power(add(number(1), multiply(g.argument, g.argument)), rational(1, 2));
                const R turn = divide(add(number(1), multiply(imaginary(), g.argument)), radius);
                return r.is_integer() ? small(r.numerator()).transform([&](std::int64_t n) { return power(turn, n); }).value_or(refuse()) : turn.and_then([&](const El& t) { return part_of_arc(i, t, r); });
            }
            default: return root_of_unity(r);
        }
    }
    // exp(i r a) for the arctangent a of generator i, with turn = exp(i a).
    [[nodiscard]] auto part_of_arc(std::size_t i, const El& turn, const BigRational& r) -> R {
        const auto it = std::ranges::find(generators_, std::optional{i}, &Generator::arc);
        const auto d = small(r.denominator());
        if (it == generators_.end() && d) {
            certain_ = false;  // 1 + i u can be a power
            const std::int64_t degree = *d * scale(generators_.size());
            const R rate = divide(imaginary(), number(degree));
            const Expr angle = Expr::product({Expr::rational(1, degree).value_or(Expr::integer(0)), generator(i).shown.meaning});
            const Differential arc = generator(i).d;
            const std::size_t j = append({.kind = GeneratorKind::root, .meaning = angle, .argument = turn, .degree = static_cast<std::size_t>(degree), .circular = true}, false, false, {});
            generators_.at(j).arc = i;
            return scaled(arc, multiply(rate, variable(j))).and_then([&](const Differential& own) {
                generators_.at(j).d = own;
                return generator_power(j, r.multiply(rational(degree)));
            });
        }
        const auto j = static_cast<std::size_t>(it - generators_.begin());
        return d ? generator_power(j, r.multiply(rational(static_cast<std::int64_t>(generator(j).shown.degree)))) : R{refuse()};
    }
    [[nodiscard]] auto turn_within_reach(const BigRational& r) const -> bool {
        const auto d = small(r.denominator());
        return d && ((order() == 0 && 12 % *d == 0) || std::lcm(std::max<std::int64_t>(order(), 2), *d) <= kMaxOrder);
    }
    // exp(i pi r); written by square roots when the denominator divides 12 and no other one turned up.
    [[nodiscard]] auto root_of_unity(const BigRational& r) -> R {
        if (!turn_within_reach(r)) {
            return exponential(multiply(multiply(imaginary(), symbol("pi")), number(r)), true);
        }
        if (const std::int64_t n = order(); n != 0 || !r.multiply(rational(12)).is_integer()) {
            const auto k = r.multiply(rational(n));
            if (n == 0 || !k.is_integer()) {
                return small(r.denominator()).transform([&](std::int64_t d) { return R{refine_order(d)}; }).value_or(refuse());
            }
            return k.numerator().divmod(BigInt::from_i64(2 * n)).and_then([&](const auto& qr) { return turn(qr.second.to_i64().value_or(0)); });
        }
        const auto twelfths = r.multiply(rational(12));
        const auto n = twelfths.is_integer() ? twelfths.numerator().divmod(BigInt::from_i64(24)).transform([](const auto& qr) { return qr.second.to_i64().value_or(0); }) : make_error<std::int64_t>(MathError::not_implemented);
        return n.and_then([&](std::int64_t k) -> R {
            const std::int64_t turns = (k % 24 + 24) % 24;
            const R i = imaginary();
            const R quarter = power(i, turns / 6);
            const auto root = [&](std::int64_t m) { return positive_power(number(m), rational(1, 2)); };
            const R half = number(rational(1, 2));
            const R fourth = number(rational(1, 4));
            switch (turns % 6) {
                case 0:  return quarter;
                case 1:  return multiply(quarter, multiply(fourth, add(add(root(6), root(2)), multiply(i, subtract(root(6), root(2))))));
                case 2:  return multiply(quarter, multiply(half, add(root(3), i)));
                case 3:  return multiply(quarter, multiply(multiply(half, root(2)), add(number(1), i)));
                case 4:  return multiply(quarter, multiply(half, add(number(1), multiply(i, root(3)))));
                default: return multiply(quarter, multiply(fourth, add(subtract(root(6), root(2)), multiply(i, add(root(6), root(2))))));
            }
        });
    }
    // exp(c) for a c with differential 0. By Lindemann and Weierstrass these depend on each other only through rational relations of
    // their exponents.
    [[nodiscard]] auto exponential_of_constant(const El& c, bool circular) -> R {
        if (c.is_zero()) {
            return number(1);
        }
        std::vector<std::size_t> constants;
        Dense column;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            if (generator(i).shown.kind == GeneratorKind::exponential && generator(i).d.empty()) {
                constants.push_back(i);
                column.push_back(generator(i).shown.argument);
            }
        }
        column.push_back(c);
        return matched(column).and_then([&](std::vector<SparseRow> rows) { return solution_of(std::move(rows), constants.size()); }).and_then([&](const std::optional<std::vector<BigRational>>& r) -> R {
            if (!r || !within_reach(*r)) {
                return r ? separate_exponential(c, circular) : new_exponential(c, circular);
            }
            return std::ranges::fold_left(std::views::zip(constants, *r), R{number(1)}, [&](const R& out, const auto& pair) {
                return std::get<1>(pair).is_zero() ? out : multiply(out, generator_power(std::get<0>(pair), std::get<1>(pair)));
            });
        });
    }
    // exp(v) as a generator of its own, though it depends on others by exponents that are out of reach.
    [[nodiscard]] auto separate_exponential(const El& v, bool circular) -> R {
        certain_ = false;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            const TowerGenerator& g = generator(i).shown;
            const auto ratio = g.kind == GeneratorKind::exponential && g.circular == circular ? divide(v, g.argument).transform(rational_of).value_or(std::nullopt) : std::nullopt;
            if (ratio && within_reach({*ratio})) {
                return generator_power(i, *ratio);
            }
        }
        return new_exponential(v, circular);
    }
    [[nodiscard]] auto new_exponential(const El& v, bool circular) -> R {
        const std::int64_t q = scale(generators_.size());
        const R part = multiply(v, number(rational(1, q)));
        const R angle = circular ? multiply(part, negative(imaginary())) : part;
        return zip_results(part, angle).and_then([&](const auto& both) -> R {
            const auto& [argument, real] = both;
            return zip_results(real_expression(real), differential(argument)).and_then([&](const auto& known) -> R {
                const auto& [meaning, d] = known;
                certain_ = certain_ && !any_generator(argument, [](const Generator& g) { return g.shown.kind == GeneratorKind::function || g.shown.kind == GeneratorKind::step; });
                const std::size_t i = append({.kind = GeneratorKind::exponential, .meaning = circular ? meaning : Expr::apply("exp", {meaning}), .argument = argument, .circular = circular}, false, !circular, {});
                return scaled(d, variable(i)).and_then([&](const Differential& own) {
                    generators_.at(i).d = own;
                    return power(variable(i), q);
                });
            });
        });
    }

    // log(w) for a real w that is positive where the expression is defined.
    [[nodiscard]] auto logarithm(const R& argument) -> R {
        return argument.and_then([&](const El& w) -> R {
            if (w.is_zero()) {
                return make_error<El>(MathError::domain_error);
            }
            if (const auto q = rational_of(w)) {
                return logarithm_of_rational(*q);
            }
            // Positive generators leave the argument as they are: log(exp(v)) = v and log(t) = log(t^n) / n.
            R rest = w;
            R out = El{};
            for (std::size_t i = 0; i < generators_.size(); ++i) {
                const bool written_out = generator(i).positive && generator(i).shown.kind != GeneratorKind::symbol;
                const std::int64_t k = written_out ? order_in(w, generator(i).shown.name) : 0;
                if (k != 0) {
                    const TowerGenerator g = generator(i).shown;
                    rest = multiply(rest, power(variable(i), -k));
                    out = add(out, g.kind == GeneratorKind::exponential ? multiply(number(k), g.argument) : multiply(number(rational(k, static_cast<std::int64_t>(g.degree))), logarithm(g.argument)));
                }
            }
            return add(out, rest.and_then([&](const El& u) { return rational_of(u) ? logarithm_of_rational(*rational_of(u)) : logarithm_of_rest(u); }));
        });
    }
    // The power of a generator that divides w: common to all terms of the numerator, less that of the denominator.
    [[nodiscard]] static auto order_in(const El& w, const std::string& name) -> std::int64_t {
        return w.is_zero() ? 0 : static_cast<std::int64_t>(least_power(w.num, name)) - static_cast<std::int64_t>(least_power(w.den, name));
    }
    // The greatest power of a generator that divides p, which is not 0.
    [[nodiscard]] static auto least_power(const MvPoly& p, const std::string& name) -> std::size_t {
        return std::ranges::min(p.terms() | std::views::transform([&](const MvTerm& t) { return t.mon.degree_in(name); }));
    }
    [[nodiscard]] auto logarithm_of_rational(const BigRational& q) -> R {
        if (q.sign() <= 0) {
            return make_error<El>(MathError::domain_error);
        }
        const auto part = [&](const BigInt& n, std::int64_t sign) -> R {
            return integers::factor(n).and_then([&](const integers::Factorization& f) -> R {
                R sum = El{};
                for (const auto& p : f.primes) {
                    sum = add(sum, multiply(number(sign * static_cast<std::int64_t>(p.exponent)), new_logarithm(number(BigRational::from_bigint(p.prime)))));
                }
                for (const BigInt& c : f.unfactored) {
                    certain_ = false;
                    sum = add(sum, multiply(number(sign), new_logarithm(number(BigRational::from_bigint(c)))));
                }
                return sum;
            });
        };
        return add(part(q.numerator(), 1), part(q.denominator(), -1));
    }
    [[nodiscard]] auto new_logarithm(const El& w) -> R {
        const auto it = std::ranges::find_if(generators_, [&](const Generator& g) { return g.shown.kind == GeneratorKind::logarithm && g.shown.argument == w; });
        if (it != generators_.end()) {
            return variable(static_cast<std::size_t>(it - generators_.begin()));
        }
        return zip_results(real_expression(w), logarithmic(w)).transform([&](const auto& known) {
            const auto& [meaning, d] = known;
            certain_ = certain_ && !any_generator(w, [](const Generator& g) { return g.shown.kind == GeneratorKind::function || g.shown.kind == GeneratorKind::step; });
            return variable(append({.kind = GeneratorKind::logarithm, .meaning = Expr::apply("ln", {meaning}), .argument = w}, d.empty(), false, d));
        });
    }
    [[nodiscard]] auto logarithm_of_rest(const El& w) -> R {
        return learn_positive(w).and_then([&] { return logarithmic(w); }).and_then([&](const Differential& target) -> R {
            if (target.empty()) {
                certain_ = false;  // multiplicative relations of algebraic numbers are not looked for
                return new_logarithm(w);
            }
            std::vector<std::size_t> logs;
            std::vector<Differential> differentials;
            for (std::size_t i = 0; i < generators_.size(); ++i) {
                const Generator& g = generator(i);
                if (!g.d.empty() && (g.shown.kind == GeneratorKind::logarithm || (g.shown.kind == GeneratorKind::exponential && !g.shown.circular))) {
                    const auto d = g.shown.kind == GeneratorKind::logarithm ? Result<Differential>{g.d} : differential(g.shown.argument);
                    if (!d) {
                        return d.transform([](const Differential&) { return El{}; });
                    }
                    logs.push_back(i);
                    differentials.push_back(d.value_or(Differential{}));
                }
            }
            return relation(differentials, target).and_then([&](const std::optional<std::vector<BigRational>>& r) -> R {
                return r ? logarithm_by_relation(w, logs, *r) : new_logarithm(w);
            });
        });
    }
    // w^m = c prod w_j^(m r_j), with m the common denominator and c a constant.
    [[nodiscard]] auto logarithm_by_relation(const El& w, const std::vector<std::size_t>& logs, const std::vector<BigRational>& r) -> R {
        const auto common_denominator = std::ranges::fold_left(r, std::optional<std::int64_t>{1}, [](std::optional<std::int64_t> m, const BigRational& q) {
            const auto d = q.denominator().to_i64();
            return m && d && *d <= kMaxLogarithms && std::lcm(*m, *d) <= kMaxLogarithms ? std::optional{std::lcm(*m, *d)} : std::nullopt;
        });
        if (!common_denominator) {
            return refuse();
        }
        const std::int64_t m = *common_denominator;
        R constant = power(w, m);
        R sum = El{};
        for (const auto& [i, q] : std::views::zip(logs, r)) {
            const auto n = q.multiply(rational(m)).numerator().to_i64();
            if (!n || std::abs(static_cast<double>(*n)) > static_cast<double>(kMaxLogarithms)) {
                return refuse();
            }
            const TowerGenerator g = generator(i).shown;
            const bool log = g.kind == GeneratorKind::logarithm;
            constant = divide(constant, power(log ? g.argument : variable(i), *n));
            sum = add(sum, multiply(number(q), log ? variable(i) : g.argument));
        }
        return add(sum, multiply(number(rational(1, m)), logarithm(constant)));
    }

    // w^(n/d) for a real w that is not negative where the expression is defined.
    [[nodiscard]] auto positive_power(const R& base, const BigRational& exponent) -> R {
        if (exponent.sign() < 0) {
            return inverse(positive_power(base, exponent.negate()));
        }
        return base.and_then([&](const El& w) -> R {
            if (w.is_zero() || exponent.is_zero()) {
                return w.is_zero() ? El{} : number(1);
            }
            if (exponent.is_integer()) {
                return whole_power(w, exponent, unreal_meaning());
            }
            R rest = w;
            R out = number(1);
            for (std::size_t i = 0; i < generators_.size(); ++i) {
                const std::int64_t k = generator(i).positive ? order_in(w, generator(i).shown.name) : 0;
                if (k != 0) {
                    rest = multiply(rest, power(variable(i), -k));
                    out = multiply(out, generator_power(i, exponent.multiply(rational(k))));
                }
            }
            return multiply(out, rest.and_then([&](const El& u) -> R {
                if (const auto q = rational_of(u)) {
                    return rational_power(*q, exponent);
                }
                if (algebraic_number(u)) {
                    return algebraic_power(u, exponent);
                }
                if (const auto fact = learn_positive(u); !fact) {
                    return fact.transform([] { return El{}; });
                }
                if (const auto x = symbol_alone(u)) {
                    // c x^k with c > 0 and an odd k: x itself is positive.
                    generators_.at(*x).positive = true;
                    return positive_power(u, exponent);
                }
                return exponent.denominator() == BigInt::from_i64(2) ? small(exponent.numerator()).transform([&](std::int64_t n) { return power(square_root(u), n); }).value_or(refuse())
                                                                     : higher_root(u, exponent);
            }));
        });
    }
    // The symbol x in c x^k with a positive number c and an odd k. pi stays as it is.
    [[nodiscard]] auto symbol_alone(const El& u) const -> std::optional<std::size_t> {
        const MvPoly both = u.num * u.den;  // of one term, when each is
        if (both.terms().size() != 1 || both.variables().size() != 1 || u.num.leading_coeff().sign() < 0) {
            return std::nullopt;
        }
        const std::size_t i = index_of(both.variables().front());
        const Generator& g = generator(i);
        return g.shown.kind == GeneratorKind::symbol && !g.positive && g.shown.name != pi_ && both.total_degree() % 2 == 1 ? std::optional{i} : std::nullopt;
    }
    [[nodiscard]] auto rational_power(const BigRational& q, const BigRational& exponent) -> R {
        if (q.sign() < 0) {
            return make_error<El>(MathError::domain_error);
        }
        const auto part = [&](const BigInt& n, const BigRational& e) -> R {
            return integers::factor(n).and_then([&](const integers::Factorization& f) -> R {
                R out = number(1);
                const auto take = [&](const BigInt& p, std::int64_t k) { out = multiply(out, prime_power(p, e.multiply(rational(k)))); };
                for (const auto& p : f.primes) {
                    take(p.prime, static_cast<std::int64_t>(p.exponent));
                }
                for (const BigInt& c : f.unfactored) {
                    certain_ = false;
                    take(c, 1);
                }
                return out;
            });
        };
        return divide(part(q.numerator(), exponent), part(q.denominator(), exponent));
    }
    [[nodiscard]] auto prime_power(const BigInt& p, const BigRational& exponent) -> R {
        const El argument = number(BigRational::from_bigint(p));
        if (exponent.is_integer()) {
            return small(exponent.numerator()).transform([&](std::int64_t n) { return power(argument, n); }).value_or(refuse());
        }
        const auto d = small(exponent.denominator());
        if (!d) {
            return refuse();
        }
        if (const auto root = *d % 2 == 0 ? root_in_turns(p) : std::nullopt) {
            // p^(n/(2m)) = sqrt(p) p^((n - m)/(2m)) for an odd m
            return *d % 4 == 2 ? multiply(*root, prime_power(p, exponent.subtract(rational(1, 2))))
                               : root->and_then([&](const El& w) { return algebraic_power(w, exponent.multiply(rational(2))); });
        }
        auto it = std::ranges::find_if(generators_, [&](const Generator& g) { return g.shown.kind == GeneratorKind::root && g.shown.argument == argument; });
        const std::size_t i = it != generators_.end() ? static_cast<std::size_t>(it - generators_.begin()) : new_root(argument, *d, {});
        return generator_power(i, exponent.multiply(rational(static_cast<std::int64_t>(generator(i).shown.degree))));
    }
    // The generator argument^(1/(d scale)).
    [[nodiscard]] auto new_root(const El& argument, std::int64_t d, const Differential& relative) -> std::size_t {
        const std::int64_t degree = d * scale(generators_.size());
        const Expr meaning = real_expression(argument).transform([&](const Expr& e) {
            return Expr::power(e, Expr::rational(1, degree).value_or(Expr::integer(1)));
        }).value_or(Expr::symbol("?"));
        const std::size_t i = append({.kind = GeneratorKind::root, .meaning = meaning, .argument = argument, .degree = static_cast<std::size_t>(degree)}, false, true, {});
        std::ignore = scaled(relative, multiply(variable(i), number(rational(1, degree)))).transform(assign_to(generators_.at(i).d));
        return i;
    }
    // Powers of a sum of square roots, which can be such a number again.
    [[nodiscard]] auto algebraic_power(const El& u, const BigRational& exponent) -> R {
        if (exponent.denominator() == BigInt::from_i64(2)) {
            const auto root = root_sum(u).and_then([](const RootSum& s) { return s.root(); });
            if (root == std::unexpected(MathError::domain_error)) {
                return make_error<El>(MathError::domain_error);
            }
            if (root) {
                const R value = root.transform([&](const RootSum& s) {
                    return std::ranges::fold_left(s.terms(), R{El{}}, [&](const R& sum, const RootTerm& t) {
                        return add(sum, multiply(number(t.coefficient), rational_power(BigRational::from_bigint(t.radicand), rational(1, 2))));
                    });
                }).value_or(refuse());
                return small(exponent.numerator()).transform([&](std::int64_t n) { return power(value, n); }).value_or(refuse());
            }
        }
        certain_ = false;
        const auto d = small(exponent.denominator());
        const auto it = std::ranges::find_if(generators_, [&](const Generator& g) { return g.shown.kind == GeneratorKind::root && g.shown.argument == u; });
        if (!d) {
            return refuse();
        }
        const std::size_t i = it != generators_.end() ? static_cast<std::size_t>(it - generators_.begin()) : new_root(u, *d, {});
        return generator_power(i, exponent.multiply(rational(static_cast<std::int64_t>(generator(i).shown.degree))));
    }
    [[nodiscard]] auto root_sum(const El& u) const -> Result<RootSum> {
        std::vector<RootTerm> terms;
        for (const MvTerm& t : u.num.terms()) {
            BigInt radicand = BigInt::from_i64(1);
            for (const auto& [name, k] : t.mon.powers) {
                const TowerGenerator& g = generator(index_of(name)).shown;
                const auto prime = rational_of(g.argument);
                if (g.kind != GeneratorKind::root || g.degree != 2 || k != 1 || !prime) {
                    return refuse();
                }
                radicand = radicand.multiply(prime->numerator());
            }
            terms.push_back({t.coeff, radicand});
        }
        return u.den.is_constant() ? RootSum::make(terms) : Result<RootSum>{refuse()};
    }

    // --- square-free parts, signs and roots ----------------------------------------------------------------

    // Nothing when that takes too long.
    [[nodiscard]] auto taken_apart(const El& e) -> std::optional<SquarefreeParts> {
        const std::size_t before = std::exchange(limit_, std::min(limit_, work_ + kMaxTakingApart));
        auto parts = square_free(e);
        limit_ = before;
        return parts.transform([](SquarefreeParts& p) { return std::optional{std::move(p)}; }).value_or(std::nullopt);
    }
    [[nodiscard]] auto square_free(const El& e) -> Result<SquarefreeParts> {
        // The newest transcendental generator is the variable; what is left over is an element of the field below.
        std::optional<std::size_t> main;
        for (const MvPoly& p : {std::cref(e.num), std::cref(e.den)}) {
            for (const std::string& name : p.variables()) {
                const std::size_t i = index_of(name);
                if (!algebraic(generator(i)) && (!main || i > *main)) {
                    main = i;
                }
            }
        }
        if (!main) {
            return free_of_symbols(e) ? SquarefreeParts{e, {}} : SquarefreeParts{number(1), {{e, 1}}};  // the latter has roots only
        }
        const std::string name = generator(*main).shown.name;
        // (x y)^2000000 has few terms, but not as a list of coefficients: the power of the variable is taken out.
        const std::size_t above = least_power(e.num, name);
        const std::size_t below = least_power(e.den, name);
        if (e.num.degree_in(name) - above > static_cast<std::size_t>(kMaxExponent) || e.den.degree_in(name) - below > static_cast<std::size_t>(kMaxExponent)) {
            return refuse();
        }
        const Dense top = dense(e.num, name, above);
        const Dense bottom = dense(e.den, name, below);
        std::vector<std::pair<El, std::int64_t>> parts;
        if (above != below) {
            parts.emplace_back(variable(*main), static_cast<std::int64_t>(above) - static_cast<std::int64_t>(below));
        }
        const auto take = [&](const Dense& p, std::int64_t sign) {
            return monic(p).and_then([&](const Dense& m) { return yun(m); }).and_then([&](const std::vector<std::pair<Dense, std::int64_t>>& found) {
                return try_for_each(found, [&](const auto& part) -> Result<void> {
                    return from_dense(part.first, variable(*main)).transform([&](const El& factor) { parts.emplace_back(factor, sign * part.second); });
                });
            });
        };
        return take(top, 1).and_then([&] { return take(bottom, -1); }).and_then([&] { return divide(top.back(), bottom.back()); }).and_then([&](const El& lead) { return square_free(lead); }).transform([&](SquarefreeParts lower) {
            lower.parts.append_range(parts);
            return lower;
        });
    }
    // Yun's algorithm for a monic polynomial.
    [[nodiscard]] auto yun(const Dense& f) -> Result<std::vector<std::pair<Dense, std::int64_t>>> {
        struct State {
            Dense b;
            Dense d;
            std::int64_t k;
            std::vector<std::pair<Dense, std::int64_t>> parts;
        };
        const auto minus = [&](Dense a, const Dense& b) -> Result<Dense> {
            a.resize(std::max(a.size(), b.size()));
            return try_for_each(std::views::zip(a, b), [&](auto&& pair) -> Result<void> {
                El& to = std::get<0>(pair);
                return subtract(to, std::get<1>(pair)).transform(assign_to(to));
            }).transform([&] {
                trim(a);
                return std::move(a);
            });
        };
        const auto quotient = [&](const Dense& a, const Dense& b) { return divided(a, b).transform([](const auto& qr) { return qr.first; }); };
        const auto next = [&](const Dense& b, const Dense& c, std::int64_t k, auto parts) -> Result<State> {
            return slope(b).and_then([&](const Dense& db) { return minus(c, db); }).transform([&](Dense d) { return State{b, std::move(d), k, std::move(parts)}; });
        };
        using Parts = std::vector<std::pair<Dense, std::int64_t>>;
        return slope(f).and_then([&](const Dense& df) {
            return common(f, df).and_then([&](const Dense& g) {
                return zip_results(quotient(f, g), quotient(df, g)).and_then([&](const auto& bc) { return next(std::get<0>(bc), std::get<1>(bc), 1, Parts{}); });
            });
        }).and_then([&](State start) {
            return try_while(std::move(start), [](const State& s) { return s.b.size() > 1; }, [&](State s) {
                return common(s.b, s.d).and_then([&](const Dense& a) {
                    if (a.size() > 1) {
                        s.parts.emplace_back(a, s.k);
                    }
                    return zip_results(quotient(s.b, a), quotient(s.d, a)).and_then([&](const auto& bc) { return next(std::get<0>(bc), std::get<1>(bc), s.k + 1, s.parts); });
                });
            });
        }).transform([](State s) { return std::move(s.parts); });
    }

    [[nodiscard]] auto conjugate(const El& e) -> R {
        const auto of = [&](const MvPoly& p) -> R {
            // t^k becomes t^-k = t^(m - k) / t^m for a circular t.
            std::map<std::string, std::size_t> greatest;
            for (const std::string& name : p.variables()) {
                const Generator& g = generator(index_of(name));
                if (g.shown.circular) {
                    greatest[name] = g.turns.empty() ? p.degree_in(name) : g.turns.size();
                }
            }
            std::vector<MvTerm> terms;
            for (const MvTerm& t : p.terms()) {
                MvTerm out = t;
                for (const auto& [name, k] : t.mon.powers) {
                    out.coeff = generator(index_of(name)).shown.kind == GeneratorKind::unit && k % 2 == 1 ? out.coeff.negate() : out.coeff;
                }
                for (const auto& [name, m] : greatest) {
                    out.mon = out.mon.without_var(name).multiply(MvPoly::variable(name, m - t.mon.degree_in(name)).leading_monomial());
                }
                terms.push_back(std::move(out));
            }
            return std::ranges::fold_left(greatest, reduced(MvPoly::from_terms(std::move(terms))), [&](const R& so_far, const auto& entry) {
                const std::size_t i = index_of(entry.first);
                return generator(i).turns.empty() ? divide(so_far, power(variable(i), static_cast<std::int64_t>(entry.second))) : so_far;
            });
        };
        return any_generator(e, [](const Generator& g) { return !g.shown.real; }) ? R{refuse()} : divide(of(e.num), of(e.den));
    }
    [[nodiscard]] auto real(const El& e) -> bool {
        return !any_generator(e, [](const Generator& g) { return !g.shown.real || g.shown.circular || g.shown.kind == GeneratorKind::unit; }) || conjugate(e) == R{e};
    }
    [[nodiscard]] auto negative_constant(const El& e) -> bool {
        return !e.is_zero() && free_of_symbols(e) && sign(e).transform([](int s) { return s < 0; }).value_or(false);
    }
    // The principal values: positive bases and arguments, or negative constants.
    [[nodiscard]] auto principal_power(const El& base, const BigRational& exponent) -> R {
        return negative_constant(base) ? multiply(positive_power(negative(base), exponent), root_of_unity(exponent)) : positive_power(base, exponent);
    }
    [[nodiscard]] auto principal_logarithm(const El& w) -> R {
        return negative_constant(w) ? add(logarithm(negative(w)), multiply(imaginary(), symbol("pi"))) : logarithm(w);
    }
    // exp(v) for any v: the exponentials of its real and of its imaginary part.
    [[nodiscard]] auto exponential_of(const El& v, const Expr& meaning) -> R {
        if (real(v)) {
            return exponential(v, false);
        }
        const R other = conjugate(v);
        if (!other) {
            return formal("exp", {v}, meaning);
        }
        const R half = number(rational(1, 2));
        return multiply(exponential(multiply(half, add(v, other)), false), exponential(multiply(half, subtract(v, other)), true));
    }
    // A number of which only this is known, that equal arguments give equal ones.
    [[nodiscard]] auto formal(const std::string& name, const Dense& arguments, const Expr& meaning) -> R {
        certain_ = false;
        const auto it = std::ranges::find_if(functions_, [&](const auto& f) { return std::get<0>(f) == name && std::get<1>(f) == arguments; });
        if (it != functions_.end()) {
            return variable(std::get<2>(*it));
        }
        const std::size_t i = append({.kind = GeneratorKind::function, .meaning = meaning, .real = false}, true, false, {});
        functions_.emplace_back(name, arguments, i);
        return variable(i);
    }

    // 1 or -1, the sign of a real element that is not 0, as far as it is constant where the expressions are defined.
    [[nodiscard]] auto sign(const El& z) -> Result<int> {
        if (!real(z)) {
            return refuse();
        }
        if (free_of_symbols(z)) {
            return real_expression(z).and_then([](const Expr& e) { return separate_from_zero(e, {}); }).and_then([](const Separation& s) { return s.sign == 0 ? Result<int>{refuse()} : Result<int>{s.sign}; });
        }
        if (complex(z)) {
            return asked_sign(z);
        }
        const auto parts = taken_apart(z);
        if (!parts) {
            return asked_sign(z);
        }
        const auto of = [&](const SquarefreeParts& f) {
            return try_fold(f.parts, 1, [&](int out, const auto& part) -> Result<int> {
                return part.second % 2 == 0 ? Result<int>{out} : sign_of_part(part.first).and_then([&](int s) { return s != 0 ? Result<int>{s} : asked_sign(part.first); }).transform([&](int s) { return out * s; });
            }).and_then([&](int out) { return sign(f.constant).transform([&](int s) { return out * s; }); });
        };
        return of(*parts);
    }
    [[nodiscard]] auto complex(const El& z) const -> bool {
        return any_generator(z, [](const Generator& g) { return g.shown.kind == GeneratorKind::unit || g.shown.circular; });
    }
    // 1 or -1, and 0 when it would have to be asked for.
    [[nodiscard]] auto sign_of_part(const El& p) -> Result<int> {
        // Positive generators and even powers only, with coefficients of one sign.
        const auto same = [&](const MvPoly& q) {
            const int first = q.leading_coeff().sign();
            const bool all = std::ranges::all_of(q.terms(), [&](const MvTerm& t) {
                return t.coeff.sign() == first && std::ranges::all_of(t.mon.powers, [&](const auto& power) { return power.second % 2 == 0 || generator(index_of(power.first)).positive; });
            });
            return all ? first : 0;
        };
        if (const int s = same(p.num) * same(p.den); s != 0) {
            return s;
        }
        return polynomial_sign(p).and_then([&](int s) { return s != 0 ? Result<int>{s} : known_sign(p); });
    }
    // For a polynomial in one symbol: the sign when it has no root on the interval, or on the line. 0 says nothing.
    [[nodiscard]] auto polynomial_sign(const El& p) const -> Result<int> {
        const auto names = p.num.variables();
        if (names.size() != 1 || !p.den.is_constant() || generator(index_of(names.front())).shown.kind != GeneratorKind::symbol || p.num.degree_in(names.front()) > 64) {
            return 0;
        }
        std::vector<BigRational> c(p.num.degree_in(names.front()) + 1);
        for (const MvTerm& t : p.num.terms()) {
            c.at(t.mon.total_degree()) = t.coeff;
        }
        const BigRationalPoly f = BigRationalPoly::from_coeffs(std::move(c));
        const bool inside = interval_.get() && generator(index_of(names.front())).shown.meaning == Expr::symbol(interval_.get()->symbol);
        if (inside) {
            const SymbolInterval& range = *interval_.get();
            return zip_results(count_real_roots(f, range.lower, range.upper), f.evaluate(range.upper), f.evaluate(range.lower.add(range.upper).multiply(rational(1, 2)))).transform([](const auto& at) {
                const auto& [roots, end, middle] = at;
                return roots == (end.is_zero() ? 1U : 0U) ? middle.sign() : 0;
            }).or_else([](MathError) { return Result<int>{0}; });
        }
        return isolate_real_roots(f).transform([&](const std::vector<RootInterval>& roots) { return roots.empty() ? f.leading_coefficient().sign() : 0; }).or_else([](MathError) { return Result<int>{0}; });
    }
    [[nodiscard]] auto known_sign(const El& z) -> Result<int> {
        for (const auto& [known, s] : known_signs_) {
            if (const auto ratio = divide(z, known).value_or(El{}); !ratio.is_zero() && free_of_symbols(ratio)) {
                return sign(ratio).transform([&](int c) { return c * s; });
            }
        }
        if (interval_.get()) {
            if (const int s = real_expression(z).and_then([&](const Expr& e) { return sign_on_interval(e, *interval_.get()); }).value_or(0); s != 0) {
                return s;
            }
        }
        return 0;
    }
    [[nodiscard]] auto asked_sign(const El& z) -> Result<int> {
        return known_sign(z).transform([&](int known) {
            if (known != 0) {
                return known;
            }
            const int s = questions_ < signs_.get().size() && signs_.get().at(questions_) ? -1 : 1;
            ++questions_;
            known_signs_.emplace_back(z, s);
            return s;
        });
    }
    // w is positive where the expression is defined. That is a contradiction to the signs taken, or tells the last unknown sign of a factor.
    [[nodiscard]] auto learn_positive(const El& w) -> Result<void> {
        const auto told = [&](const El& z, int s) -> Result<void> {
            return known_sign(z).and_then([&](int known) -> Result<void> {
                if (known == 0) {
                    known_signs_.emplace_back(z, s);
                }
                return known == -s ? Result<void>{std::unexpected{MathError::domain_error}} : Result<void>{};
            });
        };
        if (complex(w)) {
            return told(w, 1);
        }
        const auto parts = taken_apart(w);
        if (!parts) {
            return told(w, 1);
        }
        const auto from = [&](const SquarefreeParts& f) {
            struct State {
                int sign = 1;
                std::vector<El> unknown;
            };
            return try_fold(f.parts, State{}, [&](State so_far, const auto& part) -> Result<State> {
                if (part.second % 2 == 0) {
                    return so_far;
                }
                return sign_of_part(part.first).transform([&](int s) {
                    so_far.sign *= s == 0 ? 1 : s;
                    if (s == 0) {
                        so_far.unknown.push_back(part.first);
                    }
                    return std::move(so_far);
                });
            }).and_then([&](const State& found) {
                return sign(f.constant).and_then([&](int lead) -> Result<void> {
                    const int s = lead * found.sign;
                    if (found.unknown.empty()) {
                        return s < 0 ? Result<void>{std::unexpected{MathError::domain_error}} : Result<void>{};
                    }
                    return found.unknown.size() == 1 ? told(found.unknown.front(), s) : Result<void>{};
                });
            });
        };
        return from(*parts);
    }
    [[nodiscard]] auto absolute(const R& e) -> R {
        return e.and_then([&](const El& z) -> R { return z.is_zero() ? R{El{}} : sign(z).and_then([&](int s) { return s > 0 ? R{z} : negative(z); }); });
    }

    // sqrt(u) for a u that is not a constant: u = c b s^2 with a square-free b.
    [[nodiscard]] auto square_root(const El& u) -> R {
        if (const auto it = std::ranges::find_if(generators_, [&](const Generator& g) { return g.shown.kind == GeneratorKind::root && g.shown.argument == u; }); it != generators_.end()) {
            const auto i = static_cast<std::size_t>(it - generators_.begin());
            return generator_power(i, rational(static_cast<std::int64_t>(generator(i).shown.degree), 2));
        }
        if (complex(u) && free_of_symbols(u)) {
            return formal_root(u);  // cos(1), whose factors are not real
        }
        const auto parts = taken_apart(u);
        if (!parts) {
            return root_without_parts(u, rational(1, 2));
        }
        const auto of = [&](const SquarefreeParts& f) -> R {
            R free = number(1);
            R square = number(1);
            for (const auto& [p, k] : f.parts) {
                const std::int64_t odd = std::abs(k) % 2;
                free = odd == 1 ? multiply(free, p) : free;
                square = multiply(square, power(p, (k - odd) / 2));
            }
            // The denominator of b goes into the square as well.
            const R below = free.transform([](const El& b) { return El{.num = b.den}; });
            free = multiply(free, multiply(below, below));
            square = divide(square, below);
            return zip_results(free, square).and_then([&](const auto& both) { return square_root_of(u, f.constant, std::get<0>(both), std::get<1>(both)); });
        };
        return of(*parts);
    }
    [[nodiscard]] auto root_without_parts(const El& u, const BigRational& e) -> R {
        certain_ = false;
        return new_positive_root(u, e);
    }
    // b^e for a positive real b that is not constant, by the roots and exponentials that there are; nothing when it depends on none.
    [[nodiscard]] auto root_by_relation(const El& b, const BigRational& e) -> Result<std::optional<El>> {
        std::vector<std::size_t> used;
        std::vector<Differential> differentials;
        Result<void> collected;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            const Generator& g = generator(i);
            if (!g.d.empty() && g.positive) {
                // The generator, as log t.
                collected = collected.and_then([&] { return logarithmic(variable(i)); }).transform([&](const Differential& d) {
                    used.push_back(i);
                    differentials.push_back(d);
                });
            }
        }
        return collected.and_then([&] { return logarithmic(b); }).and_then([&](const Differential& target) -> Result<std::optional<std::vector<BigRational>>> {
            // Relations of constants such as exp(1) + 1 are not looked for.
            certain_ = certain_ && !target.empty();
            return target.empty() ? Result<std::optional<std::vector<BigRational>>>{std::nullopt} : relation(differentials, target);
        }).and_then([&](const std::optional<std::vector<BigRational>>& r) -> Result<std::optional<El>> {
            if (!r) {
                return std::optional<El>{};
            }
            R constant = b;
            R out = number(1);
            for (const auto& [i, q] : std::views::zip(used, *r)) {
                if (!q.is_zero()) {
                    constant = divide(constant, generator_power(i, q));
                    out = multiply(out, generator_power(i, q.multiply(e)));
                }
            }
            return multiply(out, positive_power(constant, e)).transform([](const El& v) { return std::optional{v}; });
        });
    }
    [[nodiscard]] auto square_root_of(const El& u, const El& c, const El& b, const El& s) -> R {
        if (free_of_symbols(b)) {
            return absolute(multiply(formal_root(multiply(c, b)), s));
        }
        if (!complex(u)) {
            // u = c b s^2 is positive, so that c b is.
            return multiply(c, b).and_then([&](const El& positive) {
                return root_by_relation(positive, rational(1, 2)).and_then([&](const std::optional<El>& root) { return root ? R{*root} : new_positive_root(positive, rational(1, 2)); });
            }).and_then([&](const El& root) { return multiply(root, absolute(s)); });
        }
        std::vector<std::size_t> used;
        std::vector<Differential> differentials;
        Result<void> collected;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            const Generator& g = generator(i);
            if (!g.d.empty() && (g.shown.kind == GeneratorKind::root || g.shown.kind == GeneratorKind::exponential)) {
                collected = collected.and_then([&] { return g.shown.kind == GeneratorKind::root ? logarithmic(g.shown.argument) : differential(g.shown.argument); }).transform([&](const Differential& d) {
                    used.push_back(i);
                    differentials.push_back(d);
                });
            }
        }
        return collected.and_then([&] { return logarithmic(b); }).and_then([&](const Differential& target) { return relation(differentials, target); }).and_then([&](const std::optional<std::vector<BigRational>>& r) -> R {
            if (!r || std::ranges::any_of(*r, [](const BigRational& q) { return !q.is_integer(); })) {
                certain_ = certain_ && !r;
                // The square-free part need not be real by itself.
                certain_ = certain_ && std::ranges::none_of(generators_, [](const Generator& g) { return g.shown.kind == GeneratorKind::root && !g.d.empty(); });
                return new_positive_root(u, rational(1, 2));
            }
            R constant = multiply(c, b);
            R out = s;
            for (const auto& [i, q] : std::views::zip(used, *r)) {
                if (!q.is_zero()) {
                    const TowerGenerator g = generator(i).shown;
                    const bool root = g.kind == GeneratorKind::root;
                    constant = divide(constant, small(q.numerator()).transform([&](std::int64_t n) { return power(root ? g.argument : variable(i), n); }).value_or(refuse()));
                    out = multiply(out, generator_power(i, q.multiply(rational(root ? static_cast<std::int64_t>(g.degree) : 1, 2))));
                }
            }
            return absolute(multiply(out, formal_root(constant))).or_else([&](MathError error) {
                return error == MathError::not_implemented && !rescaled_ ? root_without_parts(u, rational(1, 2)) : make_error<El>(error);
            });
        });
    }
    [[nodiscard]] auto transcendental_root(const R& positive) -> R {
        const BigRational half = rational(1, 2);
        return positive.and_then([&](const El& c) {
            return root_by_relation(c, half).and_then([&](const std::optional<El>& known) -> R { return known ? R{*known} : new_positive_root(c, half); });
        });
    }
    // A number whose square is c.
    [[nodiscard]] auto formal_root(const R& constant) -> R {
        const R half = number(rational(1, 2));
        return constant.and_then([&](const El& c) -> R {
            if (const auto q = rational_of(c)) {
                const R size = rational_power(q->sign() < 0 ? q->negate() : *q, rational(1, 2));
                return q->sign() < 0 ? multiply(size, imaginary()) : size;
            }
            // sqrt(i m) = (1 + i) sqrt(m / 2)
            const R i = imaginary();
            if (const auto q = divide(c, i).transform(rational_of).value_or(std::nullopt)) {
                const R size = rational_power((q->sign() < 0 ? q->negate() : *q).multiply(rational(1, 2)), rational(1, 2));
                return multiply(size, q->sign() < 0 ? subtract(number(1), i) : add(number(1), i));
            }
            if (!real(c)) {
                return refuse();
            }
            // Numbers such as pi, log(2) and cos(1) are generators like the symbols.
            return algebraic_number(c) ? algebraic_power(c, rational(1, 2)) : negative_constant(c) ? multiply(i, transcendental_root(negative(c))) : transcendental_root(c);
        });
    }
    // b^e with a new generator, for a positive b. A rational factor becomes a root of its own.
    [[nodiscard]] auto new_positive_root(const El& b, const BigRational& e) -> R {
        const auto d = small(e.denominator());
        if (!d) {
            return refuse();
        }
        const BigRational lead = b.num.leading_coeff();
        const BigRational size = lead.sign() < 0 ? lead.negate() : lead;
        return zip_results(multiply(b, inverse(number(size))), logarithmic(b)).and_then([&](const auto& both) {
            const auto& [unit_size, own] = both;
            const R factor = rational_power(size, e);
            const auto it = std::ranges::find_if(generators_, [&](const Generator& g) { return g.shown.kind == GeneratorKind::root && g.shown.argument == unit_size; });
            const std::size_t i = it != generators_.end() ? static_cast<std::size_t>(it - generators_.begin()) : new_root(unit_size, *d, own);
            return multiply(factor, generator_power(i, e.multiply(rational(static_cast<std::int64_t>(generator(i).shown.degree)))));
        });
    }

    // u^(n/d) for d above 2: the product of the |p_k|^(k n/d), where p_k holds the factors with the exponent k.
    [[nodiscard]] auto higher_root(const El& u, const BigRational& exponent) -> R {
        return root_by_relation(u, exponent).and_then([&](const std::optional<El>& known) -> R {
            if (known || !complex(u)) {
                return known ? R{*known} : root_by_parts(u, exponent);
            }
            certain_ = false;  // the factors of u need not be real by themselves, so that a power among them is not seen
            return new_positive_root(u, exponent);
        });
    }
    [[nodiscard]] auto root_by_parts(const El& u, const BigRational& exponent) -> R {
        const auto parts = taken_apart(u);
        if (!parts) {
            return root_without_parts(u, exponent);
        }
        const auto of = [&](const SquarefreeParts& f) {
            std::map<std::int64_t, R> groups;
            for (const auto& [p, k] : f.parts) {
                const auto [it, fresh] = groups.try_emplace(k, p);
                it->second = fresh ? it->second : multiply(it->second, p);
            }
            const auto odd = std::ranges::count_if(groups | std::views::keys, [](std::int64_t k) { return k % 2 != 0; });
            return sign(f.constant).and_then([&](int lead) {
                R out = positive_power(absolute(f.constant), exponent);
                for (const auto& [k, p] : groups) {
                    const BigRational e = exponent.multiply(rational(k));
                    // u is positive, so that a single odd group has the sign of the constant.
                    const R size = odd == 1 && k % 2 != 0 ? (lead > 0 ? p : negative(p)) : absolute(p);
                    out = multiply(out, e.is_integer() ? positive_power(size, e) : size.and_then([&](const El& b) {
                        return root_by_relation(b, e).and_then([&](const std::optional<El>& known) -> R { return known ? R{*known} : new_positive_root(b, e); });
                    }));
                }
                return out;
            });
        };
        return of(*parts);
    }

    // --- arctangents --------------------------------------------------------------------------------------

    [[nodiscard]] auto arctangent(const R& argument) -> R {
        return argument.and_then([&](const El& u) -> R {
            if (u.is_zero()) {
                return El{};
            }
            for (const auto& [known, value] : arctangents_) {
                if (known == u) {
                    return value;
                }
                if (known == El{.num = -u.num, .den = u.den}) {
                    return negative(value);
                }
            }
            R value = free_of_symbols(u) ? arctangent_of_constant(u) : arctangent_of(u);
            std::ignore = value.transform([&](const El& v) {
                arctangents_.emplace_back(u, v);
                return true;
            });
            return value;
        });
    }
    // k pi / m when (1 + i u)^(2 m) is real and positive, for m = 12 or a multiple that holds the order.
    [[nodiscard]] auto arctangent_of_constant(const El& u) -> R {
        const R turn = add(number(1), multiply(imaginary(), u));
        const R size = add(number(1), multiply(u, u));
        const std::int64_t m = std::lcm(std::max<std::int64_t>(order(), 1), 12);
        if (algebraic_number(u) && power(turn, 2 * m) == power(size, m)) {
            return real_expression(u).and_then([&](const Expr& e) {
                return evaluate_ball(Expr::product({Expr::integer(m), Expr::apply("atan", {e}), Expr::power(Expr::symbol("pi"), Expr::integer(-1))}), {}, 128);
            }).and_then([](const balls::Ball& b) { return balls::to_bigfloat(b); }).and_then([&](const balls::Bounded& b) {
                return multiply(number(rational(std::llround(b.middle.to_double()), m)), symbol("pi"));
            });
        }
        certain_ = false;
        return new_arctangent(u);
    }
    [[nodiscard]] auto new_arctangent(const El& u) -> R {
        const R below = add(number(1), multiply(u, u));
        return zip_results(real_expression(u), differential(u).and_then([&](const Differential& d) { return scaled(d, inverse(below)); })).transform([&](const auto& known) {
            const auto& [meaning, d] = known;
            certain_ = certain_ && !any_generator(u, [](const Generator& g) { return g.shown.kind == GeneratorKind::function || g.shown.kind == GeneratorKind::step; });
            return variable(append({.kind = GeneratorKind::arctangent, .meaning = Expr::apply("atan", {meaning}), .argument = u}, d.empty(), false, d));
        });
    }
    [[nodiscard]] auto arctangent_of(const El& u) -> R {
        // atan(1/v) = sign(v) pi/2 - atan(v)
        for (const auto& [known, value] : std::vector(arctangents_)) {
            for (const std::int64_t k : {1, -1}) {
                if (multiply(u, multiply(known, number(k))) == number(1)) {
                    return sign(u).and_then([&](int s) { return subtract(multiply(number(rational(s, 2)), symbol("pi")), multiply(number(k), value)); });
                }
            }
        }
        std::vector<std::pair<El, Differential>> candidates;
        Result<void> collected;
        for (std::size_t i = 0; i < generators_.size(); ++i) {
            const Generator& g = generator(i);
            if (g.d.empty() || !(g.shown.kind == GeneratorKind::arctangent || g.shown.circular)) {
                continue;
            }
            const R value = g.shown.circular ? multiply(g.shown.argument, negative(imaginary())) : R{variable(i)};
            collected = collected.and_then([&] { return value; }).and_then([&](const El& v) {
                return differential(v).transform([&](const Differential& d) {
                    if (!d.empty()) {
                        candidates.emplace_back(v, d);
                    }
                });
            });
        }
        const R below = add(number(1), multiply(u, u));
        return collected.and_then([&] { return differential(u); }).and_then([&](const Differential& d) { return scaled(d, inverse(below)); }).and_then([&](const Differential& target) {
            return relation(candidates | std::views::values | std::ranges::to<std::vector>(), target);
        }).and_then([&](const std::optional<std::vector<BigRational>>& r) -> R {
            if (!r) {
                return new_arctangent(u);
            }
            const R sum = std::ranges::fold_left(std::views::zip(candidates, *r), R{El{}}, [&](const R& so_far, const auto& pair) {
                return add(so_far, multiply(number(std::get<1>(pair)), std::get<0>(pair).first));
            });
            return add(sum, step_between(u, sum));
        });
    }
    // atan(u) - sum, which is constant on every interval without a pole of u. On an interval given it is a multiple of pi/24 that one
    // value tells.
    [[nodiscard]] auto step_between(const El& u, const R& sum) -> R {
        return zip_results(real_expression(u), sum.and_then([&](const El& s) { return real_expression(s); })).and_then([&](const auto& known) -> R {
            const Expr gap = Expr::sum({Expr::apply("atan", {std::get<0>(known)}), Expr::product({Expr::integer(-1), std::get<1>(known)})});
            if (interval_.get()) {
                const SymbolInterval& range = *interval_.get();
                const Expr pole = Expr::power(std::get<0>(known), Expr::integer(-1));
                const RationalPoint middle{{range.symbol, range.lower.add(range.upper).multiply(rational(1, 2))}};
                const auto turns = evaluate_ball(Expr::product({Expr::integer(24), gap, Expr::power(Expr::symbol("pi"), Expr::integer(-1))}), middle, 256).and_then(balls::to_bigfloat);
                const double near = turns.transform([](const balls::Bounded& b) { return b.middle.to_double(); }).value_or(std::numeric_limits<double>::quiet_NaN());
                if (continuous_on_interval(std::get<0>(known), range) && std::abs(near - std::round(near)) < 1e-30) {
                    std::ignore = pole;
                    return multiply(number(rational(std::llround(near), 24)), symbol("pi"));
                }
            }
            certain_ = false;
            return variable(append({.kind = GeneratorKind::step, .meaning = gap, .argument = u}, true, false, {}));
        });
    }

    // --- sampling an interval ------------------------------------------------------------------------------

    // The sign of e on the whole open interval, 0 when that is not proved. The interval is cut into pieces on which a ball for e, or
    // for its slope together with a value at an end, tells it.
    [[nodiscard]] static auto sign_on_interval(const Expr& e, const SymbolInterval& range) -> Result<int> {
        const auto at = [&](const BigRational& x) { return evaluate_ball(e, {{range.symbol, x}}, 128); };
        const auto known = [](const Result<balls::Ball>& b) { return b.transform([](const balls::Ball& x) { return !x.has_sign() || x.exact_zero() ? 0 : x.negative() ? -1 : 1; }).value_or(0); };
        const int middle = known(at(range.lower.add(range.upper).multiply(rational(1, 2))));
        if (middle == 0) {
            return 0;
        }
        struct Piece {
            BigRational lower;
            BigRational upper;
        };
        std::vector<Piece> open{{range.lower, range.upper}};
        for (int budget = 2000; !open.empty(); --budget) {
            const Piece piece = open.back();
            open.pop_back();
            const auto over = evaluate_over(e, range.symbol, piece.lower, piece.upper, 128);
            if (const int s = known(over); s != 0) {
                // A piece of the other sign shows that the sign is not constant. Leaving it out would not be wrong, since the
                // function is continuous and a piece between the two straddles 0 and bisects to the budget, which returns 0; but it is faster to stop here.
                if (s != middle) {
                    return 0;
                }
                continue;
            }
            // Where e is monotone it has the sign of the end at which it is smallest in size, and may be 0 at that end.
            const int slope = known(differentiate(e, range.symbol).and_then([&](const Expr& d) { return evaluate_over(d, range.symbol, piece.lower, piece.upper, 128); }));
            if (slope != 0) {
                const auto end = at(slope == middle ? piece.lower : piece.upper);
                if (known(end) == middle || end.transform([](const balls::Ball& b) { return b.exact_zero(); }).value_or(false)) {
                    continue;
                }
            }
            if (budget <= 0) {
                return 0;
            }
            const BigRational cut = piece.lower.add(piece.upper).multiply(rational(1, 2));
            open.push_back({piece.lower, cut});
            open.push_back({cut, piece.upper});
        }
        return middle;
    }
    [[nodiscard]] static auto continuous_on_interval(const Expr& e, const SymbolInterval& range) -> bool {
        std::vector<std::pair<BigRational, BigRational>> open{{range.lower, range.upper}};
        for (int budget = 2000; !open.empty(); --budget) {
            const auto [lower, upper] = open.back();
            open.pop_back();
            if (evaluate_over(e, range.symbol, lower, upper, 128)) {
                continue;  // a ball holds all values: no pole
            }
            if (budget <= 0) {
                return false;
            }
            const BigRational cut = lower.add(upper).multiply(rational(1, 2));
            open.emplace_back(lower, cut);
            open.emplace_back(cut, upper);
        }
        return true;
    }

    // --- expressions of elements -----------------------------------------------------------------------------

public:
    [[nodiscard]] auto parts(const El& e) const -> Result<std::pair<Expr, Expr>> { return tower_parts(e, [&](const std::string& name) -> const TowerGenerator& { return generator(index_of(name)).shown; }); }

    // Shared with tower_expression, which has only the generators.
    [[nodiscard]] static auto tower_parts(const El& e, const auto& generator_named) -> Result<std::pair<Expr, Expr>> {
        const auto unreal = [&](const MvPoly& p) { return std::ranges::any_of(p.variables(), [&](const std::string& name) { return !generator_named(name).real; }); };
        if (unreal(e.num) || unreal(e.den)) {
            return refuse();
        }
        // Numbers of more than 64 bits cannot be drawn together.
        const auto tidied = [](const Expr& x) { return simplify(x).value_or(x); };
        // cos and sin of angles counted from the middle power of the denominator, where a real denominator is real.
        std::map<std::string, std::int64_t> twice;  // the sum of the least and the greatest power there
        for (const std::string& name : e.den.variables()) {
            if (generator_named(name).circular) {
                const auto powers = e.den.terms() | std::views::transform([&](const MvTerm& t) { return static_cast<std::int64_t>(t.mon.degree_in(name)); });
                twice[name] = std::ranges::min(powers) + std::ranges::max(powers);
            }
        }
        const auto polynomial = [&](const MvPoly& p) {
            std::array<std::vector<Expr>, 2> sums;
            for (const MvTerm& t : p.terms()) {
                std::vector<Expr> factors{rational_expression(t.coeff)};
                std::map<std::string, std::int64_t> halves;  // of the angle of each circular generator
                for (const auto& [name, middle] : twice) {
                    halves[name] = -middle;
                }
                std::size_t turns = 0;  // powers of i
                for (const auto& [name, k] : t.mon.powers) {
                    const TowerGenerator& g = generator_named(name);
                    const auto count = static_cast<std::int64_t>(k);
                    if (g.kind == GeneratorKind::unit) {
                        turns += k;
                    } else if (g.circular) {
                        halves[name] += 2 * count;
                    } else {
                        factors.push_back(k == 1 ? g.meaning : Expr::power(g.meaning, Expr::integer(count)));
                    }
                }
                std::erase_if(halves, [](const auto& entry) { return entry.second == 0; });
                // The first angle counts positive, so that cos(-a) and sin(-a) are written by cos(a) and sin(a).
                const std::int64_t direction = halves.empty() || halves.begin()->second > 0 ? 1 : -1;
                std::vector<Expr> angles;
                for (const auto& [name, half] : halves) {
                    angles.push_back(Expr::product({Expr::rational(direction * half, 2).value_or(Expr::integer(0)), generator_named(name).meaning}));
                }
                // c i^turns (cos a + i sin a)
                const Expr angle = Expr::sum(angles);
                const auto put = [&](std::size_t turn, const std::optional<Expr>& function) {
                    std::vector<Expr> all = factors;
                    if (turn % 4 >= 2) {
                        all.push_back(Expr::integer(-1));
                    }
                    if (function) {
                        all.push_back(*function);
                    }
                    sums.at(turn % 2).push_back(Expr::product(std::move(all)));
                };
                put(turns, angles.empty() ? std::nullopt : std::optional{Expr::apply("cos", {angle})});
                if (!angles.empty()) {
                    put(turns + (direction > 0 ? 1 : 3), Expr::apply("sin", {angle}));
                }
            }
            const auto sum = [&](std::vector<Expr>& v) { return tidied(v.empty() ? Expr::integer(0) : Expr::sum(std::move(v))); };
            return std::pair{sum(sums.front()), sum(sums.back())};
        };
        const auto [a, b] = polynomial(e.num);
        const auto [c, d] = polynomial(e.den);
        const auto times = [](const Expr& x, const Expr& y) { return Expr::product({x, y}); };
        if (d == Expr::integer(0)) {
            const Expr below = Expr::power(c, Expr::integer(-1));
            return std::pair{tidied(times(a, below)), tidied(times(b, below))};
        }
        const Expr below = Expr::power(Expr::sum({times(c, c), times(d, d)}), Expr::integer(-1));
        return std::pair{tidied(times(Expr::sum({times(a, c), times(b, d)}), below)), tidied(times(Expr::sum({times(b, c), Expr::product({Expr::integer(-1), a, d})}), below))};
    }

private:
    // For an element that is real: its imaginary part is 0 and is left out.
    [[nodiscard]] auto real_expression(const El& e) const -> Result<Expr> {
        return parts(e).transform([](const std::pair<Expr, Expr>& p) { return p.first; });
    }

    // --- reading -------------------------------------------------------------------------------------------

    [[nodiscard]] auto read_node(const Expr& e) -> R {
        return std::visit(
            [&]<typename T>(const T& n) -> R {
                if constexpr (std::is_same_v<T, ConstantNode>) {
                    return read_constant(n);
                } else if constexpr (std::is_same_v<T, SymbolNode>) {
                    return n.name == "e" ? exponential(number(1), false) : R{symbol(n.name)};
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    return try_fold(n.terms, El{}, [&](const El& sum, const Expr& t) { return add(sum, read(t)); });
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    return try_fold(n.factors, number(1), [&](const El& p, const Expr& f) { return multiply(p, read(f)); });
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    return read_power(n, e);
                } else {
                    return read_call(n, e);
                }
            },
            e.node().value);
    }
    [[nodiscard]] static auto read_constant(const ConstantNode& c) -> R {
        return std::visit(
            []<typename V>(const V& v) -> R {
                if constexpr (std::is_same_v<V, std::int64_t>) {
                    return number(v);
                } else if constexpr (std::is_same_v<V, double>) {
                    return refuse();  // nothing can be proved about a rounded number
                } else {
                    return BigRational::make(BigInt::from_i64(v.first), BigInt::from_i64(v.second)).transform([](const BigRational& q) { return number(q); });
                }
            },
            c.value);
    }
    [[nodiscard]] auto read_power(const PowerNode& n, const Expr& e) -> R {
        return zip_results(read(n.base), read(n.exponent)).and_then([&](const auto& both) -> R {
            const auto& [base, exponent] = both;
            if (const auto q = rational_of(exponent)) {
                if (q->is_integer()) {
                    return whole_power(base, *q, e);
                }
                if (!real(base) || (!written(*q) && negative_constant(base))) {
                    return formal("^", {base, exponent}, e);
                }
                return written(*q) ? principal_power(base, *q) : unknown_function("^", {base, exponent});
            }
            const auto b = rational_of(base);
            if (b && b->sign() <= 0) {
                return real(exponent) ? unknown_function("^", {base, exponent}) : formal("^", {base, exponent}, e);  // (-1)^n for a whole n
            }
            if (!real(base) || negative_constant(base)) {
                return formal("^", {base, exponent}, e);
            }
            return multiply(exponent, logarithm(base)).and_then([&](const El& v) { return exponential_of(v, e); });
        });
    }
    // Whether powers with this exponent are written by roots.
    [[nodiscard]] static auto written(const BigRational& q) -> bool { return small(q.numerator()) && small(q.denominator()); }
    // Large powers of sums are not multiplied out: they are values of a function that is not known.
    [[nodiscard]] auto whole_power(const El& base, const BigRational& exponent, const Expr& e) -> R {
        const auto n = exponent.numerator().to_i64();
        if (base.is_zero()) {
            return exponent.sign() > 0 ? R{El{}} : make_error<El>(exponent.sign() == 0 ? MathError::undefined_value : MathError::division_by_zero);
        }
        if (!n) {
            return refuse();
        }
        const std::size_t terms = std::max(base.num.terms().size(), base.den.terms().size());
        // (8/7)^2000000 is not written out either.
        const auto bits = [](const BigRational& c) { return std::max(c.numerator().bit_length(), c.denominator().bit_length()) - 1; };
        if (terms <= 1 && static_cast<double>(bits(base.num.leading_coeff())) * std::abs(static_cast<double>(*n)) > kMaxPowerBits) {
            return large_power(base, *n, e);
        }
        double expected = 1.0;  // the monomials of degree |n| in that many terms
        for (std::size_t i = 1; i < terms && expected <= kMaxExpanded; ++i) {
            expected *= (std::abs(static_cast<double>(*n)) + static_cast<double>(i)) / static_cast<double>(i);
        }
        return expected <= kMaxExpanded || std::abs(*n) <= 9 ? power(base, *n) : large_power(base, *n, e);
    }
    // The large powers of one base are powers of one generator, base^g for the greatest common divisor g of the exponents.
    [[nodiscard]] auto large_power(const El& base, std::int64_t n, const Expr& e) -> R {
        if (!real(base)) {
            return formal("^", {base, number(n)}, e);
        }
        certain_ = false;
        auto it = std::ranges::find(large_powers_, base, &LargePower::base);
        if (it == large_powers_.end()) {
            const auto own = std::abs(n) / scale(generators_.size());
            const auto meaning = real_expression(base).transform([&](const Expr& b) { return Expr::power(b, Expr::integer(own)); });
            if (!meaning) {
                return meaning.transform([](const Expr&) { return El{}; });
            }
            large_powers_.push_back({base, append({.kind = GeneratorKind::function, .meaning = meaning.value_or(e)}, true, false, {}), own});
            it = std::ranges::prev(large_powers_.end());
        }
        const std::int64_t shared = std::gcd(it->exponent, n);
        return shared == it->exponent ? power(variable(it->generator), n / it->exponent) : R{refine(it->generator, it->exponent / shared)};
    }
    [[nodiscard]] auto unknown_function(const std::string& name, const Dense& arguments) -> R {
        certain_ = false;
        const auto it = std::ranges::find_if(functions_, [&](const auto& f) { return std::get<0>(f) == name && std::get<1>(f) == arguments; });
        if (it != functions_.end()) {
            return variable(std::get<2>(*it));
        }
        return try_transform(arguments, [&](const El& a) { return real_expression(a); }).transform([&](std::vector<Expr> args) {
            const Expr meaning = name == "^" ? Expr::power(args.front(), args.back()) : Expr::apply(name, std::move(args));
            const std::size_t i = append({.kind = GeneratorKind::function, .meaning = meaning}, true, false, {});
            functions_.emplace_back(name, arguments, i);
            return variable(i);
        });
    }

    struct Circle {
        R sin;
        R cos;
    };
    // (E - 1/E) / (2 i) and (E + 1/E) / 2 with E = exp(i u); without the i the hyperbolic pair.
    [[nodiscard]] auto circle(const El& u, bool circular) -> Circle {
        const R v = circular ? multiply(imaginary(), u) : R{u};
        const R e = real(u) ? exponential(v, circular) : v.and_then([&](const El& w) { return exponential_of(w, unreal_meaning()); });
        const R inverted = inverse(e);
        const R half = number(rational(1, 2));
        const R difference = multiply(half, subtract(e, inverted));
        return {.sin = circular ? multiply(difference, negative(imaginary())) : difference, .cos = multiply(half, add(e, inverted))};
    }
    [[nodiscard]] auto arcsine(const R& u) -> R {
        if (u == number(1) || u == number(-1)) {
            return multiply(multiply(number(rational(1, 2)), u), symbol("pi"));
        }
        return arctangent(divide(u, positive_power(subtract(number(1), multiply(u, u)), rational(1, 2))));
    }
    [[nodiscard]] auto area_sine(const R& u) -> R { return logarithm(add(u, positive_power(add(multiply(u, u), number(1)), rational(1, 2)))); }
    [[nodiscard]] auto area_cosine(const R& u) -> R { return logarithm(add(u, positive_power(subtract(multiply(u, u), number(1)), rational(1, 2)))); }
    [[nodiscard]] auto area_tangent(const R& u) -> R { return multiply(number(rational(1, 2)), logarithm(divide(add(number(1), u), subtract(number(1), u)))); }

    // For an exponential that stands in no expression by itself.
    [[nodiscard]] static auto unreal_meaning() -> Expr { return Expr::apply("exp", {Expr::symbol("?")}); }
    [[nodiscard]] auto read_call(const FunctionNode& n, const Expr& e) -> R {
        return try_transform(n.args, [&](const Expr& a) { return read(a); }).and_then([&](const Dense& args) -> R {
            using Function = std::function<R(Reader&, const El&)>;
            const auto quarter = [](Reader& r) { return r.multiply(number(rational(1, 2)), r.symbol("pi")); };
            static const std::map<std::string, Function, std::less<>> known{
                {"exp", [](Reader& r, const El& u) { return r.exponential_of(u, unreal_meaning()); }},
                {"ln", [](Reader& r, const El& u) { return r.principal_logarithm(u); }},
                {"log", [](Reader& r, const El& u) { return r.principal_logarithm(u); }},
                {"log2", [](Reader& r, const El& u) { return r.divide(r.principal_logarithm(u), r.logarithm(number(2))); }},
                {"log10", [](Reader& r, const El& u) { return r.divide(r.principal_logarithm(u), r.logarithm(number(10))); }},
                {"sqrt", [](Reader& r, const El& u) { return r.principal_power(u, rational(1, 2)); }},
                {"abs", [](Reader& r, const El& u) { return r.absolute(u); }},
                {"sign", [](Reader& r, const El& u) { return u.is_zero() ? R{El{}} : r.divide(u, r.absolute(u)); }},
                {"sin", [](Reader& r, const El& u) { return r.circle(u, true).sin; }},
                {"cos", [](Reader& r, const El& u) { return r.circle(u, true).cos; }},
                {"tan", [](Reader& r, const El& u) { const Circle c = r.circle(u, true); return r.divide(c.sin, c.cos); }},
                {"cot", [](Reader& r, const El& u) { const Circle c = r.circle(u, true); return r.divide(c.cos, c.sin); }},
                {"sec", [](Reader& r, const El& u) { return r.inverse(r.circle(u, true).cos); }},
                {"csc", [](Reader& r, const El& u) { return r.inverse(r.circle(u, true).sin); }},
                {"sinh", [](Reader& r, const El& u) { return r.circle(u, false).sin; }},
                {"cosh", [](Reader& r, const El& u) { return r.circle(u, false).cos; }},
                {"tanh", [](Reader& r, const El& u) { const Circle c = r.circle(u, false); return r.divide(c.sin, c.cos); }},
                {"coth", [](Reader& r, const El& u) { const Circle c = r.circle(u, false); return r.divide(c.cos, c.sin); }},
                {"sech", [](Reader& r, const El& u) { return r.inverse(r.circle(u, false).cos); }},
                {"csch", [](Reader& r, const El& u) { return r.inverse(r.circle(u, false).sin); }},
                {"atan", [](Reader& r, const El& u) { return r.arctangent(u); }},
                {"acot", [=](Reader& r, const El& u) { return r.subtract(quarter(r), r.arctangent(u)); }},
                {"asin", [](Reader& r, const El& u) { return r.arcsine(u); }},
                {"acos", [=](Reader& r, const El& u) { return r.subtract(quarter(r), r.arcsine(u)); }},
                {"acsc", [](Reader& r, const El& u) { return r.arcsine(r.inverse(u)); }},
                {"asec", [=](Reader& r, const El& u) { return r.subtract(quarter(r), r.arcsine(r.inverse(u))); }},
                {"asinh", [](Reader& r, const El& u) { return r.area_sine(u); }},
                {"acosh", [](Reader& r, const El& u) { return r.area_cosine(u); }},
                {"atanh", [](Reader& r, const El& u) { return r.area_tangent(u); }},
                {"acsch", [](Reader& r, const El& u) { return r.area_sine(r.inverse(u)); }},
                {"asech", [](Reader& r, const El& u) { return r.area_cosine(r.inverse(u)); }},
                {"acoth", [](Reader& r, const El& u) { return r.area_tangent(r.inverse(u)); }},
            };
            const auto f = known.find(n.name);
            // Those that are written by exponentials take any number.
            static const std::set<std::string, std::less<>> entire{"exp", "sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch"};
            const bool all_real = std::ranges::all_of(args, [&](const El& a) { return real(a); });
            if (f == known.end() || args.size() != 1) {
                return all_real ? unknown_function(n.name, args) : formal(n.name, args, e);
            }
            if (!all_real && !entire.contains(n.name)) {
                return formal(n.name, args, e);
            }
            const El& u = args.front();
            const R value = f->second(*this, u);
            // asin(2) and the like are numbers, but 0, 1 and -1 can be poles.
            const bool outside = value == std::unexpected(MathError::domain_error) && free_of_symbols(u) && !u.is_zero() && !(u == number(1)) && !(u == number(-1));
            return outside ? formal(n.name, args, e) : value;
        });
    }

    std::vector<Generator> generators_;
    std::reference_wrapper<const std::vector<bool>> signs_;
    std::reference_wrapper<const std::optional<SymbolInterval>> interval_;
    std::reference_wrapper<std::map<std::size_t, std::int64_t>> scales_;
    std::vector<std::pair<El, int>> known_signs_;  // asked for, or told by a logarithm or a root
    std::size_t questions_ = 0;
    std::vector<std::pair<El, El>> arctangents_;
    std::vector<std::tuple<std::string, Dense, std::size_t>> functions_;
    std::vector<LargePower> large_powers_;
    std::unordered_multimap<std::size_t, std::pair<Expr, R>> known_;
    std::map<std::string, std::size_t> symbols_;
    std::string pi_;
    std::size_t visits_ = 0;
    std::size_t work_ = 0;
    std::size_t limit_ = kMaxWork;
    bool rescaled_ = false;
    bool certain_ = true;
};

}  // namespace

auto read_tower(std::span<const Expr> expressions, const std::vector<bool>& signs, const std::optional<SymbolInterval>& interval) -> Result<TowerReading> {
    std::map<std::size_t, std::int64_t> scales;
    for (int restart = 0; restart < kMaxRestarts; ++restart) {
        Reader reader(signs, interval, scales);
        const auto elements = try_transform(expressions, [&](const Expr& e) { return reader.read(e); });
        if (!reader.rescaled()) {
            if (elements == std::unexpected(MathError::domain_error) && reader.asked() > 0) {
                return TowerReading{.generators = reader.generators(), .signs_asked = reader.asked(), .possible = false};
            }
            return elements.transform([&](const std::vector<El>& all) {
                return TowerReading{.generators = reader.generators(), .elements = all, .signs_asked = reader.asked(), .independent = reader.independent()};
            });
        }
    }
    return refuse();
}

auto tower_expression(const TowerReading& reading, const TowerElement& e) -> Result<std::pair<Expr, Expr>> {
    const auto known = [&](const MvPoly& p) {
        return std::ranges::all_of(p.variables(), [&](const std::string& name) { return std::ranges::contains(reading.generators, name, &TowerGenerator::name); });
    };
    if (!known(e.num) || !known(e.den) || e.den.is_zero()) {
        return make_error<std::pair<Expr, Expr>>(MathError::domain_error);
    }
    return Reader::tower_parts(e, [&](const std::string& name) -> const TowerGenerator& { return *std::ranges::find(reading.generators, name, &TowerGenerator::name); });
}

}  // namespace nimblecas
