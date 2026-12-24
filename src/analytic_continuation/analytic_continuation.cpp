// The implementation of nimblecas.analytic_continuation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.analytic_continuation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigresultant;
import nimblecas.expr_operators;
import nimblecas.complex_expressions;
import nimblecas.contour_integrals;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using Values = std::vector<C>;
using std::numbers::pi;

constexpr int kMostSteps = 200'000;
constexpr double kFirstStep = 1.0 / 32;
constexpr double kLeastStep = 1e-13;
constexpr double kResolution = kFirstStep / 1024;  // of a piece: crossings are told apart down to here

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto inverse(const Expr& e) -> Expr { return Expr::power(e, num(-1)); }
auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// --- Continuation of expressions -------------------------------------------------------------

// Functions that only the rewritten expressions have. The first two come to their cut from below.
const std::string kLogBelow = "logarithm from below";
const std::string kRootBelow = "root from below";
// a + b for a^2 - b^2 = 1.
const std::string kSum = "sum";

// The inverse functions by logarithms and roots, with the principal values of eval_complex.
auto by_logarithms(const std::string& name, const Expr& u) -> std::optional<Expr> {
    const Expr i = Expr::symbol("i");
    const Expr half = inverse(num(2));
    const auto ln = [](const Expr& a) { return Expr::apply("ln", {a}); };
    const auto root = [](const Expr& a) { return Expr::apply("sqrt", {a}); };
    const auto sum = [](const Expr& a, const Expr& b) { return Expr::apply(kSum, {a, b}); };
    const auto asin = [&](const Expr& a) { return -i * ln(sum(Expr::apply(kRootBelow, {num(1) - a}) * root(num(1) + a), i * a)); };
    const auto atanh = [&](const Expr& a) { return half * (ln(num(1) + a) - Expr::apply(kLogBelow, {num(1) - a})); };
    if (name == "asin") {
        return asin(u);
    }
    if (name == "acos") {
        return Expr::symbol("pi") * half - asin(u);
    }
    if (name == "atan") {
        return -i * atanh(i * u);
    }
    if (name == "asinh") {
        return -i * asin(i * u);
    }
    if (name == "acosh") {
        return ln(sum(u, root(u - num(1)) * root(u + num(1))));
    }
    return name == "atanh" ? std::optional{atanh(u)} : std::nullopt;
}
auto rewritten(const Expr& e) -> Expr {
    const auto each = [](const std::vector<Expr>& items) { return items | std::views::transform(rewritten) | std::ranges::to<std::vector<Expr>>(); };
    return std::visit(
        [&]<class T>(const T& node) -> Expr {
            if constexpr (std::same_as<T, AddNode>) {
                return Expr::sum(each(node.terms));
            } else if constexpr (std::same_as<T, MulNode>) {
                return Expr::product(each(node.factors));
            } else if constexpr (std::same_as<T, PowerNode>) {
                return Expr::power(rewritten(node.base), rewritten(node.exponent));
            } else if constexpr (std::same_as<T, FunctionNode>) {
                const auto args = each(node.args);
                const auto plain = args.size() == 1 ? by_logarithms(node.name, args.front()) : std::nullopt;
                return plain ? *plain : Expr::apply(node.name, args);
            } else {
                return e;
            }
        },
        e.node().value);
}

// The logarithms at a point, chosen next to those of the point before.
class Follower {
public:
    Follower(const Expr& f, std::string_view z) : f_(rewritten(f)), z_(z) {}

    struct State {
        C value;
        Values logs;
        std::vector<int> sheets;
    };
    // With no logs before: principal values.
    [[nodiscard]] auto at(C point, const std::optional<Values>& before) const -> Result<State> {
        Walk walk{.point = point, .before = before, .now = {}};
        return value(f_, walk).and_then([&](C v) -> Result<State> {
            return finite(v) ? Result<State>{State{v, std::move(walk.now.logs), std::move(walk.now.sheets)}} : make_error<State>(MathError::domain_error);
        });
    }

private:
    struct Walk {
        C point;
        const std::optional<Values>& before;
        State now;
    };

    [[nodiscard]] static auto logarithm(C u, Walk& walk, double side = 0.0) -> Result<C> {
        if (u == 0.0 || !finite(u)) {
            return make_error<C>(MathError::domain_error);
        }
        const C principal = std::log(u.imag() == 0.0 ? C{u.real(), side} : u);
        const std::size_t k = walk.now.logs.size();
        const int turns = walk.before ? static_cast<int>(std::lround((walk.before->at(k).imag() - principal.imag()) / (2 * pi))) : 0;
        const C chosen{principal.real(), principal.imag() + 2 * pi * turns};
        walk.now.logs.push_back(chosen);
        walk.now.sheets.push_back(turns);
        return chosen;
    }

    [[nodiscard]] auto value(const Expr& e, Walk& walk) const -> Result<C> {
        const auto constant = [&](const Expr& c) { return eval_complex(c, {}); };
        const auto folded = [&](const std::vector<Expr>& parts, C start, auto step) {
            return try_fold(parts, start, [&](C sum, const Expr& part) { return value(part, walk).transform([&](C v) { return step(sum, v); }); });
        };
        return std::visit(
            [&]<class T>(const T& node) -> Result<C> {
                if constexpr (std::same_as<T, SymbolNode>) {
                    return node.name == z_ ? Result<C>{walk.point} : constant(e);
                } else if constexpr (std::same_as<T, ConstantNode>) {
                    return constant(e);
                } else if constexpr (std::same_as<T, AddNode>) {
                    return folded(node.terms, 0.0, std::plus{});
                } else if constexpr (std::same_as<T, MulNode>) {
                    return folded(node.factors, 1.0, std::multiplies{});
                } else if constexpr (std::same_as<T, PowerNode>) {
                    if (node.base == Expr::symbol("e")) {
                        return value(node.exponent, walk).transform([](C v) { return std::exp(v); });
                    }
                    if (!free_of(node.exponent, Expr::symbol(z_))) {
                        return make_error<C>(MathError::not_implemented);
                    }
                    return zip_results(value(node.base, walk), constant(node.exponent)).and_then([&](const auto& parts) -> Result<C> {
                        const auto& [b, c] = parts;
                        if (c.imag() == 0.0 && c.real() == std::floor(c.real()) && std::abs(c.real()) < 1000.0) {
                            return b == 0.0 && c.real() <= 0.0 ? make_error<C>(MathError::domain_error) : Result<C>{std::pow(b, static_cast<int>(c.real()))};
                        }
                        return logarithm(b, walk).transform([&](C l) { return std::exp(c * l); });
                    });
                } else {
                    if (node.name == kSum) {
                        return zip_results(value(node.args.front(), walk), value(node.args.back(), walk)).transform([](const auto& parts) {
                            const auto& [a, b] = parts;
                            return std::abs(a + b) < std::abs(a - b) ? 1.0 / (a - b) : a + b;
                        });
                    }
                    static const std::set<std::string, std::less<>> not_analytic{"abs", "conj", "re", "im", "arg"};
                    if (node.args.size() != 1 || not_analytic.contains(node.name)) {
                        return make_error<C>(MathError::not_implemented);
                    }
                    return value(node.args.front(), walk).and_then([&](C a) -> Result<C> {
                        if (node.name == "ln" || node.name == "log") {
                            return logarithm(a, walk);
                        }
                        if (node.name == kLogBelow) {
                            return logarithm(a, walk, -0.0);
                        }
                        if (node.name == "sqrt" || node.name == kRootBelow) {
                            return logarithm(a, walk, node.name == "sqrt" ? 0.0 : -0.0).transform([](C l) { return std::exp(l / 2.0); });
                        }
                        return eval_complex(Expr::apply(node.name, {Expr::symbol("t")}), {{"t", a}});
                    });
                }
            },
            e.node().value);
    }

    Expr f_;
    std::string z_;
};

auto near(const Values& a, const Values& b, double limit) -> bool {
    return std::ranges::all_of(std::views::zip(a, b), [&](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) < limit; });
}

// Whether no logarithm comes to its cut between two states that are near each other: its argument moves by less
// than it is away, also when it bends as much as the logarithm moves.
auto clear_of_cuts(const Follower::State& a, const Follower::State& b) -> bool {
    return std::ranges::all_of(std::views::zip(a.logs, b.logs), [](const auto& p) {
        const auto& [u, v] = p;
        return pi - std::max(std::abs(u.imag()), std::abs(v.imag())) > 2.0 * std::abs(u.imag() - v.imag()) + std::norm(u - v);
    });
}

// Follows f, or its principal value, and calls `seen(piece, s0, state0, s1)` for each step taken.
enum class Branch : std::uint8_t { continued, principal };
template <class Seen>
auto followed(const Follower& f, const Contour& path, Branch branch, Seen seen) -> Result<std::pair<Follower::State, Follower::State>> {
    using State = Follower::State;
    using Ends = std::pair<State, State>;
    return f.at(path.pieces().front().at(0.0), std::nullopt).and_then([&](const auto& begin) -> Result<Ends> {
        State now = begin;
        // A step moves the value by at most half of the largest one so far, which no step over a pole does.
        double largest = std::max(1.0, std::abs(begin.value));
        int steps = 0;
        return try_for_each(path.pieces(), [&](const Contour::Piece& piece) -> Result<void> {
            double s = 0.0;
            // A step in the angle of an arc is as large as one of a line.
            const double most = kFirstStep / std::max(1.0, std::abs(piece.sweep));
            double step = most;
            return try_repeat([&] { return s < 1.0; }, [&]() -> Result<void> {
                const double end = std::min(1.0, s + step);
                const double middle = std::midpoint(s, end);
                // Two half steps have to find the same sheets as the whole one.
                const auto half = f.at(piece.at(middle), now.logs);
                const auto two = half.and_then([&](const State& h) { return f.at(piece.at(end), h.logs); });
                const auto one = f.at(piece.at(end), now.logs);
                // The principal value jumps at every cut, so each step near one is made short.
                const bool alone = branch == Branch::continued || step <= kResolution || (half && two && clear_of_cuts(now, *half) && clear_of_cuts(*half, *two));
                const bool good = alone && half && two && one && one->sheets == two->sheets && near(half->logs, now.logs, 0.3) && near(two->logs, half->logs, 0.3) &&
                                  std::abs(half->value - now.value) <= largest / 2 && std::abs(two->value - half->value) <= largest / 2;
                if (++steps > kMostSteps) {
                    return make_error<void>(MathError::not_converged);
                }
                if (good) {
                    seen(piece, s, now, end);
                    now = branch == Branch::continued ? *two : f.at(piece.at(end), std::nullopt).value_or(*two);
                    largest = std::max(largest, std::abs(now.value));
                    s = end;
                    step = std::min(most, 2 * step);
                } else if ((step /= 2) < kLeastStep) {
                    return make_error<void>(!two && two.error() == MathError::not_implemented ? MathError::not_implemented : MathError::domain_error);
                }
                return {};
            });
        }).and_then([&]() -> Result<Ends> { return Ends{begin, now}; });
    });
}

// --- Algebraic functions ----------------------------------------------------------------------

// p as the coefficients of w^0, w^1, ..., which are polynomials in z.
using Curve = std::vector<BigRationalPoly>;

auto constant_value(const Expr& e) -> std::optional<BigRational> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(c->get().value)) {
        return BigRational::from_int(n->get());
    }
    if (const auto f = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        const auto r = BigRational::make(BigInt::from_i64(f->get().first), BigInt::from_i64(f->get().second));
        return r ? std::optional{*r} : std::nullopt;
    }
    return std::nullopt;
}

auto curve_of(const Expr& p, std::string_view z, std::string_view w) -> Result<Curve> {
    if (z == w) {
        return make_error<Curve>(MathError::domain_error);
    }
    const std::array<std::string, 2> names{std::string{w}, std::string{z}};
    return polynomial_terms(p, names).and_then([](const PolynomialTerms& terms) -> Result<Curve> {
        Curve curve;
        for (const auto& [powers, coefficient] : terms) {
            const auto c = constant_value(coefficient);
            if (!c || powers.at(0) > 8 || powers.at(1) > 12) {
                return make_error<Curve>(MathError::domain_error);
            }
            curve.resize(std::max(curve.size(), powers.at(0) + 1), BigRationalPoly::zero());
            BigRationalPoly& at = curve.at(powers.at(0));
            at = at.add(BigRationalPoly::monomial(*c, powers.at(1)));
        }
        return curve.size() < 2 ? make_error<Curve>(MathError::domain_error) : Result<Curve>{std::move(curve)};
    });
}

auto value_at(std::span<const C> coefficients, C x) -> C {
    return std::ranges::fold_left(coefficients | std::views::reverse, C{}, [&](C sum, C c) { return sum * x + c; });
}
auto numbers(const BigRationalPoly& p) -> Values {
    return p.coefficients() | std::views::transform([](const BigRational& q) { return C{q.to_double(), 0.0}; }) | std::ranges::to<Values>();
}

// All roots at once, from the given ones, by the iteration of Weierstrass; monic coefficients. Nothing
// when it does not settle.
auto refined(std::span<const C> monic, Values roots) -> std::optional<Values> {
    for (int round = 0; round < 400; ++round) {
        double change = 0.0;
        double size = 0.0;
        for (std::size_t k = 0; k < roots.size(); ++k) {
            C down{1.0, 0.0};
            for (std::size_t j = 0; j < roots.size(); ++j) {
                down *= j == k ? C{1.0, 0.0} : roots[k] - roots[j];
            }
            const C step = value_at(monic, roots[k]) / down;
            if (!finite(step)) {
                return std::nullopt;
            }
            roots[k] -= step;
            change = std::max(change, std::abs(step));
            size = std::max(size, std::abs(roots[k]));
        }
        if (change <= 1e-13 * size || change == 0.0) {
            return roots;
        }
    }
    return std::nullopt;
}
auto monic_of(Values coefficients) -> std::optional<Values> {
    const C lead = coefficients.back();
    if (lead == 0.0) {
        return std::nullopt;
    }
    std::ranges::for_each(coefficients, [&](C& c) { c /= lead; });
    return std::ranges::all_of(coefficients, finite) ? std::optional{std::move(coefficients)} : std::nullopt;
}
auto all_roots(const Values& coefficients) -> std::optional<Values> {
    return monic_of(coefficients).and_then([](const Values& monic) {
        double bound = 0.0;
        for (const auto [k, c] : std::views::enumerate(monic | std::views::reverse)) {
            bound = k == 0 ? bound : std::max(bound, std::pow(std::abs(c), 1.0 / static_cast<double>(k)));
        }
        Values start;
        for (std::size_t k = 0; k + 1 < monic.size(); ++k) {
            start.push_back(std::polar(1.1 * bound + 1e-300, 2 * pi * static_cast<double>(k) / static_cast<double>(monic.size() - 1) + 0.4));
        }
        return bound == 0.0 ? std::optional{Values(monic.size() - 1)} : refined(monic, start);
    });
}

class RootFollower {
public:
    explicit RootFollower(const Curve& curve) : coefficients_(curve | std::views::transform(numbers) | std::ranges::to<std::vector<Values>>()) {}

    [[nodiscard]] auto start(C z) const -> std::optional<Values> {
        return all_roots(at(z)).transform([](Values roots) {
            std::ranges::sort(roots, {}, [](C r) { return std::pair{r.real(), r.imag()}; });
            return roots;
        });
    }
    [[nodiscard]] auto along(const Contour& path, Values roots) const -> Result<Values> {
        int steps = 0;
        for (const Contour::Piece& piece : path.pieces()) {
            double s = 0.0;
            const double most = kFirstStep / std::max(1.0, std::abs(piece.sweep));
            double step = most;
            while (s < 1.0) {
                const double end = std::min(1.0, s + step);
                const auto half = moved(piece.at(std::midpoint(s, end)), roots);
                const auto two = half.and_then([&](const Values& h) { return moved(piece.at(end), h); });
                if (++steps > kMostSteps) {
                    return make_error<Values>(MathError::not_converged);
                }
                if (two) {
                    roots = *two;
                    s = end;
                    step = std::min(most, 2 * step);
                } else if ((step /= 2) < kLeastStep) {
                    return make_error<Values>(MathError::domain_error);
                }
            }
        }
        return roots;
    }

private:
    [[nodiscard]] auto at(C z) const -> Values {
        return coefficients_ | std::views::transform([&](const Values& c) { return value_at(c, z); }) | std::ranges::to<Values>();
    }
    // The roots at a near point, when each moves by less than a fifth of its distance from the others.
    [[nodiscard]] auto moved(C z, const Values& roots) const -> std::optional<Values> {
        const auto next = monic_of(at(z)).and_then([&](const Values& monic) { return refined(monic, roots); });
        if (!next) {
            return std::nullopt;
        }
        for (std::size_t k = 0; k < roots.size(); ++k) {
            double distance = std::numeric_limits<double>::infinity();
            for (std::size_t j = 0; j < roots.size(); ++j) {
                distance = j == k ? distance : std::min(distance, std::abs(roots[k] - roots[j]));
            }
            if (std::abs((*next)[k] - roots[k]) > distance / 5) {
                return std::nullopt;
            }
        }
        return next;
    }

    std::vector<Values> coefficients_;
};

// Where each value of `end` is in `start`; nothing when that is not one to one.
auto matched(const Values& start, const Values& end) -> std::optional<std::vector<std::size_t>> {
    std::vector<std::size_t> places;
    for (const C w : end) {
        const auto distances = start | std::views::transform([&](C v) { return std::abs(v - w); });
        places.push_back(static_cast<std::size_t>(std::ranges::min_element(distances) - distances.begin()));
    }
    auto sorted = places;
    std::ranges::sort(sorted);
    return std::ranges::adjacent_find(sorted) == sorted.end() ? std::optional{places} : std::nullopt;
}

auto permutation_along(const RootFollower& roots, const Values& start, const Contour& loop) -> Result<std::vector<std::size_t>> {
    return roots.along(loop, start).and_then([&](const Values& end) {
        const auto places = matched(start, end);
        return places ? Result<std::vector<std::size_t>>{*places} : make_error<std::vector<std::size_t>>(MathError::not_converged);
    });
}

// The discriminant by w as a polynomial in z, from its values at whole numbers.
auto discriminant_in_z(const Curve& curve) -> Result<BigRationalPoly> {
    if (curve.size() == 2) {
        return BigRationalPoly::constant(BigRational::from_int(1));
    }
    const auto degree_z = std::ranges::max(curve | std::views::transform([](const BigRationalPoly& c) { return std::max<std::int64_t>(c.degree(), 0); }));
    const auto needed = static_cast<std::size_t>(degree_z) * (2 * curve.size() - 4) + 1;
    // Newton's divided differences.
    BigRationalPoly sum;
    BigRationalPoly nodes = BigRationalPoly::constant(BigRational::from_int(1));
    std::size_t count = 0;
    return try_for_each(std::views::iota(std::int64_t{0}) | std::views::take_while([&](std::int64_t k) { return count < needed; }), [&](std::int64_t k) -> Result<void> {
        const BigRational x = BigRational::from_int(k % 2 == 0 ? k / 2 : -(k + 1) / 2);
        return try_transform(curve, [&](const BigRationalPoly& c) { return c.evaluate(x); }).and_then([&](const auto& values) -> Result<void> {
            if (values.back().is_zero()) {
                return {};
            }
            return discriminant(BigRationalPoly::from_coeffs(values)).and_then([&](const BigRational& d) {
                return zip_results(sum.evaluate(x), nodes.evaluate(x)).and_then([&](const auto& at) { return d.subtract(std::get<0>(at)).divide(std::get<1>(at)); });
            }).transform([&](const auto& next) {
                sum = sum.add(nodes.scale(next));
                nodes = nodes.multiply(BigRationalPoly::from_coeffs({x.negate(), BigRational::from_int(1)}));
                ++count;
            });
        });
    }).and_then([&]() -> Result<BigRationalPoly> { return std::move(sum); });
}

auto square_free(const BigRationalPoly& p) -> Result<BigRationalPoly> {
    return p.gcd(p.derivative()).and_then([&](const BigRationalPoly& g) { return p.divide(g); }).and_then([](const auto& parts) { return parts.quotient.monic(); });
}

auto is_identity(const std::vector<std::size_t>& p) -> bool { return std::ranges::equal(p, std::views::iota(std::size_t{0}, p.size())); }
// The number of points less the number of cycles.
auto ramification(const std::vector<std::size_t>& p) -> int {
    std::vector<bool> seen(p.size());
    int out = static_cast<int>(p.size());
    for (std::size_t k = 0; k < p.size(); ++k) {
        out -= seen[k] ? 0 : 1;
        for (std::size_t j = k; !seen[j]; j = p[j]) {
            seen[j] = true;
        }
    }
    return out;
}
auto transitive(std::span<const BranchLoop> loops, std::size_t n) -> bool {
    std::set<std::size_t> reached{0};
    for (std::size_t before = 0; before != reached.size();) {
        before = reached.size();
        for (const BranchLoop& loop : loops) {
            const auto now = std::vector<std::size_t>(std::from_range, reached);
            reached.insert_range(now | std::views::transform([&](std::size_t k) { return loop.permutation.at(k); }));
        }
    }
    return reached.size() == n;
}

}  // namespace

auto continue_along(const Expr& f, std::string_view z, const Contour& path) -> Result<Continuation> {
    return followed(Follower(f, z), path, Branch::continued, [](const auto&...) {}).transform([](const auto& ends) { return Continuation{ends.first.value, ends.second.value, ends.second.sheets}; });
}

auto cut_crossings(const Expr& f, std::string_view z, const Contour& path) -> Result<std::vector<CutCrossing>> {
    const Follower follower(f, z);
    std::vector<CutCrossing> found;
    bool too_many = false;
    const auto stays = [](const Follower::State& s) { return std::ranges::all_of(s.sheets, [](int k) { return k == 0; }); };
    const auto note = [&](const Contour::Piece& piece, double from, const Follower::State& before, double to) {
        // From principal logarithms on, the first change of a sheet is where one of them jumps.
        double low = from;
        Follower::State state = before;
        while (!too_many && !follower.at(piece.at(to), state.logs).transform(stays).value_or(true)) {
            double b = to;
            for (double middle = std::midpoint(low, b); middle > low && middle < b; middle = std::midpoint(low, b)) {
                const auto there = follower.at(piece.at(middle), state.logs);
                if (there.transform(stays).value_or(false)) {
                    low = middle;
                    state = there.value_or(state);
                } else {
                    b = middle;
                }
            }
            const auto beyond = follower.at(piece.at(b), std::nullopt);
            const C jump = beyond.value_or(state).value - state.value;
            if (std::abs(jump) > 1e-9 * (2.0 * std::abs(state.value) + std::abs(jump))) {
                found.push_back({piece.at(b), jump});
            }
            too_many = !beyond || found.size() > 10'000;
            state = beyond.value_or(state);
            low = b;
        }
    };
    return followed(follower, path, Branch::principal, note).and_then([&](const auto&) {
        return too_many ? make_error<std::vector<CutCrossing>>(MathError::not_converged) : Result<std::vector<CutCrossing>>{std::move(found)};
    });
}

auto continue_roots(const Expr& p, std::string_view z, std::string_view w, const Contour& path) -> Result<RootPaths> {
    return curve_of(p, z, w).and_then([&](const Curve& curve) -> Result<RootPaths> {
        const RootFollower roots(curve);
        const auto start = roots.start(path.pieces().front().at(0.0));
        return start ? roots.along(path, *start).transform([&](const Values& end) { return RootPaths{*start, end}; }) : make_error<RootPaths>(MathError::domain_error);
    });
}

auto root_permutation(const Expr& p, std::string_view z, std::string_view w, const Contour& loop) -> Result<std::vector<std::size_t>> {
    using Places = std::vector<std::size_t>;
    if (!loop.is_closed()) {
        return make_error<Places>(MathError::domain_error);
    }
    return continue_roots(p, z, w, loop).and_then([](const RootPaths& paths) {
        const auto places = matched(paths.start, paths.end);
        return places ? Result<Places>{*places} : make_error<Places>(MathError::not_converged);
    });
}

auto algebraic_monodromy(const Expr& p, std::string_view z, std::string_view w) -> Result<AlgebraicMonodromy> {
    return curve_of(p, z, w).and_then([](const Curve& curve) -> Result<AlgebraicMonodromy> {
        return discriminant_in_z(curve).and_then([&](const BigRationalPoly& d) {
            return d.is_zero() ? make_error<BigRationalPoly>(MathError::domain_error) : square_free(d.multiply(curve.back()));
        }).and_then([&](const auto& special) -> Result<AlgebraicMonodromy> {
            const auto points = special.degree() == 0 ? std::optional{Values{}} : all_roots(numbers(special));
            if (!points) {
                return make_error<AlgebraicMonodromy>(MathError::not_converged);
            }
            const double reach = std::ranges::fold_left(*points, 1.0, [](double most, C c) { return std::max(most, std::abs(c)); });
            // A base point outside, at an angle that no symmetric set of points prefers.
            const C base = std::polar(2.0 * reach, 0.7390851);
            const RootFollower roots(curve);
            const auto start = roots.start(base);
            if (!start) {
                return make_error<AlgebraicMonodromy>(MathError::not_converged);
            }
            AlgebraicMonodromy out{.base = base, .values = *start, .branch_points = {}, .at_infinity = {}, .connected = false, .genus = std::nullopt};
            auto ordered = *points;
            std::ranges::sort(ordered, {}, [&](C c) { return std::arg((c - base) / -base); });
            for (const C c : ordered) {
                double nearest = std::abs(c - base);
                for (const C other : *points) {
                    nearest = other == c ? nearest : std::min(nearest, std::abs(other - c));
                }
                if (nearest < 1e-9 * reach) {
                    return make_error<AlgebraicMonodromy>(MathError::not_converged);
                }
                const double radius = nearest / 3;
                const C entry = c + (base - c) * (radius / std::abs(base - c));
                const auto loop = Contour::line(base, entry).and_then([&](const Contour& in) {
                    return Contour::arc(c, radius, std::arg(base - c), 2 * pi).and_then([&](const Contour& round) { return in.then(round); }).and_then([&](const Contour& so_far) {
                        return so_far.then(in.reversed());
                    });
                });
                const auto permutation = loop.and_then([&](const Contour& l) { return permutation_along(roots, *start, l); });
                if (!permutation) {
                    return make_error<AlgebraicMonodromy>(MathError::not_converged);
                }
                if (!is_identity(*permutation)) {
                    out.branch_points.push_back({c, *permutation});
                }
            }
            const auto large = Contour::arc(0.0, std::abs(base), std::arg(base), 2 * pi).and_then([&](const Contour& l) { return permutation_along(roots, *start, l); });
            if (!large) {
                return make_error<AlgebraicMonodromy>(MathError::not_converged);
            }
            out.at_infinity = *large;
            out.connected = transitive(out.branch_points, start->size());
            if (out.connected) {
                const int total = std::ranges::fold_left(out.branch_points, ramification(*large), [](int sum, const BranchLoop& l) { return sum + ramification(l.permutation); });
                out.genus = 1 - static_cast<int>(start->size()) + total / 2;
            }
            return std::move(out);
        });
    });
}

}  // namespace nimblecas
