// Implementation of nimblecas.painleve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.painleve;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Coefficients = std::vector<WideReal>;

constexpr std::int64_t kNothing = -(std::int64_t{1} << 60);

auto wide(double v) -> WideReal { return WideReal{v}; }

auto convolution(const Coefficients& a, const Coefficients& b) -> WideReal {
    WideReal sum;
    for (const auto& [x, y] : std::views::zip(a, b | std::views::reverse)) {
        sum += x * y;
    }
    return sum;
}

// Power series that are computed one order at a time, each from the same order of those before it.
class Tape {
public:
    using Index = std::size_t;

    auto given() -> Index { return add_node({Kind::given, 0, 0, {}, {}}); }
    auto constant(WideReal v) -> Index { return add_node({Kind::constant, 0, 0, std::move(v), {}}); }
    auto product(Index a, Index b) -> Index { return add_node({Kind::product, a, b, {}, {}}); }
    // a + factor b
    auto sum(Index a, Index b, double factor = 1.0) -> Index { return add_node({Kind::sum, a, b, wide(factor), {}}); }
    auto times(Index a, WideReal factor) -> Index { return add_node({Kind::scaled, a, a, std::move(factor), {}}); }

    auto append(Index i, WideReal v) -> void { nodes_[i].c.push_back(std::move(v)); }
    [[nodiscard]] auto of(Index i) const -> const Coefficients& { return nodes_[i].c; }

    // The next coefficient of every series that is not given.
    auto advance() -> void {
        for (Node& n : nodes_) {
            switch (n.kind) {
                case Kind::given: break;
                case Kind::constant: n.c.push_back(n.c.empty() ? n.factor : WideReal{}); break;
                case Kind::product: n.c.push_back(convolution(nodes_[n.a].c, nodes_[n.b].c)); break;
                case Kind::sum: n.c.push_back(nodes_[n.a].c.back() + n.factor * nodes_[n.b].c.back()); break;
                case Kind::scaled: n.c.push_back(n.factor * nodes_[n.a].c.back()); break;
            }
        }
    }

private:
    enum class Kind { given, constant, product, sum, scaled };
    struct Node {
        Kind kind;
        Index a;
        Index b;
        WideReal factor;
        Coefficients c;
    };
    auto add_node(Node n) -> Index {
        nodes_.push_back(std::move(n));
        return nodes_.size() - 1;
    }
    std::vector<Node> nodes_;
};

// The equation as left(z, w) w'' = right(z, w, w') without quotients.
struct Sides {
    Tape::Index left;
    Tape::Index right;
};
auto equation_sides(Tape& t, const PainleveEquation& e, Tape::Index z, Tape::Index w, Tape::Index slope) -> Sides {
    const auto alpha = wide(e.alpha);
    const auto one = t.constant(wide(1.0));
    const auto square = t.product(w, w);
    if (e.number == 1) {
        return {one, t.sum(z, square, 6.0)};
    }
    if (e.number == 2) {
        const auto inner = t.sum(z, square, 2.0);
        return {one, t.sum(t.product(inner, w), t.constant(alpha))};
    }
    const auto slope2 = t.product(slope, slope);
    if (e.number == 3) {
        const auto zw = t.product(z, w);
        const auto cube = t.product(square, w);
        const auto first = t.sum(t.product(z, slope2), t.product(w, slope), -1.0);
        const auto second = t.sum(t.times(cube, alpha), t.times(w, wide(e.beta)));
        const auto third = t.sum(t.times(t.product(zw, cube), wide(e.gamma)), t.times(z, wide(e.delta)));
        return {zw, t.sum(first, t.sum(second, third))};
    }
    if (e.number == 4) {
        const auto cube = t.product(square, w);
        const auto first = t.sum(slope2, t.product(square, square), 3.0);
        const auto second = t.product(t.sum(t.product(z, z), t.constant(-alpha)), square);
        const auto third = t.sum(t.constant(wide(e.beta).scaled(1)), t.product(z, cube), 8.0);
        return {t.times(w, wide(2.0)), t.sum(first, t.sum(third, second, 4.0))};
    }
    const auto less = t.sum(w, one, -1.0);  // w - 1
    if (e.number == 5) {
        const auto zz = t.product(z, z);
        const auto pair = t.product(w, less);
        const auto first = t.product(t.product(zz, slope2), t.sum(t.times(w, wide(3.0)), one, -1.0));
        const auto second = t.product(t.product(z, slope), pair);
        const auto cube = t.product(t.product(less, less), less);
        const auto third = t.product(cube, t.sum(t.times(square, alpha), t.constant(wide(e.beta))));
        const auto fourth = t.times(t.product(t.product(z, w), pair), wide(e.gamma));
        const auto fifth = t.times(t.product(t.product(zz, square), t.sum(w, one)), wide(e.delta));
        const auto rest = t.sum(third, t.sum(fourth, fifth));
        return {t.times(t.product(zz, pair), wide(2.0)), t.sum(first, t.sum(rest, second, -1.0), 2.0)};
    }
    const auto from_z = t.sum(w, z, -1.0);  // w - z
    const auto below = t.sum(z, one, -1.0);  // z - 1
    const auto zz = t.product(z, below);
    const auto zz2 = t.product(zz, zz);
    const auto a = t.product(less, from_z);
    const auto b = t.product(w, from_z);
    const auto c = t.product(w, less);
    const auto first = t.product(t.product(zz2, slope2), t.sum(a, t.sum(b, c)));
    const auto bracket = t.sum(t.product(from_z, t.sum(z, below)), zz);
    const auto second = t.product(t.product(slope, c), t.product(zz, bracket));
    const auto all = t.product(c, from_z);
    const auto part = [&](Tape::Index x, WideReal factor) { return t.times(t.product(x, x), std::move(factor)); };
    const auto third = t.sum(part(all, alpha), t.product(z, part(a, wide(e.beta))));
    const auto fourth = t.sum(t.product(below, part(b, wide(e.gamma))), t.product(zz, part(c, wide(e.delta))));
    const auto rest = t.sum(third, fourth);
    return {t.times(t.product(zz2, all), wide(2.0)), t.sum(first, t.sum(rest, second, -1.0), 2.0)};
}

struct State {
    WideReal z;
    WideReal w;
    WideReal slope;
};

auto taylor(const PainleveEquation& e, const State& s, std::size_t order) -> Coefficients {
    Tape t;
    const auto z = t.given();
    const auto w = t.given();
    const auto slope = t.given();
    const Sides sides = equation_sides(t, e, z, w, slope);
    Coefficients out{s.w, s.slope};
    Coefficients second;
    for (const std::size_t n : std::views::iota(0uz, order - 1)) {
        t.append(z, n == 0 ? s.z : wide(n == 1 ? 1.0 : 0.0));
        const WideReal top = out.back();
        t.append(w, *std::ranges::prev(out.end(), 2));
        t.append(slope, wide(static_cast<double>(n) + 1.0) * top);
        t.advance();
        const Coefficients& left = t.of(sides.left);
        second.push_back(WideReal{});
        const WideReal known = convolution(left, second);
        second.back() = (t.of(sides.right).back() - known) / left.front();
        const auto m = static_cast<double>(n);
        out.push_back(second.back() / wide((m + 1.0) * (m + 2.0)));
    }
    return out;
}

// N(x) / D(x) with x = t / scale.
struct Rational {
    Coefficients top;
    Coefficients bottom;
};

// The approximant [degree / degree] of sum c_n x^n. A singular system, as for a rational solution, gets 0 for
// the unknowns that it leaves free.
auto pade(const Coefficients& c, std::size_t degree) -> Rational {
    std::vector<Coefficients> rows;
    for (const std::size_t i : std::views::iota(0uz, degree)) {
        // c_(degree + i), .., c_(i + 1) and the right side -c_(degree + i + 1).
        Coefficients row = c | std::views::drop(i + 1) | std::views::take(degree) | std::views::reverse | std::ranges::to<std::vector>();
        row.push_back(-*std::ranges::next(c.begin(), static_cast<std::ptrdiff_t>(degree + i + 1)));
        rows.push_back(std::move(row));
    }
    std::vector<std::size_t> pivots;
    auto free_rows = std::span{rows};
    for (const std::size_t column : std::views::iota(0uz, degree)) {
        if (free_rows.empty()) {
            break;
        }
        const auto best = std::ranges::max_element(free_rows, {}, [column](const Coefficients& r) { return r[column].exponent(); });
        if ((*best)[column].is_zero() || (*best)[column].exponent() < -330) {
            continue;
        }
        std::ranges::swap(*best, free_rows.front());
        const Coefficients& pivot = free_rows.front();
        free_rows = free_rows.subspan(1);
        for (Coefficients& r : free_rows) {
            const WideReal factor = r[column] / pivot[column];
            for (auto&& [x, y] : std::views::zip(r, pivot) | std::views::drop(column)) {
                x -= factor * y;
            }
        }
        pivots.push_back(column);
    }
    Coefficients d(degree);
    for (const auto& [column, row] : std::views::zip(pivots, rows) | std::views::reverse) {
        WideReal rest = row.back();
        for (const auto& [x, y] : std::views::zip(row, d) | std::views::drop(column + 1)) {
            rest -= x * y;
        }
        d[column] = rest / row[column];
    }
    Rational out;
    out.bottom.push_back(wide(1.0));
    out.bottom.append_range(d);
    for (const std::size_t n : std::views::iota(0uz, degree + 1)) {
        const Coefficients part = c | std::views::take(n + 1) | std::ranges::to<std::vector>();
        WideReal sum;
        for (const auto& [x, y] : std::views::zip(part | std::views::reverse, out.bottom)) {
            sum += x * y;
        }
        out.top.push_back(sum);
    }
    return out;
}

struct Local {
    WideReal value;
    WideReal slope;  // in x
    WideReal newton;  // -w / w', which is (x - a) / p near a pole of order p at a
};
auto evaluated(const Rational& r, const WideReal& x) -> Local {
    const auto both = [&x](const Coefficients& c) {
        WideReal value;
        WideReal slope;
        for (const WideReal& v : c | std::views::reverse) {
            slope = slope * x + value;
            value = value * x + v;
        }
        return std::pair{value, slope};
    };
    const auto [n, dn] = both(r.top);
    const auto [d, dd] = both(r.bottom);
    const WideReal cross = dn * d - n * dd;
    return {n / d, cross / (d * d), -(n * d) / cross};
}

// The step of Newton's iteration for a double zero of the denominator, which the errors of the coefficients split into
// two at a distance of the square root of the error: the zero of the derivative between them stays accurate.
auto double_zero_step(const Rational& r, const WideReal& x) -> WideReal {
    WideReal value;
    WideReal slope;
    WideReal curve;  // half of the second derivative
    for (const WideReal& v : r.bottom | std::views::reverse) {
        curve = curve * x + slope;
        slope = slope * x + value;
        value = value * x + v;
    }
    return slope / curve.scaled(1);
}

// The order of the poles of the solutions, from the leading terms of the equation.
auto pole_order(const PainleveEquation& e) -> int {
    switch (e.number) {
        case 1: return 2;
        case 3: return e.gamma == 0.0 ? 2 : 1;
        case 5:
        case 6: return e.alpha == 0.0 ? 2 : 1;
        default: return 1;
    }
}

// The poles in (0, end], by Newton's iteration for w^(-1/p) from every local maximum of |w| on a grid.
auto poles_in(const Rational& r, const WideReal& end, int order) -> std::vector<WideReal> {
    constexpr int kGrid = 48;
    const WideReal cell = end / wide(kGrid);
    const auto grid = std::views::iota(-1, kGrid + 2) | std::views::transform([&](int i) { return cell * wide(i); }) | std::ranges::to<std::vector>();
    const auto sizes = grid | std::views::transform([&](const WideReal& x) { return evaluated(r, x).value.abs(); }) | std::ranges::to<std::vector>();
    std::vector<WideReal> out;
    for (const auto& [x, before, here, after] : std::views::zip(grid | std::views::drop(1), sizes, sizes | std::views::drop(1), sizes | std::views::drop(2))) {
        // An undefined size is that of a pole on the grid.
        if (here.defined() && ((before.defined() && here < before) || (after.defined() && here < after))) {
            continue;
        }
        WideReal at = here.defined() ? x : x + cell.scaled(-7);
        bool converged = false;
        for (int i = 0; i < 40 && !converged; ++i) {
            const bool close = order == 2 && (at - x).abs() < cell.scaled(1) && i >= 8;
            const WideReal step = close ? double_zero_step(r, at) : evaluated(r, at).newton * wide(order);
            if (!step.defined() || (at - x).abs() > cell.scaled(1)) {
                break;
            }
            at -= step;
            converged = step.exponent() < end.exponent() - 62 && (order == 1 || close);
        }
        if (!converged || !(at > WideReal{}) || at > end) {
            continue;
        }
        // The quotient at a small distance tells a pole from a pair of a zero and a pole of the approximant.
        const WideReal distance = cell.scaled(-12);
        const WideReal slope = evaluated(r, at + distance).newton * wide(order) / distance;
        const bool pole = slope.defined() && (slope - wide(1.0)).exponent() < -4;
        const bool known = std::ranges::any_of(out, [&](const WideReal& p) { return (p - at).abs() < cell.scaled(-20); });
        if (pole && !known) {
            out.push_back(at);
        }
    }
    std::ranges::sort(out, [](const WideReal& a, const WideReal& b) { return a < b; });
    return out;
}

// Whether the equation is far from its singular values at this point.
auto ordinary(const PainleveEquation& e, const WideReal& z, const WideReal& w) -> bool {
    constexpr std::int64_t kNear = -9;
    if (!w.defined() || w.exponent() > 8) {
        return false;
    }
    return !((e.number >= 3 && w.exponent() < kNear) || (e.number >= 5 && (w - wide(1.0)).exponent() < kNear) || (e.number == 6 && (w - z).exponent() < kNear));
}

struct Accuracy {
    std::size_t degree;
    std::int64_t bits;
    double reach;  // the longest step, in units of the radius of convergence
};

struct Walk {
    State end;
    std::vector<WideReal> poles;
};

auto walked(const PainleveEquation& e, const PainlevePoint& start, double z, const Accuracy& accuracy) -> Result<Walk> {
    constexpr int kMostSteps = 400;
    const int order = pole_order(e);
    const WideReal target = wide(z);
    std::vector<std::pair<bool, double>> steps;
    for (const bool any : {false, true}) {
        for (double reach = accuracy.reach; reach > (any ? 0.05 : 0.45); reach *= 0.93) {
            steps.emplace_back(any, reach);
        }
    }
    Walk out{{wide(start.z), wide(start.value), wide(start.derivative)}, {}};
    for (int step = 0; step < kMostSteps; ++step) {
        const WideReal rest = target - out.end.z;
        if (rest.is_zero()) {
            return out;
        }
        Coefficients c = taylor(e, out.end, 2 * accuracy.degree);
        if (std::ranges::any_of(c, [](const WideReal& v) { return !v.defined(); })) {
            return make_error<Walk>(MathError::not_implemented);
        }
        // log2(1 / radius) from the growth between the middle and the end of the coefficients, where four
        // neighbours together even out the phases of a pair of complex poles.
        const auto size_of = [&](std::size_t first) { return std::ranges::max(c | std::views::drop(first) | std::views::take(4) | std::views::transform([](const WideReal& v) { return v.is_zero() ? kNothing : v.exponent(); })); };
        const std::int64_t late = size_of(2 * accuracy.degree - 3);
        const std::int64_t middle = std::max(size_of(accuracy.degree - 3), late - (std::int64_t{1} << 40));
        const double rate = late == kNothing ? -1e9 : static_cast<double>(late - middle) / static_cast<double>(accuracy.degree);
        const double distance = std::abs(rest.to_double());
        const double radius = std::min(std::exp2(std::min(-rate, 900.0)), 4.0 * distance);
        const double direction = rest.negative() ? -1.0 : 1.0;
        const WideReal scale = wide(direction * radius);
        WideReal power{1.0};
        for (WideReal& v : c) {
            v *= power;
            power *= scale;
        }
        // Coefficients of size 1 for the test of the pivots.
        const std::int64_t size = std::ranges::max(c | std::views::transform([](const WideReal& v) { return v.exponent(); }));
        std::ranges::for_each(c, [size](WideReal& v) { v = v.scaled(-size); });
        const Rational fine = pade(c, accuracy.degree);
        const Rational coarse = pade(c, accuracy.degree - 2);
        bool moved = false;
        // First the longest step that ends where the next series has no small divisor, then the longest at all.
        for (const auto& [any, reach] : steps) {
            const bool last = distance <= reach * radius;
            const WideReal x = last ? rest / scale : wide(reach);
            const Local here = evaluated(fine, x);
            const Local other = evaluated(coarse, x);
            const WideReal value = here.value.scaled(size);
            const auto close = [&](const WideReal& a, const WideReal& b) { return a.defined() && b.defined() && ((a - b).is_zero() || (a - b).exponent() < std::max(a.exponent(), last ? a.exponent() : std::int64_t{0}) - accuracy.bits); };
            const WideReal next = last ? target : out.end.z + scale * x;
            if (!close(here.value, other.value) || !close(here.slope, other.slope) || (!last && !any && !ordinary(e, next, value))) {
                continue;
            }
            // No pole is nearer than the radius of convergence.
            if (x > wide(0.75)) {
                const auto poles = poles_in(fine, x, order);
                std::ranges::for_each(poles, [&](const WideReal& p) { out.poles.push_back(out.end.z + p * scale); });
            }
            out.end = {next, value, here.slope.scaled(size) / scale};
            moved = true;
            break;
        }
        if (!moved) {
            return make_error<Walk>(MathError::not_implemented);
        }
    }
    return make_error<Walk>(MathError::not_implemented);
}

auto valid(const PainleveEquation& e, const PainlevePoint& s, double z) -> bool {
    const auto finite = {e.alpha, e.beta, e.gamma, e.delta, s.z, s.value, s.derivative, z};
    if (e.number < 1 || e.number > 6 || !std::ranges::all_of(finite, [](double v) { return std::isfinite(v); })) {
        return false;
    }
    const bool unused = (e.number == 1 && e.alpha != 0.0) || (e.number <= 2 && e.beta != 0.0) || (e.number <= 4 && e.number != 3 && (e.gamma != 0.0 || e.delta != 0.0));
    const auto crossed = [&](double p) { return std::min(s.z, z) <= p && p <= std::max(s.z, z); };
    const bool fixed = ((e.number == 3 || e.number >= 5) && crossed(0.0)) || (e.number == 6 && crossed(1.0));
    const bool singular = (e.number >= 3 && s.value == 0.0) || (e.number >= 5 && s.value == 1.0) || (e.number == 6 && s.value == s.z);
    return !unused && !fixed && !singular;
}

// A number far below `scale` is the rounding of 0.
auto vanishes(const WideReal& a, std::int64_t scale) -> bool { return a.defined() && (a.is_zero() || a.exponent() < scale - 250); }
auto agree(const WideReal& a, const WideReal& b, std::int64_t scale) -> bool {
    return (vanishes(a, scale) && vanishes(b, scale)) || (a.defined() && b.defined() && ((a - b).is_zero() || (a - b).exponent() < a.exponent() - 58));
}

}  // namespace

auto painleve(const PainleveEquation& equation, const PainlevePoint& start, double z) -> Result<PainlevePath> {
    if (!valid(equation, start, z)) {
        return make_error<PainlevePath>(MathError::domain_error);
    }
    return walked(equation, start, z, {24, 110, 1.7}).and_then([&](const Walk& fine) {
        return walked(equation, start, z, {20, 90, 1.55}).and_then([&](const Walk& coarse) -> Result<PainlevePath> {
            const std::int64_t size = std::max(fine.end.w.is_zero() ? kNothing : fine.end.w.exponent(), fine.end.slope.is_zero() ? kNothing : fine.end.slope.exponent());
            const std::int64_t length = std::ilogb(std::max(std::abs(start.z), std::abs(z)) + 0x1p-1000);
            const bool same = agree(fine.end.w, coarse.end.w, size) && agree(fine.end.slope, coarse.end.slope, size) && fine.poles.size() == coarse.poles.size() &&
                              std::ranges::all_of(std::views::zip(fine.poles, coarse.poles), [&](const auto& p) { return agree(std::get<0>(p), std::get<1>(p), length); });
            if (!same) {
                return make_error<PainlevePath>(MathError::not_implemented);
            }
            PainlevePath out{{z, 0.0, 0.0}, fine.poles | std::views::transform([&](const WideReal& p) { return vanishes(p, length) ? 0.0 : p.to_double(); }) | std::ranges::to<std::vector>()};
            const auto rounded = [&](const WideReal& v) { return vanishes(v, size) ? Result<double>{0.0} : v.rounded(); };
            return rounded(fine.end.w).and_then([&](double value) {
                return rounded(fine.end.slope).transform([&](double slope) {
                    out.end.value = value;
                    out.end.derivative = slope;
                    return out;
                });
            });
        });
    });
}

}  // namespace nimblecas
