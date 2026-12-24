// Implementation of nimblecas.painleve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.painleve;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

template <class Number>
using Series = std::vector<Number>;
using Coefficients = Series<WideReal>;

constexpr std::int64_t kNothing = -(std::int64_t{1} << 60);

auto wide(double v) -> WideReal { return WideReal{v}; }
auto size_of(const WideReal& v) -> WideReal { return v.abs(); }
auto size_of(const WideComplex& v) -> WideReal { return wide_abs(v); }

template <class Number>
auto convolution(const Series<Number>& a, const Series<Number>& b) -> Number {
    Number sum;
    for (const auto& [x, y] : std::views::zip(a, b | std::views::reverse)) {
        sum += x * y;
    }
    return sum;
}

// Power series that are computed one order at a time, each from the same order of those before it.
template <class Number>
class Tape {
public:
    using Index = std::size_t;

    auto given() -> Index { return add_node({Kind::given, 0, 0, {}, {}}); }
    auto constant(Number v) -> Index { return add_node({Kind::constant, 0, 0, std::move(v), {}}); }
    auto product(Index a, Index b) -> Index { return add_node({Kind::product, a, b, {}, {}}); }
    // a + factor b
    auto sum(Index a, Index b, double factor = 1.0) -> Index { return add_node({Kind::sum, a, b, Number{factor}, {}}); }
    auto times(Index a, Number factor) -> Index { return add_node({Kind::scaled, a, a, std::move(factor), {}}); }

    auto append(Index i, Number v) -> void { nodes_[i].c.push_back(std::move(v)); }
    [[nodiscard]] auto of(Index i) const -> const Series<Number>& { return nodes_[i].c; }

    // The next coefficient of every series that is not given.
    auto advance() -> void {
        for (Node& n : nodes_) {
            switch (n.kind) {
                case Kind::given: break;
                case Kind::constant: n.c.push_back(n.c.empty() ? n.factor : Number{}); break;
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
        Number factor;
        Series<Number> c;
    };
    auto add_node(Node n) -> Index {
        nodes_.push_back(std::move(n));
        return nodes_.size() - 1;
    }
    std::vector<Node> nodes_;
};

// An equation and its parameters.
template <class Number>
struct Equation {
    int number;
    Number alpha;
    Number beta;
    Number gamma;
    Number delta;
};

// The equation as left(z, w) w'' = right(z, w, w') without quotients.
using Index = std::size_t;
struct Sides {
    Index left;
    Index right;
};
template <class Number>
auto equation_sides(Tape<Number>& t, const Equation<Number>& e, Index z, Index w, Index slope) -> Sides {
    const Number& alpha = e.alpha;
    const auto one = t.constant(Number{1.0});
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
        const auto second = t.sum(t.times(cube, alpha), t.times(w, e.beta));
        const auto third = t.sum(t.times(t.product(zw, cube), e.gamma), t.times(z, e.delta));
        return {zw, t.sum(first, t.sum(second, third))};
    }
    if (e.number == 4) {
        const auto cube = t.product(square, w);
        const auto first = t.sum(slope2, t.product(square, square), 3.0);
        const auto second = t.product(t.sum(t.product(z, z), t.constant(-alpha)), square);
        const auto third = t.sum(t.constant(e.beta.scaled(1)), t.product(z, cube), 8.0);
        return {t.times(w, Number{2.0}), t.sum(first, t.sum(third, second, 4.0))};
    }
    const auto less = t.sum(w, one, -1.0);  // w - 1
    if (e.number == 5) {
        const auto zz = t.product(z, z);
        const auto pair = t.product(w, less);
        const auto first = t.product(t.product(zz, slope2), t.sum(t.times(w, Number{3.0}), one, -1.0));
        const auto second = t.product(t.product(z, slope), pair);
        const auto cube = t.product(t.product(less, less), less);
        const auto third = t.product(cube, t.sum(t.times(square, alpha), t.constant(e.beta)));
        const auto fourth = t.times(t.product(t.product(z, w), pair), e.gamma);
        const auto fifth = t.times(t.product(t.product(zz, square), t.sum(w, one)), e.delta);
        const auto rest = t.sum(third, t.sum(fourth, fifth));
        return {t.times(t.product(zz, pair), Number{2.0}), t.sum(first, t.sum(rest, second, -1.0), 2.0)};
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
    const auto part = [&](Index x, Number factor) { return t.times(t.product(x, x), std::move(factor)); };
    const auto third = t.sum(part(all, alpha), t.product(z, part(a, e.beta)));
    const auto fourth = t.sum(t.product(below, part(b, e.gamma)), t.product(zz, part(c, e.delta)));
    const auto rest = t.sum(third, fourth);
    return {t.times(t.product(zz2, all), Number{2.0}), t.sum(first, t.sum(rest, second, -1.0), 2.0)};
}

template <class Number>
struct State {
    Number z;
    Number w;
    Number slope;
};

template <class Number>
auto taylor(const Equation<Number>& e, const State<Number>& s, std::size_t order) -> Series<Number> {
    Tape<Number> t;
    const auto z = t.given();
    const auto w = t.given();
    const auto slope = t.given();
    const Sides sides = equation_sides(t, e, z, w, slope);
    Series<Number> out{s.w, s.slope};
    Series<Number> second;
    for (const std::size_t n : std::views::iota(0uz, order - 1)) {
        t.append(z, n == 0 ? s.z : Number{n == 1 ? 1.0 : 0.0});
        const Number top = out.back();
        t.append(w, *std::ranges::prev(out.end(), 2));
        t.append(slope, Number{static_cast<double>(n) + 1.0} * top);
        t.advance();
        const Series<Number>& left = t.of(sides.left);
        second.push_back(Number{});
        const Number known = convolution(left, second);
        second.back() = (t.of(sides.right).back() - known) / left.front();
        const auto m = static_cast<double>(n);
        out.push_back(second.back() / Number{(m + 1.0) * (m + 2.0)});
    }
    return out;
}

// N(x) / D(x) with x = t / scale.
template <class Number>
struct Rational {
    Series<Number> top;
    Series<Number> bottom;
};

// The approximant [degree / degree] of sum c_n x^n. A singular system, as for a rational solution, gets 0 for
// the unknowns that it leaves free.
template <class Number>
auto pade(const Series<Number>& c, std::size_t degree) -> Rational<Number> {
    std::vector<Series<Number>> rows;
    for (const std::size_t i : std::views::iota(0uz, degree)) {
        // c_(degree + i), .., c_(i + 1) and the right side -c_(degree + i + 1).
        Series<Number> row = c | std::views::drop(i + 1) | std::views::take(degree) | std::views::reverse | std::ranges::to<std::vector>();
        row.push_back(-*std::ranges::next(c.begin(), static_cast<std::ptrdiff_t>(degree + i + 1)));
        rows.push_back(std::move(row));
    }
    std::vector<std::size_t> pivots;
    auto free_rows = std::span{rows};
    for (const std::size_t column : std::views::iota(0uz, degree)) {
        if (free_rows.empty()) {
            break;
        }
        const auto best = std::ranges::max_element(free_rows, {}, [column](const Series<Number>& r) { return r[column].exponent(); });
        if ((*best)[column].is_zero() || (*best)[column].exponent() < -330) {
            continue;
        }
        std::ranges::swap(*best, free_rows.front());
        const Series<Number>& pivot = free_rows.front();
        free_rows = free_rows.subspan(1);
        for (Series<Number>& r : free_rows) {
            const Number factor = r[column] / pivot[column];
            for (auto&& [x, y] : std::views::zip(r, pivot) | std::views::drop(column)) {
                x -= factor * y;
            }
        }
        pivots.push_back(column);
    }
    Series<Number> d(degree);
    for (const auto& [column, row] : std::views::zip(pivots, rows) | std::views::reverse) {
        Number rest = row.back();
        for (const auto& [x, y] : std::views::zip(row, d) | std::views::drop(column + 1)) {
            rest -= x * y;
        }
        d[column] = rest / row[column];
    }
    Rational<Number> out;
    out.bottom.push_back(Number{1.0});
    out.bottom.append_range(d);
    for (const std::size_t n : std::views::iota(0uz, degree + 1)) {
        const Series<Number> part = c | std::views::take(n + 1) | std::ranges::to<std::vector>();
        Number sum;
        for (const auto& [x, y] : std::views::zip(part | std::views::reverse, out.bottom)) {
            sum += x * y;
        }
        out.top.push_back(sum);
    }
    return out;
}

template <class Number>
struct Local {
    Number value;
    Number slope;  // in x
    Number newton;  // -w / w', which is (x - a) / p near a pole of order p at a
};
template <class Number>
auto evaluated(const Rational<Number>& r, const Number& x) -> Local<Number> {
    const auto both = [&x](const Series<Number>& c) {
        Number value;
        Number slope;
        for (const Number& v : c | std::views::reverse) {
            slope = slope * x + value;
            value = value * x + v;
        }
        return std::pair{value, slope};
    };
    const auto [n, dn] = both(r.top);
    const auto [d, dd] = both(r.bottom);
    const Number cross = dn * d - n * dd;
    return {n / d, cross / (d * d), -(n * d) / cross};
}

// The step of Newton's iteration for a double zero of the denominator, which the errors of the coefficients split into
// two at a distance of the square root of the error: the zero of the derivative between them stays accurate.
auto double_zero_step(const Rational<WideReal>& r, const WideReal& x) -> WideReal {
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
template <class Number>
auto pole_order(const Equation<Number>& e) -> int {
    switch (e.number) {
        case 1: return 2;
        case 3: return e.gamma.is_zero() ? 2 : 1;
        case 5:
        case 6: return e.alpha.is_zero() ? 2 : 1;
        default: return 1;
    }
}

// The poles in (0, end], by Newton's iteration for w^(-1/p) from every local maximum of |w| on a grid.
auto poles_in(const Rational<WideReal>& r, const WideReal& end, int order) -> std::vector<WideReal> {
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
template <class Number>
auto ordinary(const Equation<Number>& e, const Number& z, const Number& w) -> bool {
    constexpr std::int64_t kNear = -9;
    if (!w.defined() || w.exponent() > 8) {
        return false;
    }
    return !((e.number >= 3 && w.exponent() < kNear) || (e.number >= 5 && (w - Number{1.0}).exponent() < kNear) || (e.number == 6 && (w - z).exponent() < kNear));
}

struct Accuracy {
    std::size_t degree;
    std::int64_t bits;
    double reach;  // the longest step, in units of the radius of convergence
};

template <class Number>
struct Walk {
    State<Number> end;
    std::vector<WideReal> poles;  // for real numbers
};

// Along the straight line from start.z to `target`.
template <class Number>
auto walked(const Equation<Number>& e, const State<Number>& start, const Number& target, const Accuracy& accuracy) -> Result<Walk<Number>> {
    constexpr int kMostSteps = 100;
    const int order = pole_order(e);
    std::vector<std::pair<bool, double>> steps;
    for (const bool any : {false, true}) {
        for (double reach = accuracy.reach; reach > (any ? 0.05 : 0.45); reach *= 0.93) {
            steps.emplace_back(any, reach);
        }
    }
    Walk<Number> out{start, {}};
    for (int step = 0; step < kMostSteps; ++step) {
        const Number rest = target - out.end.z;
        if (rest.is_zero()) {
            return out;
        }
        Series<Number> c = taylor(e, out.end, 2 * accuracy.degree);
        if (std::ranges::any_of(c, [](const Number& v) { return !v.defined(); })) {
            return make_error<Walk<Number>>(MathError::not_implemented);
        }
        // log2(1 / radius) from the growth between the middle and the end of the coefficients, where four
        // neighbours together even out the phases of a pair of complex poles.
        const auto growth = [&](std::size_t first) { return std::ranges::max(c | std::views::drop(first) | std::views::take(4) | std::views::transform([](const Number& v) { return v.is_zero() ? kNothing : v.exponent(); })); };
        const std::int64_t late = growth(2 * accuracy.degree - 3);
        const std::int64_t middle = std::max(growth(accuracy.degree - 3), late - (std::int64_t{1} << 40));
        const double rate = late == kNothing ? -1e9 : static_cast<double>(late - middle) / static_cast<double>(accuracy.degree);
        const double distance = size_of(rest).to_double();
        const double radius = std::min(std::exp2(std::min(-rate, 900.0)), 4.0 * distance);
        const Number scale = rest / Number{size_of(rest)} * Number{radius};
        Number power{1.0};
        for (Number& v : c) {
            v *= power;
            power *= scale;
        }
        // Coefficients of size 1 for the test of the pivots.
        const std::int64_t size = std::ranges::max(c | std::views::transform([](const Number& v) { return v.exponent(); }));
        std::ranges::for_each(c, [size](Number& v) { v = v.scaled(-size); });
        const Rational<Number> fine = pade(c, accuracy.degree);
        const Rational<Number> coarse = pade(c, accuracy.degree - 2);
        bool moved = false;
        // First the longest step that ends where the next series has no small divisor, then the longest at all.
        for (const auto& [any, reach] : steps) {
            const bool last = distance <= reach * radius;
            const Number x = last ? rest / scale : Number{reach};
            const Local<Number> here = evaluated(fine, x);
            const Local<Number> other = evaluated(coarse, x);
            const Number value = here.value.scaled(size);
            const auto close = [&](const Number& a, const Number& b) { return a.defined() && b.defined() && ((a - b).is_zero() || (a - b).exponent() < std::max(a.exponent(), last ? a.exponent() : std::int64_t{0}) - accuracy.bits); };
            const Number next = last ? target : out.end.z + scale * x;
            if (!close(here.value, other.value) || !close(here.slope, other.slope) || (!last && !any && !ordinary(e, next, value))) {
                continue;
            }
            // No pole is nearer than the radius of convergence.
            if constexpr (std::same_as<Number, WideReal>) {
                const auto poles = x > wide(0.75) ? poles_in(fine, x, order) : std::vector<WideReal>{};
                std::ranges::for_each(poles, [&](const WideReal& p) { out.poles.push_back(out.end.z + p * scale); });
            }
            out.end = {next, value, here.slope.scaled(size) / scale};
            moved = true;
            break;
        }
        if (!moved) {
            return make_error<Walk<Number>>(MathError::not_implemented);
        }
    }
    return make_error<Walk<Number>>(MathError::not_implemented);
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

template <class Number>
auto vanishes(const Number& a, std::int64_t scale) -> bool { return a.defined() && (a.is_zero() || a.exponent() < scale - 250); }
template <class Number>
auto agree(const Number& a, const Number& b, std::int64_t scale) -> bool {
    return (vanishes(a, scale) && vanishes(b, scale)) || (a.defined() && b.defined() && ((a - b).is_zero() || (a - b).exponent() < a.exponent() - 58));
}
template <class Number>
auto size_at(const State<Number>& s) -> std::int64_t { return std::max(s.w.is_zero() ? kNothing : s.w.exponent(), s.slope.is_zero() ? kNothing : s.slope.exponent()); }

// The end of two computations that agree; a number far below `scale` is the rounding of 0.
template <class Number>
auto confirmed(const Equation<Number>& e, const State<Number>& start, const Number& z) -> Result<Walk<Number>> {
    return walked(e, start, z, {24, 110, 1.7}).and_then([&](const Walk<Number>& fine) {
        return walked(e, start, z, {20, 90, 1.55}).and_then([&](const Walk<Number>& coarse) -> Result<Walk<Number>> {
            const std::int64_t size = size_at(fine.end);
            const std::int64_t length = std::max({start.z.exponent(), z.exponent(), std::int64_t{-1000}});
            const bool same = agree(fine.end.w, coarse.end.w, size) && agree(fine.end.slope, coarse.end.slope, size) && fine.poles.size() == coarse.poles.size() &&
                              std::ranges::all_of(std::views::zip(fine.poles, coarse.poles), [&](const auto& p) { return agree(std::get<0>(p), std::get<1>(p), length); });
            return same ? Result<Walk<Number>>{fine} : make_error<Walk<Number>>(MathError::not_implemented);
        });
    });
}

using Complex = std::complex<double>;
auto valid(const ComplexPainleveEquation& e, const ComplexPainlevePoint& s, Complex z) -> bool {
    const auto finite = {e.alpha, e.beta, e.gamma, e.delta, s.z, s.value, s.derivative, z};
    if (e.number < 1 || e.number > 6 || !std::ranges::all_of(finite, [](Complex v) { return std::isfinite(v.real()) && std::isfinite(v.imag()); })) {
        return false;
    }
    const Complex none{};
    const bool unused = (e.number == 1 && e.alpha != none) || (e.number <= 2 && e.beta != none) || (e.number <= 4 && e.number != 3 && (e.gamma != none || e.delta != none));
    // Whether p lies on the line from s.z to z: (s.z - p) / (z - p) is real and not positive.
    const auto crossed = [&](double p) {
        const WideComplex from = WideComplex{s.z} - WideComplex{p};
        const WideComplex to = (WideComplex{z} - WideComplex{p}).conj();
        const WideComplex product = from * to;
        return product.im.is_zero() && (product.re.is_zero() || product.re.negative());
    };
    const bool fixed = ((e.number == 3 || e.number >= 5) && crossed(0.0)) || (e.number == 6 && crossed(1.0));
    const bool singular = (e.number >= 3 && s.value == none) || (e.number >= 5 && s.value == Complex{1.0}) || (e.number == 6 && s.value == s.z);
    return !unused && !fixed && !singular;
}

}  // namespace

auto painleve(const PainleveEquation& equation, const PainlevePoint& start, double z) -> Result<PainlevePath> {
    if (!valid(equation, start, z)) {
        return make_error<PainlevePath>(MathError::domain_error);
    }
    const Equation<WideReal> e{equation.number, wide(equation.alpha), wide(equation.beta), wide(equation.gamma), wide(equation.delta)};
    return confirmed(e, State<WideReal>{wide(start.z), wide(start.value), wide(start.derivative)}, wide(z)).and_then([&](const Walk<WideReal>& walk) {
        const std::int64_t size = size_at(walk.end);
        const std::int64_t length = std::ilogb(std::max(std::abs(start.z), std::abs(z)) + 0x1p-1000);
        PainlevePath out{{z, 0.0, 0.0}, walk.poles | std::views::transform([&](const WideReal& p) { return vanishes(p, length) ? 0.0 : p.to_double(); }) | std::ranges::to<std::vector>()};
        const auto rounded = [&](const WideReal& v) { return vanishes(v, size) ? Result<double>{0.0} : v.rounded(); };
        return rounded(walk.end.w).and_then([&](double value) {
            return rounded(walk.end.slope).transform([&](double slope) {
                out.end.value = value;
                out.end.derivative = slope;
                return out;
            });
        });
    });
}

auto complex_painleve(const ComplexPainleveEquation& equation, const ComplexPainlevePoint& start, Complex z) -> Result<ComplexPainlevePoint> {
    if (!valid(equation, start, z)) {
        return make_error<ComplexPainlevePoint>(MathError::domain_error);
    }
    const Equation<WideComplex> e{equation.number, equation.alpha, equation.beta, equation.gamma, equation.delta};
    return confirmed(e, State<WideComplex>{start.z, start.value, start.derivative}, WideComplex{z}).and_then([&](const Walk<WideComplex>& walk) {
        const std::int64_t size = size_at(walk.end);
        const auto rounded = [&](const WideComplex& v) { return vanishes(v, size) ? Result<Complex>{Complex{}} : v.rounded(); };
        return rounded(walk.end.w).and_then([&](Complex value) { return rounded(walk.end.slope).transform([&](Complex slope) { return ComplexPainlevePoint{z, value, slope}; }); });
    });
}

}  // namespace nimblecas
