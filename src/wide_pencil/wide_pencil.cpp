// Implementation of nimblecas.wide_pencil.
// @author Olumuyiwa Oluwasanmi
//
// The eigenpair is followed in doubles, by Rayleigh's iteration from one point of the line to the next. Eigenvectors v, w of one
// matrix have sum v_i w_i = 0, and those of the same branch at near points have sum v_i w_i near 1; at a branch point the product
// turns to +-i. So the product tells whether a step stayed on the branch. The last point is then refined in 512 bits.

module nimblecas.wide_pencil;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Vector = std::vector<Complex>;

constexpr int kMostSteps = 20000;

struct Pencil {
    std::vector<double> fixed;
    std::vector<double> slope;
    std::vector<double> coupling;
    std::size_t index = 0;
};
auto valid(const WidePencil& m) -> bool { return m.index < m.fixed.size() && m.slope.size() == m.fixed.size() && m.coupling.size() == m.fixed.size(); }
auto rounded(const WidePencil& m) -> Pencil {
    const auto doubles = [](const std::vector<WideReal>& v) {
        std::vector<double> out(v.size());
        std::ranges::transform(v, out.begin(), [](const WideReal& x) { return x.to_double(); });
        return out;
    };
    return {doubles(m.fixed), doubles(m.slope), doubles(m.coupling), m.index};
}

// sum a_i b_i without conjugates.
auto product(const Vector& a, const Vector& b) -> Complex { return std::transform_reduce(a.begin(), a.end(), b.begin(), Complex{}); }

// M v, or (D + p M) v.
auto times(const Pencil& m, const Vector& v) -> Vector {
    Vector out;
    out.reserve(v.size());
    Complex before;
    double coupling = 0.0;
    auto next = v.begin();
    for (const auto& [x, s, c] : std::views::zip(v, m.slope, m.coupling)) {
        ++next;
        out.push_back(coupling * before + s * x + (next == v.end() ? Complex{} : c * *next));
        before = x;
        coupling = c;
    }
    return out;
}
auto applied(const Pencil& m, Complex p, const Vector& v) -> Vector {
    Vector out = times(m, v);
    std::ranges::transform(std::views::zip(out, v, m.fixed), out.begin(), [p](const auto& t) { return p * std::get<0>(t) + std::get<2>(t) * std::get<1>(t); });
    return out;
}

// The solution of (D + p M - x) y = b, by elimination with exchanges of neighbouring rows.
auto solved(const Pencil& m, Complex p, Complex x, const Vector& b) -> Vector {
    struct Row {
        Complex pivot;
        Complex first;
        Complex second;
        Complex right;
    };
    double scale = 0.0;
    for (const auto& [d, s, c] : std::views::zip(m.fixed, m.slope, m.coupling)) {
        scale = std::max(scale, std::abs(d) + std::abs(p) * (std::abs(s) + std::abs(c)));
    }
    std::vector<Row> rows;
    rows.reserve(b.size());
    std::optional<Row> open;  // the row that is not finished yet
    Complex coupling;
    for (const auto& [d, s, c, right] : std::views::zip(m.fixed, m.slope, m.coupling, b)) {
        // The entries left of, on and right of the diagonal.
        const Complex left = coupling;
        Row here{d + p * s - x, p * c, {}, right};
        coupling = p * c;
        if (!open) {
            open = here;
            continue;
        }
        if (std::abs(left) > std::abs(open->pivot)) {
            // The new row becomes the pivot row.
            const Complex factor = open->pivot / left;
            const Row pivot{left, here.pivot, here.first, here.right};
            here = {open->first - factor * pivot.first, open->second - factor * pivot.second, {}, open->right - factor * pivot.right};
            rows.push_back(pivot);
        } else {
            const Complex safe = open->pivot == Complex{} ? Complex{1e-18 * scale} : open->pivot;
            const Complex factor = left / safe;
            here = {here.pivot - factor * open->first, here.first - factor * open->second, {}, here.right - factor * open->right};
            rows.push_back({safe, open->first, open->second, open->right});
        }
        open = here;
    }
    if (open) {
        rows.push_back({std::abs(open->pivot) < 1e-18 * scale ? Complex{1e-18 * scale} : open->pivot, {}, {}, open->right});
    }
    Vector y;
    y.reserve(rows.size());
    Complex next;
    Complex after;
    for (const Row& r : rows | std::views::reverse) {
        const Complex v = (r.right - r.first * next - r.second * after) / r.pivot;
        y.push_back(v);
        after = std::exchange(next, v);
    }
    std::ranges::reverse(y);
    return y;
}

// --- Along a line -------------------------------------------------------------------

struct State {
    Complex p;
    Complex value;
    Vector vector;  // sum v_i^2 = 1
};

// What rounding can change in Rayleigh's quotient. Near a branch point the vectors are long, although sum v_i^2 = 1.
auto noise(const Pencil& m, Complex p, const Vector& v) -> double {
    double sum = 0.0;
    for (const auto& [x, d, s, c] : std::views::zip(v, m.fixed, m.slope, m.coupling)) {
        sum += std::norm(x) * (std::abs(d) + std::abs(p) * (std::abs(s) + 2.0 * std::abs(c)));
    }
    return 4e-16 * sum;
}

// Rayleigh's iteration at p from the state at a near point; nothing when it leaves the branch, or may have left it.
auto moved(const Pencil& m, const State& from, Complex p) -> std::optional<State> {
    constexpr double kMostTurn = 0.1;
    State now{p, from.value + (p - from.p) * product(from.vector, times(m, from.vector)), from.vector};
    for (int k = 0; k < 12; ++k) {
        Vector next = solved(m, p, now.value, now.vector);
        // The components can be large when the shift is an eigenvalue.
        const double largest = std::abs(std::ranges::max(next, {}, [](Complex v) { return std::abs(v); }));
        if (!(largest > 0.0) || !std::isfinite(largest)) {
            return std::nullopt;
        }
        std::ranges::for_each(next, [largest](Complex& v) { v /= largest; });
        Complex root = std::sqrt(product(next, next));
        if ((product(next, from.vector) / root).real() < 0.0) {
            root = -root;
        }
        std::ranges::for_each(next, [root](Complex& v) { v /= root; });
        const Complex value = product(next, applied(m, p, next));
        const double change = std::abs(value - now.value);
        const double tolerance = 1e-12 * (1.0 + std::abs(value)) + 4.0 * noise(m, p, next);
        now = {p, value, std::move(next)};
        if (!std::isfinite(change)) {
            return std::nullopt;
        }
        if (change <= tolerance) {
            return std::abs(product(now.vector, from.vector) - 1.0) <= kMostTurn ? std::optional{now} : std::nullopt;
        }
    }
    return std::nullopt;
}

struct Path {
    State end;
    double reached = 0.0;  // 1 when the whole path was followed
    int steps = 0;
};
// The path at(u) for u from 0 to 1. It ends where the steps become smaller than kLeastStep: before a branch point. Beside one at the
// distance d the eigenvalues differ by about d^(1/2), which doubles still tell apart.
constexpr double kLeastStep = 1e-12;
auto followed(const Pencil& m, State from, const std::function<Complex(double)>& at, double first_step, int most) -> Path {
    Path path{std::move(from)};
    double step = first_step;
    while (path.reached < 1.0 && path.steps < most && step > kLeastStep) {
        ++path.steps;
        const double u = std::min(path.reached + step, 1.0);
        if (auto next = moved(m, path.end, at(u))) {
            path.end = *std::move(next);
            path.reached = u;
            step *= 1.5;
        } else {
            step *= 0.4;
        }
    }
    return path;
}

// The eigenpair at p with Im p >= 0, from the unit vector at 0.
auto continued(const Pencil& m, Complex p) -> std::optional<State> {
    const double here = m.fixed.at(m.index);
    const double gap = std::ranges::fold_left(m.fixed, std::numeric_limits<double>::infinity(), [here](double g, double d) { return d == here ? g : std::min(g, std::abs(d - here)); });
    const double size = std::ranges::max(m.coupling, {}, [](double c) { return std::abs(c); });
    const double first = std::min(1.0, 0.1 * gap / (1.0 + 2.0 * size) / std::max(std::abs(p), 1e-300));
    State start{{}, {here}, Vector(m.fixed.size())};
    start.vector.at(m.index) = 1.0;
    int left = kMostSteps;
    double begin = 0.0;  // the part of the line that is done
    while (left > 0) {
        // Up to a point; `target` is before a branch point that is known.
        const auto line = [&](double from, double to) { return [from, to, p](double u) { return p * (from + u * (to - from)); }; };
        const Path ray = followed(m, start, line(begin, 1.0), begin == 0.0 ? first : 1e-3, left);
        left -= ray.steps;
        if (ray.reached >= 1.0) {
            return ray.end;
        }
        // A branch point on the line: around it on a half circle, on the side of the smaller |arg p|.
        const double branch = begin + ray.reached * (1.0 - begin);
        const double radius = std::min(1e-3 * branch, 0.5 * std::abs(1.0 - branch));
        if (branch - radius <= begin || radius < 1e-7) {
            return std::nullopt;
        }
        const Path before = followed(m, start, line(begin, branch - radius), begin == 0.0 ? first : 1e-3, left);
        const Path around = followed(m, before.end, [&](double u) { return p * (branch - std::polar(radius, std::numbers::pi * u)); }, 0.01, left - before.steps);
        left -= before.steps + around.steps;
        if (before.reached < 1.0 || around.reached < 1.0) {
            return std::nullopt;
        }
        start = around.end;
        begin = branch + radius;
    }
    return std::nullopt;
}

// `shift` more rows stand before the first one than in the matrix of `near`.
auto normalized(WideComplexEigenpair pair, const State& near, std::size_t shift) -> Result<WideComplexEigenpair> {
    WideComplex sum;
    std::ranges::for_each(pair.vector, [&](const WideComplex& v) { sum += v * v; });
    WideComplex factor = WideComplex{1.0} / wide_sqrt(sum);
    WideComplex overlap;
    std::ranges::for_each(std::views::zip(pair.vector | std::views::drop(shift), near.vector), [&](const auto& t) { overlap += std::get<0>(t) * WideComplex{std::get<1>(t)}; });
    overlap *= factor;
    if (overlap.re.negative()) {
        factor = -factor;
        overlap = -overlap;
    }
    if (!factor.defined() || std::abs(overlap.rounded().value_or(Complex{}) - 1.0) > 1e-3) {
        return make_error<WideComplexEigenpair>(MathError::not_implemented);
    }
    std::ranges::for_each(pair.vector, [&](WideComplex& v) { v *= factor; });
    return pair;
}

}  // namespace

auto pencil_eigenpair(const std::function<WidePencil(std::size_t)>& make, const WideComplex& p, std::size_t rows) -> Result<WideComplexEigenpair> {
    if (!p.defined()) {
        return make_error<WideComplexEigenpair>(MathError::domain_error);
    }
    if (rows > kMostRows) {
        return make_error<WideComplexEigenpair>(MathError::not_implemented);
    }
    const WidePencil start = make(rows);
    if (!valid(start)) {
        return make_error<WideComplexEigenpair>(MathError::domain_error);
    }
    // M is real, so that the values for the conjugate of p are the conjugates.
    const bool below = p.im.negative();
    const WideComplex upper = below ? p.conj() : p;
    const auto near = continued(rounded(start), {upper.re.to_double(), upper.im.to_double()});
    if (!near) {
        return make_error<WideComplexEigenpair>(MathError::not_implemented);
    }
    const auto matrix = [&](const WidePencil& m) {
        WideComplexTridiagonal t;
        WideComplex coupling;
        for (const auto& [d, s, c] : std::views::zip(m.fixed, m.slope, m.coupling)) {
            t.below.push_back(coupling);
            t.diagonal.push_back(WideComplex{d} + upper * WideComplex{s});
            coupling = upper * WideComplex{c};
            t.above.push_back(coupling);
        }
        return t;
    };
    const auto finished = [below](WideComplexEigenpair pair) {
        if (below) {
            pair.value = pair.value.conj();
            std::ranges::for_each(pair.vector, [](WideComplex& v) { v = v.conj(); });
        }
        return pair;
    };
    WidePencil part = start;
    for (std::size_t size = rows; size <= kMostRows; size *= 2, part = make(size)) {
        auto pair = tridiagonal_refined(matrix(part), WideComplex{near->value}).and_then([&](WideComplexEigenpair v) { return normalized(std::move(v), *near, part.index - start.index); });
        const auto decayed = [&](const WideComplexEigenpair& v) { return v.vector.back().exponent() < -420 && (!part.both_ways || v.vector.front().exponent() < -420); };
        if (pair.transform(decayed).value_or(true)) {
            return std::move(pair).transform(finished);
        }
    }
    return make_error<WideComplexEigenpair>(MathError::not_implemented);
}

}  // namespace nimblecas
