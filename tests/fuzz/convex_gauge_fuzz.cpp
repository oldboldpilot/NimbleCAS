// Fuzz tests for nimblecas.convex_gauge (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.convex_gauge;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto vectors(const Codes& c, std::size_t n) -> std::vector<RationalVector> {
    std::vector<RationalVector> out;
    for (const std::int64_t k : c) {
        if (out.empty() || out.back().size() == n) {
            out.emplace_back();
        }
        out.back().push_back(Rational::from_int(k));
    }
    out.back().resize(n, Rational::from_int(1));
    return out;
}
auto number(const Result<std::optional<Expr>>& r) -> std::optional<double> {
    if (!r) {
        return std::nullopt;
    }
    return *r ? eval_complex(**r, {}).transform([](std::complex<double> z) { return std::optional{z.real()}; }).value_or(std::nullopt) : std::optional{std::numeric_limits<double>::infinity()};
}
auto dot(const RationalVector& a, const RationalVector& b) -> double {
    double sum = 0.0;
    for (const auto& [p, q] : std::views::zip(a, b)) {
        sum += static_cast<double>(p.numerator()) / static_cast<double>(p.denominator()) * static_cast<double>(q.numerator()) / static_cast<double>(q.denominator());
    }
    return sum;
}
auto body(const Codes& c, std::int64_t kind, std::size_t n) -> ConvexBody {
    const auto points = vectors(c, n);
    switch (kind) {
        case 0: return PointHull{points};
        case 1: {
            RationalVector bounds;
            for (const auto& [i, p] : std::views::enumerate(points)) {
                bounds.push_back(Rational::from_int(i % 3 + 1));
            }
            return HalfSpaces{points, bounds};
        }
        case 2: {  // 1 + the sum of p p^T is positive definite
            std::vector<RationalVector> rows(n, RationalVector(n, Rational::from_int(0)));
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    std::int64_t sum = i == j ? 1 : 0;
                    for (const RationalVector& p : points) {
                        sum += p.at(i).numerator() * p.at(j).numerator();
                    }
                    rows.at(i).at(j) = Rational::from_int(sum);
                }
            }
            return QuadricBody{Matrix::from_rows(rows).value_or(Matrix::identity(n))};
        }
        default: return NormBall{n, c.front() == 0 ? std::nullopt : std::optional{Rational::make(std::abs(c.front()) + 1, 2).value_or(Rational::from_int(1))}};
    }
}

// Homogeneous, subadditive, x . y <= gauge(x) support(y), and the support function is the gauge of the polar set.
auto gauge_laws(const Codes& c, std::int64_t kind, const Codes& at) -> Verdict {
    const std::size_t n = at.size() / 2;
    const ConvexBody k = body(c, kind, n);
    const auto pair = vectors(at, n);
    const RationalVector& x = pair.front();
    const RationalVector& y = pair.at(1);
    RationalVector sum;
    RationalVector triple;
    for (const auto& [a, b] : std::views::zip(x, y)) {
        sum.push_back(Rational::from_int(a.numerator() + b.numerator()));
        triple.push_back(Rational::from_int(3 * a.numerator()));
    }
    const auto gx = number(minkowski_gauge(k, x));
    const auto gy = number(minkowski_gauge(k, y));
    const auto gs = number(minkowski_gauge(k, sum));
    const auto g3 = number(minkowski_gauge(k, triple));
    const auto hy = number(support_value(k, y));
    const auto polar = polar_body(k);
    const auto py = polar ? number(minkowski_gauge(*polar, y)) : std::nullopt;
    if (!gx || !gy || !gs || !g3 || !hy || !py) {
        return "no value";
    }
    const auto same = [](double a, double b) { return a == b || std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a)); };
    if (!same(*g3, 3.0 * *gx) || *gs > *gx + *gy + 1e-9 * (1.0 + *gs)) {
        return "homogeneous and subadditive";
    }
    if (!same(*hy, *py)) {
        return "the polar set";
    }
    return std::isfinite(*gx) && std::isfinite(*hy) && dot(x, y) > *gx * *hy + 1e-9 * (1.0 + std::abs(dot(x, y))) ? Verdict{"x . y above the product"} : fuzz::pass();
}
// The corners of a polytope have its support function, and a hull its facets' gauge.
auto conversions(const Codes& c, std::int64_t kind, const Codes& at) -> Verdict {
    const std::size_t n = at.size();
    const RationalVector x = vectors(at, n).front();
    const ConvexBody k = body(c, kind, n);
    if (kind == 1) {
        const auto corners = polytope_corners(std::get<HalfSpaces>(k));
        if (!corners) {
            const auto norm = is_norm_gauge(k);
            return norm == true ? Verdict{"a norm with an unbounded ball"} : fuzz::skip();
        }
        return support_value(PointHull{*corners}, x) == support_value(k, x) && minkowski_gauge(PointHull{*corners}, x) == minkowski_gauge(k, x) ? fuzz::pass() : Verdict{"corners"};
    }
    const auto facets = hull_facets(std::get<PointHull>(k));
    if (!facets) {
        return is_norm_gauge(k) == true ? Verdict{"a norm without facets"} : fuzz::skip();
    }
    return minkowski_gauge(*facets, x) == minkowski_gauge(k, x) && support_value(*facets, x) == support_value(k, x) ? fuzz::pass() : Verdict{"facets"};
}
// A set together with -K is symmetric; the gauge is a norm exactly when the points span.
auto symmetric(const Codes& c, std::int64_t extra) -> Verdict {
    auto points = vectors(c, 2);
    const std::size_t count = points.size();
    for (std::size_t i = 0; i < count; ++i) {
        points.push_back({Rational::from_int(-points.at(i).front().numerator()), Rational::from_int(-points.at(i).back().numerator())});
    }
    const auto rank = Matrix::from_rows(points).transform([](const Matrix& m) { return m.rank(); });
    if (rank && is_norm_gauge(PointHull{points}) != (*rank == 2)) {
        return "K and -K";
    }
    points.push_back({Rational::from_int(100 + extra), Rational::from_int(1)});
    return is_norm_gauge(PointHull{points}) == false ? fuzz::pass() : Verdict{"a far point on one side"};
}
auto bisection(const Codes& c, std::int64_t kind, const Codes& at) -> Verdict {
    const std::size_t n = at.size();
    const auto points = vectors(c, n);
    const RationalVector x = vectors(at, n).front();
    const auto inside = [&](std::span<const double> p) {
        return std::ranges::all_of(points, [&](const RationalVector& a) {
            double sum = 0.0;
            for (const auto& [s, v] : std::views::zip(a, p)) {
                sum += static_cast<double>(s.numerator()) * v;
            }
            return sum <= static_cast<double>(kind + 1);
        });
    };
    const auto direction = x | std::views::transform([](const Rational& q) { return static_cast<double>(q.numerator()); }) | std::ranges::to<std::vector<double>>();
    const auto b = gauge_from_membership(inside, direction);
    const auto exact = number(minkowski_gauge(HalfSpaces{points, RationalVector(points.size(), Rational::from_int(kind + 1))}, x));
    return b && exact && b->lower <= *exact * (1 + 1e-14) && *exact * (1 - 1e-14) <= b->upper && b->upper - b->lower <= 1e-12 * std::max(1.0, b->upper) ? fuzz::pass() : Verdict{"the bounds"};
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-4, 4);
    const auto kinds = fuzz::integers(0, 3);
    const auto polytopes = fuzz::integers(0, 1);
    return fuzz::Suite("convex_gauge", 100)
        .function("minkowski_gauge", gauge_laws, fuzz::vectors_of(small, 1, 15), kinds, fuzz::vectors_of(small, 6, 6))
        .function("support_value", gauge_laws, fuzz::vectors_of(small, 1, 10), kinds, fuzz::vectors_of(small, 4, 4))
        .function("polar_body", gauge_laws, fuzz::vectors_of(small, 1, 6), kinds, fuzz::vectors_of(small, 2, 2))
        .function("polytope_corners", conversions, fuzz::vectors_of(small, 6, 20), polytopes, fuzz::vectors_of(small, 2, 3))
        .function("hull_facets", conversions, fuzz::vectors_of(small, 6, 20), fuzz::integers(0, 0), fuzz::vectors_of(small, 2, 3))
        .function("is_norm_gauge", symmetric, fuzz::vectors_of(small, 2, 8), fuzz::integers(0, 9))
        .function("gauge_from_membership", bisection, fuzz::vectors_of(small, 2, 9), fuzz::integers(0, 3), fuzz::vectors_of(small, 2, 3))
        .run();
}
