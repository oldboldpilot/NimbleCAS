// The implementation of nimblecas.convex_gauge.
// @author Olumuyiwa Oluwasanmi

module nimblecas.convex_gauge;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.lp;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using Q = BigRational;
using Value = std::optional<Expr>;

constexpr std::size_t kMostChoices = 20'000;

auto big(const Rational& q) -> Q {
    return Q::make(BigInt::from_i64(q.numerator()), BigInt::from_i64(q.denominator())).value_or(Q{});
}
auto dot(const RationalVector& a, const RationalVector& b) -> Q {
    return std::ranges::fold_left(std::views::zip_transform([](const Rational& p, const Rational& q) { return big(p).multiply(big(q)); }, a, b), Q{},
                                  [](const Q& s, const Q& t) { return s.add(t); });
}
auto exact(const Q& q) -> Result<Value> { return exact_expr(q).transform([](const Expr& e) { return Value{e}; }); }
auto shown(const std::optional<Q>& q) -> Result<Value> { return q ? exact(*q) : Result<Value>{std::nullopt}; }
auto root_of(const Q& q) -> Result<Value> {
    return exact_expr(q).and_then([](const Expr& e) { return real_form(Expr::apply("sqrt", {e})); }).transform([](const Expr& e) { return Value{e}; });
}
auto is_positive(const Rational& q) -> bool { return q.numerator() > 0; }

auto dimension_of(const std::vector<RationalVector>& rows) -> Result<std::size_t> {
    const bool even = !rows.empty() && !rows.front().empty() && std::ranges::all_of(rows, [&](const RationalVector& r) { return r.size() == rows.front().size(); });
    return even ? Result<std::size_t>{rows.front().size()} : make_error<std::size_t>(MathError::domain_error);
}
auto row(const Matrix& m, std::size_t i) -> RationalVector {
    return std::views::iota(0UZ, m.cols()) | std::views::transform([&](std::size_t j) { return m.at(i, j); }) | std::ranges::to<RationalVector>();
}
// Sylvester's criterion.
auto is_positive_definite(const Matrix& m) -> Result<bool> {
    return try_fold(std::views::iota(1UZ, m.rows() + 1), true, [&](bool so_far, std::size_t n) -> Result<bool> {
        if (!so_far) {
            return false;
        }
        std::vector<RationalVector> rows;
        for (const std::size_t i : std::views::iota(0UZ, n)) {
            rows.push_back(row(m, i));
            rows.back().resize(n, Rational::from_int(0));
        }
        return Matrix::from_rows(std::move(rows)).and_then([](const Matrix& corner) { return corner.determinant(); }).transform(is_positive);
    });
}

// The dimension of a proper body.
auto checked(const ConvexBody& body) -> Result<std::size_t> {
    const Result<std::size_t> refused = make_error<std::size_t>(MathError::domain_error);
    return std::visit(
        [&]<class T>(const T& b) -> Result<std::size_t> {
            if constexpr (std::same_as<T, HalfSpaces>) {
                const bool fits = b.rows.size() == b.bounds.size() && std::ranges::all_of(b.bounds, [](const Rational& q) { return q.numerator() >= 0; });
                return fits ? dimension_of(b.rows) : refused;
            } else if constexpr (std::same_as<T, PointHull>) {
                return dimension_of(b.points);
            } else if constexpr (std::same_as<T, QuadricBody>) {
                const auto turned = b.form.transpose();
                if (!b.form.is_square() || b.form.rows() == 0 || !turned || !(*turned == b.form)) {
                    return refused;
                }
                return is_positive_definite(b.form).and_then([&](bool yes) { return yes ? Result<std::size_t>{b.form.rows()} : refused; });
            } else {
                return b.dimension > 0 && (!b.exponent || b.exponent->numerator() >= b.exponent->denominator()) ? Result<std::size_t>{b.dimension} : refused;
            }
        },
        body);
}
auto checked(const ConvexBody& body, const RationalVector& x) -> Result<std::size_t> {
    return checked(body).and_then([&](std::size_t n) { return n == x.size() ? Result<std::size_t>{n} : make_error<std::size_t>(MathError::domain_error); });
}

auto negated(const RationalVector& v) -> Result<RationalVector> {
    return try_transform(v, [](const Rational& q) { return q.negate(); });
}
// max {x . y : rows x <= bounds} over all x, each split into a positive and a negative part.
auto greatest(const HalfSpaces& body, const RationalVector& y) -> Result<std::optional<Q>> {
    const auto doubled = [](const RationalVector& v) {
        return negated(v).transform([&](const RationalVector& minus) {
            RationalVector out = v;
            out.append_range(minus);
            return out;
        });
    };
    return zip_results(try_transform(body.rows, doubled), doubled(y))
        .and_then([&](const auto& parts) { return maximize(std::get<0>(parts), body.bounds, std::get<1>(parts)); })
        .transform([](const LpSolution& s) { return s.status == LpStatus::unbounded ? std::nullopt : std::optional{big(s.value)}; });
}

auto norm(const RationalVector& x, const std::optional<Rational>& p) -> Result<Value> {
    const auto sizes = x | std::views::transform([](const Rational& q) { return big(q).sign() < 0 ? big(q).negate() : big(q); }) | std::ranges::to<std::vector<Q>>();
    const Q most = std::ranges::fold_left(sizes, Q{}, [](const Q& a, const Q& b) { return a < b ? b : a; });
    if (!p || most.is_zero()) {
        return exact(most);
    }
    if (*p == Rational::from_int(1)) {
        return exact(std::ranges::fold_left(sizes, Q{}, [](const Q& a, const Q& b) { return a.add(b); }));
    }
    if (*p == Rational::from_int(2)) {
        return root_of(dot(x, x));
    }
    // With the largest entry in front the numbers stay small, and the norm of a single entry is rational.
    return zip_results(exact_expr(*p), Rational::from_int(1).divide(*p).and_then([](const Rational& q) { return exact_expr(q); }), exact_expr(most)).and_then([&](const auto& parts) {
        const auto& [power, root, front] = parts;
        return try_transform(sizes, [&](const Q& q) { return q.divide(most).and_then([](const Q& s) { return exact_expr(s); }).transform([&](const Expr& e) { return e == Expr::integer(0) ? e : Expr::power(e, power); }); })
            .and_then([](const std::vector<Expr>& terms) { return real_form(Expr::sum(terms)); })
            .and_then([&](const Expr& sum) { return real_form(front * Expr::power(sum, root)); })
            .transform([](const Expr& e) { return Value{e}; });
    });
}
auto dual(const std::optional<Rational>& p) -> Result<std::optional<Rational>> {
    const Rational one = Rational::from_int(1);
    if (!p) {
        return std::optional{one};
    }
    if (*p == one) {
        return std::optional<Rational>{};
    }
    return p->subtract(one).and_then([&](const Rational& q) { return p->divide(q); }).transform([](const Rational& q) { return std::optional{q}; });
}
auto quadratic_form(const Matrix& m, const RationalVector& x) -> Q {
    Q sum;
    for (const auto& [i, value] : std::views::zip(std::views::iota(0UZ, m.rows()), x)) {
        sum = sum.add(big(value).multiply(dot(row(m, i), x)));
    }
    return sum;
}
auto with_ones(const std::vector<RationalVector>& rows) -> HalfSpaces { return {rows, RationalVector(rows.size(), Rational::from_int(1))}; }

auto is_bounded(const HalfSpaces& body, std::size_t n) -> Result<bool> {
    return try_fold(std::views::iota(0UZ, 2 * n), true, [&](bool so_far, std::size_t k) -> Result<bool> {
        if (!so_far) {
            return false;
        }
        RationalVector direction(n, Rational::from_int(0));
        direction.at(k / 2) = Rational::from_int(k % 2 == 0 ? 1 : -1);
        return greatest(body, direction).transform([](const auto& v) { return v.has_value(); });
    });
}
// Whether -v is in the hull for every point v.
auto is_symmetric(const PointHull& hull) -> Result<bool> {
    const HalfSpaces polar = with_ones(hull.points);
    return try_fold(hull.points, true, [&](bool so_far, const RationalVector& p) -> Result<bool> {
        return so_far ? negated(p).and_then([&](const RationalVector& minus) { return greatest(polar, minus); }).transform([](const auto& v) { return v && *v <= Q::from_int(1); }) : Result<bool>{false};
    });
}
auto scaled_rows(const HalfSpaces& b) -> Result<PointHull> {
    return try_transform(std::views::zip(b.rows, b.bounds), [](const auto& item) {
               const auto& [a, bound] = item;
               return try_transform(a, [&](const Rational& q) { return q.divide(bound); });
           }).transform([](std::vector<RationalVector> points) { return PointHull{std::move(points)}; });
}

}  // namespace

auto minkowski_gauge(const ConvexBody& body, const RationalVector& x) -> Result<std::optional<Expr>> {
    return checked(body, x).and_then([&](std::size_t) {
        return std::visit(
            [&]<class T>(const T& b) -> Result<Value> {
                if constexpr (std::same_as<T, HalfSpaces>) {
                    Q most;
                    for (const auto& [a, bound] : std::views::zip(b.rows, b.bounds)) {
                        const Q value = dot(a, x);
                        if (value.sign() > 0) {
                            const auto t = value.divide(big(bound));
                            if (!t) {
                                return Value{};
                            }
                            most = most < *t ? *t : most;
                        }
                    }
                    return exact(most);
                } else if constexpr (std::same_as<T, PointHull>) {
                    // The least total weight of points that makes x is, by duality, the greatest x . y on the polar set.
                    return greatest(with_ones(b.points), x).and_then(shown);
                } else if constexpr (std::same_as<T, QuadricBody>) {
                    return root_of(quadratic_form(b.form, x));
                } else {
                    return norm(x, b.exponent);
                }
            },
            body);
    });
}

auto support_value(const ConvexBody& body, const RationalVector& y) -> Result<std::optional<Expr>> {
    return checked(body, y).and_then([&](std::size_t) {
        return std::visit(
            [&]<class T>(const T& b) -> Result<Value> {
                if constexpr (std::same_as<T, HalfSpaces>) {
                    return greatest(b, y).and_then(shown);
                } else if constexpr (std::same_as<T, PointHull>) {
                    return minkowski_gauge(with_ones(b.points), y);
                } else if constexpr (std::same_as<T, QuadricBody>) {
                    return b.form.inverse().and_then([&](const Matrix& m) { return root_of(quadratic_form(m, y)); });
                } else {
                    return dual(b.exponent).and_then([&](const auto& q) { return norm(y, q); });
                }
            },
            body);
    });
}

auto polar_body(const ConvexBody& body) -> Result<ConvexBody> {
    return checked(body).and_then([&](std::size_t) {
        return std::visit(
            [&]<class T>(const T& b) -> Result<ConvexBody> {
                if constexpr (std::same_as<T, HalfSpaces>) {
                    if (!std::ranges::all_of(b.bounds, is_positive)) {
                        return make_error<ConvexBody>(MathError::not_implemented);
                    }
                    return scaled_rows(b).transform([](const PointHull& hull) { return ConvexBody{hull}; });
                } else if constexpr (std::same_as<T, PointHull>) {
                    return ConvexBody{with_ones(b.points)};
                } else if constexpr (std::same_as<T, QuadricBody>) {
                    return b.form.inverse().transform([](const Matrix& m) { return ConvexBody{QuadricBody{m}}; });
                } else {
                    return dual(b.exponent).transform([&](const auto& q) { return ConvexBody{NormBall{b.dimension, q}}; });
                }
            },
            body);
    });
}

auto polytope_corners(const HalfSpaces& body) -> Result<std::vector<RationalVector>> {
    using Corners = std::vector<RationalVector>;
    const auto n = checked(ConvexBody{body});
    const auto bounded = n.and_then([&](std::size_t d) { return is_bounded(body, d); });
    if (!bounded || !*bounded) {
        return make_error<Corners>(bounded ? MathError::domain_error : bounded.error());
    }
    // A bounded polytope has more rows than dimensions.
    const std::size_t m = body.rows.size();
    double choices = 1.0;
    for (std::size_t k = 0; k < *n; ++k) {
        choices *= static_cast<double>(m - k) / static_cast<double>(k + 1);
    }
    if (choices > static_cast<double>(kMostChoices)) {
        return make_error<Corners>(MathError::not_implemented);
    }
    // Every corner solves n of the rows as equations.
    Corners out;
    std::vector<int> chosen(m, 0);
    std::ranges::fill(chosen | std::views::take(*n), 1);
    do {
        Corners rows;
        std::vector<RationalVector> right;
        for (const auto& [on, a, bound] : std::views::zip(chosen, body.rows, body.bounds)) {
            if (on == 1) {
                rows.push_back(a);
                right.push_back({bound});
            }
        }
        const auto corner = zip_results(Matrix::from_rows(std::move(rows)), Matrix::from_rows(std::move(right))).and_then([](const auto& s) { return std::get<0>(s).solve(std::get<1>(s)); });
        if (!corner) {
            if (corner.error() != MathError::domain_error) {
                return make_error<Corners>(corner.error());
            }
            continue;  // dependent rows
        }
        auto x = std::views::iota(0UZ, *n) | std::views::transform([&](std::size_t i) { return corner->at(i, 0); }) | std::ranges::to<RationalVector>();
        if (std::ranges::all_of(std::views::zip(body.rows, body.bounds), [&](const auto& item) { return dot(std::get<0>(item), x) <= big(std::get<1>(item)); })) {
            out.push_back(std::move(x));
        }
    } while (std::ranges::prev_permutation(chosen).found);
    std::ranges::sort(out, [](const RationalVector& a, const RationalVector& b) { return std::ranges::lexicographical_compare(a, b, {}, big, big); });
    const auto repeated = std::ranges::unique(out);
    out.erase(repeated.begin(), repeated.end());
    return out;
}

auto hull_facets(const PointHull& body) -> Result<HalfSpaces> {
    return checked(ConvexBody{body}).and_then([&](std::size_t) { return polytope_corners(with_ones(body.points)); }).transform(with_ones);
}

auto is_norm_gauge(const ConvexBody& body) -> Result<bool> {
    return checked(body).and_then([&](std::size_t n) {
        return std::visit(
            [&]<class T>(const T& b) -> Result<bool> {
                const auto if_bounded = [&](const HalfSpaces& h, const PointHull& points) {
                    return is_bounded(h, n).and_then([&](bool yes) { return yes ? is_symmetric(points) : Result<bool>{false}; });
                };
                if constexpr (std::same_as<T, HalfSpaces>) {
                    // The polar set is symmetric exactly when the set is.
                    return std::ranges::all_of(b.bounds, is_positive) ? scaled_rows(b).and_then([&](const PointHull& polar) { return if_bounded(b, polar); }) : Result<bool>{false};
                } else if constexpr (std::same_as<T, PointHull>) {
                    return if_bounded(with_ones(b.points), b);
                } else {
                    return true;
                }
            },
            body);
    });
}

auto gauge_from_membership(const std::function<bool(std::span<const double>)>& contains, std::span<const double> x) -> Result<GaugeBounds> {
    const auto holds = [&](double t) { return contains(x | std::views::transform([&](double v) { return v * t; }) | std::ranges::to<std::vector<double>>()); };
    if (!contains || x.empty() || !std::ranges::all_of(x, [](double v) { return std::isfinite(v); }) || !holds(0.0)) {
        return make_error<GaugeBounds>(MathError::domain_error);
    }
    if (holds(1e12)) {
        return GaugeBounds{0.0, 1e-12};
    }
    if (!holds(1e-12)) {
        return make_error<GaugeBounds>(MathError::not_converged);
    }
    double in = 1e-12;
    double out = 1e12;
    while (out - in > 5e-13 * in) {
        const double middle = out > 4.0 * in ? std::sqrt(in * out) : in + 0.5 * (out - in);
        (holds(middle) ? in : out) = middle;
    }
    return GaugeBounds{1.0 / out, 1.0 / in};
}

}  // namespace nimblecas
