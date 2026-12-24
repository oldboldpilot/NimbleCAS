// The implementation of nimblecas.conformal_maps.
// @author Olumuyiwa Oluwasanmi

module nimblecas.conformal_maps;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.symbolic;
import nimblecas.quadrature;
import nimblecas.nlsolve;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using std::numbers::pi;

// Exact numbers whose first error stays with everything made of them.
struct Exact {
    Result<Complex> r;
    Exact(const Complex& c) : r(c) {}
    Exact(Result<Complex> c) : r(std::move(c)) {}
    Exact(std::int64_t n) : r(Complex::from_int(n)) {}
};
template <class F>
auto combined(const Exact& a, const Exact& b, F f) -> Exact {
    return a.r.and_then([&](const Complex& x) { return b.r.and_then([&](const Complex& y) { return f(x, y); }); });
}
auto operator+(const Exact& a, const Exact& b) -> Exact {
    return combined(a, b, [](const Complex& x, const Complex& y) { return x.add(y); });
}
auto operator-(const Exact& a, const Exact& b) -> Exact {
    return combined(a, b, [](const Complex& x, const Complex& y) { return x.subtract(y); });
}
auto operator*(const Exact& a, const Exact& b) -> Exact {
    return combined(a, b, [](const Complex& x, const Complex& y) { return x.multiply(y); });
}
auto operator/(const Exact& a, const Exact& b) -> Exact {
    return combined(a, b, [](const Complex& x, const Complex& y) { return x.divide(y); });
}
auto conj(const Exact& a) -> Exact { return a.r.and_then([](const Complex& x) { return x.conjugate(); }); }
auto norm(const Exact& a) -> Exact { return a * conj(a); }
auto real(const Rational& q) -> Exact { return Complex::from_real(q); }

auto as_point(const Exact& e) -> Result<SpherePoint> {
    return e.r.transform([](const Complex& c) { return SpherePoint{c}; });
}
auto real_part(const Exact& e) -> Result<Rational> {
    return e.r.transform([](const Complex& c) { return c.real(); });
}

// The difference p - q, where a factor with infinity is 1: such factors stand above and below in pairs.
auto gap(const SpherePoint& p, const SpherePoint& q) -> Exact { return p && q ? Exact(*p) - Exact(*q) : Exact(p || q ? 1 : 0); }

auto number(const Rational& q) -> double { return static_cast<double>(q.numerator()) / static_cast<double>(q.denominator()); }
auto number(const Complex& c) -> C { return {number(c.real()), number(c.imag())}; }
auto expression(const Complex& c) -> Result<Expr> {
    return exact_expr(c.real()).and_then([&](const Expr& re) {
        return exact_expr(c.imag()).transform([&](const Expr& im) { return re + Expr::symbol("i") * im; });
    });
}

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

auto distinct(const std::array<SpherePoint, 3>& p) -> bool {
    return !(p[0] == p[1]) && !(p[1] == p[2]) && !(p[0] == p[2]);
}

}  // namespace

// --- The sphere ---------------------------------------------------------------------------

auto to_sphere(const SpherePoint& point) -> Result<SphereCoordinates> {
    if (!point) {
        return SphereCoordinates{Rational{}, Rational{}, Rational::from_int(1)};
    }
    const Exact z(*point);
    const Exact size = norm(z);
    const Exact down = Exact(1) / (size + 1);
    const Exact flat = z * 2 * down;
    const Exact height = (size - 1) * down;
    return zip_results(flat.r, height.r).transform([](const auto& parts) {
        const auto& [xy, h] = parts;
        return SphereCoordinates{xy.real(), xy.imag(), h.real()};
    });
}

auto from_sphere(const SphereCoordinates& p) -> Result<SpherePoint> {
    const Exact flat = Complex::make(p.x, p.y);
    const Exact height = real(p.z);
    return (norm(flat) + height * height).r.and_then([&](const Complex& size) -> Result<SpherePoint> {
        if (!(size == Complex::from_int(1))) {
            return make_error<SpherePoint>(MathError::domain_error);
        }
        return p.z == Rational::from_int(1) ? Result<SpherePoint>{SpherePoint{}} : as_point(flat / (Exact(1) - height));
    });
}

auto chordal_distance_squared(const SpherePoint& p, const SpherePoint& q) -> Result<Rational> {
    const auto weight = [](const SpherePoint& s) { return s ? norm(*s) + 1 : Exact(1); };
    return real_part(Exact(4) * norm(gap(p, q)) / (weight(p) * weight(q)));
}

auto cross_ratio(const SpherePoint& z1, const SpherePoint& z2, const SpherePoint& z3, const SpherePoint& z4) -> Result<SpherePoint> {
    const std::array<SpherePoint, 4> z{z1, z2, z3, z4};
    if (std::ranges::any_of(z, [&](const SpherePoint& p) { return std::ranges::count(z, p) > 2; })) {
        return make_error<SpherePoint>(MathError::domain_error);
    }
    const Exact top = gap(z1, z3) * gap(z2, z4);
    const Exact bottom = gap(z2, z3) * gap(z1, z4);
    return bottom.r.and_then([&](const Complex& b) { return b.is_zero() ? Result<SpherePoint>{SpherePoint{}} : as_point(top / bottom); });
}

// --- Moebius maps -----------------------------------------------------------------------------

auto to_string(MoebiusKind kind) -> std::string_view {
    switch (kind) {
        case MoebiusKind::identity: return "identity";
        case MoebiusKind::parabolic: return "parabolic";
        case MoebiusKind::elliptic: return "elliptic";
        case MoebiusKind::hyperbolic: return "hyperbolic";
        case MoebiusKind::loxodromic: return "loxodromic";
    }
    return "unknown";
}

auto MoebiusMap::make(const Complex& a, const Complex& b, const Complex& c, const Complex& d) -> Result<MoebiusMap> {
    return (Exact(a) * d - Exact(b) * c).r.and_then([&](const Complex& det) {
        return det.is_zero() ? make_error<MoebiusMap>(MathError::domain_error) : Result<MoebiusMap>{MoebiusMap(a, b, c, d)};
    });
}

namespace {
auto made(const Exact& a, const Exact& b, const Exact& c, const Exact& d) -> Result<MoebiusMap> {
    return zip_results(a.r, b.r, c.r, d.r).and_then([](const auto& m) {
        const auto& [p, q, r, s] = m;
        return MoebiusMap::make(p, q, r, s);
    });
}
// The map that takes p[0], p[1], p[2] to 0, 1, infinity.
auto to_standard(const std::array<SpherePoint, 3>& p) -> Result<MoebiusMap> {
    const Exact up = gap(p[1], p[2]);
    const Exact down = gap(p[1], p[0]);
    return made(p[0] ? up : Exact(0), p[0] ? Exact(0) - up * *p[0] : up, p[2] ? down : Exact(0), p[2] ? Exact(0) - down * *p[2] : down);
}
}  // namespace

auto MoebiusMap::through(const std::array<SpherePoint, 3>& from, const std::array<SpherePoint, 3>& to) -> Result<MoebiusMap> {
    if (!distinct(from) || !distinct(to)) {
        return make_error<MoebiusMap>(MathError::domain_error);
    }
    return to_standard(from).and_then([&](const MoebiusMap& f) {
        return to_standard(to).and_then([](const MoebiusMap& g) { return g.inverse(); }).and_then([&](const MoebiusMap& g) { return g.compose(f); });
    });
}

auto MoebiusMap::coefficients() const -> std::array<Complex, 4> { return {a_, b_, c_, d_}; }

auto MoebiusMap::apply(const SpherePoint& z) const -> Result<SpherePoint> {
    const Exact top = z ? Exact(a_) * *z + b_ : Exact(a_);
    const Exact bottom = z ? Exact(c_) * *z + d_ : Exact(c_);
    return bottom.r.and_then([&](const Complex& b) { return b.is_zero() ? Result<SpherePoint>{SpherePoint{}} : as_point(top / bottom); });
}

auto MoebiusMap::compose(const MoebiusMap& inner) const -> Result<MoebiusMap> {
    const Exact a(a_);
    const Exact b(b_);
    const Exact c(c_);
    const Exact d(d_);
    return made(a * inner.a_ + b * inner.c_, a * inner.b_ + b * inner.d_, c * inner.a_ + d * inner.c_, c * inner.b_ + d * inner.d_);
}

auto MoebiusMap::inverse() const -> Result<MoebiusMap> { return made(d_, Exact(0) - b_, Exact(0) - c_, a_); }

auto MoebiusMap::same_map(const MoebiusMap& other) const -> Result<bool> {
    // Proportional: every 2 x 2 minor of the two rows of coefficients is 0.
    const auto p = coefficients();
    const auto q = other.coefficients();
    return try_find_first(std::views::iota(0UZ, p.size()), [&](std::size_t i) -> Result<std::optional<bool>> {
        return try_find_first(std::views::iota(i + 1, std::max<std::size_t>(i + 1, p.size())), [&](std::size_t j) -> Result<std::optional<std::optional<bool>>> {
            return ((Exact(p[i]) * q[j] - Exact(p[j]) * q[i]).r).and_then([&](const auto& minor) -> Result<std::optional<std::optional<bool>>> {
                if (!minor.is_zero()) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto settled) -> Result<std::optional<bool>> {
            if (settled) {
                return *std::move(settled);
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<bool> {
        if (decided) {
            return *std::move(decided);
        }
        return true;
    });
}

auto MoebiusMap::kind() const -> Result<MoebiusKind> {
    if (b_.is_zero() && c_.is_zero() && a_ == d_) {
        return MoebiusKind::identity;
    }
    const Exact trace = Exact(a_) + d_;
    const Exact det = Exact(a_) * d_ - Exact(b_) * c_;
    return zip_results((trace * trace / det).r, (trace * trace / det - 4).r).transform([](const auto& parts) {
        const auto& [s, beyond] = parts;
        if (!s.is_real() || s.real().numerator() < 0) {
            return MoebiusKind::loxodromic;
        }
        const auto sign = beyond.real().numerator();
        return sign == 0 ? MoebiusKind::parabolic : sign < 0 ? MoebiusKind::elliptic : MoebiusKind::hyperbolic;
    });
}

auto MoebiusMap::fixed_points() const -> Result<std::vector<std::optional<Expr>>> {
    using Points = std::vector<std::optional<Expr>>;
    return kind().and_then([&](MoebiusKind k) -> Result<Points> {
        if (k == MoebiusKind::identity) {
            return Points{};
        }
        const Exact spread = Exact(a_) - d_;
        if (c_.is_zero()) {
            if (k == MoebiusKind::parabolic) {
                return Points{std::nullopt};
            }
            return (Exact(0) - Exact(b_) / spread).r.and_then(expression).and_then(cartesian_form).transform([](const Expr& p) { return Points{std::nullopt, p}; });
        }
        return zip_results(spread.r.and_then(expression), (spread * spread + Exact(4) * b_ * c_).r.and_then(expression), (Exact(2) * c_).r.and_then(expression))
            .and_then([&](const auto& parts) {
                const auto& [middle, square, down] = parts;
                const Expr root = Expr::apply("sqrt", {square});
                return cartesian_form((middle + root) / down).and_then([&](const Expr& first) -> Result<Points> {
                    if (k == MoebiusKind::parabolic) {
                        return Points{first};
                    }
                    return cartesian_form((middle - root) / down).transform([&](const Expr& second) { return Points{first, second}; });
                });
            });
    });
}

auto MoebiusMap::multiplier() const -> Result<std::complex<double>> {
    return kind().and_then([&](MoebiusKind k) -> Result<C> {
        if (k == MoebiusKind::identity || k == MoebiusKind::parabolic) {
            return C{1.0, 0.0};
        }
        if (c_.is_zero()) {
            return (Exact(d_) / a_).r.transform([](const Complex& m) { return number(m); });
        }
        // det / (c z + d)^2 with c z + d = (a + d + root) / 2.
        const Exact spread = Exact(a_) - d_;
        return zip_results((spread * spread + Exact(4) * b_ * c_).r, (Exact(a_) + d_).r, (Exact(a_) * d_ - Exact(b_) * c_).r)
            .transform([](const auto& parts) {
                const auto& [square, trace, det] = parts;
                const C down = (number(trace) + std::sqrt(number(square))) / 2.0;
                return number(det) / (down * down);
            });
    });
}

auto MoebiusMap::image(const CircleOrLine& circle) const -> Result<CircleOrLine> {
    const Exact a = real(circle.a);
    const Exact b(circle.b);
    const Exact c = real(circle.c);
    return (norm(b) - a * c).r.and_then([&](const Complex& size) -> Result<CircleOrLine> {
        if (size.real().numerator() <= 0) {
            return make_error<CircleOrLine>(MathError::domain_error);
        }
        // The form v* H v with H = (a b; conj b, c) and v = (z, 1), with the inverse map put in for v.
        const Exact p(d_);
        const Exact q = Exact(0) - b_;
        const Exact r = Exact(0) - c_;
        const Exact s(a_);
        const auto form = [&](const Exact& u1, const Exact& u2, const Exact& v1, const Exact& v2) {
            return conj(u1) * (a * v1 + b * v2) + conj(u2) * (conj(b) * v1 + c * v2);
        };
        return zip_results(form(p, r, p, r).r, form(p, r, q, s).r, form(q, s, q, s).r).transform([](const auto& h) {
            const auto& [h11, h12, h22] = h;
            return CircleOrLine{h11.real(), h12, h22.real()};
        });
    });
}

// --- Joukowski -------------------------------------------------------------------------------

auto joukowski(std::complex<double> z, double c) -> Result<std::complex<double>> {
    const C w = z == 0.0 ? C{std::nan(""), 0.0} : z + c * (c / z);
    return finite(z) && std::isfinite(c) && finite(w) ? Result<C>{w} : make_error<C>(MathError::domain_error);
}

auto joukowski_inverse(std::complex<double> w, double c) -> Result<std::complex<double>> {
    if (!finite(w) || !std::isfinite(c)) {
        return make_error<C>(MathError::domain_error);
    }
    const double size = std::max({std::abs(w.real()), std::abs(w.imag()), std::abs(c)});
    if (size == 0.0) {
        return make_error<C>(MathError::domain_error);  // z^2 = 0
    }
    // Two roots, so that neither a square nor the cut of one root is in the way.
    const C u = w / size;
    const double k = 2.0 * (c / size);
    const C root = std::sqrt(u - k) * std::sqrt(u + k);
    const C first = (u + root) / 2.0;
    const C second = (u - root) / 2.0;
    const double a = std::abs(first);
    const double b = std::abs(second);
    const bool equal = std::abs(a - b) <= 1e-15 * (a + b);
    const C z = size * (equal ? (first.imag() >= second.imag() ? first : second) : a > b ? first : second);
    return finite(z) ? Result<C>{z} : make_error<C>(MathError::domain_error);
}

auto joukowski_profile(std::complex<double> centre, double c, std::size_t n) -> Result<std::vector<std::complex<double>>> {
    const double radius = std::abs(C{c, 0.0} - centre);
    if (n < 3 || n > 1'000'000 || !finite(centre) || !std::isfinite(c) || !(c > 0.0) || !std::isfinite(radius) ||
        std::abs(C{-c, 0.0} - centre) > radius * (1.0 + 1e-12)) {
        return make_error<std::vector<C>>(MathError::domain_error);
    }
    const double start = std::arg(C{c, 0.0} - centre);
    return try_transform(std::views::iota(std::size_t{0}, n), [&](std::size_t k) {
        return joukowski(k == 0 ? C{c, 0.0} : centre + std::polar(radius, start + 2 * pi * static_cast<double>(k) / static_cast<double>(n)), c);
    });
}

// --- Schwarz and Christoffel ----------------------------------------------------------------------

namespace {

constexpr std::size_t kRulePoints = 16;

// Whether the closed segments a b and c d meet.
auto segments_meet(C a, C b, C c, C d) -> bool {
    const auto side = [](C p, C q, C r) { return ((q - p) * std::conj(r - p)).imag(); };
    const auto opposite = [](double u, double v) { return (u <= 0.0 && v >= 0.0) || (u >= 0.0 && v <= 0.0); };
    const auto apart = [](double a0, double a1, double b0, double b1) { return std::max(a0, a1) < std::min(b0, b1) || std::max(b0, b1) < std::min(a0, a1); };
    return opposite(side(a, b, c), side(a, b, d)) && opposite(side(c, d, a), side(c, d, b)) && !apart(a.real(), b.real(), c.real(), d.real()) &&
           !apart(a.imag(), b.imag(), c.imag(), d.imag());
}

// The turns at the corners over pi, or nothing for a polygon that is not simple and counter-clockwise.
auto turns_of(std::span<const C> w) -> std::optional<std::vector<double>> {
    const std::size_t n = w.size();
    const auto next = [&](std::size_t k) { return k + 1 == n ? 0 : k + 1; };
    std::vector<double> turns(n);
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t after = next(k);
        const std::size_t last = next(after);
        const C out = w[last] - w[after];
        const C in = w[after] - w[k];
        const double turn = std::arg(out / in) / pi;
        if (in == 0.0 || out == 0.0 || std::abs(turn) < 1e-9 || std::abs(turn) > 1.0 - 1e-9) {
            return std::nullopt;
        }
        turns[after] = turn;
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t k = j + 2; k < n; ++k) {
            const std::size_t ends = next(j);
            const std::size_t other = next(k);
            if (other != j && segments_meet(w[j], w[ends], w[k], w[other])) {
                return std::nullopt;
            }
        }
    }
    return std::abs(std::ranges::fold_left(turns, 0.0, std::plus{}) - 2.0) < 1e-6 ? std::optional{turns} : std::nullopt;
}

// The angles of the points on the circle: the last three are pi, 3 pi/2 and 2 pi, and the others divide
// (0, pi) in the ratios given by the free variables.
auto angles_of(std::span<const double> free, std::size_t n) -> std::vector<double> {
    std::vector<double> gaps{1.0};
    for (const double y : free) {
        gaps.push_back(gaps.back() * std::exp(std::clamp(y, -60.0, 60.0)));
    }
    const double total = std::ranges::fold_left(gaps, 0.0, std::plus{});
    std::vector<double> angles;
    double sum = 0.0;
    for (const double g : gaps | std::views::take(n - 3)) {
        sum += g;
        angles.push_back(pi * sum / total);
    }
    angles.append_range(std::array{pi, 1.5 * pi, 2 * pi});
    return angles;
}

}  // namespace

auto SchwarzChristoffel::product(std::complex<double> z, std::optional<std::size_t> without) const -> std::complex<double> {
    C sum{};
    for (std::size_t k = 0; k < prevertices_.size(); ++k) {
        if (k != without) {
            sum += powers_[k] * std::log(1.0 - z / prevertices_[k]);
        }
    }
    return std::exp(sum);
}

// From a corner or a point that is none to a point that is no corner, in pieces that are at most half as
// long as the distance of their start from the nearest other corner.
auto SchwarzChristoffel::integral(std::complex<double> from, std::optional<std::size_t> corner, std::complex<double> to) const
    -> std::complex<double> {
    C sum{};
    C at = from;
    auto singular = corner;
    for (int piece = 0; piece < 200 && at != to; ++piece) {
        double nearest = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < prevertices_.size(); ++k) {
            nearest = k == singular ? nearest : std::min(nearest, std::abs(prevertices_[k] - at));
        }
        const double length = std::abs(to - at);
        nearest /= 2.0;
        const C end = nearest >= length ? to : at + (to - at) * (nearest / length);
        const C half = (end - at) / 2.0;
        const Rule& rule = singular ? rules_.at(*singular) : rules_.back();
        C part{};
        for (const auto& [x, w] : std::views::zip(rule.nodes, rule.weights)) {
            part += w * product(at + half * (1.0 + x), singular);
        }
        if (singular) {
            const double power = powers_.at(*singular);
            part *= std::exp(power * std::log((1.0 - end / at) / 2.0));
        }
        sum += half * part;
        at = end;
        singular = std::nullopt;
    }
    return sum;
}

auto SchwarzChristoffel::make(std::span<const std::complex<double>> vertices) -> Result<SchwarzChristoffel> {
    const std::size_t n = vertices.size();
    if (n < 3 || n > 12 || !std::ranges::all_of(vertices, [](C w) { return finite(w) && std::abs(w) < 1e100; })) {
        return make_error<SchwarzChristoffel>(MathError::domain_error);
    }
    const auto turns = turns_of(vertices);
    if (!turns) {
        return make_error<SchwarzChristoffel>(MathError::domain_error);
    }
    SchwarzChristoffel map;
    map.vertices_.assign_range(vertices);
    return try_for_each(*turns, [&](const double t) -> Result<void> {
        map.powers_.push_back(-t);
        return gauss_jacobi(kRulePoints, 0.0, -t).transform([&](const auto& rule) { map.rules_.push_back({rule.nodes, rule.weights}); });
    }).and_then([&] { return gauss_legendre(kRulePoints); }).and_then([&](const auto& plain) -> Result<SchwarzChristoffel> {
        map.rules_.push_back({plain.nodes, plain.weights});
        const auto place = [&](std::span<const double> free) {
            map.prevertices_ = angles_of(free, n) | std::views::transform([](double a) { return std::polar(1.0, a); }) | std::ranges::to<std::vector<C>>();
            map.prevertices_.back() = 1.0;
        };
        const auto side = [&](std::size_t j, std::size_t k) {
            const C a = map.prevertices_.at(j);
            const C b = map.prevertices_.at(k);
            const C middle = (a + b) / 2.0;
            return map.integral(a, j, middle) - map.integral(b, k, middle);
        };
        const auto length = [&](std::size_t j, std::size_t k) { return std::abs(map.vertices_.at(k) - map.vertices_.at(j)); };
        if (n > 3) {
            // The sides from the last corner to number 0, and on to number n - 3, in the ratios of the polygon.
            const nlsolve::ResidualFn residual = [&](std::span<const double> free) {
                place(free);
                const double unit = std::abs(side(n - 1, 0)) / length(n - 1, 0);
                std::vector<double> out;
                for (std::size_t k = 0; k + 3 < n; ++k) {
                    out.push_back(std::log(std::abs(side(k, k + 1)) / (unit * length(k, k + 1))));
                }
                return out;
            };
            const std::vector<double> start(n - 3, 0.0);
            const auto found = nlsolve::newton(residual, start, {.tol = 1e-12, .max_iter = 60, .central_diff = true});
            if (!found) {
                return make_error<SchwarzChristoffel>(MathError::not_converged);
            }
            place(found->x);  // the check below decides, not the stopping test
        } else {
            place({});
        }
        // Closer points than this lose the digits that the map needs. A distance that is not a number is refused, too.
        C last = map.prevertices_.back();
        for (const C p : map.prevertices_) {
            if (!(std::abs(p - last) > 1e-9)) {
                return make_error<SchwarzChristoffel>(MathError::not_converged);
            }
            last = p;
        }
        const C first = side(n - 1, 0);
        map.scale_ = (map.vertices_.front() - map.vertices_.back()) / first;
        const C one{1.0, 0.0};
        map.centre_ = map.vertices_.back() + map.scale_ * map.integral(one, n - 1, 0.0);
        double size = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            const C image = map.centre_ - map.scale_ * map.integral(map.prevertices_[k], k, 0.0);
            const double error = std::abs(image - map.vertices_[k]);
            if (!std::isfinite(error)) {
                return make_error<SchwarzChristoffel>(MathError::not_converged);
            }
            map.accuracy_ = std::max(map.accuracy_, error);
            size = std::max(size, length(0, k));
        }
        return map.accuracy_ <= 1e-8 * size ? Result<SchwarzChristoffel>{std::move(map)} : make_error<SchwarzChristoffel>(MathError::not_converged);
    });
}

auto SchwarzChristoffel::prevertices() const -> std::span<const std::complex<double>> { return prevertices_; }
auto SchwarzChristoffel::accuracy() const -> double { return accuracy_; }

auto SchwarzChristoffel::map(std::complex<double> z) const -> Result<std::complex<double>> {
    if (!finite(z) || std::abs(z) > 1.0 + 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    const auto distances = prevertices_ | std::views::transform([&](C p) { return std::abs(p - z); });
    const auto nearest = static_cast<std::size_t>(std::ranges::min_element(distances) - distances.begin());
    const C corner = prevertices_.at(nearest);
    if (std::abs(corner - z) < 1e-15) {
        return vertices_.at(nearest);
    }
    return std::abs(z) < std::abs(corner - z) ? centre_ + scale_ * integral(0.0, std::nullopt, z)
                                              : vertices_.at(nearest) + scale_ * integral(corner, nearest, z);
}

auto SchwarzChristoffel::derivative(std::complex<double> z) const -> Result<std::complex<double>> {
    return finite(z) && std::abs(z) < 1.0 ? Result<C>{scale_ * product(z, std::nullopt)} : make_error<C>(MathError::domain_error);
}

auto SchwarzChristoffel::inverse(std::complex<double> w) const -> Result<std::complex<double>> {
    if (!finite(w)) {
        return make_error<C>(MathError::domain_error);
    }
    // Newton's method, damped so that it stays in the disc, from the points of a net whose images are closest.
    const auto error_at = [&](C z) { return std::abs(map(z).value_or(C{1e300, 0.0}) - w); };
    std::vector<std::pair<double, std::pair<double, double>>> starts{{error_at(0.0), {0.0, 0.0}}};
    for (const double r : {0.35, 0.65, 0.85, 0.95, 0.99}) {
        for (int k = 0; k < 24; ++k) {
            const C z = std::polar(r, 2 * pi * k / 24);
            starts.push_back({error_at(z), {z.real(), z.imag()}});
        }
    }
    std::ranges::sort(starts);
    const double size = std::ranges::max(vertices_ | std::views::transform([&](C v) { return std::abs(v - centre_); }));
    for (const auto& [distance, place] : starts | std::views::take(12)) {
        C z{place.first, place.second};
        double error = distance;
        for (int step = 0; step < 60 && error > 1e-13 * size; ++step) {
            const C move = (w - map(z).value_or(w)) / (scale_ * product(z, std::nullopt));
            double part = 1.0;
            C next = z + move;
            double next_error = std::abs(next) < 1.0 ? error_at(next) : 1e300;
            while (next_error >= error && part > 1e-4) {
                part /= 2;
                next = z + part * move;
                next_error = std::abs(next) < 1.0 ? error_at(next) : 1e300;
            }
            if (next_error >= error) {
                break;
            }
            z = next;
            error = next_error;
        }
        if (error <= 1e-10 * size) {
            return z;
        }
    }
    return make_error<C>(MathError::not_converged);
}

}  // namespace nimblecas
