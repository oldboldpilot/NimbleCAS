// The implementation of nimblecas.contour_integrals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.contour_integrals;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.quadrature;
import nimblecas.expr_operators;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;
import nimblecas.singularities;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using std::numbers::pi;

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto pi_symbol() -> Expr { return Expr::symbol("pi"); }
auto unit() -> Expr { return Expr::symbol("i"); }

auto line_piece(C from, C to) -> Contour::Piece { return {from, to, {}, 0.0, 0.0, 0.0}; }
auto arc_piece(C centre, double radius, double start, double sweep) -> Contour::Piece {
    return {centre + std::polar(radius, start), centre + std::polar(radius, start + sweep), centre, radius, start, sweep};
}

// A bound for |z| on the piece, and a scale for tolerances.
auto size_of(const Contour& contour) -> double {
    return std::ranges::fold_left(contour.pieces(), 0.0, [](double m, const Contour::Piece& p) {
        return std::max({m, std::abs(p.from), std::abs(p.to), std::abs(p.centre) + p.radius});
    });
}

auto distance_to_segment(C a, C b, C p) -> double {
    const double length = std::abs(b - a);
    const C direction = (b - a) / length;
    const double s = std::clamp((((p - a) / length) * std::conj(direction)).real(), 0.0, 1.0);
    return std::abs(p - a - s * (b - a));
}

// The turn of z - p along a straight line, and along an arc of less than half a turn: the turn along the
// chord, and a whole turn more when p lies between the chord and the arc.
auto turn_of_line(C a, C b, C p) -> double { return std::arg((b - p) / (a - p)); }
auto turn_of_arc(const Contour::Piece& arc, C p) -> double {
    const int parts = static_cast<int>(std::ceil(std::abs(arc.sweep) / 1.5));
    const double step = arc.sweep / parts;
    double sum = 0.0;
    for (int k = 0; k < parts; ++k) {
        const C a = arc.centre + std::polar(arc.radius, arc.start + k * step);
        const C b = arc.centre + std::polar(arc.radius, arc.start + (k + 1) * step);
        const auto side = [&](C q) { return ((q - a) * std::conj(b - a)).imag(); };
        const bool between = std::abs(p - arc.centre) < arc.radius && side(p) * side(arc.centre) < 0.0;
        const bool on_chord = std::abs(side(p)) <= 1e-14 * std::norm(b - a) && std::abs(p - arc.centre) < arc.radius;
        sum += on_chord ? std::copysign(pi, step) : turn_of_line(a, b, p) + (between ? std::copysign(2 * pi, step) : 0.0);
    }
    return sum;
}

auto on_contour(const Contour& contour, C p) -> bool {
    const double near = 1e-12 * (size_of(contour) + std::abs(p));
    return std::ranges::any_of(contour.pieces(), [&](const Contour::Piece& piece) {
        if (piece.radius == 0.0) {
            return distance_to_segment(piece.from, piece.to, p) <= near;
        }
        const C w = p - piece.centre;
        if (std::abs(std::abs(w) - piece.radius) > near) {
            return false;
        }
        const double along = std::remainder(std::arg(w) - piece.start - piece.sweep / 2, 2 * pi);
        return std::abs(along) <= std::abs(piece.sweep) / 2 + 1e-12;
    });
}

// --- The argument along a contour ---------------------------------------------------------

struct Sampler {
    const PlaneFunction& f;
    std::size_t budget = 200'000;
    std::function<void(C)> visit = [](C) {};

    [[nodiscard]] auto value(C z) -> Result<C> {
        if (budget == 0) {
            return make_error<C>(MathError::not_converged);
        }
        --budget;
        const C v = f(z);
        visit(z);
        return finite(v) && v != 0.0 ? Result<C>{v} : make_error<C>(MathError::domain_error);
    }

    // The turn of f between two parameters, halved until the parts turn little.
    [[nodiscard]] auto turn(const Contour::Piece& piece, double a, double b, C fa, C fb, int depth) -> Result<double> {
        const double middle = std::midpoint(a, b);
        return value(piece.at(middle)).and_then([&](C fm) -> Result<double> {
            const double left = std::arg(fm / fa);
            const double right = std::arg(fb / fm);
            // A function that changes much in size is not followed closely enough either.
            const double jump = std::abs(std::log(std::abs(fm / fa))) + std::abs(std::log(std::abs(fb / fm)));
            if (std::abs(left) < 0.7 && std::abs(right) < 0.7 && jump < 1.5) {
                return left + right;
            }
            if (depth == 0) {
                return make_error<double>(MathError::not_converged);
            }
            return turn(piece, a, middle, fa, fm, depth - 1).and_then([&](double l) {
                return turn(piece, middle, b, fm, fb, depth - 1).transform([&](double r) { return l + r; });
            });
        });
    }

    [[nodiscard]] auto turns(const Contour& contour, int parts) -> Result<int> {
        double sum = 0.0;
        return try_for_each(contour.pieces(), [&](const Contour::Piece& piece) -> Result<void> {
            // Parts of unequal length, so that a periodic function is not met at equal phases.
            const auto place = [&](int k) {
                const double s = static_cast<double>(k) / parts;
                return s + 0.3 * std::sin(2 * pi * s) / (2 * pi);
            };
            auto last = value(piece.at(0.0));
            int k = 1;
            return try_repeat([&] { return k <= parts && last; }, [&]() -> Result<void> {
                const auto next = value(piece.at(place(k)));
                return (next ? turn(piece, place(k - 1), place(k), *last, *next, 40) : make_error<double>(next.error())).transform([&](const auto& step) {
                    sum += step;
                    last = next;
                    ++k;
                });
            }).and_then([&] { return last.transform([](const auto&) {}); });
        }).and_then([&]() -> Result<int> {
            const double whole = std::round(sum / (2 * pi));
            return std::abs(sum / (2 * pi) - whole) < 0.01 ? Result<int>{static_cast<int>(whole)} : make_error<int>(MathError::not_converged);
        });
    }
};

auto counted(const PlaneFunction& f, const Contour& contour, const std::function<void(C)>& visit) -> Result<int> {
    if (!f || !contour.is_closed()) {
        return make_error<int>(MathError::domain_error);
    }
    const auto with = [&](int parts) { return Sampler{.f = f, .visit = visit}.turns(contour, parts); };
    return with(48).and_then([&](int a) {
        return with(131).and_then([&](int b) { return a == b ? Result<int>{a} : make_error<int>(MathError::not_converged); });
    });
}

// --- Real integrals -----------------------------------------------------------------------

auto is_rational_in(const Expr& e, const Expr& x) -> bool {
    if (free_of(e, x) || e == x) {
        return true;
    }
    const auto all = [&](const std::vector<Expr>& items) { return std::ranges::all_of(items, [&](const Expr& t) { return is_rational_in(t, x); }); };
    if (const auto s = get_ref<AddNode>(e.node().value)) {
        return all(s->get().terms);
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return all(m->get().factors);
    }
    const auto p = get_ref<PowerNode>(e.node().value);
    if (!p) {
        return false;
    }
    const auto c = get_ref<ConstantNode>(p->get().exponent.node().value);
    return c && std::holds_alternative<std::int64_t>(c->get().value) && is_rational_in(p->get().base, x);
}

struct Rational1 {
    std::vector<Singularity> poles;
    std::int64_t at_zero;      // the order at 0
    std::int64_t at_infinity;  // f falls like x^-at_infinity
};
constexpr double kEverywhere = 1e9;

// domain_error for a function that is not rational.
auto analysed(const Expr& f, std::string_view x) -> Result<Rational1> {
    const Expr symbol = Expr::symbol(std::string{x});
    return simplify(f).and_then([&](const Expr& g) {
        if (x.empty() || x == "i" || !is_rational_in(g, symbol)) {
            return make_error<Rational1>(MathError::domain_error);
        }
        const auto turned = singularity_at(substitute(g, symbol, Expr::power(symbol, num(-1))), x, num(0));
        return zip_results(isolated_singularities(g, x, {}, kEverywhere), singularity_at(g, x, num(0)), turned)
            .transform([](const auto& parts) {
                const auto& [all, zero, far] = parts;
                Rational1 out{{}, zero.order, far.order};
                std::ranges::copy_if(all, std::back_inserter(out.poles), [](const Singularity& s) { return s.kind == SingularityKind::pole; });
                return out;
            });
    });
}

auto is_zero_function(const Expr& f) -> bool { return prove_complex_zero(f).value_or(Proof::undecided) == Proof::yes; }

// The side of the real axis on which a point lies: 1, 0 or -1.
auto side_of(const Expr& point) -> Result<int> {
    return complex_parts(point).and_then([](const ComplexParts& p) -> Result<int> {
        if (p.im == num(0)) {
            return 0;
        }
        const auto box = enclose(p.im, {});
        if (box && std::abs(box->value) > box->radius) {
            return box->value > 0 ? 1 : -1;
        }
        const auto v = eval_complex(p.im, {});
        return v && std::abs(v->real()) > 1e-9 ? Result<int>{v->real() > 0 ? 1 : -1} : make_error<int>(MathError::not_implemented);
    });
}

// 2 pi i times the residues of g at the poles of f on one side, and half of those on the axis.
auto one_sided(const Expr& g, std::string_view x, const std::vector<Singularity>& poles, int side, RealPoles real) -> Result<Expr> {
    return try_fold(poles, num(0), [&](const Expr& sum, const Singularity& s) {
        return side_of(s.point).and_then([&](int where) -> Result<Expr> {
            if (where == -side) {
                return sum;
            }
            if (where == 0 && (real == RealPoles::refuse || s.order < -1)) {
                return make_error<Expr>(MathError::domain_error);
            }
            return complex_residue(g, x, s.point).transform([&](const Expr& r) { return sum + num(where == 0 ? 1 : 2) * r; });
        });
    }).and_then([&](const Expr& sum) { return cartesian_form(num(side) * pi_symbol() * unit() * sum); });
}

// The sum of the residues of g at the poles away from 0, none of which may lie on the positive axis.
auto keyhole_sum(const Expr& g, std::string_view x, const std::vector<Singularity>& poles) -> Result<Expr> {
    return try_fold(poles, num(0), [&](const Expr& sum, const Singularity& s) {
        return side_of(s.point).and_then([&](int where) -> Result<Expr> {
            return eval_complex(s.point, {}).and_then([&](const auto& v) -> Result<Expr> {
                if (where == 0 && v.real() > 1e-9) {
                    return make_error<Expr>(MathError::domain_error);
                }
                if (std::abs(v) <= 1e-9) {
                    return sum;  // the pole at 0: the small circle adds nothing
                }
                return complex_residue(g, x, s.point).transform([&](const Expr& r) { return sum + r; });
            });
        });
    });
}

auto log_minus(std::string_view x) -> Expr { return Expr::apply("ln", {-Expr::symbol(std::string{x})}); }

auto on_half_line(const Expr& f, std::string_view x, std::int64_t log_power) -> Result<Expr> {
    return analysed(f, x).and_then([&](const Rational1& r) -> Result<Expr> {
        if (is_zero_function(f)) {
            return num(0);
        }
        if (r.at_zero < 0 || r.at_infinity < 2) {
            return make_error<Expr>(MathError::domain_error);
        }
        return keyhole_sum(f * Expr::power(log_minus(x), num(log_power)), x, r.poles).and_then([&](const Expr& sum) {
            return cartesian_form(-sum / num(log_power));
        });
    });
}

// f(x) with z = exp(i x): sin(k x) and cos(k x) become powers of z. Nothing for another use of x.
auto on_circle(const Expr& e, const Expr& x) -> std::optional<Expr> {
    if (free_of(e, x)) {
        return e;
    }
    const auto each = [&](const std::vector<Expr>& items) -> std::optional<std::vector<Expr>> {
        std::vector<Expr> out;
        for (const Expr& t : items) {
            const auto u = on_circle(t, x);
            if (!u) {
                return std::nullopt;
            }
            out.push_back(*u);
        }
        return out;
    };
    if (const auto s = get_ref<AddNode>(e.node().value)) {
        return each(s->get().terms).transform([](std::vector<Expr> t) { return Expr::sum(std::move(t)); });
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return each(m->get().factors).transform([](std::vector<Expr> t) { return Expr::product(std::move(t)); });
    }
    if (const auto p = get_ref<PowerNode>(e.node().value)) {
        return free_of(p->get().exponent, x) ? on_circle(p->get().base, x).transform([&](const Expr& b) { return Expr::power(b, p->get().exponent); })
                                             : std::nullopt;
    }
    const auto f = get_ref<FunctionNode>(e.node().value);
    if (!f || f->get().args.size() != 1) {
        return std::nullopt;
    }
    const auto k = simplify(f->get().args.front() / x);
    const auto c = k ? get_ref<ConstantNode>(k->node().value) : std::nullopt;
    if (!c || !std::holds_alternative<std::int64_t>(c->get().value) || std::abs(std::get<std::int64_t>(c->get().value)) > 64) {
        return std::nullopt;
    }
    const Expr up = Expr::power(x, *k);
    const Expr down = Expr::power(x, -*k);
    const std::string& name = f->get().name;
    const Expr sine = (up - down) / (num(2) * unit());
    const Expr cosine = (up + down) / num(2);
    return name == "sin"   ? std::optional{sine}
           : name == "cos" ? std::optional{cosine}
           : name == "tan" ? std::optional{sine / cosine}
           : name == "sec" ? std::optional{num(1) / cosine}
           : name == "csc" ? std::optional{num(1) / sine}
           : name == "cot" ? std::optional{cosine / sine}
                           : std::nullopt;
}

}  // namespace

// --- Contour ------------------------------------------------------------------------------

auto Contour::Piece::at(double s) const -> std::complex<double> {
    if (radius == 0.0) {
        return s == 1.0 ? to : from + s * (to - from);
    }
    return centre + std::polar(radius, start + s * sweep);
}
auto Contour::Piece::derivative(double s) const -> std::complex<double> {
    return radius == 0.0 ? to - from : C{0.0, sweep} * std::polar(radius, start + s * sweep);
}

auto Contour::line(std::complex<double> from, std::complex<double> to) -> Result<Contour> {
    return finite(from) && finite(to) && from != to && finite(to - from) ? Result<Contour>{Contour({line_piece(from, to)})}
                                                                         : make_error<Contour>(MathError::domain_error);
}
auto Contour::arc(std::complex<double> centre, double radius, double start, double sweep) -> Result<Contour> {
    const bool good = finite(centre) && std::isfinite(radius) && radius >= 1e-300 && std::isfinite(start) && std::abs(start) < 1e6 &&
                      std::abs(sweep) > 0.0 && std::abs(sweep) <= 200 * pi && finite(centre + radius) && finite(centre - radius);
    return good ? Result<Contour>{Contour({arc_piece(centre, radius, start, sweep)})} : make_error<Contour>(MathError::domain_error);
}
auto Contour::circle(std::complex<double> centre, double radius) -> Result<Contour> { return arc(centre, radius, 0.0, 2 * pi); }

auto Contour::polygon(std::span<const std::complex<double>> vertices) -> Result<Contour> {
    if (vertices.size() < 3) {
        return make_error<Contour>(MathError::domain_error);
    }
    std::vector<Piece> pieces;
    C last = vertices.back();
    for (const C v : vertices) {
        if (!line(last, v)) {
            return make_error<Contour>(MathError::domain_error);
        }
        pieces.push_back(line_piece(last, v));
        last = v;
    }
    std::ranges::rotate(pieces, std::next(pieces.begin()));  // from the first vertex
    return Contour(std::move(pieces));
}

auto Contour::upper_semicircle(double radius) -> Result<Contour> {
    return line(-radius, radius).and_then([&](const Contour& base) {
        return arc(0.0, radius, 0.0, pi).and_then([&](const Contour& top) { return base.then(top); });
    });
}

auto Contour::keyhole(double inner, double outer, double gap) -> Result<Contour> {
    if (!(inner > 0.0) || !(outer > inner) || !std::isfinite(outer) || !(gap > 0.0) || !(gap < pi)) {
        return make_error<Contour>(MathError::domain_error);
    }
    const auto edge = [&](double r, double angle) { return std::polar(r, angle); };
    return line(edge(inner, gap), edge(outer, gap))
        .and_then([&](const Contour& c) { return arc(0.0, outer, gap, 2 * pi - 2 * gap).and_then([&](const Contour& n) { return c.then(n); }); })
        .and_then([&](const Contour& c) { return line(edge(outer, -gap), edge(inner, -gap)).and_then([&](const Contour& n) { return c.then(n); }); })
        .and_then([&](const Contour& c) { return arc(0.0, inner, -gap, -(2 * pi - 2 * gap)).and_then([&](const Contour& n) { return c.then(n); }); });
}

auto Contour::then(const Contour& next) const -> Result<Contour> {
    const double gap = std::abs(pieces_.back().to - next.pieces_.front().from);
    if (gap > 1e-9 * (size_of(*this) + size_of(next))) {
        return make_error<Contour>(MathError::domain_error);
    }
    std::vector<Piece> all = pieces_;
    all.append_range(next.pieces_);
    return Contour(std::move(all));
}
auto Contour::reversed() const -> Contour {
    std::vector<Piece> back;
    for (const Piece& p : pieces_ | std::views::reverse) {
        back.push_back({p.to, p.from, p.centre, p.radius, p.start + p.sweep, -p.sweep});
    }
    return Contour(std::move(back));
}
auto Contour::pieces() const -> std::span<const Piece> { return pieces_; }
auto Contour::is_closed() const -> bool { return std::abs(pieces_.back().to - pieces_.front().from) <= 1e-9 * size_of(*this); }
auto Contour::length() const -> double {
    return std::ranges::fold_left(pieces_, 0.0, [](double sum, const Piece& p) {
        return sum + (p.radius == 0.0 ? std::abs(p.to - p.from) : p.radius * std::abs(p.sweep));
    });
}

auto winding_about(const Contour& contour, std::complex<double> point) -> Result<int> {
    if (!finite(point) || !contour.is_closed() || on_contour(contour, point)) {
        return make_error<int>(MathError::domain_error);
    }
    // In units of the size, so that squares of lengths neither overflow nor underflow.
    const double size = size_of(contour);
    const C p = point / size;
    if (std::abs(p) > 2.0) {
        return 0;
    }
    const double sum = std::ranges::fold_left(contour.pieces(), 0.0, [&](double s, const Contour::Piece& q) {
        const Contour::Piece unit_piece{q.from / size, q.to / size, q.centre / size, q.radius / size, q.start, q.sweep};
        return s + (q.radius == 0.0 ? turn_of_line(unit_piece.from, unit_piece.to, p) : turn_of_arc(unit_piece, p));
    });
    return static_cast<int>(std::lround(sum / (2 * pi)));
}

// --- Numerical integrals ---------------------------------------------------------------------

auto integrate_along(const PlaneFunction& f, const Contour& contour, const QuadratureOptions& options) -> Result<ContourIntegral> {
    if (!f) {
        return make_error<ContourIntegral>(MathError::domain_error);
    }
    return try_fold(contour.pieces(), ContourIntegral{{}, 0.0}, [&](const ContourIntegral& sum, const Contour::Piece& p) {
        const auto part = [&](auto take) {
            return integrate_adaptive([&, take](double s) { return take(f(p.at(s)) * p.derivative(s)); }, 0.0, 1.0, options);
        };
        return part([](C v) { return v.real(); }).and_then([&](const QuadratureResult& re) {
            return part([](C v) { return v.imag(); }).transform([&](const QuadratureResult& im) {
                return ContourIntegral{sum.value + C{re.value, im.value}, sum.error + std::hypot(re.error, im.error)};
            });
        });
    });
}

auto numerical_laurent(const PlaneFunction& f, std::complex<double> centre, double radius, int from, int to) -> Result<NumericalLaurent> {
    if (!f || !finite(centre) || !std::isfinite(radius) || !(radius > 0.0) || from > to || from < -512 || to > 512) {
        return make_error<NumericalLaurent>(MathError::domain_error);
    }
    // The means of f exp(-i n t) over m points, for each n.
    const auto means = [&](std::size_t m) -> Result<std::pair<std::vector<C>, double>> {
        std::vector<C> out(static_cast<std::size_t>(to - from) + 1);
        double largest = 0.0;
        for (std::size_t k = 0; k < m; ++k) {
            const double t = 2 * pi * (static_cast<double>(k) + 0.5) / static_cast<double>(m);
            const C v = f(centre + std::polar(radius, t));
            if (!finite(v)) {
                return make_error<std::pair<std::vector<C>, double>>(MathError::domain_error);
            }
            largest = std::max(largest, std::abs(v));
            for (auto&& [n, c] : std::views::zip(std::views::iota(from), out)) {
                c += v * std::polar(1.0, -n * t) / static_cast<double>(m);
            }
        }
        return std::pair{std::move(out), largest};
    };
    // The rule adds c_(n + m) + c_(n - m) + ... to c_n, so m has to be well above |n|.
    std::size_t m = std::bit_ceil(static_cast<std::size_t>(2 * std::max(std::abs(from), std::abs(to)) + 16));
    auto last = means(m);
    while (last && m < 8192) {
        m *= 2;
        auto next = means(m);
        if (!next) {
            last = std::move(next);
            break;
        }
        std::vector<double> change;
        std::ranges::transform(last->first, next->first, std::back_inserter(change), [](C a, C b) { return std::abs(a - b); });
        last = std::move(next);
        if (std::ranges::max(change) <= 1e-11 * last->second) {
            NumericalLaurent out;
            for (const auto& [n, c, d] : std::views::zip(std::views::iota(from), last->first, change)) {
                const double scale = std::pow(radius, -n);
                const double error = (d + 1e-15 * last->second) * scale;
                if (!finite(c * scale) || !std::isfinite(error)) {
                    return make_error<NumericalLaurent>(MathError::overflow);
                }
                out.coefficients.push_back(c * scale);
                out.errors.push_back(error);
            }
            return out;
        }
    }
    return make_error<NumericalLaurent>(last ? MathError::not_converged : last.error());
}

auto zeros_minus_poles(const PlaneFunction& f, const Contour& contour) -> Result<int> {
    return counted(f, contour, [](C) {});
}

auto rouche_test(const PlaneFunction& f, const PlaneFunction& g, const Contour& contour) -> Result<RoucheTest> {
    if (!f || !g) {
        return make_error<RoucheTest>(MathError::domain_error);
    }
    double margin = std::numeric_limits<double>::infinity();
    const auto compare = [&](C z) {
        const double size = std::abs(f(z));
        const double m = (size - std::abs(g(z))) / size;
        margin = std::isnan(m) ? -std::numeric_limits<double>::infinity() : std::min(margin, m);
    };
    const PlaneFunction sum = [&](C z) { return f(z) + g(z); };
    return counted(f, contour, compare).and_then([&](int of_f) {
        return counted(sum, contour, compare).and_then([&](int of_sum) -> Result<RoucheTest> {
            // A margin without equal counts means that the samples missed something.
            return !std::isfinite(margin)                ? make_error<RoucheTest>(MathError::domain_error)
                   : margin > 0.0 && of_f != of_sum ? make_error<RoucheTest>(MathError::not_converged)
                                                    : Result<RoucheTest>{{margin, of_f, of_sum}};
        });
    });
}

auto dominated_zero_count(const BigRationalPoly& p, const BigRational& radius) -> Result<std::optional<std::size_t>> {
    if (p.is_zero() || radius.sign() <= 0) {
        return make_error<std::optional<std::size_t>>(MathError::domain_error);
    }
    std::vector<BigRational> sizes;
    BigRational power = BigRational::from_int(1);
    for (const BigRational& c : p.coefficients()) {
        const BigRational term = c.multiply(power);
        sizes.push_back(term.sign() < 0 ? term.negate() : term);
        power = power.multiply(radius);
    }
    const BigRational total = std::ranges::fold_left(sizes, BigRational{}, [](const BigRational& a, const BigRational& b) { return a.add(b); });
    for (const auto& [k, s] : std::views::zip(std::views::iota(std::size_t{0}), sizes)) {
        if (s.add(s).subtract(total).sign() > 0) {
            return std::optional{k};
        }
    }
    return std::optional<std::size_t>{};
}

// --- The residue theorem ------------------------------------------------------------------------

auto residue_theorem(const Expr& f, std::string_view z, const Contour& contour) -> Result<Expr> {
    if (!contour.is_closed()) {
        return make_error<Expr>(MathError::domain_error);
    }
    const C centre = contour.pieces().front().from;
    const double reach = contour.length() / 2;  // no point of a closed path is further from another
    return isolated_singularities(f, z, centre, reach).and_then([&](const std::vector<Singularity>& found) {
        return try_fold(found, num(0), [&](const Expr& sum, const Singularity& s) -> Result<Expr> {
            if (s.kind == SingularityKind::removable) {
                return sum;
            }
            return eval_complex(s.point, {}).and_then([&](C v) { return winding_about(contour, v); }).and_then([&](int n) -> Result<Expr> {
                if (n == 0) {
                    return sum;
                }
                return s.residue ? Result<Expr>{sum + num(n) * *s.residue} : make_error<Expr>(MathError::not_implemented);
            });
        });
    }).and_then([](const Expr& sum) { return cartesian_form(num(2) * pi_symbol() * unit() * sum); });
}

auto real_line_integral(const Expr& f, std::string_view x, RealPoles poles) -> Result<Expr> {
    return analysed(f, x).and_then([&](const Rational1& r) -> Result<Expr> {
        if (is_zero_function(f)) {
            return num(0);
        }
        return r.at_infinity < 2 ? make_error<Expr>(MathError::domain_error) : one_sided(f, x, r.poles, 1, poles);
    });
}

auto fourier_integral(const Expr& f, std::string_view x, const Expr& frequency, RealPoles poles) -> Result<Expr> {
    const auto simple = simplify(frequency);
    const bool symbolic = simple && get_ref<SymbolNode>(simple->node().value) && *simple != pi_symbol() && *simple != Expr::symbol("e") &&
                          *simple != unit() && *simple != Expr::symbol(std::string{x});
    const auto value = symbolic ? Result<C>{1.0} : eval_complex(frequency, {});
    if (!value || value->imag() != 0.0 || value->real() == 0.0) {
        return make_error<Expr>(MathError::domain_error);
    }
    return analysed(f, x).and_then([&](const Rational1& r) -> Result<Expr> {
        if (is_zero_function(f)) {
            return num(0);
        }
        return r.at_infinity < 1 ? make_error<Expr>(MathError::domain_error)
                                 : one_sided(f * exp_of(unit() * *simple * Expr::symbol(std::string{x})), x, r.poles, value->real() > 0 ? 1 : -1, poles);
    });
}

// With L = ln(-z), cut along the positive axis, L is ln x - i pi above it and ln x + i pi below, so the
// keyhole gives -2 pi i times the integral of f for f L, and -4 pi i times that of f ln x for f L^2.
auto half_line_integral(const Expr& f, std::string_view x) -> Result<Expr> { return on_half_line(f, x, 1); }
auto half_line_log_integral(const Expr& f, std::string_view x) -> Result<Expr> { return on_half_line(f, x, 2); }

auto mellin_integral(const Expr& f, std::string_view x, const Expr& s) -> Result<Expr> {
    const Expr symbol = Expr::symbol(std::string{x});
    return simplify(s).and_then([&](const Expr& exponent) -> Result<Expr> {
        const auto c = get_ref<ConstantNode>(exponent.node().value);
        if (!c || std::holds_alternative<double>(c->get().value)) {
            return make_error<Expr>(MathError::domain_error);
        }
        if (std::holds_alternative<std::int64_t>(c->get().value)) {
            return simplify(f * Expr::power(symbol, exponent - num(1))).and_then([&](const Expr& g) { return half_line_integral(g, x); });
        }
        const double value = eval_complex(exponent, {}).value_or(C{}).real();
        return analysed(f, x).and_then([&](const Rational1& r) -> Result<Expr> {
            if (is_zero_function(f)) {
                return num(0);
            }
            if (value + static_cast<double>(r.at_zero) <= 0.0 || value >= static_cast<double>(r.at_infinity)) {
                return make_error<Expr>(MathError::domain_error);
            }
            // (-z)^(s - 1), cut along the positive axis.
            return keyhole_sum(f * Expr::power(-symbol, exponent - num(1)), x, r.poles).and_then([&](const Expr& sum) {
                return cartesian_form(pi_symbol() * sum / Expr::apply("sin", {pi_symbol() * exponent}));
            });
        });
    });
}

auto full_period_integral(const Expr& f, std::string_view x) -> Result<Expr> {
    const Expr z = Expr::symbol(std::string{x});
    if (x.empty() || x == "i") {
        return make_error<Expr>(MathError::domain_error);
    }
    const auto powers = on_circle(f, z);
    const auto g = powers ? simplify(*powers) : make_error<Expr>(MathError::domain_error);
    if (!g || !is_rational_in(*g, z)) {
        return make_error<Expr>(g ? MathError::domain_error : g.error());
    }
    return Contour::circle(0.0, 1.0).and_then([&](const Contour& circle) { return residue_theorem(*g / (unit() * z), x, circle); });
}

}  // namespace nimblecas
