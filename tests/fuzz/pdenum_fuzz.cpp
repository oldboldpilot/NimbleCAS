// Fuzz tests for nimblecas.pdenum (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Exact fractions throughout: each method on the polynomials that it reproduces without an error,
// the element matrices against integrals of polynomials, and the balance of the fluxes.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.matrix;
import nimblecas.ratpoly;
import nimblecas.rational_tools;
import nimblecas.pdenum;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Fractions = std::vector<Rational>;

[[nodiscard]] auto whole(std::int64_t n) -> Rational { return Rational::from_int(n); }
[[nodiscard]] auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational{}); }
[[nodiscard]] auto holds(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string(what)}; }

[[nodiscard]] auto operator+(const Rational& a, const Rational& b) -> Result<Rational> { return a.add(b); }
[[nodiscard]] auto operator-(const Rational& a, const Rational& b) -> Result<Rational> { return a.subtract(b); }
[[nodiscard]] auto operator*(const Rational& a, const Rational& b) -> Result<Rational> { return a.multiply(b); }
[[nodiscard]] auto operator/(const Rational& a, const Rational& b) -> Result<Rational> { return a.divide(b); }

// 64-bit fractions overflow for awkward grids; that is an answer, but not one to check.
template <class T>
[[nodiscard]] auto judged(const Result<T>& r, auto check) -> Verdict {
    return r == std::unexpected(MathError::overflow) ? fuzz::skip() : r.transform(check).value_or("refused");
}
[[nodiscard]] auto fractions(std::int64_t size, std::int64_t bottom) -> fuzz::Domain<Rational> {
    return {.draw = [=](fuzz::Source& s) {
        return ratio(static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * size + 1))) - size, 1 + static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(bottom))));
    }};
}
[[nodiscard]] auto polynomials(std::size_t degree) -> fuzz::Domain<RationalPoly> {
    return fuzz::mapped(fuzz::vectors_of(fractions(4, 2), 0, degree + 1), [](const Fractions& c) { return RationalPoly::from_coeffs(c); });
}
[[nodiscard]] auto second(const RationalPoly& p) -> Result<RationalPoly> {
    return p.derivative().and_then([](const RationalPoly& d) { return d.derivative(); });
}
[[nodiscard]] auto row_times(const Matrix& m, std::size_t i, const Fractions& v) -> Result<Rational> {
    return try_fold(std::views::iota(0UZ, v.size()), Rational{}, [&](const Rational& sum, std::size_t j) { return sum + m.at(i, j).multiply(v.at(j)); });
}
[[nodiscard]] auto integral(const RationalPoly& p, const Rational& a, const Rational& b) -> Result<Rational> {
    return try_fold(std::views::iota(0UZ, p.coefficients().size()), Rational{}, [&](const Rational& sum, std::size_t i) {
        const RationalPoly power = RationalPoly::monomial(ratio(1, static_cast<std::int64_t>(i) + 1), i + 1);
        return sum + (evaluate_at(power, b) - evaluate_at(power, a)) * p.coefficient(i);
    });
}

// --- Grids -------------------------------------------------------------------

auto grid_law(const Rational& a, const Rational& b, std::int64_t n, std::int64_t m) -> Verdict {
    const auto count = static_cast<std::size_t>(n);
    const auto grid = Grid1D::make(a, b, count);
    const auto plane = Grid2D::make(a, b, b, a, count, count);
    const bool order = b.subtract(a).transform([](const Rational& d) { return d.numerator() > 0; }).value_or(false);
    if (!order || n == 0) {
        return holds(grid == std::unexpected(MathError::domain_error) && Mesh1D::uniform(a, b, count) == std::unexpected(MathError::domain_error), "a grid of no length");
    }
    return judged(grid.and_then([&](const Grid1D& g) {
        return zip_results(g.spacing(), g.node(0), g.node(count), g.node(count / 2), Mesh1D::uniform(a, b, count), Grid2D::make(a, b, a, b, count, static_cast<std::size_t>(m)))
            .and_then(unpacked([&](const Rational& h, const Rational& first, const Rational& last, const Rational& middle, const Mesh1D& mesh, const Grid2D& p) {
                return zip_results((middle - whole(n / 2) * h) - a, h.multiply(whole(n)) + a, mesh.element_length(count - 1), p.hx(), p.hy() * whole(m), p.node_x(count), p.node_y(static_cast<std::size_t>(m)))
                    .transform(unpacked([&](const Rational& zero, const Rational& end, const Rational& length, const Rational& hx, const Rational& height, const Rational& right, const Rational& top) {
                        const bool nodes = first == a && last == b && zero.is_zero() && end == b && g.node(count + 1) == std::unexpected(MathError::domain_error) && g.num_nodes() == count + 1;
                        const bool elements = mesh.num_nodes() == count + 1 && mesh.num_elements() == count && length == h && mesh.element_length(count) == std::unexpected(MathError::domain_error);
                        const bool both = hx == h && height == b.subtract(a) && right == b && top == b && plane == std::unexpected(MathError::domain_error) && p.node_x(count + 1) == std::unexpected(MathError::domain_error) &&
                                          p.node_y(static_cast<std::size_t>(m) + 1) == std::unexpected(MathError::domain_error);
                        return nodes && elements && both;
                    }));
            }));
    }), [](bool right) { return holds(right, "a node or a length"); });
}
// A size that no memory holds is refused.
auto size_law(std::int64_t n) -> Verdict {
    const auto big = static_cast<std::size_t>(n);
    const Rational h = whole(1);
    const Grid1D bare{.a = whole(0), .b = whole(1), .n_intervals = 0};
    const auto error = [](const auto& r) { return !r.has_value(); };
    return holds(error(fdm_d1_matrix(big, h, DiffScheme::central)) && error(fdm_d2_matrix(big, h)) && error(poisson_2d_laplacian(big, big, h, h)) && error(mol_heat_operator(big, h, h)) &&
                     error(Mesh1D::uniform(whole(0), whole(1), big)) && error(solve_poisson_1d(bare, Fractions(1), BoundaryCondition::dirichlet(h), BoundaryCondition::dirichlet(h))),
                 "accepted a size without limit");
}

// --- Differences -------------------------------------------------------------

auto derivative_law(const RationalPoly& p, const Rational& start, const Rational& h, std::int64_t size, std::int64_t which) -> Verdict {
    const auto n = static_cast<std::size_t>(size);
    const auto scheme = static_cast<DiffScheme>(which);
    if (h.is_zero()) {
        return holds(fdm_d1_matrix(n, h, scheme) == std::unexpected(MathError::domain_error) && fdm_d2_matrix(n, h) == std::unexpected(MathError::domain_error), "a step of 0");
    }
    // A line for the first derivative in every row, and a parabola where the differences are central.
    const RationalPoly line = RationalPoly::from_coeffs({p.coefficient(0), p.coefficient(1)});
    const RationalPoly parabola = RationalPoly::from_coeffs({p.coefficient(0), p.coefficient(1), p.coefficient(2)});
    const auto nodes = try_transform(std::views::iota(0UZ, n), [&](std::size_t i) { return start + whole(static_cast<std::int64_t>(i)) * h; });
    const auto sampled = [&](const RationalPoly& f) { return nodes.and_then([&](const Fractions& x) { return try_transform(x, [&](const Rational& at) { return evaluate_at(f, at); }); }); };
    const auto right_everywhere = zip_results(nodes, fdm_d1_matrix(n, h, scheme), fdm_d2_matrix(n, h), sampled(line), sampled(parabola), sampled(p), parabola.derivative(), second(p), mol_advection_operator(n, h, whole(3), scheme),
                                              mol_heat_operator(n, h, whole(3)))
        .and_then(unpacked([&](const Fractions& x, const Matrix& d1, const Matrix& d2, const Fractions& on_line, const Fractions& on_parabola, const Fractions& on_p, const RationalPoly& slope, const RationalPoly& bend,
                               const Matrix& advection, const Matrix& heat) {
            return try_fold(std::views::iota(0UZ, n), true, [&](bool so_far, std::size_t i) {
                const bool inner = i > 0 && i + 1 < n;
                return zip_results(row_times(d1, i, on_line), row_times(d1, i, on_parabola), row_times(d2, i, on_p), evaluate_at(slope, x.at(i)), evaluate_at(bend, x.at(i)), row_times(advection, i, on_line),
                                   row_times(heat, i, on_p), p.coefficient(1).multiply(whole(-3)), evaluate_at(bend, x.at(i)) * whole(3))
                    .transform(unpacked([&](const Rational& of_line, const Rational& of_parabola, const Rational& of_p, const Rational& first, const Rational& bent, const Rational& moved, const Rational& warmed, const Rational& down,
                                            const Rational& thrice) {
                        const bool central = scheme != DiffScheme::central || !inner || of_parabola == first;
                        return so_far && of_line == line.coefficient(1) && moved == down && central && (!inner || (of_p == bent && warmed == thrice));
                    }));
            });
        }));
    return judged(right_everywhere, [](bool right) { return holds(right, "a derivative"); });
}
// -u'' = f with u a parabola: the three-point formula and the condition on a slope have no error.
auto poisson_law(const RationalPoly& p, const Rational& a, std::int64_t length, std::int64_t n, bool slope_left, bool slope_right) -> Verdict {
    const RationalPoly u = RationalPoly::from_coeffs({p.coefficient(0), p.coefficient(1), p.coefficient(2)});
    const auto count = static_cast<std::size_t>(n);
    const auto b = a.add(whole(length));
    const auto end = [&](const Rational& at, bool slope) {
        return u.derivative().and_then([&](const RationalPoly& d) { return evaluate_at(slope ? d : u, at); }).transform([slope](const Rational& v) {
            return slope ? BoundaryCondition::neumann(v) : BoundaryCondition::dirichlet(v);
        });
    };
    const auto load = p.coefficient(2).multiply(whole(-2));
    const auto solution = zip_results(b, load).and_then(unpacked([&](const Rational& to, const Rational& f) {
        return zip_results(Grid1D::make(a, to, count), end(a, slope_left), end(to, slope_right)).and_then(unpacked([&](const Grid1D& g, const BoundaryCondition& left, const BoundaryCondition& right) {
            return solve_poisson_1d(g, Fractions(count + 1, f), left, right).and_then([&](const Fractions& found) {
                return try_transform(std::views::iota(0UZ, count + 1), [&](std::size_t i) { return g.node(i).and_then([&](const Rational& x) { return evaluate_at(u, x); }); }).transform([&](const Fractions& want) {
                    return found == want && solve_poisson_1d(g, Fractions(count, f), left, right) == std::unexpected(MathError::domain_error);
                });
            });
        }));
    }));
    if (slope_left && slope_right) {
        return holds(solution == std::unexpected(MathError::domain_error) || solution == std::unexpected(MathError::overflow), "two slopes fix no solution");
    }
    return judged(solution, [](bool right) { return holds(right, "a value at a node"); });
}
// In the plane: -(u_xx + u_yy) = f for u = a x^2 + b y^2 + c x y + d x + e y.
auto plane_law(const Fractions& c, std::int64_t nx, std::int64_t ny, std::int64_t width, std::int64_t height) -> Verdict {
    const RationalField2D u = [&](const Rational& x, const Rational& y) {
        return c.at(0).multiply(x) * x + c.at(1).multiply(y) * y + c.at(2).multiply(x) * y + c.at(3).multiply(x) + c.at(4).multiply(y);
    };
    const RationalField2D f = [&](const Rational&, const Rational&) { return (c.at(0) + c.at(1)) * whole(-2); };
    const auto mx = static_cast<std::size_t>(nx);
    const auto my = static_cast<std::size_t>(ny);
    const auto check = Grid2D::make(whole(0), whole(width), whole(0), whole(height), mx, my).and_then([&](const Grid2D& g) {
        return zip_results(solve_poisson_2d(g, f, u), zip_results(g.hx(), g.hy()).and_then(unpacked([&](const Rational& hx, const Rational& hy) { return poisson_2d_laplacian(mx, my, hx, hy); })))
            .and_then(unpacked([&](const Matrix& found, const Matrix& operator_matrix) {
                const std::size_t inner = (mx - 1) * (my - 1);
                const bool shape = found.rows() == my - 1 && found.cols() == mx - 1 && operator_matrix.rows() == inner && operator_matrix.cols() == inner;
                return try_fold(std::views::iota(0UZ, inner), shape, [&](bool so_far, std::size_t k) {
                    const std::size_t i = k % (mx - 1);
                    const std::size_t j = k / (mx - 1);
                    // A row of the operator sums to what the neighbours on the edge take out of it.
                    return zip_results(g.node_x(i + 1), g.node_y(j + 1), g.hx(), g.hy(), row_times(operator_matrix, k, Fractions(inner, whole(1)))).and_then(unpacked([&](const Rational& x, const Rational& y, const Rational& hx, const Rational& hy, const Rational& sum) {
                        const auto edges = [](std::size_t at, std::size_t last) { return whole((at == 0 ? 1 : 0) + (at + 1 == last ? 1 : 0)); };
                        return zip_results(u(x, y), edges(i, mx - 1) / hx.multiply(hx) + edges(j, my - 1) / hy.multiply(hy)).transform(unpacked([&](const Rational& want, const Rational& missing) {
                            return so_far && found.at(j, i) == want && sum == missing && operator_matrix.at(k, 0) == operator_matrix.at(0, k);
                        }));
                    }));
                });
            }));
    });
    return judged(check, [](bool right) { return holds(right, "a value in the plane"); });
}

// --- Elements ----------------------------------------------------------------

[[nodiscard]] auto meshes() -> fuzz::Domain<Fractions> {
    return {.draw = [](fuzz::Source& s) {
        Fractions x{whole(static_cast<std::int64_t>(s.below(5)) - 2)};
        for (std::uint64_t n = 1 + s.below(4); n > 0; --n) {
            x.push_back(x.back().add(ratio(1 + static_cast<std::int64_t>(s.below(4)), 2)).value_or(whole(1000)));
        }
        return x;
    }};
}
// The matrices as forms on the broken lines through values v and w at the nodes: the integrals of
// v' w' and of v w, element by element.
auto forms_law(const Fractions& x, const Fractions& v, const Fractions& w, const RationalPoly& f) -> Verdict {
    const std::size_t n = x.size();
    const auto line = [&](const Fractions& y, std::size_t e) {
        return ((y.at(e + 1) - y.at(e)) / (x.at(e + 1) - x.at(e))).and_then([&](const Rational& slope) { return (y.at(e) - slope.multiply(x.at(e))).transform([&](const Rational& base) { return RationalPoly::from_coeffs({base, slope}); }); });
    };
    const Fractions values_v(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(n));
    const Fractions values_w(w.begin(), w.begin() + static_cast<std::ptrdiff_t>(n));
    const auto form = [&](const Matrix& m) {
        return try_fold(std::views::iota(0UZ, n), Rational{}, [&](const Rational& sum, std::size_t i) { return sum + row_times(m, i, values_w) * values_v.at(i); });
    };
    struct Integrals {
        Rational slopes;
        Rational products;
        Rational loads;
    };
    const auto want = try_fold(std::views::iota(0UZ, n - 1), Integrals{}, [&](const Integrals& sum, std::size_t e) {
        return zip_results(line(values_v, e), line(values_w, e)).and_then(unpacked([&](const RationalPoly& a, const RationalPoly& b) {
            const auto over = [&](const Result<RationalPoly>& p) { return p.and_then([&](const RationalPoly& q) { return integral(q, x.at(e), x.at(e + 1)); }); };
            return zip_results(sum.slopes + over(a.derivative() * b.derivative()), sum.products + over(a.multiply(b)), sum.loads + over(f.multiply(a))).transform(unpacked([](const Rational& s, const Rational& p, const Rational& l) { return Integrals{s, p, l}; }));
        }));
    });
    const auto check = Mesh1D::from_nodes(x).and_then([&](const Mesh1D& mesh) {
        const auto load = fem_p1_load(mesh, f).and_then([&](const Fractions& b) {
            return try_fold(std::views::iota(0UZ, n), Rational{}, [&](const Rational& sum, std::size_t i) { return sum + b.at(i).multiply(values_v.at(i)); });
        });
        return zip_results(fem_p1_stiffness(mesh).and_then(form), fem_p1_mass(mesh).and_then(form), load, want).transform(unpacked([](const Rational& k, const Rational& m, const Rational& l, const Integrals& i) {
            return k == i.slopes && m == i.products && l == i.loads;
        }));
    });
    Fractions turned = x;
    std::ranges::reverse(turned);
    if (Mesh1D::from_nodes(turned) != std::unexpected(MathError::domain_error)) {
        return "nodes that fall";
    }
    return judged(check, [](bool right) { return holds(right, "an integral"); });
}
// The forms of the quadratic element, for two parabolas given by their values at both ends and in
// the middle.
auto quadratic_law(const RationalPoly& p, const RationalPoly& q, const Rational& h) -> Verdict {
    if (h.is_zero()) {
        return holds(fem_p2_element_stiffness(h) == std::unexpected(MathError::domain_error) && fem_p2_element_mass(h) == std::unexpected(MathError::domain_error), "a length of 0");
    }
    const auto values = [&](const RationalPoly& f) { return try_transform(std::views::iota(0, 3), [&](int i) { return h.multiply(ratio(i, 2)).and_then([&](const Rational& x) { return evaluate_at(f, x); }); }); };
    const auto over = [&](const Result<RationalPoly>& f) { return f.and_then([&](const RationalPoly& g) { return integral(g, whole(0), h); }); };
    const auto check = zip_results(values(p), values(q)).and_then(unpacked([&](const Fractions& v, const Fractions& w) {
        const auto form = [&](const Matrix& m) { return try_fold(std::views::iota(0UZ, 3UZ), Rational{}, [&](const Rational& sum, std::size_t i) { return sum + row_times(m, i, w) * v.at(i); }); };
        return zip_results(fem_p2_element_stiffness(h).and_then(form), fem_p2_element_mass(h).and_then(form), over(p.derivative() * q.derivative()), over(p.multiply(q)));
    }));
    return judged(check, unpacked([](const Rational& k, const Rational& m, const Rational& slopes, const Rational& products) { return holds(k == slopes && m == products, "an integral"); }));
}
// -(a u')' + c u = f: without c the values at the nodes are those of the exact solution for every
// polynomial f, and with c they are for a straight line.
auto galerkin_law(const Fractions& x, const RationalPoly& p, const Rational& a, const Rational& c, bool slope_left, bool slope_right) -> Verdict {
    const RationalPoly u = c.is_zero() ? p : RationalPoly::from_coeffs({p.coefficient(0), p.coefficient(1)});
    const auto f = second(u).and_then([&](const RationalPoly& d) { return d.scale(a); }).and_then([&](const RationalPoly& bent) { return u.scale(c) - bent; });
    const auto end = [&](const Rational& at, bool slope) {
        return u.derivative().and_then([&](const RationalPoly& d) { return evaluate_at(slope ? d : u, at); }).transform([slope](const Rational& v) {
            return slope ? BoundaryCondition::neumann(v) : BoundaryCondition::dirichlet(v);
        });
    };
    const auto solution = zip_results(Mesh1D::from_nodes(x), f, end(x.front(), slope_left), end(x.back(), slope_right)).and_then(unpacked([&](const Mesh1D& mesh, const RationalPoly& load, const BoundaryCondition& left, const BoundaryCondition& right) {
        return zip_results(fem_p1_solve(mesh, a, c, load, left, right), try_transform(x, [&](const Rational& at) { return evaluate_at(u, at); }));
    }));
    if (solution == std::unexpected(MathError::domain_error)) {
        // Two slopes without c, no diffusion, or a c that meets an eigenvalue: nothing is fixed.
        return holds((slope_left && slope_right && c.is_zero()) || a.is_zero() || a.multiply(c).transform([](const Rational& s) { return s.numerator() < 0; }).value_or(true), "refused");
    }
    return judged(solution, unpacked([](const Fractions& got, const Fractions& want) { return holds(got == want, "a value at a node"); }));
}

// --- Volumes and time --------------------------------------------------------

// What flows through the sides of each cell is what its source gives.
auto volume_law(const Rational& k, const Fractions& sources, const Rational& left, const Rational& right, std::int64_t length) -> Verdict {
    const std::size_t n = sources.size();
    const auto grid = Grid1D::make(whole(0), whole(length), n);
    const auto solution = grid.and_then([&](const Grid1D& g) { return fvm_solve_diffusion_1d(g, k, sources, left, right); });
    if (k.is_zero()) {
        return holds(solution == std::unexpected(MathError::domain_error), "no diffusion");
    }
    const auto check = zip_results(solution, grid.and_then([](const Grid1D& g) { return g.spacing(); })).and_then(unpacked([&](const Fractions& u, const Rational& h) {
        // The flux -k u' at side i, over half a cell at both ends.
        const auto flux = [&](std::size_t side) {
            const auto fall = side == 0 ? (left - u.front()) * whole(2) : side == n ? (u.back() - right) * whole(2) : u.at(side - 1) - u.at(side);
            return fall * k / h;
        };
        return try_fold(std::views::iota(0UZ, n), true, [&](bool so_far, std::size_t i) {
            return zip_results(flux(i + 1) - flux(i), sources.at(i).multiply(h)).transform(unpacked([&](const Rational& out, const Rational& source) { return so_far && out == source; }));
        });
    }));
    return judged(check, [](bool right_everywhere) { return holds(right_everywhere, "the balance of a cell"); });
}
// The step solves its equation, and turns a mode of the heat operator by the factor of the method.
auto time_law(std::int64_t size, std::int64_t mode, double dt, const std::vector<double>& start) -> Verdict {
    const auto n = static_cast<std::size_t>(size);
    const Rational h = ratio(1, size + 1);
    const std::vector<double> u(start.begin(), start.begin() + static_cast<std::ptrdiff_t>(n));
    return mol_heat_operator(n, h, whole(1))
        .and_then([&](const Matrix& l) {
            std::vector<double> wave;
            const double turn = std::numbers::pi * static_cast<double>(1 + mode % size) / static_cast<double>(size + 1);
            for (std::size_t i = 1; i <= n; ++i) {
                wave.push_back(std::sin(turn * static_cast<double>(i)));
            }
            const double rate = -4.0 * std::pow(std::sin(turn / 2.0) * static_cast<double>(size + 1), 2.0);
            const double factor = (1.0 + 0.5 * dt * rate) / (1.0 - 0.5 * dt * rate);
            return zip_results(crank_nicolson_step(l, wave, dt), crank_nicolson_step(l, u, dt)).transform(unpacked([&](const std::vector<double>& after, const std::vector<double>& next) -> Verdict {
                for (std::size_t i = 0; i < n; ++i) {
                    if (std::abs(after.at(i) - factor * wave.at(i)) > 1e-12) {
                        return std::format("the factor of a mode: {} instead of {}", after.at(i), factor * wave.at(i));
                    }
                    const auto apply = [&](const std::vector<double>& v) {
                        const double beside = (i > 0 ? v.at(i - 1) : 0.0) + (i + 1 < n ? v.at(i + 1) : 0.0);
                        return (beside - 2.0 * v.at(i)) * static_cast<double>((size + 1) * (size + 1));
                    };
                    if (std::abs(next.at(i) - u.at(i) - 0.5 * dt * (apply(next) + apply(u))) > 1e-12 * (1.0 + dt * static_cast<double>(size * size))) {
                        return "the equation of the step";
                    }
                }
                return holds(crank_nicolson_step(l, std::vector<double>(n + 1), dt) == std::unexpected(MathError::domain_error), "a vector of another length");
            }));
        })
        .value_or("refused");
}

}  // namespace

auto main() -> int {
    const auto q = fractions(5, 3);
    const auto step = fractions(3, 3);
    const auto coin = fuzz::one_of(std::vector<bool>{false, true});
    const auto some = fuzz::vectors_of(fractions(4, 1), 5, 5);
    const auto plane = fuzz::integers(2, 4);
    const auto scheme = fuzz::integers(0, 2);
    const auto side = fuzz::integers(1, 3);
    const auto parabola = polynomials(2);
    return fuzz::Suite("fuzz: nimblecas.pdenum", 200)
        .function("Grid1D::make", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("sizes", size_law, fuzz::one_of(std::vector<std::int64_t>{1'000'000'000, std::numeric_limits<std::int64_t>::max(), std::int64_t{1} << 33}))
        .function("fdm_d1_matrix", derivative_law, polynomials(3), q, step, fuzz::integers(2, 7), scheme)
        .function("fdm_d2_matrix", derivative_law, polynomials(3), q, step, fuzz::integers(2, 7), scheme)
        .function("mol_advection_operator", derivative_law, polynomials(3), q, step, fuzz::integers(2, 7), scheme)
        .function("mol_heat_operator", derivative_law, polynomials(3), q, step, fuzz::integers(2, 7), scheme)
        .function("solve_poisson_1d", poisson_law, parabola, q, side, fuzz::integers(1, 8), coin, coin)
        .function("dirichlet", poisson_law, parabola, q, side, fuzz::integers(1, 8), coin, coin)
        .function("neumann", poisson_law, parabola, q, side, fuzz::integers(1, 8), coin, coin)
        .function("solve_poisson_2d", plane_law, some, plane, plane, side, side)
        .function("poisson_2d_laplacian", plane_law, some, plane, plane, side, side)
        .function("fem_p1_stiffness", forms_law, meshes(), some, some, polynomials(3))
        .function("fem_p1_mass", forms_law, meshes(), some, some, polynomials(3))
        .function("fem_p1_load", forms_law, meshes(), some, some, polynomials(3))
        .function("from_nodes", forms_law, meshes(), some, some, polynomials(3))
        .function("fem_p2_element_stiffness", quadratic_law, parabola, parabola, step)
        .function("fem_p2_element_mass", quadratic_law, parabola, parabola, step)
        .function("fem_p1_solve", galerkin_law, meshes(), polynomials(4), step, fuzz::mixed(step, fuzz::one_of(Fractions{Rational{}}), 0.5), coin, coin)
        .function("fvm_solve_diffusion_1d", volume_law, step, fuzz::vectors_of(q, 1, 7), q, q, side)
        .function("crank_nicolson_step", time_law, fuzz::integers(1, 8), fuzz::integers(0, 7), fuzz::magnitudes(-5.0, 1.0), fuzz::vectors_of(fuzz::reals(-1.0, 1.0), 8, 8))
        .function("uniform", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("make", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("spacing", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("node", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("num_nodes", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("num_elements", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("element_length", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("hx", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("hy", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("node_x", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .function("node_y", grid_law, q, q, fuzz::integers(0, 8), fuzz::integers(1, 5))
        .run();
}
