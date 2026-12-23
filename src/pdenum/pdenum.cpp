// The implementation of nimblecas.pdenum.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

module nimblecas.pdenum;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bandsolve;

namespace nimblecas {
namespace {

// acc + a*b, exactly, propagating any Rational-op error. The recurring shape in RHS assembly.

// The product of a small fixed list of rationals, exactly.

// A rows x cols grid of zero rationals (Rational{} default is 0/1).
[[nodiscard]] auto zero_grid(std::size_t rows, std::size_t cols)
    -> std::vector<std::vector<Rational>> {
    return std::vector<std::vector<Rational>>(rows, std::vector<Rational>(cols));
}

// g[r][c] += v, exactly.
[[nodiscard]] auto add_into(std::vector<std::vector<Rational>>& g, std::size_t r, std::size_t c,
                            const Rational& v) -> Result<void> {
    Rational& entry = g[r][c];
    return entry.add(v).transform(assign_to(entry));
}

// The solution of the square system with the rows g and the right-hand side rhs, exact; singular => domain_error.
[[nodiscard]] auto solve_rows(std::vector<std::vector<Rational>> g, std::span<const Rational> rhs) -> Result<Matrix>;

// A dense Matrix copied into a mutable row grid (for in-place BC elimination).
[[nodiscard]] auto to_grid(const Matrix& m) -> std::vector<std::vector<Rational>> {
    auto g = zero_grid(m.rows(), m.cols());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            g[i][j] = m.at(i, j);
        }
    }
    return g;
}

// A column matrix (k x 1) from a rational vector.
[[nodiscard]] auto column(std::span<const Rational> v) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows;
    rows.reserve(v.size());
    for (const auto& e : v) {
        rows.push_back({e});
    }
    return Matrix::from_rows(std::move(rows));
}

auto solve_rows(std::vector<std::vector<Rational>> g, std::span<const Rational> rhs) -> Result<Matrix> {
    return zip_results(Matrix::from_rows(std::move(g)), column(rhs))
        .and_then(unpacked([](const Matrix& a, const Matrix& b) { return a.solve(b); }));
}

// p(x) by Horner over Q, exactly.
[[nodiscard]] auto poly_eval(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, Rational{},
                    [&](const Rational& acc, const Rational& c) { return acc.multiply(x) + c; });
}

// The antiderivative of p with zero constant term (a[i+1] = c[i]/(i+1)).
[[nodiscard]] auto poly_integral(const RationalPoly& p) -> Result<RationalPoly> {
    const auto co = p.coefficients();
    if (co.empty()) {
        return RationalPoly{};
    }
    std::vector<Rational> c(co.size() + 1);  // c[0] = 0
    return try_for_each(std::views::iota(0UZ, co.size()), [&](std::size_t i) {
        assert(i < static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return co[i].divide(Rational::from_int(static_cast<std::int64_t>(i) + 1)).transform(assign_to(c[i + 1]));
    }).transform([&] { return RationalPoly::from_coeffs(std::move(c)); });
}

// The exact definite integral ∫_lo^hi p(x) dx.
[[nodiscard]] auto poly_definite(const RationalPoly& p, const Rational& lo, const Rational& hi)
    -> Result<Rational> {
    return poly_integral(p).and_then([&](const RationalPoly& anti) { return poly_eval(anti, hi) - poly_eval(anti, lo); });
}

// Rational -> double (numerator/denominator). Used only in the NUMERICAL Crank-Nicolson path.
[[nodiscard]] auto to_double(const Rational& r) noexcept -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// Solve a dense double system A x = b (row-major a, size n) by Gaussian elimination with partial
// pivoting. NUMERICAL. A (near-)zero pivot yields domain_error (treated as singular).
[[nodiscard]] auto solve_dense_double(std::vector<double> a, std::size_t n, std::vector<double> b)
    -> Result<std::vector<double>> {
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        double best = std::abs(a[col * n + col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            const double v = std::abs(a[r * n + col]);
            if (v > best) {
                best = v;
                piv = r;
            }
        }
        if (best == 0.0) {
            return make_error<std::vector<double>>(MathError::domain_error);  // singular
        }
        if (piv != col) {
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(a[col * n + j], a[piv * n + j]);
            }
            std::swap(b[col], b[piv]);
        }
        const double d = a[col * n + col];
        for (std::size_t r = col + 1; r < n; ++r) {
            const double f = a[r * n + col] / d;
            if (f != 0.0) {
                for (std::size_t j = col; j < n; ++j) {
                    a[r * n + j] -= f * a[col * n + j];
                }
                b[r] -= f * b[col];
            }
        }
    }
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = b[i];
        for (std::size_t j = i + 1; j < n; ++j) {
            s -= a[i * n + j] * x[j];
        }
        x[i] = s / a[i * n + i];
    }
    return x;
}

}  // namespace

// --- Finite difference ------------------------------------------------------

auto fdm_d1_matrix(std::size_t n, const Rational& h, DiffScheme scheme) -> Result<Matrix> {
    if (n < 2 || h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto assemble = [&](const Rational& invh, const Rational& ninvh, const Rational& invh2, const Rational& ninvh2) {
        auto g = zero_grid(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            const bool has_left = i > 0;
            const bool has_right = i + 1 < n;
            // Decide the stencil for this row: the requested scheme in the interior, one-sided at a
            // boundary row that lacks the needed neighbour.
            if (scheme == DiffScheme::central && has_left && has_right) {
                g[i][i - 1] = ninvh2;
                g[i][i + 1] = invh2;
            } else if (!has_left || (scheme == DiffScheme::forward && has_right)) {
                g[i][i] = ninvh;
                g[i][i + 1] = invh;
            } else {  // backward
                g[i][i - 1] = ninvh;
                g[i][i] = invh;
            }
        }
        return Matrix::from_rows(std::move(g));
    };
    const auto one = Rational::from_int(1);
    const auto invh = one.divide(h);                                // 1/h
    const auto invh2 = one / h.multiply(Rational::from_int(2));  // 1/(2h)
    return zip_results(invh, -invh, invh2, -invh2).and_then(unpacked(assemble));
}

auto fdm_d2_matrix(std::size_t n, const Rational& h) -> Result<Matrix> {
    if (n == 0 || h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto off = Rational::from_int(1) / h.multiply(h);  // 1/h^2
    return zip_results(off, Rational::from_int(-2) * off).and_then(unpacked([n](const Rational& beside, const Rational& diag) {
        auto g = zero_grid(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            g[i][i] = diag;
            if (i > 0) {
                g[i][i - 1] = beside;
            }
            if (i + 1 < n) {
                g[i][i + 1] = beside;
            }
        }
        return Matrix::from_rows(std::move(g));
    }));
}

auto solve_poisson_1d(const Grid1D& grid, std::span<const Rational> f_nodal,
                      const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>> {
    const std::size_t N = grid.n_intervals;
    const std::size_t nn = grid.num_nodes();
    if (f_nodal.size() != nn) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }

    // The full nodal solution; Dirichlet nodes are known immediately.
    std::vector<Rational> u(nn);
    if (left.kind == BCKind::dirichlet) {
        u[0] = left.value;
    }
    if (right.kind == BCKind::dirichlet) {
        u[N] = right.value;
    }

    // The unknown node range [lo, hi]: a Dirichlet end removes its node, a Neumann end keeps it.
    const std::size_t lo = (left.kind == BCKind::dirichlet) ? 1u : 0u;
    const std::size_t hi = (right.kind == BCKind::dirichlet) ? (N - 1) : N;
    const Rational two = Rational::from_int(2);

    // The right-hand side of the equation of node k, before known neighbours are moved to it. The
    // left-hand side is 2 u_k minus the neighbours, one of which counts twice at a Neumann end.
    const auto source = [&](std::size_t k, const Rational& h, const Rational& h2) -> Result<Rational> {
        const auto load = h2.multiply(f_nodal[k]);
        if (k == 0 && left.kind == BCKind::neumann) {
            // Ghost u_{-1} = u_1 - 2 h g gives 2 u_0 - 2 u_1 = h^2 f_0 - 2 h g.
            return load - two.multiply(h) * left.value;
        }
        if (k == N && right.kind == BCKind::neumann) {
            // Ghost u_{N+1} = u_{N-1} + 2 h g gives -2 u_{N-1} + 2 u_N = h^2 f_N + 2 h g.
            return load + two.multiply(h) * right.value;
        }
        return load;  // interior node: -u_{k-1} + 2 u_k - u_{k+1} = h^2 f_k
    };

    const auto solve = [&](const Rational& h, const Rational& h2) -> Result<std::vector<Rational>> {
        if (lo > hi) {  // no interior unknowns (e.g. N == 1 with Dirichlet at both ends)
            return u;
        }
        // Assemble the tridiagonal system over the unknown nodes; every equation couples only to its
        // neighbours, so the operator stays tridiagonal even with the ghost-node Neumann rows.
        const std::size_t m = hi - lo + 1;
        std::vector<Rational> sub(m - 1);
        std::vector<Rational> diag(m, two);
        std::vector<Rational> super(m - 1);
        std::vector<Rational> rhs(m);
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t j) {
            const std::size_t k = lo + j;  // global node index
            const bool at_left = k == 0;   // only for a Neumann end
            const bool at_right = k == N;
            // A neighbour that is an unknown couples into the matrix; a known one (Dirichlet) moves to
            // the right-hand side as s - c u_known.
            const Rational lc = Rational::from_int(at_right ? -2 : -1);
            const Rational rc = Rational::from_int(at_left ? -2 : -1);
            return source(k, h, h2)
                .and_then([&](const Rational& s) -> Result<Rational> {
                    if (at_left) {
                        return s;
                    }
                    if (k > lo) {
                        sub[j - 1] = lc;
                        return s;
                    }
                    return s + lc.negate() * u[k - 1];
                })
                .and_then([&](const Rational& s) -> Result<Rational> {
                    if (at_right) {
                        return s;
                    }
                    if (k < hi) {
                        super[j] = rc;
                        return s;
                    }
                    return s + rc.negate() * u[k + 1];
                })
                .transform(assign_to(rhs[j]));
        }).and_then([&] {
            return solve_tridiagonal(sub, diag, super, rhs);
        }).transform([&](const std::vector<Rational>& solution) {
            std::ranges::copy(solution, u.begin() + static_cast<std::ptrdiff_t>(lo));
            return std::move(u);
        });
    };
    return grid.spacing().and_then([&](const Rational& h) {
        return h.multiply(h).and_then([&](const Rational& h2) { return solve(h, h2); });
    });
}

namespace {

// The coefficients of the 5-point stencil: 1/hx^2 and 1/hy^2, their negatives, and 2/hx^2 + 2/hy^2.
struct FivePoint {
    Rational ix;
    Rational iy;
    Rational nix;
    Rational niy;
    Rational center;
};

[[nodiscard]] auto five_point(const Rational& hx, const Rational& hy) -> Result<FivePoint> {
    const auto one = Rational::from_int(1);
    const auto two = Rational::from_int(2);
    return zip_results(hx.multiply(hx), hy.multiply(hy))
        .and_then(unpacked([&](const Rational& hx2, const Rational& hy2) { return zip_results(one.divide(hx2), one.divide(hy2)); }))
        .and_then(unpacked([&](const Rational& ix, const Rational& iy) {
            return zip_results(ix.negate(), iy.negate(), two.multiply(ix) + two.multiply(iy))
                .transform(unpacked([&](const Rational& nix, const Rational& niy, const Rational& center) {
                    return FivePoint{ix, iy, nix, niy, center};
                }));
        }));
}

}  // namespace

auto poisson_2d_laplacian(std::size_t nx, std::size_t ny, const Rational& hx, const Rational& hy)
    -> Result<Matrix> {
    if (nx < 2 || ny < 2 || hx.is_zero() || hy.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return five_point(hx, hy).and_then([&](const FivePoint& stencil) {
        const std::size_t mx = nx - 1;
        const std::size_t my = ny - 1;
        const std::size_t total = mx * my;
        auto g = zero_grid(total, total);
        for (std::size_t jj = 0; jj < my; ++jj) {
            for (std::size_t ii = 0; ii < mx; ++ii) {
                const std::size_t p = jj * mx + ii;
                std::vector<Rational>& row = g[p];
                row[p] = stencil.center;
                if (ii > 0) {
                    row[p - 1] = stencil.nix;
                }
                if (ii + 1 < mx) {
                    row[p + 1] = stencil.nix;
                }
                if (jj > 0) {
                    row[p - mx] = stencil.niy;
                }
                if (jj + 1 < my) {
                    row[p + mx] = stencil.niy;
                }
            }
        }
        return Matrix::from_rows(std::move(g));
    });
}

auto solve_poisson_2d(const Grid2D& grid, const RationalField2D& f,
                      const RationalField2D& boundary) -> Result<Matrix> {
    if (grid.nx < 2 || grid.ny < 2) {
        return make_error<Matrix>(MathError::domain_error);  // empty interior
    }
    if (!f || !boundary) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t mx = grid.nx - 1;
    const std::size_t my = grid.ny - 1;
    const std::size_t total = mx * my;
    auto g = zero_grid(total, total);
    std::vector<Rational> rhs(total);

    // Fills the row of the interior node (ii, jj) at (x, y) and returns its right-hand side. For
    // each neighbour: an interior neighbour couples into the matrix (coeff -1/h^2); a boundary
    // neighbour moves its Dirichlet value to the RHS as s += (1/h^2)*g_bdry.
    const auto equation = [&](const FivePoint& c, std::size_t ii, std::size_t jj, const Rational& x, const Rational& y) {
        const std::size_t p = jj * mx + ii;
        auto& row = g[p];
        row[p] = c.center;
        const auto with_boundary = [&](const Rational& s, const Rational& weight, const Rational& bx, const Rational& by) {
            return s + weight * boundary(bx, by);
        };
        return f(x, y)
            .and_then([&](const Rational& s) -> Result<Rational> {  // x-left
                if (ii > 0) {
                    row[p - 1] = c.nix;
                    return s;
                }
                return grid.node_x(0).and_then([&](const Rational& x0) { return with_boundary(s, c.ix, x0, y); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // x-right
                if (ii + 1 < mx) {
                    row[p + 1] = c.nix;
                    return s;
                }
                return grid.node_x(grid.nx).and_then([&](const Rational& xn) { return with_boundary(s, c.ix, xn, y); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // y-down
                if (jj > 0) {
                    row[p - mx] = c.niy;
                    return s;
                }
                return grid.node_y(0).and_then([&](const Rational& y0) { return with_boundary(s, c.iy, x, y0); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // y-up
                if (jj + 1 < my) {
                    row[p + mx] = c.niy;
                    return s;
                }
                return grid.node_y(grid.ny).and_then([&](const Rational& yn) { return with_boundary(s, c.iy, x, yn); });
            })
            .transform(assign_to(rhs[p]));
    };
    return zip_results(grid.hx(), grid.hy())
        .and_then(unpacked(five_point))
        .and_then([&](const FivePoint& c) {
            return try_for_each(std::views::iota(0UZ, my), [&](std::size_t jj) {
                return grid.node_y(jj + 1).and_then([&](const Rational& y) {
                    return try_for_each(std::views::iota(0UZ, mx), [&](std::size_t ii) {
                        return grid.node_x(ii + 1).and_then([&](const Rational& x) { return equation(c, ii, jj, x, y); });
                    });
                });
            });
        })
        .and_then([&] { return solve_rows(std::move(g), rhs); })
        .and_then([&](const Matrix& solution) {
            // Reshape the (total x 1) solution into (my x mx).
            std::vector<std::vector<Rational>> out(my, std::vector<Rational>(mx));
            for (std::size_t jj = 0; jj < my; ++jj) {
                for (std::size_t ii = 0; ii < mx; ++ii) {
                    out[jj][ii] = solution.at(jj * mx + ii, 0);
                }
            }
            return Matrix::from_rows(std::move(out));
        });
}

namespace {

// The global matrix of a mesh from the element matrices [[d, o], [o, d]]: element(h_e, scatter)
// computes d and o and returns scatter(d, o).
template <typename Element>
[[nodiscard]] auto assemble_p1(const Mesh1D& mesh, const Element& element) -> Result<Matrix> {
    const std::size_t nn = mesh.num_nodes();
    auto g = zero_grid(nn, nn);
    return try_for_each(std::views::iota(0UZ, mesh.num_elements()), [&](std::size_t e) {
        const std::size_t next = e + 1;
        const auto scatter = [&](const Rational& diagonal, const Rational& off) {
            return add_into(g, e, e, diagonal)
                .and_then([&] { return add_into(g, e, next, off); })
                .and_then([&] { return add_into(g, next, e, off); })
                .and_then([&] { return add_into(g, next, next, diagonal); });
        };
        return mesh.element_length(e).and_then([&](const Rational& he) { return element(he, scatter); });
    }).and_then([&] { return Matrix::from_rows(std::move(g)); });
}

}  // namespace

// --- Finite element ---------------------------------------------------------

auto fem_p1_stiffness(const Mesh1D& mesh) -> Result<Matrix> {
    // Element stiffness (1/h_e)[[1,-1],[-1,1]].
    return assemble_p1(mesh, [](const Rational& he, const auto& scatter) {
        return Rational::from_int(1).divide(he).and_then([&](const Rational& ke) {
            return ke.negate().and_then([&](const Rational& nke) { return scatter(ke, nke); });
        });
    });
}

auto fem_p1_mass(const Mesh1D& mesh) -> Result<Matrix> {
    // Element mass (h_e/6)[[2,1],[1,2]].
    return assemble_p1(mesh, [](const Rational& he, const auto& scatter) {
        return he.divide(Rational::from_int(3)).and_then([&](const Rational& third) {
            return he.divide(Rational::from_int(6)).and_then([&](const Rational& sixth) { return scatter(third, sixth); });
        });
    });
}

auto fem_p1_load(const Mesh1D& mesh, const RationalPoly& f) -> Result<std::vector<Rational>> {
    std::vector<Rational> b(mesh.num_nodes());
    return try_for_each(std::views::iota(0UZ, mesh.num_elements()), [&](std::size_t e) {
        const std::size_t next = e + 1;
        const Rational& x0 = mesh.nodes[e];
        const Rational& x1 = mesh.nodes[next];
        const auto he = x1.subtract(x0);
        const auto invh = Rational::from_int(1) / he;  // 1/h_e
        // phi0 = (x1 - x)/h_e = x1/h_e - (1/h_e) x and phi1 = (x - x0)/h_e = -x0/h_e + (1/h_e) x.
        return zip_results(invh, -invh, x1 / he, -(x0 / he))
            .and_then(unpacked([&](const Rational& rise, const Rational& fall, const Rational& x1h, const Rational& nx0h) {
                return zip_results(f.multiply(RationalPoly::from_coeffs({x1h, fall})), f.multiply(RationalPoly::from_coeffs({nx0h, rise})));
            }))
            .and_then(unpacked([&](const RationalPoly& f0, const RationalPoly& f1) {
                return zip_results(poly_definite(f0, x0, x1), poly_definite(f1, x0, x1));
            }))
            .and_then(unpacked([&](const Rational& i0, const Rational& i1) {
                return b[e].add(i0).transform(assign_to(b[e])).and_then([&] { return b[next].add(i1).transform(assign_to(b[next])); });
            }));
    }).transform([&] { return std::move(b); });
}

namespace {

// Solves the assembled system (rows ag, right-hand side b) after imposing the boundary data.
[[nodiscard]] auto solve_with_boundary(std::vector<std::vector<Rational>> ag, std::vector<Rational> b, const Rational& a_coeff,
                                       const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>> {
    const std::size_t nn = b.size();
    // Collect the Dirichlet constraints.
    struct Dbc {
        std::size_t idx;
        Rational val;
    };
    std::vector<Dbc> dir;
    if (left.kind == BCKind::dirichlet) {
        dir.push_back({0, left.value});
    }
    if (right.kind == BCKind::dirichlet) {
        dir.push_back({nn - 1, right.value});
    }
    // Neumann natural boundary terms: left b_0 -= a*g_left; right b_{N} += a*g_right.
    const auto natural_left = [&]() -> Result<void> {
        return left.kind == BCKind::neumann ? (b.front() - a_coeff.multiply(left.value)).transform(assign_to(b.front())) : Result<void>{};
    };
    const auto natural_right = [&]() -> Result<void> {
        return right.kind == BCKind::neumann ? (b.back() + a_coeff.multiply(right.value)).transform(assign_to(b.back())) : Result<void>{};
    };
    // Symmetric elimination: first move the Dirichlet columns to the RHS (using the ORIGINAL A),
    // then zero their rows/columns and pin the diagonal to 1 with b = value.
    const auto move_column = [&](const Dbc& d) {
        return try_for_each(std::views::iota(0UZ, nn), [&](std::size_t i) {
            return (b[i] - ag[i][d.idx].multiply(d.val)).transform(assign_to(b[i]));
        });
    };
    return natural_left()
        .and_then(natural_right)
        .and_then([&] { return try_for_each(dir, move_column); })
        .and_then([&] {
            for (const auto& d : dir) {
                for (std::size_t i = 0; i < nn; ++i) {
                    ag[d.idx][i] = Rational{};
                    ag[i][d.idx] = Rational{};
                }
                ag[d.idx][d.idx] = Rational::from_int(1);
                b[d.idx] = d.val;
            }
            return solve_rows(std::move(ag), b);
        })
        .transform([nn](const Matrix& solution) {
            std::vector<Rational> u(nn);
            for (std::size_t i = 0; i < nn; ++i) {
                u[i] = solution.at(i, 0);
            }
            return u;
        });
}

}  // namespace

auto fem_p1_solve(const Mesh1D& mesh, const Rational& a_coeff, const Rational& c_coeff,
                  const RationalPoly& f, const BoundaryCondition& left,
                  const BoundaryCondition& right) -> Result<std::vector<Rational>> {
    const auto scaled = [](const Result<Matrix>& m, const Rational& factor) {
        return m.and_then([&](const Matrix& matrix) { return matrix.scale(factor); });
    };
    // A = a K + c M
    return zip_results(scaled(fem_p1_stiffness(mesh), a_coeff) + scaled(fem_p1_mass(mesh), c_coeff), fem_p1_load(mesh, f))
        .and_then(unpacked([&](const Matrix& amat, std::vector<Rational> load) {
            return solve_with_boundary(to_grid(amat), std::move(load), a_coeff, left, right);
        }));
}

namespace {

// Build a 3 x 3 element matrix (scale) * [[integer pattern]].
[[nodiscard]] auto p2_element(const Rational& scale,
                              const std::array<std::array<std::int64_t, 3>, 3>& pat)
    -> Result<Matrix> {
    return try_transform(pat, [&](const auto& row) {
        return try_transform(row, [&](std::int64_t entry) { return scale.multiply(Rational::from_int(entry)); });
    }).and_then([](std::vector<std::vector<Rational>> g) { return Matrix::from_rows(std::move(g)); });
}

}  // namespace

auto fem_p2_element_stiffness(const Rational& h) -> Result<Matrix> {
    if (h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto scale = Rational::from_int(1) / h.multiply(Rational::from_int(3));  // 1/(3h)
    return scale.and_then([](const Rational& s) { return p2_element(s, {{{7, -8, 1}, {-8, 16, -8}, {1, -8, 7}}}); });
}

auto fem_p2_element_mass(const Rational& h) -> Result<Matrix> {
    if (h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return h.divide(Rational::from_int(30)).and_then([](const Rational& scale) {  // h/30
        return p2_element(scale, {{{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}}});
    });
}

// --- Finite volume ----------------------------------------------------------

auto fvm_solve_diffusion_1d(const Grid1D& grid, const Rational& k, std::span<const Rational> f_cells,
                            const Rational& u_left, const Rational& u_right)
    -> Result<std::vector<Rational>> {
    const std::size_t N = grid.n_intervals;
    if (k.is_zero()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (f_cells.size() != N) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const auto two = Rational::from_int(2);
    std::vector<Rational> sub(N == 0 ? 0 : N - 1, Rational::from_int(-1));
    std::vector<Rational> diag(N);
    std::vector<Rational> super(N == 0 ? 0 : N - 1, Rational::from_int(-1));
    std::vector<Rational> rhs(N);

    // Base interior balance (k/dx) tridiag(-1, 2, -1) u = f dx, scaled by dx/k to a pure
    // tridiag with rhs (dx^2/k) f. A boundary cell adds +1 to its diagonal (half-cell face)
    // and 2*u_boundary to its RHS.
    const auto cell = [&](const Rational& dx2_over_k, std::size_t i) {
        const bool first = i == 0;
        const bool last = i == N - 1;
        diag[i] = Rational::from_int(2 + (first ? 1 : 0) + (last ? 1 : 0));
        return dx2_over_k.multiply(f_cells[i])
            .and_then([&](const Rational& s) { return first ? s + two.multiply(u_left) : Result<Rational>{s}; })
            .and_then([&](const Rational& s) { return last ? s + two.multiply(u_right) : Result<Rational>{s}; })
            .transform(assign_to(rhs[i]));
    };
    return grid.spacing()
        .and_then([&](const Rational& dx) { return dx.multiply(dx) / k; })  // dx^2 / k (scales the cell source term)
        .and_then([&](const Rational& dx2_over_k) {
            return try_for_each(std::views::iota(0UZ, N), [&](std::size_t i) { return cell(dx2_over_k, i); });
        })
        .and_then([&] { return solve_tridiagonal(sub, diag, super, rhs); });
}

// --- Method of lines --------------------------------------------------------

auto mol_heat_operator(std::size_t n, const Rational& h, const Rational& alpha) -> Result<Matrix> {
    return fdm_d2_matrix(n, h).and_then([&](const Matrix& d2) { return d2.scale(alpha); });  // L = alpha * tridiag(1,-2,1)/h^2
}

auto mol_advection_operator(std::size_t n, const Rational& h, const Rational& c, DiffScheme scheme)
    -> Result<Matrix> {
    return zip_results(fdm_d1_matrix(n, h, scheme), c.negate())  // L = -c D1
        .and_then(unpacked([](const Matrix& d1, const Rational& nc) { return d1.scale(nc); }));
}

auto crank_nicolson_step(const Matrix& l, std::span<const double> u, double dt)
    -> Result<std::vector<double>> {
    if (!l.is_square() || l.rows() != u.size()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t n = l.rows();
    const double half = dt * 0.5;
    // A = I - (dt/2) L ; B = I + (dt/2) L (both in double — this is the NUMERICAL step).
    std::vector<double> amat(n * n);
    std::vector<double> bmat(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double lij = to_double(l.at(i, j));
            const double id = (i == j) ? 1.0 : 0.0;
            amat[i * n + j] = id - half * lij;
            bmat[i * n + j] = id + half * lij;
        }
    }
    // rhs = B u.
    std::vector<double> rhs(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double acc = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            acc += bmat[i * n + j] * u[j];
        }
        rhs[i] = acc;
    }
    return solve_dense_double(std::move(amat), n, std::move(rhs));
}

}  // namespace nimblecas
