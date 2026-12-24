// Fuzz tests for nimblecas.tensor (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the defining identities, evaluated in exact rationals at a point:
// g g^-1 = I, metric compatibility of the connection, the symmetries of the curvature, and a
// flat metric obtained by changing coordinates, whose curvature must be exactly zero.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.diff;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.symbolic;
import nimblecas.tensor;

using namespace nimblecas;

namespace {

using Values = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> Expr { return Expr::integer(v); }

// a + b x + c y + d x y
auto entry(const std::vector<std::int64_t>& c) -> Expr {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    std::vector<Expr> terms{integer(0)};
    std::size_t i = 0;
    for (const Expr& basis : {integer(1), x, y, Expr::product({x, y})}) {
        if (i < c.size() && c.at(i) != 0) {
            terms.push_back(Expr::product({integer(c.at(i)), basis}));
        }
        ++i;
    }
    return Expr::sum(std::move(terms));
}

auto coordinates(std::size_t n) -> std::vector<std::string> {
    std::vector<std::string> names{"x", "y", "z", "u", "v", "w", "t"};
    names.resize(n);
    return names;
}

// A symmetric metric of order 2, or of order 3 with few entries off the diagonal.
auto metric(const std::vector<std::vector<std::int64_t>>& codes, bool three) -> Metric {
    const std::size_t n = three ? 3 : 2;
    ExprMatrix g(n, std::vector<Expr>(n, integer(0)));
    auto code = codes.begin();
    const auto next = [&] {
        return code == codes.end() ? std::vector<std::int64_t>{} : *code++;
    };
    for (std::size_t i = 0; i < n; ++i) {
        g.at(i).at(i) = Expr::sum({integer(1), entry(next())});
    }
    g.at(0).at(1) = g.at(1).at(0) = entry(next());
    if (three) {
        g.at(1).at(2) = g.at(2).at(1) = entry(next());
    }
    return Metric{.coords = coordinates(n), .g = std::move(g)};
}

struct Point {
    BigRational x;
    BigRational y;
    auto at(const Expr& e) const -> std::optional<BigRational> { return fuzz::exact_value(e, x, y); }
};

auto values(const Point& p, const ExprMatrix& m) -> std::optional<Values> {
    Values out;
    for (const auto& row : m) {
        std::vector<BigRational> next;
        for (const Expr& e : row) {
            const auto v = p.at(e);
            if (!v) {
                return std::nullopt;
            }
            next.push_back(*v);
        }
        out.push_back(std::move(next));
    }
    return out;
}

auto allowed(MathError e) -> bool {
    return e == MathError::domain_error || e == MathError::not_implemented ||
           e == MathError::overflow;
}

auto connection(const Metric& m, const Point& p) -> fuzz::Verdict {
    const std::size_t n = m.dim();
    const auto det = metric_determinant(m);
    const auto whole = expr_determinant(m.g);
    const auto inverse = inverse_metric(m);
    const auto gamma = christoffel(m);
    const auto geodesic = geodesic_coefficients(m);
    if (!det || !whole || !(*det == *whole)) {
        return "no determinant";
    }
    const auto d = p.at(*det);
    const auto g = values(p, m.g);
    if (!inverse || !gamma || !geodesic) {
        return holds(!inverse && !gamma && allowed(inverse.error()), "unexpected failure");
    }
    const auto gi = values(p, *inverse);
    if (!d || !g || !gi || d->is_zero()) {
        return fuzz::skip();
    }
    // The determinant against cofactors of the numbers.
    const auto at = [&](std::size_t i, std::size_t j) { return g->at(i % n).at(j % n); };
    BigRational direct;
    if (n == 2) {
        direct = at(0, 0).multiply(at(1, 1)).subtract(at(0, 1).multiply(at(1, 0)));
    } else {
        for (std::size_t j = 0; j < 3; ++j) {
            const auto down = at(0, j).multiply(at(1, j + 1)).multiply(at(2, j + 2));
            const auto up = at(2, j).multiply(at(1, j + 1)).multiply(at(0, j + 2));
            direct = direct.add(down).subtract(up);
        }
    }
    if (*d != direct) {
        return "wrong determinant";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            BigRational sum;
            for (std::size_t k = 0; k < n; ++k) {
                sum = sum.add(g->at(i).at(k).multiply(gi->at(k).at(j)));
            }
            if (sum != BigRational::from_int(i == j ? 1 : 0)) {
                return "g times its inverse is not the identity";
            }
        }
    }
    std::vector<Values> gam;
    for (std::size_t k = 0; k < n; ++k) {
        const auto v = values(p, gamma->at(k));
        const auto w = values(p, geodesic->at(k));
        if (!v || !w) {
            return fuzz::skip();
        }
        if (*v != *w) {
            return "geodesic coefficients differ";
        }
        gam.push_back(*v);
    }
    // d_k g_ij = G^l_ki g_lj + G^l_kj g_il, and G symmetric below.
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const auto slope = differentiate(m.g.at(i).at(j), m.coords.at(k));
                const auto left = slope ? p.at(*slope) : std::nullopt;
                if (!left) {
                    return fuzz::skip();
                }
                BigRational right;
                for (std::size_t l = 0; l < n; ++l) {
                    right = right.add(gam.at(l).at(k).at(i).multiply(g->at(l).at(j)))
                                .add(gam.at(l).at(k).at(j).multiply(g->at(i).at(l)));
                }
                if (*left != right || gam.at(k).at(i).at(j) != gam.at(k).at(j).at(i)) {
                    return "the connection is not the metric one";
                }
            }
        }
    }
    return fuzz::pass();
}

auto curvature(const Metric& m, const Point& p) -> fuzz::Verdict {
    const std::size_t n = m.dim();
    const auto riemann = riemann_tensor(m);
    const auto ricci = ricci_tensor(m);
    const auto scalar = scalar_curvature(m);
    const auto einstein = einstein_tensor(m);
    if (!riemann || !ricci || !scalar || !einstein) {
        return holds(!riemann && allowed(riemann.error()), "unexpected failure");
    }
    const auto g = values(p, m.g);
    const auto inverse = inverse_metric(m);
    const auto gi = inverse ? values(p, *inverse) : std::nullopt;
    const auto rc = values(p, *ricci);
    const auto es = values(p, *einstein);
    const auto s = p.at(*scalar);
    if (!g || !gi || !rc || !es || !s) {
        return fuzz::skip();
    }
    std::vector<std::vector<Values>> r;
    for (const auto& block : *riemann) {
        std::vector<Values> next;
        for (const auto& plane : block) {
            const auto v = values(p, plane);
            if (!v) {
                return fuzz::skip();
            }
            next.push_back(*v);
        }
        r.push_back(std::move(next));
    }
    const auto lowered = [&](std::size_t a, std::size_t b, std::size_t c, std::size_t d) {
        BigRational sum;
        for (std::size_t e = 0; e < n; ++e) {
            sum = sum.add(g->at(a).at(e).multiply(r.at(e).at(b).at(c).at(d)));
        }
        return sum;
    };
    BigRational trace;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            BigRational contracted;
            for (std::size_t c = 0; c < n; ++c) {
                contracted = contracted.add(r.at(c).at(a).at(c).at(b));
                for (std::size_t d = 0; d < n; ++d) {
                    if (r.at(a).at(b).at(c).at(d) != r.at(a).at(b).at(d).at(c).negate() ||
                        lowered(a, b, c, d) != lowered(b, a, c, d).negate() ||
                        lowered(a, b, c, d) != lowered(c, d, a, b)) {
                        return "a symmetry of the curvature fails";
                    }
                    const auto cyclic = r.at(a).at(b).at(c).at(d)
                                            .add(r.at(a).at(c).at(d).at(b))
                                            .add(r.at(a).at(d).at(b).at(c));
                    if (!cyclic.is_zero()) {
                        return "the first Bianchi identity fails";
                    }
                }
            }
            if (contracted != rc->at(a).at(b)) {
                return "Ricci is not the contraction";
            }
            trace = trace.add(gi->at(a).at(b).multiply(rc->at(a).at(b)));
        }
    }
    if (trace != *s) {
        return "wrong scalar curvature";
    }
    const auto half = *s->divide(BigRational::from_int(2));
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            if (es->at(a).at(b) != rc->at(a).at(b).subtract(half.multiply(g->at(a).at(b))) ||
                (n == 2 && !es->at(a).at(b).is_zero())) {
                return "wrong Einstein tensor";
            }
        }
    }
    return fuzz::pass();
}

// The plane pulled back along (u, v) = (x + a y^2, y + b x^2) is flat.
auto flat(std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const Expr p = Expr::product({integer(2 * a), y});  // du/dy
    const Expr q = Expr::product({integer(2 * b), x});  // dv/dx
    const Expr cross = Expr::sum({p, q});
    const Metric m{.coords = coordinates(2),
                   .g = {{Expr::sum({integer(1), Expr::product({q, q})}), cross},
                         {cross, Expr::sum({integer(1), Expr::product({p, p})})}}};
    const auto riemann = riemann_tensor(m);
    const auto scalar = scalar_curvature(m);
    if (!riemann || !scalar) {
        return "refused";
    }
    for (const auto& block : *riemann) {
        for (const auto& plane : block) {
            for (const auto& row : plane) {
                for (const Expr& e : row) {
                    if (!(e == integer(0))) {
                        return std::format("a flat metric has curvature {}", e.to_string());
                    }
                }
            }
        }
    }
    return holds(*scalar == integer(0), "a flat metric has scalar curvature");
}

// Under the shear (u, v) = (x + c y^2, y), of unit volume, the operators are those of the plane.
auto operators(std::int64_t c, const std::vector<std::int64_t>& f, const Point& at)
    -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const Expr p = Expr::product({integer(2 * c), y});
    const Metric m{.coords = coordinates(2),
                   .g = {{integer(1), p}, {p, Expr::sum({integer(1), Expr::product({p, p})})}}};
    // h = a u^2 + b u v + d v^2 written in x, y; its plane Laplacian is 2 a + 2 d.
    const Expr u = Expr::sum({x, Expr::product({integer(c), y, y})});
    const std::int64_t a = f.empty() ? 1 : f.front();
    const std::int64_t d = f.size() < 2 ? 1 : f.at(1);
    const std::int64_t b = f.size() < 3 ? 0 : f.at(2);
    const Expr h = Expr::sum({Expr::product({integer(a), u, u}), Expr::product({integer(b), u, y}),
                              Expr::product({integer(d), y, y})});
    const auto gradient = metric_gradient(m, h);
    const auto laplacian = laplace_beltrami(m, h);
    if (!gradient || !laplacian) {
        return "refused";
    }
    const auto divergence = covariant_divergence(m, *gradient);
    const auto derivative = covariant_derivative_vector(m, *gradient);
    if (!divergence || !derivative) {
        return "refused";
    }
    const auto want = BigRational::from_int(2 * a + 2 * d);
    const auto l = at.at(*laplacian);
    const auto dv = at.at(*divergence);
    const auto t0 = at.at(derivative->at(0).at(0));
    const auto t1 = at.at(derivative->at(1).at(1));
    if (!l || !dv || !t0 || !t1) {
        return "undefined value";
    }
    return holds(*l == want && *dv == want && t0->add(*t1) == want,
                 std::format("Laplacian of {} is {}", h.to_string(), l->to_string()));
}

auto rows(const ExprMatrix& m) -> std::string {
    std::string out;
    for (const auto& row : m) {
        for (const Expr& e : row) {
            out += e.to_string() + ",";
        }
        out += ";";
    }
    return out;
}

auto cube(const ExprRank3& t) -> std::string {
    std::string out;
    for (const auto& m : t) {
        out += rows(m) + "|";
    }
    return out;
}

// Any shape: order 0 to 7, rows of any length.
struct Shape {
    Metric m;
    ExprVector v;
};

auto shape(std::int64_t order, std::int64_t width, std::int64_t length,
           const std::vector<std::int64_t>& fill) -> Shape {
    const auto n = static_cast<std::size_t>(order);
    auto next = fill.begin();
    const auto value = [&] {
        if (fill.empty()) {
            return integer(0);
        }
        if (next == fill.end()) {
            next = fill.begin();
        }
        const std::int64_t c = *next++;
        return c == 3 && order <= 2 ? Expr::symbol("x") : integer(c);
    };
    ExprMatrix g(n);
    for (auto& row : g) {
        for (std::int64_t i = 0; i < width; ++i) {
            row.push_back(value());
        }
    }
    ExprVector v;
    for (std::int64_t i = 0; i < length; ++i) {
        v.push_back(value());
    }
    return Shape{.m = Metric{.coords = coordinates(n), .g = std::move(g)}, .v = std::move(v)};
}

auto text(const Result<Expr>& r) -> Result<std::string> {
    return r.transform([](const Expr& e) { return e.to_string(); });
}

}  // namespace

auto main() -> int {
    const auto code = fuzz::vectors_of(fuzz::integers(-2, 2), 0, 3);
    const auto metrics = fuzz::mapped(
        fuzz::integers(0, std::numeric_limits<std::int32_t>::max()),
        [](std::int64_t seed) {
            std::mt19937_64 engine{static_cast<std::uint64_t>(seed)};
            const auto pick = [&] { return static_cast<std::int64_t>(engine() % 5) - 2; };
            std::vector<std::vector<std::int64_t>> codes;
            for (int i = 0; i < 5; ++i) {
                codes.push_back({pick(), engine() % 2 == 0 ? pick() : 0,
                                 engine() % 3 == 0 ? pick() : 0});
            }
            const bool three = engine() % 4 == 0;
            if (three) {
                // Degree 1 on the diagonal and off it: the curvature of denser ones is slow here.
                codes.at(0).resize(2);
                codes.at(1).resize(1);
                codes.at(2).resize(1);
                codes.at(3) = {0, 0, pick()};
                codes.at(4) = {0, pick()};
            }
            return metric(codes, three);
        });
    const auto points = fuzz::mapped(
        fuzz::integers(0, 999), [](std::int64_t k) {
            return Point{*BigRational::from_int(k % 37 - 18).divide(BigRational::from_int(7)),
                         *BigRational::from_int(k / 37 - 13).divide(BigRational::from_int(5))};
        });
    const auto shapes = fuzz::mapped(
        fuzz::integers(0, std::numeric_limits<std::int32_t>::max()), [](std::int64_t seed) {
            std::mt19937_64 engine{static_cast<std::uint64_t>(seed)};
            const auto n = static_cast<std::int64_t>(engine() % 3 == 0 ? engine() % 8
                                                                      : 1 + engine() % 3);
            const std::int64_t width = engine() % 5 == 0 ? static_cast<std::int64_t>(engine() % 4) : n;
            const std::int64_t length = engine() % 5 == 0 ? static_cast<std::int64_t>(engine() % 4) : n;
            std::vector<std::int64_t> fill;
            for (int i = 0; i < 7; ++i) {
                fill.push_back(static_cast<std::int64_t>(engine() % 4));
            }
            return shape(n, width, length, engine() % 4 == 0 ? std::vector<std::int64_t>{0} : fill);
        });
    return fuzz::Suite("fuzz: nimblecas.tensor", 60)
        .function("make_metric",
                  [](const Shape& s) {
                      return make_metric(s.m.coords, s.m.g).transform(
                          [](const Metric& m) { return rows(m.g); });
                  },
                  shapes)
        .function("dim", [](const Shape& s) { return s.m.dim(); }, shapes)
        .function("metric_determinant",
                  [](const Shape& s) { return text(metric_determinant(s.m)); }, shapes)
        .function("expr_determinant",
                  [](const Shape& s) { return text(expr_determinant(s.m.g)); }, shapes)
        .function("inverse_metric",
                  [](const Shape& s) { return inverse_metric(s.m).transform(rows); }, shapes)
        .function("christoffel",
                  [](const Shape& s) { return christoffel(s.m).transform(cube); }, shapes)
        .function("geodesic_coefficients",
                  [](const Shape& s) { return geodesic_coefficients(s.m).transform(cube); },
                  shapes)
        .function("covariant_derivative_vector",
                  [](const Shape& s) {
                      return covariant_derivative_vector(s.m, s.v).transform(rows);
                  },
                  shapes)
        .function("riemann_tensor",
                  [](const Shape& s) {
                      return riemann_tensor(s.m).transform([](const ExprRank4& t) {
                          std::string out;
                          for (const auto& block : t) {
                              out += cube(block);
                          }
                          return out;
                      });
                  },
                  shapes)
        .function("ricci_tensor",
                  [](const Shape& s) { return ricci_tensor(s.m).transform(rows); }, shapes)
        .function("scalar_curvature",
                  [](const Shape& s) { return text(scalar_curvature(s.m)); }, shapes)
        .function("einstein_tensor",
                  [](const Shape& s) { return einstein_tensor(s.m).transform(rows); }, shapes)
        .function("metric_gradient",
                  [](const Shape& s) {
                      return metric_gradient(s.m, Expr::symbol("x"))
                          .transform([](const ExprVector& v) { return rows({v}); });
                  },
                  shapes)
        .function("covariant_divergence",
                  [](const Shape& s) { return text(covariant_divergence(s.m, s.v)); }, shapes)
        .function("laplace_beltrami",
                  [](const Shape& s) {
                      return text(laplace_beltrami(s.m, Expr::symbol("x")));
                  },
                  shapes)
        .law("connection", connection, metrics, points)
        .law("curvature", curvature, metrics, points)
        .law("flat", flat, fuzz::integers(-3, 3), fuzz::integers(-3, 3))
        .law("operators", operators, fuzz::integers(-3, 3), code, points)
        .run();
}
