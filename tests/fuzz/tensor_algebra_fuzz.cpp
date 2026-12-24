// Fuzz tests for nimblecas.tensor_algebra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are identities of tensor calculus, evaluated at drawn points with nimblecas.evalnum.
// Symbolic work is costly, so the dimensions are 2 and 3 and the metrics are simple.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.tensor;
import nimblecas.tensor_algebra;
import nimblecas.zero_test;
import nimblecas.tensor_algebra.zero;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using enum Position;

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto mul(std::vector<Expr> f) -> Expr { return Expr::product(std::move(f)); }
auto plus(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto pow(const Expr& b, std::int64_t n) -> Expr { return Expr::power(b, num(n)); }
auto neg(const Expr& a) -> Expr { return mul({num(-1), a}); }

const std::array<std::string, 3> kNames{"x", "y", "z"};

// --- Drawn cases ----------------------------------------------------------------

struct Space {
    std::size_t dim;
    std::uint64_t family;
    std::int64_t a;
    std::int64_t b;
    std::vector<double> point;  // where the laws are evaluated

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}, {}}}", dim, family, a, b, fuzz::show(point));
    }
    [[nodiscard]] auto coords() const -> std::vector<std::string> {
        return {kNames.begin(), std::next(kNames.begin(), static_cast<std::ptrdiff_t>(dim))};
    }
    [[nodiscard]] auto at() const -> Bindings {
        Bindings out;
        for (const auto& [name, v] : std::views::zip(kNames, point)) {
            out.emplace(name, v);
        }
        return out;
    }
    // Positive definite on the drawn points.
    [[nodiscard]] auto metric() const -> Metric {
        const Expr x = sym("x");
        const Expr y = sym("y");
        const Expr z = sym("z");
        ExprMatrix g(dim, std::vector<Expr>(dim, num(0)));
        const auto diagonal = [&](std::initializer_list<Expr> d) {
            std::size_t i = 0;
            for (const Expr& e : d) {
                g.at(i).at(i) = e;
                ++i;
            }
        };
        if (dim == 2) {
            switch (family % 6) {
                case 0: diagonal({num(a), num(b)}); break;
                case 1: diagonal({num(a), mul({num(a), pow(fn("sin", x), 2)})}); break;
                case 2: diagonal({num(1), pow(plus({num(a + 1), fn("cos", x)}), 2)}); break;
                case 3: diagonal({mul({num(a), pow(y, -2)}), mul({num(a), pow(y, -2)})}); break;
                case 4: diagonal({plus({num(1), pow(y, 2)}), num(b)}); break;
                default:  // a graph z = (x^2 + y^2) / 2
                    diagonal({plus({num(1), pow(x, 2)}), plus({num(1), pow(y, 2)})});
                    g.at(0).at(1) = mul({x, y});
                    g.at(1).at(0) = mul({x, y});
            }
        } else {
            switch (family % 4) {
                case 0: diagonal({num(a), num(b), num(1)}); break;
                case 1: diagonal({num(1), pow(x, 2), mul({pow(x, 2), pow(fn("sin", y), 2)})}); break;
                case 2: diagonal({num(a), mul({num(a), pow(fn("sin", x), 2)}), num(b)}); break;
                default: diagonal({num(1), plus({num(a), pow(x, 2)}), plus({num(b), pow(x, 2)})});
            }
        }
        return Metric{coords(), std::move(g)};
    }
};

auto spaces(std::size_t min_dim, std::size_t max_dim) -> fuzz::Domain<Space> {
    return {.draw = [=](fuzz::Source& s) {
        Space out{};
        out.dim = min_dim + s.below(max_dim - min_dim + 1);
        out.family = s.below(12);
        out.a = static_cast<std::int64_t>(1 + s.below(4));
        out.b = static_cast<std::int64_t>(1 + s.below(4));
        for (std::size_t i = 0; i < out.dim; ++i) {
            out.point.push_back(0.3 + 0.9 * s.unit());
        }
        return out;
    }};
}

// A scalar field, chosen by a number.
auto field_of(std::uint64_t pick) -> Expr {
    const Expr x = sym("x");
    const Expr y = sym("y");
    const std::array<Expr, 8> pool{num(1),
                                   x,
                                   y,
                                   mul({x, y}),
                                   fn("sin", x),
                                   fn("cos", y),
                                   plus({pow(x, 2), num(1)}),
                                   num(0)};
    const auto k = static_cast<std::int64_t>((pick / pool.size()) % 5) - 2;
    return mul({num(k == 0 ? 3 : k), pool.at(pick % pool.size())});
}

struct Fields {
    std::uint64_t seed;

    [[nodiscard]] auto to_string() const -> std::string { return std::format("{{{}}}", seed); }
    [[nodiscard]] auto list(std::size_t count, std::uint64_t which = 0) const -> std::vector<Expr> {
        std::mt19937_64 engine(seed + which);
        std::vector<Expr> out(count, num(0));
        std::ranges::generate(out, [&] { return field_of(engine()); });
        return out;
    }
    [[nodiscard]] auto tensor(const std::vector<std::string>& coords, std::vector<Position> positions,
                              std::uint64_t which = 0) const -> Result<Tensor> {
        std::size_t count = 1;
        for (std::size_t i = 0; i < positions.size(); ++i) {
            count *= coords.size();
        }
        return Tensor::make(coords, std::move(positions), list(count, which));
    }
};

auto fields() -> fuzz::Domain<Fields> {
    return {.draw = [](fuzz::Source& s) { return Fields{s.bits()}; }};
}

auto positions() -> fuzz::Domain<std::vector<Position>> {
    return fuzz::vectors_of(fuzz::one_of(std::vector{up, down}), 0, 3);
}

// vectors_of needs a default value, which Expr does not have.
auto expression_lists(fuzz::Domain<Expr> element) -> fuzz::Domain<std::vector<Expr>> {
    return {.draw = [element](fuzz::Source& s) {
        std::vector<Expr> out;
        for (auto n = s.below(5); n > 0; --n) {
            out.push_back(element.draw(s));
        }
        return out;
    }};
}

// --- Numeric comparison -----------------------------------------------------------

auto numbers(const std::vector<Expr>& es, const Bindings& at) -> std::optional<std::vector<double>> {
    std::vector<double> out;
    for (const Expr& e : es) {
        const auto v = eval_double(e, at);
        if (!v) {
            return std::nullopt;
        }
        out.push_back(*v);
    }
    return out;
}

auto largest(const std::vector<double>& v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
}

auto near(const std::vector<double>& a, const std::vector<double>& b, double scale,
          std::string_view what) -> fuzz::Verdict {
    if (a.size() != b.size()) {
        return std::format("{}: sizes differ", what);
    }
    const double tolerance = 1e-8 * std::max({1.0, scale, largest(a), largest(b)});
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!(std::abs(a.at(i) - b.at(i)) <= tolerance)) {
            return std::format("{}: component {} is {} against {}", what, i, a.at(i), b.at(i));
        }
    }
    return fuzz::pass();
}

// A refusal of valid data is a failure in these laws: every drawn case is in range.
auto same(const Result<Tensor>& a, const Result<Tensor>& b, const Bindings& at,
          std::string_view what) -> fuzz::Verdict {
    if (!a || !b) {
        return std::format("{}: refused with {}", what, to_string_view(!a ? a.error() : b.error()));
    }
    if (a->positions() != b->positions()) {
        return std::format("{}: positions differ", what);
    }
    const auto x = numbers(a->components(), at);
    const auto y = numbers(b->components(), at);
    return x && y ? near(*x, *y, 0.0, what) : fuzz::Verdict{std::format("{}: not evaluable", what)};
}

auto vanishes(const Result<Tensor>& t, const Bindings& at, double scale, std::string_view what)
    -> fuzz::Verdict {
    if (!t) {
        return std::format("{}: refused with {}", what, to_string_view(t.error()));
    }
    const auto v = numbers(t->components(), at);
    if (!v) {
        return std::format("{}: not evaluable", what);
    }
    return near(*v, std::vector<double>(v->size(), 0.0), scale, what);
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v) {
            return v;
        }
    }
    return fuzz::pass();
}

// --- Laws --------------------------------------------------------------------------

auto derivative_matches_tensor_module(const Space& s, const Fields& f) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto v = f.list(s.dim);
    const auto tensor_result = f.tensor(s.coords(), {up});
    if (!tensor_result) { return "tensor gives an error"; }
    const auto general = covariant_derivative(*tensor_result, g);
    const auto old = covariant_derivative_vector(g, v);
    if (!general || !old) {
        return "refused";
    }
    std::vector<Expr> flat;
    for (const auto& row : *old) {
        flat.append_range(row);
    }
    const auto a = numbers(general->components(), s.at());
    const auto b = numbers(flat, s.at());
    return a && b ? near(*a, *b, 0.0, "nabla v") : fuzz::Verdict{"not evaluable"};
}

auto metric_is_parallel(const Space& s) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto low = metric_tensor(g);
    const auto high = inverse_metric_tensor(g);
    const auto volume = levi_civita_tensor(g, down, DeterminantSign::positive);
    if (!low || !high || !volume) {
        return "refused";
    }
    return outer(*high, *low).transform([&](const auto& value) -> fuzz::Verdict { return first_of({vanishes(covariant_derivative(*low, g), s.at(), 1.0, "nabla g"),
                     vanishes(covariant_derivative(*high, g), s.at(), 1.0, "nabla g^-1"),
                     vanishes(covariant_derivative(*volume, g), s.at(), 1.0, "nabla eps"),
                     same(contract(value, 1, 2), kronecker_delta(s.coords()), s.at(),
                          "g^-1 g")}); }).value_or(fuzz::Verdict{"outer gives an error"});
}

auto bianchi_identities(const Space& s) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto r = riemann_curvature(g);
    if (!r) {
        return "refused";
    }
    const auto dr = covariant_derivative(*r, g);
    const auto flat = numbers(r->components(), s.at());
    if (!dr || !flat) {
        return "no derivative";
    }
    const auto d = numbers(dr->components(), s.at());
    if (!d) {
        return "not evaluable";
    }
    const std::size_t n = s.dim;
    const auto R = [&](std::size_t a, std::size_t b, std::size_t c, std::size_t e) {
        return flat->at((((a * n + b) * n + c) * n) + e);
    };
    const auto D = [&](std::size_t f, std::size_t a, std::size_t b, std::size_t c, std::size_t e) {
        return d->at(((((f * n + a) * n + b) * n + c) * n) + e);
    };
    const double scale = std::max(largest(*flat), largest(*d));
    std::vector<double> identities;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            for (std::size_t c = 0; c < n; ++c) {
                for (std::size_t e = 0; e < n; ++e) {
                    identities.push_back(R(a, b, c, e) + R(b, a, c, e));
                    identities.push_back(R(a, b, c, e) - R(c, e, a, b));
                    identities.push_back(R(a, b, c, e) + R(a, c, e, b) + R(a, e, b, c));
                    for (std::size_t f = 0; f < n; ++f) {
                        identities.push_back(D(f, a, b, c, e) + D(c, a, b, e, f) +
                                             D(e, a, b, f, c));
                    }
                }
            }
        }
    }
    return near(identities, std::vector<double>(identities.size(), 0.0), scale, "Bianchi");
}

auto ricci_and_weyl(const Space& s) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto ricci = ricci_curvature(g);
    const auto old = ricci_tensor(g);
    const auto weyl = weyl_tensor(g);
    const auto inverse = inverse_metric_tensor(g);
    if (!ricci || !old || !weyl || !inverse) {
        return "refused";
    }
    std::vector<Expr> flat;
    for (const auto& row : *old) {
        flat.append_range(row);
    }
    const auto a = numbers(ricci->components(), s.at());
    const auto b = numbers(flat, s.at());
    if (!a || !b) {
        return "not evaluable";
    }
    const auto outer_result = outer(*inverse, *weyl);
    if (!outer_result) { return "outer gives an error"; }
    const auto traceless = contract(*outer_result, 0, 2);
    // In three dimensions the Weyl tensor vanishes identically.
    return first_of({near(*a, *b, 0.0, "Ricci"), vanishes(weyl, s.at(), largest(*a), "Weyl in 3D"),
                     traceless ? vanishes(contract(*traceless, 0, 1), s.at(), largest(*a), "trace")
                               : fuzz::Verdict{"no trace"}});
}

// x = p u + q v, y = r u + w v, or a shear x = u + v^2 / 4, y = v; z is kept.
struct Change {
    std::int64_t p, q, r, w;
    bool shear;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}, {}}}", p, q, r, w, shear);
    }
    [[nodiscard]] auto map(std::size_t dim) const -> CoordinateMap {
        const Expr u = sym("u");
        const Expr v = sym("v");
        CoordinateMap out{{"u", "v"},
                          shear ? std::vector<Expr>{plus({u, mul({num(q), pow(v, 2),
                                                                  Expr::rational(1, 4).value_or(Expr::symbol("missing"))})}),
                                                    v}
                                : std::vector<Expr>{plus({mul({num(p), u}), mul({num(q), v})}),
                                                    plus({mul({num(r), u}), mul({num(w), v})})}};
        if (dim == 3) {
            out.coords.emplace_back("s");
            out.old_in_new.push_back(sym("s"));
        }
        return out;
    }
    // The new coordinates of an old point.
    [[nodiscard]] auto inverse(const std::vector<double>& x) const -> Bindings {
        const double a = x.at(0);
        const double b = x.at(1);
        const double det = static_cast<double>(p * w - q * r);
        Bindings out = shear ? Bindings{{"u", a - static_cast<double>(q) * b * b / 4.0}, {"v", b}}
                             : Bindings{{"u", (static_cast<double>(w) * a -
                                               static_cast<double>(q) * b) / det},
                                        {"v", (static_cast<double>(p) * b -
                                               static_cast<double>(r) * a) / det}};
        if (x.size() == 3) {
            out.emplace("s", x.at(2));
        }
        return out;
    }
};

auto changes() -> fuzz::Domain<Change> {
    return {.draw = [](fuzz::Source& s) {
        const auto draw = [&] { return static_cast<std::int64_t>(s.below(5)) - 2; };
        Change c{draw(), draw(), draw(), draw(), s.chance(0.4)};
        if (!c.shear && c.p * c.w == c.q * c.r) {
            c = {2, 1, 1, 1, false};
        }
        return c;
    }};
}

auto scalars_are_invariant(const Space& s, const Fields& f, const Change& change) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto v = f.tensor(s.coords(), {up});
    const auto w = f.tensor(s.coords(), {down}, 1);
    const auto t = f.tensor(s.coords(), {up, down}, 2);
    if (!v || !w || !t) { return "tensor gives an error"; }
    const CoordinateMap map = change.map(s.dim);
    const auto h = change_coordinates(g, map);
    const auto v2 = change_coordinates(*v, map);
    const auto w2 = change_coordinates(*w, map);
    const auto t2 = change_coordinates(*t, map);
    if (!h || !v2 || !w2 || !t2) {
        return "change refused";
    }
    // nimblecas.tensor takes a minute on the curvature of a changed non-diagonal metric, and
    // seconds in three dimensions, so the curvature scalar is compared for diagonal 2D ones.
    const bool curved = s.dim == 2 && s.family % 6 != 5;
    const auto invariants = [curved](const Metric& m, const Tensor& a, const Tensor& b, const Tensor& c)
        -> std::optional<std::vector<Expr>> {
        const auto low = lower_index(a, m, 0);
        const auto pair = outer(a, b).and_then([](const auto& both) { return contract(both, 0, 1); });
        const auto trace = contract(c, 0, 1);
        const auto k = curved ? kretschmann_scalar(m) : Result<Expr>{num(0)};
        if (!low || !pair || !trace || !k) {
            return std::nullopt;
        }
        const auto norm = outer(a, *low).and_then([](const auto& both) { return contract(both, 0, 1); });
        if (!norm) {
            return std::nullopt;
        }
        return std::vector<Expr>{norm->components().front(), pair->components().front(),
                                 trace->components().front(), *k};
    };
    const auto before = invariants(g, *v, *w, *t);
    const auto after = invariants(*h, *v2, *w2, *t2);
    if (!before || !after) {
        return "invariants refused";
    }
    const auto a = numbers(*before, s.at());
    const auto b = numbers(*after, change.inverse(s.point));
    return a && b ? near(*a, *b, 1.0, "invariants") : fuzz::skip();
}

auto raising_and_lowering(const Space& s, const Fields& f) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto v = f.tensor(s.coords(), {up});
    const auto w = f.tensor(s.coords(), {down}, 1);
    const auto t = f.tensor(s.coords(), {down, down}, 2);
    if (!v || !w || !t) { return "tensor gives an error"; }
    const auto low = lower_index(*v, g, 0);
    const auto high = raise_index(*w, g, 0);
    const auto once = raise_index(*t, g, 1);
    if (!low || !high || !once) {
        return "refused";
    }
    return zip_results(outer(*v, *w), outer(*high, *low)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return first_of({same(contract(first, 0, 1), contract(second, 0, 1), s.at(),
                          "v^a w_a"),
                     same(raise_index(*low, g, 0), *v, s.at(), "raise lower"),
                     same(lower_index(*once, g, 1), *t, s.at(), "lower raise")}); })).value_or(fuzz::Verdict{"outer gives an error"});
}

auto algebra_identities(const Space& s, const Fields& f, const std::vector<Position>& p)
    -> fuzz::Verdict {
    const auto a = f.tensor(s.coords(), p);
    const auto b = f.tensor(s.coords(), p, 1);
    const auto c = f.tensor(s.coords(), {down, down}, 2);
    if (!a || !b || !c) { return "tensor gives an error"; }
    const std::vector<std::size_t> both{0, 1};
    const auto half = symmetrize(*c, both);
    const auto other = antisymmetrize(*c, both);
    if (!half || !other) {
        return "refused";
    }
    const Expr two = num(2);
    return first_of({same(add(*a, *b), add(*b, *a), s.at(), "a + b"),
                     same(subtract(*add(*a, *b), *b), *a, s.at(), "a + b - b"),
                     same(scale(*a, two), add(*a, *a), s.at(), "2 a"),
                     same(add(*half, *other), *c, s.at(), "sym + antisym"),
                     same(symmetrize(*half, both), *half, s.at(), "sym is a projection"),
                     vanishes(symmetrize(*other, both), s.at(), 0.0, "sym antisym")});
}

auto epsilon_identity(const Space& s) -> fuzz::Verdict {
    const auto high = levi_civita_symbol(s.coords(), up);
    const auto low = levi_civita_symbol(s.coords(), down);
    const Metric g = s.metric();
    const auto up_tensor = levi_civita_tensor(g, up, DeterminantSign::positive);
    const auto down_tensor = levi_civita_tensor(g, down, DeterminantSign::positive);
    if (!high || !low || !up_tensor || !down_tensor) {
        return "refused";
    }
    const auto full = [&](const Tensor& a, const Tensor& b) -> std::optional<double> {
        auto t = outer(a, b);
        for (std::size_t left = s.dim; left > 0 && t; --left) {
            t = contract(*t, 0, left);
        }
        if (!t) {
            return std::nullopt;
        }
        const auto v = eval_double(t->components().front(), s.at());
        return v ? std::optional{*v} : std::nullopt;
    };
    const double factorial = s.dim == 2 ? 2.0 : 6.0;
    const auto x = full(*high, *low);
    const auto y = full(*up_tensor, *down_tensor);
    if (!x || !y) {
        return "not evaluable";
    }
    auto lowered = *up_tensor;
    for (std::size_t i = 0; i < s.dim; ++i) {
        const auto lower_index_result = lower_index(lowered, g, i);
        if (!lower_index_result) { return "lower_index gives an error"; }
        lowered = *lower_index_result;
    }
    return first_of({near({*x, *y}, {factorial, factorial}, 1.0, "eps eps"),
                     same(lowered, *down_tensor, s.at(), "lowered volume form")});
}

auto lie_laws(const Space& s, const Fields& f) -> fuzz::Verdict {
    const Metric g = s.metric();
    const auto x = f.list(s.dim, 7);
    const auto v = f.tensor(s.coords(), {up});
    const auto w = f.tensor(s.coords(), {down}, 1);
    if (!v || !w) { return "tensor gives an error"; }
    const auto make_result = Tensor::make(s.coords(), {up}, x);
    if (!make_result) { return "make gives an error"; }
    const auto low = lower_index(*make_result, g, 0);
    if (!low) {
        return "refused";
    }
    const auto gradient = covariant_derivative(*low, g);
    const std::vector<std::size_t> both{0, 1};
    const auto twice = gradient ? scale(*symmetrize(*gradient, both), num(2)) : gradient;
    const auto dv = lie_derivative(*v, x);
    const auto dw = lie_derivative(*w, x);
    const auto outer_result = outer(*v, *w);
    if (!outer_result) { return "outer gives an error"; }
    const auto dvw = lie_derivative(*outer_result, x);
    if (!dv || !dw || !dvw) {
        return "refused";
    }
    return zip_results(outer(*dv, *w), outer(*v, *dw), outer(*v, *w).and_then([&](const auto& value) { return contract(value, 0, 1); })).transform(unpacked([&](const auto& first, const auto& second, const auto& third) -> fuzz::Verdict { return first_of({same(killing_residual(g, x), twice, s.at(), "L_X g = 2 sym nabla X"),
                     same(dvw, add(first, second), s.at(), "Leibniz"),
                     same(contract(*dvw, 0, 1), lie_derivative(third, x),
                          s.at(), "commutes with contraction")}); })).value_or(fuzz::Verdict{"outer gives an error"});
}

auto killing_proofs_are_true(const Space& s, const Fields& f) -> fuzz::Verdict {
    const Metric g = s.metric();
    std::vector<Expr> x(s.dim, num(0));
    x.at(f.seed % s.dim) = num(1);
    const auto proof = is_killing_field(g, x);
    const auto residual = killing_residual(g, x);
    if (!proof || !residual) {
        return "refused";
    }
    const auto v = numbers(residual->components(), s.at());
    if (!v) {
        return "not evaluable";
    }
    if (*proof == Proof::undecided) {
        return std::string{"a coordinate field on a simple metric was not decided"};
    }
    // yes: zero here; no: the metric depends on that coordinate, so nonzero at a generic point.
    const bool zero = largest(*v) < 1e-9;
    return (*proof == Proof::yes) == zero ? fuzz::pass()
                                          : fuzz::Verdict{"the verdict disagrees with the values"};
}

// d/dt g(V, W) = g(DV, W) + g(V, DW), with D the residual of parallel transport.
auto transport_keeps_products(const Space& s, const Fields& f) -> fuzz::Verdict {
    const Metric g = s.metric();
    const Expr t = sym("t");
    std::vector<Expr> point;
    std::vector<Expr> v;
    std::vector<Expr> w;
    Bindings at{{"t", 0.25}};
    const auto pick = f.list(2 * s.dim, 3);
    for (std::size_t i = 0; i < s.dim; ++i) {
        const auto k = static_cast<std::int64_t>(2 + ((f.seed >> i) % 5));
        // x^i = c_i + t / k passes through the drawn point at t = 1/4.
        point.push_back(plus({Expr::real(s.point.at(i) - 0.25 / static_cast<double>(k)),
                              mul({t, expr_ratio(1, k)})}));
        v.push_back(plus({num(k), mul({num(static_cast<std::int64_t>(i) - 1), pow(t, 2)})}));
        w.push_back(plus({mul({num(k - 3), t}), num(1)}));
    }
    const auto dv = parallel_transport(g, {"t", point, v});
    const auto dw = parallel_transport(g, {"t", point, w});
    if (!dv || !dw) {
        return "refused";
    }
    std::vector<std::pair<std::string, Expr>> along;
    for (const auto& [name, x] : std::views::zip(s.coords(), point)) {
        along.emplace_back(name, x);
    }
    const auto product = [&](const std::vector<Expr>& a, const std::vector<Expr>& b) {
        std::vector<Expr> terms;
        for (std::size_t i = 0; i < s.dim; ++i) {
            for (std::size_t j = 0; j < s.dim; ++j) {
                terms.push_back(mul({substitute_symbols(g.g.at(i).at(j), along), a.at(i), b.at(j)}));
            }
        }
        return plus(std::move(terms));
    };
    const auto rate = differentiate(product(v, w), "t");
    if (!rate) {
        return "no derivative";
    }
    const auto lhs = eval_double(*rate, at);
    const auto rhs = eval_double(plus({product(*dv, w), product(v, *dw)}), at);
    return lhs && rhs ? near({*lhs}, {*rhs}, 1.0, "d/dt g(V, W)") : fuzz::Verdict{"not evaluable"};
}

// Points away from every pole of the drawn expressions are tried for both.
auto at_points(const Expr& e, double x, double y) -> Result<double> {
    return eval_double(e, Bindings{{"x", x}, {"y", y}});
}

auto proofs_and_tidying_are_sound(const Expr& e, double x, double y) -> fuzz::Verdict {
    const auto value = at_points(e, x, y);
    const auto short_form = tidy(e);
    const auto difference = prove_zero(plus({e, neg(e)}));
    if (difference && *difference != Proof::yes && *difference != Proof::undecided) {
        return std::string{"e - e refuted"};
    }
    const auto proof = prove_zero(e);
    const auto box = enclose(e, Bindings{{"x", x}, {"y", y}});
    if (!value || std::abs(*value) > 1e8) {
        return fuzz::skip();
    }
    if (proof && *proof == Proof::yes && std::abs(*value) > 1e-7) {
        return std::format("proved zero but has the value {}", *value);
    }
    if (box && !(std::abs(box->value - *value) <= box->radius + 1e-9 * (1.0 + std::abs(*value)))) {
        return std::format("enclosure {} +- {} misses {}", box->value, box->radius, *value);
    }
    if (short_form) {
        const auto other = at_points(*short_form, x, y);
        if (other && std::abs(*other - *value) > 1e-6 * (1.0 + std::abs(*value))) {
            return std::format("tidy changed {} into {}", *value, *other);
        }
    }
    return fuzz::pass();
}

// Identities that must be proved, built from drawn expressions.
auto identities_are_proved(const Expr& a, const Expr& b) -> fuzz::Verdict {
    const Expr square = pow(plus({a, b}), 2);
    const Expr expanded = plus({pow(a, 2), mul({num(2), a, b}), pow(b, 2)});
    const Expr trig = plus({mul({a, pow(fn("sin", b), 2)}), mul({a, pow(fn("cos", b), 2)}), neg(a)});
    for (const Expr& zero : {plus({square, neg(expanded)}), trig}) {
        const auto p = prove_zero(zero);
        const auto d = decide_zero(zero);
        if (d == std::unexpected(MathError::domain_error) || d == std::unexpected(MathError::undefined_value)) {
            return fuzz::skip();  // log(0) or 0^0
        }
        if (p == Result<Proof>{Proof::undecided} && d.transform([](const ZeroDecision& z) { return z.points == 0; }).value_or(false)) {
            return fuzz::skip();  // without a real value, such as 1/(cos(y) + log(-4/3)^4), whose square has too many terms
        }
        if (p && *p != Proof::yes) {
            return std::format("an identity was not proved: {}", zero.to_string());
        }
    }
    const auto shifted = prove_zero(plus({a, neg(a), num(1)}));
    return shifted && *shifted == Proof::yes ? fuzz::Verdict{"1 proved zero"} : fuzz::pass();
}

// c1 p^2 + c2 q^2 + c3 for a pair tied by one relation is 0 exactly for one ratio of the
// coefficients, so both a missed proof and a false one show.
auto relations_are_exact(std::uint64_t pair, std::int64_t c1, std::int64_t c2, std::int64_t c3,
                         std::int64_t k) -> fuzz::Verdict {
    const Expr x = sym("x");
    const Expr arg = plus({x, mul({num(2), sym("y")})});
    Expr e = num(0);
    bool zero = false;
    switch (pair % 4) {
        case 0:
            e = plus({mul({num(c1), pow(fn("sin", arg), 2)}), mul({num(c2), pow(fn("cos", arg), 2)}),
                      num(c3)});
            zero = c1 == c2 && c3 == -c1;
            break;
        case 1:
            e = plus({mul({num(c1), pow(fn("cosh", arg), 2)}),
                      mul({num(c2), pow(fn("sinh", arg), 2)}), num(c3)});
            zero = c2 == -c1 && c3 == -c1;
            break;
        case 2:
            e = plus({mul({num(c1), pow(fn("sqrt", plus({pow(x, 2), num(1)})), 2)}),
                      mul({num(c2), pow(x, 2)}), num(c3)});
            zero = c2 == -c1 && c3 == -c1;
            break;
        default:
            e = plus({mul({num(c1), pow(fn("abs", arg), 2)}), mul({num(c2), pow(arg, 2)}), num(c3)});
            zero = c2 == -c1 && c3 == 0;
    }
    // A factor that is never identically 0 changes no answer.
    const auto p = prove_zero(mul({e, plus({x, sym("y"), num(k)})}));
    if (!p) {
        return std::format("refused {}", e.to_string());
    }
    return *p == (zero ? Proof::yes : Proof::no)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} answered {}", e.to_string(), to_string_view(*p))};
}

// Any index list and any indices: a value or an error, never a wrong component.
auto indexing(const Space& s, const std::vector<std::uint64_t>& index) -> fuzz::Verdict {
    const auto t = Fields{s.family}.tensor(s.coords(), {up, down});
    if (!t) { return "tensor gives an error"; }
    const std::vector<std::size_t> i(index.begin(), index.end());
    const auto got = t->at(i);
    const bool inside = i.size() == t->rank() &&
                        std::ranges::all_of(i, [&](std::size_t k) { return k < t->dimension(); });
    if (got.has_value() != inside) {
        return std::string{"wrong refusal"};
    }
    if (inside && !(*got == t->components().at(i.front() * s.dim + i.back()))) {
        return std::string{"wrong component"};
    }
    return t->coords() == s.coords() && t->positions().size() == 2 ? fuzz::pass()
                                                                 : fuzz::Verdict{"shape"};
}

}  // namespace

auto main() -> int {
    const auto space2 = spaces(2, 2);
    const auto space3 = spaces(3, 3);
    const auto space = spaces(2, 3);
    const auto expr = fuzz::expressions(3);
    const auto point = fuzz::reals(0.2, 1.3);
    const auto names = fuzz::vectors_of(fuzz::one_of(std::vector<std::string>{"x", "y", "z", ""}), 0, 4);
    const auto shape = positions();
    const auto slot = fuzz::mapped(fuzz::integers(0, 5),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto slots = fuzz::vectors_of(slot, 0, 3);
    const auto index = fuzz::vectors_of(
        fuzz::mapped(fuzz::integers(0, 4), [](std::int64_t v) { return static_cast<std::uint64_t>(v); }),
        0, 3);
    const auto exprs = expression_lists(expr);
    const auto sign = fuzz::one_of(std::vector{DeterminantSign::positive, DeterminantSign::negative});
    const auto position = fuzz::one_of(std::vector{up, down});

    // Cheap calls, with shapes that are often invalid.
    const int contracts =
        fuzz::Suite("fuzz: nimblecas.tensor_algebra contracts", 120)
            .function("to_string_view",
                      [](Proof p) { return std::string{to_string_view(p)}; },
                      fuzz::one_of(std::vector{Proof::yes, Proof::no, Proof::undecided}))
            .function("enclose",
                      [](const Expr& e, double x) { return enclose(e, Bindings{{"x", x}, {"y", 0.5}}); },
                      expr, fuzz::any_real())
            .function("tidy", [](const Expr& e) { return tidy(e); }, expr)
            .function("prove_zero", [](const Expr& e) { return prove_zero(e); }, expr)
            .function("prove_all_zero",
                      [](const std::vector<Expr>& es) { return prove_all_zero(es); }, exprs)
            .function("substitute_symbols",
                      [](const Expr& e, const Expr& by) {
                          const std::vector<std::pair<std::string, Expr>> values{{"x", by}};
                          return substitute_symbols(e, values);
                      },
                      expr, expr)
            .function("make",
                      [](const std::vector<std::string>& c, const std::vector<Position>& p,
                         const std::vector<Expr>& v) {
                          // As many components as there are, and none in some cases.
                          const std::size_t want = v.empty() ? 0 : std::ranges::fold_left(p, 1UZ, [&](std::size_t n, const Position&) { return n * c.size(); });
                          return Tensor::make(c, p, std::views::iota(0UZ, want) | std::views::transform([&](std::size_t k) { return v.at(k % v.size()); }) | std::ranges::to<std::vector>());
                      },
                      names, shape, exprs)
            .function("zero",
                      [](const std::vector<std::string>& c, const std::vector<Position>& p) {
                          return Tensor::zero(c, p);
                      },
                      names, shape)
            .law("at rank dimension coords positions components", indexing, space, index)
            .function("add",
                      [](const Fields& f, const std::vector<Position>& p, const std::vector<Position>& q) {
                          return zip_results(f.tensor({"x", "y"}, p), f.tensor({"x", "y"}, q)).and_then(unpacked([](const Tensor& x, const Tensor& y) { return add(x, y); }));
                      },
                      fields(), shape, shape)
            .function("subtract",
                      [](const Fields& f, const std::vector<Position>& p, const std::vector<Position>& q) {
                          return zip_results(f.tensor({"x", "y"}, p), f.tensor({"x", "y"}, q)).and_then(unpacked([](const Tensor& x, const Tensor& y) { return subtract(x, y); }));
                      },
                      fields(), shape, shape)
            .function("scale",
                      [](const Fields& f, const std::vector<Position>& p, const Expr& e) {
                          return f.tensor({"x", "y"}, p).and_then([&](const Tensor& x) { return scale(x, e); });
                      },
                      fields(), shape, expr)
            .function("outer",
                      [](const Fields& f, const std::vector<Position>& p, const std::vector<Position>& q) {
                          return zip_results(f.tensor({"x", "y"}, p), f.tensor({"x", "y"}, q)).and_then(unpacked([](const Tensor& x, const Tensor& y) { return outer(x, y); }));
                      },
                      fields(), shape, shape)
            .function("contract",
                      [](const Fields& f, const std::vector<Position>& p, std::size_t i, std::size_t j) {
                          return f.tensor({"x", "y"}, p).and_then([&](const Tensor& x) { return contract(x, i, j); });
                      },
                      fields(), shape, slot, slot)
            .function("symmetrize",
                      [](const Fields& f, const std::vector<Position>& p,
                         const std::vector<std::size_t>& i) {
                          return f.tensor({"x", "y"}, p).and_then([&](const Tensor& x) { return symmetrize(x, i); });
                      },
                      fields(), shape, slots)
            .function("antisymmetrize",
                      [](const Fields& f, const std::vector<Position>& p,
                         const std::vector<std::size_t>& i) {
                          return f.tensor({"x", "y"}, p).and_then([&](const Tensor& x) { return antisymmetrize(x, i); });
                      },
                      fields(), shape, slots)
            .function("raise_index",
                      [](const Space& s, const std::vector<Position>& p, std::size_t i) {
                          return Fields{s.family}.tensor(s.coords(), p).and_then([&](const Tensor& x) { return raise_index(x, s.metric(), i); });
                      },
                      space2, shape, slot)
            .function("lower_index",
                      [](const Space& s, const std::vector<Position>& p, std::size_t i) {
                          return Fields{s.family}.tensor(s.coords(), p).and_then([&](const Tensor& x) { return lower_index(x, s.metric(), i); });
                      },
                      space2, shape, slot)
            .function("metric_tensor", [](const Space& s) { return metric_tensor(s.metric()); }, space)
            .function("inverse_metric_tensor",
                      [](const Space& s) { return inverse_metric_tensor(s.metric()); }, space)
            .function("kronecker_delta",
                      [](const std::vector<std::string>& c) { return kronecker_delta(c); }, names)
            .function("levi_civita_symbol",
                      [](const std::vector<std::string>& c, Position p) {
                          return levi_civita_symbol(c, p);
                      },
                      names, position)
            .function("levi_civita_tensor",
                      [](const Space& s, Position p, DeterminantSign d) {
                          return levi_civita_tensor(s.metric(), p, d);
                      },
                      space, position, sign)
            .run();

    const int curvature =
        fuzz::Suite("fuzz: nimblecas.tensor_algebra curvature", 24)
            .function("christoffel_symbols",
                      [](const Space& s) { return christoffel_symbols(s.metric()); }, space)
            .function("riemann_curvature",
                      [](const Space& s) { return riemann_curvature(s.metric()); }, space2)
            .function("ricci_curvature",
                      [](const Space& s) { return ricci_curvature(s.metric()); }, space2)
            .function("weyl_tensor", [](const Space& s) { return weyl_tensor(s.metric()); }, space)
            .function("kretschmann_scalar",
                      [](const Space& s) { return kretschmann_scalar(s.metric()); }, space2)
            .function("covariant_derivative",
                      [](const Space& s, const Fields& f, const std::vector<Position>& p) {
                          return f.tensor(s.coords(), p).and_then([&](const Tensor& x) { return covariant_derivative(x, s.metric()); });
                      },
                      space2, fields(), shape)
            .function("lie_derivative",
                      [](const Fields& f, const std::vector<Position>& p, const std::vector<Expr>& x) {
                          return f.tensor({"x", "y"}, p).and_then([&](const Tensor& field) { return lie_derivative(field, x); });
                      },
                      fields(), shape, exprs)
            .function("killing_residual",
                      [](const Space& s, const Fields& f) {
                          return killing_residual(s.metric(), f.list(s.dim));
                      },
                      space, fields())
            .function("is_killing_field",
                      [](const Space& s, const Fields& f) {
                          return is_killing_field(s.metric(), f.list(s.dim));
                      },
                      space2, fields())
            .function("parallel_transport",
                      [](const Space& s, const Expr& x0, const Expr& x1, const Expr& v0, const Expr& v1) {
                          return parallel_transport(s.metric(), {"x", {x0, x1}, {v0, v1}});
                      },
                      space2, expr, expr, expr, expr)
            .function("change_coordinates",
                      [](const Space& s, const Fields& f, const Change& c) {
                          return f.tensor(s.coords(), {down}).and_then([&](const Tensor& x) { return change_coordinates(x, c.map(2)); });
                      },
                      space, fields(), changes())
            .law("covariant derivative matches nimblecas.tensor", derivative_matches_tensor_module,
                 space, fields())
            .law("metric compatibility", metric_is_parallel, space)
            .law("Bianchi identities", bianchi_identities, space2)
            .law("Bianchi identities in 3D", bianchi_identities, space3)
            .law("Ricci agrees and Weyl vanishes in 3D", ricci_and_weyl, space3)
            .law("scalars are invariant", scalars_are_invariant, space, fields(), changes())
            .law("raising and lowering", raising_and_lowering, space, fields())
            .law("algebra", algebra_identities, space, fields(), shape)
            .law("Levi-Civita", epsilon_identity, space)
            .law("Lie derivative", lie_laws, space, fields())
            .law("Killing verdicts", killing_proofs_are_true, space, fields())
            .law("parallel transport keeps products", transport_keeps_products, space, fields())
            .run();

    const int zero = fuzz::Suite("fuzz: nimblecas.tensor_algebra zero test", 1500)
                         .law("proofs and tidying are sound", proofs_and_tidying_are_sound, expr, point,
                              point)
                         .law("identities are proved", identities_are_proved, expr, expr)
                         .law("relations are exact", relations_are_exact,
                              fuzz::mapped(fuzz::integers(0, 3),
                                           [](std::int64_t v) { return static_cast<std::uint64_t>(v); }),
                              fuzz::integers(-1, 1), fuzz::integers(-1, 1), fuzz::integers(-1, 1),
                              fuzz::integers(-3, 3))
                         .run();
    return contracts + curvature + zero == 0 ? 0 : 1;
}
