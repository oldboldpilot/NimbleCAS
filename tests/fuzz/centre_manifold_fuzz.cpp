// Fuzz tests for nimblecas.centre_manifold (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.centre_manifold;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Complex = std::complex<double>;
using Ints = std::vector<std::int64_t>;

// Quadratic and cubic monomials in two or three variables.
auto higher(std::size_t n) -> std::vector<std::vector<unsigned>> {
    if (n == 2) {
        return {{2, 0}, {1, 1}, {0, 2}, {3, 0}, {2, 1}, {1, 2}, {0, 3}};
    }
    return {{2, 0, 0}, {1, 1, 0}, {0, 2, 0}, {1, 0, 1}, {0, 1, 1}, {0, 0, 2}, {3, 0, 0}};
}

struct Field {
    std::vector<TaylorTerm> numeric;
    std::vector<MvPoly> exact;
    std::vector<std::string> names;
};

// The linear part is a rotation of speed w (flow) or the matrix of i (map), and for three states a
// stable direction; the higher terms have the integer coefficients given.
auto field(const Ints& c, std::int64_t w, std::size_t n, ReductionKind kind) -> Field {
    Field out;
    out.names = n == 2 ? std::vector<std::string>{"x", "y"} : std::vector<std::string>{"x", "y", "z"};
    out.exact.resize(n);
    const auto put = [&](std::size_t i, const std::vector<unsigned>& e, std::int64_t value) {
        if (value == 0) {
            return;
        }
        out.numeric.push_back({i, e, static_cast<double>(value)});
        MvPoly term = MvPoly::constant(BigRational::from_int(value));
        for (std::size_t j = 0; j < n; ++j) {
            if (e[j] != 0) {
                term = term * MvPoly::variable(out.names[j], e[j]);
            }
        }
        out.exact[i] = out.exact[i] + term;
    };
    const auto unit = [n](std::size_t j) {
        std::vector<unsigned> e(n, 0U);
        e.at(j) = 1;
        return e;
    };
    const std::int64_t speed = kind == ReductionKind::map ? 1 : w;
    put(0, unit(1), -speed);
    put(1, unit(0), speed);
    if (n == 3) {
        put(2, unit(2), kind == ReductionKind::map ? 0 : -1);
    }
    const auto monomials = higher(n);
    std::size_t next = 0;
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto& e : monomials) {
            put(i, e, c.at(next % c.size()));
            ++next;
        }
    }
    return out;
}

auto power(Complex z, unsigned k) -> Complex {
    Complex out{1.0, 0.0};
    for (unsigned i = 0; i < k; ++i) {
        out *= z;
    }
    return out;
}

auto monomial(const std::vector<Complex>& z, const std::vector<unsigned>& e) -> Complex {
    Complex out{1.0, 0.0};
    for (std::size_t i = 0; i < z.size(); ++i) {
        out *= power(z[i], e[i]);
    }
    return out;
}

auto at(const std::vector<NumericSeriesTerm>& terms, std::size_t count, const std::vector<Complex>& z)
    -> std::vector<Complex> {
    std::vector<Complex> out(count);
    for (const auto& t : terms) {
        out.at(t.component) += t.coefficient * monomial(z, t.exponents);
    }
    return out;
}

// The defect of the invariance equation at z = radius * (a fixed direction).
auto defect(const Field& f, const NumericReduction& r, ReductionKind kind, double radius) -> double {
    const std::size_t n = f.names.size();
    std::vector<Complex> z(r.kept);
    for (std::size_t j = 0; j < r.kept; ++j) {
        z[j] = radius * std::polar(1.0, 0.7 + 1.9 * static_cast<double>(j));
    }
    const auto x = at(r.manifold, n, z);
    std::vector<Complex> image(n);
    for (const auto& t : f.numeric) {
        image.at(t.component) += t.coefficient * monomial(x, t.exponents);
    }
    const auto rate = at(r.reduced, r.kept, z);
    std::vector<Complex> other(n);
    if (kind == ReductionKind::map) {
        other = at(r.manifold, n, rate);
    } else {
        for (const auto& t : r.manifold) {
            for (std::size_t j = 0; j < r.kept; ++j) {
                if (t.exponents[j] != 0) {
                    auto e = t.exponents;
                    --e[j];
                    other.at(t.component) +=
                        t.coefficient * static_cast<double>(t.exponents[j]) * monomial(z, e) * rate[j];
                }
            }
        }
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        worst = std::max(worst, std::abs(other[i] - image[i]));
    }
    return worst;
}

// Halving the radius divides the defect of an order 3 reduction by about 16.
auto invariance(const Ints& c, std::int64_t w, std::int64_t states, std::int64_t map) -> Verdict {
    if (w == 0) {
        return fuzz::skip();
    }
    const auto kind = map != 0 ? ReductionKind::map : ReductionKind::flow;
    const std::size_t n = static_cast<std::size_t>(states);
    // A map with a zero multiplier in the third direction keeps only the rotation.
    const Field f = field(c, w, n, kind);
    const auto r = numeric_reduction(f.numeric, n, {.kind = kind});
    if (!r) {
        return r == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                       : Verdict{std::string{to_string_view(r.error())}};
    }
    const double large = defect(f, *r, kind, 2e-3);
    const double small = defect(f, *r, kind, 1e-3);
    if (large > 1e-13 && small > large / 10.0) {
        return std::format("defect {} then {}", large, small);
    }
    return large < 1e-5 ? fuzz::pass() : Verdict{std::format("defect {}", large)};
}

// One critical direction, where R has quadratic terms: x' = f, y' = -y + g, or x -> x + f,
// y -> y / 2 + g.
auto invariance_at_a_fold(const Ints& c, std::int64_t map, std::int64_t order) -> Verdict {
    const auto kind = map != 0 ? ReductionKind::map : ReductionKind::flow;
    Field f{.numeric = {}, .exact = {}, .names = {"x", "y"}};
    if (map != 0) {
        f.numeric = {{0, {1, 0}, 1.0}, {1, {0, 1}, 0.5}};
    } else {
        f.numeric = {{1, {0, 1}, -1.0}};
    }
    const auto monomials = higher(2);
    std::size_t next = 0;
    for (std::size_t i = 0; i < 2; ++i) {
        for (const auto& e : monomials) {
            f.numeric.push_back({i, e, static_cast<double>(c.at(next++ % c.size()))});
        }
    }
    const auto r = numeric_reduction(f.numeric, 2, {.kind = kind, .order = static_cast<std::size_t>(order)});
    if (!r) {
        return std::string{to_string_view(r.error())};
    }
    const double large = defect(f, *r, kind, 2e-3);
    const double small = defect(f, *r, kind, 1e-3);
    const double floor = 1e-15;
    if (large > floor && small > large / (order == 2 ? 6.0 : 12.0)) {
        return std::format("defect {} then {}", large, small);
    }
    return large < 1e-4 ? fuzz::pass() : Verdict{std::format("defect {}", large)};
}

// The same coefficients in exact and in double arithmetic.
auto exact_against_numeric(const Ints& c, std::int64_t w, std::int64_t states) -> Verdict {
    if (w == 0) {
        return fuzz::skip();
    }
    const std::size_t n = static_cast<std::size_t>(states);
    const Field f = field(c, w, n, ReductionKind::flow);
    const auto e = exact_reduction(f.exact, f.names);
    const auto d = numeric_reduction(f.numeric, n);
    if (!e || !d) {
        return "no reduction";
    }
    const auto a = hopf_coefficients(*e);
    const auto b = hopf_coefficients(*d);
    if (!a || !b) {
        return "no coefficients";
    }
    // The bases may differ by a complex factor s, which multiplies c1 by |s|^2.
    double first = 0.0;
    double second = 0.0;
    for (const auto& t : e->manifold) {
        if (t.exponents == std::vector<unsigned>{1, 0}) {
            first += std::pow(t.coefficient.re.to_double(), 2) + std::pow(t.coefficient.im.to_double(), 2);
        }
    }
    for (const auto& t : d->manifold) {
        if (t.exponents == std::vector<unsigned>{1, 0}) {
            second += std::norm(t.coefficient);
        }
    }
    const Complex exact = Complex{a->front().re.to_double(), a->front().im.to_double()} / first;
    const Complex numeric = b->front() / second;
    return std::abs(exact - numeric) <= 1e-7 * (1.0 + std::abs(exact))
               ? fuzz::pass()
               : Verdict{std::format("c1 {} {} against {} {}", exact.real(), exact.imag(), numeric.real(),
                                     numeric.imag())};
}

// Guckenheimer and Holmes (3.4.11): with x = i(z1 - z2), y = z1 + z2 the radius is 2 |z|, so
// Re c1 = 4 a.
auto against_guckenheimer(const Ints& c, std::int64_t w) -> Verdict {
    if (w <= 0) {
        return fuzz::skip();
    }
    const Field f = field(c, w, 2, ReductionKind::flow);
    const auto r = exact_reduction(f.exact, f.names);
    if (!r) {
        return std::string{to_string_view(r.error())};
    }
    const auto h = hopf_coefficients(*r);
    if (!h) {
        return "no coefficients";
    }
    const auto k = [&c](std::size_t i) { return static_cast<double>(c.at(i % c.size())); };
    const double fxx = 2 * k(0), fxy = k(1), fyy = 2 * k(2), gxx = 2 * k(7), gxy = k(8), gyy = 2 * k(9);
    const double third = 6 * k(3) + 2 * k(5) + 2 * k(11) + 6 * k(13);
    const double a = third / 16 +
                     (fxy * (fxx + fyy) - gxy * (gxx + gyy) - fxx * gxx + fyy * gyy) / (16 * static_cast<double>(w));
    const double got = h->front().re.to_double();
    return std::abs(got - 4 * a) <= 1e-12 * (1 + std::abs(a)) ? fuzz::pass()
                                                             : Verdict{std::format("{} against {}", got, 4 * a)};
}

// The variables in units of powers of two and time in another one: the eigenvalues follow, and c1 keeps its argument.
auto units_of_measurement(const Ints& c, std::int64_t w, std::int64_t states, const Ints& units, std::int64_t time)
    -> Verdict {
    if (w == 0) {
        return fuzz::skip();
    }
    const std::size_t n = static_cast<std::size_t>(states);
    Field f = field(c, w, n, ReductionKind::flow);
    const auto plain = numeric_reduction(f.numeric, n);
    for (auto& term : f.numeric) {
        auto shift = time - units.at(term.component);
        auto unit = units.begin();
        for (const unsigned e : term.exponents) {
            shift += static_cast<std::int64_t>(e) * *unit++;
        }
        term.coefficient = std::ldexp(term.coefficient, static_cast<int>(shift));
    }
    const auto other = numeric_reduction(f.numeric, n);
    if (!plain || !other) {
        return "no reduction";
    }
    if (plain->kept != other->kept) {
        return std::format("{} directions kept, not {}", other->kept, plain->kept);
    }
    for (const auto& [a, b] : std::views::zip(plain->eigenvalues, other->eigenvalues)) {
        if (std::abs(a - b * std::ldexp(1.0, static_cast<int>(-time))) > 1e-8 * (1.0 + std::abs(a))) {
            return "eigenvalues";
        }
    }
    const auto a = hopf_coefficients(*plain);
    const auto b = hopf_coefficients(*other);
    if (!a || !b) {
        return "no coefficients";
    }
    // Below this c1 is what is left of terms that cancel.
    if (std::abs(a->front()) < 1e-3) {
        return fuzz::pass();
    }
    return std::abs(a->front() / std::abs(a->front()) - b->front() / std::abs(b->front())) < 1e-7
               ? fuzz::pass()
               : Verdict{std::format("argument of c1 {} against {}", std::arg(b->front()), std::arg(a->front()))};
}

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

}  // namespace

auto main() -> int {
    const auto c = fuzz::vectors_of(fuzz::integers(-2, 2), 1, 14);
    const auto full = fuzz::vectors_of(fuzz::integers(-3, 3), 14, 14);
    const auto w = fuzz::integers(-3, 3);
    const auto states = fuzz::integers(2, 3);
    const auto order = fuzz::integers(0, 5);
    const auto yes = fuzz::integers(0, 1);
    return fuzz::Suite("fuzz: nimblecas.centre_manifold", 60)
        .function("exact_reduction",
                  [](const Ints& v, std::int64_t speed, std::int64_t n, std::int64_t o, std::int64_t whole,
                     std::int64_t map) {
                      const auto kind = static_cast<ReductionKind>(map);
                      const Field f = field(v, speed, static_cast<std::size_t>(n), kind);
                      return count(exact_reduction(
                          f.exact, f.names,
                          {.kind = kind, .order = static_cast<std::size_t>(o), .whole_space = whole != 0}));
                  },
                  c, w, states, order, yes, yes)
        .function("numeric_reduction",
                  [](const std::vector<double>& v, std::int64_t n, std::int64_t o, std::int64_t whole) {
                      std::vector<TaylorTerm> terms;
                      for (std::size_t i = 0; n > 0 && i < v.size(); ++i) {
                          std::vector<unsigned> e(static_cast<std::size_t>(n), 0U);
                          e.at(i % e.size()) = 1U + static_cast<unsigned>(i / 4 % 3);
                          terms.push_back({i / 2 % e.size(), e, v[i]});
                      }
                      return count(numeric_reduction(terms, static_cast<std::size_t>(n),
                                                     {.order = static_cast<std::size_t>(o), .whole_space = whole != 0}));
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.05), 0, 8),
                  fuzz::integers(0, 3), order, yes)
        .function("hopf_coefficients",
                  [](const Ints& v, std::int64_t speed) {
                      const Field f = field(v, speed, 2, ReductionKind::flow);
                      const auto e = exact_reduction(f.exact, f.names);
                      const auto d = numeric_reduction(f.numeric, 2);
                      if (!e || !d) {
                          return make_error<std::size_t>(!e ? e.error() : d.error());
                      }
                      const auto a = hopf_coefficients(*e);
                      const auto b = hopf_coefficients(*d);
                      return count(a && b ? Result<int>{1} : make_error<int>(!a ? a.error() : b.error()));
                  },
                  c, w)
        .law("invariance to the order computed", invariance, full, w, states, yes)
        .law("invariance with a critical real direction", invariance_at_a_fold, full, yes, fuzz::integers(2, 4))
        .law("units of measurement", units_of_measurement, full, w, states,
             fuzz::vectors_of(fuzz::integers(-30, 30), 3, 3), fuzz::integers(-60, 60))
        .law("exact and numeric agree", exact_against_numeric, full, w, states)
        .law("first coefficient against Guckenheimer and Holmes", against_guckenheimer, full, w)
        .run();
}
