// Fuzz tests for nimblecas.clifford_calculus (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Fields are random polynomials with values in algebras of random forms. The derivative is checked by its square, by the rule for products
// with functions and by reversion; forms by d, the star and the codifferential of the books; integrals by the Pfaffian of
// nimblecas.normal_forms.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.clifford_calculus;
import nimblecas.forms;
import nimblecas.fuzz;
import nimblecas.normal_forms;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;

using namespace nimblecas;

namespace {

using F = CliffordElement<Expr>;
using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
const CoordinateNames kNames{"x", "y", "z", "w"};
auto names(std::size_t n) -> CoordinateNames { return {kNames.begin(), kNames.begin() + static_cast<std::ptrdiff_t>(n)}; }

auto polynomial(fuzz::Source& s, std::size_t n, std::size_t first) -> Expr {
    Expr sum = Expr::integer(0);
    const std::uint64_t terms = s.below(3);
    for (std::uint64_t t = 0; t < terms; ++t) {
        const auto factor = static_cast<std::int64_t>(s.below(7)) - 3;
        Expr term = Expr::integer(factor);
        for (std::size_t k = first; k < n; ++k) {
            const auto power = static_cast<std::int64_t>(s.below(3));
            term = term.mul(Expr::symbol(kNames[k]).pow(Expr::integer(power)));
        }
        sum = sum.add(term);
    }
    return sum;
}

struct Case {
    ConstantMetric g;
    F f;
    F h;       // without the first coordinate
    Expr c;    // a function
    [[nodiscard]] auto n() const -> std::size_t { return g.size(); }
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[form {}: {} | {} | {}]", fuzz::show(g), f.to_string(), h.to_string(), c.to_string()); }
};
// Forms with det g != 0; with a square for |det g| if asked for.
auto cases(std::size_t most, bool square) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = s.below(most) + 1;
        ConstantMetric g(n, std::vector<BigRational>(n));
        CliffordAlgebra algebra;
        for (bool found = false; !found;) {
            const bool full = !square && s.chance(0.4);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j <= i; ++j) {
                    const auto v = static_cast<std::int64_t>(s.below(5)) - 2;
                    const std::int64_t unit = std::abs(v) == 2 ? 2 * v : (v == 0 ? 1 : v);  // 4, -4, 1 or -1
                    g[i][j] = g[j][i] = whole(i == j ? (square ? unit : v) : (full ? v : 0));
                }
            }
            algebra = CliffordAlgebra::from_form(g).value_or(CliffordAlgebra{});
            found = !algebra.determinant().is_zero();
        }
        const auto field = [&](std::size_t first) {
            std::vector<Expr> c;
            for (std::size_t m = 0; m < algebra.dimension(); ++m) {
                c.push_back(s.chance(0.5) ? polynomial(s, n, first) : Expr::integer(0));
            }
            return F::make(algebra, std::move(c)).value_or(F{});
        };
        F f = field(0);
        F h = field(1);
        Expr c = polynomial(s, n, 0);
        return Case{std::move(g), std::move(f), std::move(h), std::move(c)};
    }};
}
auto plus(const Result<F>& a, const Result<F>& b) -> Result<F> { return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); }); }

auto derivatives(const Case& c) -> fuzz::Verdict {
    const auto x = names(c.n());
    const auto d = [&](const Result<F>& f) { return f.and_then([&](const F& v) { return vector_derivative(v, x); }); };
    const auto once = d(c.f);
    if (d(once) != clifford_laplacian(c.f, x) || !once) {
        return "D D is not the Laplacian";
    }
    if (vector_derivative_parts(c.f, x).and_then([](const DerivativeParts& p) { return p.inner.add(p.outer); }) != once) {
        return "the parts";
    }
    // reverse(D F) = reverse(F) D.
    const auto back = c.f.reverse().and_then([&](const F& v) { return right_vector_derivative(v, x); });
    if (once.and_then([](const F& v) { return v.reverse(); }) != back) {
        return "the derivative from the right";
    }
    // D (c F) = (D c) F + c D F for a function c.
    const auto scalar = F::scalar(c.f.algebra(), c.c);
    const auto rule = plus(zip_results(d(scalar), Result<F>{c.f}).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }), once.and_then([&](const F& v) { return v.scale(c.c); }));
    if (d(c.f.scale(c.c)) != rule) {
        return "the rule for a product";
    }
    // e_i . D is the derivative by x_i: D (e_i . x) = e_i.
    for (std::size_t i = 0; i < c.n(); ++i) {
        const auto e = F::generator(c.f.algebra(), i + 1);
        const auto along = e.and_then([&](const F& v) {
            std::vector<Expr> point;
            std::ranges::transform(x, std::back_inserter(point), [](const std::string& name) { return Expr::symbol(name); });
            return F::vector(v.algebra(), point).and_then([&](const F& p) { return v.left_contraction(p); });
        });
        if (d(along) != e) {
            return "D (e_i . x) != e_i";
        }
    }
    return holds(!vector_derivative(c.f, names(c.n() == 4 ? 3 : c.n() + 1)).has_value(), "a wrong number of names");
}

auto monogenic(const Case& c) -> fuzz::Verdict {
    const auto x = names(c.n());
    const auto extension = monogenic_extension(c.h, x);
    if (!extension) {
        // Only where e^1 is a null vector.
        const auto minor = CliffordAlgebra::from_form(c.g).transform([&](const CliffordAlgebra& a) { return a.determinant(); });
        const auto first = vector_derivative(F::scalar(c.f.algebra(), Expr::symbol("x")).value_or(F{}), x).and_then([](const F& e) { return e.multiply(e); }).transform(&F::is_zero);
        return holds(minor.has_value() && first == true, "no extension");
    }
    if (extension.and_then([&](const F& f) { return is_monogenic(f, x); }) != Proof::yes) {
        return "D F != 0";
    }
    const auto at_zero = extension.and_then([&](const F& f) {
        std::vector<Expr> values;
        std::ranges::transform(f.coefficients(), std::back_inserter(values), [](const Expr& e) { return substitute(e, Expr::symbol("x"), Expr::integer(0)); });
        return F::make(f.algebra(), std::move(values));
    });
    if (at_zero != c.h) {
        return "the values for x = 0";
    }
    const bool constant = vector_derivative(c.f, x).transform(&F::is_zero) == true;
    return holds(is_monogenic(c.f, x) == (constant ? Proof::yes : Proof::no), "is_monogenic of any field");
}

auto forms(const Case& c, std::int64_t seed) -> fuzz::Verdict {
    const std::size_t n = c.n();
    const auto x = names(n);
    const std::size_t p = static_cast<std::size_t>(seed) % (n + 1);
    // f belongs to g; as a form it is read in the algebra of the inverse form.
    const auto parts = forms_of_clifford(c.f, x);
    return parts.transform([&](const std::vector<DifferentialForm>& all) -> fuzz::Verdict {
        const DifferentialForm& w = all[p];
        const auto element = clifford_of_form(w, c.g);
        if (element.and_then([&](const F& f) { return forms_of_clifford(f, x); }).transform([&](const auto& back) { return back[p] == w; }) != true) {
            return "there and back";
        }
        const auto star = [&](const Result<DifferentialForm>& f) { return f.and_then([&](const DifferentialForm& v) { return constant_metric_hodge_star(v, c.g); }); };
        const auto d = [](const Result<DifferentialForm>& f) { return f.and_then(exterior_derivative); };
        const auto scaled = [&](const Result<DifferentialForm>& f, std::int64_t sign) {
            return f.and_then([&](const DifferentialForm& v) {
                return DifferentialForm::scalar(x, Expr::integer(sign)).and_then([&](const DifferentialForm& s) { return wedge(s, v); });
            });
        };
        // Equal after expansion.
        const auto same = [&](const Result<DifferentialForm>& a, const Result<DifferentialForm>& b) {
            const auto expanded = [&](const Result<DifferentialForm>& f) { return f.and_then([&](const DifferentialForm& v) { return clifford_of_form(v, c.g); }); };
            return a.has_value() && expanded(a) == expanded(b);
        };
        const std::int64_t signature = c.f.algebra().signature().q % 2 == 0 ? 1 : -1;
        const auto parity = [](std::size_t k) { return k % 2 == 0 ? std::int64_t{1} : std::int64_t{-1}; };
        if (!same(star(star(w)), scaled(w, signature * parity(p * (n - p))))) {
            return "** w = (-1)^(p (n - p) + q) w";
        }
        const auto delta = constant_metric_codifferential(w, c.g);
        if (p == 0) {
            return holds(delta.transform(&DifferentialForm::is_zero) == true, "delta of a function");
        }
        // delta = (-1)^(n (p + 1) + 1 + q) * d * on forms of degree p.
        if (!same(delta, scaled(star(d(star(w))), signature * parity(n * (p + 1) + 1)))) {
            return "delta is not * d *";
        }
        // The operator of Kaehler and Dirac is d - delta.
        const auto whole_derivative = element.and_then([&](const F& f) { return kaehler_dirac_operator(f, x); }).and_then([&](const F& f) { return forms_of_clifford(f, x); });
        const auto up = d(w);
        const std::size_t above = p + 1;
        const std::size_t below = p - 1;
        return holds(whole_derivative.transform([&](const auto& v) { return (p == n || same(v[above], up)) && same(scaled(delta, -1), v[below]); }) == true, "the operator is not d - delta");
    }).value_or("no forms");
}

auto grassmann(const std::vector<std::int64_t>& v, std::int64_t size, std::int64_t i, std::int64_t j) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const auto algebra = CliffordAlgebra::make({0, 0, n}).value_or(CliffordAlgebra{});
    std::size_t next = 0;
    const auto draw = [&] {
        const std::size_t place = next++ % v.size();
        return whole(v[place] + static_cast<std::int64_t>(next % 3) - 1);
    };
    // The Pfaffian.
    std::map<std::uint32_t, BigRational> terms;
    std::vector<std::vector<BigRational>> a(n, std::vector<BigRational>(n));
    for (std::size_t q = 0; q < n; ++q) {
        for (std::size_t p = 0; p < q; ++p) {
            const BigRational value = draw();
            a[p][q] = value;
            a[q][p] = value.negate();
            terms.emplace((1U << p) | (1U << q), value);
        }
    }
    const auto m = E::from_terms(algebra, terms);
    const auto exponential = m.and_then([](const E& e) { return outer_exponential(e); });
    if (exponential.and_then([](const E& e) { return berezin_integral(e); }) != BigMatrix::from_rows(a).and_then(pfaffian)) {
        return "the Pfaffian";
    }
    // Derivatives anticommute, and obey d_i (e_i ^ F) + e_i ^ d_i F = F.
    std::vector<BigRational> c(algebra.dimension());
    std::ranges::generate(c, draw);
    const auto f = E::make(algebra, std::move(c));
    const auto by = [](const Result<E>& e, std::int64_t k) { return e.and_then([&](const E& x) { return grassmann_derivative(x, static_cast<std::size_t>(k)); }); };
    if (i > size || j > size) {
        return holds(!by(f, std::max(i, j)).has_value(), "a variable that is not there");
    }
    if (by(by(f, i), j) != by(by(f, j), i).and_then([](const E& x) { return x.negate(); })) {
        return "the derivatives do not anticommute";
    }
    const auto e = E::generator(algebra, static_cast<std::size_t>(i));
    const auto wedge_with = [&](const Result<E>& x) { return zip_results(e, x).and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); }); };
    return holds(zip_results(by(wedge_with(f), i), wedge_with(by(f, i))).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); }) == f, "d_i e_i + e_i d_i != 1");
}

}  // namespace

auto main() -> int {
    const auto list = fuzz::vectors_of(fuzz::integers(-4, 4), 5, 12);
    return fuzz::Suite("nimblecas.clifford_calculus", 40)
        .law("vector_derivative", derivatives, cases(3, false))
        .law("right_vector_derivative", derivatives, cases(3, false))
        .law("vector_derivative_parts", derivatives, cases(4, false))
        .law("clifford_laplacian", derivatives, cases(3, false))
        .law("monogenic_extension", monogenic, cases(3, false))
        .law("is_monogenic", monogenic, cases(3, false))
        .law("clifford_of_form", forms, cases(3, true), fuzz::integers(0, 100))
        .law("forms_of_clifford", forms, cases(3, true), fuzz::integers(0, 100))
        .law("constant_metric_hodge_star", forms, cases(4, true), fuzz::integers(0, 100))
        .law("kaehler_dirac_operator", forms, cases(4, true), fuzz::integers(0, 100))
        .law("constant_metric_codifferential", forms, cases(4, true), fuzz::integers(0, 100))
        .law("grassmann_derivative", grassmann, list, fuzz::integers(1, 6), fuzz::integers(1, 6), fuzz::integers(1, 6))
        .law("berezin_integral", grassmann, list, fuzz::integers(1, 6), fuzz::integers(1, 6), fuzz::integers(1, 6))
        .law("outer_exponential", grassmann, list, fuzz::integers(1, 6), fuzz::integers(1, 6), fuzz::integers(1, 6))
        .run();
}
