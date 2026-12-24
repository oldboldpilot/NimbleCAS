// Fuzz tests for nimblecas.normal_forms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are defining identities: transform times matrix times transform is the form, the form
// has its defining shape, and it does not change under the equivalence it classifies.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.normal_forms;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;

using namespace nimblecas;

namespace {

using Poly = BigRationalPoly;
using Ints = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// --- Domains: lists of small integers that the laws read as matrices ------------------

auto digits() -> fuzz::Domain<Ints> {
    return {.draw =
                [](fuzz::Source& s) {
                    Ints v(64);
                    const bool sparse = s.chance(0.5);
                    for (auto& x : v) {
                        x = sparse && s.chance(0.6) ? 0
                                                    : static_cast<std::int64_t>(s.below(7)) - 3;
                    }
                    return v;
                },
            .simpler =
                [](const Ints& v) {
                    std::vector<Ints> out;
                    for (std::size_t k = 0; k < v.size(); ++k) {
                        if (v.at(k) != 0) {
                            out.push_back(v);
                            out.back().at(k) = 0;
                        }
                    }
                    return out;
                }};
}

// Reads integers cyclically.
class Reader {
public:
    explicit Reader(const Ints& v) : v_(v) {}
    auto next() -> std::int64_t { return v_.at(at_++ % v_.size()); }
    auto below(std::size_t bound) -> std::size_t {
        return static_cast<std::size_t>(std::llabs(next())) % bound;
    }

private:
    const Ints& v_;
    std::size_t at_{};
};

using Grid = std::vector<std::vector<BigRational>>;

auto make(Grid g) -> BigMatrix { return *BigMatrix::from_rows(std::move(g)); }

auto general(Reader& r, std::size_t m, std::size_t n) -> BigMatrix {
    Grid g(m, std::vector<BigRational>(n));
    for (auto& row : g) {
        for (auto& x : row) {
            x = q(r.next());
        }
    }
    return make(std::move(g));
}

// A product of elementary matrices: invertible, with small entries.
auto invertible(Reader& r, std::size_t n) -> BigMatrix {
    BigMatrix p = BigMatrix::identity(n);
    for (std::size_t step = 0; n > 1 && step < 4; ++step) {
        const std::size_t i = r.below(n);
        const std::size_t k = (i + 1 + r.below(n - 1)) % n;
        Grid e(n, std::vector<BigRational>(n));
        for (std::size_t d = 0; d < n; ++d) {
            e.at(d).at(d) = q(1);
        }
        e.at(i).at(k) = q(r.below(2) == 0 ? 1 : -1);
        p = *p.multiply(make(std::move(e)));
    }
    Grid scale(n, std::vector<BigRational>(n));
    for (std::size_t d = 0; d < n; ++d) {
        scale.at(d).at(d) = q(r.below(4) == 0 ? 2 : 1);
    }
    return *p.multiply(make(std::move(scale)));
}

// Square, with repeated eigenvalues and defective blocks often.
auto square(Reader& r) -> BigMatrix {
    const std::size_t n = 1 + r.below(4);
    if (r.below(2) == 0) {
        return general(r, n, n);
    }
    Grid j(n, std::vector<BigRational>(n));
    for (std::size_t i = 0; i < n; ++i) {
        j.at(i).at(i) = q(static_cast<std::int64_t>(r.below(3)) - 1);
        if (i + 1 < n && r.below(2) == 0) {
            j.at(i).at(i + 1) = q(1);
        }
    }
    const BigMatrix p = invertible(r, n);
    return *p.multiply(make(std::move(j)))->multiply(*p.solve(BigMatrix::identity(n)));
}

auto polynomial(Reader& r) -> Poly {
    std::vector<BigRational> c;
    for (std::size_t i = r.below(3); i > 0; --i) {
        c.push_back(q(r.next()));
    }
    return Poly::from_coeffs(std::move(c));
}

auto poly_matrix(Reader& r, std::size_t m, std::size_t n) -> PolyMatrix {
    PolyMatrix p = PolyMatrix::zero(m, n);
    for (auto& e : p.data) {
        e = polynomial(r);
    }
    return p;
}

auto unimodular(Reader& r, std::size_t n) -> PolyMatrix {
    PolyMatrix u = PolyMatrix::identity(n);
    for (std::size_t step = 0; n > 1 && step < 3; ++step) {
        const std::size_t i = r.below(n);
        const std::size_t k = (i + 1 + r.below(n - 1)) % n;
        PolyMatrix e = PolyMatrix::identity(n);
        e.at(i, k) = polynomial(r);
        u = *u.times(e);
    }
    return u;
}

auto inv(const BigMatrix& p) -> BigMatrix { return *p.solve(BigMatrix::identity(p.rows())); }
auto mul(const BigMatrix& a, const BigMatrix& b) -> BigMatrix { return *a.multiply(b); }
auto tr(const BigMatrix& a) -> BigMatrix { return *a.transpose(); }
auto regular(const BigMatrix& p) -> bool {
    const auto d = p.determinant();
    return d && !d->is_zero();
}

auto divides(const Poly& a, const Poly& b) -> bool {
    const auto d = b.divide(a);
    return d && d->remainder.is_zero();
}

auto monic(const Poly& p) -> bool { return p.leading_coefficient() == q(1); }

// --- Laws -------------------------------------------------------------------------

auto smith(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t m = 1 + r.below(3);
    const std::size_t n = 1 + r.below(3);
    const PolyMatrix a = poly_matrix(r, m, n);
    const auto s = polynomial_smith_form(a);
    if (!s || *s->left.times(a)->times(s->right) != s->form) {
        return "certificate";
    }
    if (!*s->left.is_unimodular() || !*s->right.is_unimodular()) {
        return "not unimodular";
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && !s->form.at(i, j).is_zero()) {
                return "not diagonal";
            }
        }
    }
    for (std::size_t i = 0; i < std::min(m, n); ++i) {
        const Poly& d = s->form.at(i, i);
        if (!d.is_zero() && !monic(d)) {
            return "not monic";
        }
        if (i > 0 && !d.is_zero() &&
            (s->form.at(i - 1, i - 1).is_zero() || !divides(s->form.at(i - 1, i - 1), d))) {
            return "divisibility";
        }
    }
    const PolyMatrix b = *unimodular(r, m).times(a)->times(unimodular(r, n));
    if (polynomial_smith_form(b)->form != s->form) {
        return "not invariant under equivalence";
    }
    const auto pair = polynomial_equivalence(a, b);
    return holds(pair && *pair && *(*pair)->left.times(a)->times((*pair)->right) == b &&
                     *(*pair)->left.is_unimodular() && *(*pair)->right.is_unimodular(),
                 "polynomial_equivalence");
}

auto echelon(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t m = 1 + r.below(3);
    const std::size_t n = 1 + r.below(3);
    const PolyMatrix a = poly_matrix(r, m, n);
    const PolyMatrix b = *unimodular(r, m).times(a);
    const auto h = polynomial_hermite_form(a);
    const auto p = popov_form(a);
    if (!h || !p || *h->transform.times(a) != h->form || *p->transform.times(a) != p->form ||
        !*h->transform.is_unimodular() || !*p->transform.is_unimodular()) {
        return "certificate";
    }
    if (polynomial_hermite_form(b)->form != h->form) {
        return "Hermite form is not unique";
    }
    if (popov_form(b)->form != p->form) {
        return "Popov form is not unique";
    }
    std::size_t previous = 0;
    for (std::size_t i = 0; i < m; ++i) {
        std::size_t c = 0;
        while (c < n && h->form.at(i, c).is_zero()) {
            ++c;
        }
        if (c == n) {
            previous = n;
            continue;
        }
        if ((i > 0 && c <= previous) || !monic(h->form.at(i, c))) {
            return "Hermite shape";
        }
        for (std::size_t k = 0; k < i; ++k) {
            if (h->form.at(k, c).degree() >= h->form.at(i, c).degree()) {
                return "Hermite reduction";
            }
        }
        previous = c;
    }
    for (std::size_t i = 0; i < m; ++i) {
        std::size_t column = n;
        std::int64_t degree = -1;
        for (std::size_t j = 0; j < n; ++j) {
            if (p->form.at(i, j).degree() >= degree && p->form.at(i, j).degree() >= 0) {
                degree = p->form.at(i, j).degree();
                column = j;
            }
        }
        if (column == n) {
            continue;
        }
        for (std::size_t k = 0; k < m; ++k) {
            if (k != i && p->form.at(k, column).degree() >= degree) {
                return "Popov column degrees";
            }
        }
        if (!monic(p->form.at(i, column))) {
            return "Popov pivot";
        }
    }
    return fuzz::pass();
}

auto value_at(const Poly& p, std::int64_t t) -> BigRational { return *p.evaluate(q(t)); }

auto mcmillan(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t m = 1 + r.below(3);
    const std::size_t n = 1 + r.below(3);
    std::vector<PolynomialRatio> g;
    for (std::size_t k = 0; k < m * n; ++k) {
        const Poly den = Poly::from_coeffs({q(r.next()), q(r.below(2) == 0 ? 0 : 1)});
        g.push_back({.numerator = polynomial(r), .denominator = den.is_zero() ? Poly::constant(q(1)) : den});
    }
    const auto f = smith_mcmillan_form(m, n, g);
    if (!f) {
        return "refused";
    }
    for (std::size_t i = 0; i < f->diagonal.size(); ++i) {
        const auto& d = f->diagonal.at(i);
        const auto common = d.numerator.gcd(d.denominator);
        if (!monic(d.denominator) || !common || common->degree() != 0) {
            return "not reduced";
        }
        if (i > 0 && (!divides(f->diagonal.at(i - 1).numerator, d.numerator) ||
                      !divides(d.denominator, f->diagonal.at(i - 1).denominator))) {
            return "divisibility";
        }
    }
    // At points away from the poles, L G R is the diagonal.
    for (std::int64_t t = 11; t <= 13; ++t) {
        Grid left(m, std::vector<BigRational>(m));
        Grid middle(m, std::vector<BigRational>(n));
        Grid right(n, std::vector<BigRational>(n));
        Grid expected(m, std::vector<BigRational>(n));
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                left.at(i).at(j) = value_at(f->left.at(i, j), t);
            }
            for (std::size_t j = 0; j < n; ++j) {
                const auto& e = g.at(i * n + j);
                middle.at(i).at(j) =
                    *value_at(e.numerator, t).divide(value_at(e.denominator, t));
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                right.at(i).at(j) = value_at(f->right.at(i, j), t);
            }
        }
        for (std::size_t i = 0; i < f->diagonal.size(); ++i) {
            expected.at(i).at(i) = *value_at(f->diagonal.at(i).numerator, t)
                                        .divide(value_at(f->diagonal.at(i).denominator, t));
        }
        if (!(mul(mul(make(left), make(middle)), make(right)) == make(expected))) {
            return "certificate";
        }
    }
    return fuzz::pass();
}

auto rational_forms(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const BigMatrix a = square(r);
    const BigMatrix p = invertible(r, a.rows());
    const BigMatrix b = mul(mul(inv(p), a), p);
    for (const bool primary : {false, true}) {
        const auto x = primary ? primary_rational_form(a) : invariant_rational_form(a);
        const auto y = primary ? primary_rational_form(b) : invariant_rational_form(b);
        if (!x || !y) {
            return "refused";
        }
        if (!regular(x->transform) || !(mul(a, x->transform) == mul(x->transform, x->form))) {
            return "certificate";
        }
        if (!(x->form == y->form)) {
            return "similar matrices with different forms";
        }
        if (!primary) {
            for (std::size_t i = 1; i < x->blocks.size(); ++i) {
                if (!divides(x->blocks.at(i - 1), x->blocks.at(i))) {
                    return "invariant factors do not divide";
                }
            }
        }
    }
    // The invariant factors are the nonconstant entries of the Smith form of x I - A.
    const auto smithed = PolyMatrix::characteristic(a).and_then(polynomial_smith_form);
    const auto blocks = invariant_rational_form(a)->blocks;
    std::size_t k = 0;
    for (std::size_t i = 0; smithed && i < a.rows(); ++i) {
        if (smithed->form.at(i, i).degree() > 0 &&
            (k >= blocks.size() || !smithed->form.at(i, i).is_equal(blocks.at(k++)))) {
            return "blocks are not the Smith form of x I - A";
        }
    }
    if (!smithed || k != blocks.size()) {
        return "invariant factors missing";
    }
    const auto s = similarity_transform(a, b);
    if (!s || !*s || !regular(**s) || !(mul(a, **s) == mul(**s, b))) {
        return "similarity_transform";
    }
    // A shift of the spectrum changes the trace.
    const auto other = similarity_transform(a, *a.add(BigMatrix::identity(a.rows())));
    return holds(other && !*other, "A is not similar to A + I");
}

auto weyr(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(5);
    std::vector<std::vector<Rational>> j(n, std::vector<Rational>(n, Rational::from_int(0)));
    for (std::size_t i = 0; i < n; ++i) {
        j.at(i).at(i) = Rational::from_int(static_cast<std::int64_t>(r.below(2)));
        if (i + 1 < n && r.below(3) != 0) {
            j.at(i).at(i + 1) = Rational::from_int(1);
        }
    }
    const Matrix a = *Matrix::from_rows(j);
    const auto w = weyr_form(a);
    if (!w) {
        return w == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto det = w->transform.determinant();
    if (!det || det->is_zero() ||
        *a.multiply(w->transform) != *w->transform.multiply(w->form)) {
        return "certificate";
    }
    std::size_t total = 0;
    for (const auto& c : w->characteristics) {
        if (!std::ranges::is_sorted(c, std::greater<>{})) {
            return "characteristic";
        }
        total += std::ranges::fold_left(c, std::size_t{0}, std::plus<>{});
    }
    return holds(total == n, "sizes");
}

auto rank_equivalence(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t m = 1 + r.below(4);
    const std::size_t n = 1 + r.below(4);
    const BigMatrix a = general(r, m, n);
    const BigMatrix b = mul(mul(invertible(r, m), a), invertible(r, n));
    const auto e = equivalence_transform(a, b);
    return holds(e && *e && regular((*e)->left) && regular((*e)->right) &&
                     mul(mul((*e)->left, a), (*e)->right) == b,
                 "equivalence_transform");
}

// A pencil from Kronecker blocks and random entries, hidden by an equivalence.
auto draw_pencil(Reader& r) -> std::pair<BigMatrix, BigMatrix> {
    const std::size_t m = 1 + r.below(4);
    const std::size_t n = 1 + r.below(4);
    BigMatrix a = general(r, m, n);
    BigMatrix b = general(r, m, n);
    if (r.below(2) == 0) {
        // Entries near the diagonal only: singular and infinite structure.
        Grid x(m, std::vector<BigRational>(n));
        Grid y = x;
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = i; j < std::min(n, i + 2); ++j) {
                x.at(i).at(j) = q(static_cast<std::int64_t>(r.below(2)));
                y.at(i).at(j) = q(static_cast<std::int64_t>(r.below(2)));
            }
        }
        a = make(std::move(x));
        b = make(std::move(y));
    }
    return {std::move(a), std::move(b)};
}

// Two laws, not one: an exact 4 x 4 pencil takes about half a second a call.
auto pencils(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const auto [a, b] = draw_pencil(r);
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    const auto k = kronecker_form(a, b);
    if (!k) {
        return std::format("refused: {}", to_string_view(k.error()));
    }
    if (!regular(k->left) || !regular(k->right) || !(mul(mul(k->left, a), k->right) == k->a) ||
        !(mul(mul(k->left, b), k->right) == k->b)) {
        return "certificate";
    }
    const auto w = weierstrass_form(a, b);
    const bool is_regular = m == n && k->right_indices.empty() && k->left_indices.empty();
    return holds(w.has_value() == is_regular, "weierstrass_form domain");
}

auto pencil_invariance(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const auto [a, b] = draw_pencil(r);
    const auto k = kronecker_form(a, b);
    const BigMatrix p = invertible(r, a.rows());
    const BigMatrix s = invertible(r, a.cols());
    const auto other = kronecker_form(mul(mul(p, a), s), mul(mul(p, b), s));
    return holds(k && other && other->a == k->a && other->b == k->b,
                 "not invariant under strict equivalence");
}

auto symmetric(Reader& r, std::size_t n, std::int64_t sign) -> BigMatrix {
    const BigMatrix a = general(r, n, n);
    return sign > 0 ? *a.add(tr(a)) : *a.subtract(tr(a));
}

auto congruence(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(4);
    const BigMatrix a = symmetric(r, n, 1);
    const BigMatrix p = invertible(r, n);
    const BigMatrix b = mul(mul(tr(p), a), p);
    const auto x = congruence_diagonalization(a);
    const auto y = congruence_diagonalization(b);
    if (!x || !y) {
        return "refused";
    }
    if (!regular(x->transform) || !(mul(mul(tr(x->transform), a), x->transform) == x->diagonal)) {
        return "certificate";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && !x->diagonal.at(i, j).is_zero()) {
                return "not diagonal";
            }
        }
    }
    if (x->positive != y->positive || x->negative != y->negative || x->zero != y->zero ||
        static_cast<std::int64_t>(x->positive + x->negative) != a.rank()) {
        return "inertia is not invariant";
    }
    const auto s = congruence_transform(a, b);
    if (!s) {
        return holds(s == std::unexpected(MathError::not_implemented), "congruence_transform failed");
    }
    return holds(s->has_value() && regular(**s) && mul(mul(tr(**s), a), **s) == b,
                 "denied or miscertified a congruence");
}

auto skew(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(6);
    const BigMatrix a = symmetric(r, n, -1);
    const auto f = skew_normal_form(a);
    if (!f || !regular(f->transform) || !(mul(mul(tr(f->transform), a), f->transform) == f->form) ||
        static_cast<std::int64_t>(f->rank) != a.rank()) {
        return "certificate";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const bool paired = i < f->rank && (i ^ 1U) == j;
            if (f->form.at(i, j) != (paired ? q(i < j ? 1 : -1) : q(0))) {
                return "shape";
            }
        }
    }
    const auto pf = pfaffian(a);
    const BigMatrix p = general(r, n, n);
    const BigMatrix b = mul(mul(tr(p), a), p);
    const auto moved = pfaffian(b);
    if (!pf || !moved || pf->multiply(*pf) != *a.determinant() ||
        *moved != pf->multiply(*p.determinant())) {
        return "pfaffian";
    }
    const BigMatrix u = invertible(r, n);
    const BigMatrix c = mul(mul(tr(u), a), u);
    const auto s = congruence_transform(a, c);
    return holds(s && *s && mul(mul(tr(**s), a), **s) == c, "skew congruence");
}

auto nonnegative(const Ints& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(6);
    Grid g(n, std::vector<BigRational>(n));
    for (auto& row : g) {
        for (auto& x : row) {
            x = q(r.below(4) == 1 ? 1 : 0);
        }
    }
    const BigMatrix a = make(g);
    const auto f = nonnegative_frobenius_form(a);
    if (!f || !std::ranges::is_permutation(f->order, std::views::iota(std::size_t{0}, n))) {
        return "not a permutation";
    }
    std::vector<std::size_t> block;
    for (std::size_t b = 0; b < f->block_sizes.size(); ++b) {
        block.insert(block.end(), f->block_sizes.at(b), b);
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (f->form.at(i, j) != a.at(f->order.at(i), f->order.at(j)) ||
                (block.at(i) > block.at(j) && !f->form.at(i, j).is_zero())) {
                return "not block upper triangular";
            }
        }
    }
    // Primitive exactly when a high power is positive (Wielandt: n^2 - 2n + 2 suffices), and
    // irreducible exactly when (I + A)^(n-1) is.
    const auto positive_power = [n](const BigMatrix& m, std::size_t k) {
        BigMatrix p = BigMatrix::identity(n);
        for (std::size_t i = 0; i < k; ++i) {
            p = mul(p, m);
        }
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (p.at(i, j).is_zero()) {
                    return false;
                }
            }
        }
        return true;
    };
    const bool connected = positive_power(*a.add(BigMatrix::identity(n)), n - 1) &&
                           !(n == 1 && a.at(0, 0).is_zero());
    return holds(f->irreducible == connected &&
                     f->primitive == positive_power(a, n * n - 2 * n + 2),
                 "irreducible or primitive");
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("normal_forms", 200);
    const auto lists = digits();
    // The contract of each function.
    const auto on_square = [](auto f) {
        return [f](const Ints& v) {
            Reader r(v);
            return f(square(r));
        };
    };
    const auto on_poly = [](auto f) {
        return [f](const Ints& v) {
            Reader r(v);
            const std::size_t m = 1 + r.below(3);
            const std::size_t n = 1 + r.below(3);
            return f(poly_matrix(r, m, n));
        };
    };
    suite.function("polynomial_smith_form", on_poly([](const PolyMatrix& m) {
                       return polynomial_smith_form(m).transform(
                           [](const PolynomialSmith& s) { return s.form.rows; });
                   }),
                   lists);
    suite.function("polynomial_hermite_form", on_poly([](const PolyMatrix& m) {
                       return polynomial_hermite_form(m).transform(
                           [](const RowForm& s) { return s.form.rows; });
                   }),
                   lists);
    suite.function("popov_form", on_poly([](const PolyMatrix& m) {
                       return popov_form(m).transform([](const RowForm& s) { return s.form.rows; });
                   }),
                   lists);
    suite.function("polynomial_equivalence", on_poly([](const PolyMatrix& m) {
                       return polynomial_equivalence(m, m).transform(
                           [](const auto& p) { return p.has_value(); });
                   }),
                   lists);
    suite.function("smith_mcmillan_form",
                   [](std::int64_t m, std::int64_t n) {
                       const PolynomialRatio one{.numerator = Poly::constant(q(1)),
                                                 .denominator = Poly::constant(q(1))};
                       return smith_mcmillan_form(static_cast<std::size_t>(m),
                                                  static_cast<std::size_t>(n), {one, one})
                           .transform([](const SmithMcMillan& s) { return s.diagonal.size(); });
                   },
                   fuzz::integers(-1, 3), fuzz::integers(-1, 3));
    suite.function("invariant_rational_form", on_square([](const BigMatrix& a) {
                       return invariant_rational_form(a).transform(
                           [](const SimilarityForm& s) { return s.form; });
                   }),
                   lists);
    suite.function("primary_rational_form", on_square([](const BigMatrix& a) {
                       return primary_rational_form(a).transform(
                           [](const SimilarityForm& s) { return s.form; });
                   }),
                   lists);
    suite.function("similarity_transform", on_square([](const BigMatrix& a) {
                       return similarity_transform(a, tr(a)).transform(
                           [](const auto& s) { return s.has_value(); });
                   }),
                   lists);
    suite.function("weyr_form",
                   [](const Matrix& a) {
                       return weyr_form(a).transform([](const WeyrForm& w) { return w.form; });
                   },
                   fuzz::Arbitrary<Matrix>::make());
    suite.function("equivalence_transform", on_square([](const BigMatrix& a) {
                       return equivalence_transform(a, tr(a)).transform(
                           [](const auto& e) { return e.has_value(); });
                   }),
                   lists);
    suite.function("kronecker_form", on_square([](const BigMatrix& a) {
                       return kronecker_form(a, tr(a)).transform(
                           [](const KroneckerForm& k) { return k.a; });
                   }),
                   lists);
    suite.function("weierstrass_form", on_square([](const BigMatrix& a) {
                       return weierstrass_form(a, BigMatrix::identity(a.rows()))
                           .transform([](const KroneckerForm& k) { return k.a; });
                   }),
                   lists);
    suite.function("congruence_diagonalization", on_square([](const BigMatrix& a) {
                       return congruence_diagonalization(a).transform(
                           [](const CongruenceDiagonal& d) { return d.diagonal; });
                   }),
                   lists);
    suite.function("skew_normal_form", on_square([](const BigMatrix& a) {
                       return skew_normal_form(a).transform(
                           [](const SkewForm& s) { return s.form; });
                   }),
                   lists);
    suite.function("pfaffian", on_square([](const BigMatrix& a) { return pfaffian(a); }), lists);
    suite.function("congruence_transform", on_square([](const BigMatrix& a) {
                       return congruence_transform(a, tr(a)).transform(
                           [](const auto& s) { return s.has_value(); });
                   }),
                   lists);
    suite.function("nonnegative_frobenius_form", on_square([](const BigMatrix& a) {
                       return nonnegative_frobenius_form(a).transform(
                           [](const NonnegativeForm& f) { return f.form; });
                   }),
                   lists);
    suite.excluded("PolyMatrix::at", "element access with a stated precondition, used throughout");

    suite.law("zero_identity_characteristic_times_is_unimodular_smith", smith, lists);
    suite.law("hermite_popov", echelon, lists);
    suite.law("smith_mcmillan", mcmillan, lists);
    suite.law("rational_forms", rational_forms, lists);
    suite.law("weyr", weyr, lists);
    suite.law("rank_equivalence", rank_equivalence, lists);
    suite.law("pencils", pencils, lists);
    suite.law("pencil_invariance", pencil_invariance, lists);
    suite.law("congruence", congruence, lists);
    suite.law("skew", skew, lists);
    suite.law("nonnegative", nonnegative, lists);
    return suite.run();
}
