// Known-answer tests for nimblecas.normal_forms.
// @author Olumuyiwa Oluwasanmi
//
// The expected forms are hand derivations; where a certificate is returned it is verified.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.normal_forms;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;

namespace {

using Poly = BigRationalPoly;

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// Coefficients from the constant term.
auto poly(const std::vector<std::int64_t>& c) -> Poly {
    std::vector<BigRational> v;
    for (const auto x : c) {
        v.push_back(q(x));
    }
    return Poly::from_coeffs(std::move(v));
}

auto big(const std::vector<std::vector<std::int64_t>>& rows) -> BigMatrix {
    std::vector<std::vector<BigRational>> r;
    for (const auto& row : rows) {
        r.emplace_back();
        for (const auto v : row) {
            r.back().push_back(q(v));
        }
    }
    return *BigMatrix::from_rows(std::move(r));
}

auto polys(std::size_t rows, std::size_t cols,
           const std::vector<std::vector<std::int64_t>>& entries) -> PolyMatrix {
    PolyMatrix m = PolyMatrix::zero(rows, cols);
    for (std::size_t k = 0; k < entries.size(); ++k) {
        m.data.at(k) = poly(entries.at(k));
    }
    return m;
}

auto product(const BigMatrix& a, const BigMatrix& b) -> BigMatrix { return *a.multiply(b); }

auto transpose(const BigMatrix& a) -> BigMatrix { return *a.transpose(); }

auto is_similarity(const BigMatrix& a, const SimilarityForm& f) -> bool {
    const auto det = f.transform.determinant();
    return det && !det->is_zero() && product(a, f.transform) == product(f.transform, f.form);
}

}  // namespace

auto main() -> int {
    nimblecas::testing::TestSuite suite("normal_forms");

    suite.test("Smith, Hermite, Popov", [](TestContext& t) {
        const PolyMatrix d = polys(2, 2, {{0, 1}, {}, {}, {-1, 1}});  // diag(x, x - 1)
        const auto s = polynomial_smith_form(d);
        t.expect(s && s->form == polys(2, 2, {{1}, {}, {}, {0, -1, 1}}), "diag(1, x^2 - x)");
        t.expect_that(s, [&](const auto& got) { return got.left.times(d).transform([&](const auto& value) { return *value.times(got.right) == got.form; }).value_or(false); }, "Smith certificate");
        t.expect(s && *s->left.is_unimodular() && *s->right.is_unimodular(), "unimodular");
        t.expect(!*d.is_unimodular(), "diag(x, x - 1) is not");

        const PolyMatrix m = polys(2, 2, {{0, 1}, {1}, {0, 0, 1}, {1, 1}});
        const auto h = polynomial_hermite_form(m);
        t.expect(h && h->form == polys(2, 2, {{0, 1}, {}, {}, {1}}), "Hermite");
        t.expect(h && *h->transform.times(m) == h->form, "Hermite certificate");

        // (x^2, 1; x, x) is already in Popov form, with the rows in degree order swapped.
        const PolyMatrix r = polys(2, 2, {{0, 0, 1}, {1}, {0, 1}, {0, 1}});
        const auto p = popov_form(r);
        t.expect(p && p->form == polys(2, 2, {{0, 1}, {0, 1}, {0, 0, 1}, {1}}), "Popov order");
        const auto again = popov_form(*polys(2, 2, {{1}, {0, 0, 1}, {}, {1}}).times(r));
        t.expect(p && again && again->form == p->form, "Popov is an invariant");
    });

    suite.test("Smith-McMillan", [](TestContext& t) {
        const PolynomialRatio zero{.numerator = {}, .denominator = poly({1})};
        const auto f = smith_mcmillan_form(2, 2,
                                           {{.numerator = poly({1}), .denominator = poly({1, 1})},
                                            zero,
                                            zero,
                                            {.numerator = poly({1}), .denominator = poly({2, 1})}});
        t.expect(f && f->diagonal.size() == 2, "rank 2");
        t.expect(f && f->diagonal.at(0).numerator.is_equal(poly({1})) &&
                     f->diagonal.at(0).denominator.is_equal(poly({2, 3, 1})) &&
                     f->diagonal.at(1).denominator.is_equal(poly({1})) &&
                     f->diagonal.at(1).numerator.is_equal(poly({1})),
                 "1/((x+1)(x+2)) and 1");
        t.expect_eq(smith_mcmillan_form(1, 1, {{.numerator = poly({1}), .denominator = {}}}),
                    std::unexpected(MathError::division_by_zero), "zero denominator");
    });

    suite.test("rational canonical forms and similarity", [](TestContext& t) {
        const BigMatrix a = big({{1, 0, 0}, {0, 2, 0}, {0, 0, 1}});
        const auto inv = invariant_rational_form(a);
        t.expect(inv && is_similarity(a, *inv) && inv->blocks.size() == 2 &&
                     inv->blocks.at(0).is_equal(poly({-1, 1})) &&
                     inv->blocks.at(1).is_equal(poly({2, -3, 1})),
                 "invariant factors x - 1, (x - 1)(x - 2)");
        const auto pri = primary_rational_form(a);
        t.expect(pri && is_similarity(a, *pri) &&
                     pri->form == big({{2, 0, 0}, {0, 1, 0}, {0, 0, 1}}),
                 "primary blocks ordered by coefficients");
        const BigMatrix rot = big({{0, -1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, -1}, {0, 0, 1, 0}});
        const auto r = primary_rational_form(rot);
        t.expect(r && r->form == rot && r->blocks.size() == 2, "x^2 + 1 twice");

        // Found by fuzzing: factoring this irreducible quartic took seconds.
        const BigMatrix slow =
            big({{-3, -2, 3, -3}, {1, -3, 3, 0}, {1, -3, 2, 2}, {2, -1, -2, -3}});
        const auto whole = primary_rational_form(slow);
        t.expect(whole && is_similarity(slow, *whole) && whole->blocks.size() == 1 &&
                     whole->blocks.front().is_equal(poly({104, 41, 27, 7, 1})),
                 "irreducible quartic");
        const BigMatrix b = big({{1, 1}, {0, 2}});
        const BigMatrix c = big({{2, 0}, {5, 1}});
        const auto s = similarity_transform(b, c);
        t.expect(s && *s && product(b, **s) == product(**s, c), "similar");
        const auto no = similarity_transform(big({{1, 1}, {0, 1}}), big({{1, 0}, {0, 1}}));
        t.expect(no && !*no, "a Jordan block is not the identity");
    });

    suite.test("Weyr", [](TestContext& t) {
        const auto rows = [](std::vector<std::vector<std::int64_t>> v) {
            std::vector<std::vector<Rational>> r;
            for (const auto& row : v) {
                r.emplace_back();
                for (const auto x : row) {
                    r.back().push_back(Rational::from_int(x));
                }
            }
            return *Matrix::from_rows(std::move(r));
        };
        const Matrix a = rows({{3, 0, 0}, {0, 3, 1}, {0, 0, 3}});
        const auto w = weyr_form(a);
        t.expect(w && w->characteristics == std::vector<std::vector<std::size_t>>{{2, 1}},
                 "characteristic (2, 1)");
        t.expect(w && w->form == rows({{3, 0, 1}, {0, 3, 0}, {0, 0, 3}}), "form");
        t.expect(w && *a.multiply(w->transform) == *w->transform.multiply(w->form), "A P = P W");
        // Found by fuzzing: the eigenvalue search did not return on this.
        const auto huge = *Matrix::from_rows(
            {{*Rational::make(3, std::numeric_limits<std::int64_t>::max())}});
        t.expect_eq(weyr_form(huge), std::unexpected(MathError::not_implemented), "huge denominator");
    });

    suite.test("equivalence", [](TestContext& t) {
        const BigMatrix a = big({{1, 2, 3}, {2, 4, 6}});
        const BigMatrix b = big({{0, 0, 0}, {0, 0, 7}});
        const auto e = equivalence_transform(a, b);
        t.expect(e && *e && product(product((*e)->left, a), (*e)->right) == b, "rank one");
        const auto none = equivalence_transform(a, big({{1, 0, 0}, {0, 1, 0}}));
        t.expect(none && !*none, "different ranks");
        const PolyMatrix x = polys(2, 2, {{0, 1}, {}, {}, {-1, 1}});
        const PolyMatrix y = polys(2, 2, {{1}, {}, {}, {0, -1, 1}});
        const auto p = polynomial_equivalence(x, y);
        t.expect_that(p, [&](const auto& got) { return got && *(got)->left.times(x)->times((got)->right) == y; }, "polynomial");
    });

    suite.test("pencils", [](TestContext& t) {
        const auto check = [&](const BigMatrix& a, const BigMatrix& b, const KroneckerForm& k) {
            t.expect_that(zip_results(k.left.determinant(), k.right.determinant()), [&](const auto& made) {
                const auto& [first, second] = made;
                return product(product(k.left, a), k.right) == k.a && product(product(k.left, b), k.right) == k.b && !first.is_zero() && !second.is_zero();
            }, "certificate");
        };
        const BigMatrix a = big({{0, 1}});
        const BigMatrix b = big({{1, 0}});
        const auto k = kronecker_form(a, b);
        t.expect(k && k->right_indices == std::vector<std::size_t>{1} && k->left_indices.empty(),
                 "L_1");
        check(a, b, *k);
        t.expect_eq(weierstrass_form(a, b), std::unexpected(MathError::domain_error), "singular pencil");

        const BigMatrix i = big({{1, 0}, {0, 1}});
        const BigMatrix n = big({{0, 1}, {0, 0}});
        const auto inf = weierstrass_form(i, n);
        t.expect(inf && inf->infinite_degrees == std::vector<std::size_t>{2} &&
                     inf->finite_divisors.empty(),
                 "infinite divisor of degree 2");
        check(i, n, *inf);

        // L_0, L_0^T, L_2 and the eigenvalue 5, hidden by an equivalence.
        const BigMatrix ka = big({{0, 1, 0, 0, 0}, {0, 0, 1, 0, 0}, {0, 0, 0, 0, 0},
                                  {0, 0, 0, 0, 5}});
        const BigMatrix kb = big({{1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, 0, 0, 0, 0},
                                  {0, 0, 0, 0, 1}});
        const BigMatrix l = big({{1, 1, 0, 0}, {0, 1, 0, 2}, {1, 0, 1, 0}, {0, 0, 0, 1}});
        const BigMatrix r = big({{1, 0, 0, 0, 1}, {1, 1, 0, 0, 0}, {0, 0, 1, 1, 0},
                                 {0, 0, 0, 1, 0}, {0, 2, 0, 0, 1}});
        const BigMatrix ha = product(product(l, ka), r);
        const BigMatrix hb = product(product(l, kb), r);
        const auto h = kronecker_form(ha, hb);
        t.expect(h && h->right_indices == std::vector<std::size_t>({0, 2}) &&
                     h->left_indices == std::vector<std::size_t>{0} &&
                     h->infinite_degrees.empty() && h->finite_divisors.size() == 1 &&
                     h->finite_divisors.front().is_equal(poly({-5, 1})),
                 "structure");
        if (h) {
            check(ha, hb, *h);
        }
    });

    suite.test("congruence, skew forms, Pfaffian", [](TestContext& t) {
        const BigMatrix a = big({{0, 1}, {1, 0}});
        const auto d = congruence_diagonalization(a);
        t.expect(d && d->positive == 1 && d->negative == 1 && d->zero == 0, "inertia");
        t.expect(d && product(product(transpose(d->transform), a), d->transform) == d->diagonal,
                 "certificate");

        const BigMatrix k = big({{0, 1, 2, 3}, {-1, 0, 4, 5}, {-2, -4, 0, 6}, {-3, -5, -6, 0}});
        t.expect(*pfaffian(k) == q(8), "pf = a12 a34 - a13 a24 + a14 a23");
        const auto s = skew_normal_form(k);
        t.expect(s && s->rank == 4 &&
                     s->form == big({{0, 1, 0, 0}, {-1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, -1, 0}}) &&
                     product(product(transpose(s->transform), k), s->transform) == s->form,
                 "normal form");
        t.expect(*pfaffian(big({{0}})) == q(0), "odd order");
        t.expect_eq(pfaffian(a), std::unexpected(MathError::domain_error), "not skew");

        const BigMatrix u = big({{2, 0}, {0, -3}});
        const BigMatrix v = big({{-27, 0}, {0, 8}});
        const auto same = congruence_transform(u, v);
        t.expect(same && *same && product(product(transpose(**same), u), **same) == v,
                 "squares apart");
        const auto other = congruence_transform(big({{1, 0}, {0, 1}}), big({{1, 0}, {0, 2}}));
        t.expect(other && !*other, "determinant classes differ");
        // x^2 + y^2 represents 2, so these are congruent, but not term by term.
        t.expect_eq(congruence_transform(big({{1, 0}, {0, 1}}), big({{2, 0}, {0, 2}})),
                    std::unexpected(MathError::not_implemented), "undecided");
    });

    suite.test("nonnegative matrices", [](TestContext& t) {
        const auto cycle = nonnegative_frobenius_form(big({{0, 1, 0}, {0, 0, 1}, {1, 0, 0}}));
        t.expect(cycle && cycle->irreducible && !cycle->primitive &&
                     cycle->periods == std::vector<std::size_t>{3},
                 "period 3");
        const auto two = nonnegative_frobenius_form(big({{1, 0, 0}, {1, 0, 1}, {0, 1, 0}}));
        t.expect(two && !two->irreducible && two->block_sizes == std::vector<std::size_t>({2, 1}) &&
                     two->order == std::vector<std::size_t>({1, 2, 0}) &&
                     two->periods == std::vector<std::size_t>({2, 1}),
                 "reducible");
        t.expect_eq(nonnegative_frobenius_form(big({{-1}})), std::unexpected(MathError::domain_error),
                    "negative entry");
    });

    suite.test("irreducible over Q but not modulo any prime", [](TestContext& t) {
        // Found by fuzzing: det(A - x A^T) is palindromic, 15x^4+96x^3+562x^2+96x+15.
        const std::vector<std::int64_t> v{0, -2, -2, 3, -2, 0, 1, 2, 2, -1, -2, -3, -3, -2, -2, 0};
        std::vector<std::vector<BigRational>> g(4);
        std::vector<std::vector<BigRational>> h(4);
        for (std::size_t i = 0; i < v.size(); ++i) {
            g.at(i / 4).push_back(BigRational::from_int(v.at(i)));
            h.at(i % 4).push_back(BigRational::from_int(v.at(i)));
        }
        const auto k = kronecker_form(*BigMatrix::from_rows(g), *BigMatrix::from_rows(h));
        t.expect(k && k->finite_divisors.size() == 1 && k->finite_divisors.at(0).degree() == 4,
                 "one quartic divisor");
    });

    suite.test("reducible quartics still split", [](TestContext& t) {
        // Companion matrix of (x^2 + 2)(x^2 + 3).
        const std::vector<std::int64_t> v{0, 0, 0, -6, 1, 0, 0, 0, 0, 1, 0, -5, 0, 0, 1, 0};
        std::vector<std::vector<BigRational>> g(4);
        for (std::size_t i = 0; i < v.size(); ++i) {
            g.at(i / 4).push_back(BigRational::from_int(v.at(i)));
        }
        const auto f = primary_rational_form(*BigMatrix::from_rows(g));
        t.expect(f && f->blocks.size() == 2 && f->blocks.at(0).degree() == 2, "two quadratics");
    });

    return suite.run();
}
