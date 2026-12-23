// Known-answer tests for nimblecas.numeric_forms.
// @author Olumuyiwa Oluwasanmi
//
// Eigenvalue and singular value references were computed with numpy and scipy; the rest are hand
// derivations or the defining identities of each factorization.

import std;
import nimblecas.core;
import nimblecas.matrix_functions;
import nimblecas.numeric_forms;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;

namespace {

using C = std::complex<double>;

auto dense(std::size_t rows, std::vector<double> v) -> ZMatrix {
    return *ZMatrix::from_real(rows, v.size() / rows, v);
}

auto close(const ZMatrix& a, const ZMatrix& b, double tol = 1e-12) -> bool {
    return a.rows == b.rows && a.cols == b.cols && a.minus(b).frobenius() <= tol * (1 + b.frobenius());
}

auto unitary(const ZMatrix& q) -> bool { return *unitarity_defect(q) < 1e-12; }

auto diag(const std::vector<double>& d) -> ZMatrix {
    ZMatrix m = ZMatrix::zero(d.size(), d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        m(i, i) = d.at(i);
    }
    return m;
}

auto near(const std::vector<double>& a, const std::vector<double>& b, double tol = 1e-12) -> bool {
    return a.size() == b.size() && std::ranges::equal(a, b, [tol](double x, double y) {
               return std::abs(x - y) <= tol * std::max(1.0, std::abs(y));
           });
}

const std::vector<double> kA{4, 1, 2, 1, 3, 0, 0, 1, 5};
const std::vector<double> kB{1, 5, 0, -2, 1, 3, 0, 0.5, -1};

}  // namespace

auto main() -> int {
    nimblecas::testing::TestSuite suite("numeric_forms");

    suite.test("QR, SVD, polar", [](TestContext& t) {
        const ZMatrix b = dense(3, kB);
        const auto f = householder_qr(b);
        t.expect(f && unitary(f->q) && close(f->q.times(f->r), b) && f->r(2, 0) == C{}, "QR");
        const auto s = complex_svd(b);
        t.expect(s && near(s->values, {5.181388938434599, 3.7399340528134406, 0.6450596478419738}),
                 "singular values");
        t.expect(s && unitary(s->u) && unitary(s->v) &&
                     close(s->u.times(diag(s->values)).times(s->v.adjoint()), b),
                 "SVD");
        const ZMatrix low = dense(3, {1, 2, 2, 4, 3, 6});  // rank one
        const auto r = complex_svd(low);
        t.expect(r && unitary(r->u) && std::abs(r->values.at(1)) < 1e-14 &&
                     close(r->u.times(diag(r->values)).times(r->v.adjoint()), low),
                 "rank deficient");
        const auto wide = complex_svd(low.transposed());
        t.expect(wide && wide->u.rows == 2 && wide->v.rows == 3, "wide");
        const auto p = complex_polar(dense(2, {0, -2, 3, 0}));
        t.expect(p && close(p->positive, dense(2, {3, 0, 0, 2})) &&
                     close(p->unitary, dense(2, {0, -1, 1, 0})),
                 "polar");
    });

    suite.test("bidiagonal, tridiagonal", [](TestContext& t) {
        const ZMatrix a = dense(4, {1, 2, 3, 4, 5, 6, 7, 8, 2, 0, 1, 3});
        const auto b = bidiagonal_form(a);
        bool shape = b.has_value();
        for (std::size_t i = 0; shape && i < b->b.rows; ++i) {
            for (std::size_t j = 0; j < b->b.cols; ++j) {
                const C z = b->b(i, j);
                shape = shape && (j == i || j == i + 1 ? z.imag() == 0 && z.real() >= 0 : z == C{});
            }
        }
        t.expect(shape, "bidiagonal shape");
        t.expect(b && unitary(b->u) && unitary(b->v) &&
                     close(b->u.times(b->b).times(b->v.adjoint()), a),
                 "bidiagonal");
        // The first Householder step sends (3, 4) below the diagonal to (5, 0).
        const ZMatrix h = dense(3, {1, 3, 4, 3, 2, 1, 4, 1, 5});
        const auto f = tridiagonal_form(h);
        t.expect(f && std::abs(f->t(1, 0) - 5.0) < 1e-14 && f->t(2, 0) == C{}, "tridiagonal shape");
        t.expect(f && unitary(f->q) && close(f->q.times(f->t).times(f->q.adjoint()), h),
                 "tridiagonal");
        t.expect_eq(tridiagonal_form(dense(2, {0, 1, 0, 0})), std::unexpected(MathError::domain_error),
                    "not Hermitian");
    });

    suite.test("generalized Schur", [](TestContext& t) {
        const ZMatrix a = dense(3, kA);
        const ZMatrix b = dense(3, kB);
        const auto f = generalized_schur(a, b);
        t.expect(f && unitary(f->q) && unitary(f->z) &&
                     close(f->q.times(f->s).times(f->z.adjoint()), a) &&
                     close(f->q.times(f->t).times(f->z.adjoint()), b),
                 "certificate");
        std::vector<C> eig;
        for (std::size_t i = 0; f && i < 3; ++i) {
            eig.push_back(f->s(i, i) / f->t(i, i));
        }
        for (const C expected : {C{-3.4449097908025035}, C{0.12245489540125168, 1.1439829259176928},
                                 C{0.12245489540125168, -1.1439829259176928}}) {
            t.expect(std::ranges::any_of(eig,
                                         [&](C z) { return std::abs(z - expected) < 1e-12; }),
                     "eigenvalue");
        }
        // det(A - x B) = x - 1 style pencil with one infinite eigenvalue.
        const auto g = generalized_schur(dense(2, {1, 0, 0, 1}), dense(2, {1, 0, 0, 0}));
        t.expect(g && std::min(std::abs(g->t(0, 0)), std::abs(g->t(1, 1))) < 1e-15,
                 "infinite eigenvalue");
        t.expect_eq(generalized_schur(dense(2, {1, 0, 0, 0}), dense(2, {1, 0, 0, 0})),
                    std::unexpected(MathError::domain_error), "singular pencil");
    });

    suite.test("CS and generalized SVD", [](TestContext& t) {
        const ZMatrix a = dense(3, kA);
        const ZMatrix b = dense(3, kB);
        const auto g = generalized_svd(a, b);
        t.expect(g && unitary(g->u) && unitary(g->v) &&
                     close(g->u.times(diag(g->c)).times(g->x), a) &&
                     close(g->v.times(diag(g->s)).times(g->x), b),
                 "certificate");
        std::vector<double> ratio;
        for (std::size_t i = 0; g && i < 3; ++i) {
            ratio.push_back(g->c.at(i) / g->s.at(i));
        }
        t.expect(near(ratio, {7.764286804944875, 1.041188923081683, 0.5640709503343497}),
                 "generalized singular values");

        // Found by fuzzing: a repeated cosine came out an ulp out of order.
        const auto repeated = generalized_svd(
            dense(2, {0, 1, 1, 1}),
            *ZMatrix::from_complex(2, 2, {C{-1, -1}, C{-1, -1}, C{0, 0}, C{1, 1}}));
        t.expect(repeated && std::ranges::is_sorted(repeated->c, std::greater<>{}) &&
                     near(repeated->c, {1 / std::sqrt(3.0), 1 / std::sqrt(3.0)}),
                 "repeated cosine");

        // Sines at 0, at 1e-9 and at 1: the cases a naive division loses.
        const double e = 1e-9;
        const ZMatrix q = dense(6, {1, 0, 0, 0, std::cos(e), 0, 0, 0, 0,
                                    0, 0, 0, 0, std::sin(e), 0, 0, 0, 1});
        const auto cs = cs_decomposition(q, 3);
        t.expect(cs && unitary(cs->u1) && unitary(cs->u2) && unitary(cs->v), "orthonormal");
        t.expect(cs && close(cs->u1.times(diag(cs->c)).times(cs->v.adjoint()), dense(3, {1, 0, 0, 0, std::cos(e), 0, 0, 0, 0}), 1e-14) &&
                     close(cs->u2.times(diag(cs->s)).times(cs->v.adjoint()),
                           dense(3, {0, 0, 0, 0, std::sin(e), 0, 0, 0, 1}), 1e-14),
                 "rebuilds");
        t.expect(cs && std::abs(cs->s.at(1) - e) < 1e-22, "a small sine to full accuracy");

        const double c = std::cos(0.3);
        const double s = std::sin(0.3);
        const ZMatrix r = dense(2, {c, -s, s, c});
        const auto u = unitary_cs_decomposition(r);
        t.expect(u && std::abs(u->c.at(0) - c) < 1e-15 && std::abs(u->s.at(0) - s) < 1e-15, "angle");
        t.expect_eq(cs_decomposition(dense(2, {1, 0, 0, 1}), 1),
                    std::unexpected(MathError::not_implemented), "short block");
        t.expect_eq(generalized_svd(dense(2, {1, 0, 0, 0}), dense(2, {0, 0, 0, 0})),
                    std::unexpected(MathError::domain_error), "no common rank");
    });

    suite.test("matrices of very different sizes keep their digits", [](TestContext& t) {
        const ZMatrix a = dense(3, kA);
        const ZMatrix b = dense(3, kB);
        const auto relative = [](const ZMatrix& got, const ZMatrix& want) {
            const double unit = 1.0 / std::abs(want(0, 0));
            return close(got.scaled(unit), want.scaled(unit), 1e-13);
        };
        // A large A of rank two: B alone decides one direction.
        const ZMatrix flat = dense(3, {1e10, 2e10, 3e10, 2e10, 3e10, 5e10, 4e10, 1e10, 5e10});
        const auto low = generalized_svd(flat, b);
        t.expect(low && relative(low->v.times(diag(low->s)).times(low->x), b) &&
                     relative(low->u.times(diag(low->c)).times(low->x), flat),
                 "generalized SVD of a large matrix of low rank");
        for (const double size : {1e10, 1e-300, 1e-150, 1e-10, 1e150, 1e300}) {
            const ZMatrix big = a.scaled(size);
            const auto g = generalized_svd(big, b);
            t.expect(g && unitary(g->u) && unitary(g->v) &&
                         relative(g->u.times(diag(g->c)).times(g->x), big) &&
                         relative(g->v.times(diag(g->s)).times(g->x), b),
                     std::format("generalized SVD at {}", size));
            t.expect(g && std::abs(g->c.at(1) / size / g->s.at(1) - 1.041188923081683) < 1e-12,
                     std::format("generalized singular value at {}", size));
            const auto s = generalized_schur(big, b);
            t.expect(s && unitary(s->q) && unitary(s->z) &&
                         relative(s->q.times(s->s).times(s->z.adjoint()), big) &&
                         relative(s->q.times(s->t).times(s->z.adjoint()), b),
                     std::format("generalized Schur at {}", size));
            const auto d = bidiagonal_form(big);
            t.expect(d && relative(d->u.times(d->b).times(d->v.adjoint()), big),
                     std::format("bidiagonal at {}", size));
        }
        const ZMatrix tiny = dense(1, {-3e-323});  // subnormal: exact all the same
        const auto d = bidiagonal_form(tiny);
        t.expect(d && d->b(0, 0) == C{3e-323}, "subnormal");
    });

    suite.test("Takagi, skew Schur, Williamson", [](TestContext& t) {
        // [[0, 1], [1, 0]] has a repeated singular value; [[1, i], [i, -1]] has rank one.
        for (const ZMatrix& a :
             {dense(2, {0, 1, 1, 0}),
              *ZMatrix::from_complex(2, 2, {C{1, 0}, C{0, 1}, C{0, 1}, C{-1, 0}}),
              ZMatrix::zero(2, 2)}) {
            const auto f = takagi_factorization(a);
            t.expect(f && unitary(f->u) &&
                         close(f->u.times(diag(f->values)).times(f->u.transposed()), a),
                     "Takagi");
        }
        const auto rank_one = takagi_factorization(
            *ZMatrix::from_complex(2, 2, {C{1, 0}, C{0, 1}, C{0, 1}, C{-1, 0}}));
        t.expect(rank_one && near(rank_one->values, {2, 0}), "values");

        const ZMatrix k = dense(3, {0, 1, 2, -1, 0, 2, -2, -2, 0});  // frequency 3
        const auto s = real_skew_schur(k);
        t.expect(s && near(s->frequencies, {3}), "frequency");
        t.expect(s && unitary(s->q) && close(s->q.times(s->t).times(s->q.transposed()), k),
                 "skew Schur");

        const ZMatrix m = dense(4, {4, 1, 0, 1, 1, 3, 1, 0, 0, 1, 5, 2, 1, 0, 2, 6});
        const auto w = williamson_form(m);
        t.expect(w && near(w->nu, {2.7404386516036423, 5.699999648841812}), "symplectic spectrum");
        if (w) {
            const ZMatrix j = dense(4, {0, 0, 1, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, -1, 0, 0});
            const ZMatrix& p = w->symplectic;
            t.expect(close(p.transposed().times(j).times(p), j), "symplectic");
            t.expect(close(p.transposed().times(m).times(p),
                           diag({w->nu.at(0), w->nu.at(1), w->nu.at(0), w->nu.at(1)})),
                     "normal form");
        }
        t.expect_eq(williamson_form(dense(2, {1, 0, 0, -1})), std::unexpected(MathError::domain_error),
                    "indefinite");
    });

    return suite.run();
}
