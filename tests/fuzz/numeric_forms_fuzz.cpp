// Fuzz tests for nimblecas.numeric_forms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are defining identities: the factors rebuild the matrix, are unitary or symplectic,
// have their shape, and give invariants that do not change under the factorization's group.
// Rank deficiency and repeated values are drawn often.

import std;
import nimblecas.core;
import nimblecas.matrix_functions;
import nimblecas.numeric_forms;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
using Entries = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto entries() -> fuzz::Domain<Entries> {
    return {.draw =
                [](fuzz::Source& s) {
                    Entries v(128);
                    const auto style = s.below(4);
                    for (auto& x : v) {
                        x = style == 0   ? static_cast<double>(s.below(3)) - 1.0
                            : style == 1 ? (s.chance(0.7) ? 0.0 : 1.0)
                                         : 4.0 * s.unit() - 2.0;
                    }
                    return v;
                },
            .simpler =
                [](const Entries& v) {
                    std::vector<Entries> out;
                    for (std::size_t k = 0; k < v.size(); ++k) {
                        if (v.at(k) != 0.0) {
                            out.push_back(v);
                            out.back().at(k) = 0.0;
                        }
                    }
                    return out;
                }};
}

class Reader {
public:
    explicit Reader(const Entries& v) : v_(v) {}
    auto next() -> double { return v_.at(at_++ % v_.size()); }
    auto below(std::size_t bound) -> std::size_t {
        return static_cast<std::size_t>(std::llround(std::abs(next()) * 977.0)) % bound;
    }
    auto matrix(std::size_t m, std::size_t n, bool complex) -> ZMatrix {
        ZMatrix a = ZMatrix::zero(m, n);
        for (C& z : a.data) {
            const double re = next();
            z = {re, complex ? next() : 0.0};
        }
        return a;
    }

private:
    const Entries& v_;
    std::size_t at_{};
};

auto close(const ZMatrix& a, const ZMatrix& b, double tol = 1e-10) -> bool {
    return a.rows == b.rows && a.cols == b.cols &&
           a.minus(b).frobenius() <= tol * (1.0 + b.frobenius());
}

auto unitary(const ZMatrix& q) -> bool {
    const auto d = unitarity_defect(q);
    return d && *d < 1e-10;
}

auto diag(const std::vector<double>& d) -> ZMatrix {
    ZMatrix m = ZMatrix::zero(d.size(), d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        m(i, i) = d.at(i);
    }
    return m;
}

auto random_unitary(Reader& r, std::size_t n) -> ZMatrix {
    return householder_qr(r.matrix(n, n, true))->q;
}

auto basics(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t m = 1 + r.below(5);
    const std::size_t n = 1 + r.below(5);
    ZMatrix a = r.matrix(m, n, r.below(2) == 0);
    if (r.below(3) == 0) {
        a = r.matrix(m, 1, true).times(r.matrix(1, n, true));  // rank one
    }
    const auto q = householder_qr(a);
    if (!q || !unitary(q->q) || !close(q->q.times(q->r), a)) {
        return "QR";
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < std::min(i, n); ++j) {
            if (q->r(i, j) != C{}) {
                return "R is not triangular";
            }
        }
    }
    const auto s = complex_svd(a);
    if (!s || !unitary(s->u) || !unitary(s->v) ||
        !close(s->u.times(diag(s->values)).times(s->v.adjoint()), a) ||
        !std::ranges::is_sorted(s->values, std::greater<>{}) || s->values.back() < 0.0) {
        return "SVD";
    }
    const auto moved = complex_svd(random_unitary(r, m).times(a));
    for (std::size_t i = 0; i < s->values.size(); ++i) {
        if (std::abs(moved->values.at(i) - s->values.at(i)) > 1e-10 * (1.0 + s->values.front())) {
            return "singular values are not invariant";
        }
    }
    const auto b = bidiagonal_form(a);
    if (!b || !unitary(b->u) || !unitary(b->v) ||
        !close(b->u.times(b->b).times(b->v.adjoint()), a)) {
        return "bidiagonal certificate";
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const C z = b->b(i, j);
            if (j == i || j == i + 1 ? z.imag() != 0.0 || z.real() < 0.0 : z != C{}) {
                return "bidiagonal shape";
            }
        }
    }
    if (m == n) {
        const auto p = complex_polar(a);
        if (!p || !unitary(p->unitary) || !close(p->unitary.times(p->positive), a) ||
            !close(p->positive, p->positive.adjoint())) {
            return "polar";
        }
        const auto e = hermitian_eigen(p->positive.plus(p->positive.adjoint()).scaled(0.5));
        if (!e || e->values.front() < -1e-10 * (1.0 + a.frobenius())) {
            return "polar factor is not positive";
        }
        const ZMatrix h = a.plus(a.adjoint());
        const auto t = tridiagonal_form(h);
        if (!t || !unitary(t->q) || !close(t->q.times(t->t).times(t->q.adjoint()), h)) {
            return "tridiagonal certificate";
        }
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if ((i > j + 1 || j > i + 1) ? t->t(i, j) != C{} : t->t(i, j).imag() != 0.0) {
                    return "tridiagonal shape";
                }
            }
        }
    }
    return fuzz::pass();
}

auto pencil(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(5);
    const bool complex = r.below(2) == 0;
    const ZMatrix a = r.matrix(n, n, complex);
    const ZMatrix b = r.matrix(n, n, complex);
    const auto f = generalized_schur(a, b);
    if (!f) {
        // Only a pencil that is singular to rounding, or too ill conditioned, is refused.
        const auto probe = complex_svd(a.minus(b.scaled({0.7137, 0.2171})));
        return holds(probe && probe->values.back() <= 1e-6 * probe->values.front() + 1e-300,
                     "refused a regular pencil");
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (f->s(i, j) != C{} || f->t(i, j) != C{}) {
                return "not triangular";
            }
        }
    }
    return holds(unitary(f->q) && unitary(f->z) &&
                     close(f->q.times(f->s).times(f->z.adjoint()), a, 1e-8) &&
                     close(f->q.times(f->t).times(f->z.adjoint()), b, 1e-8),
                 "certificate");
}

auto cs(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(4);
    // Built from the factors, with cosines at 0, 1, near 1 and repeated.
    std::vector<double> c;
    std::vector<double> s;
    for (std::size_t i = 0; i < n; ++i) {
        const std::array<double, 6> angles{0.0, std::numbers::pi / 2.0, 1e-9,
                                           std::numbers::pi / 4.0, 0.3, 1.5};
        const double angle = angles.at(r.below(angles.size()));
        c.push_back(std::cos(angle));
        s.push_back(std::sin(angle));
    }
    const ZMatrix u1 = random_unitary(r, n);
    const ZMatrix u2 = random_unitary(r, n);
    const ZMatrix v1 = random_unitary(r, n);
    const ZMatrix v2 = random_unitary(r, n);
    ZMatrix q = ZMatrix::zero(2 * n, 2 * n);
    const std::array<ZMatrix, 4> blocks{u1.times(diag(c)).times(v1.adjoint()),
                                        u1.times(diag(s)).times(v2.adjoint()).scaled(-1.0),
                                        u2.times(diag(s)).times(v1.adjoint()),
                                        u2.times(diag(c)).times(v2.adjoint())};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            q(i, j) = blocks.at(0)(i, j);
            q(i, n + j) = blocks.at(1)(i, j);
            q(n + i, j) = blocks.at(2)(i, j);
            q(n + i, n + j) = blocks.at(3)(i, j);
        }
    }
    const auto f = unitary_cs_decomposition(q);
    if (!f || !unitary(f->u1) || !unitary(f->u2) || !unitary(f->v1) || !unitary(f->v2)) {
        return "factors are not unitary";
    }
    if (!close(f->u1.times(diag(f->c)).times(f->v1.adjoint()), blocks.at(0)) ||
        !close(f->u1.times(diag(f->s)).times(f->v2.adjoint()).scaled(-1.0), blocks.at(1)) ||
        !close(f->u2.times(diag(f->s)).times(f->v1.adjoint()), blocks.at(2)) ||
        !close(f->u2.times(diag(f->c)).times(f->v2.adjoint()), blocks.at(3))) {
        return "certificate";
    }
    std::ranges::sort(c, std::greater<>{});
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(f->c.at(i) - c.at(i)) > 1e-10 ||
            std::abs(f->c.at(i) * f->c.at(i) + f->s.at(i) * f->s.at(i) - 1.0) > 1e-12) {
            return "cosines";
        }
    }
    return fuzz::pass();
}

auto gsvd(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(4);
    const std::size_t m = n + r.below(3);
    const std::size_t p = n + r.below(3);
    ZMatrix a = r.matrix(m, n, r.below(2) == 0);
    const ZMatrix b = r.matrix(p, n, r.below(2) == 0);
    if (r.below(4) == 0) {
        a = ZMatrix::zero(m, n);
    }
    const auto f = generalized_svd(a, b);
    if (!f) {
        return holds(f == std::unexpected(MathError::domain_error), "refused");
    }
    return holds(unitary(f->u) && unitary(f->v) && close(f->u.times(diag(f->c)).times(f->x), a) &&
                     close(f->v.times(diag(f->s)).times(f->x), b) &&
                     std::ranges::is_sorted(f->c, std::greater<>{}),
                 "certificate");
}

// A and B at sizes far apart: each certificate is relative to its own matrix.
auto sizes(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(4);
    const bool complex = r.below(2) == 0;
    const ZMatrix a = r.matrix(n, n, complex);
    const ZMatrix b = r.matrix(n, n, complex);
    const double up = std::exp2(static_cast<double>(r.below(1900)) - 950.0);
    const double down = std::exp2(static_cast<double>(r.below(1900)) - 950.0);
    const auto rebuilds = [](const ZMatrix& left, const ZMatrix& middle, const ZMatrix& right,
                             double unit, const ZMatrix& want) {
        return close(left.times(middle.scaled(1.0 / unit)).times(right), want, 1e-8);
    };
    const auto d = bidiagonal_form(a.scaled(up));
    if (!d || !rebuilds(d->u, d->b, d->v.adjoint(), up, a)) {
        return "bidiagonal";
    }
    const auto plain = generalized_svd(a, b);
    const auto g = generalized_svd(a.scaled(up), b.scaled(down));
    if (plain.has_value() != g.has_value()) {
        return "the generalized SVD exists at one size only";
    }
    if (g) {
        const double unit = std::max(up, down);
        const ZMatrix x = g->x.scaled(1.0 / unit);
        ZMatrix cx = x;
        ZMatrix sx = x;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                cx(i, j) *= g->c.at(i) * (unit / up);
                sx(i, j) *= g->s.at(i) * (unit / down);
            }
        }
        if (std::abs(std::log2(up / down)) < 900.0 &&
            (!close(g->u.times(cx), a, 1e-8) || !close(g->v.times(sx), b, 1e-8))) {
            return "generalized SVD";
        }
    }
    const auto s = generalized_schur(a.scaled(up), b.scaled(down));
    if (s && (!rebuilds(s->q, s->s, s->z.adjoint(), up, a) ||
              !rebuilds(s->q, s->t, s->z.adjoint(), down, b))) {
        return "generalized Schur";
    }
    return holds(s.has_value() == generalized_schur(a, b).has_value(),
                 "the Schur form exists at one size only");
}

auto takagi(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(4);
    ZMatrix a = r.matrix(n, n, true);
    a = a.plus(a.transposed());
    if (r.below(3) == 0) {
        // Repeated and vanishing values.
        const ZMatrix u = random_unitary(r, n);
        std::vector<double> d;
        for (std::size_t i = 0; i < n; ++i) {
            d.push_back(static_cast<double>(r.below(3)));
        }
        a = u.times(diag(d)).times(u.transposed());
        a = a.plus(a.transposed()).scaled(0.5);
    }
    const auto f = takagi_factorization(a);
    const auto s = complex_svd(a);
    if (!f || !s) {
        return "refused";
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(f->values.at(i) - s->values.at(i)) > 1e-9 * (1.0 + s->values.front())) {
            return "values are not the singular values";
        }
    }
    return holds(unitary(f->u) && close(f->u.times(diag(f->values)).times(f->u.transposed()), a),
                 "certificate");
}

auto skew_and_williamson(const Entries& v) -> fuzz::Verdict {
    Reader r(v);
    const std::size_t n = 1 + r.below(3);
    const std::size_t size = 1 + r.below(6);
    ZMatrix a = r.matrix(size, size, false);
    a = a.minus(a.transposed());
    const auto f = real_skew_schur(a);
    if (!f || !unitary(f->q) || !close(f->q.times(f->t).times(f->q.transposed()), a) ||
        !std::ranges::is_sorted(f->frequencies, std::greater<>{})) {
        return "skew Schur";
    }
    for (std::size_t i = 0; i < size; ++i) {
        for (std::size_t j = 0; j < size; ++j) {
            const bool paired = (i ^ 1U) == j && std::max(i, j) < 2 * f->frequencies.size();
            if (f->q(i, j).imag() != 0.0 || (!paired && f->t(i, j) != C{})) {
                return "skew shape";
            }
        }
    }
    const ZMatrix g = r.matrix(2 * n, 2 * n, false);
    ZMatrix m = g.transposed().times(g).plus(ZMatrix::identity(2 * n).scaled(0.5));
    m = m.plus(m.transposed()).scaled(0.5);
    const auto w = williamson_form(m);
    if (!w) {
        return "Williamson refused";
    }
    ZMatrix j = ZMatrix::zero(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        j(i, n + i) = 1.0;
        j(n + i, i) = -1.0;
    }
    const ZMatrix& s = w->symplectic;
    std::vector<double> twice = w->nu;
    twice.insert(twice.end(), w->nu.begin(), w->nu.end());
    if (!close(s.transposed().times(j).times(s), j, 1e-8) ||
        !close(s.transposed().times(m).times(s), diag(twice), 1e-8)) {
        return "Williamson certificate";
    }
    // The symplectic spectrum is invariant under symplectic congruence: here a shear.
    ZMatrix shear = ZMatrix::identity(2 * n);
    ZMatrix h = r.matrix(n, n, false);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < n; ++k) {
            shear(i, n + k) = h(i, k) + h(k, i);
        }
    }
    const auto moved = williamson_form(shear.transposed().times(m).times(shear));
    if (!moved) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(moved->nu.at(i) - w->nu.at(i)) > 1e-6 * (1.0 + w->nu.back())) {
            return "spectrum changed under a symplectic congruence";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("numeric_forms", 250);
    const auto lists = entries();
    // The contract of each function: no throw, no non-finite success, the same answer twice.
    const auto on = [](auto f) {
        return [f](const Entries& v) {
            Reader r(v);
            const std::size_t n = 1 + r.below(4);
            const std::size_t m = r.below(2) == 0 ? n : 1 + r.below(4);
            ZMatrix a = r.matrix(m, n, r.below(2) == 0);
            if (r.below(8) == 0) {
                a = a.scaled(r.below(2) == 0 ? 1e200 : 1e-200);
            }
            return f(a);
        };
    };
    suite.function("unitarity_defect", on([](const ZMatrix& a) { return unitarity_defect(a); }),
                   lists);
    suite.function("householder_qr", on([](const ZMatrix& a) {
                       return householder_qr(a).transform([](const DenseQr& f) { return f.r; });
                   }),
                   lists);
    suite.function("complex_svd", on([](const ZMatrix& a) {
                       return complex_svd(a).transform(
                           [](const ComplexSvd& f) { return f.values; });
                   }),
                   lists);
    suite.function("complex_polar", on([](const ZMatrix& a) {
                       return complex_polar(a).transform(
                           [](const ComplexPolar& f) { return f.positive; });
                   }),
                   lists);
    suite.function("bidiagonal_form", on([](const ZMatrix& a) {
                       return bidiagonal_form(a).transform([](const Bidiagonal& f) { return f.b; });
                   }),
                   lists);
    suite.function("tridiagonal_form", on([](const ZMatrix& a) {
                       return tridiagonal_form(a.times(a.adjoint()))
                           .transform([](const Tridiagonal& f) { return f.t; });
                   }),
                   lists);
    suite.function("generalized_schur", on([](const ZMatrix& a) {
                       return generalized_schur(a, a.transposed())
                           .transform([](const GeneralizedSchur& f) { return f.s; });
                   }),
                   lists);
    suite.function("cs_decomposition", on([](const ZMatrix& a) {
                       return cs_decomposition(a, a.rows / 2)
                           .transform([](const ThinCs& f) { return f.c; });
                   }),
                   lists);
    suite.function("unitary_cs_decomposition", on([](const ZMatrix& a) {
                       return unitary_cs_decomposition(a).transform(
                           [](const UnitaryCs& f) { return f.c; });
                   }),
                   lists);
    suite.function("generalized_svd", on([](const ZMatrix& a) {
                       return generalized_svd(a, a).transform(
                           [](const GeneralizedSvd& f) { return f.x; });
                   }),
                   lists);
    suite.function("takagi_factorization", on([](const ZMatrix& a) {
                       return takagi_factorization(a.times(a.transposed()))
                           .transform([](const Takagi& f) { return f.values; });
                   }),
                   lists);
    suite.function("real_skew_schur", on([](const ZMatrix& a) {
                       return real_skew_schur(a).transform(
                           [](const SkewSchur& f) { return f.t; });
                   }),
                   lists);
    suite.function("williamson_form", on([](const ZMatrix& a) {
                       return williamson_form(a).transform(
                           [](const Williamson& f) { return f.nu; });
                   }),
                   lists);

    suite.law("qr_svd_polar_bidiagonal_tridiagonal", basics, lists);
    suite.law("generalized_schur_certificate", pencil, lists);
    suite.law("cs_recovers_its_factors", cs, lists);
    suite.law("generalized_svd_certificate", gsvd, lists);
    suite.law("certificates_at_sizes_far_apart", sizes, lists);
    suite.law("takagi_certificate", takagi, lists);
    suite.law("skew_and_williamson", skew_and_williamson, lists);
    return suite.run();
}
