// Fuzz tests for nimblecas.matrix_functions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are defining identities: a closed form solves its differential equation exactly and
// transforms with similarity, the numeric functions invert one another, and factorizations
// rebuild their matrix. Structured matrices (repeated and defective eigenvalues) are drawn often.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.matexp;
import nimblecas.matrix_functions;
import nimblecas.matrix_functions.symbolic;
import nimblecas.matrix_functions.lie;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
using Entries = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// --- Exact domains ----------------------------------------------------------------

auto matrix(std::vector<std::vector<Rational>> rows) -> Matrix {
    return *Matrix::from_rows(std::move(rows));
}

// Block diagonal with blocks a Jordan block of an integer, or a companion matrix of a monic
// quadratic (repeated once, coupled, now and then), then conjugated by elementary matrices. The
// spectrum is then always inside what the exact functions support.
auto structured(fuzz::Source& s) -> Matrix {
    const std::size_t n = 1 + s.below(4);
    std::vector<std::vector<Rational>> j(n, std::vector<Rational>(n, Rational::from_int(0)));
    const auto draw = [&] { return Rational::from_int(static_cast<std::int64_t>(s.below(5)) - 2); };
    const auto put = [&](std::size_t r, std::size_t c, const Rational& v) { j.at(r).at(c) = v; };
    for (std::size_t at = 0; at < n;) {
        if (n - at >= 2 && s.chance(0.45)) {
            const Rational c0 = draw();
            const Rational c1 = draw();
            const bool twice = n - at >= 4 && s.chance(0.5);
            for (std::size_t block = 0; block < (twice ? 2U : 1U); ++block, at += 2) {
                put(at, at + 1, *c0.negate());
                put(at + 1, at, Rational::from_int(1));
                put(at + 1, at + 1, *c1.negate());
            }
            if (twice) {
                put(at - 4, at - 2, Rational::from_int(1));
                put(at - 3, at - 1, Rational::from_int(1));
            }
        } else {
            const Rational lambda = draw();
            const std::size_t size = 1 + s.below(n - at);
            for (std::size_t k = 0; k < size; ++k, ++at) {
                put(at, at, lambda);
                if (k + 1 < size) {
                    put(at, at + 1, Rational::from_int(1));
                }
            }
        }
    }
    Matrix a = matrix(j);
    for (std::size_t step = 0; n > 1 && step < 3; ++step) {
        const std::size_t r = s.below(n);
        const std::size_t c = (r + 1 + s.below(n - 1)) % n;
        const auto sign = static_cast<std::int64_t>(s.chance(0.5) ? 1 : -1);
        std::vector<std::vector<Rational>> e(n, std::vector<Rational>(n, Rational::from_int(0)));
        std::vector<std::vector<Rational>> inverse = e;
        for (std::size_t i = 0; i < n; ++i) {
            e.at(i).at(i) = inverse.at(i).at(i) = Rational::from_int(1);
        }
        e.at(r).at(c) = Rational::from_int(sign);
        inverse.at(r).at(c) = Rational::from_int(-sign);
        a = *matrix(e).multiply(a)->multiply(matrix(inverse));
    }
    return a;
}

auto supported() -> fuzz::Domain<Matrix> { return {.draw = structured}; }

// --- Numeric domains ----------------------------------------------------------------

// Square entry lists of order 1..4: small integers (repeated eigenvalues) and reals.
auto squares(double bound) -> fuzz::Domain<Entries> {
    return {.draw =
                [bound](fuzz::Source& s) {
                    const std::size_t n = 1 + s.below(4);
                    const bool integral = s.chance(0.4);
                    const bool triangular = s.chance(0.15);
                    Entries v(n * n);
                    for (std::size_t k = 0; k < v.size(); ++k) {
                        const double x = integral
                                             ? static_cast<double>(s.below(5)) - 2.0
                                             : bound * (2.0 * s.unit() - 1.0);
                        v.at(k) = triangular && k / n > k % n ? 0.0 : x;
                    }
                    return v;
                },
            .simpler =
                [](const Entries& v) {
                    std::vector<Entries> out;
                    for (std::size_t k = 0; k < v.size(); ++k) {
                        if (v.at(k) != std::round(v.at(k))) {
                            out.push_back(v);
                            out.back().at(k) = std::round(v.at(k));
                        } else if (v.at(k) != 0.0) {
                            out.push_back(v);
                            out.back().at(k) = 0.0;
                        }
                    }
                    return out;
                }};
}

auto dense(const Entries& v) -> ZMatrix {
    const auto n = static_cast<std::size_t>(std::llround(std::sqrt(static_cast<double>(v.size()))));
    return *ZMatrix::from_real(n, n, v);
}

// A complex matrix of the same order, from the same numbers in another order.
auto twisted(const Entries& v) -> ZMatrix {
    ZMatrix a = dense(v);
    for (std::size_t k = 0; k < v.size(); ++k) {
        a.data.at(k) += C{0.0, v.at(v.size() - 1 - k) / 2.0};
    }
    return a;
}

auto close(const ZMatrix& a, const ZMatrix& b, double tol, double scale = 0.0) -> bool {
    return a.minus(b).frobenius() <= tol * std::max({1.0, b.frobenius(), scale});
}

auto exp_of(const ZMatrix& a) -> ZMatrix { return expm_pade13(a)->value; }

// --- Exact laws ----------------------------------------------------------------------

auto solves(const Matrix& a) -> fuzz::Verdict {
    const auto f = exponential_form(a);
    if (!f) {
        return f == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto zero = value_at_zero(*f);
    const auto d = derivative_form(*f);
    if (!zero || !d) {
        return fuzz::skip();
    }
    if (*zero != Matrix::identity(a.rows())) {
        return "F(0) is not I";
    }
    ExponentialForm product = *f;
    for (auto& term : product.terms) {
        term.coefficient = *a.multiply(term.coefficient);
    }
    std::erase_if(product.terms, [&](const ExponentialTerm& term) {
        return term.coefficient == Matrix::zero(a.rows(), a.cols());
    });
    return holds(*d == product, "F' is not A F");
}

auto similar(const Matrix& a) -> fuzz::Verdict {
    const std::size_t n = a.rows();
    if (n < 2) {
        return fuzz::skip();
    }
    // P reverses the coordinates and shears the first into the last.
    std::vector<std::vector<Rational>> p(n, std::vector<Rational>(n, Rational::from_int(0)));
    for (std::size_t i = 0; i < n; ++i) {
        p.at(i).at(n - 1 - i) = Rational::from_int(1);
    }
    p.at(0).at(0) = Rational::from_int(2);
    const Matrix pm = matrix(p);
    const auto inverse = pm.inverse();
    const auto f = exponential_form(a);
    const auto g = exponential_form(*pm.multiply(a)->multiply(*inverse));
    if (!inverse || !f || !g) {
        return fuzz::skip();
    }
    ExponentialForm mapped = *f;
    for (auto& term : mapped.terms) {
        term.coefficient = *pm.multiply(term.coefficient)->multiply(*inverse);
    }
    return holds(mapped == *g, "exp(t P A P^-1) is not P exp(tA) P^-1");
}

auto matches_numeric(const Matrix& a, double t) -> fuzz::Verdict {
    const auto f = exponential_form(a);
    if (!f) {
        return fuzz::skip();
    }
    const auto value = evaluate_form(*f, t);
    Entries e;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            e.push_back(t * static_cast<double>(a.at(i, j).numerator()) /
                        static_cast<double>(a.at(i, j).denominator()));
        }
    }
    const ZMatrix x = dense(e);
    const auto numeric = expm_pade13(x);
    if (!value || !numeric) {
        return fuzz::skip();
    }
    return holds(close(*ZMatrix::from_real(a.rows(), a.cols(), *value), numeric->value, 1e-9,
                       std::exp(std::min(x.norm1(), 12.0))),
                 "closed form and Pade disagree");
}

auto components(const Matrix& a) -> fuzz::Verdict {
    const auto parts = spectral_decomposition(a);
    if (!parts) {
        return parts == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const std::size_t n = a.rows();
    Matrix sum = Matrix::zero(n, n);
    for (const auto& c : *parts) {
        sum = *sum.add(c.projector);
        const auto semi = c.projector.scale(c.alpha)->add(c.rotation);
        if (*c.projector.multiply(c.projector) != c.projector ||
            *a.multiply(c.projector) != *semi->add(c.nilpotent) ||
            *c.rotation.multiply(c.rotation) != *c.projector.scale(c.beta) ||
            *c.rotation.multiply(c.nilpotent) != *c.nilpotent.multiply(c.rotation)) {
            return "a component identity fails";
        }
        // (j + 1) times one power is the one before times N, and the last times N is zero.
        const auto powers = nilpotent_powers(c);
        if (!powers) {
            return fuzz::skip();
        }
        if (powers->size() != std::max<std::size_t>(c.index, 1) || powers->front() != c.projector || powers->back().multiply(c.nilpotent) != Matrix::zero(n, n)) {
            return "the powers of the nilpotent part";
        }
        for (std::size_t j = 1; j < powers->size(); ++j) {
            if (powers->at(j).scale(Rational::from_int(static_cast<std::int64_t>(j))) != powers->at(j - 1).multiply(c.nilpotent)) {
                return "a power of the nilpotent part";
            }
        }
    }
    return holds(sum == Matrix::identity(n), "projectors do not sum to I");
}

auto affine(const Matrix& a) -> fuzz::Verdict {
    const std::size_t n = a.rows();
    std::vector<std::vector<Rational>> b;
    std::vector<std::vector<Rational>> x0;
    for (std::size_t i = 0; i < n; ++i) {
        b.push_back({a.at(i, 0)});
        x0.push_back({a.at(0, i)});
    }
    const auto f = affine_solution_form(a, matrix(b), matrix(x0));
    if (!f) {
        return f == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto d = derivative_form(*f);
    const auto start = value_at_zero(*f);
    const double t = 0.37;
    const auto x = evaluate_form(*f, t);
    const auto v = d ? evaluate_form(*d, t) : make_error<Entries>(MathError::overflow);
    if (!d || !start || !x || !v) {
        return fuzz::skip();
    }
    if (*start != matrix(x0)) {
        return "x(0) is not x0";
    }
    const auto q = [](const Rational& r) {
        return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
    };
    for (std::size_t i = 0; i < n; ++i) {
        double rhs = q(a.at(i, 0));
        double size = std::abs(rhs) + 1.0;
        for (std::size_t j = 0; j < n; ++j) {
            rhs += q(a.at(i, j)) * x->at(j);
            size += std::abs(q(a.at(i, j)) * x->at(j));
        }
        if (std::abs(v->at(i) - rhs) > 1e-8 * size) {
            return "x' is not A x + b";
        }
    }
    return fuzz::pass();
}

auto bch_nilpotent(const Matrix& a, const Matrix& b) -> fuzz::Verdict {
    const std::size_t n = 4;
    const auto strict = [&](const Matrix& m) {
        std::vector<std::vector<Rational>> r(n, std::vector<Rational>(n, Rational::from_int(0)));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                r.at(i).at(j) = m.at(i % m.rows(), j % m.cols());
            }
        }
        return matrix(r);
    };
    const Matrix x = strict(a);
    const Matrix y = strict(b);
    const auto terms = bch_matrices(x, y, 3);
    if (!terms) {
        return fuzz::skip();
    }
    Matrix z = Matrix::zero(n, n);
    for (const Matrix& term : *terms) {
        z = *z.add(term);
    }
    const auto ex = matrix_exp_taylor(x, 4);
    const auto ey = matrix_exp_taylor(y, 4);
    const auto ez = matrix_exp_taylor(z, 4);
    if (!ex || !ey || !ez) {
        return fuzz::skip();
    }
    return holds(*ex->multiply(*ey) == *ez, "exp(Z) is not exp(X) exp(Y)");
}

// The Dynkin terms of each degree are those of the series itself: log(e^X e^-X) = 0.
auto bch_cancels(const Matrix& a, std::int64_t degree) -> fuzz::Verdict {
    const auto terms = bch_matrices(a, *a.scale(Rational::from_int(-1)),
                                    static_cast<std::size_t>(degree));
    if (!terms) {
        return fuzz::skip();
    }
    return holds(std::ranges::all_of(*terms, [&](const Matrix& m) {
                     return m == Matrix::zero(a.rows(), a.cols());
                 }),
                 "log(e^X e^-X) has a term");
}

auto primary_exp(const Matrix& a) -> fuzz::Verdict {
    const SymbolicDerivatives f = [](std::size_t, const Expr& z) -> Result<Expr> {
        return Expr::apply("exp", {z});
    };
    const auto parts = spectral_decomposition(a);
    const auto symbolic = primary_matrix_function(a, f);
    if (!parts) {
        return fuzz::skip();
    }
    const bool complex_pair = std::ranges::any_of(*parts, [](const SpectralComponent& c) {
        return c.quadratic && c.beta.numerator() < 0;
    });
    if (!symbolic) {
        return holds(complex_pair || symbolic == std::unexpected(MathError::overflow), "refused");
    }
    return holds(!complex_pair && symbolic->size() == a.rows(), "accepted a complex pair");
}

// --- Numeric laws ---------------------------------------------------------------------

auto semigroup(const Entries& v, double s) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const auto left = expm_pade13(a.scaled(1.0 + s));
    const auto x = expm_pade13(a);
    const auto y = expm_pade13(a.scaled(s));
    if (!left || !x || !y) {
        return "refused";
    }
    return holds(close(x->value.times(y->value), left->value, 1e-9,
                       x->value.frobenius() * y->value.frobenius()),
                 "exp((1+s)A) is not exp(A) exp(sA)");
}

auto action(const Entries& v, double t) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    ZMatrix w = ZMatrix::zero(a.rows, 2);
    for (std::size_t i = 0; i < a.rows; ++i) {
        w(i, 0) = 1.0;
        w(i, 1) = a(0, i);
    }
    const auto y = expm_action(a, w, t);
    const auto e = expm_pade13(a.scaled(t));
    if (!y || !e) {
        return "refused";
    }
    return holds(close(*y, e->value.times(w), 1e-9, e->value.frobenius() * w.frobenius()),
                 "action differs from exp(tA) v");
}

auto frechet(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = dense(v);
    ZMatrix e = twisted(v).transposed();
    const auto l = exp_frechet(a, e);
    const double h = 1e-5;
    const auto plus = expm_pade13(a.plus(e.scaled(h)));
    const auto minus = expm_pade13(a.minus(e.scaled(h)));
    const auto cond = exp_condition(a);
    if (!l || !plus || !minus || !cond) {
        return "refused";
    }
    const ZMatrix difference = plus->value.minus(minus->value).scaled(0.5 / h);
    if (!close(*l, difference, 1e-5, plus->value.frobenius() * e.frobenius())) {
        return "derivative differs from the difference quotient";
    }
    const double value = exp_of(a).frobenius();
    return holds(e.frobenius() == 0.0 ||
                     l->frobenius() * a.frobenius() / (e.frobenius() * value) <=
                         *cond * (1.0 + 1e-6) + 1e-9,
                 "a direction beats the condition number");
}

auto phi_recurrence(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const auto phi = phi_functions(a, 3);
    if (!phi) {
        return "refused";
    }
    double factorial = 1.0;
    for (std::size_t k = 0; k < 3; ++k) {
        factorial *= k > 0 ? static_cast<double>(k) : 1.0;
        const ZMatrix rhs = a.times(phi->at(k + 1))
                                .plus(ZMatrix::identity(a.rows).scaled(1.0 / factorial));
        if (!close(phi->at(k), rhs, 1e-9, a.frobenius() * phi->at(k + 1).frobenius())) {
            return "phi_k is not A phi_k+1 + I/k!";
        }
    }
    return fuzz::pass();
}

auto roots(const Entries& v, std::int64_t p) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const auto x = principal_root(a, static_cast<std::size_t>(p));
    if (!x) {
        return x == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    ZMatrix power = ZMatrix::identity(a.rows);
    for (std::int64_t i = 0; i < p; ++i) {
        power = power.times(*x);
    }
    const double scale = std::pow(x->frobenius(), static_cast<double>(p));
    if (!close(power, a, 1e-8, scale)) {
        return "root^p is not A";
    }
    const auto s = complex_schur(*x);
    for (std::size_t i = 0; s && i < a.rows; ++i) {
        const C z = s->t(i, i);
        // Rounding moves a defective eigenvalue far: allow it near zero.
        if (std::abs(z) > 1e-2 &&
            std::abs(std::arg(z)) > std::numbers::pi / static_cast<double>(p) + 1e-2) {
            return "an eigenvalue outside the principal sector";
        }
    }
    return fuzz::pass();
}

auto logarithm(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = dense(v);
    const ZMatrix small = a.scaled(1.5 / std::max(1.5, a.norm1()));
    const auto back = principal_log(exp_of(small));
    if (!back) {
        return "refused log(exp(A))";
    }
    if (!close(*back, small, 1e-9)) {
        return "log(exp(A)) is not A";
    }
    const auto l = principal_log(a);
    if (!l) {
        return l == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto e = expm_pade13(*l);
    return holds(e && close(e->value, a, 1e-8), "exp(log(A)) is not A");
}

auto sign_law(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const auto s = matrix_sign(a);
    if (!s) {
        return s == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const double size = s->frobenius() * s->frobenius();
    if (!close(s->times(*s), ZMatrix::identity(a.rows), 1e-8, size)) {
        return "S S is not I";
    }
    if (!close(s->times(a), a.times(*s), 1e-8, size * a.frobenius())) {
        return "S does not commute with A";
    }
    // The product S A has its spectrum in the right half plane.
    const auto schur = complex_schur(s->times(a));
    for (std::size_t i = 0; schur && i < a.rows; ++i) {
        if (schur->t(i, i).real() < -1e-4 * std::max(1.0, a.frobenius())) {
            return "wrong signs";
        }
    }
    return fuzz::pass();
}

auto trigonometry(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const auto c = matrix_cos(a);
    const auto s = matrix_sin(a);
    if (!c || !s) {
        return "refused";
    }
    const double size = std::pow(c->frobenius() + s->frobenius(), 2.0);
    if (!close(c->times(*c).plus(s->times(*s)), ZMatrix::identity(a.rows), 1e-9, size)) {
        return "cos^2 + sin^2 is not I";
    }
    // sin(2A) = 2 sin A cos A fixes the sign of the sine.
    const auto doubled = matrix_sin(a.scaled(2.0));
    return holds(doubled && close(*doubled, s->times(*c).scaled(2.0), 1e-9, size),
                 "sin(2A) is not 2 sin A cos A");
}

auto parlett(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const ComplexDerivatives exp = [](C z, std::size_t) -> Result<C> { return std::exp(z); };
    const auto f = schur_parlett(a, exp);
    const auto e = expm_pade13(a);
    if (!f || !e) {
        return "refused";
    }
    return holds(close(*f, e->value, 1e-7), "Schur-Parlett differs from Pade");
}

auto decompositions(const Entries& v, std::int64_t mask) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const std::size_t n = a.rows;
    const ZMatrix id = ZMatrix::identity(n);
    const auto rebuilds = [&](const ComplexSchur& s) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                if (s.t(i, j) != C{}) {
                    return false;
                }
            }
        }
        return close(s.q.adjoint().times(s.q), id, 1e-12) &&
               close(s.q.times(s.t).times(s.q.adjoint()), a, 1e-11);
    };
    const auto s = complex_schur(a);
    if (!s || !rebuilds(*s)) {
        return "Schur form";
    }
    std::vector<bool> select;
    for (std::size_t i = 0; i < n; ++i) {
        select.push_back(((mask >> i) & 1) != 0);
    }
    const auto r = reorder_schur(*s, select);
    if (!r || !rebuilds(*r)) {
        return "reordered Schur form";
    }
    std::size_t front = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (select.at(i) && std::abs(r->t(front, front) - s->t(i, i)) >
                                1e-6 * std::max(1.0, a.frobenius())) {
            return "a selected eigenvalue is not in front";
        }
        front += select.at(i) ? 1U : 0U;
    }
    const ZMatrix h = a.plus(a.adjoint());
    const auto e = hermitian_eigen(h);
    if (!e || !close(e->vectors.adjoint().times(e->vectors), id, 1e-12)) {
        return "Hermitian eigenvectors";
    }
    ZMatrix d = ZMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        d(i, i) = e->values.at(i);
    }
    if (!std::ranges::is_sorted(e->values) ||
        !close(e->vectors.times(d).times(e->vectors.adjoint()), h, 1e-12)) {
        return "Hermitian eigenvalues";
    }
    const auto x = dense_solve(h.plus(id.scaled({0.0, 1.0})), a);
    return holds(x && close(h.plus(id.scaled({0.0, 1.0})).times(*x), a, 1e-10), "dense_solve");
}

auto magnus(const Entries& v, double h) -> fuzz::Verdict {
    const ZMatrix a = dense(v);
    const MatrixOfTime constant = [&](double) -> Result<ZMatrix> { return a; };
    // A skew-symmetric A(t) has an orthogonal propagator, and two half steps undo backwards.
    const ZMatrix skew = a.minus(a.transposed());
    const MatrixOfTime moving = [&](double t) -> Result<ZMatrix> {
        return skew.scaled(1.0 + t);
    };
    // A(t) that does not commute with itself: the two orders agree on the same solution.
    const MatrixOfTime twisting = [&](double t) -> Result<ZMatrix> {
        return a.plus(a.transposed().scaled(3.0 * t));
    };
    const auto fourth = magnus_propagator(twisting, 0.0, h, 32, 4);
    const auto sixth = magnus_propagator(twisting, 0.0, h, 16, 6);
    if (!fourth || !sixth || !close(*fourth, *sixth, 2e-6)) {
        return "orders 4 and 6 disagree";
    }
    const auto e = expm_pade13(a.scaled(h));
    for (const int order : {4, 6}) {
        const auto step = order == 4 ? magnus_step4(constant, 0.3, h) : magnus_step6(constant, 0.3, h);
        const auto y = magnus_propagator(moving, 0.0, h, 4, order);
        const auto back = magnus_propagator(moving, h, 0.0, 4, order);
        if (!step || !e || !y || !back) {
            return "refused";
        }
        if (!close(*step, e->value, 1e-9)) {
            return "constant A";
        }
        if (!close(y->transposed().times(*y), ZMatrix::identity(a.rows), 1e-10)) {
            return "not orthogonal";
        }
        if (!close(back->times(*y), ZMatrix::identity(a.rows), 1e-10)) {
            return "not time symmetric";
        }
    }
    return fuzz::pass();
}

auto zmatrix_basics(const Entries& v) -> fuzz::Verdict {
    const ZMatrix a = twisted(v);
    const ZMatrix b = dense(v);
    const bool products = close(a.times(b).adjoint(), b.adjoint().times(a.adjoint()), 1e-12) &&
                          close(a.plus(b).minus(b), a, 1e-12);
    const auto real = b.to_real();
    return holds(products && a.is_finite() && real && *real == v &&
                     a.conjugate().transposed().data == a.adjoint().data &&
                     ZMatrix::zero(2, 2).plus(ZMatrix::identity(2)).norm1() == 1.0 &&
                     ZMatrix::from_complex(a.rows, a.cols, a.data).has_value() &&
                     !ZMatrix::from_complex(a.rows, a.cols + 1, a.data).has_value(),
                 "ZMatrix identities");
}

}  // namespace

// --- Laws from review findings ------------------------------------------------------

// 64 numbers in (-1, 1), many of them zero, read as needed.
auto pool() -> fuzz::Domain<Entries> {
    return {.draw =
                [](fuzz::Source& s) {
                    Entries v(64);
                    for (auto& x : v) {
                        x = s.chance(0.3) ? 0.0 : 2.0 * s.unit() - 1.0;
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

class Numbers {
public:
    explicit Numbers(const Entries& v) : v_(v) {}
    auto next() -> double { return v_.at(at_++ % v_.size()); }
    auto below(std::size_t bound) -> std::size_t {
        return static_cast<std::size_t>(std::llround(std::abs(next()) * 9973.0)) % bound;
    }

private:
    const Entries& v_;
    std::size_t at_{};
};

// f(z) = z^p, whose derivatives vanish at 0 up to order p, on triangular matrices whose
// eigenvalues cluster about 0, against repeated multiplication.
auto parlett_lacunary(const Entries& v) -> fuzz::Verdict {
    Numbers r(v);
    const std::size_t n = 2 + r.below(5);
    const std::size_t p = 1 + r.below(24);
    const bool evenly = r.below(2) == 0;
    const double coupling = std::array{1.0, 1000.0, 0.01}.at(r.below(3));
    ZMatrix a = ZMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        // In +-pairs, so that the block mean is exactly 0.
        if (i % 2 == 0 && i + 1 < n) {
            const double d = evenly ? static_cast<double>(r.below(2)) / 32.0 : 0.04 * r.next();
            a(i, i) = d;
            a(i + 1, i + 1) = -d;
        }
        for (std::size_t j = i + 1; j < n; ++j) {
            a(i, j) = coupling * r.next();
        }
    }
    ZMatrix expected = ZMatrix::identity(n);
    ZMatrix magnitude = ZMatrix::identity(n);
    ZMatrix absolute = a;
    for (C& z : absolute.data) {
        z = std::abs(z);
    }
    for (std::size_t k = 0; k < p; ++k) {
        expected = expected.times(a);
        magnitude = magnitude.times(absolute);
    }
    const ComplexDerivatives power = [p](C z, std::size_t k) -> Result<C> {
        if (k > p) {
            return C{};
        }
        C value = 1.0;
        for (std::size_t i = 0; i < p - k; ++i) {
            value *= z;
        }
        for (std::size_t i = 0; i < k; ++i) {
            value *= static_cast<double>(p - i);
        }
        return value;
    };
    const auto f = schur_parlett(a, power);
    if (!f) {
        return "refused";
    }
    return holds(f->minus(expected).frobenius() <= 1e-7 * magnitude.frobenius() + 1e-290,
                 "differs from the power");
}

// Columns of very different sizes, in and across invariant subspaces, one at a time and together.
auto action_columns(const Entries& v) -> fuzz::Verdict {
    Numbers r(v);
    const std::size_t n = 2 + r.below(4);
    const bool diagonal = r.below(2) == 0;
    ZMatrix a = ZMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            a(i, j) = diagonal && i != j ? 0.0 : 3.0 * r.next();
        }
    }
    const std::size_t columns = 2 + r.below(3);
    ZMatrix w = ZMatrix::zero(n, columns);
    for (std::size_t j = 0; j < columns; ++j) {
        const double size = std::array{1.0, 1e-20, 1e20}.at(r.below(3));
        w(r.below(n), j) = size;
    }
    const auto together = expm_action(a, w, 1.0);
    if (!together) {
        return "refused";
    }
    for (std::size_t j = 0; j < columns; ++j) {
        ZMatrix one = ZMatrix::zero(n, 1);
        for (std::size_t i = 0; i < n; ++i) {
            one(i, 0) = w(i, j);
        }
        const auto alone = expm_action(a, one, 1.0);
        if (!alone) {
            return "refused";
        }
        ZMatrix difference = *alone;
        for (std::size_t i = 0; i < n; ++i) {
            difference(i, 0) -= together->operator()(i, j);
        }
        if (difference.frobenius() > 1e-12 * alone->frobenius()) {
            return "a column depends on its neighbours";
        }
    }
    return fuzz::pass();
}

// S J S^-1 in exact small integers: J is block diagonal and S a product of elementary matrices.
auto conjugated(Numbers& r, ZMatrix j, std::size_t steps) -> ZMatrix {
    const std::size_t n = j.rows;
    for (std::size_t step = 0; step < steps; ++step) {
        const std::size_t i = r.below(n);
        const std::size_t k = (i + 1 + r.below(n - 1)) % n;
        const double c = static_cast<double>(1 + r.below(3)) * (r.below(2) == 0 ? 1.0 : -1.0);
        ZMatrix next = j;
        for (std::size_t q = 0; q < n; ++q) {
            next(i, q) += c * next(k, q);
        }
        for (std::size_t q = 0; q < n; ++q) {
            next(q, k) -= c * next(q, i);
        }
        if (next.norm1() > 1e5) {
            break;
        }
        j = std::move(next);
    }
    return j;
}

auto excluded_eigenvalues(const Entries& v) -> fuzz::Verdict {
    Numbers r(v);
    const std::size_t extra = r.below(3);
    const std::size_t n = 2 + extra;
    ZMatrix j = ZMatrix::zero(n, n);
    for (std::size_t i = 2; i < n; ++i) {
        j(i, i) = static_cast<double>(1 + r.below(5));
    }
    const double b = static_cast<double>(1 + r.below(4));
    // +-bi on the axis of the sign; -b, -b - 1 on the cut of the root and logarithm.
    ZMatrix axis = j;
    axis(0, 1) = -b;
    axis(1, 0) = b;
    ZMatrix cut = j;
    cut(0, 0) = -b;
    cut(1, 1) = r.below(2) == 0 ? -b : -b - 1.0;
    cut(0, 1) = r.below(2) == 0 ? 1.0 : 0.0;
    const std::size_t steps = r.below(9);
    const auto refused = [](const Result<ZMatrix>& m) {
        return !m && m == std::unexpected(MathError::domain_error);
    };
    if (!refused(matrix_sign(conjugated(r, axis, steps)))) {
        return "sign accepted an imaginary eigenvalue";
    }
    const ZMatrix negative = conjugated(r, cut, steps);
    if (!refused(principal_log(negative)) || !refused(principal_sqrt(negative))) {
        return "a negative eigenvalue was accepted";
    }
    // The same shape moved off both sets is accepted while the conjugation is mild.
    ZMatrix off = axis;
    off(0, 0) = off(1, 1) = 1.0;
    const ZMatrix fine = conjugated(r, off, std::min<std::size_t>(steps, 3));
    return holds(matrix_sign(fine).has_value() && principal_sqrt(fine).has_value(),
                 "refused a matrix well off the sets");
}

auto main() -> int {
    fuzz::Suite suite("matrix_functions", 250);
    const auto matrices = supported();
    const auto any = fuzz::Arbitrary<Matrix>::make();
    const auto times = fuzz::reals(-2.0, 2.0);
    const auto entries = squares(2.0);
    suite.function("spectral_decomposition", spectral_decomposition, any);
    suite.function("nilpotent_powers", [](const Matrix& a) { return spectral_decomposition(a).and_then([](const auto& parts) { return nilpotent_powers(parts.front()); }); }, any);
    suite.function("exponential_form", exponential_form, any);
    // The contract of each function: no throw, no non-finite success, the same answer twice.
    const auto integer_entries = fuzz::mixed(squares(3.0), squares(1e6), 0.1);
    const auto on = [](auto f) {
        return [f](const Entries& v) { return f(twisted(v)); };
    };
    suite.excluded("ZMatrix::operator", "element access with a stated precondition, used throughout");
    const auto vectors = fuzz::Arbitrary<Matrix>::make();
    suite.function("affine_solution_form", affine_solution_form, matrices, vectors, vectors);
    suite.function("derivative_form",
                   [](const Matrix& a) { return exponential_form(a).and_then(derivative_form); },
                   any);
    suite.function("value_at_zero",
                   [](const Matrix& a) { return exponential_form(a).and_then(value_at_zero); },
                   any);
    suite.function("evaluate_form",
                   [](const Matrix& a, double t) {
                       return exponential_form(a).and_then(
                           [t](const ExponentialForm& f) { return evaluate_form(f, t); });
                   },
                   matrices, fuzz::Arbitrary<double>::make());
    suite.function("form_to_expr",
                   [](const Matrix& a) {
                       return exponential_form(a)
                           .and_then([](const ExponentialForm& f) { return form_to_expr(f, "t"); })
                           .transform([](const auto& rows) { return rows.size(); });
                   },
                   matrices);
    suite.function("primary_matrix_function",
                   [](const Matrix& a) {
                       return primary_matrix_function(
                                  a, [](std::size_t, const Expr& z) -> Result<Expr> { return z; })
                           .transform([](const auto& rows) { return rows.size(); });
                   },
                   any);
    suite.function("bch_series",
                   [](std::int64_t d) { return bch_series(static_cast<std::size_t>(d)); },
                   fuzz::integers(-2, 12));
    suite.function("bch_matrices",
                   [](const Matrix& x, const Matrix& y) { return bch_matrices(x, y, 3); }, any, any);
    suite.function("dense_solve", on([](const ZMatrix& a) { return dense_solve(a, a); }),
                   integer_entries);
    suite.function("complex_schur", on([](const ZMatrix& a) {
        return complex_schur(a).transform([](const ComplexSchur& s) { return s.t; });
    }),
                   integer_entries);
    suite.function("reorder_schur", on([](const ZMatrix& a) {
        return complex_schur(a)
            .and_then([](const ComplexSchur& s) {
                std::vector<bool> select(s.t.rows);
                select.back() = true;
                return reorder_schur(s, select);
            })
            .transform([](const ComplexSchur& s) { return s.t; });
    }),
                   integer_entries);
    suite.function("hermitian_eigen", on([](const ZMatrix& a) {
        return hermitian_eigen(a.plus(a.adjoint())).transform([](const HermitianEigen& e) {
            return e.values;
        });
    }),
                   integer_entries);
    suite.function("expm_pade13", on([](const ZMatrix& a) {
        return expm_pade13(a).transform([](const Expm& e) { return e.value; });
    }),
                   integer_entries);
    suite.function("expm_action", on([](const ZMatrix& a) { return expm_action(a, a, 1.0); }),
                   integer_entries);
    suite.function("exp_frechet", on([](const ZMatrix& a) { return exp_frechet(a, a); }),
                   integer_entries);
    suite.function("exp_condition", on(exp_condition),
                   integer_entries);
    suite.function("phi_functions", on([](const ZMatrix& a) { return phi_functions(a, 2); }),
                   integer_entries);
    suite.function("principal_sqrt", on(principal_sqrt),
                   integer_entries);
    suite.function("principal_log", on(principal_log),
                   integer_entries);
    suite.function("principal_root", on([](const ZMatrix& a) { return principal_root(a, 3); }),
                   integer_entries);
    suite.function("matrix_sign", on(matrix_sign),
                   integer_entries);
    suite.function("matrix_cos", on(matrix_cos),
                   integer_entries);
    suite.function("matrix_sin", on(matrix_sin),
                   integer_entries);
    suite.function("schur_parlett", on([](const ZMatrix& a) {
        return schur_parlett(a, [](C z, std::size_t) -> Result<C> { return std::exp(z); });
    }),
                   integer_entries);
    suite.function("magnus_step4", on([](const ZMatrix& a) {
        return magnus_step4([&](double) -> Result<ZMatrix> { return a; }, 0.0, 0.5);
    }),
                   integer_entries);
    suite.function("magnus_step6", on([](const ZMatrix& a) {
        return magnus_step6([&](double) -> Result<ZMatrix> { return a; }, 0.0, 0.5);
    }),
                   integer_entries);
    suite.function("magnus_propagator", on([](const ZMatrix& a) {
        return magnus_propagator([&](double) -> Result<ZMatrix> { return a; }, 0.0, 1.0, 3, 4);
    }),
                   integer_entries);
    suite.law("solves", solves, matrices);
    suite.law("similar", similar, matrices);
    suite.law("evaluate_form_matches_numeric", matches_numeric, matrices, times);
    suite.law("components", components, matrices);
    suite.law("affine_solution_form", affine, matrices);
    suite.law("derivative_form_value_at_zero", solves, matrices);
    suite.law("bch_matrices_nilpotent", bch_nilpotent, matrices, matrices);
    suite.law("bch_series_cancels", bch_cancels, matrices, fuzz::integers(1, 6));
    suite.law("form_to_expr_primary_matrix_function", primary_exp, matrices);
    suite.law("zmatrix_from_real_from_complex", zmatrix_basics, entries);
    suite.law("expm_pade13_semigroup", semigroup, entries, times);
    suite.law("expm_action", action, entries, fuzz::reals(-3.0, 3.0));
    suite.law("exp_frechet_exp_condition", frechet, entries);
    suite.law("phi_functions", phi_recurrence, entries);
    suite.law("principal_root_principal_sqrt", roots, entries, fuzz::integers(1, 4));
    suite.law("principal_log", logarithm, entries);
    suite.law("matrix_sign", sign_law, entries);
    suite.law("matrix_cos_matrix_sin", trigonometry, entries);
    suite.law("schur_parlett", parlett, entries);
    suite.law("schur_parlett_lacunary", parlett_lacunary, pool());
    suite.law("expm_action_columns", action_columns, pool());
    suite.law("excluded_eigenvalues", excluded_eigenvalues, pool());
    suite.law("complex_schur_reorder_schur_hermitian_eigen_dense_solve", decompositions, entries,
              fuzz::integers(0, 15));
    suite.law("magnus_step4_magnus_step6_magnus_propagator", magnus, squares(1.0),
              fuzz::reals(-0.5, 0.5));
    return suite.run();
}
