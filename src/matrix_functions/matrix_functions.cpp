// The exact layer of nimblecas.matrix_functions: spectral decomposition, closed forms and BCH.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_functions;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.eigen;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

// --- Polynomials modulo p^m ------------------------------------------------------

[[nodiscard]] auto remainder_of(const BigRationalPoly& a, const BigRationalPoly& m)
    -> Result<BigRationalPoly> {
    return a.divide(m).transform([](const auto& d) { return d.remainder; });
}

// u with u a = 1 (mod m), for a coprime to m.
[[nodiscard]] auto inverse_mod(const BigRationalPoly& a, const BigRationalPoly& m)
    -> Result<BigRationalPoly> {
    BigRationalPoly r0 = m;
    auto r1 = remainder_of(a, m);
    if (!r1) {
        return r1;
    }
    BigRationalPoly s0;
    BigRationalPoly s1 = BigRationalPoly::constant(BigRational::from_int(1));
    BigRationalPoly b = *r1;
    while (!b.is_zero()) {
        auto d = r0.divide(b);
        if (!d) {
            return make_error<BigRationalPoly>(d.error());
        }
        const BigRationalPoly s2 = s0.subtract(d->quotient.multiply(s1));
        r0 = b;
        b = d->remainder;
        s0 = s1;
        s1 = s2;
    }
    if (r0.degree() != 0) {
        return make_error<BigRationalPoly>(MathError::domain_error);
    }
    auto unit = r0.leading_coefficient().reciprocal();
    if (!unit) {
        return make_error<BigRationalPoly>(unit.error());
    }
    return remainder_of(s0.scale(*unit), m);
}

[[nodiscard]] auto at_matrix(const BigRationalPoly& p, const Matrix& a) -> Result<Matrix> {
    auto exact = p.to_ratpoly();
    if (!exact) {
        return make_error<Matrix>(exact.error());
    }
    const std::size_t n = a.rows();
    Matrix sum = Matrix::zero(n, n);
    for (const Rational& c : std::views::reverse(exact->coefficients())) {
        auto next = sum.multiply(a);
        if (!next) {
            return next;
        }
        auto shift = Matrix::identity(n).scale(c);
        if (!shift) {
            return shift;
        }
        auto total = next->add(*shift);
        if (!total) {
            return total;
        }
        sum = std::move(*total);
    }
    return sum;
}

[[nodiscard]] auto is_zero_matrix(const Matrix& m) -> bool {
    return m == Matrix::zero(m.rows(), m.cols());
}

// The square root of a rational that is a square.
[[nodiscard]] auto is_square_rational(const Rational& r) -> bool {
    const auto square = [](std::int64_t v) {
        if (v < 0) {
            return false;
        }
        const auto guess = static_cast<std::int64_t>(std::sqrt(static_cast<double>(v)));
        for (std::int64_t c = std::max<std::int64_t>(guess - 1, 0); c <= guess + 1; ++c) {
            std::int64_t s = 0;
            if (!__builtin_mul_overflow(c, c, &s) && s == v) {
                return true;
            }
        }
        return false;
    };
    return square(r.numerator()) && square(r.denominator());
}

// --- Linear and quadratic factors ----------------------------------------------------

// The roots in double precision: eigenvalues of the companion matrix, polished by Newton.
[[nodiscard]] auto approximate_roots(const BigRationalPoly& monic)
    -> Result<std::vector<std::complex<double>>> {
    using Out = std::vector<std::complex<double>>;
    std::vector<double> c;
    for (const BigRational& v : monic.coefficients()) {
        c.push_back(v.to_double());
    }
    const std::size_t n = c.size() - 1;
    ZMatrix companion = ZMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        companion(i, n - 1) = -c.at(i);
        if (i + 1 < n) {
            companion(i + 1, i) = 1.0;
        }
    }
    auto schur = complex_schur(companion);
    if (!schur) {
        return make_error<Out>(schur.error());
    }
    Out roots;
    for (std::size_t i = 0; i < n; ++i) {
        std::complex<double> z = schur->t(i, i);
        for (int step = 0; step < 4; ++step) {
            std::complex<double> value = 0.0;
            std::complex<double> slope = 0.0;
            for (const double a : std::views::reverse(c)) {
                slope = slope * z + value;
                value = value * z + a;
            }
            const auto delta = value / slope;
            if (!std::isfinite(delta.real()) || !std::isfinite(delta.imag())) {
                break;
            }
            z -= delta;
        }
        roots.push_back(z);
    }
    return roots;
}

// The monic irreducible factors of p with their multiplicities, when at most one of them has a
// degree above 2; otherwise not_implemented. A candidate comes from the numeric roots: a factor
// of a primitive integer polynomial with leading coefficient L has coefficients in Z / L. Every
// candidate is confirmed by exact division, so rounding can lose a factor but not invent one.
[[nodiscard]] auto small_factors(const BigRationalPoly& p)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>> {
    using Out = std::vector<std::pair<BigRationalPoly, std::int64_t>>;
    auto common = p.gcd(p.derivative());
    if (!common) {
        return make_error<Out>(common.error());
    }
    auto reduced = p.divide(*common).and_then([](const auto& d) { return d.quotient.monic(); });
    if (!reduced) {
        return make_error<Out>(reduced.error());
    }
    BigInt lead = BigInt::from_u64(1);
    for (const BigRational& c : reduced->coefficients()) {
        auto step = BigRational::make(lead.multiply(c.numerator()), c.denominator());
        if (!step) {
            return make_error<Out>(step.error());
        }
        lead = lead.multiply(step->denominator());
    }
    const double scale = BigRational::from_bigint(lead).to_double();
    auto roots = approximate_roots(*reduced);
    if (!roots) {
        return make_error<Out>(roots.error());
    }

    std::vector<BigRationalPoly> found;
    BigRationalPoly rest = *reduced;
    const auto near_grid = [&](std::complex<double> v) -> std::optional<BigRational> {
        const double numerator = std::round(v.real() * scale);
        if (!(std::abs(v.imag()) <= 1e-6 * (1.0 + std::abs(v))) || !(std::abs(numerator) < 9e15) ||
            !(scale < 9e15)) {
            return std::nullopt;
        }
        auto r = BigRational::make(BigInt::from_i64(static_cast<std::int64_t>(numerator)), lead);
        return r ? std::optional<BigRational>{*r} : std::nullopt;
    };
    const auto attempt = [&](const BigRationalPoly& f) {
        if (rest.degree() < f.degree()) {
            return;
        }
        auto d = rest.divide(f);
        if (d && d->remainder.is_zero()) {
            found.push_back(f);
            rest = d->quotient;
        }
    };
    const BigRational one = BigRational::from_int(1);
    for (const auto z : *roots) {
        if (auto r = near_grid(z)) {
            attempt(BigRationalPoly::from_coeffs({r->negate(), one}));
        }
    }
    for (std::size_t i = 0; i < roots->size(); ++i) {
        for (std::size_t j = i + 1; j < roots->size(); ++j) {
            const auto sum = near_grid(roots->at(i) + roots->at(j));
            const auto product = near_grid(roots->at(i) * roots->at(j));
            if (sum && product) {
                attempt(BigRationalPoly::from_coeffs({*product, sum->negate(), one}));
            }
        }
    }
    if (rest.degree() > 2) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (rest.degree() > 0) {
        found.push_back(rest);
    }
    Out out;
    for (const BigRationalPoly& f : found) {
        std::int64_t multiplicity = 0;
        BigRationalPoly left = p;
        while (left.degree() >= f.degree()) {
            auto d = left.divide(f);
            if (!d || !d->remainder.is_zero()) {
                break;
            }
            left = d->quotient;
            ++multiplicity;
        }
        out.emplace_back(f, multiplicity);
    }
    return out;
}

[[nodiscard]] auto component_of(const Matrix& a, const RationalPoly& chi, const RationalPoly& factor,
                                std::int64_t multiplicity) -> Result<SpectralComponent> {
    using Out = SpectralComponent;
    const auto p = BigRationalPoly::from_ratpoly(factor);
    auto power = BigRationalPoly::constant(BigRational::from_int(1));
    for (std::int64_t i = 0; i < multiplicity; ++i) {
        power = power.multiply(p);
    }
    // The idempotent: 1 modulo p^m and 0 modulo chi / p^m.
    auto cofactor = BigRationalPoly::from_ratpoly(chi).divide(power);
    if (!cofactor) {
        return make_error<Out>(cofactor.error());
    }
    auto u = inverse_mod(cofactor->quotient, power);
    if (!u) {
        return make_error<Out>(u.error());
    }
    auto projector = at_matrix(u->multiply(cofactor->quotient), a);
    if (!projector) {
        return make_error<Out>(projector.error());
    }

    Out out;
    out.projector = *projector;
    Matrix semisimple;
    if (factor.degree() == 1) {
        auto lambda = factor.coefficient(0).divide(factor.leading_coefficient())
                          .and_then([](const Rational& r) { return r.negate(); });
        if (!lambda) {
            return make_error<Out>(lambda.error());
        }
        out.alpha = *lambda;
        out.beta = Rational::from_int(0);
        auto s = projector->scale(*lambda);
        if (!s) {
            return make_error<Out>(s.error());
        }
        semisimple = *s;
        out.rotation = Matrix::zero(a.rows(), a.rows());
    } else {
        auto monic = factor.monic();
        if (!monic) {
            return make_error<Out>(monic.error());
        }
        // x^2 + b x + c: alpha = -b/2, beta = alpha^2 - c.
        auto alpha = monic->coefficient(1).divide(Rational::from_int(-2));
        if (!alpha) {
            return make_error<Out>(alpha.error());
        }
        auto beta = alpha->multiply(*alpha).and_then(
            [&](const Rational& s) { return s.subtract(monic->coefficient(0)); });
        if (!beta) {
            return make_error<Out>(beta.error());
        }
        if (is_square_rational(*beta)) {
            return make_error<Out>(MathError::not_implemented);  // its roots were missed
        }
        out.alpha = *alpha;
        out.beta = *beta;
        out.quadratic = true;
        // Newton's iteration for the root of p near x, modulo p^m (Jordan-Chevalley).
        auto s = BigRationalPoly::monomial(BigRational::from_int(1), 1);
        auto reduced = remainder_of(s, power);
        if (!reduced) {
            return make_error<Out>(reduced.error());
        }
        s = *reduced;
        const auto pm = BigRationalPoly::from_ratpoly(*monic);
        const auto dp = pm.derivative();
        const auto compose = [&](const BigRationalPoly& f,
                                 const BigRationalPoly& at) -> Result<BigRationalPoly> {
            BigRationalPoly acc;
            for (const BigRational& c : std::views::reverse(f.coefficients())) {
                auto next = remainder_of(
                    acc.multiply(at).add(BigRationalPoly::constant(c)), power);
                if (!next) {
                    return next;
                }
                acc = std::move(*next);
            }
            return acc;
        };
        for (std::int64_t reach = 1; reach < multiplicity; reach *= 2) {
            auto value = compose(pm, s);
            auto slope = compose(dp, s);
            if (!value || !slope) {
                return make_error<Out>(!value ? value.error() : slope.error());
            }
            auto inv = inverse_mod(*slope, power);
            if (!inv) {
                return make_error<Out>(inv.error());
            }
            auto next = remainder_of(s.subtract(value->multiply(*inv)), power);
            if (!next) {
                return make_error<Out>(next.error());
            }
            s = std::move(*next);
        }
        auto sm = at_matrix(s, a).and_then(
            [&](const Matrix& m) { return m.multiply(*projector); });
        auto shift = projector->scale(*alpha);
        if (!sm || !shift) {
            return make_error<Out>(!sm ? sm.error() : shift.error());
        }
        semisimple = *sm;
        auto j = sm->subtract(*shift);
        if (!j) {
            return make_error<Out>(j.error());
        }
        out.rotation = *j;
    }
    auto nil = a.multiply(*projector).and_then(
        [&](const Matrix& ap) { return ap.subtract(semisimple); });
    if (!nil) {
        return make_error<Out>(nil.error());
    }
    out.nilpotent = *nil;
    out.index = 1;
    Matrix acc = *nil;
    while (!is_zero_matrix(acc)) {
        auto next = acc.multiply(*nil);
        if (!next) {
            return make_error<Out>(next.error());
        }
        acc = std::move(*next);
        ++out.index;
        if (out.index > a.rows()) {
            return make_error<Out>(MathError::undefined_value);
        }
    }
    return out;
}

// N^j P / j! for j below the index.
[[nodiscard]] auto nilpotent_powers(const SpectralComponent& c) -> Result<std::vector<Matrix>> {
    using Out = std::vector<Matrix>;
    Out out{c.projector};
    for (std::size_t j = 1; j < c.index; ++j) {
        auto inv = Rational::make(1, static_cast<std::int64_t>(j));
        if (!inv) {
            return make_error<Out>(inv.error());
        }
        auto next = out.back().multiply(c.nilpotent).and_then(
            [&](const Matrix& m) { return m.scale(*inv); });
        if (!next) {
            return make_error<Out>(next.error());
        }
        out.push_back(std::move(*next));
    }
    return out;
}

// --- Canonical exponential forms ----------------------------------------------------

struct Key {
    Rational alpha;
    Rational beta;
    ExpKind kind;
    std::size_t power;
};

[[nodiscard]] auto rational_less(const Rational& a, const Rational& b) -> bool {
    return static_cast<__int128>(a.numerator()) * b.denominator() <
           static_cast<__int128>(b.numerator()) * a.denominator();
}

struct KeyLess {
    [[nodiscard]] auto operator()(const Key& a, const Key& b) const -> bool {
        if (a.alpha != b.alpha) {
            return rational_less(a.alpha, b.alpha);
        }
        if (a.beta != b.beta) {
            return rational_less(a.beta, b.beta);
        }
        return std::tie(a.kind, a.power) < std::tie(b.kind, b.power);
    }
};

class FormBuilder {
public:
    FormBuilder(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols) {}

    [[nodiscard]] auto add(const Key& key, const Matrix& m) -> Result<void> {
        auto [it, fresh] = terms_.try_emplace(key, m);
        if (!fresh) {
            auto sum = it->second.add(m);
            if (!sum) {
                return make_error<void>(sum.error());
            }
            it->second = std::move(*sum);
        }
        return {};
    }

    [[nodiscard]] auto build() const -> ExponentialForm {
        ExponentialForm f{.rows = rows_, .cols = cols_, .terms = {}};
        for (const auto& [k, m] : terms_) {
            if (!is_zero_matrix(m)) {
                f.terms.push_back({.alpha = k.alpha,
                                   .beta = k.beta,
                                   .kind = k.kind,
                                   .power = k.power,
                                   .coefficient = m});
            }
        }
        return f;
    }

private:
    std::size_t rows_;
    std::size_t cols_;
    std::map<Key, Matrix, KeyLess> terms_;
};

[[nodiscard]] auto rational_expr(const Rational& r) -> Result<Expr> {
    return Expr::rational(r.numerator(), r.denominator());
}

[[nodiscard]] auto to_real(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

[[nodiscard]] auto simplified_rows(const std::vector<std::vector<Expr>>& terms, std::size_t cols)
    -> Result<std::vector<std::vector<Expr>>> {
    using Out = std::vector<std::vector<Expr>>;
    Out out;
    std::vector<Expr> row;
    for (const auto& entry : terms) {
        auto s = simplify(entry.empty() ? Expr::integer(0) : Expr::sum(entry));
        if (!s) {
            return make_error<Out>(s.error());
        }
        row.push_back(std::move(*s));
        if (row.size() == cols) {
            out.push_back(std::move(row));
            row.clear();
        }
    }
    return out;
}

// Appends scalar * m(i, j) to entry (i, j) of the flat list of term lists.
[[nodiscard]] auto scatter(std::vector<std::vector<Expr>>& entries, const Matrix& m,
                           const Expr& scalar) -> Result<void> {
    auto slot = entries.begin();
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j, ++slot) {
            if (m.at(i, j).is_zero()) {
                continue;
            }
            auto c = rational_expr(m.at(i, j));
            if (!c) {
                return make_error<void>(c.error());
            }
            slot->push_back(Expr::product({std::move(*c), scalar}));
        }
    }
    return {};
}

// --- BCH ------------------------------------------------------------------------

// A series in the free associative algebra, holding for a word of length n its coefficient
// times n!, an integer. int64 suffices up to degree kMaxBchDegree.
using Series = std::map<std::string, std::int64_t>;

[[nodiscard]] auto choose(std::size_t n, std::size_t k) -> std::int64_t {
    std::int64_t out = 1;
    for (std::size_t i = 1; i <= k; ++i) {
        out = out * static_cast<std::int64_t>(n - k + i) / static_cast<std::int64_t>(i);
    }
    return out;
}

[[nodiscard]] auto series_product(const Series& a, const Series& b, std::size_t degree) -> Series {
    Series out;
    for (const auto& [u, x] : a) {
        for (const auto& [v, y] : b) {
            if (u.size() + v.size() <= degree) {
                const std::string word = u + v;
                out[word] += x * y * choose(word.size(), u.size());
            }
        }
    }
    return out;
}

[[nodiscard]] auto bracket(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    auto ab = a.multiply(b);
    auto ba = b.multiply(a);
    if (!ab || !ba) {
        return make_error<Matrix>(!ab ? ab.error() : ba.error());
    }
    return ab->subtract(*ba);
}

}  // namespace

auto spectral_decomposition(const Matrix& a) -> Result<std::vector<SpectralComponent>> {
    using Out = std::vector<SpectralComponent>;
    if (!a.is_square() || a.rows() == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    auto chi = characteristic_polynomial_int64(a);
    if (!chi) {
        return make_error<Out>(chi.error());
    }
    auto factors = small_factors(BigRationalPoly::from_ratpoly(*chi));
    if (!factors) {
        return make_error<Out>(factors.error());
    }
    Out out;
    for (const auto& [big, m] : *factors) {
        auto narrow = big.to_ratpoly();
        if (!narrow) {
            return make_error<Out>(narrow.error());
        }
        const RationalPoly& f = *narrow;
        auto c = component_of(a, *chi, f, m);
        if (!c) {
            return make_error<Out>(c.error());
        }
        out.push_back(std::move(*c));
    }
    return out;
}

auto exponential_form(const Matrix& a) -> Result<ExponentialForm> {
    auto parts = spectral_decomposition(a);
    if (!parts) {
        return make_error<ExponentialForm>(parts.error());
    }
    FormBuilder builder(a.rows(), a.cols());
    for (const SpectralComponent& c : *parts) {
        auto powers = nilpotent_powers(c);
        if (!powers) {
            return make_error<ExponentialForm>(powers.error());
        }
        for (std::size_t j = 0; j < powers->size(); ++j) {
            const Matrix& m = powers->at(j);
            if (!c.quadratic) {
                if (auto r = builder.add({c.alpha, c.beta, ExpKind::plain, j}, m); !r) {
                    return make_error<ExponentialForm>(r.error());
                }
                continue;
            }
            auto jm = c.rotation.multiply(m);
            if (!jm) {
                return make_error<ExponentialForm>(jm.error());
            }
            auto first = builder.add({c.alpha, c.beta, ExpKind::cosine, j}, m);
            auto second = builder.add({c.alpha, c.beta, ExpKind::sine, j}, *jm);
            if (!first || !second) {
                return make_error<ExponentialForm>(!first ? first.error() : second.error());
            }
        }
    }
    return builder.build();
}

auto affine_solution_form(const Matrix& a, const Matrix& b, const Matrix& x0)
    -> Result<ExponentialForm> {
    const std::size_t n = a.rows();
    if (!a.is_square() || n == 0 || b.rows() != n || b.cols() != 1 || x0.rows() != n ||
        x0.cols() != 1) {
        return make_error<ExponentialForm>(MathError::domain_error);
    }
    // (x, 1)' = [[A, b], [0, 0]] (x, 1).
    std::vector<std::vector<Rational>> rows(n + 1, std::vector<Rational>(n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        auto& row = rows.at(i);
        for (std::size_t j = 0; j < n; ++j) {
            row.at(j) = a.at(i, j);
        }
        row.back() = b.at(i, 0);
    }
    std::vector<std::vector<Rational>> start(n + 1, std::vector<Rational>(1, Rational::from_int(1)));
    std::vector<std::vector<Rational>> select(n, std::vector<Rational>(n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        start.at(i).front() = x0.at(i, 0);
        select.at(i).at(i) = Rational::from_int(1);
    }
    auto augmented = Matrix::from_rows(std::move(rows));
    auto initial = Matrix::from_rows(std::move(start));
    auto head = Matrix::from_rows(std::move(select));
    if (!augmented || !initial || !head) {
        return make_error<ExponentialForm>(MathError::domain_error);
    }
    auto form = exponential_form(*augmented);
    if (!form) {
        return form;
    }
    FormBuilder builder(n, 1);
    for (const ExponentialTerm& t : form->terms) {
        auto v = t.coefficient.multiply(*initial).and_then(
            [&](const Matrix& m) { return head->multiply(m); });
        if (!v) {
            return make_error<ExponentialForm>(v.error());
        }
        if (auto r = builder.add({t.alpha, t.beta, t.kind, t.power}, *v); !r) {
            return make_error<ExponentialForm>(r.error());
        }
    }
    return builder.build();
}

auto derivative_form(const ExponentialForm& f) -> Result<ExponentialForm> {
    FormBuilder builder(f.rows, f.cols);
    for (const ExponentialTerm& t : f.terms) {
        const auto push = [&](ExpKind kind, std::size_t power,
                              const Rational& factor) -> Result<void> {
            auto m = t.coefficient.scale(factor);
            if (!m) {
                return make_error<void>(m.error());
            }
            return builder.add({t.alpha, t.beta, kind, power}, *m);
        };
        Result<void> r = push(t.kind, t.power, t.alpha);
        if (r && t.power > 0) {
            r = push(t.kind, t.power - 1,
                     Rational::from_int(static_cast<std::int64_t>(t.power)));
        }
        // cos' = beta sine and sine' = cos in the sense of ExpKind.
        if (r && t.kind == ExpKind::cosine) {
            r = push(ExpKind::sine, t.power, t.beta);
        }
        if (r && t.kind == ExpKind::sine) {
            r = push(ExpKind::cosine, t.power, Rational::from_int(1));
        }
        if (!r) {
            return make_error<ExponentialForm>(r.error());
        }
    }
    return builder.build();
}

auto value_at_zero(const ExponentialForm& f) -> Result<Matrix> {
    Matrix sum = Matrix::zero(f.rows, f.cols);
    for (const ExponentialTerm& t : f.terms) {
        if (t.power != 0 || t.kind == ExpKind::sine) {
            continue;
        }
        auto next = sum.add(t.coefficient);
        if (!next) {
            return next;
        }
        sum = std::move(*next);
    }
    return sum;
}

auto evaluate_form(const ExponentialForm& f, double t) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out(f.rows * f.cols, 0.0);
    for (const ExponentialTerm& term : f.terms) {
        const double beta = to_real(term.beta);
        const double w = std::sqrt(std::abs(beta));
        double s = std::pow(t, static_cast<double>(term.power)) * std::exp(to_real(term.alpha) * t);
        if (term.kind == ExpKind::cosine) {
            s *= beta < 0 ? std::cos(w * t) : std::cosh(w * t);
        } else if (term.kind == ExpKind::sine) {
            s *= (beta < 0 ? std::sin(w * t) : std::sinh(w * t)) / w;
        }
        auto slot = out.begin();
        for (std::size_t i = 0; i < f.rows; ++i) {
            for (std::size_t j = 0; j < f.cols; ++j, ++slot) {
                *slot += s * to_real(term.coefficient.at(i, j));
            }
        }
    }
    if (!std::ranges::all_of(out, [](double v) { return std::isfinite(v); })) {
        return make_error<Out>(MathError::overflow);
    }
    return out;
}

auto form_to_expr(const ExponentialForm& f, const std::string& t)
    -> Result<std::vector<std::vector<Expr>>> {
    using Out = std::vector<std::vector<Expr>>;
    const Expr var = Expr::symbol(t);
    std::vector<std::vector<Expr>> entries(f.rows * f.cols);
    for (const ExponentialTerm& term : f.terms) {
        auto alpha = rational_expr(term.alpha);
        auto beta = rational_expr(term.beta);
        auto half = Expr::rational(1, 2);
        if (!alpha || !beta || !half) {
            return make_error<Out>(MathError::overflow);
        }
        std::vector<Expr> factors;
        if (term.power > 0) {
            factors.push_back(Expr::power(var, Expr::integer(static_cast<std::int64_t>(term.power))));
        }
        if (!term.alpha.is_zero()) {
            factors.push_back(Expr::apply("exp", {Expr::product({*alpha, var})}));
        }
        if (term.kind != ExpKind::plain) {
            const bool circular = term.beta.numerator() < 0;
            auto magnitude = circular ? term.beta.negate() : Result<Rational>{term.beta};
            if (!magnitude) {
                return make_error<Out>(magnitude.error());
            }
            auto m = rational_expr(*magnitude);
            if (!m) {
                return make_error<Out>(m.error());
            }
            const Expr w = Expr::power(*m, *half);
            const Expr angle = Expr::product({w, var});
            if (term.kind == ExpKind::cosine) {
                factors.push_back(Expr::apply(circular ? "cos" : "cosh", {angle}));
            } else {
                factors.push_back(Expr::apply(circular ? "sin" : "sinh", {angle}));
                factors.push_back(Expr::power(w, Expr::integer(-1)));
            }
        }
        const Expr scalar = factors.empty() ? Expr::integer(1) : Expr::product(std::move(factors));
        if (auto r = scatter(entries, term.coefficient, scalar); !r) {
            return make_error<Out>(r.error());
        }
    }
    return simplified_rows(entries, f.cols);
}

auto primary_matrix_function(const Matrix& a, const SymbolicDerivatives& f)
    -> Result<std::vector<std::vector<Expr>>> {
    using Out = std::vector<std::vector<Expr>>;
    if (!f) {
        return make_error<Out>(MathError::domain_error);
    }
    auto parts = spectral_decomposition(a);
    if (!parts) {
        return make_error<Out>(parts.error());
    }
    std::vector<std::vector<Expr>> entries(a.rows() * a.cols());
    for (const SpectralComponent& c : *parts) {
        auto powers = nilpotent_powers(c);
        auto alpha = rational_expr(c.alpha);
        auto beta = rational_expr(c.beta);
        auto half = Expr::rational(1, 2);
        auto minus_half = Expr::rational(-1, 2);
        if (!powers || !alpha || !beta || !half || !minus_half) {
            return make_error<Out>(!powers ? powers.error() : MathError::overflow);
        }
        if (c.quadratic && c.beta.numerator() < 0) {
            return make_error<Out>(MathError::not_implemented);
        }
        const Expr root = Expr::power(*beta, *half);
        for (std::size_t j = 0; j < powers->size(); ++j) {
            const Matrix& m = powers->at(j);
            if (!c.quadratic) {
                auto value = f(j, *alpha);
                if (!value) {
                    return make_error<Out>(value.error());
                }
                if (auto r = scatter(entries, m, *value); !r) {
                    return make_error<Out>(r.error());
                }
                continue;
            }
            // f(alpha + J) with J^2 = beta: the even and odd parts in sqrt(beta).
            auto plus = f(j, Expr::sum({*alpha, root}));
            auto minus = f(j, Expr::sum({*alpha, Expr::product({Expr::integer(-1), root})}));
            auto jm = c.rotation.multiply(m);
            if (!plus || !minus || !jm) {
                return make_error<Out>(!plus ? plus.error()
                                             : (!minus ? minus.error() : jm.error()));
            }
            const Expr even = Expr::product({*half, Expr::sum({*plus, *minus})});
            const Expr odd = Expr::product(
                {*half, Expr::power(*beta, *minus_half),
                 Expr::sum({*plus, Expr::product({Expr::integer(-1), *minus})})});
            auto r = scatter(entries, m, even);
            if (r) {
                r = scatter(entries, *jm, odd);
            }
            if (!r) {
                return make_error<Out>(r.error());
            }
        }
    }
    return simplified_rows(entries, a.cols());
}

auto bch_series(std::size_t max_degree) -> Result<std::vector<std::vector<LieTerm>>> {
    using Out = std::vector<std::vector<LieTerm>>;
    if (max_degree == 0 || max_degree > kMaxBchDegree) {
        return make_error<Out>(MathError::domain_error);
    }
    // W = e^X e^Y - 1.
    Series w;
    for (std::size_t i = 0; i <= max_degree; ++i) {
        for (std::size_t j = 0; i + j <= max_degree; ++j) {
            if (i + j > 0) {
                w.emplace(std::string(i, 'X') + std::string(j, 'Y'), choose(i + j, i));
            }
        }
    }
    // Z = log(1 + W), times the least common multiple of 1 .. kMaxBchDegree.
    constexpr std::int64_t kScale = 2520;
    Series z;
    Series power = w;
    for (std::size_t k = 1; k <= max_degree; ++k) {
        const std::int64_t c = (k % 2 == 1 ? kScale : -kScale) / static_cast<std::int64_t>(k);
        for (const auto& [word, x] : power) {
            z[word] += x * c;
        }
        if (k < max_degree) {
            power = series_product(power, w, max_degree);
        }
    }
    // Dynkin: a Lie element of degree d is 1/d times the bracketing of its words.
    std::vector<std::map<std::string, std::int64_t>> lie(max_degree);
    for (const auto& [word, x] : z) {
        std::string key = word;
        std::int64_t c = x;
        if (key.size() >= 2) {
            auto last = key.back();
            auto before = key.at(key.size() - 2);
            if (last == before) {
                continue;
            }
            if (before == 'Y') {
                key.replace(key.size() - 2, 2, "XY");
                c = -c;
            }
        }
        lie.at(word.size() - 1)[key] += c;
    }
    Out out;
    std::int64_t factorial = 1;
    for (std::size_t d = 1; d <= max_degree; ++d) {
        factorial *= static_cast<std::int64_t>(d);
        std::vector<LieTerm> terms;
        for (const auto& [word, c] : lie.at(d - 1)) {
            if (c == 0) {
                continue;
            }
            auto q = BigRational::make(
                BigInt::from_i64(c),
                BigInt::from_i64(kScale * factorial * static_cast<std::int64_t>(d)));
            if (!q) {
                return make_error<Out>(q.error());
            }
            terms.push_back({.word = word, .coefficient = std::move(*q)});
        }
        out.push_back(std::move(terms));
    }
    return out;
}

auto bch_matrices(const Matrix& x, const Matrix& y, std::size_t max_degree)
    -> Result<std::vector<Matrix>> {
    using Out = std::vector<Matrix>;
    if (!x.is_square() || !y.is_square() || x.rows() != y.rows() || x.rows() == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    auto series = bch_series(max_degree);
    if (!series) {
        return make_error<Out>(series.error());
    }
    // Words share suffixes, whose brackets are computed once.
    std::map<std::string, Matrix> memo{{"X", x}, {"Y", y}};
    const auto value = [&](const std::string& word) -> Result<Matrix> {
        for (std::size_t length = 2; length <= word.size(); ++length) {
            const std::string suffix = word.substr(word.size() - length);
            if (memo.contains(suffix)) {
                continue;
            }
            auto next = bracket(suffix.front() == 'X' ? x : y, memo.at(suffix.substr(1)));
            if (!next) {
                return next;
            }
            memo.emplace(suffix, std::move(*next));
        }
        return memo.at(word);
    };
    Out out;
    for (const auto& degree : *series) {
        Matrix sum = Matrix::zero(x.rows(), x.rows());
        for (const LieTerm& term : degree) {
            auto c = BigRationalPoly::constant(term.coefficient).to_ratpoly();
            auto m = value(term.word);
            if (!c || !m) {
                return make_error<Out>(!c ? c.error() : m.error());
            }
            auto next = m->scale(c->coefficient(0)).and_then(
                [&](const Matrix& s) { return sum.add(s); });
            if (!next) {
                return make_error<Out>(next.error());
            }
            sum = std::move(*next);
        }
        out.push_back(std::move(sum));
    }
    return out;
}

}  // namespace nimblecas
