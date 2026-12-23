// Exact models, exact root counts and symbolic stability tables for nimblecas.linear_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;

namespace nimblecas::lti {

namespace {

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

using Element = std::function<BigRational(std::size_t, std::size_t)>;

auto build(std::size_t rows, std::size_t cols, const Element& f) -> BigMatrix {
    if (rows == 0 || cols == 0) {
        return BigMatrix::zero(rows, cols);
    }
    std::vector<std::vector<BigRational>> out(rows, std::vector<BigRational>(cols));
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out.at(i).at(j) = f(i, j);
        }
    }
    return BigMatrix::from_rows(std::move(out)).value();
}

auto shaped(const ExactStateSpace& s) -> bool {
    const std::size_t n = s.a.rows();
    return s.a.cols() == n && s.b.rows() == n && s.c.cols() == n && s.d.rows() == s.c.rows() &&
           s.d.cols() == s.b.cols() && s.dt.sign() >= 0;
}

auto times(const BigMatrix& a, const BigMatrix& b) -> BigMatrix { return a.multiply(b).value(); }

auto valid(const ExactTransfer& g) -> bool { return !g.den.is_zero() && g.dt.sign() >= 0; }

auto checked(BigRationalPoly num, BigRationalPoly den, const BigRational& dt)
    -> Result<ExactTransfer> {
    if (den.is_zero()) {
        return fail<ExactTransfer>();
    }
    return ExactTransfer{.num = std::move(num), .den = std::move(den), .dt = dt};
}

// The columns of the Krylov matrix [b, a b, ..., a^(n-1) b].
auto krylov(const BigMatrix& a, const BigMatrix& b) -> std::vector<BigMatrix> {
    std::vector<BigMatrix> out;
    auto power = b;
    for (std::size_t k = 0; k < a.rows(); ++k) {
        for (std::size_t j = 0; j < b.cols(); ++j) {
            out.push_back(build(a.rows(), 1, [&](std::size_t i, std::size_t) { return power.at(i, j); }));
        }
        power = times(a, power);
    }
    return out;
}

// A largest independent set of the columns.
auto basis_of(const std::vector<BigMatrix>& columns, std::size_t rows) -> BigMatrix {
    std::vector<BigMatrix> kept;
    const auto joined = [&] {
        return build(rows, kept.size(),
                     [&](std::size_t i, std::size_t j) { return kept.at(j).at(i, 0); });
    };
    for (const auto& c : columns) {
        kept.push_back(c);
        if (joined().rank() != static_cast<std::int64_t>(kept.size())) {
            kept.pop_back();
        }
        if (kept.size() == rows) {
            break;
        }
    }
    return joined();
}

// Restricts the system to the reachable subspace.
auto reachable_part(const ExactStateSpace& s) -> Result<ExactStateSpace> {
    const auto v = basis_of(krylov(s.a, s.b), s.a.rows());
    const std::size_t r = v.cols();
    if (r == s.a.rows()) {
        return s;
    }
    auto out = s;
    if (r == 0) {
        out.a = BigMatrix::zero(0, 0);
        out.b = BigMatrix::zero(0, s.b.cols());
        out.c = BigMatrix::zero(s.c.rows(), 0);
        return out;
    }
    // v x = y has an exact solution here, so the normal equations give it.
    const auto vt = v.transpose().value();
    const auto gram = times(vt, v);
    const auto a = gram.solve(times(vt, times(s.a, v)));
    const auto b = gram.solve(times(vt, s.b));
    if (!a || !b) {
        return fail<ExactStateSpace>(a ? b.error() : a.error());
    }
    out.a = *a;
    out.b = *b;
    out.c = times(s.c, v);
    return out;
}

auto dual(const ExactStateSpace& s) -> ExactStateSpace {
    return {.a = s.a.transpose().value(), .b = s.c.transpose().value(),
            .c = s.b.transpose().value(), .d = s.d.transpose().value(), .dt = s.dt};
}

// --- Root counting ------------------------------------------------------------

auto sign_at_end(const BigRationalPoly& p, bool negative) -> int {
    const int s = p.leading_coefficient().sign();
    return negative && p.degree() % 2 != 0 ? -s : s;
}

auto changes(const std::vector<int>& signs) -> int {
    int count = 0;
    int last = 0;
    for (const int s : signs) {
        if (s != 0) {
            count += last != 0 && s != last ? 1 : 0;
            last = s;
        }
    }
    return count;
}

auto sturm(BigRationalPoly first, BigRationalPoly second) -> std::vector<BigRationalPoly> {
    std::vector<BigRationalPoly> chain{std::move(first)};
    while (!second.is_zero()) {
        chain.push_back(std::move(second));
        const auto& a = chain.at(chain.size() - 2);
        second = a.divide(chain.back()).value().remainder.negate();
    }
    return chain;
}

// The Cauchy index of second / first over the whole line, deg second < deg first.
auto cauchy_index(const BigRationalPoly& first, const BigRationalPoly& second) -> int {
    std::vector<int> low;
    std::vector<int> high;
    for (const auto& p : sturm(first, second)) {
        low.push_back(sign_at_end(p, true));
        high.push_back(sign_at_end(p, false));
    }
    return changes(low) - changes(high);
}

// Distinct roots of p below 0; p(0) != 0.
auto negative_roots(const BigRationalPoly& p) -> int {
    std::vector<int> low;
    std::vector<int> at_zero;
    for (const auto& q : sturm(p, p.derivative())) {
        low.push_back(sign_at_end(q, true));
        at_zero.push_back(q.coefficient(0).sign());
    }
    return changes(low) - changes(at_zero);
}

// Coefficients (1 + w)^k (1 - w)^(n - k).
auto mobius_term(std::size_t n, std::size_t k) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> term{1};
    for (std::size_t f = 0; f < n; ++f) {
        const std::int64_t c = f < k ? 1 : -1;
        term.push_back(0);
        for (std::size_t i = term.size() - 1; i > 0; --i) {
            term.at(i) += c * term.at(i - 1);
        }
    }
    return term;
}

// --- Symbolic ----------------------------------------------------------------

auto tidy(const Expr& e) -> Expr {
    auto out = e;
    if (const auto s = simplify(out)) {
        out = *s;
    }
    if (const auto x = expand(out); x && x->size() < 400) {
        if (const auto s = simplify(*x)) {
            out = *s;
        }
    }
    return out;
}

auto is_zero_expr(const Expr& e) -> bool { return e == Expr::integer(0); }

}  // namespace

auto to_double(const ExactStateSpace& s) -> Result<StateSpace> {
    if (!shaped(s)) {
        return fail<StateSpace>();
    }
    const auto convert = [](const BigMatrix& m) {
        auto out = zeros(m.rows(), m.cols());
        for (std::size_t i = 0; i < m.rows(); ++i) {
            for (std::size_t j = 0; j < m.cols(); ++j) {
                out.ref(i, j) = m.at(i, j).to_double();
            }
        }
        return out;
    };
    auto out = make_state_space(convert(s.a), convert(s.b), convert(s.c), convert(s.d),
                                s.dt.to_double());
    return out ? out : fail<StateSpace>(MathError::overflow);
}

auto to_double(const ExactTransfer& g) -> Result<TransferFunction> {
    const auto convert = [](const BigRationalPoly& p) {
        Poly out;
        for (const auto& c : p.coefficients()) {
            out.push_back(c.to_double());
        }
        return out;
    };
    if (!valid(g)) {
        return fail<TransferFunction>();
    }
    auto out = make_transfer(convert(g.num), convert(g.den), g.dt.to_double());
    return out ? out : fail<TransferFunction>(MathError::overflow);
}

auto reduce(const ExactTransfer& g) -> Result<ExactTransfer> {
    if (!valid(g)) {
        return fail<ExactTransfer>();
    }
    const auto common = g.num.gcd(g.den);
    if (!common) {
        return fail<ExactTransfer>(common.error());
    }
    const auto num = g.num.divide(*common);
    const auto den = g.den.divide(*common);
    if (!num || !den) {
        return fail<ExactTransfer>(num ? den.error() : num.error());
    }
    const auto scale = den->quotient.leading_coefficient().reciprocal();
    if (!scale) {
        return fail<ExactTransfer>(scale.error());
    }
    return checked(num->quotient.scale(*scale), den->quotient.scale(*scale), g.dt);
}

auto series(const ExactTransfer& first, const ExactTransfer& second) -> Result<ExactTransfer> {
    if (!valid(first) || !valid(second) || !(first.dt == second.dt)) {
        return fail<ExactTransfer>();
    }
    return checked(first.num.multiply(second.num), first.den.multiply(second.den), first.dt);
}

auto parallel(const ExactTransfer& left, const ExactTransfer& right) -> Result<ExactTransfer> {
    if (!valid(left) || !valid(right) || !(left.dt == right.dt)) {
        return fail<ExactTransfer>();
    }
    return checked(left.num.multiply(right.den).add(right.num.multiply(left.den)),
                   left.den.multiply(right.den), left.dt);
}

auto feedback(const ExactTransfer& forward, const ExactTransfer& back, int sign)
    -> Result<ExactTransfer> {
    if (!valid(forward) || !valid(back) || !(forward.dt == back.dt) || (sign != 1 && sign != -1)) {
        return fail<ExactTransfer>();
    }
    const auto loop = forward.num.multiply(back.num);
    const auto open = forward.den.multiply(back.den);
    return checked(forward.num.multiply(back.den),
                   sign < 0 ? open.add(loop) : open.subtract(loop), forward.dt);
}

auto to_state_space(const ExactTransfer& g) -> Result<ExactStateSpace> {
    if (!valid(g) || g.num.degree() > g.den.degree()) {
        return fail<ExactStateSpace>();
    }
    const auto n = static_cast<std::size_t>(g.den.degree());
    const auto inverse = g.den.leading_coefficient().reciprocal();
    if (!inverse) {
        return fail<ExactStateSpace>(inverse.error());
    }
    const auto den = g.den.scale(*inverse);
    const auto num = g.num.scale(*inverse);
    const auto d = num.coefficient(n);
    const auto one = BigRational::from_int(1);
    return ExactStateSpace{
        .a = build(n, n,
                   [&](std::size_t i, std::size_t j) {
                       return i == 0       ? den.coefficient(n - 1 - j).negate()
                              : i == j + 1 ? one
                                           : BigRational{};
                   }),
        .b = build(n, 1, [&](std::size_t i, std::size_t) { return i == 0 ? one : BigRational{}; }),
        .c = build(1, n,
                   [&](std::size_t, std::size_t j) {
                       return num.coefficient(n - 1 - j).subtract(d.multiply(den.coefficient(n - 1 - j)));
                   }),
        .d = build(1, 1, [&](std::size_t, std::size_t) { return d; }),
        .dt = g.dt};
}

// Faddeev-LeVerrier.
auto to_transfer(const ExactStateSpace& s, std::size_t output, std::size_t input)
    -> Result<ExactTransfer> {
    if (!shaped(s) || output >= s.c.rows() || input >= s.b.cols()) {
        return fail<ExactTransfer>();
    }
    const std::size_t n = s.a.rows();
    std::vector<BigRational> den(n + 1);
    std::vector<BigRational> num(n + 1);
    den.at(n) = BigRational::from_int(1);
    auto v = build(n, 1, [&](std::size_t i, std::size_t) { return s.b.at(i, input); });
    const auto column = v;
    auto m = BigMatrix::identity(n);
    for (std::size_t k = 1; k <= n; ++k) {
        // v = M_k b and num gets c M_k b at the power n - k.
        BigRational value;
        for (std::size_t j = 0; j < n; ++j) {
            value = value.add(s.c.at(output, j).multiply(v.at(j, 0)));
        }
        num.at(n - k) = value;
        const auto am = times(s.a, m);
        BigRational trace;
        for (std::size_t i = 0; i < n; ++i) {
            trace = trace.add(am.at(i, i));
        }
        const auto c = trace.negate().divide(BigRational::from_int(static_cast<std::int64_t>(k)));
        den.at(n - k) = c.value();
        m = build(n, n, [&](std::size_t i, std::size_t j) {
            return i == j ? am.at(i, j).add(den.at(n - k)) : am.at(i, j);
        });
        v = times(m, column);
    }
    const auto d = s.d.at(output, input);
    for (std::size_t k = 0; k <= n; ++k) {
        num.at(k) = num.at(k).add(d.multiply(den.at(k)));
    }
    return checked(BigRationalPoly::from_coeffs(std::move(num)),
                   BigRationalPoly::from_coeffs(std::move(den)), s.dt);
}

auto controllability_rank(const ExactStateSpace& s) -> Result<std::size_t> {
    if (!shaped(s)) {
        return fail<std::size_t>();
    }
    return basis_of(krylov(s.a, s.b), s.a.rows()).cols();
}

auto observability_rank(const ExactStateSpace& s) -> Result<std::size_t> {
    if (!shaped(s)) {
        return fail<std::size_t>();
    }
    return controllability_rank(dual(s));
}

auto minimal_realization(const ExactStateSpace& s) -> Result<ExactStateSpace> {
    if (!shaped(s)) {
        return fail<ExactStateSpace>();
    }
    const auto first = reachable_part(s);
    if (!first) {
        return first;
    }
    const auto second = reachable_part(dual(*first));
    return second ? Result<ExactStateSpace>{dual(*second)} : second;
}

auto root_distribution(const BigRationalPoly& given) -> Result<RootDistribution> {
    if (given.is_zero()) {
        return fail<RootDistribution>();
    }
    const auto all = given.coefficients();
    const auto first = std::ranges::find_if(all, [](const BigRational& c) { return !c.is_zero(); });
    const auto at_origin = static_cast<std::size_t>(first - all.begin());
    const auto p = BigRationalPoly::from_coeffs({first, all.end()});
    // h holds the roots that occur together with their negatives; the rest of p has none, so no
    // root of it is on the imaginary axis.
    std::vector<BigRational> flipped(p.coefficients().begin(), p.coefficients().end());
    for (std::size_t k = 1; k < flipped.size(); k += 2) {
        flipped.at(k) = flipped.at(k).negate();
    }
    const auto h = p.gcd(BigRationalPoly::from_coeffs(std::move(flipped)));
    if (!h) {
        return fail<RootDistribution>(h.error());
    }
    const auto quotient = p.divide(*h);
    if (!quotient) {
        return fail<RootDistribution>(quotient.error());
    }
    const auto& q = quotient->quotient;
    RootDistribution out{.marginal = at_origin};
    // q(i w) = real(w) + i imaginary(w).
    const auto n = static_cast<std::size_t>(q.degree());
    std::vector<BigRational> real(n + 1);
    std::vector<BigRational> imaginary(n + 1);
    for (std::size_t k = 0; k <= n; ++k) {
        const auto c = k % 4 < 2 ? q.coefficient(k) : q.coefficient(k).negate();
        (k % 2 == 0 ? real : imaginary).at(k) = c;
    }
    const auto r = BigRationalPoly::from_coeffs(std::move(real));
    const auto i = BigRationalPoly::from_coeffs(std::move(imaginary));
    const int left_minus_right = n == 0       ? 0
                                 : n % 2 == 0 ? -cauchy_index(r, i)
                                              : cauchy_index(i, r);
    out.stable = static_cast<std::size_t>((static_cast<int>(n) + left_minus_right) / 2);
    out.unstable = n - out.stable;
    // h(s) = e(s^2): a negative root of e is a pair on the axis, any other a pair split by it.
    std::vector<BigRational> even;
    for (std::size_t k = 0; k < h->coefficients().size(); k += 2) {
        even.push_back(h->coefficient(k));
    }
    auto e = BigRationalPoly::from_coeffs(std::move(even));
    const auto pairs = static_cast<std::size_t>(e.degree());
    std::size_t on_axis = 0;
    while (e.degree() > 0) {
        on_axis += static_cast<std::size_t>(negative_roots(e));
        const auto repeated = e.gcd(e.derivative());
        if (!repeated) {
            return fail<RootDistribution>(repeated.error());
        }
        e = *repeated;
    }
    out.marginal += 2 * on_axis;
    out.stable += pairs - on_axis;
    out.unstable += pairs - on_axis;
    return out;
}

auto unit_circle_distribution(const BigRationalPoly& p) -> Result<RootDistribution> {
    if (p.is_zero() || p.degree() > 60) {
        return fail<RootDistribution>(p.is_zero() ? MathError::domain_error
                                                  : MathError::not_implemented);
    }
    const auto n = static_cast<std::size_t>(p.degree());
    std::vector<BigRational> q(n + 1);
    for (std::size_t k = 0; k <= n; ++k) {
        const auto term = mobius_term(n, k);
        for (std::size_t j = 0; j <= n; ++j) {
            q.at(j) = q.at(j).add(p.coefficient(k).multiply(BigRational::from_int(term.at(j))));
        }
    }
    const auto mapped = BigRationalPoly::from_coeffs(std::move(q));
    auto out = root_distribution(mapped);
    if (out) {
        out->marginal += n - static_cast<std::size_t>(mapped.degree());  // the roots at z = -1
    }
    return out;
}

auto routh_table(std::span<const Expr> coefficients) -> Result<RouthTable> {
    std::vector<Expr> c;
    for (const Expr& e : coefficients) {
        c.push_back(tidy(e));
    }
    while (!c.empty() && is_zero_expr(c.back())) {
        c.pop_back();
    }
    if (c.empty()) {
        return fail<RouthTable>();
    }
    if (c.size() > 21) {
        return fail<RouthTable>(MathError::not_implemented);
    }
    const std::size_t n = c.size() - 1;
    RouthTable out;
    out.rows.assign(n + 1, std::vector<Expr>(n / 2 + 1, Expr::integer(0)));
    for (std::size_t k = 0; k <= n; ++k) {
        out.rows.at(k % 2).at(k / 2) = c.at(n - k);
    }
    for (std::size_t row = 0; row <= n; ++row) {
        if (row >= 2) {
            const auto& above = out.rows.at(row - 1);
            const auto& further = out.rows.at(row - 2);
            const auto pivot = above.front();
            const auto inverse = Expr::power(pivot, Expr::integer(-1));
            for (std::size_t j = 0; j + 1 < above.size(); ++j) {
                const auto cross = Expr::product({Expr::integer(-1), further.front(), above.at(j + 1)});
                const auto value = Expr::sum({further.at(j + 1), Expr::product({cross, inverse})});
                out.rows.at(row).at(j) = tidy(value);
                if (out.rows.at(row).at(j).size() > 100000) {
                    return fail<RouthTable>(MathError::overflow);
                }
            }
        }
        if (is_zero_expr(out.rows.at(row).front())) {
            return fail<RouthTable>(MathError::undefined_value);
        }
        out.first_column.push_back(out.rows.at(row).front());
    }
    return out;
}

auto jury_table(std::span<const Expr> coefficients) -> Result<RouthTable> {
    if (coefficients.empty() || coefficients.size() > 21) {
        return fail<RouthTable>(coefficients.empty() ? MathError::domain_error
                                                     : MathError::not_implemented);
    }
    const std::size_t n = coefficients.size() - 1;
    std::vector<std::vector<Expr>> terms(n + 1);
    for (std::size_t k = 0; k <= n; ++k) {
        const auto term = mobius_term(n, k);
        for (std::size_t j = 0; j <= n; ++j) {
            terms.at(j).push_back(Expr::product({Expr::integer(term.at(j)), coefficients[k]}));
        }
    }
    std::vector<Expr> mapped;
    for (auto& t : terms) {
        mapped.push_back(tidy(Expr::sum(std::move(t))));
    }
    if (is_zero_expr(mapped.back())) {
        return fail<RouthTable>(MathError::undefined_value);  // a root at z = -1
    }
    return routh_table(mapped);
}

}  // namespace nimblecas::lti
