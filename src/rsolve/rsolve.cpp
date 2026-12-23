// @author Olumuyiwa Oluwasanmi

module nimblecas.rsolve;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigfactor;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

constexpr std::int64_t max_index = 100000;
constexpr std::size_t max_total_order = 24;
constexpr std::int64_t max_shift = 200;
constexpr std::int64_t max_degree = 200;

[[nodiscard]] auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

[[nodiscard]] auto lcm(const BigInt& a, const BigInt& b) -> BigInt {
    return a.divide(BigInt::gcd(a, b)).value_or(a).multiply(b).abs();
}

[[nodiscard]] auto common_denominator(std::span<const BigRational> values) -> BigInt {
    auto d = BigInt::from_i64(1);
    for (const auto& v : values) {
        d = lcm(d, v.denominator());
    }
    return d;
}

// v * scale, known to be an integer.
[[nodiscard]] auto scaled(const BigRational& v, const BigInt& scale) -> BigInt {
    return v.numerator().multiply(scale.divide(v.denominator()).value_or(BigInt{}));
}

[[nodiscard]] auto to_i64(const BigInt& v) -> std::optional<std::int64_t> {
    static const auto low = BigInt::from_i64(std::numeric_limits<std::int64_t>::min());
    static const auto high = BigInt::from_i64(std::numeric_limits<std::int64_t>::max());
    if (v < low || high < v) {
        return std::nullopt;
    }
    std::uint64_t magnitude = 0;
    for (const char digit : v.to_string()) {
        if (digit != '-') {
            magnitude = magnitude * 10U + static_cast<std::uint64_t>(digit - '0');
        }
    }
    return static_cast<std::int64_t>(v.is_negative() ? 0U - magnitude : magnitude);
}

[[nodiscard]] auto to_exponent(const BigRational& v, std::int64_t bound)
    -> std::optional<std::int64_t> {
    if (!v.is_integer()) {
        return std::nullopt;
    }
    const auto i = to_i64(v.numerator());
    return i && *i >= 0 && *i <= bound ? i : std::nullopt;
}

[[nodiscard]] auto forcing_at(std::span<const ForcingTerm> forcing, std::int64_t n)
    -> Result<BigRational> {
    BigRational total;
    for (const auto& term : forcing) {
        const auto value = term.polynomial.evaluate(integer(n));
        const auto power = term.base.pow(n);
        if (!value || !power) {
            return make_error<BigRational>(MathError::domain_error);
        }
        total = total.add(value->multiply(*power));
    }
    return total;
}

[[nodiscard]] auto well_formed(const LinearRecurrence& r) -> bool {
    return !r.coefficients.empty() && r.coefficients.size() == r.initial.size();
}

// x^k - c_0 x^(k-1) - ... - c_(k-1).
[[nodiscard]] auto characteristic(std::span<const BigRational> c) -> BigRationalPoly {
    std::vector<BigRational> low;
    low.reserve(c.size() + 1);
    for (const auto& v : c | std::views::reverse) {
        low.push_back(v.negate());
    }
    low.push_back(integer(1));
    return BigRationalPoly::from_coeffs(std::move(low));
}

// The homogeneous recurrence that the whole sequence satisfies: the characteristic polynomial
// times (x - base)^(degree + 1) for each forcing term. A zero base contributes nothing, because
// its term vanishes for every n >= 1.
struct Homogeneous {
    BigRationalPoly characteristic;
    std::vector<BigRational> initial;  // as many terms as the degree
};

[[nodiscard]] auto augment(const LinearRecurrence& r) -> Result<Homogeneous> {
    if (!well_formed(r)) {
        return make_error<Homogeneous>(MathError::domain_error);
    }
    std::size_t total = r.coefficients.size();
    for (const auto& term : r.forcing) {
        if (!term.polynomial.is_zero() && !term.base.is_zero()) {
            total += term.polynomial.coefficients().size();
        }
        if (total > max_total_order) {
            break;
        }
    }
    if (total > max_total_order) {
        return make_error<Homogeneous>(MathError::not_implemented);
    }
    auto chi = characteristic(r.coefficients);
    for (const auto& term : r.forcing) {
        if (term.polynomial.is_zero() || term.base.is_zero()) {
            continue;
        }
        const auto factor = BigRationalPoly::from_coeffs({term.base.negate(), integer(1)});
        for (std::size_t i = 0; i < term.polynomial.coefficients().size(); ++i) {
            chi = chi.multiply(factor);
        }
    }
    auto terms = linear_iterate(r, static_cast<std::int64_t>(total));
    if (!terms) {
        return make_error<Homogeneous>(terms.error());
    }
    return Homogeneous{std::move(chi), std::move(*terms)};
}

using IntPoly = std::vector<BigInt>;

// p * q modulo the monic x^k - w[0] - w[1] x - ... (w has k entries, low order first).
[[nodiscard]] auto multiply_mod(const IntPoly& p, const IntPoly& q, const IntPoly& w) -> IntPoly {
    const auto k = w.size();
    IntPoly product(p.size() + q.size() - 1);
    auto row = product.begin();
    for (const auto& a : p) {
        auto out = row;
        for (const auto& b : q) {
            *out = out->add(a.multiply(b));
            ++out;
        }
        ++row;
    }
    while (product.size() > k) {
        const auto top = std::move(product.back());
        product.pop_back();
        auto out = product.end() - static_cast<std::ptrdiff_t>(k);
        for (const auto& weight : w) {
            *out = out->add(top.multiply(weight));
            ++out;
        }
    }
    product.resize(k);
    return product;
}

// a_n of a homogeneous recurrence: with D the common denominator of the recurrence weights,
// b_n = E D^n a_n satisfies an integer recurrence, so no gcd is needed until the end.
[[nodiscard]] auto homogeneous_term(const Homogeneous& h, std::int64_t n) -> Result<BigRational> {
    const auto k = h.initial.size();
    if (n < static_cast<std::int64_t>(k)) {
        auto it = h.initial.begin();
        std::advance(it, n);
        return *it;
    }
    const auto coefficients = h.characteristic.coefficients();
    const auto d = common_denominator(coefficients);
    IntPoly weights;
    auto power = BigInt::from_i64(1);
    for (const auto& c : coefficients | std::views::reverse | std::views::drop(1)) {
        power = power.multiply(d);
        weights.push_back(scaled(c.negate(), d).multiply(power.divide(d).value_or(BigInt{})));
    }
    std::ranges::reverse(weights);

    IntPoly result(k);
    result.front() = BigInt::from_i64(1);
    IntPoly base(k);
    if (k == 1) {
        base.front() = weights.front();
    } else {
        *std::next(base.begin()) = BigInt::from_i64(1);
    }
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            result = multiply_mod(result, base, weights);
        }
        if (e > 1) {
            base = multiply_mod(base, base, weights);
        }
    }

    const auto e = common_denominator(h.initial);
    BigInt total;
    auto scale = BigInt::from_i64(1);
    auto r = result.begin();
    for (const auto& a : h.initial) {
        total = total.add(r->multiply(scaled(a, e).multiply(scale)));
        scale = scale.multiply(d);
        ++r;
    }
    return BigRational::make(std::move(total), e.multiply(d.pow(static_cast<std::uint64_t>(n))));
}

// ---- Q(sqrt d) -----------------------------------------------------------------------------

struct Surd {
    BigRational x;
    BigRational y;  // x + y sqrt(d)
};

[[nodiscard]] auto times(const Surd& a, const Surd& b, const BigRational& d) -> Surd {
    return {a.x.multiply(b.x).add(a.y.multiply(b.y).multiply(d)),
            a.x.multiply(b.y).add(a.y.multiply(b.x))};
}

// (u + v sqrt d)^n with the denominator of u and v taken out, so no gcd in the loop.
[[nodiscard]] auto surd_power(const BigRational& u, const BigRational& v, const BigRational& d,
                              std::int64_t n) -> Surd {
    const auto scale = lcm(u.denominator(), v.denominator());
    const auto radicand = d.numerator();
    auto bx = scaled(u, scale);
    auto by = scaled(v, scale);
    auto rx = BigInt::from_i64(1);
    BigInt ry;
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            auto x = rx.multiply(bx).add(ry.multiply(by).multiply(radicand));
            ry = rx.multiply(by).add(ry.multiply(bx));
            rx = std::move(x);
        }
        if (e > 1) {
            auto x = bx.multiply(bx).add(by.multiply(by).multiply(radicand));
            by = bx.multiply(by).multiply(BigInt::from_i64(2));
            bx = std::move(x);
        }
    }
    const auto den = scale.pow(static_cast<std::uint64_t>(n));
    return {BigRational::make(std::move(rx), den).value_or(BigRational{}),
            BigRational::make(std::move(ry), den).value_or(BigRational{})};
}

// Solve the square system rows * x = right-hand side (last entry of each row). nullopt when
// there is no solution; free unknowns are set to zero.
using Rows = std::vector<std::vector<BigRational>>;

[[nodiscard]] auto solve_rows(Rows rows, std::size_t unknowns)
    -> std::optional<std::vector<BigRational>> {
    std::vector<std::size_t> pivots;
    auto next = rows.begin();
    for (std::size_t column = 0; column < unknowns && next != rows.end(); ++column) {
        const auto pivot = std::find_if(next, rows.end(), [column](const auto& row) {
            return !row[column].is_zero();
        });
        if (pivot == rows.end()) {
            continue;
        }
        std::iter_swap(next, pivot);
        const auto inverse = (*next)[column].reciprocal().value_or(BigRational{});
        for (auto& v : *next) {
            v = v.multiply(inverse);
        }
        for (auto row = rows.begin(); row != rows.end(); ++row) {
            if (row == next || (*row)[column].is_zero()) {
                continue;
            }
            const auto factor = (*row)[column];
            std::ranges::transform(*row, *next, row->begin(),
                                   [&factor](const BigRational& a, const BigRational& b) {
                                       return a.subtract(factor.multiply(b));
                                   });
        }
        pivots.push_back(column);
        ++next;
    }
    if (std::any_of(next, rows.end(), [](const auto& row) { return !row.back().is_zero(); })) {
        return std::nullopt;
    }
    std::vector<BigRational> solution(unknowns);
    auto row = rows.begin();
    for (const auto column : pivots) {
        solution[column] = row->back();
        ++row;
    }
    return solution;
}

// The largest s with s*s dividing n that trial division up to 100000 finds.
[[nodiscard]] auto square_part(BigInt n) -> BigInt {
    auto s = BigInt::from_i64(1);
    for (std::int64_t p = 2; p <= 100000; ++p) {
        const auto prime_square = BigInt::from_i64(p * p);
        if (n.abs() < prime_square) {
            break;
        }
        while (true) {
            const auto qr = n.divmod(prime_square);
            if (!qr || !qr->second.is_zero()) {
                break;
            }
            n = qr->first;
            s = s.multiply(BigInt::from_i64(p));
        }
    }
    return s;
}

[[nodiscard]] auto shift(const BigRationalPoly& p, std::int64_t h) -> BigRationalPoly {
    const auto step = BigRationalPoly::from_coeffs({integer(h), integer(1)});
    BigRationalPoly out;
    for (const auto& c : p.coefficients() | std::views::reverse) {
        out = out.multiply(step).add(BigRationalPoly::constant(c));
    }
    return out;
}

[[nodiscard]] auto exact_quotient(const BigRationalPoly& p, const BigRationalPoly& d)
    -> Result<BigRationalPoly> {
    auto qr = p.divide(d);
    if (!qr) {
        return make_error<BigRationalPoly>(qr.error());
    }
    return std::move(qr->quotient);
}

// The non-negative integers h with deg gcd(a(n), b(n+h)) > 0, ascending.
[[nodiscard]] auto dispersion(const BigRationalPoly& a, const BigRationalPoly& b)
    -> Result<std::vector<std::int64_t>> {
    using Out = std::vector<std::int64_t>;
    const auto fa = factor_over_Q(a);
    const auto fb = factor_over_Q(b);
    if (!fa || !fb) {
        return make_error<Out>(fa ? fb.error() : fa.error());
    }
    std::set<std::int64_t> shifts;
    for (const auto& [p, unused_p] : *fa) {
        for (const auto& [q, unused_q] : *fb) {
            if (p.degree() != q.degree() || p.degree() < 1) {
                continue;
            }
            const auto mp = p.monic();
            const auto mq = q.monic();
            if (!mp || !mq) {
                return make_error<Out>(MathError::domain_error);
            }
            const auto below = static_cast<std::size_t>(p.degree() - 1);
            const auto h = mp->coefficient(below)
                               .subtract(mq->coefficient(below))
                               .divide(integer(p.degree()));
            if (!h || !h->is_integer() || h->sign() < 0) {
                continue;
            }
            const auto value = to_i64(h->numerator());
            if (!value || *value > max_shift) {
                // Too far to treat: only matters if the shift really matches.
                return make_error<Out>(MathError::not_implemented);
            }
            if (shift(*mq, *value).is_equal(*mp)) {
                shifts.insert(*value);
            }
        }
    }
    return Out(shifts.begin(), shifts.end());
}

// The largest degree a polynomial solution of p(n) x(n+1) - q(n) x(n) = c(n) can have, or -1.
[[nodiscard]] auto degree_bound(const BigRationalPoly& p, const BigRationalPoly& q,
                                const BigRationalPoly& c) -> Result<std::int64_t> {
    const auto dp = p.degree();
    const auto dq = q.degree();
    const auto dc = c.degree();
    if (dp != dq || p.leading_coefficient() != q.leading_coefficient()) {
        return std::max<std::int64_t>(dc - std::max(dp, dq), -1);
    }
    // Equal leading terms: the n^(D + d) coefficient cancels.
    std::int64_t bound = std::max<std::int64_t>(dc - dp + 1, -1);
    if (dp == 0) {
        return bound;
    }
    const auto below = static_cast<std::size_t>(dp - 1);
    const auto extra =
        q.coefficient(below).subtract(p.coefficient(below)).divide(p.leading_coefficient());
    if (!extra) {
        return make_error<std::int64_t>(extra.error());
    }
    if (extra->is_integer() && extra->sign() >= 0) {
        const auto value = to_i64(extra->numerator());
        if (!value || *value > max_degree) {
            return make_error<std::int64_t>(MathError::not_implemented);
        }
        bound = std::max(bound, *value);
    }
    return bound;
}

[[nodiscard]] auto poly_expr(const BigRationalPoly& p, const Expr& x) -> Result<Expr> {
    std::vector<Expr> terms;
    std::int64_t degree = 0;
    for (const auto& c : p.coefficients()) {
        if (!c.is_zero()) {
            auto constant = rational_expr(c);
            if (!constant) {
                return constant;
            }
            terms.push_back(degree == 0 ? *constant
                                        : constant->mul(x.pow(Expr::integer(degree))));
        }
        ++degree;
    }
    if (terms.empty()) {
        return Expr::integer(0);
    }
    return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
}

[[nodiscard]] auto has_integer_root_from(const BigRationalPoly& p, std::int64_t start)
    -> Result<bool> {
    const auto factors = factor_over_Q(p);
    if (!factors) {
        return make_error<bool>(factors.error());
    }
    return std::ranges::any_of(*factors, [start](const auto& entry) {
        const auto& f = entry.first;
        if (f.degree() != 1) {
            return false;
        }
        const auto root = f.coefficient(0).negate().divide(f.coefficient(1));
        return root && root->is_integer() && !(*root < integer(start));
    });
}

[[nodiscard]] auto ratio_at(const BigRationalPoly& num, const BigRationalPoly& den, std::int64_t n)
    -> Result<BigRational> {
    const auto a = num.evaluate(integer(n));
    const auto b = den.evaluate(integer(n));
    if (!a || !b) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return a->divide(*b);
}

// The smallest fraction p/q with q <= 12 and b^p == a^q, so log_b a is rational.
[[nodiscard]] auto rational_log(const BigRational& a, const BigRational& b)
    -> std::optional<BigRational> {
    auto power_a = integer(1);
    for (std::int64_t q = 1; q <= 12; ++q) {
        power_a = power_a.multiply(a);
        auto power_b = integer(1);
        for (std::int64_t p = 0; p <= 64 && !(power_a < power_b); ++p) {
            if (power_b == power_a) {
                return BigRational::make(BigInt::from_i64(p), BigInt::from_i64(q))
                    .value_or(BigRational{});
            }
            power_b = power_b.multiply(b);
        }
    }
    return std::nullopt;
}

}  // namespace

auto rational_expr(const BigRational& value) -> Result<Expr> {
    const auto num = to_i64(value.numerator());
    const auto den = to_i64(value.denominator());
    if (!num || !den) {
        return make_error<Expr>(MathError::overflow);
    }
    if (*den == 1) {
        return Expr::integer(*num);
    }
    return Expr::rational(*num, *den);
}

auto spectral_factors(const BigRationalPoly& p) -> Result<std::vector<SpectralFactor>> {
    using Out = std::vector<SpectralFactor>;
    if (p.is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto factors = factor_over_Q(p);
    if (!factors) {
        return make_error<Out>(factors.error());
    }
    Out out;
    for (const auto& [f, multiplicity] : *factors) {
        const auto monic = f.monic();
        if (!monic) {
            return make_error<Out>(monic.error());
        }
        const auto m = static_cast<std::size_t>(multiplicity);
        if (monic->degree() == 1) {
            out.push_back({BigRational{}, monic->coefficient(0).negate(), BigRational{}, m});
        } else if (monic->degree() == 2) {
            const auto half = monic->coefficient(1).divide(integer(2)).value_or(BigRational{});
            const auto disc = half.multiply(half).subtract(monic->coefficient(0));
            // sqrt(num/den) = sqrt(num den)/den = s sqrt(num den / s^2)/den.
            const auto whole = disc.numerator().multiply(disc.denominator());
            const auto s = square_part(whole);
            const auto radicand = whole.divide(s.multiply(s));
            const auto v = BigRational::make(s, disc.denominator());
            if (!radicand || !v) {
                return make_error<Out>(MathError::domain_error);
            }
            out.push_back({BigRational::from_bigint(*radicand), half.negate(), *v, m});
        } else if (monic->degree() > 2) {
            return make_error<Out>(MathError::not_implemented);
        }
    }
    return out;
}

auto linear_iterate(const LinearRecurrence& recurrence, std::int64_t count)
    -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (!well_formed(recurrence) || count < 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (count > max_index + 1) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto k = static_cast<std::ptrdiff_t>(recurrence.coefficients.size());
    Out out(recurrence.initial.begin(),
            recurrence.initial.begin() + std::min<std::ptrdiff_t>(count, k));
    out.reserve(static_cast<std::size_t>(count));
    for (std::int64_t n = k; n < count; ++n) {
        auto next = forcing_at(recurrence.forcing, n);
        if (!next) {
            return make_error<Out>(next.error());
        }
        auto previous = out.rbegin();
        for (const auto& c : recurrence.coefficients) {
            *next = next->add(c.multiply(*previous));
            ++previous;
        }
        out.push_back(std::move(*next));
    }
    return out;
}

auto linear_nth_term(const LinearRecurrence& recurrence, std::int64_t n) -> Result<BigRational> {
    if (n < 0) {
        return make_error<BigRational>(MathError::domain_error);
    }
    if (n > max_index) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    const auto h = augment(recurrence);
    if (!h) {
        return make_error<BigRational>(h.error());
    }
    return homogeneous_term(*h, n);
}

auto ClosedForm::value(std::int64_t n) const -> Result<BigRational> {
    if (n < valid_from || n < 0) {
        return make_error<BigRational>(MathError::domain_error);
    }
    if (n > max_index) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    BigRational total;
    for (const auto& term : terms) {
        const auto weight = integer(n).pow(static_cast<std::int64_t>(term.power));
        if (!weight) {
            return make_error<BigRational>(weight.error());
        }
        BigRational basis;
        if (term.radicand.is_zero()) {
            const auto power = term.u.pow(n);
            if (!power) {
                return make_error<BigRational>(power.error());
            }
            basis = term.s.multiply(*power);
        } else {
            const auto a = surd_power(term.u, term.v, term.radicand, n);
            basis = integer(2).multiply(times({term.s, term.t}, a, term.radicand).x);
        }
        total = total.add(basis.multiply(*weight));
    }
    return total;
}

auto ClosedForm::to_expr(std::string_view variable) const -> Result<Expr> {
    const auto n = Expr::symbol(std::string{variable});
    const auto half = Expr::rational(1, 2);
    std::vector<Expr> sum;
    for (const auto& term : terms) {
        const auto u = rational_expr(term.u);
        const auto v = rational_expr(term.v);
        const auto s = rational_expr(term.s);
        const auto t = rational_expr(term.t);
        const auto d = rational_expr(term.radicand);
        if (!u || !v || !s || !t || !d || !half) {
            return make_error<Expr>(MathError::overflow);
        }
        const auto weighted = [&](std::vector<Expr> factors) {
            if (term.power != 0) {
                factors.push_back(n.pow(Expr::integer(static_cast<std::int64_t>(term.power))));
            }
            return Expr::product(std::move(factors));
        };
        if (term.radicand.is_zero()) {
            sum.push_back(weighted({*s, u->pow(n)}));
        } else if (term.radicand.sign() > 0) {
            const auto root = d->pow(*half);
            for (const std::int64_t sign : {1, -1}) {
                const auto signed_root = Expr::product({Expr::integer(sign), root});
                const auto alpha = u->add(v->mul(signed_root));
                sum.push_back(weighted({s->add(t->mul(signed_root)), alpha.pow(n)}));
            }
        } else {
            const auto modulus =
                rational_expr(term.u.multiply(term.u).subtract(
                    term.v.multiply(term.v).multiply(term.radicand)));
            const auto negated = rational_expr(term.radicand.negate());
            if (!modulus || !negated) {
                return make_error<Expr>(MathError::overflow);
            }
            const auto rho = modulus->pow(*half);
            const auto theta = Expr::apply(
                "acos", {u->mul(rho.pow(Expr::integer(-1)))});
            const auto angle = n.mul(theta);
            const auto wave = Expr::sum(
                {Expr::product({Expr::integer(2), *s, Expr::apply("cos", {angle})}),
                 Expr::product({Expr::integer(-2), *t, negated->pow(*half),
                                Expr::apply("sin", {angle})})});
            sum.push_back(weighted({rho.pow(n), wave}));
        }
    }
    if (sum.empty()) {
        return Expr::integer(0);
    }
    return sum.size() == 1 ? sum.front() : Expr::sum(std::move(sum));
}

auto solve_linear_recurrence(const LinearRecurrence& recurrence) -> Result<ClosedForm> {
    const auto h = augment(recurrence);
    if (!h) {
        return make_error<ClosedForm>(h.error());
    }
    const auto factors = spectral_factors(h->characteristic);
    if (!factors) {
        return make_error<ClosedForm>(factors.error());
    }
    ClosedForm form;
    std::vector<ClosedTerm> basis;  // each with one of s, t set to 1
    for (const auto& f : *factors) {
        if (f.radicand.is_zero() && f.u.is_zero()) {
            form.valid_from = static_cast<std::int64_t>(f.multiplicity);
            continue;
        }
        for (std::size_t j = 0; j < f.multiplicity; ++j) {
            basis.push_back({j, f.radicand, f.u, f.v, integer(1), BigRational{}});
            if (!f.radicand.is_zero()) {
                basis.push_back({j, f.radicand, f.u, f.v, BigRational{}, integer(1)});
            }
        }
    }
    const auto unknowns = basis.size();
    const auto checked = static_cast<std::int64_t>(unknowns) + 16;
    const auto terms = linear_iterate(recurrence, form.valid_from + checked);
    if (!terms) {
        return make_error<ClosedForm>(terms.error());
    }
    Rows rows;
    auto n = form.valid_from;
    for (const auto& a : *terms | std::views::drop(form.valid_from) | std::views::take(unknowns)) {
        std::vector<BigRational> row;
        row.reserve(unknowns + 1);
        for (const auto& element : basis) {
            const auto v = ClosedForm{0, {element}}.value(n);
            if (!v) {
                return make_error<ClosedForm>(v.error());
            }
            row.push_back(*v);
        }
        row.push_back(a);
        rows.push_back(std::move(row));
        ++n;
    }
    const auto solution = solve_rows(std::move(rows), unknowns);
    if (!solution) {
        return make_error<ClosedForm>(MathError::undefined_value);
    }
    // Merge the s and t elements of each quadratic root into one term.
    auto coefficient = solution->begin();
    for (auto element = basis.begin(); element != basis.end(); ++element, ++coefficient) {
        auto term = *element;
        if (term.radicand.is_zero()) {
            term.s = *coefficient;
        } else {
            term.s = *coefficient;
            ++element;
            ++coefficient;
            term.t = *coefficient;
        }
        if (!term.s.is_zero() || !term.t.is_zero()) {
            form.terms.push_back(std::move(term));
        }
    }
    // Both sequences satisfy the same recurrence of this order from valid_from on, so
    // agreement on that many consecutive terms proves them equal.
    n = form.valid_from;
    for (const auto& a : *terms | std::views::drop(form.valid_from)) {
        const auto v = form.value(n);
        if (!v || *v != a) {
            return make_error<ClosedForm>(MathError::undefined_value);
        }
        ++n;
    }
    return form;
}

auto FirstOrderSolution::term(std::int64_t n) const -> Result<BigRational> {
    const auto& r = recurrence;
    if (n < r.start) {
        return make_error<BigRational>(MathError::domain_error);
    }
    // n - start cannot wrap: n >= start.
    if (static_cast<std::uint64_t>(n) - static_cast<std::uint64_t>(r.start) > 10000U) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    auto a = r.initial;
    for (auto j = r.start; j < n; ++j) {
        const auto p = ratio_at(r.p_num, r.p_den, j);
        const auto q = ratio_at(r.q_num, r.q_den, j);
        if (!p || !q) {
            return make_error<BigRational>(MathError::domain_error);
        }
        a = p->multiply(a).add(*q);
    }
    return a;
}

auto solve_first_order(const FirstOrderRecurrence& recurrence) -> Result<FirstOrderSolution> {
    using Out = FirstOrderSolution;
    for (const auto& den : {std::cref(recurrence.p_den), std::cref(recurrence.q_den)}) {
        if (den.get().is_zero()) {
            return make_error<Out>(MathError::domain_error);
        }
        const auto pole = has_integer_root_from(den.get(), recurrence.start);
        if (!pole) {
            return make_error<Out>(pole.error());
        }
        if (*pole) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    const auto n = Expr::symbol("n");
    const auto j = Expr::symbol("j");
    const auto k = Expr::symbol("k");
    const auto ratio = [](const BigRationalPoly& num, const BigRationalPoly& den,
                          const Expr& x) -> Result<Expr> {
        const auto a = poly_expr(num, x);
        const auto b = poly_expr(den, x);
        if (!a || !b) {
            return make_error<Expr>(MathError::overflow);
        }
        return a->mul(b->pow(Expr::integer(-1)));
    };
    const auto p = ratio(recurrence.p_num, recurrence.p_den, j);
    const auto q = ratio(recurrence.q_num, recurrence.q_den, k);
    const auto initial = rational_expr(recurrence.initial);
    if (!p || !q || !initial) {
        return make_error<Out>(MathError::overflow);
    }
    const auto start = Expr::integer(recurrence.start);
    const auto last = n.add(Expr::integer(-1));
    const auto homogeneous =
        initial->mul(Expr::apply("Product", {*p, j, start, last}));
    const auto inner = Expr::apply("Product", {*p, j, k.add(Expr::integer(1)), last});
    const auto particular = Expr::apply("Sum", {q->mul(inner), k, start, last});
    return Out{recurrence, homogeneous.add(particular)};
}

auto linear_system_term(const BigMatrix& a, std::span<const BigRational> b,
                        std::span<const BigRational> initial, std::int64_t n)
    -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    const auto size = a.rows();
    if (!a.is_square() || size == 0 || b.size() != size || initial.size() != size || n < 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (size > 16 || n > 10000) {
        return make_error<Out>(MathError::not_implemented);
    }
    // [[A, b], [0, 1]] over a common denominator, so the powering is on integers.
    Rows augmented;
    auto offset = b.begin();
    for (std::size_t i = 0; i < size; ++i, ++offset) {
        std::vector<BigRational> row;
        for (std::size_t j = 0; j < size; ++j) {
            row.push_back(a.at(i, j));
        }
        row.push_back(*offset);
        augmented.push_back(std::move(row));
    }
    augmented.emplace_back(size + 1);
    augmented.back().back() = integer(1);
    auto denominator = BigInt::from_i64(1);
    for (const auto& row : augmented) {
        denominator = lcm(denominator, common_denominator(row));
    }
    using IntMatrix = std::vector<std::vector<BigInt>>;
    IntMatrix base;
    for (const auto& row : augmented) {
        auto& out = base.emplace_back();
        for (const auto& v : row) {
            out.push_back(scaled(v, denominator));
        }
    }
    const auto apply = [](const IntMatrix& m, const std::vector<BigInt>& v) {
        std::vector<BigInt> out;
        for (const auto& row : m) {
            out.push_back(std::inner_product(
                row.begin(), row.end(), v.begin(), BigInt{},
                [](const BigInt& x, const BigInt& y) { return x.add(y); },
                [](const BigInt& x, const BigInt& y) { return x.multiply(y); }));
        }
        return out;
    };
    const auto start_scale = common_denominator(initial);
    std::vector<BigInt> vector;
    for (const auto& v : initial) {
        vector.push_back(scaled(v, start_scale));
    }
    vector.push_back(start_scale);
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            vector = apply(base, vector);
        }
        if (e > 1) {
            IntMatrix square(base.size());
            // Column j of the square is base applied to column j.
            for (std::size_t j = 0; j < base.size(); ++j) {
                std::vector<BigInt> column;
                for (const auto& row : base) {
                    column.push_back(row[j]);
                }
                auto image = apply(base, column);
                auto out = square.begin();
                for (auto& v : image) {
                    out->push_back(std::move(v));
                    ++out;
                }
            }
            base = std::move(square);
        }
    }
    const auto total = start_scale.multiply(denominator.pow(static_cast<std::uint64_t>(n)));
    Out result;
    for (const auto& v : vector | std::views::take(size)) {
        const auto value = BigRational::make(v, total);
        if (!value) {
            return make_error<Out>(value.error());
        }
        result.push_back(*value);
    }
    return result;
}

auto master_theorem(const BigRational& a, const BigRational& b, const BigRational& c,
                    std::int64_t k) -> Result<MasterBound> {
    if (a < integer(1) || !(integer(1) < b) || c.sign() < 0) {
        return make_error<MasterBound>(MathError::domain_error);
    }
    const auto p = to_exponent(BigRational::from_bigint(c.numerator()), 1024);
    const auto q = to_exponent(BigRational::from_bigint(c.denominator()), 64);
    if (!p || !q || k < -1000000 || k > 1000000) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    // c < log_b a  <=>  b^p < a^q. Bound the size of the powers before forming them.
    const auto digits = [](const BigRational& v) {
        return v.numerator().to_string().size() + v.denominator().to_string().size();
    };
    if (digits(a) * static_cast<std::size_t>(*q) > 20000 ||
        digits(b) * static_cast<std::size_t>(*p) > 20000) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    const auto left = b.pow(*p);
    const auto right = a.pow(*q);
    const auto exponent_c = rational_expr(c);
    const auto ea = rational_expr(a);
    const auto eb = rational_expr(b);
    if (!left || !right || !exponent_c || !ea || !eb) {
        return make_error<MasterBound>(MathError::overflow);
    }
    const auto n = Expr::symbol("n");
    const auto log_n = Expr::apply("log", {n});
    const auto with_logs = [&](std::int64_t power) {
        const auto polynomial = c.is_zero() ? Expr::integer(1) : n.pow(*exponent_c);
        return power == 0 ? polynomial : polynomial.mul(log_n.pow(Expr::integer(power)));
    };
    if (*left < *right) {
        const auto exact = rational_log(a, b);
        auto exponent = Expr::apply("log", {*ea}).mul(
            Expr::apply("log", {*eb}).pow(Expr::integer(-1)));
        if (exact) {
            const auto e = rational_expr(*exact);
            if (!e) {
                return make_error<MasterBound>(e.error());
            }
            exponent = *e;
        }
        return MasterBound{MasterCase::leaves, n.pow(exponent)};
    }
    if (*right < *left) {
        return MasterBound{MasterCase::root, with_logs(k)};
    }
    if (k < 0) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    return MasterBound{MasterCase::balanced, with_logs(k + 1)};
}

auto gosper(const BigRationalPoly& num, const BigRationalPoly& den) -> Result<GosperResult> {
    if (num.is_zero() || den.is_zero()) {
        return make_error<GosperResult>(MathError::domain_error);
    }
    if (num.degree() > max_degree || den.degree() > max_degree) {
        return make_error<GosperResult>(MathError::not_implemented);
    }
    const auto fail = [](MathError e) { return make_error<GosperResult>(e); };
    // num/den = z A/B with A, B monic and coprime.
    const auto common = num.gcd(den);
    if (!common) {
        return fail(common.error());
    }
    const auto top = exact_quotient(num, *common);
    const auto bottom = exact_quotient(den, *common);
    if (!top || !bottom) {
        return fail(MathError::domain_error);
    }
    const auto z = top->leading_coefficient().divide(bottom->leading_coefficient());
    const auto monic_top = top->monic();
    const auto monic_bottom = bottom->monic();
    if (!z || !monic_top || !monic_bottom) {
        return fail(MathError::domain_error);
    }
    // Gosper-Petkovsek form: num/den = a(n)/b(n) * c(n+1)/c(n), gcd(a(n), b(n+h)) = 1, h >= 0.
    auto a = monic_top->scale(*z);
    auto b = *monic_bottom;
    auto c = BigRationalPoly::constant(integer(1));
    const auto shifts = dispersion(*monic_top, *monic_bottom);
    if (!shifts) {
        return fail(shifts.error());
    }
    for (const auto h : *shifts) {
        const auto g = a.gcd(shift(b, h));
        if (!g) {
            return fail(g.error());
        }
        if (g->degree() < 1) {
            continue;
        }
        const auto next_a = exact_quotient(a, *g);
        const auto next_b = exact_quotient(b, shift(*g, -h));
        if (!next_a || !next_b) {
            return fail(MathError::domain_error);
        }
        a = *next_a;
        b = *next_b;
        for (std::int64_t i = 1; i <= h; ++i) {
            c = c.multiply(shift(*g, -i));
            if (c.degree() > max_degree) {
                return fail(MathError::not_implemented);
            }
        }
    }
    const auto q = shift(b, -1);
    const auto bound = degree_bound(a, q, c);
    if (!bound) {
        return fail(bound.error());
    }
    if (*bound < 0) {
        return GosperResult{};
    }
    if (*bound > max_degree) {
        return fail(MathError::not_implemented);
    }
    // Column i is a(n) (n+1)^i - q(n) n^i.
    std::vector<BigRationalPoly> columns;
    auto power = BigRationalPoly::constant(integer(1));
    auto shifted = BigRationalPoly::constant(integer(1));
    const auto n = BigRationalPoly::from_coeffs({BigRational{}, integer(1)});
    const auto n1 = BigRationalPoly::from_coeffs({integer(1), integer(1)});
    for (std::int64_t i = 0; i <= *bound; ++i) {
        columns.push_back(a.multiply(shifted).subtract(q.multiply(power)));
        power = power.multiply(n);
        shifted = shifted.multiply(n1);
    }
    std::size_t height = c.coefficients().size();
    for (const auto& column : columns) {
        height = std::max(height, column.coefficients().size());
    }
    Rows rows;
    for (std::size_t degree = 0; degree < height; ++degree) {
        std::vector<BigRational> row;
        for (const auto& column : columns) {
            row.push_back(column.coefficient(degree));
        }
        row.push_back(c.coefficient(degree));
        rows.push_back(std::move(row));
    }
    const auto x = solve_rows(std::move(rows), columns.size());
    if (!x) {
        return GosperResult{};
    }
    auto y_num = q.multiply(BigRationalPoly::from_coeffs(*x));
    auto y_den = c;
    if (y_num.is_zero()) {
        return fail(MathError::undefined_value);
    }
    const auto g = y_num.gcd(y_den);
    if (!g) {
        return fail(g.error());
    }
    const auto reduced_num = exact_quotient(y_num, *g);
    const auto reduced_den = exact_quotient(y_den, *g);
    if (!reduced_num || !reduced_den) {
        return fail(MathError::domain_error);
    }
    const auto lead = reduced_den->leading_coefficient().reciprocal();
    if (!lead) {
        return fail(lead.error());
    }
    y_num = reduced_num->scale(*lead);
    y_den = reduced_den->scale(*lead);
    // y(n+1) num/den - y(n) = 1, cleared of denominators.
    const auto next_num = shift(y_num, 1);
    const auto next_den = shift(y_den, 1);
    const auto lhs = next_num.multiply(num).multiply(y_den).subtract(
        y_num.multiply(next_den).multiply(den));
    if (!lhs.is_equal(next_den.multiply(y_den).multiply(den))) {
        return fail(MathError::undefined_value);
    }
    return GosperResult{true, std::move(y_num), std::move(y_den)};
}

}  // namespace nimblecas
