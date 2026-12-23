// Clifford algebras of any quadratic form: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_algebra;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.dense_solvers;
import nimblecas.expand;
import nimblecas.hypercomplex;
import nimblecas.statbase;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

using Form = std::vector<std::vector<BigRational>>;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// --- Coefficients of the three kinds ---------------------------------------------------------

auto vanishes(double a) -> bool { return a == 0.0; }
auto vanishes(const BigRational& a) -> bool { return a.is_zero(); }
auto vanishes(const Expr& a) -> bool { return a.is_equivalent_to(Expr::integer(0)); }
auto sum_of(double a, double b) -> double { return a + b; }
auto sum_of(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto sum_of(const Expr& a, const Expr& b) -> Expr { return vanishes(a) ? b : (vanishes(b) ? a : a.add(b)); }
auto product_of(double a, double b) -> double { return a * b; }
auto product_of(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
auto product_of(const Expr& a, const Expr& b) -> Expr { return vanishes(a) || vanishes(b) ? Expr::integer(0) : a.mul(b); }
auto opposite(double a) -> double { return -a; }
auto opposite(const BigRational& a) -> BigRational { return a.negate(); }
auto opposite(const Expr& a) -> Expr { return vanishes(a) ? a : Expr::integer(-1).mul(a); }
auto signed_by(bool negative, auto a) { return negative ? opposite(a) : a; }

template <class S>
auto number(const BigRational& a) -> Result<S> {
    if constexpr (std::same_as<S, double>) {
        const double v = a.to_double();
        return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
    } else if constexpr (std::same_as<S, BigRational>) {
        return a;
    } else {
        const auto n = a.numerator().to_i64();
        const auto d = a.denominator().to_i64();
        return n && d ? Expr::rational(*n, *d) : make_error<Expr>(MathError::overflow);
    }
}

auto tidied(double a) -> Result<double> {
    return std::isfinite(a) ? Result<double>{a} : make_error<double>(MathError::overflow);
}
auto tidied(BigRational a) -> Result<BigRational> { return a; }
auto tidied(const Expr& a) -> Result<Expr> { return expand(a); }

template <class S>
auto one_over(const S& a) -> Result<S> {
    if (vanishes(a)) {
        return make_error<S>(MathError::division_by_zero);
    }
    if constexpr (std::same_as<S, double>) {
        return tidied(1.0 / a);
    } else if constexpr (std::same_as<S, BigRational>) {
        return a.reciprocal();
    } else {
        return Expr::power(a, Expr::integer(-1));
    }
}

auto coefficient_text(double a) -> std::string { return std::format("{}", a); }
auto coefficient_text(const BigRational& a) -> std::string { return a.to_string(); }
auto coefficient_text(const Expr& a) -> std::string {
    const bool plain = std::holds_alternative<ConstantNode>(a.node().value) || std::holds_alternative<SymbolNode>(a.node().value);
    return plain ? a.to_string() : "(" + a.to_string() + ")";
}

// --- Blades --------------------------------------------------------------------------------------

auto grade_of(std::size_t mask) -> std::size_t { return static_cast<std::size_t>(std::popcount(mask)); }
auto bit(std::size_t k) -> std::size_t { return std::size_t{1} << k; }

// Whether the generators of a followed by those of b take an odd number of exchanges to come into order.
auto odd_order(std::size_t a, std::size_t b) -> bool {
    int exchanges = 0;
    for (a >>= 1; a != 0; a >>= 1) {
        exchanges += std::popcount(a & b);
    }
    return exchanges % 2 == 1;
}

auto blade_name(std::size_t mask, std::size_t generators) -> std::string {
    std::string list;
    for (std::size_t k = 0; k < generators; ++k) {
        if ((mask & bit(k)) != 0) {
            list += (generators > 9 && !list.empty() ? "," : "") + std::to_string(k + 1);
        }
    }
    return generators > 9 ? "e(" + list + ")" : "e" + list;
}

template <class S>
using Values = std::vector<S>;
template <class S>
using Metric = std::vector<std::vector<S>>;

template <class S>
auto metric_of(const CliffordAlgebra& a) -> Result<Metric<S>> {
    return try_transform(a.form(), [](const std::vector<BigRational>& row) { return try_transform(row, number<S>); });
}

template <class S>
auto plus(Values<S> a, const Values<S>& b, bool negative = false) -> Values<S> {
    std::ranges::transform(a, b, a.begin(), [&](const S& x, const S& y) { return sum_of(x, signed_by(negative, y)); });
    return a;
}

// e_k ^ B and the contraction of e_k with B.
template <class S>
auto raise(std::size_t k, const Values<S>& b, const S& zero) -> Values<S> {
    Values<S> out(b.size(), zero);
    for (std::size_t m = 0; m < b.size(); ++m) {
        if ((m & bit(k)) == 0 && !vanishes(b[m])) {
            out[m | bit(k)] = signed_by(odd_order(bit(k), m), b[m]);
        }
    }
    return out;
}
template <class S>
auto lower(const std::vector<S>& g, const Values<S>& b, const S& zero) -> Values<S> {
    Values<S> out(b.size(), zero);
    for (std::size_t j = 0; j < g.size(); ++j) {
        if (vanishes(g[j])) {
            continue;
        }
        for (std::size_t m = 0; m < b.size(); ++m) {
            if ((m & bit(j)) != 0 && !vanishes(b[m])) {
                S& to = out[m ^ bit(j)];
                to = sum_of(to, signed_by(odd_order(bit(j), m ^ bit(j)), product_of(g[j], b[m])));
            }
        }
    }
    return out;
}

// A = A0 + e_k ^ A1 for the least generator e_k of A; empty for a number.
template <class S>
struct Parts {
    std::size_t k = 0;
    Values<S> rest;    // A0
    Values<S> factor;  // A1
};
template <class S>
auto parts_of(const Values<S>& a, const S& zero) -> std::optional<Parts<S>> {
    std::size_t used = 0;
    for (std::size_t m = 0; m < a.size(); ++m) {
        used |= vanishes(a[m]) ? 0 : m;
    }
    if (used == 0) {
        return std::nullopt;
    }
    Parts<S> p{static_cast<std::size_t>(std::countr_zero(used)), a, Values<S>(a.size(), zero)};
    for (std::size_t m = 0; m < a.size(); ++m) {
        if ((m & bit(p.k)) != 0) {
            p.factor[m ^ bit(p.k)] = std::exchange(p.rest[m], zero);
        }
    }
    return p;
}

template <class S>
auto scaled(const S& s, Values<S> b) -> Values<S> {
    std::ranges::for_each(b, [&](S& v) { v = product_of(s, v); });
    return b;
}

// v B = v ^ B + v _| B for a vector v, so (e_k ^ A1) B = e_k (A1 B) - (e_k _| A1) B.
template <class S>
auto product_by_vectors(const Metric<S>& g, const Values<S>& a, const Values<S>& b, const S& zero) -> Values<S> {
    const auto p = parts_of(a, zero);
    if (!p) {
        return scaled(a.front(), b);
    }
    const std::vector<S>& row = g[p->k];
    const Values<S> low = product_by_vectors(g, plus(p->rest, lower(row, p->factor, zero), true), b, zero);
    const Values<S> high = product_by_vectors(g, p->factor, b, zero);
    return plus(plus(raise(p->k, high, zero), lower(row, high, zero)), low);
}

// (e_k ^ A1) _| B = e_k _| (A1 _| B).
template <class S>
auto contraction(const Metric<S>& g, const Values<S>& a, const Values<S>& b, const S& zero) -> Values<S> {
    const auto p = parts_of(a, zero);
    if (!p) {
        return scaled(a.front(), b);
    }
    return plus(contraction(g, p->rest, b, zero), lower(g[p->k], contraction(g, p->factor, b, zero), zero));
}

// The product of blades with a sign, summed over the pairs that `factor` does not turn to nothing.
template <class S>
auto product_by_blades(const Values<S>& a, const Values<S>& b, const S& zero, const auto& factor) -> Values<S> {
    Values<S> out(a.size(), zero);
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (vanishes(a[i])) {
            continue;
        }
        for (std::size_t j = 0; j < b.size(); ++j) {
            if (vanishes(b[j])) {
                continue;
            }
            const std::optional<S> f = factor(i & j);
            if (f) {
                S& to = out[i ^ j];
                to = sum_of(to, signed_by(odd_order(i, j), product_of(*f, product_of(a[i], b[j]))));
            }
        }
    }
    return out;
}

template <class S>
auto geometric_product(const CliffordAlgebra& algebra, const Values<S>& a, const Values<S>& b, const S& zero) -> Result<Values<S>> {
    return zip_results(metric_of<S>(algebra), number<S>(whole(1))).transform([&](const auto& parts) {
        const auto& [g, one] = parts;
        if (!algebra.is_diagonal()) {
            return product_by_vectors(g, a, b, zero);
        }
        // The products of the squares of the generators in each set, nothing for 0.
        std::vector<std::optional<S>> squares{one};
        for (std::size_t k = 0; k < g.size(); ++k) {
            const std::size_t half = squares.size();
            for (std::size_t m = 0; m < half; ++m) {
                squares.push_back(squares[m] && !vanishes(g[k][k]) ? std::optional<S>{product_of(*squares[m], g[k][k])} : std::nullopt);
            }
        }
        return product_by_blades(a, b, zero, [&](std::size_t common) { return squares[common]; });
    });
}

// A congruent diagonal form, by symmetric elimination.
auto diagonalized(Form g) -> std::vector<BigRational> {
    const std::size_t n = g.size();
    std::vector<BigRational> out;
    for (std::size_t k = 0; k < n; ++k) {
        // Bring a square that is not 0 to place k, as e_i or as e_i + e_j.
        std::size_t i = k;
        while (i < n && g[i][i].is_zero()) {
            ++i;
        }
        if (i < n) {
            std::ranges::swap(g[i], g[k]);
            std::ranges::for_each(g, [&](std::vector<BigRational>& row) { std::ranges::swap(row[i], row[k]); });
        } else {
            for (std::size_t p = k; p < n && g[k][k].is_zero(); ++p) {
                for (std::size_t q = p + 1; q < n && g[k][k].is_zero(); ++q) {
                    if (!g[p][q].is_zero()) {
                        std::ranges::swap(g[p], g[k]);
                        std::ranges::for_each(g, [&](std::vector<BigRational>& row) { std::ranges::swap(row[p], row[k]); });
                        std::ranges::transform(g[k], g[q], g[k].begin(), [](const BigRational& a, const BigRational& b) { return a.add(b); });
                        std::ranges::for_each(g, [&](std::vector<BigRational>& row) { row[k] = row[k].add(row[q]); });
                    }
                }
            }
        }
        const BigRational square = g[k][k];
        out.push_back(square);
        if (square.is_zero()) {
            continue;  // the rest is 0
        }
        for (std::size_t p = k + 1; p < n; ++p) {
            const BigRational factor = g[p][k].divide(square).value_or(BigRational{});
            for (std::size_t q = k + 1; q < n; ++q) {
                g[p][q] = g[p][q].subtract(factor.multiply(g[k][q]));
            }
        }
    }
    return out;
}

}  // namespace

// --- CliffordAlgebra --------------------------------------------------------------------------------

CliffordAlgebra::CliffordAlgebra(Form form) : form_(std::move(form)) {
    for (std::size_t i = 0; i < form_.size(); ++i) {
        for (std::size_t j = 0; j < form_.size(); ++j) {
            diagonal_ = diagonal_ && (i == j || form_[i][j].is_zero());
        }
    }
}

auto CliffordAlgebra::make(Signature signature) -> Result<CliffordAlgebra> {
    // One at a time, as a sum of large numbers may wrap.
    if (signature.p > kMaxGenerators || signature.q > kMaxGenerators || signature.r > kMaxGenerators ||
        signature.p + signature.q + signature.r > kMaxGenerators) {
        return make_error<CliffordAlgebra>(MathError::domain_error);
    }
    const std::size_t n = signature.p + signature.q + signature.r;
    Form g(n, std::vector<BigRational>(n));
    for (std::size_t k = 0; k < signature.p + signature.q; ++k) {
        g[k][k] = whole(k < signature.p ? 1 : -1);
    }
    return CliffordAlgebra{std::move(g)};
}

auto CliffordAlgebra::from_form(Form g) -> Result<CliffordAlgebra> {
    const std::size_t n = g.size();
    if (n > kMaxGenerators || !std::ranges::all_of(g, [&](const auto& row) { return row.size() == n; })) {
        return make_error<CliffordAlgebra>(MathError::domain_error);
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (g[i][j] != g[j][i]) {
                return make_error<CliffordAlgebra>(MathError::domain_error);
            }
        }
    }
    return CliffordAlgebra{std::move(g)};
}

auto CliffordAlgebra::signature() const -> Signature {
    Signature s;
    for (const BigRational& square : diagonalized(form_)) {
        ++(square.sign() > 0 ? s.p : (square.sign() < 0 ? s.q : s.r));
    }
    return s;
}

auto CliffordAlgebra::determinant() const -> BigRational {
    // The steps of the elimination have determinant 1 or -1, and those enter twice.
    return std::ranges::fold_left(diagonalized(form_), whole(1), [](const BigRational& d, const BigRational& s) { return d.multiply(s); });
}

// --- CliffordElement --------------------------------------------------------------------------------

template <CliffordScalar S>
auto CliffordElement<S>::zero_scalar() -> S {
    if constexpr (std::same_as<S, Expr>) {
        return Expr::integer(0);
    } else {
        return S{};
    }
}

template <CliffordScalar S>
auto CliffordElement<S>::finished(const CliffordAlgebra& algebra, std::vector<S> c) -> Result<CliffordElement> {
    return try_transform(std::move(c), [](const S& a) { return tidied(a); }).transform([&](std::vector<S> v) {
        return CliffordElement{algebra, std::move(v)};
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::make(CliffordAlgebra algebra, std::vector<S> coefficients) -> Result<CliffordElement> {
    if (coefficients.size() != algebra.dimension()) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, double>) {
        if (!std::ranges::all_of(coefficients, [](double v) { return std::isfinite(v); })) {
            return make_error<CliffordElement>(MathError::domain_error);
        }
    }
    return finished(algebra, std::move(coefficients));
}

template <CliffordScalar S>
auto CliffordElement<S>::from_terms(CliffordAlgebra algebra, const std::map<std::uint32_t, S>& terms) -> Result<CliffordElement> {
    std::vector<S> c(algebra.dimension(), zero_scalar());
    for (const auto& [mask, value] : terms) {
        if (mask >= c.size()) {
            return make_error<CliffordElement>(MathError::domain_error);
        }
        c[mask] = value;
    }
    return make(std::move(algebra), std::move(c));
}

template <CliffordScalar S>
auto CliffordElement<S>::scalar(CliffordAlgebra algebra, S value) -> Result<CliffordElement> {
    return from_terms(std::move(algebra), {{0U, std::move(value)}});
}

template <CliffordScalar S>
auto CliffordElement<S>::generator(CliffordAlgebra algebra, std::size_t k) -> Result<CliffordElement> {
    if (k < 1 || k > algebra.generators()) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    return number<S>(whole(1)).and_then([&](S one) { return from_terms(std::move(algebra), {{1U << (k - 1), std::move(one)}}); });
}

template <CliffordScalar S>
auto CliffordElement<S>::vector(CliffordAlgebra algebra, const std::vector<S>& components) -> Result<CliffordElement> {
    if (components.size() != algebra.generators()) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    std::vector<S> c(algebra.dimension(), zero_scalar());
    for (std::size_t k = 0; k < components.size(); ++k) {
        c[bit(k)] = components[k];
    }
    return make(std::move(algebra), std::move(c));
}

template <CliffordScalar S>
auto CliffordElement<S>::pseudoscalar(CliffordAlgebra algebra) -> Result<CliffordElement> {
    return number<S>(whole(1)).and_then([&](S one) {
        std::vector<S> c(algebra.dimension(), zero_scalar());
        c.back() = std::move(one);
        return make(std::move(algebra), std::move(c));
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::coefficient(std::uint32_t mask) const -> Result<S> {
    return mask < c_.size() ? Result<S>{c_[mask]} : make_error<S>(MathError::domain_error);
}

template <CliffordScalar S>
auto CliffordElement<S>::is_zero() const -> bool {
    return std::ranges::all_of(c_, [](const S& a) { return vanishes(a); });
}

template <CliffordScalar S>
auto CliffordElement<S>::operator==(const CliffordElement& o) const -> bool {
    return algebra_ == o.algebra_ && c_ == o.c_;
}

template <CliffordScalar S>
auto CliffordElement<S>::to_string() const -> std::string {
    std::vector<std::size_t> order(c_.size());
    std::ranges::iota(order, std::size_t{0});
    std::ranges::stable_sort(order, {}, grade_of);
    std::string out;
    for (const std::size_t m : order) {
        if (vanishes(c_[m])) {
            continue;
        }
        std::string text = coefficient_text(c_[m]);
        const bool minus = text.starts_with('-');
        if (minus) {
            text.erase(0, 1);
        }
        if (m != 0) {
            text = (text == "1" ? "" : text + " ") + blade_name(m, algebra_.generators());
        }
        out += out.empty() ? (minus ? "-" : "") : (minus ? " - " : " + ");
        out += text;
    }
    return out.empty() ? "0" : out;
}

template <CliffordScalar S>
auto CliffordElement<S>::add(const CliffordElement& o) const -> Result<CliffordElement> {
    return algebra_ != o.algebra_ ? make_error<CliffordElement>(MathError::domain_error) : finished(algebra_, plus(c_, o.c_));
}

template <CliffordScalar S>
auto CliffordElement<S>::subtract(const CliffordElement& o) const -> Result<CliffordElement> {
    return algebra_ != o.algebra_ ? make_error<CliffordElement>(MathError::domain_error) : finished(algebra_, plus(c_, o.c_, true));
}

template <CliffordScalar S>
auto CliffordElement<S>::scale(const S& s) const -> Result<CliffordElement> {
    if constexpr (std::same_as<S, double>) {
        if (!std::isfinite(s)) {
            return make_error<CliffordElement>(MathError::domain_error);
        }
    }
    return finished(algebra_, scaled(s, c_));
}

template <CliffordScalar S>
auto CliffordElement<S>::negate() const -> Result<CliffordElement> {
    std::vector<S> c;
    c.reserve(c_.size());
    std::ranges::transform(c_, std::back_inserter(c), [](const S& a) { return opposite(a); });
    return finished(algebra_, std::move(c));
}

template <CliffordScalar S>
auto CliffordElement<S>::multiply(const CliffordElement& o) const -> Result<CliffordElement> {
    if (algebra_ != o.algebra_) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    return geometric_product(algebra_, c_, o.c_, zero_scalar()).and_then([&](std::vector<S> c) { return finished(algebra_, std::move(c)); });
}

template <CliffordScalar S>
auto CliffordElement<S>::outer(const CliffordElement& o) const -> Result<CliffordElement> {
    if (algebra_ != o.algebra_) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    return number<S>(whole(1)).and_then([&](const S& one) {
        return finished(algebra_, product_by_blades(c_, o.c_, zero_scalar(),
                                                    [&](std::size_t common) { return common == 0 ? std::optional<S>{one} : std::nullopt; }));
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::left_contraction(const CliffordElement& o) const -> Result<CliffordElement> {
    if (algebra_ != o.algebra_) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    return metric_of<S>(algebra_).and_then([&](const Metric<S>& g) { return finished(algebra_, contraction(g, c_, o.c_, zero_scalar())); });
}

template <CliffordScalar S>
auto CliffordElement<S>::right_contraction(const CliffordElement& o) const -> Result<CliffordElement> {
    return zip_results(reverse(), o.reverse())
        .and_then([](const auto& p) { return std::get<1>(p).left_contraction(std::get<0>(p)); })
        .and_then([](const CliffordElement& r) { return r.reverse(); });
}

template <CliffordScalar S>
auto CliffordElement<S>::scalar_product(const CliffordElement& o) const -> Result<S> {
    // Only equal grades give numbers, and there the contraction is the grade 0 part of the product.
    return left_contraction(o).transform([](const CliffordElement& p) { return p.c_.front(); });
}

template <CliffordScalar S>
auto CliffordElement<S>::commutator_product(const CliffordElement& o) const -> Result<CliffordElement> {
    return zip_results(multiply(o), o.multiply(*this), whole(2).reciprocal().and_then(number<S>)).and_then([](const auto& p) {
        const auto& [ab, ba, half] = p;
        return ab.subtract(ba).and_then([&](const CliffordElement& d) { return d.scale(half); });
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::regressive(const CliffordElement& o) const -> Result<CliffordElement> {
    return zip_results(complement(), o.complement())
        .and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); })
        .and_then([](const CliffordElement& w) { return w.left_complement(); });
}

namespace {

// The coefficients with a sign for the grade.
template <class S>
auto with_grade_signs(const std::vector<S>& c, const auto& negative) -> std::vector<S> {
    std::vector<S> out;
    out.reserve(c.size());
    for (std::size_t m = 0; m < c.size(); ++m) {
        out.push_back(signed_by(negative(grade_of(m)), c[m]));
    }
    return out;
}
template <class S>
auto selected(const std::vector<S>& c, const S& zero, const auto& wanted) -> std::vector<S> {
    std::vector<S> out(c.size(), zero);
    for (std::size_t m = 0; m < c.size(); ++m) {
        if (wanted(m)) {
            out[m] = c[m];
        }
    }
    return out;
}

}  // namespace

template <CliffordScalar S>
auto CliffordElement<S>::reverse() const -> Result<CliffordElement> {
    return finished(algebra_, with_grade_signs(c_, [](std::size_t k) { return k % 4 >= 2; }));
}

template <CliffordScalar S>
auto CliffordElement<S>::grade_involution() const -> Result<CliffordElement> {
    return finished(algebra_, with_grade_signs(c_, [](std::size_t k) { return k % 2 == 1; }));
}

template <CliffordScalar S>
auto CliffordElement<S>::clifford_conjugate() const -> Result<CliffordElement> {
    return finished(algebra_, with_grade_signs(c_, [](std::size_t k) { return k % 4 == 1 || k % 4 == 2; }));
}

template <CliffordScalar S>
auto CliffordElement<S>::grade(std::size_t k) const -> Result<CliffordElement> {
    return finished(algebra_, selected(c_, zero_scalar(), [&](std::size_t m) { return grade_of(m) == k; }));
}

template <CliffordScalar S>
auto CliffordElement<S>::even_part() const -> Result<CliffordElement> {
    return finished(algebra_, selected(c_, zero_scalar(), [](std::size_t m) { return grade_of(m) % 2 == 0; }));
}

template <CliffordScalar S>
auto CliffordElement<S>::grades() const -> std::vector<std::size_t> {
    std::set<std::size_t> out;
    for (std::size_t m = 0; m < c_.size(); ++m) {
        if (!vanishes(c_[m])) {
            out.insert(grade_of(m));
        }
    }
    return {out.begin(), out.end()};
}

template <CliffordScalar S>
auto CliffordElement<S>::complement() const -> Result<CliffordElement> {
    std::vector<S> c(c_.size(), zero_scalar());
    for (std::size_t m = 0; m < c_.size(); ++m) {
        const std::size_t other = m ^ (c_.size() - 1);
        c[other] = signed_by(odd_order(m, other), c_[m]);
    }
    return finished(algebra_, std::move(c));
}

template <CliffordScalar S>
auto CliffordElement<S>::left_complement() const -> Result<CliffordElement> {
    std::vector<S> c(c_.size(), zero_scalar());
    for (std::size_t m = 0; m < c_.size(); ++m) {
        const std::size_t other = m ^ (c_.size() - 1);
        c[other] = signed_by(odd_order(other, m), c_[m]);
    }
    return finished(algebra_, std::move(c));
}

template <CliffordScalar S>
auto CliffordElement<S>::dual() const -> Result<CliffordElement> {
    // I times its reverse is det g.
    return algebra_.determinant()
        .reciprocal()
        .transform_error([](MathError) { return MathError::domain_error; })
        .and_then(number<S>)
        .and_then([&](const S& factor) {
            return pseudoscalar(algebra_).and_then([](const CliffordElement& i) { return i.reverse(); }).and_then([&](const CliffordElement& i) {
                return i.scale(factor);
            });
        })
        .and_then([&](const CliffordElement& inverse_of_i) { return left_contraction(inverse_of_i); });
}

namespace {

// The numbers C(k), k = 1 .. N, and N C(N-1) - U(N-1) of Shirokov's theorem 4 with U = A.
template <class S>
struct LeVerrier {
    std::vector<S> numbers;
    CliffordElement<S> adjugate;
};
template <class S>
auto leverrier(const CliffordElement<S>& a) -> Result<LeVerrier<S>> {
    const CliffordAlgebra& algebra = a.algebra();
    if (algebra.generators() > CliffordElement<S>::kMaxInverseGenerators) {
        return make_error<LeVerrier<S>>(MathError::not_implemented);
    }
    const std::int64_t size = std::int64_t{1} << ((algebra.generators() + 1) / 2);
    // C(k) = N / k times the grade 0 part of U(k), and U(k + 1) = U (U(k) - C(k)).
    const auto trace_of = [&](const CliffordElement<S>& u, std::int64_t k) {
        return BigRational::make(BigInt::from_i64(size), BigInt::from_i64(k)).and_then(number<S>).and_then([&](const S& f) {
            return tidied(product_of(f, u.coefficients().front()));
        });
    };
    const auto shifted = [&](const CliffordElement<S>& u, const S& c) {
        return CliffordElement<S>::scalar(algebra, c).and_then([&](const CliffordElement<S>& s) { return u.subtract(s); });
    };
    return number<S>(whole(1)).and_then([&](const S& one) {
        return CliffordElement<S>::scalar(algebra, one).and_then([&](const CliffordElement<S>& unit) {
            // The state after step k: U(k) - C(k), which is 1 before the first step (up to the sign of the adjugate).
            const auto steps = std::views::iota(std::int64_t{1}, size + 1);
            return try_fold(steps, LeVerrier<S>{{}, unit}, [&](LeVerrier<S> state, std::int64_t k) {
                return a.multiply(state.adjugate).and_then([&](const CliffordElement<S>& u) {
                    return trace_of(u, k).and_then([&](const S& c) {
                        return shifted(u, c).transform([&](const CliffordElement<S>& next) {
                            state.numbers.push_back(c);
                            // The last U(N) - C(N) is 0; the adjugate is the one before, with the other sign.
                            return LeVerrier<S>{std::move(state.numbers), k == size ? state.adjugate : next};
                        });
                    });
                });
            });
        });
    });
}

}  // namespace

template <CliffordScalar S>
auto CliffordElement<S>::characteristic_polynomial() const -> Result<std::vector<S>> {
    return zip_results(leverrier(*this), number<S>(whole(1))).and_then([](const auto& p) {
        const auto& [l, one] = p;
        std::vector<S> out;
        for (const S& c : l.numbers | std::views::reverse) {
            out.push_back(opposite(c));
        }
        out.push_back(one);
        return try_transform(out, [](const S& c) { return tidied(c); });
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::inverse() const -> Result<CliffordElement> {
    if constexpr (std::same_as<S, double>) {
        if (algebra_.generators() > kMaxInverseGenerators) {
            return make_error<CliffordElement>(is_zero() ? MathError::division_by_zero : MathError::not_implemented);
        }
        // The matrix of X -> A X, whose columns are the products with the basis blades.
        return try_transform(std::views::iota(std::size_t{0}, c_.size()), [&](std::size_t j) {
            return from_terms(algebra_, {{static_cast<std::uint32_t>(j), 1.0}}).and_then([&](const CliffordElement& e) { return multiply(e); });
        }).and_then([&](const std::vector<CliffordElement>& columns) {
            RealMatrix m(c_.size(), c_.size());
            for (std::size_t i = 0; i < c_.size(); ++i) {
                for (std::size_t j = 0; j < c_.size(); ++j) {
                    m.set(i, j, columns[j].c_[i]);
                }
            }
            std::vector<double> one(c_.size());
            one.front() = 1.0;
            return RealLu::factorize(std::move(m)).and_then([&](const RealLu& lu) { return lu.solve(one); });
        }).transform_error([](MathError e) { return e == MathError::domain_error ? MathError::division_by_zero : e; })
            .and_then([&](DenseSolution s) { return finished(algebra_, std::move(s.x)); });
    } else {
        // A versor times its reverse, or its Clifford conjugate, is a number.
        for (const auto& candidate : {reverse(), clifford_conjugate()}) {
            const auto product = candidate.and_then([&](const CliffordElement& x) { return multiply(x); });
            const auto is_number = product.transform([](const CliffordElement& p) {
                return !vanishes(p.c_.front()) && std::ranges::all_of(p.c_ | std::views::drop(1), [](const S& v) { return vanishes(v); });
            });
            if (is_number == true) {
                return product.and_then([](const CliffordElement& p) { return one_over(p.c_.front()); }).and_then([&](const S& f) {
                    return candidate.and_then([&](const CliffordElement& x) { return x.scale(f); });
                });
            }
        }
        return leverrier(*this).and_then([](const LeVerrier<S>& l) {
            // A adjugate = C(N): with X = U(N-1) - C(N-1), A X = U(N) = C(N).
            return one_over(l.numbers.back()).and_then([&](const S& f) { return l.adjugate.scale(f); });
        });
    }
}

template <CliffordScalar S>
auto CliffordElement<S>::pow(std::int64_t exponent) const -> Result<CliffordElement> {
    if (exponent > 1024 || exponent < -1024) {
        return make_error<CliffordElement>(MathError::not_implemented);
    }
    if (exponent < 0) {
        return inverse().and_then([&](const CliffordElement& i) { return i.pow(-exponent); });
    }
    const auto bits = std::views::iota(0, static_cast<int>(std::bit_width(static_cast<std::uint64_t>(exponent)))) | std::views::reverse;
    return number<S>(whole(1)).and_then([&](S one) { return scalar(algebra_, std::move(one)); }).and_then([&](CliffordElement start) {
        return try_fold(bits, std::move(start), [&](const CliffordElement& p, int b) {
            return p.multiply(p).and_then([&](CliffordElement s) { return (exponent >> b & 1) != 0 ? s.multiply(*this) : Result<CliffordElement>{std::move(s)}; });
        });
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::outermorphism(const std::vector<CliffordElement>& images) const -> Result<CliffordElement> {
    const bool vectors = std::ranges::all_of(images, [&](const CliffordElement& v) {
        return v.algebra_ == images.front().algebra_ && std::ranges::all_of(v.grades(), [](std::size_t k) { return k == 1; });
    });
    if (images.size() != algebra_.generators() || !vectors) {
        return make_error<CliffordElement>(MathError::domain_error);
    }
    if (images.empty()) {
        return *this;
    }
    const CliffordAlgebra& target = images.front().algebra_;
    return number<S>(whole(1)).and_then([&](const S& one) { return scalar(target, one); }).and_then([&](const CliffordElement& unit) {
        // The images of the blades, each from the one without its last generator.
        std::vector<CliffordElement> blades{unit};
        return try_fold(std::views::iota(std::size_t{0}, c_.size()), std::vector<S>(target.dimension(), zero_scalar()),
                        [&](std::vector<S> sum, std::size_t m) -> Result<std::vector<S>> {
                            if (m != 0) {
                                const auto last = static_cast<std::size_t>(std::bit_width(m)) - 1;
                                const auto next = blades[m ^ bit(last)].outer(images[last]).transform([&](CliffordElement b) {
                                    blades.push_back(std::move(b));
                                    return true;
                                });
                                if (!next) {
                                    return next.transform([&](bool) { return sum; });
                                }
                            }
                            return plus(std::move(sum), scaled(c_[m], blades[m].c_));
                        })
            .and_then([&](std::vector<S> c) { return finished(target, std::move(c)); });
    });
}

template <CliffordScalar S>
auto CliffordElement<S>::exp() const -> Result<CliffordElement>
    requires std::same_as<S, double>
{
    return metric_of<double>(algebra_).and_then([&](const Metric<double>& g) -> Result<CliffordElement> {
        // A bound of the norm of x -> A x for the sum of absolute values: a generator adds at most 1 + the sum of its row.
        double size = 0.0;
        for (std::size_t m = 0; m < c_.size(); ++m) {
            double blade = std::abs(c_[m]);
            for (std::size_t k = 0; k < g.size(); ++k) {
                const double row = std::ranges::fold_left(g[k], 0.0, [](double sum, double v) { return sum + std::abs(v); });
                blade *= (m & bit(k)) != 0 ? std::max(1.0, algebra_.is_diagonal() ? row : 1.0 + row) : 1.0;
            }
            size += blade;
        }
        if (!(size <= 500.0)) {
            return make_error<CliffordElement>(MathError::not_implemented);
        }
        const int halvings = std::max(0, std::ilogb(std::max(size, 1e-300)) + 2);
        // The number part commutes with the rest and is taken out, so that it costs no digits.
        std::vector<double> rest = c_;
        const double number_part = std::exchange(rest.front(), 0.0);
        std::ranges::for_each(rest, [&](double& v) { v = std::ldexp(v, -halvings); });
        const CliffordElement small{algebra_, std::move(rest)};
        constexpr std::array<int, 18> kTerms{18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1};
        return scalar(algebra_, 1.0)
            .and_then([&](const CliffordElement& one) {
                return try_fold(kTerms, one, [&](const CliffordElement& sum, int k) {
                    return small.multiply(sum).and_then([&](const CliffordElement& p) { return p.scale(1.0 / k); }).and_then([&](const CliffordElement& p) { return one.add(p); });
                });
            })
            .and_then([&](CliffordElement power) {
                return try_fold(std::views::iota(0, halvings), std::move(power), [](const CliffordElement& p, int) { return p.multiply(p); });
            })
            .and_then([&](const CliffordElement& e) { return e.scale(std::exp(number_part)); });
    });
}

template class CliffordElement<double>;
template class CliffordElement<BigRational>;
template class CliffordElement<Expr>;

auto as_clifford_element(const Multivector& a) -> Result<CliffordElement<BigRational>> {
    return CliffordAlgebra::make(a.signature()).and_then([&](CliffordAlgebra algebra) {
        return CliffordElement<BigRational>::from_terms(std::move(algebra), a.terms());
    });
}

auto as_multivector(const CliffordElement<BigRational>& a) -> Result<Multivector> {
    const Signature s = a.algebra().signature();
    if (CliffordAlgebra::make(s) != a.algebra()) {
        return make_error<Multivector>(MathError::domain_error);
    }
    Multivector::Terms terms;
    for (std::size_t m = 0; m < a.coefficients().size(); ++m) {
        terms.emplace(static_cast<std::uint32_t>(m), a.coefficients()[m]);
    }
    return Multivector::make(s, std::move(terms));
}

}  // namespace nimblecas
