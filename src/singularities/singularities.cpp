// The implementation of nimblecas.singularities.
// @author Olumuyiwa Oluwasanmi

module nimblecas.singularities;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.solve;
import nimblecas.expr_operators;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using Value = std::complex<double>;
using Coef = ComplexParts;
using Coefs = std::vector<Coef>;

constexpr std::size_t kMostTerms = 72;
constexpr std::int64_t kMostExponent = 64;
constexpr std::size_t kMostNodes = 800;
constexpr std::size_t kMostPoints = 1000;

// Why a series was not found. `precision` asks for more terms.
struct Failure {
    MathError error = MathError::not_implemented;
    bool precision = false;
};
template <class T>
using Attempt = std::expected<T, Failure>;

auto refuse(MathError error = MathError::not_implemented) -> std::unexpected<Failure> { return std::unexpected(Failure{error}); }
auto more_terms() -> std::unexpected<Failure> { return std::unexpected(Failure{MathError::not_implemented, true}); }
template <class T>
auto lift(Result<T> r) -> Attempt<T> {
    return std::move(r).transform_error([](MathError e) { return Failure{e}; });
}

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto coef(std::int64_t n) -> Coef { return {num(n), num(0)}; }
auto inverse(const Expr& e) -> Expr { return Expr::power(e, num(-1)); }
auto as_expr(const Coef& c) -> Expr { return c.im == num(0) ? c.re : c.re + Expr::symbol("i") * c.im; }

auto small_integer(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    const auto n = c ? get_ref<std::int64_t>(c->get().value) : std::nullopt;
    return n ? std::optional{n->get()} : std::nullopt;
}
auto rational_value(const Expr& e) -> std::optional<Rational> {
    if (const auto n = small_integer(e)) {
        return Rational::from_int(*n);
    }
    const auto c = get_ref<ConstantNode>(e.node().value);
    const auto f = c ? get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value) : std::nullopt;
    const auto r = f ? Rational::make(f->get().first, f->get().second) : make_error<Rational>(MathError::domain_error);
    return r ? std::optional{*r} : std::nullopt;
}

// --- Coefficients -----------------------------------------------------------------

auto formed(const Expr& re, const Expr& im) -> Attempt<Coef> {
    if (re.size() + im.size() > kMostNodes) {
        return refuse();  // it would take seconds
    }
    return lift(real_form(re).and_then([&](const Expr& u) { return real_form(im).transform([&](const Expr& v) { return Coef{u, v}; }); }));
}

// A sum of products a b s / d, which is brought to its form once.
class Sum {
public:
    auto add(const Coef& a, const Coef& b, const Expr& s = Expr::integer(1)) -> void {
        re_.push_back(s * (a.re * b.re - a.im * b.im));
        im_.push_back(s * (a.re * b.im + a.im * b.re));
    }
    auto add(const Coef& a) -> void {
        re_.push_back(a.re);
        im_.push_back(a.im);
    }
    [[nodiscard]] auto over(std::int64_t d) const -> Attempt<Coef> {
        return formed(Expr::sum(re_) * inverse(num(d)), Expr::sum(im_) * inverse(num(d)));
    }

private:
    std::vector<Expr> re_{Expr::integer(0)};
    std::vector<Expr> im_{Expr::integer(0)};
};

auto times(const Coef& a, const Coef& b) -> Attempt<Coef> {
    Sum s;
    s.add(a, b);
    return s.over(1);
}
auto plus(const Coef& a, const Coef& b) -> Attempt<Coef> { return formed(a.re + b.re, a.im + b.im); }

auto is_zero(const Coef& c) -> bool { return c.re == num(0) && c.im == num(0); }

// Whether c is zero, or nothing. The form has decided most cases.
auto decided_zero(const Coef& c) -> std::optional<bool> {
    if (is_zero(c)) {
        return true;
    }
    const auto a = prove_zero(c.re).value_or(Proof::undecided);
    const auto b = prove_zero(c.im).value_or(Proof::undecided);
    if (a == Proof::no || b == Proof::no) {
        return false;
    }
    return a == Proof::yes && b == Proof::yes ? std::optional{true} : std::nullopt;
}

auto constant_function(const std::string& name, const Coef& a) -> Attempt<Coef> {
    return lift(complex_parts(Expr::apply(name, {as_expr(a)})));
}

// --- Series in w = z - point ----------------------------------------------------------

// The sum of c[k] w^(low + k). Unless it is exact there is an unknown rest from the exponent end() on.
struct Series {
    std::int64_t low = 0;
    Coefs c;
    bool exact = true;

    [[nodiscard]] auto end() const -> std::int64_t { return low + std::ssize(c); }
    [[nodiscard]] auto knows(std::int64_t n) const -> bool { return exact || n < end(); }
    [[nodiscard]] auto at(std::int64_t n) const -> Coef {
        const std::int64_t k = n - low;
        return k >= 0 && k < std::ssize(c) ? c[static_cast<std::size_t>(k)] : coef(0);
    }
};

auto constant_series(const Coef& c) -> Series { return is_zero(c) ? Series{} : Series{.low = 0, .c = {c}, .exact = true}; }

auto cut(Series s, std::size_t most) -> Series {
    if (s.c.size() > most) {
        s.exact = s.exact && std::ranges::all_of(s.c | std::views::drop(most), is_zero);
        s.c.erase(std::next(s.c.begin(), static_cast<std::ptrdiff_t>(most)), s.c.end());
    }
    return s;
}

// Coefficients 0 .. count - 1 made one after the other from those before.
template <class F>
auto grown(std::size_t count, const Coef& first, F next) -> Attempt<Coefs> {
    Coefs out{first};
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, count)), [&](std::size_t n) -> Attempt<void> {
        return next(std::as_const(out), static_cast<std::int64_t>(n)).transform([&](const auto& c) { out.push_back(c); });
    }).and_then([&]() -> Attempt<Coefs> { return std::move(out); });
}

auto added(const Series& a, const Series& b, std::size_t most) -> Attempt<Series> {
    if (a.exact && a.c.empty()) {
        return b;
    }
    if (b.exact && b.c.empty()) {
        return a;
    }
    const std::int64_t low = std::min(a.low, b.low);
    std::int64_t end = std::max(a.end(), b.end());
    end = a.exact ? end : std::min(end, a.end());
    end = b.exact ? end : std::min(end, b.end());
    Series out{.low = std::min(low, end), .c = {}, .exact = a.exact && b.exact};
    return try_for_each(std::views::iota(std::int64_t{low}, std::max<std::int64_t>(low, end)), [&](std::int64_t n) -> Attempt<void> {
        return plus(a.at(n), b.at(n)).transform([&](auto c) { out.c.push_back(std::move(c)); });
    }).and_then([&]() -> Attempt<Series> { return cut(std::move(out), most); });
}

auto multiplied(const Series& a, const Series& b, std::size_t most) -> Attempt<Series> {
    if ((a.exact && a.c.empty()) || (b.exact && b.c.empty())) {
        return Series{};
    }
    std::int64_t count = std::ssize(a.c) + std::ssize(b.c) - 1;
    count = a.exact ? count : std::min<std::int64_t>(count, std::ssize(a.c));
    count = b.exact ? count : std::min<std::int64_t>(count, std::ssize(b.c));
    Series out{.low = a.low + b.low, .c = {}, .exact = a.exact && b.exact};
    if (count > static_cast<std::int64_t>(most)) {
        count = static_cast<std::int64_t>(most);
        out.exact = false;
    }
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, count)), [&](std::int64_t n) -> Attempt<void> {
        Sum s;
        for (std::int64_t k = std::max<std::int64_t>(0, n - std::ssize(b.c) + 1); k <= n && k < std::ssize(a.c); ++k) {
            s.add(a.at(a.low + k), b.at(b.low + n - k));
        }
        return s.over(1).transform([&](auto c) { out.c.push_back(std::move(c)); });
    }).and_then([&]() -> Attempt<Series> { return std::move(out); });
}

// Without the leading zeros: c is empty for the zero function, and otherwise c[0] is proved nonzero.
auto stripped(Series s) -> Attempt<Series> {
    std::size_t zeros = 0;
    for (const Coef& c : s.c) {
        const auto zero = decided_zero(c);
        if (!zero) {
            return refuse();
        }
        if (!*zero) {
            break;
        }
        ++zeros;
    }
    s.c.erase(s.c.begin(), std::next(s.c.begin(), static_cast<std::ptrdiff_t>(zeros)));
    s.low += static_cast<std::int64_t>(zeros);
    if (s.c.empty()) {
        return s.exact ? Attempt<Series>{Series{}} : more_terms();
    }
    return s;
}

// How many coefficients of a function of s are known, for s without negative powers.
auto known(const Series& s, std::size_t most) -> std::size_t {
    return s.exact ? most : static_cast<std::size_t>(std::clamp<std::int64_t>(s.end(), 0, static_cast<std::int64_t>(most)));
}
auto is_constant(const Series& s) -> bool { return s.exact && (s.c.empty() || (s.low == 0 && s.c.size() == 1)); }

auto from_start(Coefs c, bool exact) -> Series { return {.low = 0, .c = std::move(c), .exact = exact}; }

// s^r for a stripped nonzero s: s P' = r s' P.
auto powered(const Series& s, const Coef& r, std::int64_t new_low, std::size_t most) -> Attempt<Series> {
    const std::size_t count = s.exact ? most : std::min(most, s.c.size());
    const Coef lead = s.c.front();
    return zip_results(lift(complex_parts(Expr::power(as_expr(lead), as_expr(r)))), lift(complex_parts(inverse(as_expr(lead))))).and_then(unpacked([&](const auto& first, const auto& down) -> Attempt<Series> {
        if (s.exact && s.c.size() == 1) {
            return Series{.low = new_low, .c = {first}, .exact = true};
        }
        return grown(count, first,
                     [&](const Coefs& p, std::int64_t n) -> Attempt<Coef> {
                         Sum sum;
                         return try_for_each(std::views::iota(std::int64_t{1}) | std::views::take_while([&](std::int64_t k) { return k <= n && k < std::ssize(s.c); }), [&](std::int64_t k) -> Attempt<void> {
                             const Coef weight{num(k) * r.re - num(n - k), num(k) * r.im};
                             Sum term;
                             term.add(weight, s.at(s.low + k));
                             return term.over(1).transform([&](const auto& w) { sum.add(w, p.at(static_cast<std::size_t>(n - k))); });
                         }).and_then([&]() -> Attempt<Coef> { return sum.over(n).and_then([&](const Coef& c) { return times(c, down); }); });
                     })
            .transform([&](Coefs c) { return Series{.low = new_low, .c = std::move(c), .exact = false}; });
    }));
}

// sum over k of k s_k y_(n - k), over n: the coefficient of y s' integrated.
auto chained(const Series& s, const Coefs& y, std::int64_t n, const Expr& sign = Expr::integer(1)) -> Attempt<Coef> {
    Sum sum;
    for (std::int64_t k = std::max<std::int64_t>(1, s.low); k <= n && k < s.end(); ++k) {
        sum.add(s.at(k), y.at(static_cast<std::size_t>(n - k)), sign * num(k));
    }
    return sum.over(n);
}

auto exponential(const Series& s, std::size_t most) -> Attempt<Series> {
    return constant_function("exp", s.at(0)).and_then([&](const Coef& first) {
        if (is_constant(s)) {
            return Attempt<Series>{constant_series(first)};
        }
        return grown(known(s, most), first, [&](const Coefs& y, std::int64_t n) { return chained(s, y, n); })
            .transform([](Coefs c) { return from_start(std::move(c), false); });
    });
}

// The pair (sin s, cos s), or (sinh s, cosh s).
auto wave_pair(const Series& s, bool circular, std::size_t most) -> Attempt<std::pair<Series, Series>> {
    return zip_results(constant_function(circular ? "sin" : "sinh", s.at(0)), constant_function(circular ? "cos" : "cosh", s.at(0))).and_then(unpacked([&](const auto& a, const auto& b) -> Attempt<std::pair<Series, Series>> {
        if (is_constant(s)) {
            return std::pair{constant_series(a), constant_series(b)};
        }
        Coefs sine{a};
        Coefs cosine{b};
        return try_for_each(std::views::iota(std::int64_t{1}, std::max<std::int64_t>(1, static_cast<std::int64_t>(known(s, most)))), [&](std::int64_t n) -> Attempt<void> {
            return zip_results(chained(s, cosine, n), chained(s, sine, n, num(circular ? -1 : 1))).and_then(unpacked([&](const auto& up, const auto& down) -> Attempt<void> {
                sine.push_back(up);
                cosine.push_back(down);
                return {};
            }));
        }).and_then([&]() -> Attempt<std::pair<Series, Series>> { return std::pair{from_start(std::move(sine), false), from_start(std::move(cosine), false)}; });
    }));
}

// The function with this value at 0 and the derivative s' g.
auto integrated(const Series& s, const Series& g, const Coef& start, std::size_t most) -> Attempt<Series> {
    const std::size_t count = std::min(known(s, most), g.exact ? most : g.c.size() + 1);
    return grown(count, start,
                 [&](const Coefs&, std::int64_t n) -> Attempt<Coef> {
                     Sum sum;
                     for (std::int64_t k = std::max<std::int64_t>(1, s.low); k <= n && k < s.end(); ++k) {
                         sum.add(s.at(k), g.at(n - k), num(k));
                     }
                     return sum.over(n);
                 })
        .transform([](Coefs c) { return from_start(std::move(c), false); });
}

// The value of a function with cuts, refused on a cut: there one side only is continuous.
auto value_off_cut(const std::string& name, const Coef& a) -> Attempt<Coef> {
    const auto real = decided_zero({a.im, num(0)});
    const auto imaginary = decided_zero({a.re, num(0)});
    if (!real || !imaginary) {
        return refuse();
    }
    const auto v = eval_complex(as_expr(a), {});
    if (!v && (*real || *imaginary)) {
        return refuse();  // a parameter, whose sign is not known
    }
    const double x = v ? v->real() : 0.0;
    const double y = v ? v->imag() : 0.0;
    const bool on_cut = name == "ln"                          ? *real && x < 0
                        : name == "atan" || name == "asinh"   ? *imaginary && std::abs(y) > 1.0 - 1e-9
                                                              : *real && std::abs(x) > 1.0 - 1e-9;
    return on_cut ? Attempt<Coef>{refuse()} : constant_function(name, a);
}

// --- Germs: sums of exp(polar part) times a series ---------------------------------------

// polar[k] belongs to w^-(k + 1). Functions with different polar parts are independent over the
// functions with at most a pole, so a germ with a nonzero term whose polar part is not 0 has an
// essential singularity.
struct Term {
    Coefs polar;
    Series m;
};
using Germ = std::vector<Term>;

auto regular(Series s) -> Germ { return Germ{{{}, std::move(s)}}; }

auto same_polar(const Coefs& a, const Coefs& b) -> Attempt<bool> {
    return try_find_first(std::views::iota(0UZ, std::max(a.size(), b.size())), [&](std::size_t k) -> Attempt<std::optional<bool>> {
        const Coef u = k < a.size() ? a[k] : coef(0);
        const Coef v = k < b.size() ? b[k] : coef(0);
        return formed(u.re - v.re, u.im - v.im).transform(decided_zero).and_then([&](const auto& zero) -> Attempt<std::optional<bool>> {
            if (!zero) {
                return refuse();
            }
            if (!*zero) {
                return false;
            }
            return {};
        });
    }).and_then([&](auto decided) -> Attempt<bool> {
        if (decided) {
            return *std::move(decided);
        }
        return true;
    });
}

auto merged(Germ g, const Term& t, std::size_t most) -> Attempt<Germ> {
    return try_find_first(g, [&](Term& old) -> Attempt<std::optional<Germ>> {
        return same_polar(old.polar, t.polar).and_then([&](const auto& same) -> Attempt<std::optional<Germ>> {
            if (same) {
                return added(old.m, t.m, most).transform([&](Series s) {
                    old.m = std::move(s);
                    return std::move(g);
                });
            }
            return {};
        });
    }).and_then([&](auto decided) -> Attempt<Germ> {
        if (decided) {
            return *std::move(decided);
        }
        g.push_back(t);
        return g;
    });
}

auto sum_of(const Germ& a, const Germ& b, std::size_t most) -> Attempt<Germ> {
    return try_fold(b, a, [&](Germ g, const Term& t) { return merged(std::move(g), t, most); });
}

auto product_of(const Germ& a, const Germ& b, std::size_t most) -> Attempt<Germ> {
    Germ out;
    return try_for_each(a, [&](const Term& s) -> Attempt<void> {
        return try_for_each(b, [&](const Term& t) -> Attempt<void> {
            Coefs polar;
            return try_for_each(std::views::iota(0UZ, std::max(s.polar.size(), t.polar.size())), [&](std::size_t k) -> Attempt<void> {
                return plus(k < s.polar.size() ? s.polar[k] : coef(0), k < t.polar.size() ? t.polar[k] : coef(0)).transform([&](const auto& c) { polar.push_back(c); });
            }).and_then([&] { return multiplied(s.m, t.m, most).and_then([&](Series m) { return merged(std::move(out), {std::move(polar), std::move(m)}, most); }); }).transform(assign_to(out));
        });
    }).and_then([&]() -> Attempt<Germ> { return std::move(out); });
}

// The only term, which must have no polar part.
auto meromorphic(const Germ& g) -> Attempt<Series> {
    if (g.empty()) {
        return Series{};
    }
    const bool plain = g.size() == 1 && std::ranges::all_of(g.front().polar, is_zero);
    return plain ? Attempt<Series>{g.front().m} : refuse();
}

// A series without negative powers; more terms when the constant one is unknown.
auto without_pole(const Germ& g) -> Attempt<Series> {
    return meromorphic(g).and_then([](Series s) { return s.low >= 0 && !s.c.empty() ? Attempt<Series>{std::move(s)} : stripped(std::move(s)); })
        .and_then([](Series s) -> Attempt<Series> {
            if (s.c.empty()) {
                return s;
            }
            return s.low < 0 ? Attempt<Series>{refuse()} : Attempt<Series>{std::move(s)};
        });
}

auto exp_germ(const Series& s, std::size_t most) -> Attempt<Germ> {
    if (s.low >= 0) {
        return exponential(s, most).transform(regular);
    }
    if (!s.knows(0)) {
        return more_terms();
    }
    Coefs polar;
    for (std::int64_t n = -1; n >= s.low; --n) {
        polar.push_back(s.at(n));
    }
    if (std::ssize(polar) > kMostExponent) {
        return refuse();
    }
    Series rest{.low = 0, .c = {}, .exact = s.exact};
    for (std::int64_t n = 0; n < s.end(); ++n) {
        rest.c.push_back(s.at(n));
    }
    return exponential(rest, most).transform([&](Series m) { return Germ{{std::move(polar), std::move(m)}}; });
}

auto integer_power(const Germ& g, std::int64_t n, std::size_t most) -> Attempt<Germ> {
    if (std::abs(n) > kMostExponent) {
        return refuse();
    }
    if (n >= 0) {
        Attempt<Germ> out{regular(constant_series(coef(1)))};
        for (std::int64_t k = 0; k < n; ++k) {
            out = out.and_then([&](const Germ& so_far) { return product_of(so_far, g, most); });
        }
        return out;
    }
    if (g.size() > 1) {
        return refuse();  // a sum with an essential part may vanish at points as close as one likes
    }
    return (g.empty() ? Attempt<Series>{Series{}} : stripped(g.front().m)).and_then([&](const Series& s) -> Attempt<Germ> {
        if (s.c.empty()) {
            return refuse(MathError::division_by_zero);
        }
        Coefs polar;
        return try_for_each(g.front().polar, [&](const Coef& c) -> Attempt<void> {
            return times(c, coef(n)).transform([&](const auto& scaled) { polar.push_back(scaled); });
        }).and_then([&]() -> Attempt<Germ> { return powered(s, coef(n), s.low * n, most).transform([&](Series m) { return Germ{{std::move(polar), std::move(m)}}; }); });
    });
}

struct Context {
    std::string z;
    Expr symbol;
    Coef point;
    std::size_t most;
};

auto germ_of(const Expr& e, const Context& at) -> Attempt<Germ>;

auto logarithm(const Series& s, std::size_t most) -> Attempt<Germ> {
    if (s.c.empty()) {
        return refuse(MathError::domain_error);
    }
    if (s.low != 0) {
        return refuse();
    }
    return value_off_cut("ln", s.c.front()).and_then([&](const Coef& start) -> Attempt<Germ> {
        if (is_constant(s)) {
            return regular(constant_series(start));
        }
        return powered(s, coef(-1), 0, most)
            .and_then([&](const Series& g) { return integrated(s, g, start, most); })
            .transform(regular);
    });
}

// s' (1 + sign s^2)^exponent integrated: atan, atanh, asin and asinh.
auto inverse_function(const std::string& name, const Series& s, std::size_t most) -> Attempt<Germ> {
    const bool minus = name == "atanh" || name == "asin";
    const Coef exponent = name == "atan" || name == "atanh" ? coef(-1) : Coef{inverse(num(-2)), num(0)};
    return value_off_cut(name, s.at(0)).and_then([&](const Coef& start) -> Attempt<Germ> {
        if (is_constant(s)) {
            return regular(constant_series(start));
        }
        return multiplied(s, s, most)
            .and_then([&](const Series& square) { return multiplied(square, constant_series(coef(minus ? -1 : 1)), most); })
            .and_then([&](const Series& square) { return added(constant_series(coef(1)), square, most); })
            .and_then(stripped)
            .and_then([&](const Series& base) -> Attempt<Series> {
                return base.c.empty() || base.low != 0 ? Attempt<Series>{refuse()} : powered(base, exponent, 0, most);
            })
            .and_then([&](const Series& g) { return integrated(s, g, start, most); })
            .transform(regular);
    });
}

auto scaled(const Series& s, const Coef& c, std::size_t most) -> Attempt<Series> { return multiplied(s, constant_series(c), most); }

// sin, cos, sinh or cosh of something with a pole, from two exponentials.
auto polar_wave(const std::string& name, const Series& s, std::size_t most) -> Attempt<Germ> {
    const bool circular = name == "sin" || name == "cos";
    const bool even = name == "cos" || name == "cosh";
    const Expr half = inverse(num(2));
    const Coef unit = circular ? Coef{num(0), num(1)} : coef(1);
    const Coef back = circular ? Coef{num(0), num(-1)} : coef(-1);
    const Coef weight = name == "sin" ? Coef{num(0), -half} : Coef{half, num(0)};
    const Coef other = even ? weight : Coef{-weight.re, -weight.im};
    const auto part = [&](const Coef& rate, const Coef& w) {
        return scaled(s, rate, most)
            .and_then([&](const Series& r) { return exp_germ(r, most); })
            .and_then([&](const Germ& g) { return product_of(g, regular(constant_series(w)), most); });
    };
    return part(unit, weight).and_then([&](const Germ& a) { return part(back, other).and_then([&](const Germ& b) { return sum_of(a, b, most); }); });
}

auto quotient(const Series& a, const Series& b, std::size_t most) -> Attempt<Germ> {
    return integer_power(regular(b), -1, most).and_then([&](const Germ& down) { return product_of(regular(a), down, most); });
}

auto call_of(const std::string& name, const Expr& argument, const Context& at) -> Attempt<Germ> {
    static const std::set<std::string, std::less<>> not_analytic{"abs", "conj", "re", "im", "arg", "sign"};
    static const std::map<std::string, std::pair<int, int>, std::less<>> ratios{
        // Which of (sine, cosine, one) is over which.
        {"tan", {0, 1}}, {"cot", {1, 0}}, {"sec", {2, 1}}, {"csc", {2, 0}}, {"tanh", {0, 1}}, {"coth", {1, 0}}, {"sech", {2, 1}}, {"csch", {2, 0}}};
    if (not_analytic.contains(name)) {
        return refuse(MathError::domain_error);
    }
    return germ_of(argument, at).and_then([&](const Germ& g) -> Attempt<Germ> {
        if (name == "exp" || name == "sin" || name == "cos" || name == "sinh" || name == "cosh") {
            return meromorphic(g).and_then([](Series s) { return s.low < 0 || s.c.empty() ? stripped(std::move(s)) : Attempt<Series>{std::move(s)}; })
                .and_then([&](const Series& s) -> Attempt<Germ> {
                    if (name == "exp") {
                        return exp_germ(s, at.most);
                    }
                    if (s.low < 0) {
                        return polar_wave(name, s, at.most);
                    }
                    return wave_pair(s, name.size() == 3, at.most).transform([&](const auto& pair) {
                        return regular(name.starts_with("sin") ? pair.first : pair.second);
                    });
                });
        }
        return without_pole(g).and_then([&](const Series& s) -> Attempt<Germ> {
            if (const auto ratio = ratios.find(name); ratio != ratios.end()) {
                return wave_pair(s, !name.ends_with("h"), at.most).and_then([&](const auto& pair) {
                    const std::array<Series, 3> parts{pair.first, pair.second, constant_series(coef(1))};
                    return quotient(parts.at(static_cast<std::size_t>(ratio->second.first)),
                                    parts.at(static_cast<std::size_t>(ratio->second.second)), at.most);
                });
            }
            if (name == "ln" || name == "log") {
                return stripped(s).and_then([&](const Series& t) { return logarithm(t, at.most); });
            }
            if (name == "atan" || name == "atanh" || name == "asin" || name == "asinh") {
                return inverse_function(name, s, at.most);
            }
            if (name == "acos") {
                const Coef quarter{Expr::symbol("pi") * inverse(num(2)), num(0)};
                return inverse_function("asin", s, at.most)
                    .and_then([&](const Germ& a) { return product_of(a, regular(constant_series(coef(-1))), at.most); })
                    .and_then([&](const Germ& a) { return sum_of(regular(constant_series(quarter)), a, at.most); });
            }
            return refuse();
        });
    });
}

auto power_of(const Expr& base, const Expr& exponent, const Context& at) -> Attempt<Germ> {
    if (!free_of(exponent, at.symbol)) {
        // b^g = exp(g ln b)
        return germ_of(Expr::apply("exp", {exponent * Expr::apply("ln", {base})}), at);
    }
    return lift(simplify(exponent)).and_then([&](const auto& simple) -> Attempt<Germ> {
        if (const auto n = small_integer(simple)) {
            return germ_of(base, at).and_then([&](const Germ& g) { return integer_power(g, *n, at.most); });
        }
        return germ_of(base, at).and_then(meromorphic).and_then(stripped).and_then([&](const Series& s) -> Attempt<Germ> {
            if (s.c.empty() || s.low != 0) {
                return refuse();
            }
            return value_off_cut("ln", s.c.front())
                .and_then([&](const Coef&) { return lift(complex_parts(simple)); })
                .and_then([&](const Coef& r) { return powered(s, r, 0, at.most); })
                .transform(regular);
        });
    });
}

auto germ_of(const Expr& e, const Context& at) -> Attempt<Germ> {
    if (free_of(e, at.symbol)) {
        return lift(complex_parts(e)).transform([](const Coef& c) { return regular(constant_series(c)); });
    }
    return std::visit(
        [&]<class T>(const T& node) -> Attempt<Germ> {
            if constexpr (std::same_as<T, SymbolNode>) {
                return regular({.low = 0, .c = {at.point, coef(1)}, .exact = true});
            } else if constexpr (std::same_as<T, AddNode>) {
                return try_fold(node.terms, Germ{}, [&](const Germ& sum, const Expr& t) {
                    return germ_of(t, at).and_then([&](const Germ& g) { return sum_of(sum, g, at.most); });
                });
            } else if constexpr (std::same_as<T, MulNode>) {
                return try_fold(node.factors, regular(constant_series(coef(1))), [&](const Germ& product, const Expr& t) {
                    return germ_of(t, at).and_then([&](const Germ& g) { return product_of(product, g, at.most); });
                });
            } else if constexpr (std::same_as<T, PowerNode>) {
                return power_of(node.base, node.exponent, at);
            } else if constexpr (std::same_as<T, FunctionNode>) {
                return node.args.size() == 1 ? call_of(node.name, node.args.front(), at) : Attempt<Germ>{refuse()};
            } else {
                return refuse();
            }
        },
        e.node().value);
}

// --- Reading a germ --------------------------------------------------------------------

// Without the terms that are 0, and with a proved leading coefficient in the others.
auto settled(const Germ& g) -> Attempt<Germ> {
    Germ out;
    return try_for_each(g, [&](const Term& t) -> Attempt<void> {
        return stripped(t.m).transform([&](const auto& s) {
            if (!s.c.empty()) {
                out.push_back({t.polar, s});
            }
        });
    }).and_then([&]() -> Attempt<Germ> { return std::move(out); });
}
auto has_essential(const Germ& g) -> bool {
    return std::ranges::any_of(g, [](const Term& t) { return !std::ranges::all_of(t.polar, is_zero); });
}

auto coefficient(const Germ& g, std::int64_t n) -> Attempt<Coef> {
    Sum sum;
    return try_find_first(g, [&](const Term& t) -> Attempt<std::optional<Coef>> {
        if (std::ranges::all_of(t.polar, is_zero)) {
            if (!t.m.knows(n)) {
                return more_terms();
            }
            sum.add(t.m.at(n));
            return {};
        }
        if (!t.m.exact) {
            return refuse();  // an infinite sum
        }
        if (t.m.end() - n > kMostExponent * 3) {
            return refuse();
        }
        if (t.m.end() <= n) {
            return {};
        }
        // The exponential in u = 1/w.
        Coefs polar{coef(0)};
        polar.append_range(t.polar);
        return exponential({.low = 0, .c = std::move(polar), .exact = true}, static_cast<std::size_t>(t.m.end() - n)).and_then([&](const auto& e) -> Attempt<std::optional<Coef>> {
            for (std::int64_t k = std::max(t.m.low, n); k < t.m.end(); ++k) {
                sum.add(t.m.at(k), e.at(k - n));
            }
            return {};
        });
    }).and_then([&](auto decided) -> Attempt<Coef> {
        if (decided) {
            return *std::move(decided);
        }
        return sum.over(1);
    });
}

// Runs `read` on the germ of f, with more terms until they suffice.
template <class F>
auto with_germ(const Expr& f, std::string_view z, const Expr& point, std::size_t start, F read)
    -> Result<typename std::invoke_result_t<F, const Germ&>::value_type> {
    using T = typename std::invoke_result_t<F, const Germ&>::value_type;
    const Expr symbol = Expr::symbol(std::string{z});
    if (z.empty() || z == "i" || !free_of(point, symbol)) {
        return make_error<T>(MathError::domain_error);
    }
    if (f.size() > 2000) {
        return make_error<T>(MathError::not_implemented);
    }
    return simplify(f).and_then([&](const auto& simple) -> Result<typename std::invoke_result_t<F, const Germ&>::value_type> {
        return complex_parts(point).and_then([&](const Coef& a) -> Result<T> {
            std::size_t most = start;
            std::optional<Result<T>> decided;
            return try_repeat([&] { return !decided && most <= 2 * kMostTerms; }, [&]() -> Result<void> {
                auto out = germ_of(simple, {std::string{z}, symbol, a, std::min(most, kMostTerms)}).and_then(read);
                if (out) {
                    decided = *std::move(out);
                    return {};
                }
                if (!out.error().precision) {
                    return make_error<void>(out.error().error);
                }
                most *= 2;
                return {};
            }).and_then([&]() -> Result<T> {
                if (decided) {
                    return *std::move(decided);
                }
                return make_error<T>(MathError::not_implemented);
            });
        });
    });
}

// --- Points where something may happen ------------------------------------------------------

auto value_at(const Coef& c) -> Result<Value> { return eval_complex(as_expr(c), {}); }

// Adds a point unless it is there. Close points have to be proved equal or different.
auto insert_point(Coefs& points, const Coef& p) -> Result<bool> {
    const auto v = value_at(p);
    if (!v) {
        return make_error<bool>(MathError::domain_error);
    }
    for (const Coef& q : points) {
        const auto w = value_at(q);
        if (w && std::abs(*w - *v) > 1e-6 * (1.0 + std::abs(*v))) {
            continue;
        }
        const auto same = formed(p.re - q.re, p.im - q.im).transform(decided_zero);
        if (!same || !*same) {
            return make_error<bool>(MathError::not_implemented);
        }
        if (**same) {
            return false;
        }
    }
    points.push_back(p);
    return true;
}

struct Disc {
    Value centre;
    double radius;
    [[nodiscard]] auto holds(Value v) const -> bool { return std::abs(v - centre) <= radius * (1.0 + 1e-12) + 1e-13 * (1.0 + std::abs(centre)); }
};

auto polynomial_value(const Coefs& c, const Coef& x) -> Attempt<Coef> {
    return try_fold(c | std::views::reverse, coef(0), [&](const Coef& sum, const Coef& a) {
        return times(sum, x).and_then([&](const Coef& s) { return plus(s, a); });
    });
}

// The roots of a polynomial with the coefficients c, from the constant one up.
auto polynomial_roots(Coefs c) -> Attempt<Coefs> {
    const auto lead_is_zero = [&] { return decided_zero(c.back()); };
    while (!c.empty()) {
        const auto zero = lead_is_zero();
        if (!zero) {
            return refuse();
        }
        if (!*zero) {
            break;
        }
        c.pop_back();
    }
    if (c.empty()) {
        return refuse(MathError::division_by_zero);
    }
    Coefs out;
    const auto nonzero = std::ranges::find_if(c, [](const Coef& a) { return decided_zero(a) != std::optional{true}; });
    if (nonzero != c.begin()) {
        out.push_back(coef(0));
        c.erase(c.begin(), nonzero);
    }
    const std::size_t degree = c.size() - 1;
    if (degree == 0) {
        return out;
    }
    const Expr lead = as_expr(c.back());
    const auto keep = [&](const Expr& e) {
        return lift(complex_parts(e)).transform([&](const Coef& r) {
            out.push_back(r);
            return true;
        });
    };
    if (degree == 1) {
        const auto kept = keep(-as_expr(c.front()) * inverse(lead));
        return kept ? Attempt<Coefs>{out} : std::unexpected(kept.error());
    }
    if (degree > 2 && std::ranges::all_of(c | std::views::drop(1) | std::views::take(degree - 1), is_zero)) {
        // z^n = q: the n roots, by polar coordinates.
        const auto q = lift(complex_parts(-as_expr(c.front()) * inverse(lead)));
        if (!q || degree > 64) {
            return q ? Attempt<Coefs>{refuse()} : std::unexpected(q.error());
        }
        const Expr size = Expr::power(Expr::apply("abs", {as_expr(*q)}), inverse(num(static_cast<std::int64_t>(degree))));
        const Expr angle = Expr::apply("arg", {as_expr(*q)});
        return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, static_cast<std::int64_t>(degree))), [&](std::int64_t k) -> Attempt<void> {
            const Expr turn = (angle + num(2 * k) * Expr::symbol("pi")) * inverse(num(static_cast<std::int64_t>(degree)));
            return keep(size * Expr::apply("exp", {Expr::symbol("i") * turn})).transform([](const auto&) {});
        }).and_then([&]() -> Attempt<Coefs> { return std::move(out); });
    }
    if (degree == 2) {
        const Expr b = as_expr(c[1]);
        return lift(complex_parts(Expr::apply("sqrt", {b * b - num(4) * lead * as_expr(c[0])}))).and_then([&](const auto& root) -> Attempt<Coefs> {
            const auto zero = decided_zero(root);
            if (!zero) {
                return refuse();
            }
            return try_for_each(*zero ? std::vector<std::int64_t>{1} : std::vector<std::int64_t>{1, -1}, [&](const std::int64_t sign) -> Attempt<void> {
                return keep((-b + num(sign) * as_expr(root)) * inverse(num(2) * lead)).transform([](const auto&) {});
            }).and_then([&]() -> Attempt<Coefs> { return std::move(out); });
        });
    }
    // Rational coefficients: p, or p times its conjugate, whose further roots are then sorted out.
    std::vector<Rational> re;
    std::vector<Rational> im;
    for (const Coef& a : c) {
        const auto u = rational_value(a.re);
        const auto v = rational_value(a.im);
        if (!u || !v) {
            return refuse();
        }
        re.push_back(*u);
        im.push_back(*v);
    }
    const RationalPoly p = RationalPoly::from_coeffs(re);
    const RationalPoly q = RationalPoly::from_coeffs(im);
    const auto real = lift(q.is_zero() ? Result<RationalPoly>{p}
                                       : p.multiply(p).and_then([&](const RationalPoly& a) {
                                             return q.multiply(q).and_then([&](const RationalPoly& b) { return a.add(b); });
                                         }));
    return real.and_then([](const RationalPoly& r) { return lift(solve_poly(r)); }).and_then([&](const auto& roots) -> Attempt<Coefs> {
        return try_find_first(roots, [&](const Root& r) -> Attempt<std::optional<Coefs>> {
            const auto x = r.exact ? lift(complex_parts(r.value)) : Attempt<Coef>{refuse()};
            return x.and_then([&](const Coef& v) { return polynomial_value(c, v); }).transform(decided_zero).and_then([&](const auto& zero) -> Attempt<std::optional<Coefs>> {
                if (!zero) {
                    return refuse();
                }
                return (*zero ? lift(insert_point(out, *x)) : Attempt<bool>{false}).and_then([&](const auto&) -> Attempt<std::optional<Coefs>> { return {}; });
            });
        }).and_then([&](auto decided) -> Attempt<Coefs> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(out);
        });
    });
}

// e as numerator over denominator; functions are taken as they are.
struct Fraction {
    Expr top;
    Expr bottom;
};
auto fraction_of(const Expr& e) -> Fraction {
    if (const auto sum = get_ref<AddNode>(e.node().value)) {
        return std::ranges::fold_left(sum->get().terms, Fraction{num(0), num(1)}, [](const Fraction& a, const Expr& t) {
            const Fraction b = fraction_of(t);
            return a.bottom == b.bottom ? Fraction{a.top + b.top, a.bottom} : Fraction{a.top * b.bottom + b.top * a.bottom, a.bottom * b.bottom};
        });
    }
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        return std::ranges::fold_left(product->get().factors, Fraction{num(1), num(1)}, [](const Fraction& a, const Expr& t) {
            const Fraction b = fraction_of(t);
            return Fraction{a.top * b.top, a.bottom * b.bottom};
        });
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        if (const auto n = small_integer(power->get().exponent); n && *n != 0) {
            const Fraction b = fraction_of(power->get().base);
            const Expr k = num(std::abs(*n));
            const Fraction up{Expr::power(b.top, k), Expr::power(b.bottom, k)};
            return *n > 0 ? up : Fraction{up.bottom, up.top};
        }
    }
    return {e, num(1)};
}

// The circular and hyperbolic functions written with exponentials.
auto with_exponentials(const Expr& e) -> Expr {
    const auto each = [](const std::vector<Expr>& items) {
        return items | std::views::transform(with_exponentials) | std::ranges::to<std::vector<Expr>>();
    };
    return std::visit(
        [&]<class T>(const T& node) -> Expr {
            if constexpr (std::same_as<T, AddNode>) {
                return Expr::sum(each(node.terms));
            } else if constexpr (std::same_as<T, MulNode>) {
                return Expr::product(each(node.factors));
            } else if constexpr (std::same_as<T, PowerNode>) {
                return Expr::power(with_exponentials(node.base), node.exponent);
            } else if constexpr (std::same_as<T, FunctionNode>) {
                if (node.args.size() != 1) {
                    return e;
                }
                const Expr unit = Expr::symbol("i");
                const std::string& name = node.name;
                const bool circular = name == "sin" || name == "cos" || name == "tan" || name == "cot" || name == "sec" || name == "csc";
                const Expr u = circular ? unit * node.args.front() : node.args.front();
                const Expr up = exp_of(u);
                const Expr down = exp_of(-u);
                const Expr s = circular ? (up - down) / (num(2) * unit) : (up - down) / num(2);
                const Expr c = (up + down) / num(2);
                return name == "sin" || name == "sinh"   ? s
                       : name == "cos" || name == "cosh" ? c
                       : name == "tan" || name == "tanh" ? s / c
                       : name == "cot" || name == "coth" ? c / s
                       : name == "sec" || name == "sech" ? num(1) / c
                       : name == "csc" || name == "csch" ? num(1) / s
                                                         : e;
            } else {
                return e;
            }
        },
        e.node().value);
}

// p / q close to x with q <= 60.
auto simple_ratio(double x) -> std::optional<std::pair<std::int64_t, std::int64_t>> {
    for (std::int64_t q = 1; q <= 60; ++q) {
        const double p = std::round(x * static_cast<double>(q));
        if (std::abs(p) < 1e6 && std::abs(x * static_cast<double>(q) - p) < 1e-9 * (1.0 + std::abs(p))) {
            return std::pair{static_cast<std::int64_t>(p), q};
        }
    }
    return std::nullopt;
}

class Finder {
public:
    Finder(std::string_view z, Disc disc) : z_(z), symbol_(Expr::symbol(std::string{z})), disc_(disc) {}

    // Every point where e may fail to be analytic, in points().
    auto search(const Expr& e) -> Attempt<bool> {
        if (free_of(e, symbol_)) {
            return true;
        }
        const auto all = [&](const std::vector<Expr>& items) {
            return try_fold(items, true, [&](bool, const Expr& t) { return search(t); });
        };
        return std::visit(
            [&]<class T>(const T& node) -> Attempt<bool> {
                if constexpr (std::same_as<T, AddNode>) {
                    return all(node.terms);
                } else if constexpr (std::same_as<T, MulNode>) {
                    return all(node.factors);
                } else if constexpr (std::same_as<T, PowerNode>) {
                    const auto n = small_integer(node.exponent);
                    if (!n) {
                        return refuse();
                    }
                    return search(node.base).and_then([&](bool) { return *n < 0 ? zeros(node.base) : Attempt<bool>{true}; });
                } else if constexpr (std::same_as<T, FunctionNode>) {
                    static const std::set<std::string, std::less<>> entire{"exp", "sin", "cos", "sinh", "cosh"};
                    static const std::map<std::string, std::string, std::less<>> below{
                        {"tan", "cos"},   {"sec", "cos"},   {"cot", "sin"},   {"csc", "sin"},
                        {"tanh", "cosh"}, {"sech", "cosh"}, {"coth", "sinh"}, {"csch", "sinh"}};
                    if (node.args.size() != 1) {
                        return refuse();
                    }
                    const auto denominator = below.find(node.name);
                    if (!entire.contains(node.name) && denominator == below.end()) {
                        static const std::set<std::string, std::less<>> nowhere{"abs", "conj", "re", "im", "arg", "sign"};
                        return refuse(nowhere.contains(node.name) ? MathError::domain_error : MathError::not_implemented);
                    }
                    return search(node.args.front()).and_then([&](bool) {
                        return denominator == below.end() ? Attempt<bool>{true} : zeros(Expr::apply(denominator->second, {node.args.front()}));
                    });
                } else {
                    return true;
                }
            },
            e.node().value);
    }

    // Every zero of g, and perhaps other points.
    auto zeros(const Expr& g) -> Attempt<bool> {
        if (free_of(g, symbol_)) {
            return lift(complex_parts(g)).and_then([](const Coef& c) -> Attempt<bool> {
                const auto zero = decided_zero(c);
                return !zero ? Attempt<bool>{refuse()} : *zero ? Attempt<bool>{refuse(MathError::division_by_zero)} : Attempt<bool>{true};
            });
        }
        if (const auto product = get_ref<MulNode>(g.node().value)) {
            return try_fold(product->get().factors, true, [&](bool, const Expr& t) { return zeros(t); });
        }
        if (const auto power = get_ref<PowerNode>(g.node().value)) {
            const auto n = small_integer(power->get().exponent);
            return !n ? Attempt<bool>{refuse()} : *n > 0 ? zeros(power->get().base) : Attempt<bool>{true};
        }
        const Fraction f = fraction_of(g);
        const std::vector<std::string> names{z_};
        if (const auto terms = polynomial_terms(f.top, names)) {
            return coefficients_of(*terms).and_then(polynomial_roots).and_then([&](const Coefs& roots) { return keep(roots); });
        }
        return exponential_zeros(fraction_of(with_exponentials(f.top)).top);
    }

    [[nodiscard]] auto points() const -> const Coefs& { return points_; }

private:
    static auto coefficients_of(const PolynomialTerms& terms) -> Attempt<Coefs> {
        Coefs out;
        return try_for_each(terms, [&](const auto& entry) -> Attempt<void> {
            const auto& [exponents, c] = entry;
            return lift(complex_parts(c)).transform([&](const auto& value) {
                out.resize(std::max(out.size(), exponents.front() + 1), coef(0));
                out.at(exponents.front()) = value;
            });
        }).and_then([&]() -> Attempt<Coefs> { return std::move(out); });
    }

    auto keep(const Coefs& roots) -> Attempt<bool> {
        return try_find_first(roots, [&](const Coef& r) -> Attempt<std::optional<bool>> {
            return lift(value_at(r)).and_then([&](const auto& v) -> Attempt<std::optional<bool>> {
                if (disc_.holds(v)) {
                    if (points_.size() >= kMostPoints) {
                        return refuse();
                    }
                    if (const auto done = insert_point(points_, r); !done) {
                        return refuse(done.error());
                    }
                }
                return {};
            });
        }).and_then([&](auto decided) -> Attempt<bool> {
            if (decided) {
                return *std::move(decided);
            }
            return true;
        });
    }

    // The zeros of a sum of c z^p exp(r z) with one p and rates that are whole multiples of one number.
    auto exponential_zeros(const Expr& g) -> Attempt<bool> {
        return lift(exponential_terms(g, z_)).transform_error([](Failure f) {
            return f.error == MathError::domain_error ? Failure{MathError::not_implemented} : f;
        }).and_then([&](const auto& terms) -> Attempt<bool> {
            struct Mode {
                Coef c;
                Coef rate;
            };
            std::vector<Mode> modes;
            std::optional<std::size_t> power;
            return try_find_first(terms, [&](const PolynomialExponential& t) -> Attempt<std::optional<bool>> {
                return zip_results(lift(complex_parts(t.coefficient)), lift(complex_parts(t.rate))).and_then(unpacked([&](const auto& c, const auto& r) -> Attempt<std::optional<bool>> {
                    if (is_zero(c)) {
                        return {};
                    }
                    if (power && *power != t.power) {
                        return refuse();
                    }
                    power = t.power;
                    modes.push_back({c, r});
                    return {};
                }));
            }).and_then([&](auto decided) -> Attempt<bool> {
                if (decided) {
                    return *std::move(decided);
                }
                if (modes.empty()) {
                    return refuse(MathError::division_by_zero);
                }
                if (*power > 0) {
                    if (const auto done = keep({coef(0)}); !done) {
                        return done;
                    }
                }
                // The rates relative to the first, as multiples of the first difference that is not 0.
                const auto difference = [&](const Mode& m) { return formed(m.rate.re - modes.front().rate.re, m.rate.im - modes.front().rate.im); };
                std::optional<Coef> step;
                std::vector<std::pair<std::int64_t, std::int64_t>> ratios;
                for (const Mode& m : modes) {
                    const auto d = difference(m);
                    const auto zero = d ? decided_zero(*d) : std::nullopt;
                    if (!zero) {
                        return refuse();
                    }
                    if (*zero) {
                        ratios.emplace_back(0, 1);
                        continue;
                    }
                    step = step ? step : std::optional{*d};
                    const auto x = value_at(*d);
                    const auto y = value_at(*step);
                    const auto guess = x && y && std::abs((*x / *y).imag()) < 1e-9 ? simple_ratio((*x / *y).real()) : std::nullopt;
                    if (!guess) {
                        return refuse();
                    }
                    const auto rest = formed(num(guess->second) * d->re - num(guess->first) * step->re, num(guess->second) * d->im - num(guess->first) * step->im);
                    if (!rest || decided_zero(*rest) != std::optional{true}) {
                        return refuse();
                    }
                    ratios.push_back(*guess);
                }
                if (!step) {
                    return true;  // one exponential, which has no zeros
                }
                std::int64_t common = 1;
                for (const auto& [p, q] : ratios) {
                    common = std::lcm(common, q);
                }
                std::vector<std::int64_t> exponents;
                for (const auto& [p, q] : ratios) {
                    exponents.push_back(p * (common / q));
                }
                const std::int64_t least = std::ranges::min(exponents);
                const std::int64_t divisor = std::ranges::fold_left(exponents, std::int64_t{0}, [&](std::int64_t g0, std::int64_t e) { return std::gcd(g0, e - least); });
                if (divisor == 0 || (std::ranges::max(exponents) - least) / divisor > 64) {
                    return refuse();
                }
                Coefs polynomial;
                return try_for_each(std::views::zip(modes, exponents), [&](const auto& entry) -> Attempt<void> {
                    const auto& [m, e] = entry;
                    const auto k = static_cast<std::size_t>((e - least) / divisor);
                    polynomial.resize(std::max(polynomial.size(), k + 1), coef(0));
                    return plus(polynomial.at(k), m.c).transform([&](const auto& sum) { polynomial.at(k) = sum; });
                }).and_then([&]() -> Attempt<bool> {
                    // U = exp(a z) with a = step * divisor / common.
                    const Expr rate = as_expr(*step) * num(divisor) * inverse(num(common));
                    return polynomial_roots(std::move(polynomial)).and_then([&](const Coefs& roots) {
                        return try_fold(roots, true, [&](bool, const Coef& u) { return is_zero(u) ? Attempt<bool>{true} : logarithms(u, rate); });
                    });
                });
            });
        });
    }

    // The points (ln u + 2 pi i k) / rate in the disc.
    auto logarithms(const Coef& u, const Expr& rate) -> Attempt<bool> {
        return zip_results(lift(complex_parts(Expr::apply("ln", {as_expr(u)}) * inverse(rate))), lift(complex_parts(num(2) * Expr::symbol("pi") * Expr::symbol("i") * inverse(rate)))).and_then(unpacked([&](const auto& base, const auto& period) -> Attempt<bool> {
            return zip_results(lift(value_at(base)), lift(value_at(period))).and_then(unpacked([&](const auto& b, const auto& p) -> Attempt<bool> {
                const double middle = ((disc_.centre - b) / p).real();
                const double reach = disc_.radius / std::abs(p) + 1.0;
                if (reach > static_cast<double>(kMostPoints) || std::abs(middle) > 1e9) {
                    return refuse();
                }
                Coefs found;
                auto k = static_cast<std::int64_t>(std::floor(middle - reach));
                return try_repeat([&] { return k <= static_cast<std::int64_t>(std::ceil(middle + reach)); }, [&]() -> Attempt<void> {
                    return (disc_.holds(b + static_cast<double>(k) * p) ? formed(base.re + num(k) * period.re, base.im + num(k) * period.im).transform([&](const auto& point) { found.push_back(point); }) : Attempt<void>{}).transform([&] { ++k; });
                }).and_then([&]() -> Attempt<bool> { return keep(found); });
            }));
        }));
    }

    std::string z_;
    Expr symbol_;
    Disc disc_;
    Coefs points_;
};

auto proper(std::string_view z, Value centre, double radius) -> bool {
    return !z.empty() && z != "i" && std::isfinite(std::abs(centre)) && std::isfinite(radius) && radius >= 0.0;
}

auto by_distance(const Coefs& points, Value centre) -> std::vector<Expr> {
    std::vector<std::tuple<double, double, Expr>> keyed;
    for (const Coef& p : points) {
        const Value v = value_at(p).value_or(Value{});
        // Rounded, so that points at equal distances have one order.
        keyed.emplace_back(std::round(std::abs(v - centre) * 1e9), std::round(std::arg(v - centre) * 1e9), as_expr(p));
    }
    std::ranges::stable_sort(keyed, [](const auto& a, const auto& b) {
        return std::pair{std::get<0>(a), std::get<1>(a)} < std::pair{std::get<0>(b), std::get<1>(b)};
    });
    return keyed | std::views::transform([](const auto& k) { return simplify(std::get<2>(k)).value_or(std::get<2>(k)); }) |
           std::ranges::to<std::vector<Expr>>();
}

auto result_error(const Failure& f) -> MathError { return f.error; }

}  // namespace

auto singularity_at(const Expr& f, std::string_view z, const Expr& point) -> Result<Singularity> {
    return with_germ(f, z, point, 4, [&](const Germ& g) {
        return settled(g).and_then([&](const Germ& s) -> Attempt<Singularity> {
            const auto residue = coefficient(s, -1);
            if (!residue && residue.error().precision) {
                return more_terms();
            }
            const auto value = residue.transform([](const Coef& c) { return as_expr(c); });
            if (has_essential(s)) {
                return Singularity{point, SingularityKind::essential, 0, value ? std::optional{*value} : std::nullopt};
            }
            const std::int64_t order = s.empty() ? 0 : s.front().m.low;
            return value.transform([&](const Expr& r) {
                return Singularity{point, order < 0 ? SingularityKind::pole : SingularityKind::removable, order, r};
            });
        });
    });
}

auto complex_residue(const Expr& f, std::string_view z, const Expr& point) -> Result<Expr> {
    return singularity_at(f, z, point).and_then([](const Singularity& s) {
        return s.residue ? simplify(*s.residue) : make_error<Expr>(MathError::not_implemented);
    });
}

auto residue_at_infinity(const Expr& f, std::string_view z) -> Result<Expr> {
    const Expr w = Expr::symbol(std::string{z});
    return complex_residue(-substitute(f, w, inverse(w)) * Expr::power(w, num(-2)), z, num(0));
}

auto laurent_coefficients(const Expr& f, std::string_view z, const Expr& point, std::int64_t from, std::int64_t to)
    -> Result<std::vector<Expr>> {
    if (from < -kMostExponent || to > kMostExponent || from > to) {
        return make_error<std::vector<Expr>>(MathError::domain_error);
    }
    const auto start = static_cast<std::size_t>(std::max<std::int64_t>(to, 0) + 3);
    return with_germ(f, z, point, start, [&](const Germ& g) {
        return settled(g).and_then([&](const Germ& s) {
            return try_transform(std::views::iota(from, to + 1), [&](std::int64_t n) {
                return coefficient(s, n).and_then([](const Coef& c) { return lift(simplify(as_expr(c))); });
            });
        });
    });
}

auto isolated_singularities(const Expr& f, std::string_view z, std::complex<double> centre, double radius)
    -> Result<std::vector<Singularity>> {
    if (!proper(z, centre, radius)) {
        return make_error<std::vector<Singularity>>(MathError::domain_error);
    }
    Finder finder(z, {centre, radius});
    return simplify(f).and_then([&](const Expr& g) { return finder.search(g).transform_error(result_error); }).and_then([&](bool) {
        return try_transform(by_distance(finder.points(), centre), [&](const Expr& p) { return singularity_at(f, z, p); });
    });
}

auto complex_zeros(const Expr& f, std::string_view z, std::complex<double> centre, double radius) -> Result<std::vector<ComplexZero>> {
    using Zeros = std::vector<ComplexZero>;
    if (!proper(z, centre, radius)) {
        return make_error<Zeros>(MathError::domain_error);
    }
    Finder finder(z, {centre, radius});
    return simplify(f)
        .and_then([&](const Expr& g) { return finder.zeros(g).transform_error(result_error); })
        .transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; })
        .and_then([&](bool) {
            return try_transform(by_distance(finder.points(), centre), [&](const Expr& p) { return singularity_at(f, z, p); });
        })
        .transform([](const std::vector<Singularity>& found) {
            Zeros out;
            for (const Singularity& s : found) {
                if (s.kind == SingularityKind::removable && s.order > 0) {
                    out.push_back({s.point, s.order});
                }
            }
            return out;
        });
}

auto annulus_coefficients(const Expr& f, std::string_view z, const Expr& point, double radius, std::int64_t from, std::int64_t to)
    -> Result<std::vector<Expr>> {
    using Coefficients = std::vector<Expr>;
    if (from < -kMostExponent || to > kMostExponent || from > to) {
        return make_error<Coefficients>(MathError::domain_error);
    }
    const Expr symbol = Expr::symbol(std::string{z});
    return eval_complex(point, {}).and_then([&](Value centre) { return isolated_singularities(f, z, centre, radius); }).and_then([&](const std::vector<Singularity>& inside) {
        const Value centre = eval_complex(point, {}).value_or(Value{});
        const bool on_circle = std::ranges::any_of(inside, [&](const Singularity& s) {
            const double d = std::abs(eval_complex(s.point, {}).value_or(Value{}) - centre);
            return radius > 0.0 && d > radius * (1.0 - 1e-9) && s.kind != SingularityKind::removable;
        });
        if (on_circle) {
            return make_error<Coefficients>(MathError::domain_error);
        }
        // c_n is the sum of the residues of f (z - point)^(-n - 1) inside, those at the point included.
        const auto elsewhere = inside | std::views::filter([&](const Singularity& s) {
            return s.kind != SingularityKind::removable && std::abs(eval_complex(s.point, {}).value_or(Value{}) - centre) > 1e-9;
        }) | std::ranges::to<std::vector<Singularity>>();
        return laurent_coefficients(f, z, point, from, to).and_then([&](const Coefficients& near) {
            return try_transform(std::views::zip(std::views::iota(from), near), [&](const auto& item) {
                const auto& [n, own] = item;
                const Expr weighted = f * Expr::power(symbol - point, num(-n - 1));
                return try_fold(elsewhere, own, [&](const Expr& sum, const Singularity& s) {
                    return complex_residue(weighted, z, s.point).transform([&](const Expr& r) { return sum + r; });
                }).and_then(cartesian_form);
            });
        });
    });
}

}  // namespace nimblecas
