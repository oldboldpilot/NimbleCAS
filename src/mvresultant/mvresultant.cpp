// The implementation of nimblecas.mvresultant.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mvresultant;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;

namespace nimblecas {
namespace {

// Products under one budget for a whole computation.
class Worker {
public:
    [[nodiscard]] auto times(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
        const std::size_t pairs = a.terms().size() * b.terms().size();
        if (pairs > left_) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        left_ -= pairs;
        return a * b;
    }
    [[nodiscard]] auto power(const MvPoly& base, std::size_t n) -> Result<MvPoly> {
        Result<MvPoly> out = MvPoly::one();
        for (std::size_t i = 0; i < n && out; ++i) {
            out = times(*out, base);
        }
        return out;
    }

private:
    std::size_t left_ = kMaxEliminationWork;
};

using Coefficients = std::vector<MvPoly>;  // low degree first, the last not 0

auto trim(Coefficients& c) -> void {
    while (!c.empty() && c.back().is_zero()) {
        c.pop_back();
    }
}

auto scaled(const Coefficients& c, const MvPoly& s, Worker& w) -> Result<Coefficients> {
    return try_transform(c, [&](const MvPoly& x) { return w.times(x, s); });
}
auto quotient(const Coefficients& c, const MvPoly& s) -> Result<Coefficients> {
    return try_transform(c, [&](const MvPoly& x) { return exact_divide(x, s); });
}
auto negated(Coefficients c) -> Coefficients {
    std::ranges::for_each(c, [](MvPoly& x) { x = -x; });
    return c;
}

// The quotient and the remainder of lc(b)^(deg a - deg b + 1) a by b, for deg a >= deg b.
auto divided(Coefficients a, const Coefficients& b, Worker& w) -> Result<std::pair<Coefficients, Coefficients>> {
    using Pair = std::pair<Coefficients, Coefficients>;
    const MvPoly& lead = b.back();
    Coefficients q;  // high degree first
    for (std::size_t step = a.size() - b.size() + 1; step > 0; --step) {
        const MvPoly top = a.back();
        a.pop_back();
        auto r = scaled(a, lead, w);
        auto s = scaled(q, lead, w);
        if (!r || !s) {
            return make_error<Pair>(MathError::not_implemented);
        }
        a = *std::move(r);
        q = *std::move(s);
        q.push_back(top);
        if (top.is_zero()) {
            continue;
        }
        for (auto&& [to, c] : std::views::zip(a | std::views::reverse, b | std::views::reverse | std::views::drop(1))) {
            auto part = w.times(top, c);
            if (!part) {
                return make_error<Pair>(part.error());
            }
            to = to - *part;
        }
    }
    std::ranges::reverse(q);
    trim(q);
    trim(a);
    return Pair{std::move(q), std::move(a)};
}

// The subresultants of a and b, deg a >= deg b >= 1, by the recurrence of Lazard and Ducos (L. Ducos,
// Optimizations of the subresultant algorithm, 2000).
auto chain(const Coefficients& first, const Coefficients& second, Worker& w) -> Result<std::vector<Coefficients>> {
    using Chain = std::vector<Coefficients>;
    Chain out(second.size() - 1);
    auto s = w.power(second.back(), first.size() - second.size());
    auto step = divided(first, negated(second), w);
    if (!s || !step) {
        return make_error<Chain>(MathError::not_implemented);
    }
    Coefficients a = second;
    Coefficients b = std::move(step->second);
    bool done = false;
    return try_repeat([&] { return !done && !b.empty(); }, [&]() -> Result<void> {
        const std::size_t d = a.size() - 1;
        const std::size_t e = b.size() - 1;
        const std::size_t gap = d - e;
        out.at(d - 1) = b;
        Coefficients c = b;
        const auto branch = [&]() -> Result<void> {
            if (gap > 1) {
                // lc(b)^(gap - 1) b / s^(gap - 1), divided at each step to keep the numbers small.
                Result<MvPoly> factor = b.back();
                for (std::size_t i = 2; i < gap && factor; ++i) {
                    factor = w.times(*factor, b.back()).and_then([&](const MvPoly& x) { return exact_divide(x, *s); });
                }
                return factor.and_then([&](const MvPoly& f) { return scaled(b, f, w); }).and_then([&](const Coefficients& x) { return quotient(x, *s); }).transform([&](auto next) {
                    c = std::move(next);
                    out.at(e) = c;
                });
            }
            return {};
        };
        return branch().and_then([&]() -> Result<void> {
            if (e == 0) {
                done = true;
                return {};
            }
            const auto divisor = w.power(*s, gap).and_then([&](const MvPoly& x) { return w.times(x, a.back()); });
            return divided(a, negated(b), w).and_then([&](const auto& pair) {
                return divisor.and_then([&](const MvPoly& x) { return quotient(pair.second, x); });
            }).transform([&](auto next) {
                b = std::move(next);
                a = std::move(c);
                s = a.back();
            });
        });
    }).and_then([&]() -> Result<Chain> { return std::move(out); });
}

}  // namespace

auto coefficients_in(const MvPoly& p, std::string_view var) -> Result<std::vector<MvPoly>> {
    const std::size_t degree = p.degree_in(var);
    if (degree > kMaxEliminationDegree) {
        return make_error<std::vector<MvPoly>>(MathError::not_implemented);
    }
    std::vector<std::vector<MvTerm>> parts(p.is_zero() ? 0 : degree + 1);
    for (const MvTerm& t : p.terms()) {
        parts.at(t.mon.degree_in(var)).push_back({t.mon.without_var(var), t.coeff});
    }
    std::vector<MvPoly> out;
    for (auto& terms : parts) {
        out.push_back(MvPoly::from_terms(std::move(terms)));
    }
    return out;
}

auto from_coefficients(std::span<const MvPoly> c, const std::string& var) -> MvPoly {
    std::vector<MvTerm> terms;
    std::size_t n = 0;
    for (const MvPoly& part : c) {
        const Monomial power = MvPoly::variable(var, n).leading_monomial();
        for (const MvTerm& t : part.terms()) {
            terms.push_back({t.mon.multiply(power), t.coeff});
        }
        ++n;
    }
    return MvPoly::from_terms(std::move(terms));
}

auto leading_coefficient_in(const MvPoly& p, std::string_view var) -> MvPoly {
    const std::size_t n = p.degree_in(var);
    std::vector<MvTerm> terms;
    for (const MvTerm& t : p.terms()) {
        if (t.mon.degree_in(var) == n) {
            terms.push_back({t.mon.without_var(var), t.coeff});
        }
    }
    return MvPoly::from_terms(std::move(terms));
}

auto replace_variable(const MvPoly& p, std::string_view var, const BigRational& value) -> Result<MvPoly> {
    if (p.degree_in(var) > kMaxEliminationDegree) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    std::vector<BigRational> powers{BigRational::from_int(1)};
    std::vector<MvTerm> terms;
    for (const MvTerm& t : p.terms()) {
        const std::size_t n = t.mon.degree_in(var);
        while (powers.size() <= n) {
            powers.push_back(powers.back().multiply(value));
        }
        terms.push_back({t.mon.without_var(var), t.coeff.multiply(powers.at(n))});
    }
    return MvPoly::from_terms(std::move(terms));
}

auto replace_variable(const MvPoly& p, std::string_view var, const MvPoly& value) -> Result<MvPoly> {
    return coefficients_in(p, var).and_then([&](const std::vector<MvPoly>& c) {
        Worker w;
        return try_fold(c | std::views::reverse, MvPoly{}, [&](const MvPoly& so_far, const MvPoly& next) {
            return w.times(so_far, value).transform([&](const MvPoly& x) { return x + next; });
        });
    });
}

auto numeric_content(const MvPoly& p) -> BigRational {
    BigInt top;
    BigInt bottom = BigInt::from_i64(1);
    for (const MvTerm& t : p.terms()) {
        top = BigInt::gcd(top, t.coeff.numerator());
        const BigInt shared = BigInt::gcd(bottom, t.coeff.denominator());                   // above 0
        bottom = bottom.divide(shared).value_or(bottom).multiply(t.coeff.denominator());
    }
    return BigRational::make(p.leading_coeff().sign() < 0 ? top.negate() : top, bottom).value_or(BigRational{});
}

auto primitive_integer(const MvPoly& p) -> MvPoly {
    return p.scalar_mul(numeric_content(p).reciprocal().value_or(BigRational{}));
}

auto content_in(const MvPoly& p, std::string_view var) -> Result<MvPoly> {
    return coefficients_in(p, var).and_then([](std::vector<MvPoly> c) -> Result<MvPoly> {
        // The smallest first: they often settle it.
        std::ranges::stable_sort(c, {}, [](const MvPoly& x) { return x.terms().size(); });
        return try_fold(c, MvPoly{}, [](const MvPoly& so_far, const MvPoly& next) {
            return !so_far.is_zero() && so_far.is_constant() ? Result<MvPoly>{so_far} : mvgcd(so_far, next);
        });
    });
}

auto primitive_part_in(const MvPoly& p, std::string_view var) -> Result<MvPoly> {
    return p.is_zero() ? Result<MvPoly>{p} : content_in(p, var).and_then([&](const MvPoly& c) { return exact_divide(p, c); });
}

auto pseudo_divide(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<PseudoDivision> {
    if (b.is_zero()) {
        return make_error<PseudoDivision>(MathError::division_by_zero);
    }
    return zip_results(coefficients_in(a, var), coefficients_in(b, var)).and_then([&](const auto& both) -> Result<PseudoDivision> {
        const auto& [x, y] = both;
        if (x.size() < y.size()) {
            return PseudoDivision{.quotient = {}, .remainder = a, .power = 0};
        }
        Worker w;
        return divided(x, y, w).transform([&](const auto& pair) {
            const std::string name{var};
            return PseudoDivision{.quotient = from_coefficients(pair.first, name), .remainder = from_coefficients(pair.second, name), .power = x.size() - y.size() + 1};
        });
    });
}

auto subresultants(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<std::vector<MvPoly>> {
    using List = std::vector<MvPoly>;
    if (a.is_zero() || b.is_zero()) {
        return make_error<List>(MathError::domain_error);
    }
    const std::size_t m = a.degree_in(var);
    const std::size_t n = b.degree_in(var);
    if (std::min(m, n) == 0) {
        return List{};
    }
    return zip_results(coefficients_in(a, var), coefficients_in(b, var)).and_then([&](const auto& both) {
        const auto& [x, y] = both;
        Worker w;
        return (m >= n ? chain(x, y, w) : chain(y, x, w)).transform([&](const std::vector<Coefficients>& c) {
            List out;
            for (const Coefficients& s : c) {
                const MvPoly value = from_coefficients(s, std::string{var});
                const std::size_t j = out.size();
                // Exchanging a and b exchanges two blocks of n - j and m - j rows.
                out.push_back(m < n && (m - j) % 2 == 1 && (n - j) % 2 == 1 ? -value : value);
            }
            return out;
        });
    });
}

auto principal_subresultants(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<std::vector<MvPoly>> {
    return subresultants(a, b, var).transform([&](const std::vector<MvPoly>& all) {
        std::vector<MvPoly> out;
        for (const MvPoly& s : all) {
            const bool regular = !s.is_zero() && s.degree_in(var) == out.size();
            out.push_back(regular ? leading_coefficient_in(s, var) : MvPoly{});
        }
        return out;
    });
}

auto resultant_in(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<MvPoly> {
    if (a.is_zero() || b.is_zero()) {
        return MvPoly{};
    }
    const std::size_t m = a.degree_in(var);
    const std::size_t n = b.degree_in(var);
    if (std::max(m, n) > kMaxEliminationDegree) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    if (m == 0 || n == 0) {
        Worker w;
        return m == 0 ? w.power(a, n) : w.power(b, m);
    }
    return subresultants(a, b, var).transform([](const std::vector<MvPoly>& s) { return s.front(); });
}

auto discriminant_in(const MvPoly& p, std::string_view var) -> Result<MvPoly> {
    const std::size_t n = p.degree_in(var);
    if (n == 0) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    return resultant_in(p, p.partial_derivative(var), var)
        .and_then([&](const MvPoly& r) { return exact_divide(r, leading_coefficient_in(p, var)); })
        .transform([&](const MvPoly& d) { return n % 4 == 2 || n % 4 == 3 ? -d : d; });
}

}  // namespace nimblecas
