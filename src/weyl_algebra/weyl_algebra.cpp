// Weyl algebras: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.weyl_algebra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using Monomial = WeylOperator::Monomial;
using Terms = WeylOperator::Terms;
using Exponents = std::vector<std::uint32_t>;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

template <class Key>
auto accumulate(std::map<Key, BigRational>& terms, Key key, const BigRational& value) -> void {
    if (value.is_zero()) {
        return;
    }
    const auto [at, inserted] = terms.try_emplace(std::move(key), value);
    if (!inserted) {
        at->second = at->second.add(value);
        if (at->second.is_zero()) {
            terms.erase(at);
        }
    }
}

// d^b x^c = sum over k of b! c! / (k! (b-k)! (c-k)!) x^(c-k) d^(b-k), in each variable: the numbers for k = 0, 1, ...
auto leibniz(std::uint32_t b, std::uint32_t c) -> std::vector<BigRational> {
    std::vector<BigRational> out{whole(1)};
    for (std::uint32_t k = 1; k <= std::min(b, c); ++k) {
        const auto step = whole(std::int64_t{b - k + 1} * std::int64_t{c - k + 1}).divide(whole(k)).value_or(BigRational{});
        out.push_back(out.back().multiply(step));
    }
    return out;
}

auto fits(std::size_t n, const Exponents& e) -> bool {
    return e.size() == n && std::ranges::all_of(e, [](std::uint32_t v) { return v <= WeylOperator::kMaxExponent; });
}

auto sum_of(const Exponents& e) -> std::uint32_t { return std::ranges::fold_left(e, 0U, std::plus{}); }

// The product of two monomials, times a number, added to the terms. False when it would take too long.
auto add_product(Terms& terms, const Monomial& p, const Monomial& q, const BigRational& factor, std::size_t& budget) -> bool {
    std::vector<std::pair<Monomial, BigRational>> partial{{Monomial{p.x, q.d}, factor}};
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        const std::vector<BigRational> numbers = leibniz(p.d[i], q.x[i]);
        std::vector<std::pair<Monomial, BigRational>> next;
        if (partial.size() * numbers.size() > budget) {
            return false;
        }
        budget -= partial.size() * numbers.size();
        for (const auto& [m, c] : partial) {
            for (std::uint32_t k = 0; k < numbers.size(); ++k) {
                Monomial out = m;
                out.x[i] += q.x[i] - k;
                out.d[i] += p.d[i] - k;
                if (out.x[i] > WeylOperator::kMaxExponent || out.d[i] > WeylOperator::kMaxExponent) {
                    return false;
                }
                next.emplace_back(std::move(out), c.multiply(numbers[k]));
            }
        }
        partial = std::move(next);
    }
    for (auto& [m, c] : partial) {
        accumulate(terms, std::move(m), c);
    }
    return true;
}

auto unit(std::size_t n, std::size_t k) -> Exponents {
    Exponents e(n);
    e[k] = 1;
    return e;
}

auto power_text(std::string_view name, const Exponents& e) -> std::string {
    std::string out;
    for (std::size_t i = 0; i < e.size(); ++i) {
        if (e[i] > 0) {
            out += std::format(" {}{}", name, i + 1) + (e[i] > 1 ? std::format("^{}", e[i]) : "");
        }
    }
    return out;
}

}  // namespace

auto WeylOperator::make(std::size_t variables, Terms terms) -> Result<WeylOperator> {
    if (variables > kMaxVariables || !std::ranges::all_of(terms, [&](const auto& t) { return fits(variables, t.first.x) && fits(variables, t.first.d); })) {
        return make_error<WeylOperator>(MathError::domain_error);
    }
    std::erase_if(terms, [](const auto& t) { return t.second.is_zero(); });
    return WeylOperator{variables, std::move(terms)};
}

auto WeylOperator::constant(std::size_t variables, const BigRational& value) -> Result<WeylOperator> {
    return variables > kMaxVariables ? make_error<WeylOperator>(MathError::domain_error) : make(variables, {{{Exponents(variables), Exponents(variables)}, value}});
}

auto WeylOperator::position(std::size_t variables, std::size_t k) -> Result<WeylOperator> {
    if (variables > kMaxVariables || k < 1 || k > variables) {
        return make_error<WeylOperator>(MathError::domain_error);
    }
    return make(variables, {{{unit(variables, k - 1), Exponents(variables)}, whole(1)}});
}

auto WeylOperator::derivative(std::size_t variables, std::size_t k) -> Result<WeylOperator> {
    if (variables > kMaxVariables || k < 1 || k > variables) {
        return make_error<WeylOperator>(MathError::domain_error);
    }
    return make(variables, {{{Exponents(variables), unit(variables, k - 1)}, whole(1)}});
}

auto WeylOperator::to_string() const -> std::string {
    std::string out;
    for (const auto& [m, c] : terms_ | std::views::reverse) {
        const bool negative = c.sign() < 0;
        const std::string size = (negative ? c.negate() : c).to_string();
        const std::string names = power_text("x", m.x) + power_text("d", m.d);
        const std::string text = names.empty() ? size : (size == "1" ? names.substr(1) : size + names);
        out += out.empty() ? (negative ? "-" : "") : (negative ? " - " : " + ");
        out += text;
    }
    return out.empty() ? "0" : out;
}

auto WeylOperator::add(const WeylOperator& o) const -> Result<WeylOperator> {
    if (n_ != o.n_) {
        return make_error<WeylOperator>(MathError::domain_error);
    }
    Terms out = terms_;
    for (const auto& [m, c] : o.terms_) {
        accumulate(out, m, c);
    }
    return WeylOperator{n_, std::move(out)};
}

auto WeylOperator::subtract(const WeylOperator& o) const -> Result<WeylOperator> { return add(o.scale(whole(-1))); }

auto WeylOperator::scale(const BigRational& factor) const -> WeylOperator {
    Terms out;
    for (const auto& [m, c] : terms_) {
        accumulate(out, m, c.multiply(factor));
    }
    return WeylOperator{n_, std::move(out)};
}

auto WeylOperator::multiply(const WeylOperator& o) const -> Result<WeylOperator> {
    if (n_ != o.n_) {
        return make_error<WeylOperator>(MathError::domain_error);
    }
    Terms out;
    std::size_t budget = kMaxTerms;
    for (const auto& [p, a] : terms_) {
        for (const auto& [q, b] : o.terms_) {
            if (!add_product(out, p, q, a.multiply(b), budget)) {
                return make_error<WeylOperator>(MathError::not_implemented);
            }
        }
    }
    return WeylOperator{n_, std::move(out)};
}

auto WeylOperator::commutator(const WeylOperator& o) const -> Result<WeylOperator> {
    return zip_results(multiply(o), o.multiply(*this)).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
}

auto WeylOperator::pow(std::uint32_t exponent) const -> Result<WeylOperator> {
    if (exponent > 64) {
        return make_error<WeylOperator>(MathError::not_implemented);
    }
    return constant(n_, whole(1)).and_then([&](WeylOperator one) {
        return try_fold(std::views::iota(0U, exponent), std::move(one), [&](const WeylOperator& p, std::uint32_t) { return p.multiply(*this); });
    });
}

auto WeylOperator::apply_to(const PolynomialTerms& polynomial) const -> Result<PolynomialTerms> {
    // The terms of P x^c without derivatives.
    Terms as_operator;
    for (const auto& [e, c] : polynomial) {
        as_operator.emplace(Monomial{e, Exponents(n_)}, c);
    }
    return make(n_, std::move(as_operator)).and_then([&](const WeylOperator& f) { return multiply(f); }).transform([](const WeylOperator& p) {
        PolynomialTerms out;
        for (const auto& [m, c] : p.terms_) {
            if (sum_of(m.d) == 0) {
                out.emplace(m.x, c);
            }
        }
        return out;
    });
}

namespace {

// The sum over the terms of c times the product of two monomials, with a minus sign for odd order: what x^a d^b goes to.
auto mapped(const WeylOperator& p, const std::function<std::pair<Monomial, Monomial>(const Monomial&)>& images) -> Result<WeylOperator> {
    return WeylOperator::make(p.variables(), {}).and_then([&](WeylOperator zero) {
        return try_fold(p.terms(), std::move(zero), [&](const WeylOperator& sum, const auto& term) {
            const auto [first, second] = images(term.first);
            const BigRational c = sum_of(term.first.d) % 2 == 1 ? term.second.negate() : term.second;
            return zip_results(WeylOperator::make(p.variables(), {{first, c}}), WeylOperator::make(p.variables(), {{second, whole(1)}}))
                .and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); })
                .and_then([&](const WeylOperator& t) { return sum.add(t); });
        });
    });
}

}  // namespace

auto WeylOperator::adjoint() const -> Result<WeylOperator> {
    // x^a d^b -> (-d)^b x^a.
    return mapped(*this, [](const Monomial& m) { return std::pair{Monomial{Exponents(m.x.size()), m.d}, Monomial{m.x, Exponents(m.x.size())}}; });
}

auto WeylOperator::fourier() const -> Result<WeylOperator> {
    // x^a d^b -> d^a (-x)^b.
    return mapped(*this, [](const Monomial& m) { return std::pair{Monomial{Exponents(m.x.size()), m.x}, Monomial{m.d, Exponents(m.x.size())}}; });
}

auto WeylOperator::order() const -> std::optional<std::uint32_t> {
    const auto orders = terms_ | std::views::transform([](const auto& t) { return sum_of(t.first.d); });
    return terms_.empty() ? std::nullopt : std::optional{std::ranges::max(orders)};
}

auto WeylOperator::bernstein_degree() const -> std::optional<std::uint32_t> {
    const auto degrees = terms_ | std::views::transform([](const auto& t) { return sum_of(t.first.x) + sum_of(t.first.d); });
    return terms_.empty() ? std::nullopt : std::optional{std::ranges::max(degrees)};
}

}  // namespace nimblecas
