// Implementation of nimblecas.matrix_functions.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_functions.symbolic;

import std;
import nimblecas.core;
import nimblecas.expr_operators.exact;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.matrix_functions;

namespace nimblecas {
namespace {

[[nodiscard]] auto simplified_rows(const std::vector<std::vector<Expr>>& terms, std::size_t cols)
    -> Result<std::vector<std::vector<Expr>>> {
    const auto entry = [&](std::size_t k) { return simplify(terms.at(k).empty() ? Expr::integer(0) : Expr::sum(terms.at(k))); };
    return try_transform(std::views::iota(0UZ, cols == 0 ? 0 : terms.size() / cols), [&](std::size_t i) { return try_transform(std::views::iota(i * cols, (i + 1) * cols), entry); });
}

// Appends scalar * m(i, j) to entry (i, j) of the flat list of term lists.
[[nodiscard]] auto scatter(std::vector<std::vector<Expr>>& entries, const Matrix& m,
                           const Expr& scalar) -> Result<void> {
    return try_for_each(std::views::iota(0UZ, m.rows() * m.cols()), [&](std::size_t k) {
        const Rational& value = m.at(k / m.cols(), k % m.cols());
        return value.is_zero() ? Result<void>{} : exact_expr(value).transform([&](Expr c) { entries.at(k).push_back(Expr::product({std::move(c), scalar})); });
    });
}


// t^power e^(alpha t), times the cosine or the sine over w for w = sqrt(|beta|).
[[nodiscard]] auto scalar_of(const ExponentialTerm& term, const Expr& t) -> Result<Expr> {
    const bool circular = term.beta.numerator() < 0;
    const auto frequency = (circular ? term.beta.negate() : Result<Rational>{term.beta}).and_then([](const Rational& r) { return exact_expr(r); });
    return zip_results(exact_expr(term.alpha), frequency, Expr::rational(1, 2)).transform(unpacked([&](const Expr& alpha, const Expr& square, const Expr& half) {
        std::vector<Expr> factors;
        if (term.power > 0) {
            factors.push_back(Expr::power(t, Expr::integer(static_cast<std::int64_t>(term.power))));
        }
        if (!term.alpha.is_zero()) {
            factors.push_back(Expr::apply("exp", {Expr::product({alpha, t})}));
        }
        if (term.kind != ExpKind::plain) {
            const Expr w = Expr::power(square, half);
            const Expr angle = Expr::product({w, t});
            const bool cosine = term.kind == ExpKind::cosine;
            factors.push_back(Expr::apply(cosine ? (circular ? "cos" : "cosh") : (circular ? "sin" : "sinh"), {angle}));
            if (!cosine) {
                factors.push_back(Expr::power(w, Expr::integer(-1)));
            }
        }
        return factors.empty() ? Expr::integer(1) : Expr::product(std::move(factors));
    }));
}

}  // namespace

auto form_to_expr(const ExponentialForm& f, const std::string& t)
    -> Result<std::vector<std::vector<Expr>>> {
    const Expr var = Expr::symbol(t);
    std::vector<std::vector<Expr>> entries(f.rows * f.cols);
    return try_for_each(f.terms, [&](const ExponentialTerm& term) {
        return scalar_of(term, var).and_then([&](const Expr& scalar) { return scatter(entries, term.coefficient, scalar); });
    }).and_then([&] { return simplified_rows(entries, f.cols); });
}

auto primary_matrix_function(const Matrix& a, const SymbolicDerivatives& f)
    -> Result<std::vector<std::vector<Expr>>> {
    using Out = std::vector<std::vector<Expr>>;
    if (!f) {
        return make_error<Out>(MathError::domain_error);
    }
    std::vector<std::vector<Expr>> entries(a.rows() * a.cols());
    // f(alpha + J) with J^2 = beta: the even and odd parts in root = sqrt(beta).
    const auto add_pair = [&](const SpectralComponent& c, const Matrix& m, std::size_t j, const Expr& alpha, const Expr& beta, const Expr& half) {
        const Expr minus_one = Expr::integer(-1);
        const Expr root = Expr::power(beta, half);
        return zip_results(f(j, Expr::sum({alpha, root})), f(j, Expr::sum({alpha, Expr::product({minus_one, root})})), c.rotation.multiply(m), Expr::rational(-1, 2))
            .and_then(unpacked([&](const Expr& plus, const Expr& minus, const Matrix& jm, const Expr& minus_half) {
                const Expr even = Expr::product({half, Expr::sum({plus, minus})});
                const Expr odd = Expr::product({half, Expr::power(beta, minus_half), Expr::sum({plus, Expr::product({minus_one, minus})})});
                return scatter(entries, m, even).and_then([&] { return scatter(entries, jm, odd); });
            }));
    };
    const auto add_component = [&](const SpectralComponent& c) {
        return zip_results(nilpotent_powers(c), exact_expr(c.alpha), exact_expr(c.beta), Expr::rational(1, 2)).and_then(unpacked([&](const std::vector<Matrix>& powers, const Expr& alpha, const Expr& beta, const Expr& half) {
            if (c.quadratic && c.beta.numerator() < 0) {
                return make_error<void>(MathError::not_implemented);
            }
            return try_for_each(std::views::iota(0UZ, powers.size()), [&](std::size_t j) {
                const Matrix& m = powers.at(j);
                return c.quadratic ? add_pair(c, m, j, alpha, beta, half) : f(j, alpha).and_then([&](const Expr& value) { return scatter(entries, m, value); });
            });
        }));
    };
    return spectral_decomposition(a)
        .and_then([&](const std::vector<SpectralComponent>& parts) { return try_for_each(parts, add_component); })
        .and_then([&] { return simplified_rows(entries, a.cols()); });
}

}  // namespace nimblecas
