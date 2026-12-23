// Moments with symbolic parameters.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.expand;
import nimblecas.simplify;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxOrder = 20;

auto whole(std::size_t n) -> Expr { return Expr::integer(static_cast<std::int64_t>(n)); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(b.mul(Expr::integer(-1))); }
auto over(const Expr& a, const Expr& b) -> Expr { return a.mul(b.pow(Expr::integer(-1))); }

// x (x + step) ... with n factors.
auto stepped_product(const Expr& x, std::int64_t step, std::size_t n) -> Expr {
    std::vector<Expr> factors{Expr::integer(1)};
    for (std::int64_t i = 0; std::cmp_less(i, n); ++i) {
        factors.push_back(x.add(Expr::integer(i * step)));
    }
    return Expr::product(std::move(factors));
}
auto falling(const Expr& x, std::size_t n) -> Expr { return stepped_product(x, -1, n); }

auto factorial(std::size_t n) -> std::int64_t {
    std::int64_t f = 1;  // n <= 20 fits
    for (std::int64_t i = 2; std::cmp_less_equal(i, n); ++i) {
        f *= i;
    }
    return f;
}

// Row n of a triangle where entry k is left + weight(k) * above.
template <class Weight>
auto triangle_row(std::size_t n, Weight weight) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> row{1};
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<std::int64_t> next;
        std::int64_t left = 0;
        std::int64_t k = 0;
        for (const std::int64_t above : row) {
            next.push_back(left + weight(k++) * above);
            left = above;
        }
        next.push_back(left);
        row = std::move(next);
    }
    return row;
}
auto binomial_row(std::size_t n) -> std::vector<std::int64_t> {
    return triangle_row(n, [](std::int64_t) { return 1; });
}
// The number of partitions of n things into k blocks, which turns factorial moments into moments.
auto stirling_row(std::size_t n) -> std::vector<std::int64_t> {
    return triangle_row(n, [](std::int64_t k) { return k; });
}

// The sum over k of row[k] term(k).
auto weighted_sum(const std::vector<std::int64_t>& row, const std::function<Expr(std::size_t)>& term) -> Expr {
    std::vector<Expr> terms;
    for (std::size_t k = 0; const std::int64_t c : row) {
        if (c != 0) {
            terms.push_back(Expr::integer(c).mul(term(k)));
        }
        ++k;
    }
    return Expr::sum(std::move(terms));
}

auto parameter_count(MomentFamily family) -> std::size_t {
    using enum MomentFamily;
    switch (family) {
        case bernoulli:
        case poisson:
        case geometric:
        case exponential:
        case chi_squared:
        case student_t: return 1;
        case hypergeometric: return 3;
        default: return 2;
    }
}

auto moment(MomentFamily family, std::span<const Expr> parameters, std::size_t n) -> Result<Expr> {
    using enum MomentFamily;
    const Expr one = Expr::integer(1);
    const Expr a = parameters.front();
    const Expr b = parameters.back();
    const Expr order = whole(n);
    if (n == 0) {
        return one;
    }
    switch (family) {
        case bernoulli: return a;
        case binomial: return weighted_sum(stirling_row(n), [&](std::size_t k) { return falling(a, k).mul(b.pow(whole(k))); });
        case poisson: return weighted_sum(stirling_row(n), [&](std::size_t k) { return a.pow(whole(k)); });
        case geometric:
            // Entry 0 of the row is 0, so k >= 1.
            return weighted_sum(stirling_row(n), [&](std::size_t k) {
                return Expr::product({Expr::integer(factorial(k)), minus(one, a).pow(minus(whole(k), one)),
                                      a.pow(Expr::integer(-static_cast<std::int64_t>(k)))});
            });
        case exponential: return over(Expr::integer(factorial(n)), a.pow(order));
        case normal:
            return weighted_sum(binomial_row(n), [&](std::size_t k) {
                std::int64_t odd = 1;  // E[Z^k] = (k - 1)!!
                for (std::int64_t i = 3; std::cmp_less(i, k); i += 2) {
                    odd *= i;
                }
                return k % 2 == 1 ? Expr::integer(0)
                                  : Expr::product({a.pow(whole(n - k)), Expr::integer(odd), b.pow(whole(k / 2))});
            });
        case gamma: return stepped_product(a, 1, n).mul(b.pow(order));
        case discrete_uniform: {
            // X = a + Y with Y in 0 .. b - a, whose k-th factorial moment is (b - a)(b - a - 1) ... / (k + 1).
            const Expr width = minus(b, a);
            return weighted_sum(binomial_row(n), [&](std::size_t k) {
                return a.pow(whole(n - k)).mul(weighted_sum(stirling_row(k), [&](std::size_t j) {
                    return over(falling(width, j), whole(j + 1));
                }));
            });
        }
        case negative_binomial:
            return weighted_sum(stirling_row(n), [&](std::size_t k) {
                return stepped_product(a, 1, k).mul(over(minus(one, b), b).pow(whole(k)));
            });
        case hypergeometric:
            return weighted_sum(stirling_row(n), [&](std::size_t k) {
                return over(falling(b, k).mul(falling(parameters.subspan(1).front(), k)), falling(a, k));
            });
        case continuous_uniform: {
            std::vector<Expr> terms;
            for (std::size_t k = 0; k <= n; ++k) {
                terms.push_back(a.pow(whole(k)).mul(b.pow(whole(n - k))));
            }
            return over(Expr::sum(std::move(terms)), whole(n + 1));
        }
        case chi_squared: return stepped_product(a, 2, n);
        case beta: return over(stepped_product(a, 1, n), stepped_product(a.add(b), 1, n));
        case weibull: return b.pow(order).mul(Expr::apply("gamma", {one.add(over(order, a))}));
        case lognormal: return Expr::apply("exp", {order.mul(a).add(over(whole(n * n).mul(b), whole(2)))});
        case student_t: {
            if (n % 2 == 1) {
                return Expr::integer(0);
            }
            std::vector<Expr> factors{a.pow(whole(n / 2))};
            for (std::int64_t i = 1; std::cmp_less_equal(i, n / 2); ++i) {
                factors.push_back(over(Expr::integer(2 * i - 1), a.add(Expr::integer(-2 * i))));
            }
            return Expr::product(std::move(factors));
        }
        case pareto: return over(b.mul(a.pow(order)), minus(b, order));
    }
    return make_error<Expr>(MathError::domain_error);
}

// A term of an expanded polynomial as coefficient and degree.
auto split_term(const Expr& term, const Expr& variable) -> Result<std::pair<Expr, std::size_t>> {
    std::vector<Expr> coefficient{Expr::integer(1)};
    std::int64_t degree = 0;
    const auto take = [&](const Expr& factor) -> bool {
        if (free_of(factor, variable)) {
            coefficient.push_back(factor);
            return true;
        }
        if (factor == variable) {
            ++degree;
            return true;
        }
        for (std::int64_t k = 2; std::cmp_less_equal(k, kMaxOrder); ++k) {
            if (factor == variable.pow(Expr::integer(k))) {
                degree += k;
                return true;
            }
        }
        return false;
    };
    const auto factors = [&]() -> std::vector<Expr> {
        if (std::holds_alternative<MulNode>(term.node().value)) {
            return std::get<MulNode>(term.node().value).factors;
        }
        return {term};
    }();
    return std::ranges::all_of(factors, take)
               ? Result<std::pair<Expr, std::size_t>>{std::pair{Expr::product(std::move(coefficient)),
                                                                static_cast<std::size_t>(degree)}}
               : make_error<std::pair<Expr, std::size_t>>(MathError::domain_error);
}

}  // namespace

auto symbolic_moment(MomentFamily family, std::span<const Expr> parameters, std::size_t n) -> Result<Expr> {
    if (parameters.size() != parameter_count(family)) {
        return make_error<Expr>(MathError::domain_error);
    }
    return n > kMaxOrder ? make_error<Expr>(MathError::not_implemented)
                         : moment(family, parameters, n).and_then(simplify);
}

auto symbolic_expectation(const Expr& polynomial, const Expr& variable, MomentFamily family,
                          std::span<const Expr> parameters) -> Result<Expr> {
    return expand(polynomial).and_then([&](const Expr& flat) -> Result<Expr> {
        std::vector<Expr> terms{flat};
        if (std::holds_alternative<AddNode>(flat.node().value)) {
            terms = std::get<AddNode>(flat.node().value).terms;
        }
        Result<Expr> total = Expr::integer(0);
        for (const Expr& term : terms) {
            total = total.and_then([&](const Expr& before) {
                return split_term(term, variable).and_then([&](const auto& part) {
                    return symbolic_moment(family, parameters, part.second).transform([&](const Expr& m) {
                        return before.add(part.first.mul(m));
                    });
                });
            });
        }
        return total.and_then(simplify);
    });
}

}  // namespace nimblecas
