// The implementation of nimblecas.stochastic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.stochastic;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.stats;
import nimblecas.roots;
import nimblecas.semigroup;

namespace nimblecas {
namespace {

using Values = std::vector<Rational>;

[[nodiscard]] auto zero() -> Rational { return {}; }
[[nodiscard]] auto one() -> Rational { return Rational::from_int(1); }

[[nodiscard]] auto to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}
// The denominator is positive.
[[nodiscard]] auto is_negative(const Rational& r) -> bool { return r.numerator() < 0; }

// A count; overflow above the largest int64.
[[nodiscard]] auto count_of(std::size_t v) -> Result<Rational> {
    return std::in_range<std::int64_t>(v) ? Result<Rational>{Rational::from_int(static_cast<std::int64_t>(v))} : make_error<Rational>(MathError::overflow);
}

// Whether f, which returns a Result<bool>, gives true for each x.
template <std::ranges::input_range R, typename F>
[[nodiscard]] auto all_hold(R&& range, F f) -> Result<bool> {
    return try_find_first(std::forward<R>(range), [&](auto&& x) { return f(x).transform([](bool holds) { return holds ? std::nullopt : std::optional{false}; }); })
        .transform([](const std::optional<bool>& failed) { return !failed; });
}

template <typename R>
[[nodiscard]] auto sum_of(const R& values) -> Result<Rational> {
    return try_fold(values, zero(), [](const Rational& sum, const Rational& v) { return sum.add(v); });
}
template <typename A, typename B>
[[nodiscard]] auto dot(const A& a, const B& b) -> Result<Rational> {
    return try_fold(std::views::zip(a, b), zero(), [](const Rational& sum, const auto& pair) { return sum + std::get<0>(pair).multiply(std::get<1>(pair)); });
}

[[nodiscard]] auto row_of(const Matrix& m, std::size_t i) {
    return std::views::iota(0UZ, m.cols()) | std::views::transform([&m, i](std::size_t j) { return m.at(i, j); });
}

// The matrix of the entries f(i, j), which is a Result<Rational>.
template <typename F>
[[nodiscard]] auto tabulate(std::size_t rows, std::size_t cols, const F& f) -> Result<Matrix> {
    return try_transform(std::views::iota(0UZ, rows), [&](std::size_t i) {
        return try_transform(std::views::iota(0UZ, cols), [&](std::size_t j) -> Result<Rational> { return f(i, j); });
    }).and_then([](std::vector<Values> grid) { return Matrix::from_rows(std::move(grid)); });
}

// x with a x = b; domain_error for a singular a.
[[nodiscard]] auto solution(const Matrix& a, const Values& b) -> Result<Values> {
    return tabulate(b.size(), 1, [&](std::size_t i, std::size_t) { return b[i]; }).and_then([&](const Matrix& column) { return a.solve(column); }).transform([](const Matrix& x) {
        return std::views::iota(0UZ, x.rows()) | std::views::transform([&](std::size_t i) { return x.at(i, 0); }) | std::ranges::to<Values>();
    });
}

// base^e by repeated squaring, for a type with multiply.
template <typename T>
[[nodiscard]] auto power(const T& base, const T& unit, std::size_t e) -> Result<T> {
    struct State {
        T result;
        T square;
        std::size_t e;
    };
    const auto multiplied = [](bool wanted, T& by, const T& with) { return wanted ? by.multiply(with).transform(assign_to(by)) : Result<void>{}; };
    return try_while(State{unit, base, e}, [](const State& s) { return s.e > 0; }, [&](State s) {
        const bool odd = s.e % 2 != 0;
        s.e /= 2;
        return multiplied(odd, s.result, s.square).and_then([&] { return multiplied(s.e > 0, s.square, s.square); }).transform([&] { return std::move(s); });
    }).transform([](State s) { return std::move(s.result); });
}

// The solution pi of pi a = 0 with the sum 1, for the n x n matrix whose transpose has the entries f(i, j). The last
// equation follows from the others and is replaced by the sum. domain_error when pi is not unique.
template <typename F>
[[nodiscard]] auto stationary(std::size_t n, const F& f) -> Result<Values> {
    Values b(n);
    b.back() = one();
    return tabulate(n, n, [&](std::size_t i, std::size_t j) { return i + 1 == n ? Result<Rational>{one()} : f(i, j); }).and_then([&](const Matrix& a) { return solution(a, b); });
}

// The condition has to hold: otherwise a domain_error.
[[nodiscard]] auto required(Result<bool> condition) -> Result<void> {
    return condition.and_then([](bool holds) { return holds ? Result<void>{} : make_error<void>(MathError::domain_error); });
}

// --- Reachability, exactly: a transition exists when its entry is not zero ---

using BMat = std::vector<std::vector<bool>>;

[[nodiscard]] auto adjacency(const Matrix& p) -> BMat {
    const auto exists = [](const Rational& r) { return !r.is_zero(); };
    return std::views::iota(0UZ, p.rows()) | std::views::transform([&](std::size_t i) { return row_of(p, i) | std::views::transform(exists) | std::ranges::to<std::vector<bool>>(); }) |
           std::ranges::to<BMat>();
}

// to = to or from
auto join(std::vector<bool>& to, const std::vector<bool>& from) -> void { std::ranges::transform(to, from, to.begin(), std::logical_or{}); }

[[nodiscard]] auto bool_mul(const BMat& a, const BMat& b) -> BMat {
    BMat c;
    for (const std::vector<bool>& left : a) {
        std::vector<bool>& row = c.emplace_back(b.size(), false);
        for (const auto& [there, from] : std::views::zip(left, b)) {
            if (there) {
                join(row, from);
            }
        }
    }
    return c;
}

[[nodiscard]] auto all_true(const BMat& m) -> bool {
    return std::ranges::all_of(m, [](const std::vector<bool>& row) { return std::ranges::all_of(row, std::identity{}); });
}

}  // namespace

// --- Markov chains in discrete time ------------------------------------------

auto is_stochastic(const Matrix& p) -> Result<bool> {
    if (!p.is_square() || p.rows() == 0) {
        return false;
    }
    return all_hold(std::views::iota(0UZ, p.rows()), [&](std::size_t i) -> Result<bool> {
        const auto row = row_of(p, i);
        return std::ranges::any_of(row, is_negative) ? Result<bool>{false} : sum_of(row).transform([](const Rational& sum) { return sum == one(); });
    });
}

auto stationary_distribution(const Matrix& p) -> Result<std::vector<Rational>> {
    return required(is_stochastic(p)).and_then([&] {
        // P^T - I
        return stationary(p.rows(), [&](std::size_t i, std::size_t j) { return i == j ? p.at(j, i).subtract(one()) : Result<Rational>{p.at(j, i)}; });
    });
}

auto n_step_transition(const Matrix& p, std::size_t n) -> Result<Matrix> {
    return p.is_square() ? power(p, Matrix::identity(p.rows()), n) : make_error<Matrix>(MathError::domain_error);
}

auto is_irreducible(const Matrix& p) -> Result<bool> {
    if (!p.is_square() || p.rows() == 0) {
        return make_error<bool>(MathError::domain_error);
    }
    BMat reach = adjacency(p);
    for (std::size_t i = 0; std::vector<bool>& row : reach) {
        row[i++] = true;  // a state reaches itself in no steps
    }
    // Warshall's transitive closure.
    for (std::size_t k = 0; k < reach.size(); ++k) {
        const std::vector<bool> through = reach[k];
        for (std::vector<bool>& row : reach) {
            if (row[k]) {
                join(row, through);
            }
        }
    }
    return all_true(reach);
}

auto is_aperiodic(const Matrix& p) -> Result<bool> {
    // The period belongs to a class of states that reach each other: a chain with several has none.
    return required(is_irreducible(p)).transform([&] {
        const std::size_t others = p.rows() - 1;
        const BMat base = adjacency(p);
        // Irreducible and aperiodic means that some power is positive, and then one within Wielandt's bound is.
        BMat now = base;
        for ([[maybe_unused]] const std::size_t k : std::views::iota(0UZ, others * others)) {
            if (all_true(now)) {
                return true;
            }
            now = bool_mul(now, base);
        }
        return all_true(now);
    });
}

auto fundamental_matrix(const Matrix& p) -> Result<Matrix> {
    return stationary_distribution(p).and_then([&](const Values& pi) {
        const std::size_t n = p.rows();
        // (I - P + W)^-1, each row of W being pi.
        return (Matrix::identity(n).subtract(p) + tabulate(n, n, [&](std::size_t, std::size_t j) { return pi[j]; })).and_then([](const Matrix& core) { return core.inverse(); });
    });
}

auto mean_first_passage_times(const Matrix& p) -> Result<Matrix> {
    return stationary_distribution(p).and_then([&](const Values& pi) {
        return fundamental_matrix(p).and_then([&](const Matrix& z) {
            // The mean time of recurrence 1 / pi_j, and (z_jj - z_ij) / pi_j.
            return tabulate(p.rows(), p.rows(), [&](std::size_t i, std::size_t j) { return i == j ? one().divide(pi[j]) : z.at(j, j).subtract(z.at(i, j)) / pi[j]; });
        });
    });
}

auto ergodic_mean(const Matrix& p, std::span<const Rational> values) -> Result<Rational> {
    return stationary_distribution(p).and_then([&](const Values& pi) { return values.size() == pi.size() ? dot(pi, values) : make_error<Rational>(MathError::domain_error); });
}

// --- Markov chains in continuous time ----------------------------------------

auto is_generator(const Matrix& q) -> Result<bool> {
    if (!q.is_square() || q.rows() == 0) {
        return false;
    }
    const auto indices = std::views::iota(0UZ, q.rows());
    return all_hold(indices, [&](std::size_t i) -> Result<bool> {
        const bool bad = std::ranges::any_of(indices, [&](std::size_t j) { return i != j && is_negative(q.at(i, j)); });
        return bad ? Result<bool>{false} : sum_of(row_of(q, i)).transform([](const Rational& sum) { return sum.is_zero(); });
    });
}

auto ctmc_stationary_distribution(const Matrix& q) -> Result<std::vector<Rational>> {
    return required(is_generator(q)).and_then([&] { return stationary(q.rows(), [&](std::size_t i, std::size_t j) { return Result<Rational>{q.at(j, i)}; }); });
}

// What nimblecas.semigroup computes.
auto markov_resolvent(const Matrix& q, const Rational& s) -> Result<Matrix> { return resolvent(q, s); }

// --- Absorbing chains, random walks, birth and death ----------------------------

auto absorbing_analysis(const Matrix& p) -> Result<AbsorbingChain> {
    return required(is_stochastic(p)).and_then([&]() -> Result<AbsorbingChain> {
        AbsorbingChain out;
        for (const std::size_t i : std::views::iota(0UZ, p.rows())) {
            (p.at(i, i) == one() ? out.absorbing : out.transient).push_back(i);
        }
        if (out.absorbing.empty()) {
            return make_error<AbsorbingChain>(MathError::domain_error);  // not an absorbing chain
        }
        const std::size_t t = out.transient.size();
        // P in the order transient, absorbing has the blocks Q and R in its upper rows. N = (I - Q)^-1, and N R are the
        // probabilities of absorption. A singular I - Q, a domain_error, has no finite time of absorption.
        return tabulate(t, t, [&](std::size_t a, std::size_t b) {
                   const Rational q = p.at(out.transient[a], out.transient[b]);
                   return a == b ? one().subtract(q) : q.negate();
               })
            .and_then([](const Matrix& m) { return m.inverse(); })
            .and_then([&](const Matrix& n) {
                out.fundamental = n;
                return try_transform(std::views::iota(0UZ, t), [&](std::size_t a) { return sum_of(row_of(n, a)); });
            })
            .transform(assign_to(out.expected_steps))
            .and_then([&] { return tabulate(t, out.absorbing.size(), [&](std::size_t a, std::size_t c) { return p.at(out.transient[a], out.absorbing[c]); }); })
            .and_then([&](const Matrix& r) { return out.fundamental.multiply(r); })
            .transform(assign_to(out.absorption_probabilities))
            .transform([&] { return std::move(out); });
    });
}

namespace {

// 1 - p for a walk between 0 and n > 0 from k <= n, with 0 < p < 1.
[[nodiscard]] auto ruin_setup(std::size_t n, std::size_t k, const Rational& p) -> Result<Rational> {
    const bool good = n > 0 && k <= n && p.numerator() > 0 && p.numerator() < p.denominator();
    return good ? one().subtract(p) : make_error<Rational>(MathError::domain_error);
}

}  // namespace

auto gamblers_ruin_probability(std::size_t n, std::size_t k, const Rational& p) -> Result<Rational> {
    return ruin_setup(n, k, p).and_then([&](const Rational& q) -> Result<Rational> {
        if (k == 0) {
            return one();
        }
        if (k == n) {
            return zero();
        }
        if (p == q) {
            return count_of(n - k) / count_of(n);
        }
        // (r^k - r^n) / (1 - r^n) with r = q / p, which is not 1.
        return q.divide(p).and_then([&](const Rational& r) {
            const auto rn = power(r, one(), n);
            return (power(r, one(), k) - rn) / (one() - rn);
        });
    });
}

auto gamblers_ruin_duration(std::size_t n, std::size_t k, const Rational& p) -> Result<Rational> {
    return ruin_setup(n, k, p).and_then([&](const Rational& q) -> Result<Rational> {
        if (k == 0 || k == n) {
            return zero();
        }
        const auto from = count_of(k);
        const auto to = count_of(n);
        if (p == q) {
            return from * (to - from);
        }
        // (k - n (1 - r^k) / (1 - r^n)) / (q - p) with r = q / p.
        return q.divide(p).and_then([&](const Rational& r) {
            return (from - to * ((one() - power(r, one(), k)) / (one() - power(r, one(), n)))) / q.subtract(p);
        });
    });
}

auto birth_death_stationary(std::span<const Rational> birth, std::span<const Rational> death)
    -> Result<std::vector<Rational>> {
    if (birth.size() != death.size() || std::ranges::any_of(birth, is_negative) || std::ranges::any_of(death, is_negative)) {
        return make_error<Values>(MathError::domain_error);
    }
    // pi_i / pi_(i-1) = birth_(i-1) / death_i; the sum of all is at least pi_0 = 1.
    Values pi{one()};
    return try_for_each(std::views::zip(birth, death), [&](const auto& rates) {
        const auto& [up, down] = rates;
        return (pi.back() * up.divide(down)).transform([&](const Rational& next) { pi.push_back(next); });
    })
        .and_then([&] { return sum_of(pi); })
        .and_then([&](const Rational& total) { return try_transform(pi, [&](const Rational& v) { return v.divide(total); }); });
}

// --- Samples of a stationary process --------------------------------------------

namespace {

// The sum of (x_t - mean x)(y_(t+lag) - mean y) over the pairs that exist, divided by their number or, biased, by the
// length of the samples. lag is less than this.
[[nodiscard]] auto lagged_covariance(std::span<const Rational> x, const Rational& mean_x, std::span<const Rational> y, const Rational& mean_y, std::size_t lag, bool biased)
    -> Result<Rational> {
    const std::size_t pairs = x.size() - lag;
    return try_fold(std::views::zip(x.first(pairs), y.subspan(lag)), zero(),
                    [&](const Rational& sum, const auto& pair) { return sum + std::get<0>(pair).subtract(mean_x) * std::get<1>(pair).subtract(mean_y); })
        .and_then([&](const Rational& sum) { return sum.divide(Rational::from_int(static_cast<std::int64_t>(biased ? x.size() : pairs))); });
}
// f(0), ..., f(max_lag) for samples of length n. No lag from n on has a pair of values.
template <typename F>
[[nodiscard]] auto for_lags(std::size_t n, std::size_t max_lag, const F& f) -> Result<Values> {
    return max_lag < n ? try_transform(std::views::iota(0UZ, max_lag + 1), f) : make_error<Values>(MathError::domain_error);
}

}  // namespace

auto autocovariance_at(std::span<const Rational> x, std::size_t lag, bool biased)
    -> Result<Rational> {
    if (lag >= x.size()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return mean(x).and_then([&](const Rational& m) { return lagged_covariance(x, m, x, m, lag, biased); });
}

auto autocovariance(std::span<const Rational> x, std::size_t max_lag, bool biased)
    -> Result<std::vector<Rational>> {
    return for_lags(x.size(), max_lag, [&](std::size_t lag) { return autocovariance_at(x, lag, biased); });
}

auto autocorrelation(std::span<const Rational> x, std::size_t max_lag, bool biased)
    -> Result<std::vector<Rational>> {
    // A constant sample is a division by zero.
    return autocovariance(x, max_lag, biased).and_then([](const Values& r) { return try_transform(r, [&](const Rational& v) { return v.divide(r.front()); }); });
}

auto cross_covariance_at(std::span<const Rational> x, std::span<const Rational> y,
                         std::int64_t lag, bool biased) -> Result<Rational> {
    const auto n = std::ssize(x);
    if (y.size() != x.size() || lag >= n || lag <= -n) {
        return make_error<Rational>(MathError::domain_error);
    }
    return mean(x).and_then([&](const Rational& mean_x) {
        return mean(y).and_then([&](const Rational& mean_y) {
            return lag >= 0 ? lagged_covariance(x, mean_x, y, mean_y, static_cast<std::size_t>(lag), biased)
                            : lagged_covariance(y, mean_y, x, mean_x, static_cast<std::size_t>(-lag), biased);
        });
    });
}

auto cross_covariance(std::span<const Rational> x, std::span<const Rational> y,
                      std::size_t max_lag, bool biased) -> Result<std::vector<Rational>> {
    return for_lags(x.size(), max_lag, [&](std::size_t lag) { return cross_covariance_at(x, y, static_cast<std::int64_t>(lag), biased); });
}

auto is_wss(std::span<const Rational> x, std::size_t max_lag) -> Result<bool> {
    const std::size_t half = x.size() / 2;
    if (max_lag >= half) {
        return make_error<bool>(MathError::domain_error);  // too short to tell
    }
    // The mean and the covariances of the two halves have to be the same.
    const auto first = x.first(half);
    const auto second = x.subspan(half, half);
    const auto same = [](const Result<Rational>& a, const Result<Rational>& b) { return zip_results(a, b).transform(unpacked(std::equal_to{})); };
    return same(mean(first), mean(second)).and_then([&](bool means) {
        return means ? all_hold(std::views::iota(0UZ, max_lag + 1), [&](std::size_t lag) { return same(autocovariance_at(first, lag, true), autocovariance_at(second, lag, true)); })
                     : Result<bool>{false};
    });
}

// --- AR, MA and ARMA processes ---------------------------------------------------

namespace {

// Equation k of Yule and Walker, rho_k - sum_j phi_j rho_|k-j| = 0, in the unknowns rho_1, ..., rho_p; the last entry is the
// right-hand side, which takes the terms with rho_0 = 1.
[[nodiscard]] auto yule_walker_equation(std::span<const Rational> ar, std::size_t k) -> Result<Values> {
    const std::size_t p = ar.size();
    Values row(p + 1);
    row[k - 1] = one();
    return try_for_each(ar | std::views::enumerate, [&](const auto& term) {
        const std::size_t j = static_cast<std::size_t>(std::get<0>(term)) + 1;
        const Rational& phi = std::get<1>(term);
        const std::size_t distance = std::max(j, k) - std::min(j, k);
        Rational& entry = distance == 0 ? row.back() : row[distance - 1];
        return (distance == 0 ? entry.add(phi) : entry.subtract(phi)).transform(assign_to(entry));
    }).transform([&] { return std::move(row); });
}

// rho_1, ..., rho_p; domain_error for parameters without a stationary process.
[[nodiscard]] auto yule_walker_solution(std::span<const Rational> ar) -> Result<Values> {
    const std::size_t p = ar.size();
    return try_transform(std::views::iota(1UZ, p + 1), [&](std::size_t k) { return yule_walker_equation(ar, k); }).and_then([&](const std::vector<Values>& rows) {
        return tabulate(p, p, [&](std::size_t i, std::size_t j) { return rows[i][j]; }).and_then([&](const Matrix& a) {
            return solution(a, rows | std::views::transform([](const Values& row) { return row.back(); }) | std::ranges::to<Values>());
        });
    });
}

[[nodiscard]] auto is_too_long(std::size_t max_lag) -> bool { return max_lag > kMaxLag; }

}  // namespace

auto yule_walker_autocorrelation(std::span<const Rational> ar, std::size_t max_lag)
    -> Result<std::vector<Rational>> {
    if (is_too_long(max_lag)) {
        return make_error<Values>(MathError::domain_error);
    }
    const std::size_t p = ar.size();
    if (p == 0) {  // white noise
        Values rho(max_lag + 1);
        rho.front() = one();
        return rho;
    }
    return yule_walker_solution(ar).and_then([&](const Values& first) {
        Values rho{one()};
        rho.append_range(first);
        // rho_k = sum_j phi_j rho_(k-j) for k > p.
        const std::size_t more = max_lag > p ? max_lag - p : 0;
        return try_for_each(std::views::iota(0UZ, more), [&](std::size_t) {
            return dot(ar, rho | std::views::reverse).transform([&](const Rational& next) { rho.push_back(next); });
        }).transform([&] {
            rho.resize(max_lag + 1);
            return std::move(rho);
        });
    });
}

auto ar_autocovariance(std::span<const Rational> ar, const Rational& sigma2, std::size_t max_lag)
    -> Result<std::vector<Rational>> {
    return yule_walker_autocorrelation(ar, std::max(max_lag, ar.size())).and_then([&](const Values& rho) {
        // gamma_0 = sigma^2 / (1 - sum_j phi_j rho_j)
        return (sigma2 / (one() - dot(ar, rho | std::views::drop(1)))).and_then([&](const Rational& gamma0) {
            return try_transform(rho | std::views::take(max_lag + 1), [&](const Rational& r) { return gamma0.multiply(r); });
        });
    });
}

auto ma_autocovariance(std::span<const Rational> ma, const Rational& sigma2, std::size_t max_lag)
    -> Result<std::vector<Rational>> {
    if (is_too_long(max_lag)) {
        return make_error<Values>(MathError::domain_error);
    }
    Values theta{one()};
    theta.append_range(ma);
    // Zero above the order of the process.
    return try_transform(std::views::iota(0UZ, std::min(max_lag + 1, theta.size())), [&](std::size_t lag) { return dot(theta, theta | std::views::drop(lag)) * sigma2; })
        .transform([&](Values gamma) {
            gamma.resize(max_lag + 1);
            return gamma;
        });
}

namespace {

// Whether all roots lie outside the unit circle, as far as the rational ones tell. One on it or inside decides; when
// all are rational and outside that decides too, and otherwise it stays open.
[[nodiscard]] auto certify_outside_unit_circle(const RationalPoly& poly)
    -> Result<StabilityCertificate> {
    if (poly.degree() <= 0) {
        return StabilityCertificate::stable;
    }
    return rational_roots(poly).transform([&](const auto& roots) {
        const auto inside = [](const Rational& r) { return r.numerator() <= r.denominator() && -r.numerator() <= r.denominator(); };
        if (std::ranges::any_of(roots | std::views::keys, inside)) {
            return StabilityCertificate::unstable;
        }
        const bool all_rational = std::ranges::fold_left(roots | std::views::values, std::int64_t{0}, std::plus{}) == poly.degree();
        return all_rational ? StabilityCertificate::stable : StabilityCertificate::indeterminate;
    });
}

}  // namespace

auto ar_is_stationary(std::span<const Rational> ar) -> Result<StabilityCertificate> {
    // 1 - sum_k phi_k z^k
    return try_transform(ar, [](const Rational& phi) { return phi.negate(); }).and_then([](Values c) {
        c.insert(c.begin(), one());
        return certify_outside_unit_circle(RationalPoly::from_coeffs(std::move(c)));
    });
}

auto ma_is_invertible(std::span<const Rational> ma) -> Result<StabilityCertificate> {
    // 1 + sum_k theta_k z^k
    Values c{one()};
    c.append_range(ma);
    return certify_outside_unit_circle(RationalPoly::from_coeffs(std::move(c)));
}

// --- Differences and partial autocorrelation ----------------------------------------

auto difference(std::span<const Rational> x, std::size_t d) -> Result<std::vector<Rational>> {
    return try_fold(std::views::iota(0UZ, d), Values(x.begin(), x.end()), [](const Values& now, std::size_t) {
        return now.empty() ? make_error<Values>(MathError::domain_error)  // d is larger than the sample
                           : try_transform(now | std::views::adjacent<2>, [](const auto& pair) { return std::get<1>(pair).subtract(std::get<0>(pair)); });
    });
}

auto integrate(std::span<const Rational> y, std::span<const Rational> initial)
    -> Result<std::vector<Rational>> {
    // The innermost difference first: its first value is the last of `initial`.
    return try_fold(initial | std::views::reverse, Values(y.begin(), y.end()), [](const Values& steps, const Rational& first) {
        Values sums{first};
        return try_for_each(steps, [&](const Rational& step) { return sums.back().add(step).transform([&](const Rational& sum) { sums.push_back(sum); }); }).transform([&] {
            return std::move(sums);
        });
    });
}

auto partial_autocorrelation(std::span<const Rational> autocov)
    -> Result<std::vector<Rational>> {
    if (autocov.empty()) {
        return make_error<Values>(MathError::domain_error);
    }
    // The recursion of Durbin and Levinson: phi are the coefficients of the predictor of order k - 1, v is the variance of its
    // error, and the last coefficient of order k is the partial autocorrelation. No variance left is a division by zero.
    struct Predictor {
        Rational v;
        Values phi;
        Values partial;
    };
    return try_fold(std::views::iota(1UZ, autocov.size()), Predictor{.v = autocov.front(), .phi = {}, .partial = {}}, [&](const Predictor& now, std::size_t k) {
        const auto& phi = now.phi;
        const Rational last = phi.empty() ? zero() : phi.back();
        return (now.v * (one() - last.multiply(last))).and_then([&](const Rational& v) {
            return ((autocov[k] - dot(phi, autocov.first(k) | std::views::drop(1) | std::views::reverse)) / v).and_then([&](const Rational& next) {
                return try_transform(std::views::zip(phi, phi | std::views::reverse), [&](const auto& pair) { return std::get<0>(pair) - next.multiply(std::get<1>(pair)); })
                    .transform([&](Values updated) {
                        updated.push_back(next);
                        Predictor out{.v = v, .phi = std::move(updated), .partial = now.partial};
                        out.partial.push_back(next);
                        return out;
                    });
            });
        });
    }).transform([](Predictor p) { return std::move(p.partial); });
}

// --- Spectral densities, in double precision ---------------------------------------------

auto to_doubles(std::span<const Rational> xs) -> std::vector<double> {
    return xs | std::views::transform(to_double) | std::ranges::to<std::vector>();
}

namespace {

// The values of density at num_points frequencies from 0 to 1/2. density returns a Result<double>.
template <typename F>
[[nodiscard]] auto spectrum(std::size_t num_points, const F& density) -> Result<PowerSpectrum> {
    if (num_points < 2 || is_too_long(num_points)) {
        return make_error<PowerSpectrum>(MathError::domain_error);
    }
    const auto last = static_cast<double>(num_points - 1);
    std::vector<double> frequencies =
        std::views::iota(0UZ, num_points) | std::views::transform([last](std::size_t k) { return 0.5 * static_cast<double>(k) / last; }) | std::ranges::to<std::vector>();
    return try_transform(frequencies, density).transform([&](std::vector<double> values) {
        return PowerSpectrum{.frequencies = std::move(frequencies), .values = std::move(values)};
    });
}

constexpr double kTwoPi = 2.0 * std::numbers::pi;

}  // namespace

auto power_spectral_density(std::span<const double> autocov_onesided, std::size_t num_points)
    -> Result<PowerSpectrum> {
    if (autocov_onesided.empty()) {
        return make_error<PowerSpectrum>(MathError::domain_error);
    }
    return spectrum(num_points, [&](double f) -> Result<double> {
        double sum = autocov_onesided.front();
        for (double lag = 1.0; const double r : autocov_onesided.subspan(1)) {
            sum += 2.0 * r * std::cos(kTwoPi * f * lag);
            lag += 1.0;
        }
        return sum;
    });
}

auto power_spectral_density(std::span<const Rational> autocov_onesided, std::size_t num_points)
    -> Result<PowerSpectrum> {
    const std::vector<double> r = to_doubles(autocov_onesided);
    return power_spectral_density(std::span<const double>{r}, num_points);
}

auto arma_spectral_density(std::span<const Rational> ar, std::span<const Rational> ma,
                           double sigma2, std::size_t num_points) -> Result<PowerSpectrum> {
    using Complex = std::complex<double>;
    const std::vector<double> phi = to_doubles(ar);
    const std::vector<double> theta = to_doubles(ma);
    return spectrum(num_points, [&](double f) -> Result<double> {
        const Complex x = std::exp(Complex{0.0, -(kTwoPi * f)});
        // 1 - sum phi_k x^k and 1 + sum theta_k x^k
        Complex below{1.0, 0.0};
        for (Complex power{1.0, 0.0}; const double c : phi) {
            power *= x;
            below -= c * power;
        }
        Complex above{1.0, 0.0};
        for (Complex power{1.0, 0.0}; const double c : theta) {
            power *= x;
            above += c * power;
        }
        const double size = std::norm(below);
        // Zero: a root of the AR polynomial on the unit circle.
        return size == 0.0 ? make_error<double>(MathError::not_implemented) : Result<double>{sigma2 * std::norm(above) / size};
    });
}

}  // namespace nimblecas
