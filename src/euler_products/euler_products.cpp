// Euler products over the primes: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.euler_products;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas {
namespace {

constexpr int kMaxK = 400;     // terms of the Moebius inversion
constexpr double kEuler = 0.57721566490153286060651209008240243104;

// The Moebius function for small k.
auto moebius(int k) -> int {
    int result = 1;
    int n = k;
    for (int p = 2; p * p <= n; ++p) {
        if (n % p == 0) {
            n /= p;
            if (n % p == 0) {
                return 0;
            }
            result = -result;
        }
    }
    if (n > 1) {
        result = -result;
    }
    return result;
}

auto valid(double s) -> bool { return std::isfinite(s) && s > 1.0; }

// log zeta(x) for x > 1, accurate even when zeta is 1 to the last bit: for large x the tail zeta(x) - 1 = sum_{n>=2} n^(-x) is
// summed directly and fed to log1p, so that terms like 3^(-x) survive after 2^(-x) cancels elsewhere.
auto log_zeta(double x) -> Result<double> {
    if (x < 7.0) {
        return riemann_zeta(x).transform([](double z) { return std::log(z); });
    }
    double tail = 0.0;
    for (int n = 2;; ++n) {
        const double term = std::pow(static_cast<double>(n), -x);
        tail += term;
        if (term < 1e-19 * (1.0 + tail)) {
            break;
        }
    }
    return std::log1p(tail);
}

// log beta(x) for x > 1 (the Dirichlet beta, L of the character mod 4), accurate for large x the same way.
auto log_beta(double x) -> Result<double> {
    if (x < 7.0) {
        return dirichlet_beta(x).transform([](double b) { return std::log(b); });
    }
    double tail = 0.0;
    for (int n = 1;; ++n) {
        const double term = (n % 2 == 1 ? -1.0 : 1.0) * std::pow(2.0 * static_cast<double>(n) + 1.0, -x);
        tail += term;
        if (std::abs(term) < 1e-19 * (1.0 + std::abs(tail))) {
            break;
        }
    }
    return std::log1p(tail);
}

// log of the Dirichlet L of the principal character mod 4: zeta with the factor at 2 removed.
auto log_l_principal(double s) -> Result<double> {
    return log_zeta(s).transform([&](double z) { return z + std::log1p(-std::pow(2.0, -s)); });
}

// The tail of P at k, through zeta or beta: each term mu(k)/k log L(ks). The log is about 2^(-ks) for large ks, so it stops fast.
auto prime_zeta_from(double s, const std::function<Result<double>(int, double)>& log_l) -> Result<double> {
    double total = 0.0;
    for (int k = 1; k <= kMaxK; ++k) {
        const int mu = moebius(k);
        if (mu == 0) {
            continue;
        }
        const double ks = static_cast<double>(k) * s;
        if (ks > 1100.0) {
            break;
        }
        const auto term = log_l(k, ks);
        if (!term) {
            return term;
        }
        const double step = static_cast<double>(mu) / static_cast<double>(k) * *term;
        total += step;
        if (k > 2 && std::abs(step) < 1e-18) {
            break;
        }
    }
    return total;
}

auto log_zeta_term(int /*k*/, double ks) -> Result<double> { return log_zeta(ks); }

// For the character mod 4: chi^k is chi for odd k and the principal character for even k.
// log of zeta with the Euler factor at 2 removed: for the primes p >= 3.
auto log_zeta_odd(int /*k*/, double ks) -> Result<double> {
    return log_l_principal(ks);
}

auto log_l_mod4(int k, double ks) -> Result<double> {
    return k % 2 == 1 ? log_beta(ks) : log_l_principal(ks);
}

// The Taylor coefficients of log(1 - series), where `series` holds the coefficients of u^0 .. u^n with series[0] = 0.
auto log_one_minus(const std::vector<double>& series) -> std::vector<double> {
    const std::size_t n = series.size();
    std::vector<double> poly(n);  // P = 1 - series
    poly.front() = 1.0;
    for (std::size_t i = 1; i < n; ++i) {
        poly[i] = -series[i];
    }
    std::vector<double> out(n);  // out = log P, P[0] = 1
    for (std::size_t k = 1; k < n; ++k) {
        double sum = poly[k] * static_cast<double>(k);
        // The sum of j out_j poly_(k - j) for 0 < j < k.
        double j = 1.0;
        for (const auto& [a, b] : std::views::zip(std::span{out}.subspan(1, k - 1), std::span{poly}.subspan(1, k - 1) | std::views::reverse)) {
            sum -= j * a * b;
            j += 1.0;
        }
        out[k] = sum / static_cast<double>(k);
    }
    return out;
}

}  // namespace

auto prime_zeta(double s) -> Result<double> {
    return valid(s) ? prime_zeta_from(s, log_zeta_term) : make_error<double>(MathError::domain_error);
}

auto prime_zeta_mod4(double s) -> Result<double> {
    return valid(s) ? prime_zeta_from(s, log_l_mod4) : make_error<double>(MathError::domain_error);
}

auto prime_zeta_residue(double s, int residue) -> Result<double> {
    if (!valid(s) || (residue != 1 && residue != 3)) {
        return make_error<double>(MathError::domain_error);
    }
    // Over the odd primes P(s) - 2^(-s) splits by the character: (P - 2^(-s) +- P_chi) / 2.
    return zip_results(prime_zeta(s), prime_zeta_mod4(s)).transform([&](const auto& parts) {
        const auto& [p, chi] = parts;
        const double odd = p - std::pow(2.0, -s);
        return residue == 1 ? (odd + chi) / 2.0 : (odd - chi) / 2.0;
    });
}

auto mertens_constant() -> double {
    // M = gamma + sum_p (log(1 - 1/p) + 1/p) = gamma - sum_{k>=2} P(k)/k.
    double total = kEuler;
    for (int k = 2; k <= 2000; ++k) {
        const double p = prime_zeta(static_cast<double>(k)).value_or(0.0);
        total -= p / static_cast<double>(k);
        if (p < 1e-20) {
            break;
        }
    }
    return total;
}

auto twin_prime_constant() -> double {
    // log C_2 = sum_{p>=3} log(1 - 1/(p-1)^2). With u = 1/p, 1/(p-1)^2 = sum_{k>=2} (k-1) u^k.
    constexpr std::size_t kTerms = 160;
    std::vector<double> series(kTerms);
    for (std::size_t k = 2; k < kTerms; ++k) {
        series[k] = static_cast<double>(k - 1);
    }
    const std::vector<double> coefficients = log_one_minus(series);
    double total = 0.0;
    for (std::size_t k = 2; k < kTerms; ++k) {
        const double over_odd = prime_zeta_from(static_cast<double>(k), log_zeta_odd).value_or(0.0);
        total += coefficients[k] * over_odd;
    }
    return std::exp(total);
}

auto artin_constant() -> double {
    // log A = sum_p log(1 - 1/(p(p-1))). With u = 1/p, 1/(p(p-1)) = u^2/(1 - u) = sum_{k>=2} u^k.
    constexpr std::size_t kTerms = 160;
    std::vector<double> series(kTerms);
    for (std::size_t k = 2; k < kTerms; ++k) {
        series[k] = 1.0;
    }
    const std::vector<double> coefficients = log_one_minus(series);
    double total = 0.0;
    for (std::size_t k = 2; k < kTerms; ++k) {
        total += coefficients[k] * prime_zeta(static_cast<double>(k)).value_or(0.0);
    }
    return std::exp(total);
}

auto landau_ramanujan_constant() -> double {
    // log K = -(1/2) log 2 + (1/2) sum_{j>=1} (1/j) sum_{p=3 mod 4} p^(-2j).
    double sum = 0.0;
    for (int j = 1; j <= 2000; ++j) {
        const double residue = prime_zeta_residue(2.0 * static_cast<double>(j), 3).value_or(0.0);
        sum += residue / static_cast<double>(j);
        if (residue < 1e-20) {
            break;
        }
    }
    return std::exp(-0.5 * std::log(2.0) + 0.5 * sum);
}

}  // namespace nimblecas
