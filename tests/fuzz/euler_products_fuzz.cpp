// Fuzz tests for nimblecas.euler_products (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The prime zeta functions are pinned by their direct sums over the primes; the residues add up to the whole.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.euler_products;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto primes_below(int limit) -> std::vector<int> {
    std::vector<bool> composite(static_cast<std::size_t>(limit), false);
    std::vector<int> out;
    for (int n = 2; n < limit; ++n) {
        if (!composite[static_cast<std::size_t>(n)]) {
            out.push_back(n);
            for (long long m = 1LL * n * n; m < limit; m += n) {
                composite[static_cast<std::size_t>(m)] = true;
            }
        }
    }
    return out;
}

auto sums(double s) -> fuzz::Verdict {
    const auto p = prime_zeta(s);
    if (!p) {
        return holds(!(std::isfinite(s) && s > 1.0), "defined only for s > 1");
    }
    static const std::vector<int> primes = primes_below(2'000'000);
    double direct = 0.0;
    double chi = 0.0;
    double three = 0.0;
    for (const int prime : primes) {
        const double term = std::pow(static_cast<double>(prime), -s);
        direct += term;
        if (prime % 2 == 1) {
            const double sign = prime % 4 == 1 ? 1.0 : -1.0;
            chi += sign * term;
            if (prime % 4 == 3) {
                three += term;
            }
        }
    }
    // The tail beyond the sieve is of order x^(1 - s) / ((s - 1) log x); allow for it.
    const double x = 2'000'000.0;
    const double tail = std::pow(x, 1.0 - s) / ((s - 1.0) * std::log(x)) + 1e-12;
    if (std::abs(*p - direct) > tail) {
        return "prime_zeta against its sum";
    }
    if (prime_zeta_mod4(s).transform([&](double v) { return std::abs(v - chi) < tail; }) != true) {
        return "prime_zeta_mod4 against its sum";
    }
    if (prime_zeta_residue(s, 3).transform([&](double v) { return std::abs(v - three) < tail; }) != true) {
        return "the residue 3 against its sum";
    }
    // The two residues and the prime 2 make the whole.
    const auto whole = zip_results(prime_zeta_residue(s, 1), prime_zeta_residue(s, 3)).transform([&](const auto& parts) { return std::get<0>(parts) + std::get<1>(parts) + std::pow(2.0, -s); });
    return holds(whole.transform([&](double v) { return std::abs(v - *p) < 1e-12; }).value_or(false), "the residues add up");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.euler_products", 40)
        .law("prime_zeta", sums, fuzz::reals(1.6, 12.0))
        .law("prime_zeta_mod4", sums, fuzz::reals(1.6, 12.0))
        .law("prime_zeta_residue", sums, fuzz::reals(1.6, 12.0))
        .excluded("mertens_constant", "a constant, in the known-answer test")
        .excluded("twin_prime_constant", "a constant, in the known-answer test")
        .excluded("artin_constant", "a constant, in the known-answer test")
        .excluded("landau_ramanujan_constant", "a constant, in the known-answer test")
        .run();
}
