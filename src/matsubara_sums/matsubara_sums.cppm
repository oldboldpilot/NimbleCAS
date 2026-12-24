// NimbleCAS exact sums over the frequencies of Matsubara.
// @author Olumuyiwa Oluwasanmi
//
// With hbar = k_B = 1, i w_n = (2 n + 1) pi T i for fermions and 2 n pi T i for bosons, as in nimblecas.spectral_green, which has the same sums in numbers. The method: the residues
// of the summand times 1 / (exp(z / T) +- 1), so that T sum R(i w_n) is a sum over the poles of R. Sources: Mahan, Many-Particle Physics (3rd ed.), section 3.5;
// Fetter and Walecka, Quantum Theory of Many-Particle Systems, section 25.
//
// Parameters are generic: a pole at one of the frequencies is not found.
// Errors: domain_error for no temperature (0), or an order outside of 1 to 12.

export module nimblecas.matsubara_sums;

import std;
import nimblecas.core;
import nimblecas.spectral_green;
import nimblecas.symbolic;

export namespace nimblecas::green {

// weight / (z - energy)^order.
struct SymbolicPole {
    Expr energy;
    Expr weight = Expr::integer(1);
    int order = 1;
};
// T times the sum over all n of exp(i w_n 0+) R(i w_n), where R is the sum of the poles; the factor matters only when R falls like 1 / z. For fermions 1 / (z - e) gives
// 1 / (exp(e / T) + 1), and for bosons -1 / (exp(e / T) - 1).
[[nodiscard]] auto matsubara_sum_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature) -> Result<Expr>;
// T times the sum of exp(-i w_n tau) R(i w_n), for 0 < tau < 1 / T.
[[nodiscard]] auto matsubara_time_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature, const Expr& tau) -> Result<Expr>;

}  // namespace nimblecas::green
