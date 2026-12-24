// NimbleCAS exact sums over the frequencies of Matsubara.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matsubara_sums;

import std;
import nimblecas.core;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.railway;
import nimblecas.simplify;
import nimblecas.spectral_green;
import nimblecas.symbolic;

namespace nimblecas::green {
namespace {

// A name that no expression of a caller has.
constexpr std::string_view kPole = "pole_of_matsubara";

// The sum over the poles of weight d^(order - 1) f / d pole^(order - 1) / (order - 1)! for the value f of a simple pole.
auto over_poles(std::span<const SymbolicPole> poles, const Expr& temperature, const Expr& simple) -> Result<Expr> {
    const bool good = !temperature.is_equivalent_to(Expr::integer(0)) && std::ranges::all_of(poles, [](const SymbolicPole& p) { return p.order >= 1 && p.order <= 12; });
    if (!good) {
        return std::unexpected(MathError::domain_error);
    }
    return try_transform(poles, [&](const SymbolicPole& p) {
               std::int64_t factorial = 1;
               return try_fold(std::views::iota(1, p.order), simple, [&](const Expr& f, int k) {
                          factorial *= k;
                          return differentiate(f, kPole).and_then(simplify);
                      })
                   .transform([&](const Expr& f) { return p.weight * substitute(f, Expr::symbol(std::string{kPole}), p.energy) / Expr::integer(factorial); });
           })
        .and_then([](std::vector<Expr> terms) {
            terms.push_back(Expr::integer(0));
            return simplify(Expr::sum(std::move(terms)));
        });
}
auto exponential(const Expr& u) -> Expr { return Expr::apply("exp", {u}); }
auto sign_of(Statistics kind) -> Expr { return Expr::integer(kind == Statistics::fermi ? 1 : -1); }

}  // namespace

auto matsubara_sum_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature) -> Result<Expr> {
    const Expr p = Expr::symbol(std::string{kPole});
    return over_poles(poles, temperature, sign_of(kind) / (exponential(p / temperature) + sign_of(kind)));
}
auto matsubara_time_exact(std::span<const SymbolicPole> poles, Statistics kind, const Expr& temperature, const Expr& tau) -> Result<Expr> {
    const Expr p = Expr::symbol(std::string{kPole});
    return over_poles(poles, temperature, -(exponential(-(p * tau)) / (Expr::integer(1) + sign_of(kind) * exponential(-(p / temperature)))));
}

}  // namespace nimblecas::green
