// Tests for nimblecas.matsubara_sums. References: Mahan, Many-Particle Physics (3rd ed.), section 3.5, for tanh and coth and the product of two functions; the definition, by
// nimblecas.spectral_green, whose values were checked against mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.matsubara_sums;
import nimblecas.spectral_green;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using enum Statistics;
constexpr auto kDomain = std::unexpected(MathError::domain_error);

const std::unordered_map<std::string, double> kNumbers{{"a", 0.7}, {"b", -0.4}, {"T", 0.6}, {"tau", 0.9}, {"E", 1.3}};
auto near(const Result<Expr>& got, double want, double error = 1e-13) -> bool {
    return got.and_then([](const Expr& e) { return eval_double(e, kNumbers); }).transform([&](double v) { return std::abs(v - want) <= error * (1 + std::abs(want)); }) == true;
}
auto name(std::string text) -> Expr { return Expr::symbol(std::move(text)); }

auto known(TestContext& t) -> void {
    const Expr e = name("E");
    const Expr one = Expr::integer(1);
    const Expr two = Expr::integer(2);
    // 1 / (w_n^2 + E^2) has poles at +-E: tanh(E / 2 T) / (2 E), and coth.
    const std::vector<SymbolicPole> pair{{.energy = e, .weight = -(one / (two * e))}, {.energy = -e, .weight = one / (two * e)}};
    t.expect(near(matsubara_sum_exact(pair, fermi, name("T")), std::tanh(1.3 / 1.2) / 2.6) && near(matsubara_sum_exact(pair, bose, name("T")), 1 / std::tanh(1.3 / 1.2) / 2.6), "tanh and coth");
    // 1 / ((i w - a) (i w - b)): (f(a) - f(b)) / (a - b).
    const Expr d = one / (name("a") - name("b"));
    const std::vector<SymbolicPole> bubble{{.energy = name("a"), .weight = d}, {.energy = name("b"), .weight = -d}};
    const auto f = [](double x) { return 1 / (std::exp(x / 0.6) + 1); };
    t.expect(near(matsubara_sum_exact(bubble, fermi, name("T")), (f(0.7) - f(-0.4)) / 1.1), "a bubble");
    // 1 / (i w - a)^2: the slope of f.
    t.expect(near(matsubara_sum_exact(std::vector<SymbolicPole>{{.energy = name("a"), .order = 2}}, fermi, name("T")), -f(0.7) * (1 - f(0.7)) / 0.6), "a double pole");
    t.expect(matsubara_sum_exact({}, fermi, name("T")) == Expr::integer(0) && matsubara_sum_exact(pair, fermi, Expr::integer(0)) == kDomain && matsubara_sum_exact(std::vector<SymbolicPole>{{.energy = e, .order = 0}}, fermi, name("T")) == kDomain, "edges");
}

auto against_numbers(TestContext& t) -> void {
    // Energies that are no plain symbol, for all orders up to 5.
    for (const int order : std::views::iota(1, 6)) {
        for (const Statistics kind : {fermi, bose}) {
            const std::vector<SymbolicPole> exact{{.energy = Expr::integer(2) * name("a") - name("b") * name("b"), .weight = name("b"), .order = order}};
            const std::array poles{GreenPole{.energy = 1.24, .weight = -0.4, .order = order}};
            t.with(matsubara_sum(poles, kind, 0.6), "a sum", [&](std::complex<double> sum) { t.expect(near(matsubara_sum_exact(exact, kind, name("T")), sum.real(), 1e-12), std::format("order {}", order)); });
            t.with(matsubara_time(poles, kind, 0.6, 0.9), "a time", [&](std::complex<double> time) { t.expect(near(matsubara_time_exact(exact, kind, name("T"), name("tau")), time.real(), 1e-12), std::format("order {} in time", order)); });
        }
    }
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.matsubara_sums").test("known", known).test("against numbers", against_numbers).run(); }
