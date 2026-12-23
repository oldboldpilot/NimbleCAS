// Published test problems run through nimblecas.simulation: digits against the published
// reference solution, and time. Source of problems and reference values: Test Set for IVP
// Solvers, University of Bari, files src/problems/{hires,orego,vdpol,rober,transamp}.f at
// https://archimede.uniba.it/~testset/ .
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

using namespace nimblecas;
using namespace nimblecas::sim;

namespace {

auto num(double v) -> Expr { return Expr::real(v); }
auto y(int i) -> Expr { return Expr::symbol("y" + std::to_string(i)); }
auto sum(std::vector<Expr> terms) -> Expr { return Expr::sum(std::move(terms)); }
auto term(double c, const Expr& a) -> Expr { return num(c).mul(a); }
auto term(double c, const Expr& a, const Expr& b) -> Expr { return num(c).mul(a).mul(b); }

struct Problem {
    std::string name;
    Model model;
    double end = 0.0;
    std::vector<double> reference;
};

// y' = f(y) with the given start.
auto ode(std::string name, std::vector<Expr> f, const std::vector<double>& start, double end,
         std::vector<double> reference) -> Problem {
    Component c;
    c.name = "p";
    int i = 1;
    auto rate = f.begin();
    for (const double v : start) {
        c.variables.push_back("y" + std::to_string(i));
        c.equations.push_back(der(y(i)).add(num(-1).mul(*rate++)));
        c.initial.emplace_back("y" + std::to_string(i), v);
        ++i;
    }
    return {std::move(name), {.components = {c}, .connections = {}, .open = {}}, end,
            std::move(reference)};
}

auto hires() -> Problem {
    return ode("HIRES",
               {sum({term(-1.71, y(1)), term(0.43, y(2)), term(8.32, y(3)), num(0.0007)}),
                sum({term(1.71, y(1)), term(-8.75, y(2))}),
                sum({term(-10.03, y(3)), term(0.43, y(4)), term(0.035, y(5))}),
                sum({term(8.32, y(2)), term(1.71, y(3)), term(-1.12, y(4))}),
                sum({term(-1.745, y(5)), term(0.43, y(6)), term(0.43, y(7))}),
                sum({term(-280, y(6), y(8)), term(0.69, y(4)), term(1.71, y(5)),
                     term(-0.43, y(6)), term(0.69, y(7))}),
                sum({term(280, y(6), y(8)), term(-1.81, y(7))}),
                sum({term(-280, y(6), y(8)), term(1.81, y(7))})},
               {1, 0, 0, 0, 0, 0, 0, 0.0057}, 321.8122,
               {0.7371312573325668e-3, 0.1442485726316185e-3, 0.5888729740967575e-4,
                0.1175651343283149e-2, 0.2386356198831331e-2, 0.6238968252742796e-2,
                0.2849998395185769e-2, 0.2850001604814231e-2});
}

auto orego() -> Problem {
    return ode("OREGO",
               {num(77.27).mul(sum({y(2), y(1), term(-8.375e-6, y(1), y(1)),
                                    term(-1, y(1), y(2))})),
                term(1 / 77.27, sum({y(3), term(-1, y(2)), term(-1, y(1), y(2))})),
                term(0.161, sum({y(1), term(-1, y(3))}))},
               {1, 2, 3}, 360,
               {0.1000814870318523e1, 0.1228178521549917e4, 0.1320554942846706e3});
}

auto vdpol() -> Problem {
    return ode("VDPOL",
               {y(2), term(1e6, sum({y(2), term(-1, y(1).pow(Expr::integer(2)), y(2)),
                                     term(-1, y(1))}))},
               {2, 0}, 2, {0.1706167732170483e1, -0.8928097010247975});
}

auto rober() -> Problem {
    return ode("ROBER",
               {sum({term(-0.04, y(1)), term(1e4, y(2), y(3))}),
                sum({term(0.04, y(1)), term(-1e4, y(2), y(3)), term(-3e7, y(2), y(2))}),
                term(3e7, y(2), y(2))},
               {1, 0, 0}, 1e11,
               {0.2083340149701255e-7, 0.8333360770334713e-13, 0.9999999791665050});
}

// M y' = f with M of rank 5: written with the differences across the capacitors as variables
// (v1 = y2 - y1, v4 = y5 - y4, v7 = y8 - y7), and the sum of each singular pair of rows as an
// algebraic equation.
auto transamp() -> Problem {
    const double ub = 6;
    const double uf = 0.026;
    const double alpha = 0.99;
    const double beta = 1e-6;
    const double r0 = 1000;
    const double r = 9000;
    const double c1 = 1e-6;
    const double c2 = 2e-6;
    const double c3 = 3e-6;
    const double c4 = 4e-6;
    const double c5 = 5e-6;
    const auto input =
        term(0.1, Expr::apply("sin", {term(200 * std::numbers::pi, time_symbol())}));
    const auto transistor = [&](int base, int emitter) {
        return term(beta, Expr::apply("exp", {term(1 / uf, sum({y(base),
                                                                  term(-1, y(emitter))}))})
                              .add(num(-1)));
    };
    const Expr g1 = transistor(2, 3);
    const Expr g2 = transistor(5, 6);
    const std::vector<Expr> f{
        term(1 / r0, sum({y(1), term(-1, input)})),
        sum({term(1 / r, y(2)), term(1 / r, sum({y(2), num(-ub)})), term(1 - alpha, g1)}),
        sum({term(1 / r, y(3)), term(-1, g1)}),
        sum({term(1 / r, sum({y(4), num(-ub)})), term(alpha, g1)}),
        sum({term(1 / r, y(5)), term(1 / r, sum({y(5), num(-ub)})), term(1 - alpha, g2)}),
        sum({term(1 / r, y(6)), term(-1, g2)}),
        sum({term(1 / r, sum({y(7), num(-ub)})), term(alpha, g2)}),
        term(1 / r, y(8))};
    Component c;
    c.name = "p";
    for (int i = 1; i <= 8; ++i) {
        c.variables.push_back("y" + std::to_string(i));
    }
    c.variables.insert(c.variables.end(), {"v1", "v4", "v7"});
    const auto v = [](const std::string& n) { return Expr::symbol(n); };
    const auto minus = [](const Expr& a, const Expr& b) { return a.add(num(-1).mul(b)); };
    const auto row = [&](int i) { return f.at(static_cast<std::size_t>(i - 1)); };
    c.equations = {minus(v("v1"), minus(y(2), y(1))),
                   minus(v("v4"), minus(y(5), y(4))),
                   minus(v("v7"), minus(y(8), y(7))),
                   minus(term(c1, der(v("v1"))), row(1)),
                   row(1).add(row(2)),
                   minus(term(-c2, der(y(3))), row(3)),
                   minus(term(c3, der(v("v4"))), row(4)),
                   row(4).add(row(5)),
                   minus(term(-c4, der(y(6))), row(6)),
                   minus(term(c5, der(v("v7"))), row(7)),
                   row(7).add(row(8))};
    const double half = ub / 2;
    c.initial = {{"v1", half}, {"y3", half}, {"v4", half - ub}, {"y6", half}, {"v7", -ub}};
    c.guesses = {{"y1", 0}, {"y2", half}, {"y4", ub}, {"y5", half}, {"y7", ub}, {"y8", 0}};
    return {"Transistor amplifier",
            {.components = {c}, .connections = {}, .open = {}},
            0.2,
            {-0.5562145012262709e-2, 0.3006522471903042e1, 0.2849958788608128e1,
             0.2926422536206241e1, 0.2704617865010554e1, 0.2761837778393145e1,
             0.4770927631616772e1, 0.1236995868091548e1}};
}

}  // namespace

auto main() -> int {
    std::println("problem | tolerance (relative, absolute) | correct digits | seconds");
    int failed = 0;
    for (const Problem& p : {hires(), orego(), vdpol(), rober(), transamp()}) {
        for (const double tolerance : {1e-4, 1e-7, 1e-10}) {
            // Some solutions pass far below 1: the absolute tolerance is set under them.
            const double absolute = p.name == "ROBER" ? tolerance * 1e-8 : tolerance * 1e-4;
            const auto from = std::chrono::steady_clock::now();
            const auto run = simulate(p.model, p.end,
                                      {.relative = tolerance, .absolute = absolute, .samples = 2});
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count();
            if (!run) {
                std::println("{} | {:.0e}, {:.0e} | failed: {} | {:.3f}", p.name, tolerance,
                             absolute, run.error().message, seconds);
                ++failed;
                continue;
            }
            // The least number of correct digits of any component.
            double worst = 0.0;
            int i = 1;
            bool found = true;
            for (const double want : p.reference) {
                const auto got = series(*run, "p.y" + std::to_string(i++));
                found = found && got.has_value();
                if (got) {
                    worst = std::max(worst, std::abs(got->back() - want) / std::abs(want));
                }
            }
            std::println("{} | {:.0e}, {:.0e} | {:.1f} | {:.3f}", p.name, tolerance, absolute,
                         found ? -std::log10(std::max(worst, 1e-17)) : 0.0, seconds);
        }
    }
    return failed == 0 ? 0 : 1;
}
