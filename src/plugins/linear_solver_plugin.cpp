// The implementation of nimblecas.port.linear_solver by nimblecas.dense_solvers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.linear_solver;
import nimblecas.dense_solvers;

namespace {

using nimblecas::ports::ILinearSolver;

class DenseElimination final : public ILinearSolver {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return {.name = std::string(kKey), .version = "1.0.0", .capabilities = {"dense"}};
    }
    [[nodiscard]] auto solve(std::span<const double> a, std::span<const double> b) const
        -> nimblecas::Result<nimblecas::ports::LinearSolution> override {
        return nimblecas::solve_by_elimination(a, b);
    }
};

const nimblecas::PluginRegistration registration{std::string(ILinearSolver::kKey), std::in_place_type<DenseElimination>};

}  // namespace
