// Tests for nimblecas.port.linear_solver and for service<Port>() of nimblecas.plugin: who solves, and what happens when nobody
// can. A program of its own, because the registry belongs to the process.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.linear_solver;
import nimblecas.nlsolve;
import nimblecas.portfolio;
import nimblecas.testing;

using namespace nimblecas;
using ports::ILinearSolver;
using ports::LinearSolution;
using testing::TestContext;
using testing::TestSuite;

namespace {

// Passes every system on to another solver, and counts them.
class Counting final : public ILinearSolver {
public:
    explicit Counting(std::shared_ptr<ILinearSolver> inner) : inner_(std::move(inner)) {}
    [[nodiscard]] auto info() const -> PluginInfo override { return {.name = "counting", .capabilities = {}}; }
    [[nodiscard]] auto solve(std::span<const double> a, std::span<const double> b) const -> Result<LinearSolution> override {
        ++calls_;
        return inner_->solve(a, b);
    }
    [[nodiscard]] auto calls() const -> int { return calls_; }

private:
    std::shared_ptr<ILinearSolver> inner_;
    mutable std::atomic<int> calls_ = 0;
};

// A port that nobody implements, and one that this program implements itself.
class IUnknown : public IPlugin {
public:
    static constexpr std::string_view kKey = "test.unknown";
    static constexpr std::string_view kLibrary = "no_such_library";
};
class IOwn : public IPlugin {
public:
    static constexpr std::string_view kKey = "test.own";
    static constexpr std::string_view kLibrary = "no_such_library";
};
class Own final : public IOwn {
public:
    [[nodiscard]] auto info() const -> PluginInfo override { return {.name = "own", .capabilities = {}}; }
};
const PluginRegistration registration{std::string(IOwn::kKey), std::in_place_type<Own>};

// x^2 + y = 3 and x + y^2 = 5: x = 1, y = 2.
auto newton() -> Result<nlsolve::SolveResult> {
    const auto residual = [](std::span<const double> v) {
        return std::vector{v.front() * v.front() + v.back() - 3.0, v.front() + v.back() * v.back() - 5.0};
    };
    return nlsolve::newton(residual, std::vector{1.5, 1.5});
}
auto solved(const nlsolve::SolveResult& r) -> bool {
    return r.converged && std::abs(r.x.front() - 1.0) + std::abs(r.x.back() - 2.0) < 1e-8;
}

auto on_demand(TestContext& t) -> void {
    t.expect(!global_plugin_registry().contains(ILinearSolver::kKey), "nothing is loaded before it is asked for");
    // 2 x = 4, from many threads that all ask first.
    std::atomic<int> right = 0;
    {
        std::vector<std::jthread> threads;
        for (int i = 0; i < 16; ++i) {
            threads.emplace_back([&right] {
                right += service<ILinearSolver>()
                             .and_then([](const std::shared_ptr<ILinearSolver>& s) { return s->solve(std::vector{2.0}, std::vector{4.0}); })
                             .transform([](const LinearSolution& s) { return s.x == std::vector{2.0} ? 1 : 0; })
                             .value_or(0);
            });
        }
    }
    t.expect_eq(right.load(), 16, "every thread has a solver");
    t.expect_that(newton(), solved, "nlsolve finds it");
}

auto replaced(TestContext& t) -> void {
    const auto use = [&](const std::shared_ptr<ILinearSolver>& inner) {
        const auto counting = std::make_shared<Counting>(inner);
        const std::string key{ILinearSolver::kKey};
        t.expect(global_plugin_registry().register_instance(key, counting).has_value(), "registered");
        t.expect_that(newton(), solved, "newton with it");
        const int steps = counting->calls();
        t.expect(steps > 2, "every Newton step asked the registered solver");
        const std::vector<std::vector<double>> a{{2.0, 0.0}, {0.0, 4.0}};
        t.expect(portfolio::lu_solve_ridge(a, std::vector{2.0, 4.0}, 0.0) == std::vector{1.0, 1.0}, "portfolio");
        t.expect_eq(counting->calls(), steps + 1, "and so did portfolio");
        global_plugin_registry().unregister(key);
        t.expect_that(newton(), solved, "the one of the library again");
        t.expect_eq(counting->calls(), steps + 1, "not the one that is gone");
    };
    t.with(service<ILinearSolver>(), "the solver of the library", use);
}

auto absent(TestContext& t) -> void {
    t.expect_error(service<IUnknown>(), MathError::not_implemented, "nobody implements this");
    t.expect_error(provide_service("test.unknown", ILinearSolver::kLibrary), MathError::not_implemented, "a library without this service");
    t.expect(service<IOwn>().has_value(), "a registration in the program itself");
    // The error of a solver that cannot be made comes out; it must not read as a singular matrix.
    const std::string key{ILinearSolver::kKey};
    const auto broken = [] { return make_error<std::shared_ptr<IPlugin>>(MathError::gpu_error); };
    t.expect(global_plugin_registry().register_factory(key, broken).has_value(), "registered");
    t.expect_error(newton(), MathError::gpu_error, "newton does not hide it");
    global_plugin_registry().unregister(key);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.port.linear_solver")
        .test("on_demand", on_demand)
        .test("replaced", replaced)
        .test("absent", absent)
        .run();
}
