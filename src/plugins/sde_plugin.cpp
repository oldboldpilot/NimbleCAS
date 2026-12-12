// Dynamically loaded DI plugin implementing nimblecas.port.sde via nimblecas.sde.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.sde;
import nimblecas.sde;

namespace {

class SdePlugin final : public nimblecas::ports::ISdePlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kSdePluginKey),
            .version = "1.0.0",
            .capabilities = {"gbm", "ou", "euler_maruyama", "milstein"},
        };
    }

    [[nodiscard]] auto supported_schemes() const -> std::vector<std::string> override {
        return {"euler_maruyama", "milstein", "heun", "weak_platen_rk2"};
    }

    [[nodiscard]] auto simulate_gbm_terminal(
        double x0,
        double mu,
        double sigma,
        double t_end,
        std::size_t steps,
        std::size_t paths,
        std::uint64_t seed) const -> nimblecas::Result<nimblecas::ports::SdeSimSummary> override {
        auto a = [mu](double x) { return mu * x; };
        auto b = [sigma](double x) { return sigma * x; };
        auto b_prime = [sigma](double) { return sigma; };

        auto samples = nimblecas::simulate_terminal(
            a, b, b_prime, x0, t_end,
            static_cast<std::uint64_t>(steps),
            static_cast<std::uint64_t>(paths),
            seed, /*use_milstein=*/true);
        if (!samples) return std::unexpected(samples.error());

        auto moments = nimblecas::terminal_moments(
            a, b, b_prime, x0, t_end,
            static_cast<std::uint64_t>(steps),
            static_cast<std::uint64_t>(paths),
            seed, /*use_milstein=*/true);
        if (!moments) return std::unexpected(moments.error());

        return nimblecas::ports::SdeSimSummary{
            .mean_terminal = moments->first,
            .variance_terminal = moments->second,
            .paths_completed = samples->size(),
            .terminal_samples = std::move(*samples),
        };
    }

    [[nodiscard]] auto simulate_ou_terminal(
        double x0,
        double theta,
        double mu,
        double sigma,
        double t_end,
        std::size_t steps,
        std::size_t paths,
        std::uint64_t seed) const -> nimblecas::Result<nimblecas::ports::SdeSimSummary> override {
        auto a = [theta, mu](double x) { return theta * (mu - x); };
        auto b = [sigma](double) { return sigma; };

        auto samples = nimblecas::simulate_terminal(
            a, b, {}, x0, t_end,
            static_cast<std::uint64_t>(steps),
            static_cast<std::uint64_t>(paths),
            seed, /*use_milstein=*/false);
        if (!samples) return std::unexpected(samples.error());

        auto moments = nimblecas::terminal_moments(
            a, b, {}, x0, t_end,
            static_cast<std::uint64_t>(steps),
            static_cast<std::uint64_t>(paths),
            seed, /*use_milstein=*/false);
        if (!moments) return std::unexpected(moments.error());

        return nimblecas::ports::SdeSimSummary{
            .mean_terminal = moments->first,
            .variance_terminal = moments->second,
            .paths_completed = samples->size(),
            .terminal_samples = std::move(*samples),
        };
    }
};

}  // namespace

extern "C" {
#if defined(_WIN32)
__declspec(dllexport)
#else
__attribute__((visibility("default")))
#endif
int nimblecas_register_plugin(nimblecas::PluginRegistry* registry) {
    if (!registry) return 1;
    auto rc = registry->register_instance(
        std::string(nimblecas::ports::kSdePluginKey),
        std::make_shared<SdePlugin>());
    return rc.has_value() ? 0 : 2;
}
}
