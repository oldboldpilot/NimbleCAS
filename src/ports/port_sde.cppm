// Thin DI port interface for NimbleCAS Stochastic Differential Equations (SDE).
// @author Olumuyiwa Oluwasanmi
//
// Consumers depend only on nimblecas.port.sde (which imports only std,
// nimblecas.core, and nimblecas.plugin), never on nimblecas.sde. Concrete
// implementations are loaded dynamically at runtime as SHARED plugins.

export module nimblecas.port.sde;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kSdePluginKey = "nimblecas.service.sde";

struct SdeSimSummary {
    double mean_terminal{0.0};
    double variance_terminal{0.0};
    std::size_t paths_completed{0};
    std::vector<double> terminal_samples;
};

class ISdePlugin : public nimblecas::IPlugin {
public:
    ~ISdePlugin() override = default;

    [[nodiscard]] virtual auto supported_schemes() const -> std::vector<std::string> = 0;

    [[nodiscard]] virtual auto simulate_gbm_terminal(
        double x0,
        double mu,
        double sigma,
        double t_end,
        std::size_t steps,
        std::size_t paths,
        std::uint64_t seed) const -> Result<SdeSimSummary> = 0;

    [[nodiscard]] virtual auto simulate_ou_terminal(
        double x0,
        double theta,
        double mu,
        double sigma,
        double t_end,
        std::size_t steps,
        std::size_t paths,
        std::uint64_t seed) const -> Result<SdeSimSummary> = 0;
};

}  // namespace nimblecas::ports
