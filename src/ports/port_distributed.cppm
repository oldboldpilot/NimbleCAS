// Thin DI port interface for NimbleCAS distributed task execution (e.g. SGEE).
// @author Olumuyiwa Oluwasanmi
//
// Consumers depend only on nimblecas.port.distributed (which imports only std,
// nimblecas.core, and nimblecas.plugin), never on nimblecas.taskdag_sgee or
// external distributed runtime modules.

export module nimblecas.port.distributed;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kDistributedPluginKey = "nimblecas.service.distributed";

struct DistributedTaskSpec {
    std::string id;
    std::string kind;
    std::string payload;
    std::vector<std::string> dependencies;
};

struct DistributedTaskOutput {
    std::string id;
    bool succeeded{false};
    std::string result_payload;
    std::string error_message;
};

class IDistributedExecutorPlugin : public nimblecas::IPlugin {
public:
    ~IDistributedExecutorPlugin() override = default;

    [[nodiscard]] virtual auto backend_name() const -> std::string_view = 0;
    [[nodiscard]] virtual auto is_available() const -> bool = 0;

    [[nodiscard]] virtual auto submit_batch(
        const std::vector<DistributedTaskSpec>& tasks) const
        -> Result<std::vector<DistributedTaskOutput>> = 0;
};

}  // namespace nimblecas::ports
