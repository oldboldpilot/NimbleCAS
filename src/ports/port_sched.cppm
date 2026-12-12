// Thin DI port interface for NimbleCAS dynamic heterogeneous task scheduling.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.port.sched;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kSchedPluginKey = "nimblecas.service.sched";

class ISchedulerPlugin : public nimblecas::IPlugin {
public:
    ~ISchedulerPlugin() override = default;

    // 0 = CPU, 1 = GPU, 2 = Remote (SMT-proved selector).
    [[nodiscard]] virtual auto select_device(std::int64_t cpu_finish,
                                             std::int64_t gpu_finish,
                                             std::int64_t remote_finish) const
        -> Result<std::uint8_t> = 0;
};

}  // namespace nimblecas::ports
