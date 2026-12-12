// Dynamically loaded DI plugin implementing nimblecas.port.sched via nimblecas.taskdag_sched.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.sched;
import nimblecas.taskdag_sched;

namespace {

class SchedulerPlugin final : public nimblecas::ports::ISchedulerPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kSchedPluginKey),
            .version = "1.0.0",
            .capabilities = {"select_hetero_device", "schedule_heterogeneous", "lpt"},
        };
    }

    [[nodiscard]] auto select_device(std::int64_t cpu_finish,
                                     std::int64_t gpu_finish,
                                     std::int64_t remote_finish) const
        -> nimblecas::Result<std::uint8_t> override {
        return static_cast<std::uint8_t>(
            nimblecas::select_hetero_device(cpu_finish, gpu_finish, remote_finish));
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
        std::string(nimblecas::ports::kSchedPluginKey),
        std::make_shared<SchedulerPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
