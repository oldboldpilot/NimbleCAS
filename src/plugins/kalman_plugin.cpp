// Dynamically loaded DI plugin implementing nimblecas.port.kalman via nimblecas.kalman.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.kalman;
import nimblecas.kalman;

namespace {

class KalmanPlugin final : public nimblecas::ports::IKalmanPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kKalmanPluginKey),
            .version = "1.0.0",
            .capabilities = {"kalman", "ekf", "ukf"},
        };
    }

    [[nodiscard]] auto scalar_predict_update(
        double x0, double p0, double F, double Q, double H, double R, double z) const
        -> nimblecas::Result<std::pair<double, double>> override {
        nimblecas::kalman::KalmanState s{.x = {x0}, .P = {p0}, .dim = 1};
        const std::vector<double> Fv{F}, Qv{Q}, Hv{H}, Rv{R}, zv{z};
        auto pred = nimblecas::kalman::kalman_predict(s, Fv, Qv);
        if (!pred) return std::unexpected(pred.error());
        auto upd = nimblecas::kalman::kalman_update(*pred, zv, Hv, Rv);
        if (!upd) return std::unexpected(upd.error());
        return std::pair<double, double>{upd->state.x[0], upd->state.P[0]};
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
        std::string(nimblecas::ports::kKalmanPluginKey),
        std::make_shared<KalmanPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
