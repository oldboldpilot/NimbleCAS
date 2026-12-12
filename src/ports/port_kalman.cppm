// Thin DI port interface for NimbleCAS Kalman / EKF / UKF estimation.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.port.kalman;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kKalmanPluginKey = "nimblecas.service.kalman";

class IKalmanPlugin : public nimblecas::IPlugin {
public:
    ~IKalmanPlugin() override = default;

    [[nodiscard]] virtual auto scalar_predict_update(
        double x0, double p0, double F, double Q, double H, double R, double z) const
        -> Result<std::pair<double, double>> = 0;
};

}  // namespace nimblecas::ports
