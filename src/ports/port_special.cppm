// Thin DI port interface for NimbleCAS special-function evaluation.
// @author Olumuyiwa Oluwasanmi
//
// Consumers depend only on nimblecas.port.special (which imports only std,
// nimblecas.core, and nimblecas.plugin), never on nimblecas.special. Concrete
// implementations are loaded dynamically at runtime as SHARED plugins.

export module nimblecas.port.special;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kSpecialPluginKey = "nimblecas.service.special";

class ISpecialEvalPlugin : public nimblecas::IPlugin {
public:
    ~ISpecialEvalPlugin() override = default;

    [[nodiscard]] virtual auto supports(std::string_view fn_name) const -> bool = 0;

    [[nodiscard]] virtual auto eval_unary(std::string_view fn_name, double x) const
        -> Result<double> = 0;

    [[nodiscard]] virtual auto eval_binary(std::string_view fn_name, double p, double x) const
        -> Result<double> = 0;

    [[nodiscard]] virtual auto eval_lambert_w(int branch, double z) const -> Result<double> = 0;
    [[nodiscard]] virtual auto eval_dawson(double x) const -> Result<double> = 0;
    [[nodiscard]] virtual auto eval_erfi(double x) const -> Result<double> = 0;
    [[nodiscard]] virtual auto eval_dilog(double x) const -> Result<double> = 0;
};

}  // namespace nimblecas::ports
