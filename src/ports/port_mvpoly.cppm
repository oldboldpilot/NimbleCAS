// Thin DI port interface for NimbleCAS multivariate polynomials & mvgcd.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.port.mvpoly;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kMvPolyPluginKey = "nimblecas.service.mvpoly";

class IMvPolyPlugin : public nimblecas::IPlugin {
public:
    ~IMvPolyPlugin() override = default;

    // Evaluate (x + y)^2 at integer (x, y) via MvPoly.
    [[nodiscard]] virtual auto eval_binomial_square(std::int64_t x, std::int64_t y) const
        -> Result<std::int64_t> = 0;
};

}  // namespace nimblecas::ports
