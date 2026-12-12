// Dynamically loaded DI plugin implementing nimblecas.port.mvpoly via nimblecas.mvpoly.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.mvpoly;
import nimblecas.bigrational;
import nimblecas.mvpoly;

namespace {

class MvPolyPlugin final : public nimblecas::ports::IMvPolyPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kMvPolyPluginKey),
            .version = "1.0.0",
            .capabilities = {"mvpoly", "exact_divide", "mvgcd"},
        };
    }

    [[nodiscard]] auto eval_binomial_square(std::int64_t x_val, std::int64_t y_val) const
        -> nimblecas::Result<std::int64_t> override {
        auto x = nimblecas::MvPoly::variable("x");
        auto y = nimblecas::MvPoly::variable("y");
        auto poly = (x + y).pow(2);
        auto res = poly.evaluate({
            {"x", nimblecas::BigRational::from_int(x_val)},
            {"y", nimblecas::BigRational::from_int(y_val)},
        });
        if (!res) return std::unexpected(res.error());
        const std::string s = res->numerator().to_string();
        std::int64_t val = 0;
        const auto [ptr, ec] = std::from_chars(s.data(), s.data() + s.size(), val);
        if (ec != std::errc{} || ptr != s.data() + s.size()) {
            return std::unexpected(nimblecas::MathError::overflow);
        }
        return val;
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
        std::string(nimblecas::ports::kMvPolyPluginKey),
        std::make_shared<MvPolyPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
