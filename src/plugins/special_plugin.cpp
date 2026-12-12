// Dynamically loaded DI plugin implementing nimblecas.port.special via nimblecas.special.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.special;
import nimblecas.special;

namespace {

class SpecialEvalPlugin final : public nimblecas::ports::ISpecialEvalPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kSpecialPluginKey),
            .version = "1.0.0",
            .capabilities = {"lambert_w", "dawson", "erfi", "dilog", "digamma", "riemann_zeta",
                             "airy_ai", "bessel_j", "agm"},
        };
    }

    [[nodiscard]] auto supports(std::string_view fn_name) const -> bool override {
        return fn_name == "dawson" || fn_name == "erfi" || fn_name == "dilog" ||
               fn_name == "digamma" || fn_name == "riemann_zeta" || fn_name == "airy_ai" ||
               fn_name == "lambert_w" || fn_name == "bessel_j" || fn_name == "agm";
    }

    [[nodiscard]] auto eval_unary(std::string_view fn_name, double x) const
        -> nimblecas::Result<double> override {
        if (fn_name == "dawson") return nimblecas::dawson(x);
        if (fn_name == "erfi") return nimblecas::erfi(x);
        if (fn_name == "dilog") return nimblecas::dilog(x);
        if (fn_name == "digamma") return nimblecas::digamma(x);
        if (fn_name == "riemann_zeta") return nimblecas::riemann_zeta(x);
        if (fn_name == "airy_ai") return nimblecas::airy_ai(x);
        if (fn_name == "lambert_w") return eval_lambert_w(0, x);
        return std::unexpected(nimblecas::MathError::not_implemented);
    }

    [[nodiscard]] auto eval_binary(std::string_view fn_name, double p, double x) const
        -> nimblecas::Result<double> override {
        if (fn_name == "bessel_j") return nimblecas::bessel_j(p, x);
        if (fn_name == "agm") return nimblecas::agm(p, x);
        if (fn_name == "lambert_w") {
            return eval_lambert_w(static_cast<int>(p), x);
        }
        return std::unexpected(nimblecas::MathError::not_implemented);
    }

    [[nodiscard]] auto eval_lambert_w(int branch, double z) const
        -> nimblecas::Result<double> override {
        auto res = nimblecas::lambert_w(
            static_cast<std::int64_t>(branch), std::complex<double>{z, 0.0});
        if (!res) return std::unexpected(res.error());
        if (std::abs(res->imag()) > 1e-12) {
            return std::unexpected(nimblecas::MathError::domain_error);
        }
        return res->real();
    }

    [[nodiscard]] auto eval_dawson(double x) const -> nimblecas::Result<double> override {
        return nimblecas::dawson(x);
    }

    [[nodiscard]] auto eval_erfi(double x) const -> nimblecas::Result<double> override {
        return nimblecas::erfi(x);
    }

    [[nodiscard]] auto eval_dilog(double x) const -> nimblecas::Result<double> override {
        return nimblecas::dilog(x);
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
        std::string(nimblecas::ports::kSpecialPluginKey),
        std::make_shared<SpecialEvalPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
