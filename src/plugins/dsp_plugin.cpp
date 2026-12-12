// Dynamically loaded DI plugin implementing nimblecas.port.dsp via nimblecas.dsp.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.dsp;
import nimblecas.dsp;

namespace {

class DspPlugin final : public nimblecas::ports::IDspPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = std::string(nimblecas::ports::kDspPluginKey),
            .version = "1.0.0",
            .capabilities = {"fir_lowpass", "fir_filter", "butterworth_lowpass", "freqz_sos"},
        };
    }

    [[nodiscard]] auto design_fir_lowpass(std::size_t num_taps, double cutoff_norm) const
        -> nimblecas::Result<std::vector<double>> override {
        return nimblecas::dsp::fir_lowpass(num_taps, cutoff_norm);
    }

    [[nodiscard]] auto filter_fir(std::span<const double> taps,
                                    std::span<const double> signal) const
        -> nimblecas::Result<std::vector<double>> override {
        return nimblecas::dsp::fir_filter(taps, signal);
    }

    [[nodiscard]] auto butterworth_dc_nyquist_mag(std::size_t order,
                                                  double cutoff_norm) const
        -> nimblecas::Result<std::pair<double, double>> override {
        auto sos = nimblecas::dsp::butterworth_lowpass(order, cutoff_norm);
        if (!sos) return std::unexpected(sos.error());
        const std::vector<double> omegas{0.0, std::numbers::pi * 0.99};
        auto h = nimblecas::dsp::freqz_sos(*sos, omegas);
        if (!h) return std::unexpected(h.error());
        return std::pair<double, double>{std::abs((*h)[0]), std::abs((*h)[1])};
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
        std::string(nimblecas::ports::kDspPluginKey),
        std::make_shared<DspPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
