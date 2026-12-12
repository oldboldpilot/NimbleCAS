// Thin DI port interface for NimbleCAS DSP filter design & filtering.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.port.dsp;

import std;
import nimblecas.core;
import nimblecas.plugin;

export namespace nimblecas::ports {

inline constexpr std::string_view kDspPluginKey = "nimblecas.service.dsp";

class IDspPlugin : public nimblecas::IPlugin {
public:
    ~IDspPlugin() override = default;

    [[nodiscard]] virtual auto design_fir_lowpass(std::size_t num_taps, double cutoff_norm) const
        -> Result<std::vector<double>> = 0;

    [[nodiscard]] virtual auto filter_fir(std::span<const double> taps,
                                            std::span<const double> signal) const
        -> Result<std::vector<double>> = 0;

    [[nodiscard]] virtual auto butterworth_dc_nyquist_mag(std::size_t order,
                                                          double cutoff_norm) const
        -> Result<std::pair<double, double>> = 0;
};

}  // namespace nimblecas::ports
