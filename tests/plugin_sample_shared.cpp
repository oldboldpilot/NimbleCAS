// Sample dynamically loaded DI plugin shared library for plugin_tests.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;

namespace {

class SampleMathPlugin final : public nimblecas::IPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{
            .name = "sample.math",
            .version = "2.1.0",
            .capabilities = {"special", "sde"},
        };
    }
};

const nimblecas::PluginRegistration registration{"sample.math", std::in_place_type<SampleMathPlugin>};

}  // namespace
