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

}  // namespace

extern "C" {
#if defined(_WIN32)
__declspec(dllexport)
#else
__attribute__((visibility("default")))
#endif
int nimblecas_register_plugin(nimblecas::PluginRegistry* registry) {
    if (!registry) return 1;
    auto rc = registry->register_instance("sample.math", std::make_shared<SampleMathPlugin>());
    return rc.has_value() ? 0 : 2;
}
}
