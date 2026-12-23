// Implementation of nimblecas.core.
// @author Olumuyiwa Oluwasanmi

module nimblecas.core;

import std;

namespace nimblecas {

// The MSVC headers deprecate getenv for the race named above.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
auto environment_variable(const std::string& name) -> std::optional<std::string> {
    if (!std::getenv(name.c_str())) {
        return std::nullopt;
    }
    return std::string{std::getenv(name.c_str())};
}
#pragma clang diagnostic pop

}  // namespace nimblecas
