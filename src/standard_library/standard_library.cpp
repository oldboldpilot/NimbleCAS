// The library itself.
// @author Olumuyiwa Oluwasanmi

module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.standard_library.figures;

namespace nimblecas {

auto standard_library() -> const Library& {
    static const Library library = [] {
        Library out;
        bind_all(out);
        bind_overlay(out);
        bind_animate(out);
        return out;
    }();
    return library;
}

}  // namespace nimblecas
