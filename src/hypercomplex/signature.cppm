// The signature of a Clifford algebra.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.hypercomplex.signature;

import std;

export namespace nimblecas {

struct Signature {
    std::size_t p{};
    std::size_t q{};
    std::size_t r{};
    [[nodiscard]] auto operator==(const Signature&) const -> bool = default;
};

}  // namespace nimblecas
