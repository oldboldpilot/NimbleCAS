// Damaged payloads for the fuzz tests of the distributed modules (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_damage;

import std;
import nimblecas.core;
import nimblecas.taskdag;

export namespace nimblecas::fuzz {

// The payload with other bits in one of its 64-bit words, or cut off there when `bits` is 0.
[[nodiscard]] inline auto damaged(Payload bytes, std::int64_t place, std::int64_t bits) -> Payload {
    const std::size_t words = bytes.size() / 8;
    if (words == 0) {
        return bytes;
    }
    const auto start = static_cast<std::ptrdiff_t>(8 * (static_cast<std::size_t>(place) % words));
    if (bits == 0) {
        bytes.resize(static_cast<std::size_t>(start));
        return bytes;
    }
    // Not views::zip: clang 23 crashes on Windows when it compiles an importer of this function.
    const auto change = std::bit_cast<std::array<std::byte, 8>>(bits);
    std::ranges::transform(bytes | std::views::drop(start), change, bytes.begin() + start, [](std::byte a, std::byte b) { return a ^ b; });
    return bytes;
}

// Runs a graph and damages one of its results: place / 100 chooses the task, place % 100 the word.
class DamagingExecutor final : public Executor {
public:
    DamagingExecutor(std::int64_t place, std::int64_t bits) : place_(place), bits_(bits) {}
    [[nodiscard]] auto name() const noexcept -> std::string_view override { return "damaging"; }
    [[nodiscard]] auto run(const TaskGraph& g) -> Result<TaskRunResult> override {
        return serial_executor()->run(g).transform([&](TaskRunResult out) {
            if (!out.outputs.empty()) {
                Result<Payload>& one = out.outputs.at(static_cast<std::size_t>(place_ / 100) % out.outputs.size());
                one = std::move(one).transform([&](Payload p) { return damaged(std::move(p), place_ % 100, bits_); });
            }
            return out;
        });
    }

private:
    std::int64_t place_;
    std::int64_t bits_;
};

}  // namespace nimblecas::fuzz
