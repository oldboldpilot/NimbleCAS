// What the fuzz tests of the modules that read arguments from text have in common.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.value_fuzz;

import std;
import nimblecas.fuzz;
import nimblecas.library;

export namespace nimblecas::value_fuzz {

// The value that the text of v stands for; nothing when it stands for none.
[[nodiscard]] auto read_again(const Value& v) -> Value;

// Any value: numbers, text, lists and records, nested. `words` are the names of members, and also stand as text and as they read.
[[nodiscard]] auto any_value(fuzz::Source& s, std::span<const std::string_view> words, int depth = 3) -> Value;

// Any value is refused or read as a T, and a T that was read is the same after it has been written as text and read again.
template <class T, class Same = std::equal_to<>>
[[nodiscard]] auto refused_or_read(std::uint64_t seed, std::span<const std::string_view> words, Same same = {}) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Value v = any_value(s, words);
    const auto read = Conversion<T>::from(v);
    if (!read) {
        return fuzz::pass();
    }
    const Value written = Conversion<T>::to(*read);
    const auto back = Conversion<T>::from(read_again(written));
    return back && std::invoke(same, *back, *read) ? fuzz::pass() : fuzz::Verdict{v.to_string() + " is read, and written as " + written.to_string()};
}

}  // namespace nimblecas::value_fuzz
