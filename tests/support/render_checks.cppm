// Independent readers of the formats the renderers write, and golden-file comparison.
// @author Olumuyiwa Oluwasanmi
//
// Each checker returns nothing for a sound file and otherwise what is wrong with it. They share no
// code with the writers: the inflater, the CRC and the Adler sum here are written from RFC 1950,
// RFC 1951 and the PNG specification.

export module nimblecas.render_checks;

import std;

export namespace nimblecas::checks {

using Problem = std::optional<std::string>;

// Balanced tags, one root element, quoted attributes, escaped ampersands and angle brackets, and
// only characters that XML 1.0 allows.
[[nodiscard]] auto xml_problem(std::string_view text) -> Problem;
// Signature, chunk CRCs, a zlib stream of stored or fixed blocks with the right Adler sum, and as
// many bytes as the header's size needs.
[[nodiscard]] auto png_problem(std::string_view bytes) -> Problem;
// The cross-reference offsets point at their objects and each stream has its stated length.
[[nodiscard]] auto pdf_problem(std::string_view bytes) -> Problem;
// Braces and environments of TikZ source are balanced.
[[nodiscard]] auto tikz_problem(std::string_view text) -> Problem;
// The bytes of a zlib stream, or nothing when it is not one this reader can read.
[[nodiscard]] auto inflate(std::string_view stream) -> std::optional<std::string>;

// The pictures that an animated PNG shows one after the other, each complete: pixels as red, green, blue and alpha, row by row.
// Nothing for a file that is not sound, for a sequence number out of order, or a frame that leaves the page.
struct Shown {
    std::uint32_t width{0};
    std::uint32_t height{0};
    std::string pixels;
    double seconds{0.0};
};
struct Played {
    std::vector<Shown> frames;
    std::uint32_t rounds{0};  // 0: without end
};
[[nodiscard]] auto apng_frames(std::string_view bytes) -> std::optional<Played>;

// Compares with directory/name byte for byte. With NIMBLECAS_GOLDEN_UPDATE set, writes it.
[[nodiscard]] auto golden_problem(const std::string& directory, const std::string& name, std::string_view bytes)
    -> Problem;

}  // namespace nimblecas::checks
