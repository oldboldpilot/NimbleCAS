// Tests for nimblecas.graphics.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: advance widths from Adobe's Helvetica metrics; CRC and Adler
// values from the PNG specification and Python's zlib; clipped ends and coordinates by hand. The
// golden files were looked at as images and read with Pillow before they were committed.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::graphics;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::string g_golden =
    (std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden").string();

auto sample(Color background, Color ink) -> Scene {
    Scene scene{.width = 240, .height = 160, .background = background, .title = "shapes <&>", .elements = {}};
    const Color blue{0, 114, 178, 255};
    const Color orange{230, 159, 0, 160};
    scene.add(Polygon{.points = {{10, 10}, {90, 20}, {50, 70}}, .style = {.fill = orange, .stroke = ink, .width = 2, .dash = {}}});
    scene.add(Circle{{80, 45}, 25, Style::filled({0, 158, 115, 128})});
    scene.add(Line{{10, 80}, {230, 80}, {.fill = {}, .stroke = blue, .width = 1.5, .dash = {6, 3}}});
    Path curve;
    curve.style = Style::stroked(blue, 2);
    curve.move_to({10, 120}).cubic_to({60, 60}, {100, 180}, {150, 120}).quad_to({175, 90}, {200, 120});
    scene.add(curve);
    Group clipped;
    clipped.clip = Rect{150, 10, 60, 40};
    clipped.elements.push_back({Circle{{150, 30}, 35, {.fill = blue, .stroke = ink, .width = 2, .dash = {}}}});
    scene.add(clipped);
    scene.add(Image{{215, 10, 20, 20}, 2, 2, {{255, 0, 0, 255}, {0, 255, 0, 255}, {0, 0, 255, 255}, ink}});
    scene.add(Text{.at = {120, 100}, .text = "Text: a<b & \"c\" \xce\xb1\xce\xb2\xcf\x80 {x_1}", .size = 11,
                   .color = ink, .anchor = Anchor::middle});
    scene.add(Text{.at = {230, 150}, .text = "ABCDEFGHIJKLMnopqrstuvwxyz 0123456789", .size = 9, .color = ink,
                   .anchor = Anchor::end});
    scene.add(Text{.at = {14, 155}, .text = "rotated", .size = 10, .color = ink, .anchor = Anchor::start, .angle = 90});
    return scene;
}

auto golden(TestContext& t, const std::string& name, const Result<std::string>& made) -> void {
    t.expect(made.has_value(), name + " was made");
    if (made) {
        const auto problem = checks::golden_problem(g_golden, name, *made);
        t.expect(!problem, problem.value_or(""));
    }
}

auto only_path(const DisplayList& list) -> std::vector<FlatStep> {
    return std::get<PathItem>(list.items.at(0)).steps;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.graphics")
        .test("widths_are_helvetica",
              [](TestContext& t) {
                  t.expect_eq(text_width("Hello", 1000.0), 2278.0, "Hello");
                  t.expect_eq(text_width("0.5", 1000.0), 1390.0, "0.5");
                  t.expect_eq(text_width("WMi", 1000.0), 1999.0, "WMi");
                  t.expect_eq(fit_text("Hello", 10.0, 100.0), std::string{"Hello"}, "fits");
                  t.expect_eq(fit_text("Hello world", 1000.0, 3000.0), std::string{"Hell..."}, "cut");
                  t.expect_eq(fit_text("Hello", 1000.0, 100.0), std::string{}, "no room");
              })
        .test("bad_text_becomes_replacement_characters",
              [](TestContext& t) {
                  t.expect(decode_text("a\x01\xff\xc0\xaf") == std::u32string{U"a\uFFFD\uFFFD\uFFFD\uFFFD"}, "decode");
                  t.expect_eq(encode_utf8(U"\u03B1\u2192\U0001F600"),
                              std::string{"\xce\xb1\xe2\x86\x92\xf0\x9f\x98\x80"}, "encode");
              })
        .test("lines_are_clipped_to_the_page",
              [](TestContext& t) {
                  Scene scene{.width = 10, .height = 10, .background = {}, .title = "", .elements = {}};
                  scene.add(Line{{-10, 5}, {20, 5}, Style::stroked(kBlack)});
                  const auto list = flatten(scene);
                  t.expect(list.has_value(), "flattens");
                  const auto steps = only_path(*list);
                  t.expect_eq(steps.size(), std::size_t{2}, "one segment");
                  t.expect(steps.at(0).to == Spot{0, 500} && steps.at(1).to == Spot{1000, 500}, "ends on the sides");
              })
        .test("filled_squares_are_clipped_to_the_clip",
              [](TestContext& t) {
                  Scene scene{.width = 100, .height = 100, .background = {}, .title = "", .elements = {}};
                  Group group;
                  group.clip = Rect{10, 10, 20, 20};
                  group.elements.push_back(
                      {Polygon{.points = {{0, 0}, {50, 0}, {50, 50}, {0, 50}}, .style = Style::filled(kBlack)}});
                  scene.add(group);
                  const auto list = flatten(scene);
                  t.expect(list.has_value(), "flattens");
                  for (const FlatStep& s : only_path(*list)) {
                      t.expect(s.kind == Step::close || ((s.to.x == 1000 || s.to.x == 3000) &&
                                                         (s.to.y == 1000 || s.to.y == 3000)),
                               "a corner of the clip");
                  }
              })
        .test("numbers_that_cannot_be_drawn_are_refused",
              [](TestContext& t) {
                  const auto fails = [](auto shape) {
                      Scene scene;
                      scene.add(shape);
                      const auto svg = to_svg(scene);
                      return !svg && svg == std::unexpected(MathError::domain_error);
                  };
                  const double nan = std::numeric_limits<double>::quiet_NaN();
                  t.expect(fails(Line{{nan, 0}, {1, 1}, Style::stroked(kBlack)}), "NaN");
                  t.expect(fails(Circle{{0, 0}, -1.0, Style::filled(kBlack)}), "negative radius");
                  t.expect(fails(Text{.at = {1e10, 0}, .text = "x"}), "too far");
                  t.expect(fails(Image{{0, 0, 1, 1}, 2, 2, {kBlack}}), "pixels missing");
                  const auto none = to_svg(Scene{.width = 0, .height = 5, .background = {}, .title = "", .elements = {}});
                  t.expect(!none && none == std::unexpected(MathError::domain_error), "empty page");
              })
        .test("checksums_and_compression",
              [](TestContext& t) {
                  // python: zlib.adler32(b"Wikipedia") == 0x11E60398
                  const std::string z = zlib_compress("Wikipedia");
                  t.expect(z.ends_with(std::string{"\x11\xe6\x03\x98", 4}), "Adler");
                  t.expect(checks::inflate(z) == std::optional<std::string>{"Wikipedia"}, "inflates");
                  std::string long_text;
                  for (int i = 0; i < 20'000; ++i) {
                      long_text += std::format("{},", i % 97);
                  }
                  const std::string packed = zlib_compress(long_text);
                  t.expect(packed.size() * 5 < long_text.size(), "compresses");
                  t.expect(checks::inflate(packed) == std::optional{long_text}, "round trip");
                  t.expect_eq(base64("Ma"), std::string{"TWE="}, "base64");
                  t.expect_eq(base64("any carnal pleas"), std::string{"YW55IGNhcm5hbCBwbGVhcw=="}, "base64 long");
                  const auto png = encode_png({1, 1, {kBlack}});
                  t.expect(png.has_value() && png->ends_with(std::string{"IEND\xae\x42\x60\x82", 8}), "IEND CRC");
              })
        .test("pixels_of_a_square",
              [](TestContext& t) {
                  Scene scene{.width = 4, .height = 4, .background = kWhite, .title = "", .elements = {}};
                  scene.add(Polygon{.points = {{1, 1}, {2.5, 1}, {2.5, 3}, {1, 3}}, .style = Style::filled(kBlack)});
                  const auto image = rasterize(scene);
                  t.expect(image.has_value() && image->pixels.size() == 16, "size");
                  t.expect(image->pixels.at(5) == kBlack, "covered");
                  t.expect(image->pixels.at(6).r >= 126 && image->pixels.at(6).r <= 129, "half covered");
                  t.expect(image->pixels.at(7) == kWhite && image->pixels.at(0) == kWhite, "outside");
              })
        .test("golden_files_light_and_dark",
              [](TestContext& t) {
                  const Scene light = sample(kWhite, kBlack);
                  const Scene dark = sample({24, 24, 27, 255}, {230, 230, 230, 255});
                  golden(t, "graphics_light.svg", to_svg(light));
                  golden(t, "graphics_light.png", to_png(light, 2.0));
                  golden(t, "graphics_dark.png", to_png(dark, 2.0));
                  golden(t, "graphics_light.pdf", to_pdf(light));
                  golden(t, "graphics_light.tikz", to_tikz(light));
                  const auto svg = to_svg(light);
                  const auto png = to_png(light, 2.0);
                  const auto pdf = to_pdf(light);
                  const auto tikz = to_tikz(light);
                  t.expect(svg && !checks::xml_problem(*svg), "SVG is well formed");
                  t.expect(png && !checks::png_problem(*png), "PNG is sound");
                  t.expect(pdf && !checks::pdf_problem(*pdf), "PDF offsets");
                  t.expect(tikz && !checks::tikz_problem(*tikz), "TikZ braces");
                  t.expect(to_png(light, 2.0) == png && sample(kWhite, kBlack) == light, "same input, same bytes");
              })
        .test("raised_and_lowered_digits_are_drawn",
              [](TestContext& t) {
                  const auto picture = [](std::string what) {
                      graphics::Scene s{.width = 40, .height = 40, .background = graphics::kWhite, .title = {},
                                        .elements = {}};
                      s.add(graphics::Text{.at = {10, 30}, .text = std::move(what), .size = 24.0});
                      return graphics::to_png(s).value_or("");
                  };
                  // U+2082 and U+00B2, against the plain digit and the sign for an unknown character.
                  t.expect(picture("\xe2\x82\x82") != picture("2") && picture("\xc2\xb2") != picture("2") &&
                               picture("\xe2\x82\x82") != picture("\xc2\xb2") &&
                               picture("\xe2\x82\x82") != picture("\xe2\x98\x83"),
                           "a lowered and a raised two");
              })
        .run();
}
