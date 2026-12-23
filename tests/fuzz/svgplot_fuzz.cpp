// Fuzz tests for nimblecas.svgplot.
// @author Olumuyiwa Oluwasanmi
//
// The drawn points are read back: every one lies in the plot area, they keep the order of
// the data, and the extremes of the data lie on its edges.

import std;
import nimblecas.core;
import nimblecas.svgplot;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;

// The numbers that follow each occurrence of `key` in the text.
[[nodiscard]] auto read(std::string_view svg, std::string_view key) -> Doubles {
    Doubles out;
    for (auto at = svg.find(key); at != std::string_view::npos; at = svg.find(key, at + 1)) {
        std::istringstream tail{std::string{svg.substr(at + key.size(), 32)}};
        double v = 0.0;
        tail >> v;
        out.push_back(v);
    }
    return out;
}

[[nodiscard]] auto inside(const Doubles& v, double lo, double hi) -> bool {
    return std::ranges::all_of(v, [&](double x) { return x >= lo - 1e-3 && x <= hi + 1e-3; });
}

auto placed(const Doubles& xs, const Doubles& ys, std::int64_t margin) -> fuzz::Verdict {
    const std::size_t n = std::min(xs.size(), ys.size());
    const Doubles x(xs.begin(), xs.begin() + static_cast<std::ptrdiff_t>(n));
    const Doubles y(ys.begin(), ys.begin() + static_cast<std::ptrdiff_t>(n));
    PlotOptions opt;
    opt.margin = static_cast<int>(margin);
    const auto svg = plot_scatter(x, y, opt);
    if (!svg) {
        return "no plot of finite data";
    }
    if (svg->find("nan") != std::string::npos || svg->find("inf") != std::string::npos) {
        return "a coordinate that is not a number";
    }
    const Doubles cx = read(*svg, "cx=\"");
    const Doubles cy = read(*svg, "cy=\"");
    const double m = static_cast<double>(margin);
    if (cx.size() != n || cy.size() != n || !inside(cx, m, 640.0 - m) ||
        !inside(cy, m, 480.0 - m)) {
        return "outside the plot area";
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // Larger x to the right, larger y higher up.
            if ((x.at(i) < x.at(j) && cx.at(i) > cx.at(j) + 1e-3) ||
                (y.at(i) < y.at(j) && cy.at(i) < cy.at(j) - 1e-3)) {
                return "order not kept";
            }
        }
    }
    const auto [xlo, xhi] = std::ranges::minmax(x);
    if (0.5 * xhi - 0.5 * xlo > std::numeric_limits<double>::min() &&
        (std::abs(std::ranges::min(cx) - m) > 1e-3 ||
         std::abs(std::ranges::max(cx) - (640.0 - m)) > 1e-3)) {
        return "the data do not fill the width";
    }
    // The line runs through the very points of the scatter plot.
    std::string points = "points=\"";
    for (std::size_t i = 0; i < n; ++i) {
        points += std::format("{}{:.3f},{:.3f}", i == 0 ? "" : " ", cx.at(i), cy.at(i));
    }
    const auto line = plot_line(x, y, opt);
    if (!line || line->find("<polyline") == std::string::npos ||
        line->find(points + "\"") == std::string::npos) {
        return "plot_line";
    }
    return fuzz::pass();
}

// A title is text whatever it holds: every character that means something in XML is replaced.
auto titled(const std::vector<std::int64_t>& picks) -> fuzz::Verdict {
    constexpr std::array<std::string_view, 6> raw{"&", "<", ">", "\"", "'", "a"};
    constexpr std::array<std::string_view, 6> written{"&amp;", "&lt;",   "&gt;",
                                                      "&quot;", "&apos;", "a"};
    PlotOptions opt;
    std::string want;
    for (const std::int64_t p : picks) {
        opt.title += raw.at(static_cast<std::size_t>(p));
        want += written.at(static_cast<std::size_t>(p));
    }
    const Doubles one{1.0};
    const auto svg = plot_scatter(one, one, opt);
    return svg && (picks.empty() || svg->find("<title>" + want + "</title>") != std::string::npos)
               ? fuzz::pass()
               : fuzz::Verdict{"the title is not escaped"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double most = std::numeric_limits<double>::max();
    const auto finite = fuzz::one_of(Doubles{-most, -1e300, -1.0, -5e-324, 0.0, 5e-324, 1e-300,
                                             1.0, 2.0, 100.0, 1e300, most});
    const auto reals = fuzz::one_of(Doubles{-inf, inf, nan, -most, -1.0, 0.0, 1.0, 2.0, most});
    const auto data = fuzz::vectors_of(finite, 1, 6);
    const auto lists = fuzz::vectors_of(reals, 0, 4);
    const auto sizes = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<int>::min(), -1, 0, 1, 2, 50, 100'001, std::numeric_limits<int>::max()});
    const auto sides = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<int>::min(), 0, 1, 100, 640, std::numeric_limits<int>::max()});
    const auto margins = fuzz::one_of(std::vector<std::int64_t>{
        -1, 0, 0, 40, 320, std::numeric_limits<int>::max()});
    const auto options = [](std::int64_t w, std::int64_t h, std::int64_t margin) {
        PlotOptions o;
        o.width = static_cast<int>(w);
        o.height = static_cast<int>(h);
        o.margin = static_cast<int>(margin);
        o.title = "a<b";
        return o;
    };

    return fuzz::Suite("fuzz: nimblecas.svgplot", 300)
        .function("plot_line",
                  [options](const Doubles& x, std::int64_t extra, std::int64_t w, std::int64_t h,
                            std::int64_t m) {
                      Doubles y = x;
                      std::ranges::reverse(y);
                      y.resize(x.size() + static_cast<std::size_t>(extra), 1.0);
                      return plot_line(x, y, options(w, h, m));
                  },
                  lists, fuzz::integers(0, 1), sides, sides, margins)
        .function("plot_scatter",
                  [options](const Doubles& x, std::int64_t extra, std::int64_t w, std::int64_t h,
                            std::int64_t m) {
                      Doubles y = x;
                      std::ranges::reverse(y);
                      y.resize(x.size() + static_cast<std::size_t>(extra), 1.0);
                      return plot_scatter(x, y, options(w, h, m));
                  },
                  lists, fuzz::integers(0, 1), sides, sides, margins)
        .function("plot_function",
                  [](double lo, double hi, std::int64_t samples) {
                      return plot_function([](double v) { return 0.5 * v; }, lo, hi,
                                           static_cast<int>(samples), PlotOptions{});
                  },
                  reals, reals, sizes)
        .law("titled", titled, fuzz::vectors_of(fuzz::integers(0, 5), 0, 8))
        .law("placed", placed, data, data, fuzz::integers(0, 100))
        .run();
}
