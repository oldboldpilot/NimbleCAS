// Fuzz tests for nimblecas.fractals (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.planar_systems;
import nimblecas.fractals;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vec = std::vector<double>;

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

// n copies of the ratio r: the dimension is log n / log (1 / r).
auto equal_ratios(double r, std::int64_t n) -> Verdict {
    const auto d = similarity_dimension(Vec(static_cast<std::size_t>(n), r));
    if (!d) {
        return std::string{to_string_view(d.error())};
    }
    const double exact = std::log(static_cast<double>(n)) / -std::log(r);
    const double slack = 1e-13 * (1.0 + exact);
    return d->lower <= exact + slack && exact <= d->upper + slack && d->upper - d->lower < 1e-9 * (1.0 + exact)
               ? fuzz::pass()
               : Verdict{std::format("[{}, {}] against {}", d->lower, d->upper, exact)};
}

// A proof of membership is never contradicted by a long orbit in extended iteration, and a proof
// of escape never applies to a point with an attracting cycle of period one or two.
auto verdicts_agree(double re, double im) -> Verdict {
    const auto m = mandelbrot_membership(re, im, 2000);
    if (!m) {
        return "refused";
    }
    std::complex<double> z{0, 0};
    const std::complex<double> c{re, im};
    bool escaped = false;
    for (int i = 0; i < 2000 && !escaped; ++i) {
        z = z * z + c;
        escaped = std::abs(z) > 4.0;
    }
    const double shifted = re - 0.25;
    const double q = shifted * shifted + im * im;
    const bool known = q * (q + shifted) < 0.25 * im * im - 1e-9 || std::norm(c + 1.0) < 0.0625 - 1e-9;
    if (m->in_set == DynamicsVerdict::proved && escaped) {
        return "proved inside but escapes";
    }
    if (m->in_set == DynamicsVerdict::refuted && known) {
        return "refuted inside the cardioid or disc";
    }
    if (known && m->in_set != DynamicsVerdict::proved) {
        return "not proved inside the cardioid or disc";
    }
    return std::abs(c) > 2.01 && m->in_set != DynamicsVerdict::refuted ? Verdict{"not refuted outside"} : fuzz::pass();
}

// The filled Julia set of z^2 is the closed unit disc.
auto unit_disc(double x, double y) -> Verdict {
    const auto m = julia_membership(0, 0, x, y, 200);
    if (!m) {
        return "refused";
    }
    const double r = std::hypot(x, y);
    const DynamicsVerdict expected = r < 0.999 ? DynamicsVerdict::proved
                                     : r > 1.001 ? DynamicsVerdict::refuted
                                                 : m->in_set;
    return m->in_set == expected ? fuzz::pass() : Verdict{std::format("wrong verdict at radius {}", r)};
}

// Julia sets are symmetric under z -> -z.
auto symmetry(double a, double b, double x, double y) -> Verdict {
    const auto one = julia_membership(a, b, x, y, 200);
    const auto two = julia_membership(a, b, -x, -y, 200);
    if (!one || !two) {
        return "refused";
    }
    return one->in_set == two->in_set ? fuzz::pass() : Verdict{"not symmetric"};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-2.5, 2.5), fuzz::any_real(), 0.15);
    const auto ratios = fuzz::vectors_of(fuzz::mixed(fuzz::reals(0.01, 0.99), fuzz::any_real(), 0.05), 0, 8);
    const auto entries = fuzz::vectors_of(wild, 0, 18);
    const auto iterations = fuzz::integers(0, 500);
    return fuzz::Suite("fuzz: nimblecas.fractals", 200)
        .function("similarity_dimension", [](const Vec& r) { return count(similarity_dimension(r)); }, ratios)
        .function("ifs_attractor",
                  [](const Vec& v, std::int64_t n, std::int64_t seed) {
                      std::vector<AffineMap2d> maps;
                      for (std::size_t i = 0; v.size() - i >= 6; i += 6) {
                          auto it = v.begin() + static_cast<std::ptrdiff_t>(i);
                          const double a = *it++;
                          const double b = *it++;
                          const double c = *it++;
                          const double d = *it++;
                          const double e = *it++;
                          maps.push_back({a, b, c, d, e, *it});
                      }
                      return count(ifs_attractor(maps, static_cast<std::size_t>(n), static_cast<std::uint64_t>(seed)));
                  },
                  entries, iterations, iterations)
        .function("mandelbrot_membership",
                  [](double x, double y, std::int64_t n) {
                      return count(mandelbrot_membership(x, y, static_cast<std::size_t>(n)));
                  },
                  wild, wild, iterations)
        .function("julia_membership",
                  [](double a, double b, double x, double y, std::int64_t n) {
                      return count(julia_membership(a, b, x, y, static_cast<std::size_t>(n)));
                  },
                  wild, wild, wild, wild, iterations)
        .law("equal ratios", equal_ratios, fuzz::reals(0.01, 0.99), fuzz::integers(1, 30))
        .law("verdicts agree with orbits", verdicts_agree, fuzz::reals(-2.2, 0.8), fuzz::reals(-1.3, 1.3))
        .law("the unit disc", unit_disc, fuzz::reals(-1.5, 1.5), fuzz::reals(-1.5, 1.5))
        .law("Julia symmetry", symmetry, fuzz::reals(-1, 1), fuzz::reals(-1, 1), fuzz::reals(-2, 2),
             fuzz::reals(-2, 2))
        .run();
}
