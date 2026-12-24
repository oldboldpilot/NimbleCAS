// NimbleCAS Green functions on products: kernels as integrals over the time, and sums over eigenfunctions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.product_green;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.quadrature;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Point = std::span<const double>;
constexpr double kPi = std::numbers::pi;
constexpr std::size_t kMostModes = 200'000;

auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto finite(Z v) -> Result<Z> { return require(std::isfinite(v.real()) && std::isfinite(v.imag()), MathError::overflow).transform([&] { return v; }); }

struct Setting {
    std::vector<FactorKernel> factors;
    double distance = 0.0;
};
auto setting_of(const ProductDomain& domain, Point x, Point s, SourceAxis axis) -> Result<Setting> {
    return require(x.size() == domain.size() && s.size() == domain.size() && (!axis || *axis < domain.size())).and_then([&] { return factors_of(domain); }).and_then([&](std::vector<FactorKernel> factors) {
        double sum = 0.0;
        bool inside = true;
        for (const auto& [f, a, b] : std::views::zip(factors, x, s)) {
            inside = inside && f.contains(a) && f.contains(b);
            const double d = f.distance(a, b);
            sum += d * d;
        }
        return require(inside && std::isfinite(sum)).transform([&] { return Setting{.factors = std::move(factors), .distance = std::sqrt(sum)}; });
    });
}

// The product of the lasting parts, and the kernel without it: for long times, where the two are alike, by a telescope of small differences.
struct KernelValue {
    double whole = 1.0;
    double lasting = 1.0;
    double rest = 0.0;
};
auto kernel_at(const std::vector<FactorKernel>& factors, double t, Point x, Point s, SourceAxis axis) -> KernelValue {
    KernelValue k;
    for (const auto& [i, f] : std::views::enumerate(factors)) {
        const auto place = static_cast<std::size_t>(i);
        const FactorValue v = f.at(t, x[place], s[place], axis == place);
        k.rest = k.rest * v.whole + k.lasting * v.rest;
        k.lasting *= v.lasting;
        k.whole *= v.whole;
    }
    if (k.whole < k.lasting / 2.0 || k.whole > 2.0 * k.lasting) {
        k.rest = k.whole - k.lasting;
    }
    return k;
}

// How the kernel falls for long times: like an exponential, or like t^-power.
struct LongTimes {
    bool exponential = false;
    double power = 0.0;
};
auto long_times(const std::vector<FactorKernel>& factors) -> LongTimes {
    LongTimes out;
    for (const FactorKernel& f : factors) {
        out.exponential = out.exponential || (f.bounded() && !f.zero_mode());
        out.power += f.decay();
    }
    return out;
}

// The integral of exp(-z t) (4 pi t)^(-m/2) exp(-r2 / (4 t)) from T to infinity, continued in z from the right half plane, for a z below the negative axis on it.
auto late_part(Z z, int m, double r2, double from) -> Result<Z> {
    const auto kernel = [&](double t) { return std::pow(4.0 * kPi * t, -m / 2.0) * std::exp(-r2 / (4.0 * t)); };
    if (r2 > 4.0 * from) {
        // The whole integral is the kernel in m dimensions, and the early part is not larger.
        return zip_results(helmholtz_free(m, z, std::sqrt(r2)), log_time_integral([&](double t) { return std::exp(-z * t) * kernel(t); }, std::log(from), true)).transform(unpacked([](Z all, Z early) { return all - early; }));
    }
    const double last = std::max(1.0, std::log(45.0 / (std::abs(z) * from)));
    if (!(last < 1000.0)) {
        return std::unexpected(MathError::overflow);
    }
    // Along an arc to the direction in which exp(-z t) falls fastest, and outward.
    const double turn = z.imag() == 0.0 && z.real() < 0.0 ? kPi : -std::arg(z);
    return zip_results(gauss_legendre(24), gauss_legendre(12)).transform(unpacked([&](const GaussRule& arc, const GaussRule& ray) {
        const auto value = [&](double size, double angle) {
            const Z t = std::polar(size, angle);
            return std::exp(-z * t - r2 / (4.0 * t)) * std::pow(4.0 * kPi * size, -m / 2.0) * std::polar(1.0, -m * angle / 2.0) * t;
        };
        Z sum;
        for (const auto& [node, weight] : std::views::zip(arc.nodes, arc.weights)) {
            const double angle = turn * (node + 1.0) / 2.0;
            sum += weight * turn / 2.0 * Z{0.0, 1.0} * value(from, angle);
        }
        const int panels = static_cast<int>(std::ceil(last));
        for (const int p : std::views::iota(0, panels)) {
            for (const auto& [node, weight] : std::views::zip(ray.nodes, ray.weights)) {
                const double u = (p + (node + 1.0) / 2.0) * last / panels;
                sum += weight * last / (2.0 * panels) * value(from * std::exp(u), turn);
            }
        }
        return sum;
    }));
}

// The images of the unbounded factors, with the derivative already taken: a kernel of two more dimensions.
struct Images {
    int dimension = 0;
    std::vector<std::pair<double, double>> weights;  // the weight and the square of the distance
};
auto unbounded_images(const std::vector<FactorKernel>& factors, Point x, Point s, SourceAxis axis) -> Result<Images> {
    constexpr double kFar = std::numeric_limits<double>::infinity();
    return try_fold(indices(factors.size()), Images{.dimension = 0, .weights = {{1.0, 0.0}}}, [&](const Images& so_far, std::size_t i) -> Result<Images> {
        const FactorKernel& f = factors[i];
        if (f.bounded()) {
            return so_far;
        }
        return f.images(x[i], s[i], kFar).or_else([](MathError) { return Result<std::vector<FactorImage>>{std::unexpected(MathError::not_implemented)}; }).transform([&](const std::vector<FactorImage>& images) {
            const bool slope = axis == i;
            Images out{.dimension = so_far.dimension + (slope ? 3 : 1), .weights = {}};
            for (const auto& [w, r2] : so_far.weights) {
                for (const FactorImage& image : images) {
                    const double d = x[i] - image.at;
                    out.weights.emplace_back(w * image.weight * (slope ? 2.0 * kPi * image.sign * d : 1.0), r2 + d * d);
                }
            }
            return out;
        });
    });
}

// The sum over the eigenfunctions of the bounded factors with eigenvalues up to `most`.
auto mode_sum(const std::vector<FactorKernel>& factors, Z sigma, double from, double most, Point x, Point s, SourceAxis axis, const Images& images) -> Result<Z> {
    struct Partial {
        double eigenvalue = 0.0;
        double product = 1.0;
    };
    std::vector<Partial> open{{}};
    for (const auto& [i, f] : std::views::enumerate(factors)) {
        if (!f.bounded()) {
            continue;
        }
        const auto place = static_cast<std::size_t>(i);
        std::vector<Partial> next;
        std::vector<FactorMode> modes;
        for (std::size_t n = 0; n < kMostModes; ++n) {
            const FactorMode m = f.mode(n, x[place], s[place], axis == place);
            if (m.eigenvalue > most) {
                break;
            }
            modes.push_back(m);
        }
        for (const Partial& p : open) {
            for (const FactorMode& m : modes) {
                if (p.eigenvalue + m.eigenvalue > most) {
                    break;
                }
                next.push_back({.eigenvalue = p.eigenvalue + m.eigenvalue, .product = p.product * m.product});
            }
            if (next.size() > kMostModes) {
                return std::unexpected(MathError::not_converged);
            }
        }
        open = std::move(next);
    }
    return try_fold(open, Z{}, [&](Z sum, const Partial& p) {
        const Z z = sigma + p.eigenvalue;
        return require(std::abs(z) > 1e-13 * (std::abs(sigma) + p.eigenvalue)).and_then([&]() -> Result<Z> {
            if (images.dimension == 0) {
                return sum + p.product * std::exp(-z * from) / z;
            }
            return p.product == 0.0 ? Result<Z>{sum} : try_fold(images.weights, sum, [&](Z all, const auto& image) { return late_part(z, images.dimension, image.second, from).transform([&](Z v) { return all + p.product * image.first * v; }); });
        });
    });
}

// Any sigma: the times up to T by the kernel, and the later ones by eigenfunctions.
auto by_splitting(const Setting& at, Z sigma, Point x, Point s, SourceAxis axis) -> Result<Z> {
    return unbounded_images(at.factors, x, s, axis).and_then([&](const Images& images) -> Result<Z> {
        double from = std::numeric_limits<double>::infinity();
        for (const FactorKernel& f : at.factors) {
            from = f.bounded() ? std::min(from, f.length() * f.length() / 6.0) : from;
        }
        if (std::isinf(from)) {
            return try_fold(images.weights, Z{}, [&](Z sum, const auto& image) { return helmholtz_free(images.dimension, sigma, std::sqrt(image.second)).transform([&](Z v) { return sum + image.first * v; }); });
        }
        from = std::min(from, 2.0 / std::abs(sigma));
        const auto early = log_time_integral([&](double t) { return std::exp(-sigma * t) * kernel_at(at.factors, t, x, s, axis).whole; }, std::log(from), true);
        return zip_results(early, mode_sum(at.factors, sigma, from, 42.0 / from - sigma.real(), x, s, axis, images)).transform(unpacked([](Z a, Z b) { return a + b; }));
    });
}

}  // namespace

auto factors_of(const ProductDomain& domain) -> Result<std::vector<FactorKernel>> {
    return require(!domain.empty() && domain.size() <= 6).and_then([&] { return try_transform(domain, FactorKernel::make); });
}

auto log_time_integral(const std::function<Z(double)>& f, double start, bool down_only, double tolerance) -> Result<Z> {
    return gauss_legendre(12).and_then([&](const GaussRule& rule) {
        const auto panel = [&](double from) {
            return std::ranges::fold_left(std::views::zip(rule.nodes, rule.weights), Z{}, [&](Z sum, const auto& p) {
                const double t = std::exp(from + (std::get<0>(p) + 1.0) / 2.0);
                return sum + std::get<1>(p) / 2.0 * t * f(t);
            });
        };
        struct State {
            Z sum;
            double largest = 0.0;
            int small = 0;
            int panels = 0;
        };
        const auto walk = [&](State first, double direction) {
            first.small = 0;
            first.panels = 0;
            return try_while(first, [](const State& s) { return s.small < 5; }, [&](State s) {
                const Z part = panel(start + (direction > 0.0 ? s.panels : -s.panels - 1));
                s.sum += part;
                s.largest = std::max(s.largest, std::abs(s.sum));
                s.small = std::abs(part) <= tolerance * s.largest ? s.small + 1 : 0;
                ++s.panels;
                return require(s.panels < 700, MathError::not_converged).and_then([&] { return require(std::isfinite(std::abs(part)), MathError::overflow); }).transform([&] { return s; });
            });
        };
        return walk({}, -1.0).and_then([&](const State& s) { return down_only ? Result<State>{s} : walk(s, 1.0); }).transform([](const State& s) { return s.sum; });
    });
}

auto has_zero_mode(const ProductDomain& domain) -> bool {
    return factors_of(domain).transform([](const std::vector<FactorKernel>& f) { return std::ranges::all_of(f, &FactorKernel::zero_mode); }).value_or(false);
}

auto image_sources(const ProductDomain& domain, Point x, Point s, double radius) -> Result<std::vector<ImageSource>> {
    return require(radius >= 0.0 && std::isfinite(radius)).and_then([&] { return setting_of(domain, x, s, std::nullopt); }).and_then([&](const Setting& at) {
        // `distance` holds the square until the end.
        return try_fold(indices(domain.size()), std::vector<ImageSource>{{}}, [&](const std::vector<ImageSource>& so_far, std::size_t i) {
            return at.factors[i].images(x[i], s[i], radius).and_then([&](const std::vector<FactorImage>& images) {
                std::vector<ImageSource> next;
                for (const ImageSource& source : so_far) {
                    for (const FactorImage& image : images) {
                        const double d = x[i] - image.at;
                        if (source.distance + d * d <= radius * radius) {
                            ImageSource more = source;
                            more.point.push_back(image.at);
                            more.weight *= image.weight;
                            more.distance += d * d;
                            next.push_back(std::move(more));
                        }
                    }
                }
                return require(next.size() <= 1'000'000, MathError::overflow).transform([&] { return next; });
            });
        }).transform([](std::vector<ImageSource> all) {
            std::ranges::for_each(all, [](ImageSource& i) { i.distance = std::sqrt(i.distance); });
            std::ranges::sort(all, {}, &ImageSource::distance);
            return all;
        });
    });
}

auto product_heat_kernel(const ProductDomain& domain, double t, Point x, Point s, SourceAxis axis) -> Result<double> {
    return require(t > 0.0 && std::isfinite(t)).and_then([&] { return setting_of(domain, x, s, axis); }).and_then([&](const Setting& at) {
        const double k = kernel_at(at.factors, t, x, s, axis).whole;
        return require(std::isfinite(k), MathError::overflow).transform([&] { return k; });
    });
}

auto dirichlet_heat_bounds(int dimension, double t, double distance, double depth) -> Result<KernelBounds> {
    return require(t > 0.0 && depth > 0.0 && std::isfinite(depth)).and_then([&] {
        // In all of space the kernel at the distance d is greatest at the time d^2 / (2 n).
        const double latest = std::min(t, depth * depth / (2.0 * dimension));
        return zip_results(heat_free(dimension, 1.0, t, distance), heat_free(dimension, 1.0, latest, depth));
    }).transform(unpacked([](double free, double most) { return KernelBounds{.lower = std::max(0.0, free - most), .upper = free}; }));
}

namespace {

// A half line with a film h, for any operator in Delta: the kernel on the whole line at s, that at its image -s, and -2 h exp(-h y) times those at -s - y for all y > 0.
auto by_film_images(const ProductDomain& domain, std::size_t place, Z sigma, Point x, Point s, SourceAxis axis) -> Result<Z> {
    const double film = std::get<HalfLine>(domain[place]).end.film;
    ProductDomain open = domain;
    open[place] = WholeLine{};
    const double turned = axis == place ? -1.0 : 1.0;  // the derivative in s of a function of -s
    const auto at = [&](double depth) {
        std::vector<double> image(s.begin(), s.end());
        image[place] = -s[place] - depth;
        return product_green(open, sigma, x, image, axis).transform([&](Z g) { return turned * g; });
    };
    // Panels that grow from the distance of the first image, up to a length on which neither the film nor the wave changes much.
    const double longest = 1.0 / std::max(film, std::abs(std::sqrt(sigma)) / 3.0);
    const double first = std::ranges::fold_left(indices(x.size()), 0.0, [&](double sum, std::size_t i) { return std::hypot(sum, i == place ? x[i] + s[i] : x[i] - s[i]); });
    const double end = 40.0 / film;
    struct Walk {
        Z sum;
        double from = 0.0;
        double length = 0.0;
    };
    return require(end / longest < 2000.0, MathError::not_converged).and_then([&] { return zip_results(product_green(open, sigma, x, s, axis), at(0.0), gauss_legendre(12)); }).and_then(unpacked([&](Z direct, Z mirrored, const GaussRule& rule) {
        return try_while(Walk{.sum = {}, .from = 0.0, .length = std::min(longest, std::max(first, 1e-9 * longest))}, [&](const Walk& w) { return w.from < end; }, [&](const Walk& w) {
            return try_fold(std::views::zip(rule.nodes, rule.weights), w.sum, [&](Z sum, const auto& q) {
                const double y = w.from + w.length * (std::get<0>(q) + 1.0) / 2.0;
                return at(y).transform([&](Z g) { return sum + w.length / 2.0 * std::get<1>(q) * std::exp(-film * y) * g; });
            }).transform([&](Z sum) { return Walk{.sum = sum, .from = w.from + w.length, .length = std::min(longest, 2.0 * w.length)}; });
        }).transform([&](const Walk& w) { return direct + mirrored - 2.0 * film * w.sum; });
    }));
}

}  // namespace

auto product_green(const ProductDomain& domain, Z sigma, Point x, Point s, SourceAxis axis) -> Result<Z> {
    return require(std::isfinite(sigma.real()) && std::isfinite(sigma.imag())).and_then([&] { return setting_of(domain, x, s, axis); }).and_then([&](const Setting& at) {
        const std::size_t n = domain.size();
        return require(at.distance > 0.0 || (n == 1 && !axis)).and_then([&]() -> Result<Z> {
            if (sigma != 0.0 && (std::abs(sigma.imag()) > sigma.real())) {
                const auto filmed = std::ranges::find_if(domain, [](const DomainFactor& f) { return std::holds_alternative<HalfLine>(f) && std::get<HalfLine>(f).end.kind == EndCondition::film; });
                if (filmed != domain.end()) {
                    return by_film_images(domain, static_cast<std::size_t>(std::distance(domain.begin(), filmed)), sigma, x, s, axis);
                }
                return by_splitting(at, sigma, x, s, axis);
            }
            const double start = at.distance > 0.0 ? std::log(at.distance * at.distance / (2.0 * static_cast<double>(n))) : 0.0;
            const LongTimes late = long_times(at.factors);
            if (sigma != 0.0 || late.exponential || late.power > 1.0 || axis) {
                return log_time_integral([&](double t) { return std::exp(-sigma * t) * kernel_at(at.factors, t, x, s, axis).whole; }, start);
            }
            // Less what stays: the constant on a bounded domain, (4 pi t)^(-1/2) or (4 pi t)^-1 exp(-1 / (4 t)) for each image.
            return log_time_integral([&](double t) {
                const KernelValue k = kernel_at(at.factors, t, x, s, axis);
                return Z{late.power == 1.0 ? k.rest - k.lasting * std::expm1(-1.0 / (4.0 * t)) : k.rest};
            }, start);
        });
    }).and_then(finite);
}

auto product_green_power(const ProductDomain& domain, double power, double sigma, Point x, Point s) -> Result<double> {
    return require(sigma >= 0.0 && std::isfinite(sigma) && power > 0.0 && power <= 100.0).and_then([&] { return setting_of(domain, x, s, std::nullopt); }).and_then([&](const Setting& at) {
        const double n = static_cast<double>(domain.size());
        const LongTimes late = long_times(at.factors);
        const bool bounded = std::ranges::all_of(at.factors, &FactorKernel::bounded);
        return require((at.distance > 0.0 || 2.0 * power > n) && (sigma > 0.0 || late.exponential || bounded || late.power > power)).and_then([&] {
            const double start = at.distance > 0.0 ? std::log(at.distance * at.distance / (2.0 * n)) : 0.0;
            const double gamma = std::lgamma(power);
            return log_time_integral([&](double t) {
                const KernelValue k = kernel_at(at.factors, t, x, s, std::nullopt);
                return Z{std::exp((power - 1.0) * std::log(t) - sigma * t - gamma) * (sigma == 0.0 && bounded ? k.rest : k.whole)};
            }, start);
        });
    }).and_then(finite).transform([](Z v) { return v.real(); });
}

auto product_wave(const ProductDomain& domain, const WaveMedium& medium, const std::function<double(double)>& q, double t, Point x, Point s) -> Result<double> {
    return require(medium.speed > 0.0 && std::isfinite(medium.speed) && std::isfinite(t) && domain.size() <= 3 && q).and_then([&] { return image_sources(domain, x, s, std::max(0.0, medium.speed * t)); }).and_then([&](const std::vector<ImageSource>& images) {
        return try_fold(images, 0.0, [&](double sum, const ImageSource& i) { return wave_of_source(static_cast<int>(domain.size()), medium, q, t, i.distance).transform([&](double v) { return sum + i.weight * v; }); });
    });
}
auto product_evolution_kernel(const ProductDomain& domain, Z tau, Point x, Point s) -> Result<Z> {
    return require(std::isfinite(tau.real()) && std::isfinite(tau.imag()) && tau.real() > 0.0).and_then([&] { return setting_of(domain, x, s, std::nullopt); }).and_then([&](const Setting& at) {
        return try_fold(indices(domain.size()), Z{1.0}, [&](Z product, std::size_t i) { return at.factors[i].evolved(tau, x[i], s[i]).transform([&](Z k) { return product * k; }); });
    }).and_then(finite);
}
auto product_schroedinger(const ProductDomain& domain, double a, double t, Point x, Point s) -> Result<Z> {
    return setting_of(domain, x, s, std::nullopt).and_then([&](const Setting& at) { return require(std::ranges::none_of(at.factors, &FactorKernel::bounded)).and_then([&] { return unbounded_images(at.factors, x, s, std::nullopt); }); }).and_then([&](const Images& images) {
        return try_fold(images.weights, Z{}, [&](Z sum, const auto& image) { return schroedinger_free(images.dimension, a, t, std::sqrt(image.second)).transform([&](Z v) { return sum + image.first * v; }); });
    });
}

}  // namespace nimblecas::green
