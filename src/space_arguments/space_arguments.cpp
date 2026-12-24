// Implementation of nimblecas.space_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_arguments;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.space_plot;
import nimblecas.function_arguments;

namespace nimblecas {

namespace {

using space_plot::Vec3;

auto place_of(const Value& v) -> std::optional<Vec3> {
    if (const auto list = Conversion<std::array<double, 3>>::from(v)) {
        return Vec3{list->at(0), list->at(1), list->at(2)};
    }
    const auto x = member_as<double>(v, "x");
    const auto y = member_as<double>(v, "y");
    const auto z = member_as<double>(v, "z");
    return x && y && z ? std::optional{Vec3{*x, *y, *z}} : std::nullopt;
}
auto box_of(const Value& v) -> std::optional<space_plot::Box3> {
    const auto list = Conversion<std::array<Value, 2>>::from(v);
    const auto lo = list ? std::optional{list->at(0)} : member_as<Value>(v, "lo");
    const auto hi = list ? std::optional{list->at(1)} : member_as<Value>(v, "hi");
    const auto low = lo ? place_of(*lo) : std::nullopt;
    const auto high = hi ? place_of(*hi) : std::nullopt;
    return low && high ? std::optional{space_plot::Box3{*low, *high}} : std::nullopt;
}

auto space_point(const std::vector<PointFunction>& parts, std::span<const double> at) -> Vec3 {
    return {parts.at(0)(at), parts.at(1)(at), parts.at(2)(at)};
}

}  // namespace

auto Conversion<space_plot::Scalar3>::from(const Value& v) -> std::optional<space_plot::Scalar3> {
    const auto box = member_as<Value>(v, "box").and_then(box_of);
    const auto counts = member_as<std::array<std::size_t, 3>>(v, "counts");
    if (auto values = member_as<std::vector<double>>(v, "values"); values && box && counts) {
        space_plot::Volume volume{*box, *counts, std::move(*values)};
        const auto& [nx, ny, nz] = volume.counts;
        const bool good = nx >= 2 && ny >= 2 && nz >= 2 && nx <= space_plot::kMaxVolumePoints / ny && nx * ny <= space_plot::kMaxVolumePoints / nz &&
                          volume.values.size() == nx * ny * nz;
        return good ? std::optional<space_plot::Scalar3>{[volume = std::move(volume)](Vec3 p) { return volume.between(p); }} : std::nullopt;
    }
    return point_functions(v, 1, 3).transform([](std::vector<PointFunction> f) -> space_plot::Scalar3 {
        return [f = std::move(f.front())](Vec3 p) { return f(std::array{p.x, p.y, p.z}); };
    });
}

auto Conversion<space_plot::VectorField3>::from(const Value& v) -> std::optional<space_plot::VectorField3> {
    const auto box = member_as<Value>(v, "box").and_then(box_of);
    const auto counts = member_as<std::array<std::size_t, 3>>(v, "counts");
    if (const auto given = member_as<std::vector<Value>>(v, "vectors"); given && box && counts) {
        std::vector<Vec3> vectors;
        for (const Value& one : *given) {
            const auto p = place_of(one);
            if (!p) {
                return std::nullopt;
            }
            vectors.push_back(*p);
        }
        const auto field = space_plot::sampled_field(*box, *counts, vectors);
        return field ? std::optional{*field} : std::nullopt;
    }
    return point_functions(v, 3, 3).transform([](std::vector<PointFunction> f) -> space_plot::VectorField3 {
        return [f = std::move(f)](Vec3 p) { return space_point(f, std::array{p.x, p.y, p.z}); };
    });
}

auto Conversion<space_plot::Curve3>::from(const Value& v) -> std::optional<space_plot::Curve3> {
    return point_functions(v, 3, 1).transform([](std::vector<PointFunction> f) -> space_plot::Curve3 {
        return [f = std::move(f)](double t) { return space_point(f, std::array{t}); };
    });
}

auto Conversion<space_plot::Patch3>::from(const Value& v) -> std::optional<space_plot::Patch3> {
    return point_functions(v, 3, 2).transform([](std::vector<PointFunction> f) -> space_plot::Patch3 {
        return [f = std::move(f)](double a, double b) { return space_point(f, std::array{a, b}); };
    });
}

auto Conversion<std::function<bool(Vec3)>>::from(const Value& v) -> std::optional<std::function<bool(Vec3)>> {
    return point_condition(v, 3).transform([](auto f) -> std::function<bool(Vec3)> {
        return [f = std::move(f)](Vec3 p) { return f(std::array{p.x, p.y, p.z}); };
    });
}

}  // namespace nimblecas
