// Implementation of nimblecas.solid_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.solid_arguments;

import std;
import nimblecas.core;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.library;
import nimblecas.polyhedra;
import nimblecas.root_arguments;

namespace nimblecas {

namespace {

constexpr auto kSolids = std::to_array<std::pair<std::string_view, geometry::UniformSolid>>(
    {{"tetrahedron", geometry::UniformSolid::tetrahedron},
     {"cube", geometry::UniformSolid::cube},
     {"octahedron", geometry::UniformSolid::octahedron},
     {"dodecahedron", geometry::UniformSolid::dodecahedron},
     {"icosahedron", geometry::UniformSolid::icosahedron},
     {"truncated_tetrahedron", geometry::UniformSolid::truncated_tetrahedron},
     {"cuboctahedron", geometry::UniformSolid::cuboctahedron},
     {"truncated_cube", geometry::UniformSolid::truncated_cube},
     {"truncated_octahedron", geometry::UniformSolid::truncated_octahedron},
     {"rhombicuboctahedron", geometry::UniformSolid::rhombicuboctahedron},
     {"truncated_cuboctahedron", geometry::UniformSolid::truncated_cuboctahedron},
     {"icosidodecahedron", geometry::UniformSolid::icosidodecahedron},
     {"truncated_dodecahedron", geometry::UniformSolid::truncated_dodecahedron},
     {"truncated_icosahedron", geometry::UniformSolid::truncated_icosahedron},
     {"rhombicosidodecahedron", geometry::UniformSolid::rhombicosidodecahedron},
     {"truncated_icosidodecahedron", geometry::UniformSolid::truncated_icosidodecahedron}});

}  // namespace

auto Conversion<geometry::Polyhedron>::from(const Value& v) -> std::optional<geometry::Polyhedron> {
    const auto name = Conversion<std::string>::from(v).value_or("");
    if (const auto kind = std::ranges::find(kSolids, name, &std::pair<std::string_view, geometry::UniformSolid>::first); kind != kSolids.end()) {
        const auto out = geometry::uniform_solid(kind->second);
        return out ? std::optional{*out} : std::nullopt;
    }
    using Corner = std::array<RootSum, 3>;
    const auto corners = member_as<std::vector<Value>>(v, "corners");
    auto faces = member_as<std::vector<std::vector<std::size_t>>>(v, "faces");
    if (!corners || !faces || !has_only_members(v, {"corners", "faces"})) {
        return std::nullopt;
    }
    geometry::Polyhedron out;
    for (const Value& c : *corners) {
        if (const auto listed = Conversion<Corner>::from(c)) {
            const auto& [x, y, z] = *listed;
            out.corners.push_back({x, y, z});
            continue;
        }
        const auto x = member_as<RootSum>(c, "x");
        const auto y = member_as<RootSum>(c, "y");
        const auto z = member_as<RootSum>(c, "z");
        if (!x || !y || !z) {
            return std::nullopt;
        }
        out.corners.push_back({*x, *y, *z});
    }
    const bool good = std::ranges::all_of(*faces | std::views::join, [&](std::size_t k) { return k < out.corners.size(); });
    out.faces = std::move(*faces);
    return good ? std::optional{std::move(out)} : std::nullopt;
}
auto Conversion<geometry::Polyhedron>::to(const geometry::Polyhedron& x) -> Value {
    List corners;
    for (const auto& c : x.corners) {
        corners.push_back(Value{List{Conversion<RootSum>::to(c.x), Conversion<RootSum>::to(c.y), Conversion<RootSum>::to(c.z)}});
    }
    return Value{Record{{"corners", Value{std::move(corners)}}, {"faces", Conversion<std::vector<std::vector<std::size_t>>>::to(x.faces)}}};
}

}  // namespace nimblecas
