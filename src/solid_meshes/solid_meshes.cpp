// Implementation of nimblecas.solid_meshes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.solid_meshes;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.polyhedra;
import nimblecas.space_plot;

namespace nimblecas::space_plot {

auto polyhedron_mesh(const geometry::Polyhedron& solid) -> Result<Mesh> {
    return try_transform(solid.corners,
                         [](const auto& c) {
                             return zip_results(c.x.approximate(), c.y.approximate(), c.z.approximate())
                                 .transform(unpacked([](double x, double y, double z) { return Vec3{x, y, z}; }));
                         })
        .and_then([&](std::vector<Vec3> corners) -> Result<Mesh> {
            Mesh out{std::move(corners), solid.faces, {}, {}};
            if (const auto bad = mesh_problem(out)) {
                return make_error<Mesh>(*bad);
            }
            return out;
        });
}

}  // namespace nimblecas::space_plot
