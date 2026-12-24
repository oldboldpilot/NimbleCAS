// Fuzz tests for nimblecas.solid_meshes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A mesh has the corners and the faces of its solid.

import std;
import nimblecas.core;
import nimblecas.polyhedra;
import nimblecas.space_plot;
import nimblecas.solid_meshes;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto keeps_the_faces(std::int64_t n, std::int64_t broken) -> fuzz::Verdict {
    return geometry::uniform_solid(static_cast<geometry::UniformSolid>(n))
        .transform([&](geometry::Polyhedron solid) -> fuzz::Verdict {
            const auto mesh = space_plot::polyhedron_mesh(solid);
            const bool good = mesh.transform([&](const space_plot::Mesh& m) { return m.vertices.size() == solid.corners.size() && m.faces == solid.faces; }).value_or(false);
            // A face with a corner that is not there is refused.
            solid.faces.at(static_cast<std::size_t>(broken) % solid.faces.size()).front() = solid.corners.size();
            return good && !space_plot::polyhedron_mesh(solid) ? fuzz::pass() : fuzz::Verdict{"another mesh"};
        })
        .value_or("no solid");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("fuzz: nimblecas.solid_meshes", 40)
        .law("polyhedron_mesh", keeps_the_faces, fuzz::integers(0, 7), fuzz::integers(0, 1000))  // the larger ones take exact arithmetic of seconds
        .run();
}
