// The surfaces of exact solids as meshes that nimblecas.space_plot draws.
// @author Olumuyiwa Oluwasanmi
//
// Apart from both, so that a change of the geometry compiles no plots.

export module nimblecas.solid_meshes;

import std;
import nimblecas.core;
import nimblecas.polyhedra;
import nimblecas.space_plot;

export namespace nimblecas::space_plot {

// The corners as doubles, with the faces of the solid. The errors are those of mesh_problem.
[[nodiscard]] auto polyhedron_mesh(const geometry::Polyhedron& solid) -> Result<Mesh>;

}  // namespace nimblecas::space_plot
