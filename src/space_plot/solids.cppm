// Meshes of exact polyhedra.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.space_plot.solids;

import std;
import nimblecas.core;
import nimblecas.polyhedra;
import nimblecas.space_plot;

export namespace nimblecas::space_plot {

// The corners as doubles, with the same faces.
[[nodiscard]] auto polyhedron_mesh(const geometry::Polyhedron& solid) -> Result<Mesh>;

}  // namespace nimblecas::space_plot
