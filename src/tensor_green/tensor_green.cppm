// NimbleCAS Green tensors of elasticity and of slow flow: Kelvin, Stokes, Brinkman, Oseen, elastic waves, and three half spaces.
// @author Olumuyiwa Oluwasanmi
//
// Convention: G_ij(x) is the component i of the displacement or velocity at x for a unit force in the direction j at the origin (or at the
// source), so that L G = delta I with the operator L that is written at each function. The dimension is the size of x: 2 to 98 where nothing
// else is said. In the plane the tensors grow like log(r) at infinity, and a constant times I may be added.
//
// The tensors come from the scalar kernels of nimblecas.free_green in n, n + 2 and n + 4 dimensions. Sources: Love, Mathematical Theory
// of Elasticity (4th ed.), chapters 8 and 13; Kim and Karrila, Microhydrodynamics, chapters 2, 6 and 12; Blake, Proc. Camb. Phil. Soc. 70 (1971)
// 303; Oseen, Neuere Methoden und Ergebnisse in der Hydrodynamik (1927); Johnson, Contact Mechanics, chapter 3; Mindlin, Physics 7 (1936)
// 195; Melan, Z. Angew. Math. Mech. 12 (1932) 343; Telles and Brebbia, Int. J. Solids Struct. 17 (1981) 1149.
//
// Errors: domain_error for x = 0, numbers that are not finite, moduli that are not positive, Poisson's ratio outside (-1, 1/2], and other
// dimensions; overflow for a value beyond double; not_implemented where the functions of Bessel lose their digits.

export module nimblecas.tensor_green;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas::green {

using Vector = std::span<const double>;

// -m Laplacian(u) - (lambda + m) grad div u, with the shear modulus m > 0 and Poisson's ratio (1/2: incompressible). In two dimensions
// that is plane strain; plane stress has poisson / (1 + poisson) instead.
struct ElasticSolid {
    double shear = 1.0;
    double poisson = 0.25;
};
[[nodiscard]] auto kelvin_tensor(const ElasticSolid& solid, Vector x) -> Result<RealMatrix>;
// The traction on a surface with this unit normal at x, component i for the force j at the origin: over a closed surface around the origin, with
// the normal outward, its integral is -I. In 2 and 3 dimensions. For poisson = 1/2 this is the stress of the flow of Stokes.
[[nodiscard]] auto traction_tensor(double poisson, Vector x, Vector normal) -> Result<RealMatrix>;
// The same solid with the density in time-harmonic motion: L u - density frequency^2 u, outgoing for exp(-i w t).
[[nodiscard]] auto elastic_wave_tensor(const ElasticSolid& solid, double density, double frequency, Vector x) -> Result<ZMatrix>;

// -viscosity Laplacian(u) + grad p with div u = 0. The pressure p_j = x_j / (area of the unit sphere r^n) is that of all flows below too.
[[nodiscard]] auto stokes_tensor(double viscosity, Vector x) -> Result<RealMatrix>;
[[nodiscard]] auto stokes_pressure(Vector x) -> Result<std::vector<double>>;
// -viscosity Laplacian(u) + drag u + grad p: a porous medium, or for drag = -i w density an oscillating flow. For small drag the difference of two
// kernels loses digits like viscosity / (|drag| r^2).
[[nodiscard]] auto brinkman_tensor(double viscosity, std::complex<double> drag, Vector x) -> Result<ZMatrix>;
// -viscosity Laplacian(u) + density (stream . grad) u + grad p in 2 and 3 dimensions, for a stream that is not 0. In the plane the digits lost for a slow
// stream are like viscosity / (density |stream| r).
[[nodiscard]] auto oseen_tensor(double viscosity, double density, Vector stream, Vector x) -> Result<RealMatrix>;

// The flow of Stokes over the wall x_3 = 0 with u = 0 there, for x and source above it (three dimensions).
[[nodiscard]] auto wall_stokes_tensor(double viscosity, Vector x, Vector source) -> Result<RealMatrix>;
// The solid x_3 > 0 whose surface is free but for a force at the origin on it: Boussinesq for j = 3, Cerruti for j = 1, 2.
[[nodiscard]] auto surface_load_tensor(const ElasticSolid& solid, Vector x) -> Result<RealMatrix>;
// The same solid, x_n > 0 with a free surface, and the force inside at `source`: Mindlin in three dimensions, Melan in two (plane strain; a constant times I may be
// added). G_ij(x, source) = G_ji(source, x). x and source may lie on the surface.
[[nodiscard]] auto half_space_tensor(const ElasticSolid& solid, Vector x, Vector source) -> Result<RealMatrix>;

}  // namespace nimblecas::green
