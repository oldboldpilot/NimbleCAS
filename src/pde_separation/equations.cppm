// Separation of variables: a partial differential equation as ordinary ones.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.pde_separation.equations;

import std;
import nimblecas.core;
import nimblecas.pde_analysis;

export namespace nimblecas {

// u = product of f_i(x_i). The ordinary equation for f_i is written with the unknown f in the variable x_i.
struct SeparatedEquations {
    std::vector<Pde> factors;             // in the order in which the variables separate
    std::vector<std::string> constants;  // of separation: k1, k2, .., one less than the variables
};
// Every solution set of the factors for common constants gives a solution. For a linear homogeneous equation,
// where after division by u and multiplication by 1/c for a coefficient c the terms split variable by variable.
// domain_error for one variable, or when F contains f or a name k1, k2, ..; not_implemented when no such split
// is found, which does not prove that there is none.
[[nodiscard]] auto separate_variables(const Pde& pde) -> Result<SeparatedEquations>;

}  // namespace nimblecas
