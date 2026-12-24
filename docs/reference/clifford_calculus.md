# `nimblecas.clifford_calculus` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/clifford_calculus/clifford_calculus.cppm`, `src/clifford_calculus/clifford_calculus.cpp`

Calculus of functions with values in a Clifford algebra: the vector derivative (Dirac operator), monogenic functions, differential forms with a constant metric, and integrals over Grassmann variables. Functions are elements with Expr coefficients in the coordinates x_1 .. x_n. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`forms`](forms.md), [`symbolic`](symbolic.md), [`tensor_algebra`](tensor_algebra.md).

```cpp
import nimblecas.clifford_calculus;
```

## What is exact and what is not

All operations are symbolic. Coefficients are expanded, so for polynomials a result is 0 exactly when it should be. For other functions a coefficient that is 0 may be left in another form; `is_monogenic` decides that with a proof or says that it is undecided.

## Conventions

For a function f in coordinates x_1 .. x_n the point is sum_k x_k e_k. The reciprocal vectors are e^i = sum_j (g^{-1})_{ij} e_j with e^i . e_k = 1 for i = k and 0 else. The vector derivative is D = sum_i e^i d/dx_i; the right vector derivative is F D = sum_i dF/dx_i e^i. In Euclidean space D D is the Laplacian. The codifferential of a form is delta w = -sum_i dx_i ⌋ dw/dx_i, the adjoint of the exterior derivative d. For forms, dx_i . dx_j = (g^{-1})_{ij}: a form is an element of the algebra of g^{-1}, with dx_k for e_k.

## API

| Name | Type and meaning |
| :--- | :--- |
| `vector_derivative(f, names)` | Result\<CliffordElement\<Expr\>\>; D f = sum_i e^i df/dx_i |
| `right_vector_derivative(f, names)` | Result\<CliffordElement\<Expr\>\>; f D = sum_i df/dx_i e^i |
| `vector_derivative_parts(f, names)` | Result\<DerivativeParts\>; the decomposition D f = inner + outer; inner is the divergence (grade-lowering), outer is the curl (grade-raising) |
| `clifford_laplacian(f, names)` | Result\<CliffordElement\<Expr\>\>; D D f = sum_i,j (g^{-1})_{ij} d^2 f / dx_i dx_j |
| `is_monogenic(f, names)` | Result\<Proof\>; whether D f = 0; Proof::yes and Proof::no are proofs, Proof::undecided is neither |
| `monogenic_extension(f, names)` | Result\<CliffordElement\<Expr\>\>; the monogenic function that is f when x_1 = 0, by the extension of Cauchy and Kovalevskaya; f must not contain x_1 and must be a polynomial of degree at most 20 in the other variables |
| `clifford_of_form(w, g)` | Result\<CliffordElement\<Expr\>\>; the form w as an element of the algebra of g^{-1}, with dx_k for e_k |
| `forms_of_clifford(a, names)` | Result\<std::vector\<DifferentialForm\>\>; the components of each grade from 0 to n |
| `constant_metric_hodge_star(w, g)` | Result\<DifferentialForm\>; the Hodge star with u ^ *w = \<u, w\> sqrt\|det g\| dx_1 ^ .. ^ dx_n; not_implemented where \|det g\| is not the square of a rational number |
| `constant_metric_codifferential(w, g)` | Result\<DifferentialForm\>; delta w = -sum_i dx_i ⌋ dw/dx_i, the adjoint of the exterior derivative d |
| `kaehler_dirac_operator(a, names)` | Result\<CliffordElement\<Expr\>\>; sum_i e_i da/dx_i, the operator of Kaehler and Dirac; for elements made by clifford_of_form it equals d - delta, and its square is the Laplacian of the metric. It is the vector derivative for orthogonal generators with the squares 1, not for others |
| `grassmann_derivative(f, k)` | Result\<CliffordElement\<S\>\>; the derivative by e_k from the left; takes e_k ^ A + B with A and B without e_k to A |
| `berezin_integral(f)` | Result\<S\>; the integral of Berezin: the coefficient of e_1 ^ .. ^ e_n; for exp(A) where A is sum over i < j of a_{ij} e_i ^ e_j, this is the Pfaffian |
| `outer_exponential(f)` | Result\<CliffordElement\<S\>\>; the sum of the outer powers f ^ .. ^ f / k!, which terminates; f must have no part of grade 0 |
| `CoordinateNames` | std::vector\<std::string\>; one name for each generator |
| `DerivativeParts.inner` | CliffordElement\<Expr\>; the divergence part (grade-lowering) |
| `DerivativeParts.outer` | CliffordElement\<Expr\>; the curl part (grade-raising) |
| `ConstantMetric` | std::vector\<std::vector\<BigRational\>\>; g_{ij} by rows; the squares of the coordinate vectors |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Another number of names than generators, or equal names; det g = 0 where reciprocal vectors or the inverse metric are needed; a form of another size than the metric; `grassmann_derivative` for k outside 1 .. n; `monogenic_extension` of a function that contains x_1, or where e^1 has the square 0; `outer_exponential` of an f with a part of grade 0 |
| `not_implemented` | `constant_metric_hodge_star` where \|det g\| is not the square of a rational number; `monogenic_extension` where f is not a polynomial of degree at most 20 |
| `overflow` | A rational number of the form does not fit the 64-bit rational numbers of Expr |

## Example

```cpp
import nimblecas.clifford_algebra;
import nimblecas.symbolic;

const CoordinateNames names{"x", "y", "z"};
const auto f = CliffordAlgebra::make({3, 0, 0})
    .and_then([](const CliffordAlgebra& a) { return CliffordElement<Expr>::from_terms(a, {{0U, Expr::symbol("y")}}); })
    .and_then([&](const CliffordElement<Expr>& y) { return monogenic_extension(y, names); });
const auto proof = f.and_then([&](const CliffordElement<Expr>& m) { return is_monogenic(m, names); });
// f is y - x e1 e2, the variable of Fueter; proof is Proof::yes.
```
