# `nimblecas.surfaces` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/surfaces/surfaces.cppm`, `src/surfaces/surfaces.cpp`

Classification of closed surfaces, finitely presented groups under a budget, and the integer
invariants of lens spaces, surgeries and 4-manifold forms.

```cpp declaration
import nimblecas.surfaces;
using namespace nimblecas::topology;
```

## Limits

- Triviality of a finitely presented group is undecidable. `triviality` and `simply_connected`
  answer `trivial`, `nontrivial` or `undecided`; `group_order` returns no value when the cosets
  run out, which always happens for an infinite group. `undecided` says nothing either way.
- Nontriviality is proved by the abelianization or by a finite order above 1. An infinite or
  large perfect group stays `undecided`.
- `group_order` returns `not_implemented` for more than 100 generators after simplification or a
  budget above 1,000,000.
- `tietze_simplify` does not find a smallest presentation, and the isomorphism of groups is not
  decided.
- `classify_form` handles indefinite unimodular forms (Serre's theorem). Definite forms are not
  determined by rank, signature and parity: `not_implemented`.
- `form_invariants` describes a form; whether a smooth or topological 4-manifold realizes it is
  not examined.
- `lens_space_complex` gives the cellular chain complex with integer coefficients. Cup products,
  linking forms and the classification of lens spaces up to homotopy or homeomorphism are not
  implemented.

## API

| Name | Result |
| :--- | :--- |
| `classify_surface(complex)` | Orientability, genus or crosscaps, Euler characteristic. |
| `classify_edge_word(word)` | The same for a polygon with its sides identified in pairs. |
| `edge_word_group(word)` | The fundamental group of that surface. |
| `edge_path_group(complex, preferred)` | The fundamental group of a connected complex. |
| `van_kampen(a, b, images_a, images_b)` | The amalgamated product. |
| `abelianization`, `tietze_simplify`, `group_order`, `triviality`, `simply_connected` | Questions about a presentation. |
| `lens_space_complex(p, dimension)` | One cell per dimension. |
| `linking_matrix(link, framings)`, `surgery_homology(matrix)` | Integral surgery on a framed link. |
| `form_invariants`, `classify_form`, `e8_form`, `hyperbolic_form`, `direct_sum` | Integral symmetric bilinear forms. |

## Types

| Name | Meaning |
| :--- | :--- |
| `SurfaceType` | `orientable`, `genus` (handles when orientable, crosscaps when not), `euler_characteristic`, and `to_string()` (for example "torus"). Returned by `classify_surface` and `classify_edge_word`. |
| `Presentation` | `generators` (numbered 1 to `generators`) and `relators` (words; a negative letter is an inverse). |
| `AbelianGroup` | `rank`, and `torsion` (invariant factors, each dividing the next). `is_trivial()` is true for rank 0 with no torsion. `to_string()` gives the form. Returned by `abelianization`. |
| `EdgePathGroup` | `presentation`, `generator_edges` (edge i goes with generator i + 1, lower vertex first) and `tree` (a spanning tree of the 1-skeleton). Returned by `edge_path_group`. |
| `FormInvariants` | `rank` (the size of the matrix), `positive`, `negative`, `signature`, `even` (every x.x is even), `unimodular`, `determinant`, and `definite()`. Returned by `form_invariants`. Domain error when the matrix is not symmetric. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Not a closed surface, a bad word or letter, a complex that is empty or not connected, an asymmetric matrix, a wrong number of framings, an even lens dimension or `p = 0`. |
| `not_implemented` | Past the size limits, or a form that is definite or not unimodular. |

## Example

```cpp
classify_edge_word({1, 2, -1, 2})->to_string();              // "Klein bottle"
group_order({2, {{1, 1}, {2, 2, 2}, {1, 2, 1, 2}}});         // 6
classify_form(hyperbolic_form());                            // "1 H"
(*surgery_homology(e8_form()))[1].to_string();               // "0"
```

`tests/surfaces_tests.cpp` takes its values from Hatcher, *Algebraic Topology*, and Milnor and
Husemoller, *Symmetric Bilinear Forms*. `tests/fuzz/surfaces_fuzz.cpp` checks polygon words
against triangulations of the glued polygon, H_1 against the abelianized fundamental group,
Tietze moves against homomorphism counts, van Kampen against the group of the union, and forms
under changes of basis.
