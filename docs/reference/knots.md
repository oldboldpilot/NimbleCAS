# `nimblecas.knots` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/knots/knots.cppm`, `src/knots/knots.cpp`

Exact invariants of knots and links given as planar diagram codes or braid words.

```cpp declaration
import nimblecas.knots;
using namespace nimblecas::topology;
```

## Conventions

- `X[i, j, k, l]` lists the four edges of a crossing counterclockwise from the incoming lower one,
  as in the Knot Atlas. The crossing is positive when the upper strand runs `l -> j`.
- In a braid word `+i` is the positive crossing of strands `i` and `i + 1`.
- `t^-1 V(L+) - t V(L-) = (t^1/2 - t^-1/2) V(L0)`, `V(unknot) = 1`. Polynomials in `t^1/2` are
  returned in `s = t^1/2`.
- `v^-1 P(L+) - v P(L-) = z P(L0)` for HOMFLY-PT.
- Positive knots have negative signature (the right-handed trefoil has -2), as in Lickorish.
  Tables that use the opposite sign differ from this.

## Limits

- At most `kMaxCrossings` (200) crossings. The Kauffman bracket is refused when more than
  `kMaxBracketStates` partial smoothings are alive.
- `homfly_polynomial` takes a braid word on at most `kMaxHomflyStrands` (7) strands. It does not
  take a PD code: the conversion of a diagram to a braid is not implemented. So
  `seifert_matrix` likewise takes a braid word.
- A PD code does not orient a component that only passes over. `from_pd` chooses; `sign` and
  `seifert_circles` depend on the choice, the link invariants do not.
- `genus_bounds` gives bounds, not the genus, and is for knots.
- The equivalence of knots is not decided.

## API

| Name | Result |
| :--- | :--- |
| `Link::from_pd(crossings, free_loops)`, `Link::from_braid(word, strands)` | A validated diagram: every edge twice, consistent orientation, planar. |
| `components`, `sign`, `writhe`, `linking_number`, `seifert_circles`, `mirror`, `pd`, `free_loops`, `crossings` | Data of the diagram. |
| `kauffman_bracket(link)`, `jones_polynomial(link)` | In `A`, and in `s`. |
| `alexander_polynomial(link)` | By Fox calculus, symmetrized; 1 at `t = 1` for a knot, fixed up to sign for a link. |
| `signature(link)`, `determinant(link)` | Goeritz matrix with the Gordon–Litherland correction. |
| `seifert_matrix(word, strands)` | Of the closed braid's surface, after J. Collins. |
| `genus_bounds(link)` | Half the breadth of the Alexander polynomial, and Seifert's algorithm. |
| `wirtinger_presentation(link)` | The group of the complement. |
| `homfly_polynomial(word, strands)` | Ocneanu's trace on the Hecke algebra. |
| `LaurentPolynomial` | `monomial`, `add`, `multiply`, `is_zero`, `at_unit`, `to_string`. |

## Types

| Name | Meaning |
| :--- | :--- |
| `HomflyPolynomial` | `terms`, a map from (a, b) to the coefficient of v^a z^b, in the convention v^-1 P(L+) - v P(L-) = z P(L0) with P(unknot) = 1. Returned by `homfly_polynomial`. |
| `GenusBounds` | `lower` (half the breadth of the Alexander polynomial) and `upper` (the genus of the surface given by Seifert's algorithm on the diagram). Returned by `genus_bounds`; knots only. |
| `KnotGroup` | `generators` and `relators`: a presentation, from `wirtinger_presentation`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A bad PD code or braid word, the empty link, a crossing or component out of range, genus of a link. |
| `not_implemented` | Past the limits above. |

## Example

```cpp
const auto trefoil = Link::from_braid({1, 1, 1}, 2);
jones_polynomial(*trefoil)->to_string("s");    // "s^2 + s^6 - s^8"
signature(*trefoil);                           // -2
homfly_polynomial({1, 1, 1}, 2)->to_string();  // "2v^2 + v^2z^2 - v^4"
```

`tests/knots_tests.cpp` checks values from the Knot Atlas. `tests/fuzz/knots_fuzz.cpp` checks
invariance under braid relations, Markov moves and kinks, Fox calculus against the Seifert
matrix, the Goeritz signature against `V + V^T`, the state sum against HOMFLY-PT, the skein
relations, and linking numbers against the permutation of the braid.
