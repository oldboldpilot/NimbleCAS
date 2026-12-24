# `nimblecas.cayley_dickson` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/cayley_dickson/cayley_dickson.cppm`, `src/cayley_dickson/cayley_dickson.cpp`

Cayley-Dickson algebras over `BigRational` (exact), `double` (numerical), and `Expr` (symbolic): complex numbers, quaternions, octonions, sedenions, and higher algebras of dimension 2^n, with custom gamma parameters, split forms, and generalized squares. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`quaternion`](quaternion.md), [`symbolic`](symbolic.md).

```cpp
import nimblecas.cayley_dickson;
```

Symbolic coefficients need `import nimblecas.cayley_dickson.symbolic;`. The conversions from and to the types of
[`nimblecas.quaternion`](quaternion.md) are in `nimblecas.cayley_dickson.quaternion`. So only their users depend on those modules.
The concept `CayleyDicksonScalar` asks `kCayleyDicksonScalar`.

## What is exact and what is not

- `CayleyDickson<BigRational>` is exact and unbounded; norms are given squared.
- `CayleyDickson<double>` is numerical with finite components. Sums and products are accurate to a few units in the last place of the product of the Euclidean lengths, not of each coefficient.
- `CayleyDickson<Expr>` expands expressions; two elements are equal exactly when their coefficients are equal polynomials.
- Double-precision results out of range are `overflow`; NaN or infinity from input is `domain_error`.
- `exp` and `power` refuse an angle above 2^20, where rounding loses the phase. In algebras with a positive gamma, `log`, `power`, `polar` and `evaluate` lose up to half of their digits near the null cone (norm 0); `exp` does not.
- From 4 steps on `d^-1 (d x)` is not `x`, so division solves a linear system; the exact one is limited to dimension `kMaxExactSolve`.

## Convention

The doubling formula with parameter gamma is: `(a, b)(c, d) = (a c + gamma conj(d) b, d a + b conj(c))`, with `conj(a, b) = (conj(a), -b)`.

The basis is `e_0 = 1`, `e_1 ... e_(N-1)` where `N = 2^n`. When doubling an algebra, the first half of the new basis is `(e_i, 0)` and the second half is `(0, e_i)`. Each basis element `e_i` satisfies `e_i e_j = factor e_(i XOR j)` for a rational `factor`. The unit added at step k (1 to n) is `e_(2^(k-1))` with square `gamma_k`.

For standard quaternions (all gamma = -1): the basis triple (e1, e2, e3) corresponds to (i, j, k) with products i j = k, j k = i, k i = j, and i^2 = j^2 = k^2 = -1.

For standard octonions, the seven multiplication triples are: (1,2,3), (1,4,5), (1,7,6), (2,4,6), (2,5,7), (3,4,7), (3,6,5), where `e_a e_b = e_c` holds in cyclic order with sign reversed on factor swap.

## API

### CayleyDicksonAlgebra

Factory and inspection. Dimension is 2^steps.

| Member | Behavior |
| :--- | :--- |
| `make(gammas)` | Construct from gamma parameters; `domain_error` if any gamma is 0 or steps exceed `kMaxSteps` |
| `standard(steps)` | All gamma = -1: complex numbers, quaternions, octonions, sedenions, ... |
| `split(steps)` | Last gamma = +1, others -1: split-complex, split-quaternions, ...; `domain_error` if 0 steps |
| `steps() dimension() gammas()` | number of doubling steps, 2^steps, and the gamma vector |
| `is_standard()` | every gamma = -1 |
| `is_definite()` | every gamma < 0: then x conj(x) > 0 for all nonzero real x |
| `basis_product(i, j)` | `BasisProduct` for `e_i e_j`; `domain_error` if index out of bounds |
| `basis_norm(i)` | `e_i conj(e_i)` as a `BigRational` |
| `multiplication_table()` | Full multiplication matrix; `not_implemented` above dimension `kMaxTableDimension` |
| `name()` | String name: "sedenions", "split-octonions", "Cayley-Dickson algebra (2, -3)", etc. |

### CayleyDickson\<S\>

Element creation and algebra. S must be `double`, `BigRational`, or `Expr`.

| Member | Behavior |
| :--- | :--- |
| `make(algebra, coefficients)` | Construct from vector of coefficients; `domain_error` if size != dimension |
| `basis(algebra, i)` | The basis element `e_i`; `domain_error` if i >= dimension |
| `scalar(algebra, value)` | The scalar `value e_0` |
| `join(a, b, gamma)` | Pair `(a, b)` as an element of the double by gamma; `domain_error` if algebras differ or gamma = 0 |
| `algebra() coefficients()` | Access the algebra and coefficient vector |
| `halves()` | Decompose as `(a, b)` for dimension > 1; `domain_error` for dimension 1 |
| `is_zero()` | True if all coefficients are 0 |
| `add(o) subtract(o) scale(s) negate()` | Pointwise arithmetic; `domain_error` if algebras differ |
| `conjugate()` | Recursive conjugate: `conj(a, b) = (conj(a), -b)` |
| `multiply(o)` | Cayley-Dickson product; O(N log N) for gamma ∈ {±1}, O(N^1.6) else; `not_implemented` for Expr above `kMaxSymbolicProduct` |
| `multiply_by_table(o)` | O(N^2) product via multiplication table |
| `trace() norm_squared()` | `x + conj(x)` and `x conj(x)`; both are scalars |
| `inner(o)` | Half the trace of `x conj(y)` |
| `inverse()` | `conj(x) / norm_squared`; `division_by_zero` where norm_squared = 0 |
| `divide_left(d) divide_right(d)` | Solve `d x = this` and `x d = this`; `d^-1 this` and `this d^-1` up to 3 steps, a linear system from 4 on; `not_implemented` there for BigRational above `kMaxExactSolve`, for double above `kMaxTableDimension` and for Expr |
| `pow(n)` | Integer power; `not_implemented` for BigRational if \|n\| > 4096, for double if \|n\| > 2^20, for Expr if \|n\| > 64 |
| `commutator(y)` | `x y - y x` |
| `associator(y, z)` | `(x y) z - x (y z)` |
| `left_alternator(y) right_alternator(y)` | `(x x) y - x (x y)` and `(y x) x - y (x x)` |
| `left_matrix() right_matrix()` | Coefficient matrices for `y -> x y` and `y -> y x`; `not_implemented` above `kMaxTableDimension` |

**double only** (see "What is exact and what is not" for limits):

| Member | Behavior |
| :--- | :--- |
| `norm()` | sqrt(norm_squared); `domain_error` if norm_squared < 0 |
| `plane()` | `ElementPlane::elliptic`, `hyperbolic`, or `parabolic` |
| `exp()` | Power series sum `x^k / k!` |
| `log()` | Principal logarithm in the plane of x, angle in [0, pi]; `domain_error` for 0 or where no logarithm exists |
| `power(t)` | `exp(t log x)` |
| `polar()` | `CayleyDicksonPolar`: modulus, angle, axis, and plane |
| `evaluate(f)` | Apply a function f with real Taylor coefficients, using the plane structure |
| `to_string()` | Print as "1 - 2 e3 + 1/2 e7" or "0" |

### BasisProduct

| Member | Type | Meaning |
| :--- | :--- | :--- |
| `factor` | BigRational | Coefficient of `e_index` in the product |
| `index` | size_t | Basis index of the result |

### CayleyDicksonPolar

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `plane` | ElementPlane | elliptic, hyperbolic, or parabolic |
| `modulus` | double | Magnitude; sign follows x0 in hyperbolic case |
| `angle` | double | Phase: [0, pi] elliptic, >= 0 hyperbolic, largest \|X_i / x0\| parabolic |
| `axis` | CayleyDickson\<double\> | Unit vector with square matching plane type, or zero if none exists |

### ElementPlane

| Value | Meaning |
| :--- | :--- |
| `elliptic` | axis^2 = -1 |
| `hyperbolic` | axis^2 = +1 |
| `parabolic` | axis^2 = 0 (dual numbers) |

### Constants

| Name | Value | Meaning |
| :--- | :--- | :--- |
| `kMaxSteps` | 12 | Maximum doubling steps; dimension 2^12 = 4096 |
| `kMaxTableDimension` | 256 | Maximum dimension for multiplication tables and matrices |
| `kMaxExactSolve` | 64 | Maximum dimension for exact linear solve (BigRational) |
| `kMaxSymbolicProduct` | 64 | Maximum dimension for symbolic products |

### Conversions

| Function | Behavior |
| :--- | :--- |
| `as_cayley_dickson(Quaternion<BigRational>)` | Convert from `nimblecas.quaternion` |
| `as_cayley_dickson(Quaternion<double>)` | Convert from `nimblecas.quaternion` |
| `as_cayley_dickson(Octonion)` | Convert from `nimblecas.quaternion` |
| `as_quaternion(CayleyDickson<BigRational>)` | Convert to quaternion; `domain_error` unless algebra is quaternions with gamma = -1 |
| `as_quaternion(CayleyDickson<double>)` | Convert to quaternion; `domain_error` unless algebra is quaternions with gamma = -1 |
| `as_octonion(CayleyDickson<BigRational>)` | Convert to octonion; `domain_error` unless algebra is octonions with all gamma = -1 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A gamma is 0; more than `kMaxSteps` steps; NaN or infinity given; the wrong number of coefficients; elements of different algebras; an index not below the dimension; `norm` where `norm_squared` is negative; `log`, `power` and `polar` where the plane of x holds no logarithm; conversion from another algebra |
| `division_by_zero` | `inverse` and negative powers where `norm_squared` is 0; `divide_left` and `divide_right` by a zero divisor; 0 to a negative `power` |
| `overflow` | Double result out of range |
| `not_implemented` | Multiplication table above dimension `kMaxTableDimension`; `multiply(Expr)` above `kMaxSymbolicProduct`; `pow(n)` with \|n\| > limit; `divide_left()` or `divide_right()` above dimension limits; `exp()` with phase angle > 2^20 and multiple nonzero components; `log()` near null cone in an indefinite algebra; `power(t)` with angle > 2^20 |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.railway;

using E = CayleyDickson<BigRational>;
const auto product = CayleyDicksonAlgebra::standard(4).and_then([](const CayleyDicksonAlgebra& sedenions) {
    const auto unit = [&](std::size_t i) { return E::basis(sedenions, i); };
    const auto x = zip_results(unit(1), unit(10)).and_then([](const auto& e) { return std::get<0>(e).add(std::get<1>(e)); });
    const auto y = zip_results(unit(15), unit(4)).and_then([](const auto& e) { return std::get<0>(e).subtract(std::get<1>(e)); });
    return zip_results(x, y).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
});
// (e1 + e10)(e15 - e4) = 0: the sedenions have zero divisors. product.transform(&E::is_zero) holds true.
```
