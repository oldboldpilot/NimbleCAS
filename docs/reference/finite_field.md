# nimblecas.finite_field

Finite fields GF(p^n) and polynomials over them: arithmetic, Frobenius, trace, norm, orders,
primitive elements, logarithms, minimal polynomials, and complete factorization. Namespace
`nimblecas::gf`. Everything is exact.

## Representation

A field is F_p[x]/(m) with m monic irreducible of degree n. `Element` is the vector of its n
coefficients, constant term first; its **index** is the integer sum c_i p^i. A polynomial over the
field (`FieldPoly`) is a vector of elements, constant term first, with no leading zeros.

Elements carry no field. A function rejects an element of the wrong length or with a coefficient not
below p, but cannot tell apart two fields with the same p and n.

`Field::extension(p, n)` takes the first irreducible x^n + t(x), with t of index 1, 2, ... up to
8n + 64, and otherwise (large p) the first irreducible of a fixed pseudorandom sequence. This is
**not** the Conway polynomial. It gives x^8+x^4+x^3+x+1, the AES modulus, for GF(2^8). Use
`Field::with_modulus` for any other.

## Limits

| Limit | Value |
| :--- | :--- |
| Characteristic p | a prime below 2^32 |
| Extension degree n | 1 to 128 |
| Polynomial degree | 512 |
| Orders, primitive elements, logarithms | p^n - 1 must factor into proved primes; a cyclotomic factor above 2^400 is not attempted |
| `discrete_log` | the order of the base has no prime factor above 2^36 |
| `primitive_element` | 100000 candidates |


## API

### Field (`Field`)

| Name | Parameters and result |
| :--- | :--- |
| `Field::extension(p, n)` | GF(p^n) with the default modulus (see Representation). `p` is prime, `n` is at least 1. |
| `Field::with_modulus(p, modulus)` | GF(p^n) with the given modulus: its n + 1 coefficients, constant term first, the last one 1. |
| `characteristic()` | The prime p. |
| `degree()` | The extension degree n. |
| `modulus()` | The modulus coefficients, constant term first. |
| `order()` | The field size p^n, as a `BigInt`. |
| `zero()`, `one()` | The zero and identity elements. |
| `generator()` | The class of x: a root of the modulus. It is not necessarily primitive. |
| `from_integer(v)` | The element v mod p, for an integer `v`. |
| `from_index(i)` | The element of index `i`, a `BigInt` from 0 to p^n - 1. |
| `index_of(a)` | The index of element `a`, as a `BigInt`. |
| `contains(a)` | True when `a` has n coefficients, each below p. Other functions use it to check their arguments. |
| `add(a, b)`, `subtract(a, b)`, `negate(a)`, `multiply(a, b)` | Field sum, difference, additive inverse and product. |
| `inverse(a)` | The multiplicative inverse of `a`. `division_by_zero` for 0. |
| `divide(a, b)` | a times the inverse of b. `division_by_zero` when b is 0. |
| `power(a, e)` | a^e for a `BigInt` exponent `e`, with 0^0 = 1. A negative `e` inverts `a` first. |
| `frobenius(a, k)` | a^(p^k); `k` defaults to 1. |
| `conjugates(a)` | The distinct images a, a^p, a^(p^2), ... |
| `trace(a)` | The trace of `a` down to F_p, as an integer. |
| `norm(a)` | The norm of `a` down to F_p, as an integer. |
| `minimal_polynomial(a)` | The monic minimal polynomial of `a` over F_p, constant term first. |
| `element_order(a)` | The multiplicative order of `a`, as a `BigInt`. |
| `is_primitive(a)` | True when `a` has order p^n - 1. |
| `primitive_element()` | The primitive element of least index. It searches the first 100000 candidates above F_p (above 1 when n = 1). |
| `discrete_log(base, a)` | The least e >= 0 with base^e = a, or nothing when `a` is proved not to be a power of `base`. Pohlig-Hellman. |

### Polynomials (`PolynomialRing`)

`PolynomialRing(field)` is built from a `Field`. Its `field()` accessor returns that field.

| Name | Parameters and result |
| :--- | :--- |
| `make(f)` | `f` with its leading zeros removed. It checks that every coefficient is a field element. |
| `from_integers(c)` | The polynomial with coefficients in F_p, given as integers (constant term first). |
| `add(f, g)`, `subtract(f, g)`, `multiply(f, g)` | Sum, difference and product. |
| `divide(f, g)` | The quotient and remainder (`PolyDivision`) of f by g. |
| `gcd(f, g)` | The monic greatest common divisor. It is zero only when both are zero. |
| `monic(f)` | f divided by its leading coefficient. |
| `derivative(f)` | The formal derivative. |
| `evaluate(f, x)` | The value of f at the field element `x`. |
| `power_mod(f, e, g)` | f^e mod g, for `e` at least 0 and g nonzero. |
| `is_irreducible(f)` | Whether f is irreducible, by Ben-Or's test. A constant is not irreducible. |
| `squarefree(f)` | Monic, pairwise coprime, squarefree factors g_i with multiplicity i (a list of `PolyFactor`). Their product of g_i^i is monic(f). |
| `distinct_degree(f)` | For a monic squarefree f, the product of its irreducible factors of each degree (a list of `DegreePart`). |
| `equal_degree(f, d)` | For a monic squarefree f whose irreducible factors all have degree d, the list of those factors (Cantor-Zassenhaus, with a fixed seed). |
| `factor(f)` | The complete factorization of f into monic irreducibles (`PolyFactorization`): the leading coefficient, and the factors with multiplicities. |
| `roots(f)` | The distinct roots of f in the field, by increasing index. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | p not prime; a modulus that is not monic and irreducible; a coefficient not below p; an element of the wrong length or with a coefficient out of range; the index of an element outside 0 to p^n - 1; the zero element as a discrete logarithm base; a negative exponent in `power_mod`; factoring or a monic of the zero polynomial; `squarefree` of zero; `distinct_degree` or `equal_degree` on a polynomial that is not monic and squarefree. |
| `division_by_zero` | The inverse of 0; division by 0 in `divide`, or by the zero polynomial in `PolynomialRing::divide`. |
| `overflow` | p at least 2^32, or n above 128 in `extension`; a polynomial degree above 512; a size above the limits. |
| `not_converged` | A group order that could not be factored (p^n - 1 with a cyclotomic factor above 2^400); `discrete_log` where the order of the base has a prime factor above 2^36; no primitive element among the first 100000 candidates. |

## Example

```cpp
import nimblecas.bigint;

const auto aes = gf::Field::extension(2, 8).value();
const auto a = aes.from_index(BigInt::from_i64(0x57)).value();
const auto b = aes.from_index(BigInt::from_i64(0x83)).value();
aes.index_of(aes.multiply(a, b).value());      // 0xc1 (FIPS 197)
aes.element_order(aes.generator());            // 51

const gf::PolynomialRing ring(aes);
ring.factor(ring.from_integers(std::array<std::int64_t, 3>{1, 1, 1}).value());  // two linear factors
```

## See also

- [`nimblecas.integers`](integers.md)
- [Documentation hub](../Index.md)
