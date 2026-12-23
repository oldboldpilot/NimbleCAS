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

The cost of polynomial arithmetic grows with the square of both degrees. Large degrees over large
extensions are slow.

## API

| Name | Purpose |
| :--- | :--- |
| `Field::extension`, `Field::with_modulus` | Checked construction. |
| `characteristic`, `degree`, `modulus`, `order`, `zero`, `one`, `generator`, `from_integer`, `from_index`, `index_of`, `contains` | The field and its elements. `generator` is the class of x, not necessarily primitive. |
| `add`, `subtract`, `negate`, `multiply`, `inverse`, `divide`, `power` | Arithmetic. |
| `frobenius`, `conjugates`, `trace`, `norm`, `minimal_polynomial` | Structure over F_p. |
| `element_order`, `is_primitive`, `primitive_element`, `discrete_log` | The multiplicative group. `primitive_element` is the one of least index. `discrete_log` answers nullopt only when the element is proved not to be a power of the base. |
| `PolynomialRing` | `make`, `from_integers`, `add`, `subtract`, `multiply`, `divide`, `gcd`, `monic`, `derivative`, `evaluate`, `power_mod`. |
| `PolynomialRing` factoring | `is_irreducible` (Ben-Or), `squarefree`, `distinct_degree`, `equal_degree` (Cantor-Zassenhaus, fixed seed), `factor`, `roots`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | p not prime; a modulus that is not monic irreducible; a wrong element; the order or logarithm base 0; a negative exponent in `power_mod`; factoring 0. |
| `division_by_zero` | The inverse of 0; division by the zero polynomial. |
| `overflow` | A size above the limits. |
| `not_converged` | A group order that could not be factored, a logarithm or primitive element search beyond its bound. |

## Example

```cpp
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
