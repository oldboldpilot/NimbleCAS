# nimblecas.arithmetic_algorithms

**Author:** Olumuyiwa Oluwasanmi

Source: `src/arithmetic_algorithms/arithmetic_algorithms.cppm`, `arithmetic_algorithms.cpp` and `long_arithmetic.cpp`

Fast multiplication and division of long integers, radix conversion, other number systems, residues
and addition chains. Namespace `nimblecas::arithmetic`. The methods follow Knuth, *The Art of
Computer Programming*, volume 2, chapter 4.

```cpp
import nimblecas.arithmetic_algorithms;
```

Lists of digits begin with the least significant digit, unless they are texts.

## Conventions

- Every function on `BigInt` values gives exactly what the methods of [`bigint`](bigint.md) give. The functions here differ only in time.
- `BigInt` multiplies an n-word number by an n-word number in time proportional to n^2.

## Limits

- `transform_multiply`: a factor with more than 2^22 words together is handed to `karatsuba_multiply`.
- `to_base`, `from_base`: base from 2 to 2^32 - 1.
- `to_balanced`: odd base of at least 3.
- `to_negative_base`: base from 2 to 2^31.
- `Montgomery`: an odd modulus below 2^63.
- `windowed_chain`: group size from 1 to 8 bits.
- `optimal_chain`: n at most 2^62, and the search stops after `budget` partial chains (20000000 by default).

## Types

| Name | Meaning |
| :--- | :--- |
| `Digits` | A vector of `std::uint32_t`, least significant first. |
| `SignedDigits` | A vector of `std::int64_t`, least significant first. Used for balanced and negative-base forms. |
| `Montgomery` | A class holding the modulus and the constants for Montgomery multiplication. |
| `AdditionChain` | A vector of `std::uint64_t`: ascending numbers from 1 to n, each the sum of two earlier ones (which may be the same). |

## API

### Long multiplication and division

| Function | Takes and returns |
| :--- | :--- |
| `karatsuba_multiply(a, b)` | The product, by Karatsuba's method: time O(n^1.585). |
| `transform_multiply(a, b)` | The product, by number-theoretic transforms modulo three primes and the Chinese remainder theorem: time O(n lg n). |
| `toom_multiply(a, b)` | The product, by the three-way method of Toom and Cook: time O(n^1.465), with values at 0, 1, -1, 2 and infinity. In measurements one of the other two was faster at every size, so `fast_multiply` does not use it. |
| `fast_multiply(a, b)` | The product, by whichever of these suits the size. |
| `newton_divmod(a, b)` | The quotient and remainder of `a` by `b`, as a pair, by Newton's iteration for the reciprocal of `b`. Division by zero is an error. |
| `fast_divmod(a, b)` | The same pair, by whichever method suits the size. |

### Radix conversion

| Function | Takes and returns |
| :--- | :--- |
| `to_base(n, base)` | The digits of a number that is not negative, without zeros at the top; none for 0. Domain error for a negative number or a base below 2. |
| `from_base(digits, base)` | The number with these digits. Domain error for a digit that is not below the base. |
| `to_decimal(n)` | The decimal text of `n`, for long numbers. |
| `from_decimal(text)` | The number in decimal text. Syntax error for text that is no integer. |

### Other number systems

| Function | Takes and returns |
| :--- | :--- |
| `to_balanced(n, base)` | The digits of `n` in a balanced base: from -(b-1)/2 to (b-1)/2, for an odd base b (3 by default). Every integer has one such form. |
| `to_negative_base(n, b)` | The digits 0 to b-1 of `n` in base -b (2 by default). Every integer has one such form, with no sign. |
| `nonadjacent_form(n)` | The digits -1, 0 and 1 in base 2, with no two neighbouring digits both not 0, so that there are as few non-zero digits as possible. |
| `evaluate_digits(digits, base)` | The sum of digit[i] times base to the power i, for any digits and any base. |
| `to_mixed_radix(n, radices)` | The digits d[i] with 0 <= d[i] < r[i], such that n = d0 + r0 (d1 + r1 (d2 + ...)). Domain error for a radix that is not positive, a negative n, or n not less than the product of the radices. |
| `from_mixed_radix(digits, radices)` | The inverse. Domain error for lists of different lengths, or a digit outside its range. |
| `to_factorial_base(n)` | The digits d[i] with 0 <= d[i] <= i + 1, such that n = d0 1! + d1 2! + ..., with no zero at the top. Domain error for a negative n. |
| `from_factorial_base(digits)` | The inverse. |
| `to_fibonacci_base(n)` | The indices k >= 2 of the Fibonacci numbers F(k) in Zeckendorf's sum for n: descending, no two neighbours. Domain error for a negative n. |

### Residues

| Function | Takes and returns |
| :--- | :--- |
| `residues_of(n, moduli)` | The least non-negative residue of `n` modulo each modulus. Domain error for a modulus that is not positive. |
| `garner_digits(residues, moduli)` | The digits, in the mixed radix of the moduli, of the one number below their product that has these residues (Garner's method). Domain error unless the moduli are positive, have no common factor in pairs, and the lists have the same length. |
| `Montgomery::make(m)` | The Montgomery form for an odd modulus `m` below 2^63. Domain error otherwise. |
| `modulus()` | The modulus. |
| `encode(x)` | The Montgomery form of `x`: x times 2^64 modulo `m`. |
| `decode(x)` | The ordinary value of a Montgomery form. |
| `multiply(x, y)` | The product of two Montgomery forms, as a Montgomery form. |
| `power(base, exponent)` | base to the power `exponent` modulo `m`, not in Montgomery form. |

### Addition chains

| Function | Takes and returns |
| :--- | :--- |
| `is_addition_chain(chain)` | Whether the list is an addition chain: it starts at 1, ascends, and each number is the sum of two earlier ones. |
| `power_tree_chain(n)` | The path to n in the power tree, which grows level by level. Shortest for most small n; the first exception is 77. Overflow for n above 2^22. |
| `binary_chain(n)` | The chain of the binary method, from the top bit. Domain error for n = 0. |
| `windowed_chain(n, bits)` | The chain with groups of up to `bits` bits that begin and end with a one. The odd powers up to the greatest one used come first. |
| `optimal_chain(n, budget)` | A shortest chain for n, by iterative deepening over all chains. Takes exponential time: quick for n below a few hundred. Not converged after `budget` partial chains. |
| `power_by_chain(x, chain, multiply)` | x to the power of the last number of the chain, using `multiply` on any type with an associative product. Domain error if the list is not an addition chain. |

A chain of r + 1 numbers computes x^n with r multiplications.

## Greatest common divisors

| Function | Takes and returns |
| :--- | :--- |
| `binary_gcd(a, b)` | The greatest common divisor, by shifts and differences only. |
| `lehmer_gcd(a, b)` | The greatest common divisor. Euclid's algorithm runs on the leading 62 bits while they decide the quotients; the long numbers then make those steps at once. |

Both are never negative, and the gcd of 0 and 0 is 0. They give what `BigInt::gcd` gives.

## Errors

| Error | When |
| :--- | :--- |
| `division_by_zero` | `newton_divmod` or `fast_divmod` with a zero divisor. |
| `domain_error` | A negative number where it is not allowed; a base, digit, radix or modulus out of range; moduli with a common factor; a Montgomery modulus that is even or too large; a list that is not an addition chain; n = 0 in the chain functions. |
| `syntax_error` | `from_decimal` of text that is not an integer. |
| `overflow` | `optimal_chain` for n above 2^62; `power_tree_chain` for n above 2^22. |
| `not_converged` | `optimal_chain` used up its budget. |

## Example

From the tests in `tests/arithmetic_algorithms_tests.cpp`.

```cpp
import nimblecas.bigint;

using namespace nimblecas::arithmetic;

to_balanced(BigInt::from_i64(208)).value();   // {1, 0, -1, -1, 0, 1}: 208 = 243 - 27 - 9 + 1
binary_chain(15).value();                     // {1, 2, 3, 6, 7, 14, 15}: 6 multiplications
optimal_chain(15)->size() - 1;                // 5 multiplications for x^15
```

## See also

- [`bigint`](bigint.md): the arbitrary-precision integers these functions work on.
- [`numbertheory`](numbertheory.md) and [`integers`](integers.md): the integer functions that use them.
- [Documentation hub](../Index.md)
