# nimblecas.arithmetic_algorithms

Fast multiplication, division and radix conversion of long integers, number systems, residues and
addition chains. Namespace `nimblecas::arithmetic`. Source: Knuth, *The Art of Computer Programming*,
volume 2, chapter 4.

Lists of digits begin with the least significant digit.

## Long numbers

The results are those of [`BigInt`](bigint.md); only the time differs.

| Name | Purpose |
| :--- | :--- |
| `karatsuba_multiply` | O(n^1.585). |
| `toom_multiply` | The three-way method of Toom and Cook, O(n^1.465). In measurements it was at no size the fastest here, so `fast_multiply` leaves it out. |
| `transform_multiply` | Transforms modulo three primes, O(n lg n); above 2^22 words together it hands over to Karatsuba's method. |
| `fast_multiply` | The method that suits the size. |
| `newton_divmod` | Newton's iteration for the reciprocal; as `BigInt::divmod`. |
| `fast_divmod` | The method that suits the size. |
| `to_base`, `from_base` | Any base from 2 to 2^32 - 1, by halves. |
| `to_decimal`, `from_decimal` | As `to_string` and `from_string`. |

Times in milliseconds for numbers of n words of 32 bits, one thread, clang 23 with -O3, best of
several runs. Other programs were running, so only the large differences mean something.

| n | `BigInt::multiply` | Karatsuba | transforms | `BigInt::divmod`, 2n by n | Newton | `to_string` | `to_decimal` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.0016 | 0.0015 | 0.019 | 0.004 | 0.004 | 0.009 | 0.009 |
| 256 | 0.032 | 0.018 | 0.08 | 0.06 | 0.06 | 0.09 | 0.07 |
| 1024 | 0.54 | 0.20 | 0.36 | 0.9 | 1.2 | 1.4 | 0.9 |
| 4096 | 9.0 | 2.1 | 1.7 | 16 | 19 | 22 | 13 |
| 16384 | 159 | 16 | 7.8 | 253 | 91 | | 101 |

So Karatsuba's method gains from about 64 words (600 decimal digits), the transforms from about 4000
words, and Newton's division only from about 5000 words. `fast_multiply` and `fast_divmod` switch
there. Below 64 words nothing is gained over `BigInt`.

## Greatest common divisors

| Name | Purpose |
| :--- | :--- |
| `binary_gcd` | Shifts and differences. |
| `lehmer_gcd` | Euclid's algorithm on the leading 62 bits, applied to the long numbers in batches. |

Both give what `BigInt::gcd` gives. Times in microseconds for two random numbers of n words, measured
as above:

| n | `BigInt::gcd` | `binary_gcd` | `lehmer_gcd` |
| ---: | ---: | ---: | ---: |
| 4 | 3.5 | 1.2 | 1.3 |
| 20 | 27 | 10 | 6 |
| 200 | 870 | 570 | 180 |
| 1000 | 17800 | 13000 | 2200 |

## Number systems

| Name | Purpose |
| :--- | :--- |
| `to_balanced` | Digits from -(b-1)/2 to (b-1)/2 for an odd base; ternary by default. |
| `to_negative_base` | Digits 0 to b-1 in the base -b; binary by default. |
| `nonadjacent_form` | Digits -1, 0, 1 in base 2 without neighbours that are both not 0. |
| `evaluate_digits` | The value of any digits in any base. |
| `to_mixed_radix`, `from_mixed_radix` | A list of radices. |
| `to_factorial_base`, `from_factorial_base` | The radices 2, 3, 4, ... |
| `to_fibonacci_base` | The indices of Zeckendorf's sum. |

## Residues

| Name | Purpose |
| :--- | :--- |
| `residues_of` | Least residues for several moduli. |
| `garner_digits` | From residues to mixed-radix digits; `from_mixed_radix` gives the number. |
| `Montgomery` | Products and powers modulo an odd number below 2^63 without division. |

## Addition chains

| Name | Purpose |
| :--- | :--- |
| `is_addition_chain` | A check. |
| `binary_chain`, `windowed_chain` | The usual methods, by single bits or groups of bits. |
| `power_tree_chain` | The path in the power tree; up to 260 it is longer than the shortest chain at 77, 154 and 233 only. |
| `optimal_chain` | A shortest chain, by a search with a budget; quick below some hundreds. |
| `power_by_chain` | A power in any system with an associative product. |

## Errors

| Error | When |
| :--- | :--- |
| `division_by_zero` | `newton_divmod` by 0. |
| `domain_error` | A negative number where only others have a form; a base, digit, radix or modulus out of range; moduli with a common factor; an even Montgomery modulus; no addition chain; the chain for 0. |
| `syntax_error` | `from_decimal` of a text that is no integer. |
| `overflow` | `optimal_chain` above 2^62, `power_tree_chain` above 2^22. |
| `not_converged` | `optimal_chain` used up its budget. |

## Example

```cpp
to_balanced(BigInt::from_i64(208)).value();   // {1, 0, -1, -1, 0, 1}: 208 = 243 - 27 - 9 + 1
optimal_chain(15)->size() - 1;                // 5 multiplications for x^15; the binary method has 6
```

## See also

- [`nimblecas.bigint`](bigint.md), [`nimblecas.numbertheory`](numbertheory.md), [`nimblecas.integers`](integers.md)
- [Documentation hub](../Index.md)
