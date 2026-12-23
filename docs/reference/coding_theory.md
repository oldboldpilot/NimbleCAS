# nimblecas.coding_theory

Error-correcting codes over small fields, in namespace `nimblecas::codes`.
Symbols are the numbers 0, ..., q-1 of `gf::TableField`.
`Word` is a vector of symbols. `Decoded` holds a codeword and its corrected places.

| Group | Name | Purpose |
| :--- | :--- | :--- |
| Linear codes | `hamming_distance` | Places in which two words differ. |
| Linear codes | `LinearCode` | Linear code of a length: encoding, dual, weights, length changes. |
| Linear codes | `SyndromeDecoder` | Decodes each word to a nearest codeword. |
| Families | `hamming_code` | Hamming code with r checks over q symbols; d = 3. |
| Families | `golay_code_binary`, `golay_code_ternary` | Golay codes, binary and ternary. |
| Families | `reed_muller_code` | Reed-Muller code of order r in m bits. |
| Cyclic codes | `cyclotomic_cosets` | Orbits of 0, ..., n-1 under multiplication by q mod n. |
| Cyclic codes | `BchCode` | Cyclic BCH code with a designed distance. |
| Cyclic codes | `reed_solomon_code` | Reed-Solomon code [q-1, k, q-k] over q symbols. |
| Weights and bounds | `krawtchouk` | Krawtchouk polynomial K_j(i). |
| Weights and bounds | `dual_weights` | Weights of the dual code, by MacWilliams. |
| Weights and bounds | `ball_size` | Number of words within distance r of a word. |
| Weights and bounds | `singleton_bound` | Upper bound on the words of a code with n and d. |
| Weights and bounds | `hamming_bound` | Sphere-packing upper bound. |
| Weights and bounds | `plotkin_bound` | Plotkin upper bound. |
| Weights and bounds | `gilbert_bound` | Gilbert lower bound on the words. |
| Weights and bounds | `griesmer_bound` | Lower bound on the length of a code with k and d. |
| Convolutional codes | `ConvolutionalCode` | Shift-register code, decoded by Viterbi's method. |

- `LinearCode`: make, field, length, dimension, generator, dual, encode, message_of,
  contains, weight_distribution, minimum_distance, extended, punctured, shortened, ==.
- `SyndromeDecoder`: make, decode, covering_radius.
- `BchCode`: make, length, dimension, designed_distance, generator, encode, decode, linear_code.
- `ConvolutionalCode`: make, memory, encode, decode.


## Limits

- Lengths of linear codes, cyclic codes, weights and bounds are at most 4096.
- `LinearCode::make`: at most 2^20 entries. `SyndromeDecoder`: at most 2^24 / (n q) syndromes.
- `TableField` has at most 65536 elements; q is a prime power. The bounds take any q >= 2.
- `BchCode::decode` is sure of the codeword when 2e + s < d (e errors, s erased places).

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `hamming_distance`: the words have different lengths. |
| `domain_error` | `LinearCode::make`: length 0, or a word that does not fit. |
| `domain_error` | `encode`, `contains`, `SyndromeDecoder::decode`: a word that does not fit. |
| `domain_error` | `BchCode::encode`: a message that does not fit. |
| `domain_error` | `message_of`: a word that does not fit, or is not a codeword. |
| `domain_error` | `punctured`, `shortened`: i >= n, or no place is left. |
| `domain_error` | `BchCode::decode`: an erased place that does not exist, or is given twice. |
| `domain_error` | `hamming_code`: q not a prime power, or r < 2. |
| `domain_error` | `reed_muller_code`: r > m, or m = 0. |
| `domain_error` | `cyclotomic_cosets`, `BchCode::make`: n = 0, or gcd(q, n) is not 1, or q < 2. |
| `domain_error` | `BchCode::make`: d < 2 or d > n. |
| `domain_error` | `reed_solomon_code`: k = 0, q < 3, or k >= q - 1. |
| `domain_error` | `krawtchouk`, `ball_size`, `dual_weights`, the bounds, `griesmer_bound`: q < 2. |
| `domain_error` | `krawtchouk`: i or j above n. |
| `domain_error` | The four bounds: d = 0 or d > n. |
| `domain_error` | `griesmer_bound`: k = 0 or d = 0. |
| `domain_error` | `dual_weights`: the weights sum to 0 or less, or a sum does not divide. |
| `domain_error` | `ConvolutionalCode::make`: no generators, or one is 0. |
| `domain_error` | `ConvolutionalCode::encode`: a bit above 1. |
| `domain_error` | `ConvolutionalCode::decode`: bad length, too few steps, or a bit above 1. |
| `overflow` | `LinearCode::make`, `extended`: length above 4096, or too many words. |
| `overflow` | `weight_distribution`: code and dual both over 2^28 / n words, or n > 512. |
| `overflow` | `SyndromeDecoder::make`: q^(n-k) times n times q above 2^24. |
| `overflow` | `hamming_code`: q^r above 2^20, or length above 4096. |
| `overflow` | `reed_muller_code`: m above 12, or basis above 2^20 symbols. |
| `overflow` | n > 4096: `cyclotomic_cosets`, `BchCode::make`, `krawtchouk`, `ball_size`, bounds. |
| `overflow` | `BchCode::make`: q above 65536, or roots in no field of 65536 or fewer elements. |
| `overflow` | `BchCode::linear_code`: dimension above 2^20 / n. |
| `overflow` | `dual_weights`: more than 513 weights. `griesmer_bound`: bound above 2^64 - 1. |
| `overflow` | `ConvolutionalCode::make`: more than 64 generators, or one of 2^17 or more. |
| `overflow` | `ConvolutionalCode::decode`: states times steps above 2^27. |
| `undefined_value` | `minimum_distance`: the code is {0}. `plotkin_bound`: q d <= (q - 1) n. |
| `undefined_value` | `BchCode::decode`: d or more erased places, or no codeword within reach. |

## Example

From `tests/coding_theory_tests.cpp`, in the `linear codes` test:

```cpp
const auto two = TableField::make(2).value();
const auto code = LinearCode::make(two, 4, {{1, 1, 1, 0}, {0, 1, 0, 1}, {1, 0, 1, 1}}).value();
t.expect(code.encode(Word{1, 1}) == Word{1, 1, 1, 0} && code.message_of(Word{1, 1, 1, 0}) == Word{1, 1} && !code.message_of(Word{1, 0, 0, 0}) && code.contains(Word{1, 0, 0, 0}) == false && !code.contains(Word{2, 0, 0, 0}), "words");
```

Encoding the message {1, 1} gives the codeword {1, 1, 1, 0}.

## See also

- [table_field.md](table_field.md)
- [finite_field.md](finite_field.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
