# `nimblecas.byte_stream` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/byte_stream/byte_stream.cppm`

Serialisation of integers and text into a sequence of bytes, with deserialization by a reader.
Integers are 64-bit little-endian on every platform; signed ones are two's-complement. Depends on
[`core`](core.md).

```cpp
import nimblecas.byte_stream;
```

## API

| Name | Meaning |
| :--- | :--- |
| `little_endian(v)` | Converts a 64-bit unsigned integer to little-endian representation. Identity on little-endian platforms, `byteswap` on big-endian. |
| `append_u64(out, v)` | Appends a 64-bit unsigned integer `v` to the byte vector `out` in little-endian order. |
| `append_i64(out, v)` | Appends a 64-bit signed integer `v` to the byte vector `out` in two's-complement little-endian order. |
| `append_i64s(out, values)` | Appends a span of signed integers to the byte vector in sequence, without their count. |
| `append_text(out, text)` | Appends text characters to the byte vector, without their length. |
| `ByteReader` | Reader for deserializing bytes. After any failure, all further reads return 0 or nothing. |
| `ByteReader::u64()` | Reads and returns the next 64-bit unsigned integer, or 0 if fewer than 8 bytes remain. |
| `ByteReader::i64()` | Reads and returns the next 64-bit signed integer, or 0 if fewer than 8 bytes remain. |
| `ByteReader::count(width)` | Reads a count of items, each at least `width` bytes, checking that enough bytes remain. Returns 0 if the count is invalid. |
| `ByteReader::read(slots)` | Fills a span of integer slots by reading `slots.size()` signed integers; slots remain zero if too few bytes remain. |
| `ByteReader::i64s()` | Reads a count followed by that many signed integers and returns them as a vector. Returns an empty vector if the count was invalid. |
| `ByteReader::text()` | Reads a count followed by that many characters and returns them as a string. Returns an empty string if the count was invalid. |
| `ByteReader::require(condition)` | Marks the reader as failed if `condition` is false. All further reads give 0 or nothing. |
| `ByteReader::good()` | Returns `true` if no failure has occurred. |
| `ByteReader::finish(value)` | Returns the value wrapped in a successful `Result<T>` if no failure occurred and no bytes remain; returns `syntax_error` otherwise. |

## Errors

| Error | When |
| :--- | :--- |
| `syntax_error` | A `ByteReader::require()` condition failed; a read goes beyond the available bytes; a count claims more items than the remaining bytes can hold; or `finish()` is called when `good()` is false or bytes remain unread. |

## Example

```cpp
using Bytes = std::vector<std::byte>;

// Write a mark, a list of three integers, and text.
Bytes out;
append_u64(out, 0xDEADBEEF);           // Write mark
append_u64(out, 3);                    // Write count of integers
append_i64s(out, std::array<std::int64_t, 3>{1, -1, 999});
append_u64(out, 5);                    // Write count of text
append_text(out, "hello");

// Read them back and verify.
ByteReader reader{out, 0xDEADBEEF};    // Verify mark on construction
auto nums = reader.i64s();              // Read the vector of integers
auto message = reader.text();           // Read the text

// Finish validates no bytes were left unread and no prior failure occurred.
auto result = reader.finish(std::make_pair(nums, message));
// result is Result<std::pair<std::vector<std::int64_t>, std::string>>{{{1, -1, 999}, "hello"}}
```

## Important properties

After any read failure (insufficient bytes, invalid count, or explicit `require(false)`), all further
reads return 0 or empty containers, and the check is deferred to `finish()`. This design ensures
that corrupt payloads do not allocate memory based on invalid counts: `count()` or `i64s()` on a
count larger than the available bytes allocates nothing and returns 0 or an empty vector.
