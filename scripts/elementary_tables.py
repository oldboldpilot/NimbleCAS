"""Writes src/elementary/tables.cppm: the tables of nimblecas.elementary, from mpmath with 1300 bits.

    python scripts/elementary_tables.py > src/elementary/tables.cppm

@author Olumuyiwa Oluwasanmi
"""
from mpmath import mp, mpf, atan, cos, floor, log, pi, sin

mp.prec = 1400


def pair(v):
    """The two doubles whose sum is nearest to v."""
    high = float(v)
    return f"{{{high.hex()}, {float(v - mpf(high)).hex()}}}"


def table(name, comment, values):
    rows = ",\n".join("    " + pair(v) for v in values)
    return f"// {comment}\ninline constexpr std::array<Entry, {len(values)}> {name}{{{{\n{rows},\n}}}};\n"


def constant(name, v, parts):
    out, rest = [], v
    for _ in range(parts):
        out.append(float(rest))
        rest -= mpf(out[-1])
    return f"inline constexpr std::array<double, {parts}> {name}{{{', '.join(x.hex() for x in out)}}};\n"


def centre(i):
    """The reciprocal for the mantissas in [1 + i/256, 1 + (i+1)/256); 1 at both ends, where the logarithm is near 0."""
    if i in (0, 255):
        return 1.0
    m = 1 + (mpf(i) + mpf(1) / 2) / 256
    return float(1 / m) if i < 106 else float(2 / m)


print("""// The tables of nimblecas.elementary. Written by scripts/elementary_tables.py; do not edit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary:tables;

import std;
import :pairs;

namespace nimblecas::elementary::kernel {
""")
print(table("kRoots", "2^(i/64)", [mpf(2) ** (mpf(i) / 64) for i in range(64)]))
print(table("kFineRoots", "2^(i/4096)", [mpf(2) ** (mpf(i) / 4096) for i in range(64)]))
print(table("kSines", "sin(i pi / 256); cos(i pi / 256) is the entry 128 - i", [sin(i * pi / 256) if i else mpf(0) for i in range(129)]))
print(table("kAngles", "atan(i / 64)", [atan(mpf(i) / 64) for i in range(65)]))
r = [centre(i) for i in range(256)]
print("// Near 256 / (256 + i + 1/2), and twice that from i = 106 on, where the mantissa is halved.")
print("inline constexpr std::array<double, 256> kReciprocals{\n" + ",\n".join("    " + v.hex() for v in r) + ",\n};\n")
print(table("kLogarithms", "-log(kReciprocals[i])", [-log(mpf(v)) for v in r]))
print("// Sums of doubles, each of which holds the next bits.")
print(constant("kLn2Step", log(mpf(2)) / 4096, 3) + constant("kLn2", log(mpf(2)), 3) + constant("kPiStep", pi / 256, 4) + constant("kPi", pi, 3) + constant("kThird", mpf(1) / 3, 2))
print(f"inline constexpr double kStepsPerLn2 = {float(4096 / log(mpf(2))).hex()};")
print(f"inline constexpr double kStepsPerPi = {float(256 / pi).hex()};\n")
words = [int(floor(2 / pi * mpf(2) ** (64 * i))) % 2**64 for i in range(21)]
print("// 2/pi = w0.w1 w2 .. in base 2^64; w0 is 0.")
print("inline constexpr std::array<std::uint64_t, 21> kTwoOverPi{\n" + ",\n".join(f"    0x{w:016x}ULL" for w in words) + ",\n};\n")
print("}  // namespace nimblecas::elementary::kernel")
