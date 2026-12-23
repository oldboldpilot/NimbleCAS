# Fuzz testing

Code Policy Rule 76: every exported function has a fuzz test. The tests are in `tests/fuzz/`, one
file for each module, and use the internal fuzzer [`nimblecas.fuzz`](../reference/fuzz.md).

## Adding a module

1. `python scripts/fuzz_tests.py generate <module>` writes `tests/fuzz/<module>_fuzz.cpp` with one
   line for each exported function. Argument domains come from the parameter types.
2. Add `nimblecas_add_fuzz(<module>)` to `CMakeLists.txt`, next to the others.
3. Build and run it. Give a parameter type the fuzzer does not know an `Arbitrary` specialization.
4. Add laws. The generated tests cannot see a wrong finite value; a law can.
5. Remove the module from `tests/fuzz/PENDING.txt`.

`python scripts/fuzz_tests.py missing <module>` lists what a file still lacks, and the ctest
`fuzz_coverage` runs the same check over every module. The check is textual: it proves that a test
names a function, not that the test is good.

## Running

```bash
ctest --test-dir build -L fuzz                                # every fuzz test
NIMBLECAS_FUZZ_SEED=7 build/special_fuzz                      # other cases
NIMBLECAS_FUZZ_ITERATIONS=20000 build/special_fuzz            # a longer run
NIMBLECAS_FUZZ_ONLY=bessel build/special_fuzz                 # tests whose name starts so
NIMBLECAS_FUZZ_TRACE=1 build/special_fuzz                     # print each case, to find a crash
```

The default seed is fixed, so ctest is reproducible. Run other seeds after changing a function.

## Reading a failure

```
faddeeva_at_the_axis(0.0, 2e-13): {32876040.348510742, -0.0} and {1.0, 0.0} disagree
    [seed 20261222, case 3, found as faddeeva_at_the_axis(-2.338104003774589e-06, 2.05e-13)]
```

The first call is the shrunk case: paste it into a regression test. `[HANG]` names a call that ran
for more than twenty seconds. A hang ends the process, so the tests after it did not run.

## Status

| Module | Tests | Found on the first run |
| :--- | :--- | :--- |
| `special` | 161 functions, 14 laws | NaN from `fresnel_c`, `fresnel_s`, `faddeeva_w`, `jacobi_elliptic` and infinity from `agm`; loops of 2^31 steps in 9 functions; wrong values from `faddeeva_w` near the real axis and from `jacobi_poly` at negative integer parameters |

The other modules are listed in `tests/fuzz/PENDING.txt` (backlog BL-010).
