# nimblecas.simulation: published test problems

`examples/simulation_bench.cpp` runs five problems from the Test Set for Initial Value Problem
Solvers, University of Bari (https://archimede.uniba.it/~testset/), through `simulate` of
[`nimblecas.simulation`](simulation.md). For each problem and each of three tolerances it reports
the number of correct digits at the end time and the wall clock time of the run.

The problems and reference values are taken from the Fortran files `src/problems/hires.f`,
`orego.f`, `vdpol.f`, `rober.f` and `transamp.f` of that test set. The reference values are those
written in the program; the printed reports of the test set were not read.

## The problems

| Problem | Equations | Reference end time |
| :--- | :--- | :--- |
| HIRES | 8 ordinary differential equations | 321.8122 |
| OREGO | 3 ordinary differential equations | 360 |
| VDPOL | Van der Pol oscillator, with the coefficient 1e6 | 2 |
| ROBER | 3 ordinary differential equations | 1e11 |
| Transistor amplifier | 8 variables, index-1 differential-algebraic system | 0.2 |

Each ordinary differential equation problem is written as `y' = f(y)`: one state per component,
with the equation `der(y_i) - f_i(y) = 0` and the initial value of the test set. The problem is
a `Model` with one component.

The transistor amplifier is an index-1 differential-algebraic equation. The program does not
pass its equations as written in the test set. Its comment says that the mass matrix has rank 5,
so the program rewrites the system with the voltage differences across the three capacitors as
variables (`v1 = y2 - y1`, `v4 = y5 - y4`, `v7 = y8 - y7`) and the sum of each singular pair of
rows as an algebraic equation. The model has 11 equations for 11 variables: 8 node values and 3
capacitor voltages. The input is `0.1 sin(200 pi t)`, and the transistors are the exponential
terms with `beta = 1e-6` and `uf = 0.026`. Initial values are given for `v1`, `y3`, `v4`, `y6`
and `v7`, and initial guesses for the other unknowns.

## Tolerances

For each problem the program runs three tolerance levels. The relative tolerance is set to 1e-4,
1e-7 and 1e-10. The absolute tolerance is 1e-4 times the relative tolerance, except for ROBER,
where it is 1e-8 times the relative tolerance because its solution has components far below 1.
The options passed to `simulate` are the relative and absolute tolerances and `samples = 2`.

## Correct digits and time

"Correct digits" is `-log10` of the largest relative error over all components, taken at the end
time: each component's last sample is compared with its reference value as
`|computed - reference| / |reference|`. The value is floored at 1e-17, so the reported digits
cannot exceed 17. If a component is missing from the result, the digits are reported as 0.
If `simulate` fails, the program prints the error message in place of the digits and counts the
run as failed; the program returns exit status 1 when any run fails.

The seconds column is the wall clock time of the `simulate` call, measured with
`std::chrono::steady_clock`.

## Results

Machine: WSL2 Ubuntu on a Windows 11 desktop, Release build with clang and libc++. Each row is one
run, measured once and not repeated, so the timings are indicative only.

| Problem | Relative, absolute tolerance | Correct digits | Seconds |
| :--- | :--- | ---: | ---: |
| HIRES | 1e-04, 1e-08 | 5.9 | 0.003 |
| HIRES | 1e-07, 1e-11 | 8.2 | 0.019 |
| HIRES | 1e-10, 1e-14 | 10.4 | 0.255 |
| OREGO | 1e-04, 1e-08 | 4.7 | 0.004 |
| OREGO | 1e-07, 1e-11 | 8.2 | 0.027 |
| OREGO | 1e-10, 1e-14 | 12.1 | 0.149 |
| VDPOL | 1e-04, 1e-08 | 5.9 | 0.007 |
| VDPOL | 1e-07, 1e-11 | 9.3 | 0.015 |
| VDPOL | 1e-10, 1e-14 | 12.8 | 0.111 |
| ROBER | 1e-04, 1e-12 | 5.1 | 0.002 |
| ROBER | 1e-07, 1e-15 | 8.9 | 0.016 |
| ROBER | 1e-10, 1e-18 | 12.1 | 0.288 |
| Transistor amplifier | 1e-04, 1e-08 | 3.2 | 0.500 |
| Transistor amplifier | 1e-07, 1e-11 | 6.0 | 0.172 |
| Transistor amplifier | 1e-10, 1e-14 | 9.4 | 0.609 |

The timings are single runs. Repeated runs have differed by up to a factor of about three.

The cause of the transistor amplifier's slowness at the loosest tolerance was found. Before the
repair it took 1.1 s in Release and 25 s in Debug. The explicit method tried trial states far
from the solution (voltages of hundreds of volts), and for each one the simulator walked there,
solving the algebraic equations thousands of times: 1.2 million Newton steps for 4085 evaluations
of the right-hand side. The walk to a trial state is now given up after 256 solves, and the solver
shortens its step.

## How to run

Build the target `simulation_bench` and run the executable that the build produces:

```text
cmake --build <build directory> --target simulation_bench
```

The program prints one line per problem and tolerance, with the header
`problem | tolerance (relative, absolute) | correct digits | seconds`.

## Honesty boundary

- No other simulator or integrator was run on these problems, so the table contains no
  comparison with any other tool.
- Each row is a single run, measured once. The seconds are not averages and are not
  reproducible to the digit; read them as an order of magnitude.
- The digits measure agreement with the reference values written in the program, at the end
  time only. They do not measure the error at intermediate times.
- The transistor amplifier is solved in the rewritten form described above, not in the form the
  test set states. The digits and times are for that form.
