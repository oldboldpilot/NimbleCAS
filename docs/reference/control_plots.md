# nimblecas.control_plots

Plots of control theory: Bode, Nyquist, Nichols and singular value plots, root loci, and poles and zeros, made as `graphics::Scene` values through [`nimblecas.plot`](plot.md). The same input gives the same scene on every platform. The data come from [`nimblecas.linear_systems`](linear_systems.md), with its guarantees and errors; the figures take the options of a plot.

## What is guaranteed and what is a heuristic

| | |
| :--- | :--- |
| Guaranteed | The curves are the data of [`nimblecas.linear_systems`](linear_systems.md) at 500 frequencies, evenly spaced on a logarithmic axis, or along its Nyquist contour. Frequencies are in radians per unit of time. |
| Heuristic | The range of frequencies shown is chosen from the poles and zeros unless the caller says it: from a tenth of the smallest magnitude of one to ten times the largest, in discrete time up to π / dt. A Nyquist curve or a branch of a locus that runs far out is cut off by the frame. The largest gain of a root locus is chosen from the size of the picture. Marks and lines that need the margins are left out where these cannot be computed. |

## Types

| Name | Purpose |
| :--- | :--- |
| `FrequencyOptions` | Control of the frequency range and display: `omega_min` and `omega_max` (none: chosen from the poles and zeros), `margins` (whether to show the crossovers with their margins, default true), `asymptotes` (of the magnitude in a Bode plot; in continuous time only, default false). |
| `LocusOptions` | Control of the root locus plot: `gain_max` (none: until the branches have come near their ends), `damping` (lines of equal damping 0.2, 0.4, 0.6 and 0.8; in discrete time the unit circle, default true). |

## Functions

| Name | Purpose |
| :--- | :--- |
| `bode_plot(g, how, options)` | The magnitude in decibels above the phase in degrees, over the frequency. |
| `nichols_plot(g, how, options)` | The magnitude over the phase, with the lines on which the closed loop `g / (1 + g)` has the magnitudes -20 to 12 dB, and the critical point. Of a phase that a dead time turns further, ten turns are shown. |
| `nyquist_plot(g, options)` | The curve from `nimblecas.linear_systems` with arrows along its way, the point -1 and the unit circle. The legend has the encirclements of -1 and the unstable poles of the open and closed loop. |
| `singular_value_plot(system, how, options)` | The singular values of the frequency response in decibels. |
| `root_locus_plot(g, how, options)` | The roots of 1 + k g for k from 0 on: a cross at each pole, a circle at each zero, and the asymptotes. |
| `pole_zero_plot(g, how, options)` | The poles and zeros of the transfer function: a cross at each pole, a circle at each zero. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Those of `nimblecas.linear_systems` and of `nimblecas.plot`, or a range of frequencies that is empty or not positive, or in discrete time one that begins beyond π / dt. |
| `undefined_value` | The system has a pole, a zero or no finite value at nearly all frequencies of the range. A single frequency that meets a pole or a zero on the axis is left out. |
| `overflow` | That of `nimblecas.linear_systems`: a result does not fit a double. |
| `not_implemented` | Those of `nimblecas.linear_systems` or `nimblecas.plot`, asymptotes in discrete time or for singular values, or more than 12 inputs or outputs in `singular_value_plot`. |

## Examples

From a document or an agent, a transfer function is an expression:

```text
control_plots.bode_plot(4/(s*(s + 1)*(s + 2)), omega_range = [0.1, 100], title = "Bode")
```

This example, from the golden picture of `tests/control_plots_tests.cpp`, plots a Bode diagram:

```cpp
import nimblecas.linear_systems;
import nimblecas.plot;

using namespace nimblecas::control_plots;
const TransferFunction g = lti::make_transfer({4}, {0, 2, 3, 1}).value_or(TransferFunction{});  // 4 / (s (s + 1) (s + 2))
plot::Options options;
options.title = "Bode, with its margins";
const auto scene = bode_plot(g, {}, options);
```

This example plots a root locus:

```cpp
using namespace nimblecas::control_plots;
const TransferFunction g = lti::make_transfer({3, 1}, {0, 10, 7, 6, 1}).value_or(TransferFunction{});
plot::Options options;
options.title = "root locus";
const auto scene = root_locus_plot(g, {}, options);
```

## See also

- [`nimblecas.plot`](plot.md)
- [`nimblecas.linear_systems`](linear_systems.md)
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
