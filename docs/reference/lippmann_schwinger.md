# nimblecas.lippmann_schwinger

Scattering of one particle by the equation of Lippmann and Schwinger: partial waves for local and nonlocal potentials, the series of Born, the line. The functions are in `nimblecas::green`.

## Convention

Units with hbar = 1, H = p^2 / (2 m) + V, E = k^2 / (2 m) + i 0. For the angular number l and the elements V_l(p, q) = the integral of r^2 j_l(p r) V(r) j_l(q r) dr with the spherical functions of Bessel, T = V + V G0 T is T_l(p, q; E) = V_l(p, q) + (2 / pi) times the integral of u^2 V_l(p, u) T_l(u, q; E) / (E + i 0 - u^2 / (2 m)) du. The amplitude is f = the sum of (2 l + 1) f_l P_l(cos theta) with f_l = -2 m T_l(k, k) = exp(i d_l) sin(d_l) / k, and the cross section \|f\|^2.

### Partial waves

| Name | Purpose |
| :--- | :--- |
| `MomentumPotential` | V_l, symmetric, for p, q >= 0. |
| `MomentumMesh` | The integral over momenta has points u = scale (1 + x) / (1 - x), x those of Gauss and Legendre; scale about 1 / the range of the potential; 8 to 256 even points. |
| `MomentumMesh::points` | The number of integration points, default 48. |
| `MomentumMesh::scale` | The momentum scale, default 1.0. |
| `central_element` | V_l of a local potential that is 0 beyond reach, by quadrature, with breakpoints where it jumps or has a kink. |
| `MomentumValue` | The value and error (the difference from the result with half as many points more). |
| `MomentumValue::value` | T_l(p, q; E) for any complex E, outgoing for real E > 0. |
| `MomentumValue::error` | The difference from the result with half as many points more. |
| `partial_wave_t` | T_l(p, q; E) for any complex E, outgoing for real E > 0. |
| `PhaseShift` | The value and error (in the same sense). |
| `PhaseShift::value` | The phase shift in (-pi / 2, pi / 2]. |
| `PhaseShift::error` | The error in the same sense as MomentumValue. |
| `partial_wave_phase` | The phase shift for the wave number k > 0. |
| `partial_wave_born` | The terms of T_l(k, k) of orders 1 to order in V, 1 to 100, not summed; the first is V_l(k, k). |

### Amplitudes

| Name | Purpose |
| :--- | :--- |
| `born_amplitude` | The first approximation of Born, -2 m times the integral of r^2 V(r) sin(q r) / (q r) dr, for the momentum transfer q = 2 k sin(theta / 2) >= 0. |
| `wave_amplitude` | f from the phase shifts for l = 0, 1, .. at the angle with this cosine. |

### Line scattering

| Name | Purpose |
| :--- | :--- |
| `LineWaves` | transmitted, reflected_left, and reflected_right amplitudes. |
| `LineWaves::transmitted` | exp(i k x) from the left becomes transmitted exp(i k x) on the right. |
| `LineWaves::reflected_left` | The reflected amplitude on the left. |
| `LineWaves::reflected_right` | The reflected amplitude of exp(-i k x) from the right, which is transmitted alike. |
| `line_born_terms` | The terms of orders 0 to order <= 100 in V: psi = exp(i k x) + G0 V psi iterated in space. |

## Signatures

The declarations from `src/lippmann_schwinger/lippmann_schwinger.cppm`, in the namespace `nimblecas::green`.

```cpp
using MomentumPotential = std::function<double(double p, double q)>;

struct MomentumMesh {
    int points = 48;
    double scale = 1.0;
};

auto central_element(const std::function<double(double)>& v, int l, double p, double q, double reach, const std::vector<double>& breakpoints = {}) -> Result<double>;

struct MomentumValue {
    std::complex<double> value;
    double error = 0.0;
};
auto partial_wave_t(const MomentumPotential& v, double mass, std::complex<double> energy, double p, double q, const MomentumMesh& mesh = {}) -> Result<MomentumValue>;

struct PhaseShift {
    double value = 0.0;
    double error = 0.0;
};
auto partial_wave_phase(const MomentumPotential& v, double mass, double k, const MomentumMesh& mesh = {}) -> Result<PhaseShift>;

auto partial_wave_born(const MomentumPotential& v, double mass, double k, int order, const MomentumMesh& mesh = {}) -> Result<std::vector<std::complex<double>>>;

auto born_amplitude(const std::function<double(double)>& v, double mass, double q, double reach, const std::vector<double>& breakpoints = {}) -> Result<double>;

auto wave_amplitude(std::span<const double> phase_shifts, double k, double cosine) -> Result<std::complex<double>>;

struct LineWaves {
    std::complex<double> transmitted;
    std::complex<double> reflected_left;
    std::complex<double> reflected_right;
};

auto line_born_terms(const std::function<double(double)>& v, double from, double to, double mass, double k, int order, const std::vector<double>& breakpoints = {}) -> Result<std::vector<LineWaves>>;
```

## Limits

- `MomentumMesh::points` is 8 to 256 even points.
- `central_element`: l >= 0.
- `partial_wave_phase`: k > 0.
- `partial_wave_born`: order >= 1 and order <= 100.
- `born_amplitude`: q >= 0.
- `wave_amplitude`: the cosine is in [-1, 1].
- `line_born_terms`: k > 0, order >= 0 and order <= 100, and k (to - from) at most 1e5.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, a potential that is not finite, at a level. `wave_amplitude`: cosine outside [-1, 1]. |
| `not_converged` | An integral does not reach its accuracy. `line_born_terms`: k (to - from) above 1e5. |
| `overflow` | A value beyond double. |

## Example

The check "Yukawa" is from the test `series` in `tests/lippmann_schwinger_tests.cpp`. It checks the Born amplitude for a Yukawa potential exp(-u r) / r where f = -2 m / (q^2 + u^2).

```cpp
auto near(const Result<double>& got, double want, double error = 1e-11) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

const auto yukawa = [](double r) { return std::exp(-1.5 * r) / r; };
t.expect(near(born_amplitude(yukawa, 2, 0.8, 40), -4 / (0.64 + 2.25), 1e-10) && near(born_amplitude(yukawa, 2, 0, 40), -4 / 2.25, 1e-10), "Yukawa");
```

## See also

- [dyson_series.md](dyson_series.md)
- [wave_mechanics.md](wave_mechanics.md)
- [point_interactions.md](point_interactions.md)
- [Documentation hub](../Index.md)
