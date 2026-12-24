# `nimblecas.electronic_parts` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/electronic_parts/electronic_parts.cppm`, `electronic_parts.cpp`

Electronic components for circuit simulation: semiconductors, controlled switches and bridges, coupled coils, a potentiometer, a fuse, a battery and a current sensor. Idealised models without charge storage except where stated. Voltages are between pins, currents flow into them. Each function returns a `Component` with the name and pins described. Parameters are not validated: incorrect values give the solution of the equations as written or an error from the simulator.

```cpp
import nimblecas.electronic_parts;   // namespace nimblecas::sim
```

Depends on [`core`](core.md) and [`simulation`](simulation.md).

| Group | Name | Pins | Equation |
|---|---|---|---|
| Semiconductors | `zener_diode(name, saturation, thermal, breakdown)` | `p`, `n` | `i = saturation * (exp(v / thermal) - 1) - saturation * (exp(-(v + breakdown) / thermal) - exp(-breakdown / thermal))` |
| Semiconductors | `npn_transistor(name, data)` | `c`, `b`, `e` | Transport form of Ebers-Moll: with `F = saturation * (exp(vbe / thermal) - 1)` and `R = saturation * (exp(vbc / thermal) - 1)`: `ic = F - R - R / reverse`, `ib = F / forward + R / reverse` |
| Semiconductors | `pnp_transistor(name, data)` | `c`, `b`, `e` | Like NPN but with all signs reversed |
| Semiconductors | `nmos_transistor(name, k, threshold, modulation)` | `d`, `g`, `s` | `i = k/2 * (f(vgs - threshold) - f(vgd - threshold)) * (1 + modulation * |vds|)` where `f(x) = x^2` for `x > 0` else 0 |
| Semiconductors | `pmos_transistor(name, k, threshold, modulation)` | `d`, `g`, `s` | Like NMOS but with all signs reversed |
| Switches | `controlled_switch(name, on, off, threshold)` | `p`, `n`, input `u` | Resistance `on` while `u > threshold`, else `off` |
| Switches | `thyristor(name, threshold)` | `p`, `n`, input `u` | Ideal short from when `u > threshold` with `v > 0`, until the current comes down to 0 |
| Switches | `half_bridge(name)` | `p`, `n`, `out`, input `u` from 0 to 1 | `v(out) = u * v(p) + (1 - u) * v(n)`, currents share alike, no power lost |
| Switches | `pulse_width(name, period)` | output `y` | `y = 1` from each period for the part `u` of it, 0 `< u < 1`, then 0 for the rest |
| Switches | `fuse(name, resistance, melting)` | `p`, `n` | Resistor until the integral of `i^2` reaches `melting`, then open |
| Others | `coupled_inductors(name, l1, l2, m, i1, i2)` | `p1`, `n1`, `p2`, `n2` | `v1 = l1 * i1' + m * i2'`, `v2 = m * i1' + l2 * i2'`. Requires `m^2 < l1 * l2` for positive energy |
| Others | `potentiometer(name, resistance)` | `a`, `b`, wiper `w`, input `u` from 0 to 1 | `u` fraction of resistance between `a` and `w`, the rest between `w` and `b` |
| Others | `battery(name, data)` | `p`, `n` | `v = empty + slope * charge - resistance * i`, with `capacity * charge' = i` |
| Others | `current_sensor(name)` | `p`, `n`, output `y` | No voltage; `y` is the current from `p` to `n` |

## Types

| Name | Meaning |
| :--- | :--- |
| `TransistorData` | `saturation` (default 1e-14); `thermal` (default 0.02585); `forward` current gain (default 100); `reverse` current gain (default 1) |
| `BatteryData` | `capacity` (in units of charge, default 3600); `empty` (voltage at zero charge, default 3); `slope` (voltage per unit charge, default 1); `resistance` (ohms, default 0.05); `charge` (at start, 0 to 1, default 1) |

## Limits

- The zener diode conducts forwards at 0, with slope `saturation / thermal`. It conducts backwards at `-breakdown`.
- The BJT data must have `forward` and `reverse` positive. The transistor saturates but does not model the base resistance.
- The MOSFET has no gate current and uses the square law. The modulation factor models channel-length modulation.
- The thyristor latches but drifts off when the current falls to zero; it cannot sustain a voltage that would pull it back on.
- The half bridge with `u` from an external source takes no position feedback; with `u` from `pulse_width` it switches at the period rate.
- The fuse uses a thermal model: it melts when the energy `integral i^2 dt` reaches the threshold.
- Coupled inductors require `m^2 < l1 * l2`; a perfect coupling `m = sqrt(l1 * l2)` is an error.
- The potentiometer resistance is split linearly by `u`; the contact is ideal.
- The battery capacity is a state; it does not stop at the limits (not forced to 0 or 1).

## Errors

Errors are from the simulator `simulate`. Components refuse `domain_error` if the initial charge of a battery is outside [0, 1] or if coupled inductors violate the energy condition.

## Example

A series RC circuit with a Zener diode, a constant voltage source of 5 V, a resistor of 1 kΩ, a capacitor of 1 µF, and a Zener with saturation 1e-12 and breakdown at 3 V:

```cpp
const auto v = voltage_source("v", num(5));
const auto r = resistor("r", num(1000));
const auto c = capacitor("c", num(1e-6));
const auto z = zener_diode("z", 1e-12, 0.02585, 3.0);
const auto g = ground("g");
const Model m{
    .components = {v, r, c, z, g},
    .connections = {{"v.p", "r.p"}, {"r.n", "c.p"}, {"c.p", "z.p"}, {"c.n", "g.p"}, {"v.n", "g.p"}, {"z.n", "g.p"}}
};
const auto result = simulate(m, 0.1);
```

## See also

[`simulation`](simulation.md), [`mechanical_parts`](mechanical_parts.md)
