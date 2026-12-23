# Simulation coverage

**Scope:** the block library and the physical-domain elements of `nimblecas.simulation` and the
modules that add to it (`blocks`, `multiphysics`, `thermofluid`, `multibody`, `fields`,
`plate_fields`). Read on 2026-12-23 at commit `58a976d`, from the exported declarations and from
the code that evaluates expressions (`src/tape/tape.cpp`, `src/reader/reader.cppm`).

**Status terms.**

- **function**: an exported declaration; the name is given.
- **written**: built from existing functions with their arguments, as an expression or a
  composition. No new code.
- **by hand**: a `Component` built from its public fields (`equations`, `events`, `samplers`,
  `pins`), with no library function. It is possible, and the user writes it.
- **approx**: possible, but only as an approximation: a discontinuity that is not located as an
  event, or a rational approximation of a delay.
- **missing**: none of the above. Nothing in the expression language, the component fields or the
  library gives it.

**What the expression language can express.** The evaluator (`nimblecas::tape`, `Op` table and
`op_of` in `src/tape/tape.cpp`) knows `+ - * / ^`, and these one-argument functions: `sin cos tan
asin acos atan sinh cosh tanh asinh acosh atanh exp log ln log10 log2 sqrt abs sign erf erfc gamma
lgamma floor`. Two-argument: `atan2`, `min`, `max`. The reader (`reader.cppm`, precedence table)
adds no comparison, no conditional, no `if`, no piecewise form. There is no `mod`, `ceil`, `round`,
`step`, `heaviside`, `clamp` or random function. `time` (`time_symbol()`) and `der` are the only
other names in a component. Each value of `sign` is `1`, `-1` or `0` at zero (`tape.cpp`, the
`Op::sign` case). Expressions built from text go through `parse` (`nimblecas.reader`).

Consequences used below: a step, ramp, saturation, dead zone, modulo, rounding and relay are
written with `max`, `min`, `sign`, `floor`, `abs`. A comparison is written with `sign`, which gives
one half at equality; that is recorded as approx.

## Part 1: block library

### Sources

| Block | Provided by |
| :-- | :--- |
| Constant | `source` with a constant expression |
| Step | approx: `source(name, (1 + sign(time - t0)) / 2)`. Exact: by hand, an `Event` on `time - t0` upward that assigns a discrete variable, read by a `source` |
| Ramp | written: `source(name, max(0, time - t0) * slope)` |
| Sine wave | written: `source` with `A * sin(w * time + phi)` |
| Pulse generator | approx: `source` with `(1 + sign(duty * P - (time - P * floor(time / P)))) / 2`; edges are not located as events |
| Repeating sequence (stairs) | approx: `sampled_block` of a `lookup` on `time - P * floor(time / P)`, with the sampling period as the step length |
| Repeating sequence (linear) | written: `lookup_block` on that periodic time |
| Signal from data | `lookup_block` (piecewise linear, held at the ends) |
| Signal builder | written: `lookup_block`, piecewise linear only; no separate step segments |
| Chirp | written: `source` with `sin(k * time^2 + ...)` |
| Clock (time) | `time_symbol`, or `source` of it |
| Counter | by hand: a `Sampler` that assigns a discrete variable `+1` |
| Signal generator (several waves) | written: one `source` expression that sums the waves |
| Random number | missing. The `nimblecas.rng` module exists, but no simulation source calls it |
| Uniform or Gaussian random | missing |
| Band-limited white noise | missing |

### Sinks

| Block | Provided by |
| :-- | :--- |
| Terminator | written: leave the output pin in `Model::open` |
| Outport / Inport | `Pin` (domain `input` or `output`) |
| Scope, display, XY graph | missing. `series` returns the values of one variable after a run; nothing plots |
| To workspace | written: `series(trajectory, name)` after `simulate` |
| Stop simulation | missing. `simulate` runs to `end`; no stop condition exists |

### Continuous

| Block | Provided by |
| :-- | :--- |
| Integrator | `integrator` |
| Integrator with limits | `limited_integrator`: y' = u between the limits, held at a limit until u turns back |
| Integrator with reset | by hand: an `Event` that assigns `y` |
| Derivative (ideal) | missing: improper, refused by the transfer-function forms |
| Derivative (filtered) | written: `pid_transfer` with `kp = 0`, `ki = 0`, `kd`, `tf` gives `kd s / (1 + tf s)`, then `linear_block` |
| Transfer function | written: `make_transfer`, `to_state_space`, `linear_block` |
| Zero-pole-gain | written: `from_roots` for the polynomials, `make_transfer`, `linear_block`; `to_zpk` reads them back |
| State-space | `linear_block` (with `make_state_space`) |
| PID | written: `Pid` or `design_pid`, then `pid_transfer`, then `linear_block` |
| PID with anti-windup | missing |
| Lead-lag | written: `lead_lag`, then `linear_block` |
| Transport delay | approx: `pade(delay, order)`, `to_state_space`, `linear_block`. `linear_block` refuses a delay, so the exact delay is missing |
| Variable transport delay | missing |

### Discrete

| Block | Provided by |
| :-- | :--- |
| Unit delay | `unit_delay` |
| Zero-order hold | `sampled_block` with the expression `u` (holds the sample at each period) |
| First-order hold | missing |
| Discrete-time integrator | by hand: a `Sampler` that assigns `y := y + T u` to a discrete variable |
| Discrete derivative | written: `unit_delay`, `sum_block` (`u` and minus the delayed `u`), `gain` `1/T` |
| Discrete transfer function | `discrete_block` with `lti::to_state_space` of a `make_transfer` with `dt > 0`: single input, single output, no delay. By hand for FIR (a chain of `unit_delay`) and for IIR (`Sampler`) |
| Discrete PID | `discrete_block` with `lti::to_state_space` of a PID transfer function in z, from `make_transfer` with `dt > 0` (`pid_transfer` is continuous only) |
| Discrete state-space | `discrete_block` (single input, single output, no delay); by hand with `Sampler` for more signals |
| Rate transition | written: each `sampled_block`, `unit_delay` and `Sampler` has its own period and offset (`blocks.cppm`, header note) |

### Discontinuities

| Block | Provided by |
| :-- | :--- |
| Saturation (fixed limits) | written: `function_block(name, max(lo, min(hi, u)))` |
| Saturation (dynamic limits) | by hand: a component with the limits as inputs |
| Dead zone | written: `function_block(name, sign(u) * max(abs(u) - w, 0))` |
| Relay (two level, no hysteresis) | written: `function_block(name, h * sign(u))` |
| Relay with hysteresis | written: `state_machine` with two states and guards on `u - on` and `off - u` |
| Rate limiter | `rate_limiter`: a first-order lag with separate rising and falling rate limits |
| Backlash | `backlash`, approx: a play looked at every period, not located as events. Exact at the looks for an input monotone between them |
| Quantizer | `quantizer`; the value is `quantize`, the expression is `quantized` |
| Coulomb and viscous friction (translational) | `friction`. Coulomb is smoothed by `tanh(v / smoothing)`, so approx |
| Coulomb and viscous friction (rotational) | missing as a part. `JointFriction` in `multibody` acts only inside a mechanism |
| Hit crossing | by hand: an `Event` with `direction`, assigning a discrete `1` |
| Wrap to zero | written: `function_block` with `sign` and `abs` |
| Zero-crossing detector | by hand: an `Event` |

### Logic and relational

| Block | Provided by |
| :-- | :--- |
| Logical NOT | written: `function_block(name, 1 - u)` (inputs 0 or 1) |
| Logical AND | written: `product_block` (inputs 0 or 1) |
| Logical OR, XOR | by hand: a component with `max(u1, u2)`, `abs(u1 - u2)` |
| Relational operator (`<`, `>`, `==`) | approx: `sign(u1 - u2)`, or `(1 + sign(u1 - u2)) / 2`, which is one half at equality |
| Compare to constant | approx: `(1 + sign(u - c)) / 2` as a `function_block` |
| Interval test | approx: `function_block` with `sign` terms |
| Combinational logic (truth table) | missing as a block. `boolean_functions` makes truth tables of bits, not signal blocks |
| Detect rising or falling edge | by hand: an `Event` with direction `+1` or `-1` |

### Math operations

| Block | Provided by |
| :-- | :--- |
| Sum (two inputs) | `sum_block`; more inputs by chaining |
| Gain | `gain` |
| Product (two inputs) | `product_block` |
| Divide (two signals) | by hand: `y * u2 - u1 = 0` |
| Divide by a constant | `gain` |
| Abs | written: `function_block(name, abs(u))` |
| Sign | written: `function_block(name, sign(u))` |
| Sqrt, exp, log, log10, log2 | written: `function_block` (`sqrt`, `exp`, `log` or `ln`, `log10`, `log2`) |
| Trigonometric and hyperbolic | written: `function_block` with `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` |
| Two-argument `atan2` | by hand: a two-input component with `atan2` |
| Power with constant exponent | written: `function_block` with `u^p` |
| Power of two signals | by hand |
| Min and max with a constant | written: `function_block` with `min(u, c)` or `max(u, c)` |
| Min and max of two signals | by hand: a two-input component with `min` or `max` |
| Floor | written: `function_block` with `floor(u)` |
| Ceiling, round | written: `-floor(-u)`; `floor(u + 1/2)` |
| Modulo (floored) | written: `u - m * floor(u / m)` |
| Remainder (truncated) | written: `u - m * sign(u) * floor(abs(u) / m)` |
| Polynomial | written: `function_block` with the polynomial expression |
| Gamma, erf | written: `function_block` with `gamma`, `lgamma`, `erf`, `erfc` |
| Complex arithmetic | missing |
| Matrix and dot product | missing: signals are scalar |
| Integer and bit arithmetic | missing |

### Signal routing

| Block | Provided by |
| :-- | :--- |
| Goto and From (named signal) | written: `connections` between the pins themselves, with no tag |
| Switch (`u1` if `u2 >= t`, else `u3`) | approx: by hand, `u1 (1 + sign(u2 - t)) / 2 + u3 (1 - sign(u2 - t)) / 2`. At equality both get one half |
| Manual switch | written: the switch expression with a constant control |
| Multiport switch | missing |
| Mux | missing: signals are scalar, so there is no vector |
| Demux | missing |
| Bus creator, bus selector | missing |
| Index vector, selector | missing |
| Reshape, concatenate | missing |
| Merge | missing |

### Ports and subsystems

| Block | Provided by |
| :-- | :--- |
| Inport, Outport | `Pin` |
| Atomic or virtual subsystem | `include(model, part, prefix)` (composition, with copies) |
| Model reference | missing: `include` copies the parts |
| Enabled subsystem | `enabled_subsystem` |
| Triggered subsystem (rising edge only) | `triggered_subsystem` |
| Triggered subsystem (falling or either edge) | missing |
| Function-call subsystem | missing |
| If or switch-case action subsystem | missing |
| Variant subsystem | missing |
| Configurable subsystem | missing |
| Terminator, ground | written: leave the pin open in `Model::open` |

### Signal attributes

| Block | Provided by |
| :-- | :--- |
| Fixed-point data type conversion | `quantize`, `quantized`, `quantizer` (`FixedFormat`) |
| Floating-point or integer conversion | missing |
| Rate transition | written: each block's own period and offset |
| Signal dimension, width | missing: scalar signals only |
| Units of a physical pin | `check_units` (checks dimensions, not signal blocks) |

### Lookup tables

| Block | Provided by |
| :-- | :--- |
| 1-D lookup, piecewise linear, held at ends | `lookup`, `lookup_block` |
| 2-D lookup, bilinear, held at edges | `lookup_2d`, `lookup_2d_block` |
| n-D lookup | missing |
| Linear extrapolation | missing: values are held at the ends |
| Cubic or spline interpolation | missing |
| Prelookup (index output) | missing |
| Direct lookup (by index, no interpolation) | missing |
| Lookup with derivative output | missing |

### User-defined functions

| Block | Provided by |
| :-- | :--- |
| Expression, one input | `function_block(name, expr)`, with `expr` from `parse` |
| Expression, several inputs | by hand: a component with inputs `u1`, `u2` and an equation |
| Text model | `parse_model` (kinds listed in `blocks.cppm`) |
| Script or user-code function block | missing |
| Compiled user block (S-function) | missing |
| Generated C++ of a model | `step_source` (no events) and `model_source` (events and samplers). These generate code; they are not blocks |

### State machines

| Block | Provided by |
| :-- | :--- |
| Finite state machine, Moore or Mealy | `state_machine` (`Machine`, transitions with guards and actions) |
| Hierarchical, parallel state chart | `chart_block` (`Chart`, `Region`); no history states |
| Temporal condition (after `t`, for a duration) | written: a memory variable set by an event or action, and `time` in a guard |
| History states | missing (`blocks.cppm` says so) |
| Events broadcast between charts | missing: transitions are guards only |
| Truth table in a state | missing |
| Function call from a chart | missing |

## Part 2: physical-domain elements

### Electrical (across voltage, through current)

| Element | Provided by |
| :-- | :--- |
| Resistor | `resistor` |
| Capacitor (initial voltage) | `capacitor` |
| Inductor (initial current) | `inductor` |
| Voltage source (may use `time`) | `voltage_source` |
| Current source | `current_source` |
| Signal-controlled voltage source | `signal_voltage_source` |
| Voltage sensor | `voltage_sensor` |
| Current sensor | missing |
| Ground | `ground` |
| Diode (exponential) | `diode` |
| Ideal diode | `ideal_diode` |
| Ideal switch (time-controlled) | `ideal_switch` |
| Voltage-controlled switch | missing |
| Ideal transformer | `transformer` |
| Ideal op-amp | `op_amp` |
| DC motor (electromechanical) | `dc_motor` |
| Battery | written: `voltage_source` with `resistor` |
| Nonlinear resistor | by hand: a component with `i = f(v)` |
| Controlled sources (VCVS, VCCS, CCVS, CCCS) | `voltage_controlled_voltage_source`, `voltage_controlled_current_source`, `current_controlled_voltage_source`, `current_controlled_current_source` |
| Zener diode, BJT, MOSFET, thyristor | missing |
| Mutual inductance, coupled inductors | missing |
| Potentiometer | missing |
| Fuse | missing |
| PWM generator and inverter | missing |
| Electrical plate (2-D potential) | `plate_network` with `Domain::electrical` |

### Translational (across position, through force)

| Element | Provided by |
| :-- | :--- |
| Mass | `mass` |
| Spring | `spring` |
| Damper | `damper` |
| Fixed wall | `fixed_point` |
| Force source | `force` |
| Coulomb and viscous friction (smoothed) | `friction` |
| Stiction (sticking) | missing |
| End stops (translational) | missing. `Limit` in `multibody` covers only revolute and prismatic joints |
| Position or velocity sensor | missing |
| Electromagnet (solenoid) | `electromagnet` |
| Piezo actuator or sensor | `piezo` |
| Rack and pinion | missing |
| 1-D thermoelastic bar | `thermoelastic_bar` |
| Euler-Bernoulli cantilever | `cantilever` |

### Rotational (across angle, through torque)

| Element | Provided by |
| :-- | :--- |
| Inertia | `inertia` |
| Torsion spring | `torsion_spring` |
| Torsion damper | `torsion_damper` |
| Fixed angle | `fixed_angle` |
| Torque source | `torque` |
| Ideal gear | `gear` |
| Gear with a loss or efficiency | missing |
| Planetary gear, differential | missing |
| Belt or chain drive | missing |
| Coulomb and viscous friction | missing as a part (see `JointFriction` under multibody) |
| Backlash | missing |
| Clutch or brake | missing |
| Rotary end stop | missing as a part (see `Limit` under multibody) |
| Rotational sensor | missing |
| DC motor | `dc_motor` |

### Multibody (rigid bodies in the plane and in space)

| Element | Provided by |
| :-- | :--- |
| Point mass in the plane | `point_mass_2d` |
| Anchor in the plane | `anchor_2d` |
| Massless rod in the plane | `rod_2d` |
| Spring in the plane | `spring_2d` |
| Rigid body in the plane | `rigid_body_2d` |
| Point mass in space | `point_mass_3d` |
| Anchor in space | `anchor_3d` |
| Massless rod in space | `rod_3d` |
| Rigid body in space | `RigidBody`, with `Mechanism` and `simulate_mechanism` |
| Joints: spherical, revolute, universal, cylindrical, prismatic, fixed | `Joint` with `JointType` |
| Bushing (spring and damper between bodies) | `Bushing` |
| Motor or other load on a joint | `Load` |
| Joint travel limit (impact, restitution) | `Limit` |
| Joint friction (revolute, prismatic) | `JointFriction` (no sticking) |
| Point against a fixed plane (impact) | `Contact` |
| Angular momentum | `angular_momentum` |
| Contact between bodies, shapes | missing |
| Gear or cam constraint in space | missing |
| Rolling wheel or tyre contact | missing |
| Flexible bodies | missing |

### Thermal (across temperature, through heat flow)

| Element | Provided by |
| :-- | :--- |
| Heat capacitor | `heat_capacitor` |
| Thermal conductor | `thermal_conductor` |
| Convection | `convection` |
| Radiation (Stefan-Boltzmann) | `radiation` |
| Heat source | `heat_source` |
| Temperature source | `temperature_source` |
| Thermistor | `thermistor` |
| Thermoelectric (Seebeck, Peltier, Joule) | `thermoelectric` |
| Joule heating of a rod | `electrothermal_rod` |
| Heated pipe (fluid with heat) | `heated_pipe` |
| Exothermic reaction | `arrhenius_reaction` (heat into the thermal port) |
| Heat exchanger, ideal (constant heat capacities) | `heat_exchanger`, `heat_exchanger_effectiveness` |
| 1-D conduction | `heat_rod` |
| 1-D conduction, spectral | `spectral_rod` |
| 2-D conduction | `heat_plate`, `plate_conductance`, `plate_network` |
| 3-D conduction | missing |
| Heat pipe | missing |
| Phase change of a material | missing |

### Incompressible fluid (across pressure, through volume flow)

| Element | Provided by |
| :-- | :--- |
| Open tank (gravity head) | `tank` |
| Pipe (linear resistance) | `pipe` |
| Pump (pressure rise) | `pump`. The rise is an expression, so a pump curve is written in the pump's own flow variable `a_f` |
| Reservoir (fixed pressure) | `reservoir` |
| Orifice (quadratic, smoothed near zero) | `orifice` |
| Accumulator (compliance) | `accumulator` |
| Heated pipe | `heated_pipe` |
| Turbulent pipe friction (Darcy-Weisbach) | missing |
| Junction with momentum | missing |

### Hydraulic

| Element | Provided by |
| :-- | :--- |
| Hydraulic cylinder | `piston` (fluid port and translational flange) |
| Hydraulic line with waves | `fluid_line` |
| Accumulator | `accumulator` |
| Orifice | `orifice` |
| Check valve, relief valve | missing |
| Directional or spool valve | missing |
| Variable orifice | missing |
| Hydraulic motor, variable displacement pump | missing |

### Gas (pneumatic: absolute pressure, through mass flow; thermal: temperature and enthalpy)

| Element | Provided by |
| :-- | :--- |
| Isothermal gas volume | `gas_volume` |
| Isothermal gas restriction | `gas_restriction` |
| Isothermal gas reservoir | `gas_reservoir` |
| Gas volume with energy | `thermal_gas_volume` |
| Gas restriction with energy | `thermal_gas_restriction` |
| Gas reservoir with fixed state | `thermal_gas_reservoir` |
| Gas species and mixture | `gas_species`, `gas_mixture`, `gas_constant_of`, `heat_capacity_ratio` |
| Pneumatic cylinder | missing. `piston` is for fluids |
| Choked flow (nozzle) | missing: the restriction is not choked |
| Compressor, turbine | missing |
| Check valve, pressure regulator | missing |
| Condensation in a gas network | missing |

### Moist air

| Element | Provided by |
| :-- | :--- |
| Humidity ratio | `humidity_ratio` |
| Relative humidity | `relative_humidity` |
| Moist-air enthalpy | `moist_air_enthalpy` |
| Dew point | `dew_point` |
| Wet-bulb temperature | `wet_bulb` |
| Moist-air volume and flows (no condensation) | written: `thermal_gas_volume` and `thermal_gas_restriction` with the species `air` and `water_vapour` |
| Condensation, fog | missing |
| Cooling coil with condensation | missing |
| Humidifier | missing |

### Two-phase (water and steam)

| Element | Provided by |
| :-- | :--- |
| Saturation pressure from temperature | `water_saturation_pressure` |
| Saturation temperature from pressure | `water_saturation_temperature` |
| Saturation properties | `water_saturation` |
| Two-phase state from mass, energy, volume | `two_phase_state` |
| Boiling vessel (steam and water pins) | `two_phase_tank` |
| Water and steam restriction | `water_restriction` |
| Water reservoir (fixed pressure and enthalpy) | `water_reservoir` |
| Subcooled liquid, superheated steam | missing: refused |
| Two-phase pipe with boiling | missing |
| Condenser (phase change in a heat exchanger) | missing |
| Steam turbine | missing |

### Magnetic (across magnetomotive force, through rate of flux)

| Element | Provided by |
| :-- | :--- |
| Reluctance (also an air gap) | `reluctance` |
| Saturable core | `saturable_core` |
| Winding (electrical to magnetic) | `winding` |
| Magnetic ground | `magnetic_ground` |
| Electromagnet with translational flange | `electromagnet` |
| Ideal transformer | `transformer` (electrical) |
| Permanent magnet | missing |
| Hysteresis and eddy-current losses | missing |
| Flux sensor | missing |

### Chemical (across concentration, through molar flow)

| Element | Provided by |
| :-- | :--- |
| Well-mixed species in a volume | `species` |
| Mass-action reaction (reversible when both rates are given) | `reaction` |
| Arrhenius reaction with heat | `arrhenius_reaction` |
| Gas mixture composition | `gas_mixture` |
| Species convected in a pipe | missing |
| Rate law other than mass action (for example Michaelis-Menten) | by hand: a component with a custom rate expression |
| Electrochemical cell, battery | missing |

### Electromechanical

| Element | Provided by |
| :-- | :--- |
| DC motor | `dc_motor` |
| DC motor with gearbox | written: `dc_motor` and `gear` |
| Piezo actuator or sensor | `piezo` |
| Electromagnet, solenoid | `electromagnet` |
| Thermoelectric module | `thermoelectric` |
| AC machines (induction, synchronous, permanent-magnet) | missing |
| Stepper or brushless DC motor | missing |
| Encoder or tachometer | missing |
| Inverter or motor drive | missing |

### Spatially distributed fields (one dimension unless stated)

| Element | Provided by |
| :-- | :--- |
| Heat conduction, linear finite elements | `heat_rod` |
| Joule heating in a rod | `electrothermal_rod` |
| Thermal expansion of a bar | `thermoelastic_bar` |
| Euler-Bernoulli beam (cantilever) | `cantilever` |
| Reaction-diffusion | `reaction_diffusion` |
| Diffusion by Chebyshev collocation | `spectral_rod` |
| Waves in a compressible liquid | `fluid_line` |
| 2-D heat conduction (triangles) | `heat_plate`, `plate_conductance`, `plate_network` |
| 2-D electric conduction | `plate_network` with `Domain::electrical` |
| 3-D conduction | missing |
| Advection or convection-diffusion | missing |
| Wave equation (string, membrane) | missing |
| 2-D elasticity, plate bending | missing |
| Fluid flow (Navier-Stokes) | missing |
| Finite-volume transport | missing |

## Most useful missing

1. Exact transport delay and variable delay. `linear_block` refuses a delay; `pade` only approximates it.
2. Discrete-time blocks with several inputs or outputs, and first-order hold. `discrete_block` takes one input and one output.
3. Vector signals: mux, demux, bus, selector. Every signal is one scalar.
4. Random and noise sources (random number, white noise). `nimblecas.rng` exists but no source uses it.
5. Reusable discontinuity parts: rotational Coulomb friction, hit crossing, stop. Each is currently by hand.
6. The common semiconductors (BJT, MOSFET, Zener).
7. End stops and stiction for translational and rotational parts, and planetary and belt drives.
8. Valves (check, relief, directional), a pneumatic cylinder, turbulent pipe friction.
9. Integrator reset, and PID anti-windup.
10. Lookup tables: n-D, linear extrapolation, cubic interpolation.
11. Scope and display, and a stop condition for `simulate`.
12. Condensation in gas and moist-air networks, and phase change in heat exchangers.
13. AC machines and power electronics.
14. 3-D conduction and elasticity, and the wave and flow fields.
