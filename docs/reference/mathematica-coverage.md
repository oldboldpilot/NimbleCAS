# Wolfram Language coverage

The function list is that of the Wolfram Language's public documentation (<https://reference.wolfram.com/language/>): the guide pages listed at the end ("Pages used"), read on 2026-12-23. It has 2456 names, each counted once, in the first area that fits. Names belong to their owners; the remarks are our own words.

Purpose: which of these functions NimbleCAS has, and what is missing.

- **Covered:** an exported function does the job, within the limits its reference page states.
- **Partly:** something named in the last column is missing.
- **Missing:** no exported function.
- **Outside the scope:** knowledge bases, notebooks and interfaces, sound, images and machine learning, options and styles of other functions, and list, string and storage operations that the C++ language or standard library has.

The classification was made from the exported names, their declarations and the comments above them; nothing was run for it. Every function named in a table is checked to exist in the catalogue of exported functions. It does not say that results or speed are equal; a similar name alone does not count.

Entries called BL-... are rows of docs/agentic/BACKLOG.md that will add them.

| Area | Covered | Partly | Missing | Outside | All |
| :-- | --: | --: | --: | --: | --: |
| Numerical analysis | 43 | 11 | 29 | 62 | 145 |
| Calculus | 61 | 51 | 54 | 11 | 177 |
| Differential equations | 52 | 26 | 6 | 3 | 87 |
| Integral and discrete transforms | 60 | 1 | 35 | 12 | 108 |
| Equation solving | 21 | 12 | 2 | 12 | 47 |
| Optimization | 14 | 8 | 14 | 7 | 43 |
| Linear algebra and tensors | 89 | 11 | 27 | 44 | 171 |
| Algebra | 43 | 8 | 33 | 24 | 108 |
| Number theory | 62 | 7 | 19 | 31 | 119 |
| Special functions | 149 | 24 | 52 | 18 | 243 |
| Discrete mathematics | 56 | 0 | 27 | 34 | 117 |
| Graphs | 125 | 2 | 7 | 56 | 190 |
| Geometry | 80 | 50 | 66 | 37 | 233 |
| Probability and statistics | 132 | 16 | 139 | 42 | 329 |
| Signal processing | 24 | 5 | 5 | 19 | 53 |
| Control | 44 | 5 | 11 | 11 | 71 |
| Logic | 9 | 3 | 2 | 12 | 26 |
| Finance | 13 | 0 | 1 | 8 | 22 |
| Units | 16 | 2 | 2 | 6 | 26 |
| Visualization | 91 | 0 | 0 | 50 | 141 |
| **All** | **1184** | **242** | **531** | **499** | **2456** |

## Numerical analysis

| Covered | By | Remark |
| :-- | :-- | :-- |
| NIntegrate | [quadrature](quadrature.md): `integrate_adaptive`, `integrate_endpoint_singular`, `integrate_principal_value`, `integrate_box`; [qmc](qmc.md): `adaptive_qmc`; [montecarlo](montecarlo.md): `integrate`; [oscillatory](oscillatory.md): `integrate_oscillatory`, `integrate_fourier`; [region_quadrature](region_quadrature.md): `integrate_simplices`, `integrate_ball`, `integrate_unbounded_box` |  |
| NDSolve | [odesolve](odesolve.md): `solve_ivp`, `solve_bvp_collocation`; [finite_elements](finite_elements.md): `solve_elliptic`, `solve_parabolic`; [finite_volumes](finite_volumes.md): `solve_finite_volumes`; [daenl](daenl.md): `solve_nonlinear_dae` |  |
| NSolve | [solve](solve.md): `solve_poly`; [groebner](groebner.md): `solve_system`; [certified_roots](certified_roots.md): `enclose_roots`, `enclose_solutions` | Transcendental equations and systems on a finite range, given as code |
| NSum | [numerical_limits](numerical_limits.md): `infinite_sum`; [extrapolation](extrapolation.md): `levin_u`, `wynn_epsilon`, `euler_transform` |  |
| Norm | [special](special.md): `vector_norm_p`, `complex_vector_norm_p`, `matrix_norm_1`, `matrix_norm_inf`; [svd](svd.md): `matrix_norm_2`, `schatten_norm` |  |
| IntegerDigits, FromDigits | [arithmetic_algorithms](arithmetic_algorithms.md): `to_base`, `from_base` |  |
| Threshold | [wavelet_design](wavelet_design.md): `apply_threshold` |  |
| ModularInverse | [numbertheory](numbertheory.md): `mod_inverse` |  |
| SetAccuracy, SetPrecision | [bigfloat](bigfloat.md): `BigFloat::with_precision`; [bigdecimal](bigdecimal.md): `BigDecimal::round` |  |
| Interval | [interval_arithmetic](interval_arithmetic.md): `RealEnclosure`, `EnclosedJet` |  |
| IntervalIntersection, IntervalUnion, IntervalMemberQ | [interval_arithmetic](interval_arithmetic.md): `common_part`, `disjoint_union`, `RealEnclosure` |  |
| RootIntervals | [roots](roots.md): `isolate_real_roots`, `count_real_roots` |  |
| ArcLength | [diffgeom](diffgeom.md): `arc_length` |  |
| BarChart, ListPlot, ListLinePlot | [plot](plot.md): `BarLayer`, `XyLayer` |  |
| ListLogPlot, DateListPlot | [plot](plot.md): `XyLayer`, `log_ticks`, `date_ticks` |  |
| Mean, StandardDeviation, Covariance | [stats](stats.md): `mean`, `covariance`; [statbase](statbase.md): `real_variance`; [analytics](analytics.md): `stddev` |  |
| NormalDistribution | [distributions](distributions.md): `normal_distribution` |  |
| BezierFunction, BSplineFunction | [splines](splines.md): `BezierCurve`, `BSpline`, `NurbsCurve` | Curves only |
| Interpolation, ListInterpolation, InterpolatingFunction | [splines](splines.md): `CubicSpline`, `HermiteSpline`; [interpolation](interpolation.md): `BarycentricInterpolant`; [grid_interpolation](grid_interpolation.md): `GridInterpolant`; [scattered_interpolation](scattered_interpolation.md): `RadialInterpolant` | The splines of the first module are exact |
| InterpolatingPolynomial | [interpolation](interpolation.md): `lagrange_polynomial`, `newton_polynomial`, `hermite_polynomial` |  |
| FunctionInterpolation | [collocation](collocation.md): `fit_chebyshev` |  |
| Fit, LeastSquares | [statinfer](statinfer.md): `ols`, `weighted_ols`; [dense_solvers](dense_solvers.md): `minimum_norm_least_squares`, `equality_least_squares`, `bounded_least_squares` |  |
| ExponentialMovingAverage | [timeseries](timeseries.md): `exponential_smoothing`; [riskextra](riskextra.md): `ew_mean` |  |
| Fourier, InverseFourier | [transforms](transforms.md): `dft`, `inverse_dft`, `dft_nd`; [fft](fft.md): `fft_real` |  |
| DiscreteWaveletTransform | [wavelets](wavelets.md): `dwt_multi`, `dwt_2d` |  |
| WaveletThreshold | [wavelet_design](wavelet_design.md): `denoise`, `apply_threshold` |  |
| ListConvolve, ListCorrelate | [fft](fft.md): `convolve`; [transforms](transforms.md): `circular_convolution`, `correlation` |  |
| Quantity | [units](units.md): `Quantity`, `UnitTable::parse_quantity`; [quantities](quantities.md): `sum_of`, `product_of`, `evaluate_quantities` | See Units |

| Partly | By | Missing |
| :-- | :-- | :-- |
| NMinimize | [metaheuristics](metaheuristics.md): `differential_evolution`, `simulated_annealing`; [optimize](optimize.md): `nelder_mead`, `multistart` | No nonlinear constraints |
| MovingAverage | [dsp](dsp.md): `fir_filter`; [filters](filters.md): `savitzky_golay` | With a kernel of the caller |
| N | [evalnum](evalnum.md): `eval_double`; [symconst](symconst.md): `evaluate_constant` | Arbitrary precision only for constants and their combinations, not for special functions |
| RealDigits | [bigfloat](bigfloat.md): `BigFloat::to_string` | Decimal only, no digits of a real number in another base |
| CForm | [latex](latex.md): `to_cpp` | C++ text, no C text |
| LogisticSigmoid | [distributions](distributions.md): `logistic_distribution` | Only as a distribution function |
| CenteredInterval | [hypergeometric_functions](hypergeometric_functions.md): `WideBall`; [tensor_algebra](tensor_algebra.md): `Enclosure` | Types for one purpose each: no complex interval |
| Region, RegionMember | [finite_elements](finite_elements.md): `SimplexMesh`; [computational_geometry](computational_geometry.md): `locate` | No region algebra; see Geometry |
| TransformedDistribution | [random_variables](random_variables.md): `image_density`, `MonotoneMap`, `closed_combination`; [distributions](distributions.md): `affine_distribution` | Monotone maps and sums; not a general function of several variables |
| FindFit | [nlsolve](nlsolve.md): `levenberg_marquardt` | Parameters only: no standard errors, no prediction bands |

**Missing**

- Piecewise (no expression with conditions, so `diff`, `symint` and `limits` refuse such functions)
- SawtoothWave, SquareWave, TriangleWave, UnitBox, UnitTriangle, DiscreteIndicator (no symbols for these functions)
- Around, VectorAround, AroundReplace, MeanAround, ComputeUncertainty (no numbers with an uncertainty)
- FindFormula (no search for a formula (symbolic regression))
- EstimatedBackground, FindPeaks (no peak detection)
- MovingMedian, MovingMap, MedianFilter, GaussianFilter, LaplacianFilter, ArrayFilter, WienerFilter (`adaptive.wiener_fir` designs a filter, but none of these acts on data; savitzky_golay does smooth)
- CellularAutomaton (`automata` has Turing machines and finite automata, no cellular ones)
- ListDeconvolve (no deconvolution)
- Standardize, DeleteAnomalies, DeleteMissing, Missing, SynthesizeMissingValues (no handling of missing values)

**Outside the scope**

- Abs, Conjugate, Im, Re, I, Boole, Ceiling, Clip, Chop, Floor, FractionalPart, GCD, Greater, GreaterEqual, IntegerPart, Less, LessEqual, Max, Min, Mod, Quotient, Rescale, Round, Sign, RealAbs, RealSign, Ramp, Unitize, UnitStep, MixedFractionParts, MachineNumberQ, MachinePrecision, NumericalOrder, True, False, IntegerQ, MinMax: the C++ language and standard library have it for numbers
- Accuracy, AccuracyGoal, PrecisionGoal, WorkingPrecision, Precision, Method, EvaluationMonitor, StepMonitor, Compiled, NumberMarks, InputForm, NumberForm: options and printing: here fields of the options structures
- DateBounds, DateInterval, DateOverlapsQ, DateWithinQ, MaxDate, MinDate: calendar data
- IntervalMarkers, IntervalMarkersStyle: options of plots
- Accumulate, Differences, Normalize: one line with the standard library
- FindRepeat, FindTransientRepeat: lists

## Calculus

| Covered | By | Remark |
| :-- | :-- | :-- |
| D, Derivative | [diff](diff.md): `differentiate`; [vectorcalc](vectorcalc.md): `directional_derivative` |  |
| Dt | [vectorcalc](vectorcalc.md): `total_derivative` |  |
| ImplicitD | [implicit](implicit.md): `implicit_derivative` |  |
| Grad, Div, Curl, Laplacian | [vectorcalc](vectorcalc.md): `gradient`, `divergence`, `curl`, `laplacian`; [tensor](tensor.md): `laplace_beltrami` |  |
| ComposeSeries, InverseSeries | [powerseries](powerseries.md): `PowerSeries::compose`; [umbral](umbral.md): `series_reversion`; [implicit](implicit.md): `lagrange_inversion` |  |
| PadeApproximant | [pade](pade.md): `pade`; [contfrac](contfrac.md): `viskovatov` |  |
| NProduct | [numerical_limits](numerical_limits.md): `infinite_product` |  |
| SumConvergence | [analysis](analysis.md): `ratio_test`, `root_test`, `integral_test`, `alternating_series_test`, `raabe_test`, `gauss_test`, `p_series_test` |  |
| LinearRecurrence, RecurrenceTable | [rsolve](rsolve.md): `solve_linear_recurrence`, `solve_first_order`, `linear_nth_term`, `linear_iterate` | Linear recurrences |
| GeneratingFunction | [recurrence](recurrence.md): `generating_function` |  |
| RFixedPoints, RStabilityConditions | [discrete_maps](discrete_maps.md): `find_periodic_point`; [bifurcation](bifurcation.md): `analyze_bifurcation` | Numeric |
| ZTransform | [ztransform](ztransform.md): `z_transform` |  |
| LaplaceTransform | [laplace](laplace.md): `laplace_transform` |  |
| PolynomialExpressionQ, RationalExpressionQ | [polyexpr](polyexpr.md): `to_polynomial` | By its error |
| Orthogonalize | [qrschur](qrschur.md): `exact_orthogonal_qr`; [numeric_forms](numeric_forms.md): `householder_qr` |  |
| ArcCurvature, FrenetSerretSystem | [diffgeom](diffgeom.md): `curvature`, `torsion`, `unit_tangent`, `principal_normal`, `binormal` |  |
| CoordinateTransform, TransformedField | [tensor_algebra](tensor_algebra.md): `change_coordinates`, `CoordinateMap` |  |
| ToSphericalCoordinates, FromSphericalCoordinates | [astro_time](astro_time.md): `spherical_from_vector`, `vector_from_spherical` |  |
| BernoulliB, EulerE | [bernoulli_polynomials](bernoulli_polynomials.md): `bernoulli_number`; [bigcombinatorics](bigcombinatorics.md): `euler_number` | Numbers; polynomials are in `umbral` |
| HarmonicNumber | [combinatorics](combinatorics.md): `harmonic`, `generalized_harmonic` |  |
| StirlingS1, StirlingS2, Binomial, Factorial, Factorial2, FactorialPower, Fibonacci, LucasL, CatalanNumber, BellB | [bigcombinatorics](bigcombinatorics.md): `stirling_first_unsigned`, `stirling_second`, `binomial`, `factorial`, `double_factorial`, `falling_factorial`, `fibonacci`, `lucas`, `catalan`, `bell` |  |
| MatrixPower | [matrix_functions](matrix_functions.md): `primary_matrix_function` |  |
| PolyGamma, Zeta, LerchPhi, PolyLog | [special](special.md): `polygamma`, `riemann_zeta`, `lerch_phi`, `complex_polylog` |  |
| QFactorial | [q_polynomials](q_polynomials.md): `gaussian_polynomial`; [q_functions](q_functions.md): `q_gamma` |  |
| PrincipalValue | [quadrature](quadrature.md): `integrate_principal_value` |  |
| ComplexPlot | [plot](plot.md): `DomainLayer`; [draw](draw.md): `domain_plot` |  |
| VectorPlot, StreamPlot, ListVectorPlot | [plot](plot.md): `FieldLayer`; [draw](draw.md): `vector_field_plot`, `phase_portrait` |  |
| DiscretePlot, ListStepPlot | [plot](plot.md): `XyLayer` |  |
| RandomComplex | [rng](rng.md): `Rng` |  |
| ComplexPlot3D, VectorPlot3D, DiscretePlot3D | [space_plot](space_plot.md): `Plot3::complex_surface`, `Plot3::vector_field`, `Plot3::bars`, `Plot3::stems` |  |
| AbsArgPlot, ReImPlot | [field_plots](field_plots.md): `abs_arg_plot`, `re_im_plot` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| RSolve, RSolveValue | [rsolve](rsolve.md): `solve_linear_recurrence`, `solve_first_order` | Linear with constant coefficients, and first order |
| DSolve | [operator_method](operator_method.md): `solve_linear_ode`, `solve_cauchy_euler`, `particular_solution`; [pde_analysis](pde_analysis.md): `solve_transport`; [pde_separation](pde_separation.md): `separate_variables`; [ode](ode.md): `solve_higher_order` | Linear equations with constant coefficients and Cauchy-Euler; others only as series |
| Integrate | [integrate](integrate.md): `integrate_rational`, `integrate_rational_extended`; [symint](symint.md): `integrate`, `integrate_definite` | Rational functions completely, other integrands by rules; no Risch algorithm, no multiple integrals, definite integrals only from an antiderivative |
| Limit | [limits](limits.md): `limit`, `limit_at_infinity` | Rational functions and quotients by L'Hopital; no nested exponentials (Gruntz) |
| DiscreteLimit | [numerical_limits](numerical_limits.md): `sequence_limit` | A number with an error estimate, no symbolic limit |
| Series, SeriesCoefficient, Normal, O | [series](series.md): `taylor_coefficients`, `taylor_polynomial`; [powerseries](powerseries.md): `PowerSeries`; [laurent](laurent.md): `Laurent` | Taylor series of expressions, Laurent series of rational functions; no fractional or logarithmic terms (Puiseux) |
| AsymptoticDSolveValue | [singpert](singpert.md): `matched_asymptotic` | Two-point problems with a boundary layer only |
| Sum | [rsolve](rsolve.md): `gosper`; [umbral](umbral.md): `umbral_sum` | Hypergeometric terms with a closed form, and polynomials; no Zeilberger, no infinite sums |
| FindLinearRecurrence, FindGeneratingFunction, FindSequenceFunction | [recurrence](recurrence.md): `generating_function`; [pade](pade.md): `pade` | No search for a recurrence behind given numbers (Berlekamp-Massey over the rationals) |
| Convolve | [inteq](inteq.md): `volterra_convolution_laplace` | Only inside the Volterra solver |
| FunctionDomain, FunctionRange, FunctionContinuous, FunctionDiscontinuities, FunctionSingularities, FunctionSign, FunctionMonotonicity, FunctionConvexity, FunctionInjective, FunctionBijective, FunctionSurjective, FunctionPeriod, FunctionAnalytic, FunctionMeromorphic, FunctionPoles | [roots](roots.md): `isolate_real_roots` | Only what follows from the real roots of a polynomial; no property test for an expression |
| Maximize, Minimize, ArgMax, ArgMin, MaxValue, MinValue | [lp](lp.md): `maximize`; [integer_programming](integer_programming.md): `maximize_integer` | Exact for linear problems; no exact polynomial optimization |
| Area, Volume, RegionMeasure, RegionDistance | [diffgeom](diffgeom.md): `area_element`; [computational_geometry](computational_geometry.md): `twice_area`; [finite_elements](finite_elements.md): `check_mesh` | Polygons and meshes; no measure of a region given by inequalities |
| CoordinateTransformData, CoordinateChartData | [tensor](tensor.md): `make_metric` | The caller gives the map; no table of named coordinate systems |
| ContinuedFractionK | [contfrac](contfrac.md): `from_rational`, `SeriesCF` | No evaluation of a continued fraction with general terms |
| Residue, ResidueSum | [laurent](laurent.md): `Laurent::residue`, `Laurent::from_rational_function` | Rational functions at a rational point; the complex analysis work (BL-014a) holds the rest |
| FunctionExpand, ExpToTrig, LogicalExpand | [expr_operators](expr_operators.md): `elementary_form` | Few rules |
| Coefficient, CoefficientList | [polyexpr](polyexpr.md): `to_polynomial`; [expr_operators](expr_operators.md): `polynomial_terms` | Polynomials in one variable |

**Missing**

- IntegrateChangeVariables, DSolveChangeVariables (no change of variables on an unevaluated integral or equation)
- Asymptotic, AsymptoticIntegrate, AsymptoticSum, AsymptoticProduct, AsymptoticSolve, AsymptoticEqual, AsymptoticEquivalent, AsymptoticGreater, AsymptoticGreaterEqual, AsymptoticLess, AsymptoticLessEqual, DiscreteAsymptotic, AsymptoticExpectation, AsymptoticProbability, AsymptoticRSolveValue (other workers hold gauge functions and perturbation (BL-014d))
- Product (no symbolic product)
- DifferenceRoot, DifferenceRootReduce, DifferentialRoot, DifferentialRootReduce (no holonomic functions as objects)
- DifferenceDelta, DifferenceQuotient, DiscreteRatio, DiscreteShift, Ratios (no symbolic difference operators; `umbral` has the delta operators on polynomials)
- FourierTransform (symbolic; the discrete one is in `transforms`)
- DiracDelta, DiracComb, HeavisideTheta, HeavisidePi, HeavisideLambda (no generalized functions)
- LineIntegrate, SurfaceIntegrate, NLineIntegrate, NSurfaceIntegrate (no integral over a curve or surface as a function)
- ContourIntegrate, NContourIntegrate, ComplexExpand (BL-014a)
- Reduce (no decision over the reals)
- MaxLimit, MinLimit, DiscreteMaxLimit, DiscreteMinLimit, TruncateSum, Casoratian, FourierSequenceTransform, AlternatingFactorial, AlternatingHarmonicNumber, HyperHarmonicNumber, MultipleHarmonicNumber, NorlundB, Fibonorial

**Outside the scope**

- ToPolarCoordinates, FromPolarCoordinates, AbsArg, ReIm, Arg: std::polar and std::arg
- Table, Assuming, Assumptions, GenerateConditions, PerformanceGoal, StrictInequalities: language and options

## Differential equations

| Covered | By | Remark |
| :-- | :-- | :-- |
| Wronskian | [operator_method](operator_method.md): `solve_linear_ode`, `complementary_basis` | Linear with constant coefficients and Cauchy-Euler; nonlinear equations have series solutions (`ode`), no closed forms |
| NDSolveValue | [odesolve](odesolve.md): `solve_ivp` |  |
| WhenEvent, DiscreteVariables | [odesolve](odesolve.md): `OdeEvent`; [simulation](simulation.md): `simulate` |  |
| CompleteIntegral | [pde_analysis](pde_analysis.md): `complete_integral` |  |
| DFixedPoints, DStabilityConditions | [bifurcation](bifurcation.md): `analyze_bifurcation`; [planar_systems](planar_systems.md): `planar_equilibria`, `smooth_equilibrium`; [dynamics](dynamics.md): `classify_linear_stability` |  |
| NBodySimulation | [three_body](three_body.md): `nbody_integrate` |  |
| SystemModelSimulate | [simulation](simulation.md): `simulate`; [modelica](modelica.md): `import_modelica` |  |
| DirichletCondition, NeumannValue | [finite_elements](finite_elements.md): `EllipticProblem` |  |
| Plot | [plot](plot.md): `FunctionLayer`; [draw](draw.md): `plot` |  |
| DiffusionPDETerm, ConvectionPDETerm, ConservativeConvectionPDETerm, ReactionPDETerm, SourcePDETerm, LaplacianPDETerm, DerivativePDETerm, PoissonPDEComponent | [finite_elements](finite_elements.md): `EllipticProblem`, `ParabolicProblem` |  |
| WavePDEComponent | [finite_elements](finite_elements.md): `solve_wave`; [finite_differences](finite_differences.md): `solve_wave_grid` |  |
| SolidMechanicsPDEComponent, SolidMechanicsStrain, SolidMechanicsStress, SolidFixedCondition, SolidDisplacementCondition, SolidBoundaryLoadValue | [finite_elements](finite_elements.md): `solve_elasticity`, `ElasticityProblem` |  |
| HeatTransferPDEComponent, HeatTemperatureCondition, HeatFluxValue, HeatInsulationValue, HeatOutflowValue, HeatSymmetryValue, HeatTransferValue | [finite_elements](finite_elements.md): `solve_parabolic` |  |
| SchrodingerPDEComponent | [wave_mechanics](wave_mechanics.md): `evolve_wave`, `bound_states` | One dimension |
| ElectrostaticPDEComponent, ElectricPotentialCondition, ElectricFluxDensityValue, ElectricSymmetryValue, ElectricCurrentPDEComponent | [finite_elements](finite_elements.md): `solve_elliptic` | As a scalar elliptic problem |
| MassTransportPDEComponent, MassConcentrationCondition, MassFluxValue, MassImpermeableBoundaryValue, MassOutflowValue, MassSymmetryValue, MassTransferValue | [finite_elements](finite_elements.md): `solve_parabolic` |  |
| GreenFunction | [exact_green](exact_green.md): `ode_green`, `causal_green`, `system_green`; [numerical_green](numerical_green.md): `NumericalGreen`; [singular_green](singular_green.md): `radial_green`; [free_green](free_green.md): `helmholtz_free`, `heat_free`, `wave_free`; [tensor_green](tensor_green.md): `kelvin_tensor`, `stokes_tensor`; [product_green](product_green.md): `product_green`; [round_green](round_green.md): `round_green`; [planar_green](planar_green.md): `conformal_green`; [layer_potentials](layer_potentials.md): `curve_green` | Symbolic for ordinary equations with solutions that are known; for partial equations values at two points |
| Ball, Disk, MeshRegion, BoundaryMeshRegion | [finite_elements](finite_elements.md): `disk_mesh`, `box_mesh`, `SimplexMesh`, `select_cells` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| DSolveValue | [operator_method](operator_method.md): `solve_linear_ode` | As DSolve |
| NDEigensystem, NDEigenvalues | [collocation](collocation.md): `collocation_eigenvalues`; [pde_separation](pde_separation.md): `sturm_liouville_modes`, `expand_in_modes` | One variable, and boxes and disks by separation; no finite element eigenproblem |
| ParametricNDSolve, ParametricNDSolveValue, ParametricFunction | [odesolve](odesolve.md): `solve_sensitivities`; [parametric_bvp](parametric_bvp.md): `solve_parametric_bvp` | First derivatives with respect to the parameters, and parameters found from conditions; no function object |
| DEigensystem, DEigenvalues | [pde_separation](pde_separation.md): `sturm_liouville_modes` | Numeric; boxes and disks by separation |
| PeriodicBoundaryCondition | [finite_differences](finite_differences.md): `march_scheme`; [spectral](spectral.md): `fourier_periodic_solve`; [finite_volumes](finite_volumes.md): `FvOptions` | Not in the finite elements |
| FluidFlowPDEComponent, FluidViscosity, FluidViscousStress | [finite_elements](finite_elements.md): `solve_stokes` | Slow flow (Stokes) only, no Navier-Stokes |
| HeatRadiationValue | [heat_radiation](heat_radiation.md): `solve_enclosure` | Not as a boundary condition of the finite elements |
| HelmholtzPDEComponent, AcousticPDEComponent, AcousticSoundHardValue, AcousticSoundSoftCondition, AcousticNormalVelocityValue, AcousticPressureCondition | [finite_elements](finite_elements.md): `solve_wave`; [collocation](collocation.md): `helmholtz_box` | No complex-valued problem in the frequency domain |
| MagnetostaticPDEComponent, MagneticPDEComponent, MagneticFieldIntensity, MagneticFluxDensity, MagneticFluxDensityValue, MagneticPotentialCondition, MagneticSymmetryValue | [finite_elements](finite_elements.md): `solve_elliptic` | Plane problems with a scalar potential; no edge elements |

**Missing**

- AcousticAbsorbingValue, AcousticImpedanceValue, AcousticRadiationValue (needs complex finite elements)
- ImplicitRegion (no mesh generator for a domain given by inequalities)
- VonMisesStress, EquivalentStrain

**Outside the scope**

- DependentVariables, Inactive: expression language
- NeumannBoundaryUnitNormal: notation

## Integral and discrete transforms

| Covered | By | Remark |
| :-- | :-- | :-- |
| InverseZTransform | [ztransform](ztransform.md): `inverse_ztransform` |  |
| ListFourierSequenceTransform, ListZTransform | [filters](filters.md): `transfer_response`; [transforms](transforms.md): `goertzel` |  |
| DirichletConvolve | [integers](integers.md): `dirichlet_convolution` |  |
| ExponentialGeneratingFunction | [bigpowerseries](bigpowerseries.md): `BigPowerSeries`; [umbral](umbral.md): `ShefferSequence` |  |
| MomentGeneratingFunction, CharacteristicFunction, CumulantGeneratingFunction | [probdist](probdist.md): `characteristic_function`; [random_variables](random_variables.md): `characteristic_value`, `cumulant_generating` |  |
| DiscreteChirpZTransform, DiscreteHadamardTransform, DiscreteHilbertTransform | [transforms](transforms.md): `chirp_z`, `walsh_hadamard`, `hilbert_transform` |  |
| FourierDCT, FourierDST | [transforms](transforms.md): `dct`, `dst` |  |
| HadamardMatrix | [designs](designs.md): `hadamard_matrix` |  |
| Periodogram, PeriodogramArray, PowerSpectralDensity | [spectra](spectra.md): `periodogram`, `welch`, `multitaper`; [stochastic](stochastic.md): `power_spectral_density` |  |
| Spectrogram, SpectrogramArray, ShortTimeFourier, ShortTimeFourierData, InverseShortTimeFourier | [spectra](spectra.md): `stft`, `inverse_stft`, `reassigned_spectrogram` | Drawn with plot.HeatLayer |
| CepstrumArray, CepstrogramArray, Cepstrogram | [spectra](spectra.md): `real_cepstrum`, `complex_cepstrum`, `mel_cepstrum` |  |
| CovarianceFunction | [timeseries](timeseries.md): `sample_autocovariance`; [stochastic](stochastic.md): `autocovariance` |  |
| PDF | [distributions](distributions.md): `Distribution::density` |  |
| TransferFunctionModel | [linear_systems](linear_systems.md): `TransferFunction`, `make_transfer` |  |
| ContinuousWaveletTransform, ContinuousWaveletData, MorletWavelet, MexicanHatWavelet, DGaussianWavelet, MeyerWavelet, ShannonWavelet, GaborWavelet | [wavelets](wavelets.md): `cwt`, `morlet`, `ricker`, `complex_gaussian`, `meyer`, `shannon` |  |
| DiscreteWaveletPacketTransform, StationaryWaveletTransform, LiftingWaveletTransform, InverseWaveletTransform, WaveletBestBasis, WaveletFilterCoefficients, LiftingFilterData, DiscreteWaveletData, WaveletPhi, WaveletPsi | [wavelets](wavelets.md): `wavelet_packet`, `swt`, `idwt_multi`, `orthogonal_filters`; [wavelet_design](wavelet_design.md): `stationary_reconstruct`, `lifting_factorization`, `best_basis`, `dyadic_values` |  |
| HaarWavelet, DaubechiesWavelet, SymletWavelet, CoifletWavelet, CDFWavelet, BiorthogonalSplineWavelet, ReverseBiorthogonalSplineWavelet | [wavelets](wavelets.md): `haar_dwt`, `daubechies`, `symlet`, `coiflet`; [wavelet_design](wavelet_design.md): `cdf97`, `biorthogonal_spline` |  |
| WaveletScalogram, WaveletListPlot, WaveletMatrixPlot | [plot](plot.md): `HeatLayer`, `XyLayer`; [wavelets](wavelets.md): `cwt` | From the coefficients |
| BodePlot, NyquistPlot, NicholsPlot | [linear_systems](linear_systems.md): `bode`, `nyquist`, `nichols`; [control_plots](control_plots.md): `bode_plot`, `nyquist_plot`, `nichols_plot` |  |
| SingularValuePlot | [linear_systems](linear_systems.md): `frequency_response`, `thin_svd`; [control_plots](control_plots.md): `singular_value_plot` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| InverseLaplaceTransform | [laplace](laplace.md): `inverse_laplace` | Rational images; no numerical inversion |

**Missing**

- InverseSpectrogram (a signal from magnitudes alone)
- MellinTransform, InverseMellinTransform, MellinConvolve, HankelTransform, InverseHankelTransform, RadonTransform, InverseRadonTransform, HilbertTransform, InverseHilbertTransform, InverseFourierTransform, FourierCosTransform, FourierSinTransform, InverseFourierCosTransform, InverseFourierSinTransform (symbolic and numeric; `transforms.hilbert_transform` is for samples)
- FourierSeries, FourierCoefficient, FourierCosSeries, FourierCosCoefficient, FourierSinSeries, FourierSinCoefficient, FourierTrigSeries, InverseFourierSequenceTransform (no Fourier series of an expression or a function)
- BilateralLaplaceTransform, InverseBilateralLaplaceTransform, BilateralZTransform, InverseBilateralZTransform, DirichletTransform, UnilateralConvolve, UnilateralDiscreteConvolve, DiscreteConvolve, InverseContinuousWaveletTransform, PaulWavelet, BattleLemarieWavelet, StationaryWaveletPacketTransform

**Outside the scope**

- FourierMatrix, FourierDCTMatrix, FourierDSTMatrix, KroneckerDelta, DiscreteDelta, FourierParameters: matrices and symbols of the transforms above
- ImagePeriodogram, ImageConvolve, WaveletImagePlot: images
- ArrayPad, Padding, WaveletMapIndexed: lists

## Equation solving

| Covered | By | Remark |
| :-- | :-- | :-- |
| NSolveValues, NRoots | [numeric](numeric.md): `durand_kerner`; [numeigen](numeigen.md): `companion_eigenvalues`; [certified_roots](certified_roots.md): `polynomial_root_discs` | The discs are error bounds |
| CountRoots, IsolatingInterval | [roots](roots.md): `count_real_roots`, `isolate_real_roots`, `refine_root`; [certified_roots](certified_roots.md): `polynomial_root_discs` | Intervals for real roots, discs for complex ones |
| LinearSolve | [matrix](matrix.md): `Matrix::solve`; [bigmatrix](bigmatrix.md): `BigMatrix::solve`; [sparse_solvers](sparse_solvers.md): `solve_sparse`; [dense_solvers](dense_solvers.md): `RealLu`; [matrix_functions](matrix_functions.md): `dense_solve`; [bandsolve](bandsolve.md): `solve_banded` |  |
| LyapunovSolve, DiscreteLyapunovSolve, RiccatiSolve, DiscreteRiccatiSolve | [linear_systems](linear_systems.md): `lyapunov`, `sylvester`, `discrete_lyapunov`; [control_design](control_design.md): `care`, `dare` |  |
| ContourPlot, RegionPlot, ContourPlot3D | [plot](plot.md): `ContourLayer`, `ImplicitLayer`, `RegionLayer`; [space_plot](space_plot.md): `Plot3::isosurface` |  |
| FindMinimum | [optimize](optimize.md): `bfgs`, `brent_minimize`, `newton_method` |  |
| ChineseRemainder, PowerMod, MultiplicativeOrder | [numbertheory](numbertheory.md): `crt`; [bigint](bigint.md): `BigInt::modpow`; [integers](integers.md): `multiplicative_order` |  |
| IntegerPartitions, PartitionsP | [combinatorial_generation](combinatorial_generation.md): `partitions`, `partitions_into`; [bigcombinatorics](bigcombinatorics.md): `partition_count` |  |
| KnapsackSolve | [integer_programming](integer_programming.md): `bounded_knapsack`, `unbounded_knapsack` |  |
| CoefficientArrays | [vectorcalc](vectorcalc.md): `jacobian`; [mvpoly](mvpoly.md): `MvPoly::terms` |  |
| RegionPlot3D | [space_plot](space_plot.md): `Plot3::region` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| PowersRepresentations, SquaresR | [diophantine](diophantine.md): `sum_of_two_squares`, `sum_of_three_squares`, `two_squares_count`, `four_squares_count` | Squares only; one representation; counts for two and four |
| FrobeniusSolve | [diophantine](diophantine.md): `coin_representation` | One solution, not all |
| Solve, SolveValues, Roots | [solve](solve.md): `solve_poly`; [groebner](groebner.md): `solve_system`; [matrix](matrix.md): `Matrix::solve` | Polynomials to degree 4 and rational roots, systems with finitely many rational solutions, linear systems; no transcendental equations by inversion |
| FindRoot | [scalar_root](scalar_root.md): `bracketed_zero`; [nlsolve](nlsolve.md): `newton`, `broyden`, `newton_krylov` | Real unknowns, no complex start |
| Root, ToRadicals, Cubics, Quartics | [solve](solve.md): `solve_poly`; [bigalgnum](bigalgnum.md): `BigAlgebraicNumber`; [bigsplitfield](bigsplitfield.md): `splitting_field` | Degree 4 at most in radicals; roots of higher degree are elements of a field, not ordered real or complex numbers |
| Simplify | [simplify](simplify.md): `simplify`; [expand](expand.md): `expand`; [expr_operators](expr_operators.md): `elementary_form` | Listed limits: no assumptions, few identities of trigonometric and special functions |

**Missing**

- FindInstance (no search for a solution of equations and inequalities over the reals; `diophantine` and `csp` have special cases)
- PiecewiseExpand

**Outside the scope**

- AddSides, ApplySides, DivideSides, MultiplySides, SubtractSides, Thread, ReplaceAll, Equal, Unequal, Between, RegionFunction: expression language
- PolyhedronData: knowledge base

## Optimization

| Covered | By | Remark |
| :-- | :-- | :-- |
| FindMaximum, FindMaxValue, FindMinValue, FindArgMax, FindArgMin | [optimize](optimize.md): `bfgs`, `l_bfgs`, `conjugate_gradient`, `nelder_mead` | Unconstrained: minimize the negative |
| LinearOptimization | [lp](lp.md): `maximize`; [ipm](ipm.md): `solve_ipm`; [riskextra](riskextra.md): `linprog`; [integer_programming](integer_programming.md): `maximize_integer` |  |
| QuadraticOptimization | [control_design](control_design.md): `solve_qp` | Convex |
| FindShortestTour | [backtracking](backtracking.md): `travelling_salesman_held_karp`, `travelling_salesman_branch_and_bound`; [metaheuristics](metaheuristics.md): `two_opt` |  |
| EstimatedDistribution | [distributions](distributions.md): `fit_distribution` |  |
| LinearModelFit, GeneralizedLinearModelFit, LogitModelFit | [statinfer](statinfer.md): `ols`; [regression](regression.md): `fit_glm`, `anova_one_way` |  |
| QRDecomposition, SingularValueDecomposition | [numeric_forms](numeric_forms.md): `householder_qr`, `complex_svd`; [qrschur](qrschur.md): `numeric_qr`; [svd](svd.md): `svd` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| NMaximize, NMaxValue, NMinValue, NArgMax, NArgMin | [metaheuristics](metaheuristics.md): `differential_evolution`, `cma_es`, `particle_swarm` | Bounds only: no nonlinear equality or inequality constraints |
| EstimatedProcess | [timeseries](timeseries.md): `fit_arima`, `fit_garch`; [hmm](hmm.md): `baum_welch` | Time series and hidden Markov models |
| NonlinearModelFit | [nlsolve](nlsolve.md): `levenberg_marquardt` | No statistics of the fit |
| PseudoInverse | [linear_systems](linear_systems.md): `thin_svd`; [dense_solvers](dense_solvers.md): `minimum_norm_least_squares` | Its product with a vector and the factors, no function for the matrix itself |

**Missing**

- ConicOptimization, ConvexOptimization, SecondOrderConeOptimization, SemidefiniteOptimization, GeometricOptimization, LinearFractionalOptimization, ParametricConvexOptimization, RobustConvexOptimization (no cone solver)
- BayesianMaximization, BayesianMinimization, BayesianMaximizationObject, BayesianMinimizationObject (`processes.GaussianProcess` is a base for it)
- SpherePoints, FindGeometricTransform

**Outside the scope**

- GuidedFilter, ImageAlign, NetTrain: images and neural networks
- VectorGreater, VectorGreaterEqual, VectorLess, VectorLessEqual: notation of constraints

## Linear algebra and tensors

| Covered | By | Remark |
| :-- | :-- | :-- |
| Det, Inverse, MatrixRank, Transpose, Tr, Dot | [matrix](matrix.md): `Matrix::determinant`, `Matrix::inverse`, `Matrix::rank`, `Matrix::transpose`, `Matrix::trace`, `Matrix::multiply`; [bigmatrix](bigmatrix.md): `BigMatrix::determinant` |  |
| ConjugateTranspose, HermitianMatrixQ, NormalMatrixQ, UnitaryMatrixQ | [cmatrix](cmatrix.md): `ComplexMatrix::adjoint`, `ComplexMatrix::is_hermitian`, `ComplexMatrix::is_normal`, `ComplexMatrix::is_unitary` |  |
| CholeskyDecomposition, LDLDecomposition, LUDecomposition | [matstruct](matstruct.md): `cholesky_exact`, `ldlt_decompose`; [matdecomp](matdecomp.md): `lu_decompose`; [statbase](statbase.md): `spd_cholesky`; [dense_solvers](dense_solvers.md): `RealLu`, `SymmetricFactors`; [sparse_solvers](sparse_solvers.md): `SparseLu` |  |
| HermiteDecomposition, HermiteReduce, SmithDecomposition, SmithReduce, LatticeReduce | [diophantine](diophantine.md): `hermite_normal_form`, `lll_reduce`; [homology](homology.md): `smith_normal_form` |  |
| PolynomialHermiteDecomposition, PolynomialHermiteReduce, PolynomialSmithDecomposition, PolynomialSmithReduce, PopovDecomposition | [normal_forms](normal_forms.md): `polynomial_hermite_form`, `polynomial_smith_form`, `popov_form` |  |
| FrobeniusDecomposition, FrobeniusReduce, JordanDecomposition, JordanReduce, CompanionMatrix | [frobenius](frobenius.md): `rational_canonical_form_int64`, `companion_matrix`; [normal_forms](normal_forms.md): `similarity_transform`; [jordan](jordan.md): `jordan_form`, `rational_jordan_form` |  |
| HessenbergDecomposition, SchurDecomposition, OrderedSchurDecomposition, PolarDecomposition | [matstruct](matstruct.md): `hessenberg_form`; [qrschur](qrschur.md): `real_schur`; [numeric_forms](numeric_forms.md): `generalized_schur`, `complex_polar`; [matrix_functions](matrix_functions.md): `reorder_schur`; [svd](svd.md): `polar` |  |
| Eigenvalues, Eigenvectors, Eigensystem, EigenvalueDecomposition | [eigensolve](eigensolve.md): `general_eigen`, `krylov_schur`, `lobpcg`; [statbase](statbase.md): `symmetric_eigen`; [bigeigen](bigeigen.md): `rational_eigenvalues`; [eigen](eigen.md): `eigenvectors_for`; [matrix_functions](matrix_functions.md): `hermitian_eigen` |  |
| SingularValueList | [svd](svd.md): `svd`, `exact_singular_value_squares`; [eigensolve](eigensolve.md): `golub_kahan_svd` |  |
| CharacteristicPolynomial, MatrixMinimalPolynomial | [bigeigen](bigeigen.md): `characteristic_polynomial`; [bigfrobenius](bigfrobenius.md): `minimal_polynomial` |  |
| MatrixExp, MatrixLog, MatrixFunction | [matrix_functions](matrix_functions.md): `expm_pade13`, `principal_log`, `schur_parlett`, `primary_matrix_function`; [matexp](matexp.md): `matrix_exp` |  |
| KroneckerProduct | [kronprod](kronprod.md): `kronecker_product` |  |
| PfaffianDet | [normal_forms](normal_forms.md): `pfaffian` |  |
| IdentityMatrix, DiagonalMatrix, BlockDiagonalMatrix, BlockUpperTriangularMatrix, JordanMatrix | [matrix](matrix.md): `Matrix::identity`; [matstruct](matstruct.md): `diagonal`, `block_diagonal`, `block_upper_triangular` |  |
| SparseArray, ArrayRules, Band | [sparse_solvers](sparse_solvers.md): `assemble_rows`, `MatrixEntry` |  |
| LinearSolveFunction | [sparse_solvers](sparse_solvers.md): `SparseLu`; [dense_solvers](dense_solvers.md): `RealLu` |  |
| DiagonalMatrixQ, SymmetricMatrixQ, AntisymmetricMatrixQ, UpperTriangularMatrixQ, LowerTriangularMatrixQ, SquareMatrixQ | [matdecomp](matdecomp.md): `is_diagonal`, `is_symmetric`, `is_skew_symmetric`, `is_upper_triangular`, `is_lower_triangular`; [matrix](matrix.md): `Matrix::is_square` |  |
| PositiveDefiniteMatrixQ | [matstruct](matstruct.md): `is_symmetric_positive_definite`; [analysis](analysis.md): `is_positive_definite` |  |
| IndefiniteMatrixQ, NegativeDefiniteMatrixQ, PositiveSemidefiniteMatrixQ, NegativeSemidefiniteMatrixQ | [homology](homology.md): `inertia`; [eigensolve](eigensolve.md): `inertia_below` | From the inertia |
| DiagonalizableMatrixQ | [jordan](jordan.md): `jordan_structure` |  |
| AntihermitianMatrixQ, OrthogonalMatrixQ | [cmatrix](cmatrix.md): `ComplexMatrix::is_skew_hermitian`, `ComplexMatrix::is_unitary`; [numeric_forms](numeric_forms.md): `unitarity_defect` |  |
| PrincipalComponents, KarhunenLoeveDecomposition | [multivariate](multivariate.md): `principal_components` |  |
| Outer, TensorProduct, TensorContract, TensorWedge, LeviCivitaTensor, Symmetrize, SymmetrizedArray | [tensor_algebra](tensor_algebra.md): `outer`, `contract`, `levi_civita_tensor`, `symmetrize`, `antisymmetrize`; [forms](forms.md): `wedge` |  |
| Variance, Moment, CentralMoment, Correlation, Cumulant, FactorialMoment, Skewness, Kurtosis, AbsoluteCorrelation | [stats](stats.md): `variance`, `raw_moment`, `central_moment`, `skewness_squared`, `excess_kurtosis`; [analytics](analytics.md): `correlation`; [probdist](probdist.md): `cumulant`, `factorial_moment`; [moment_equations](moment_equations.md): `cumulant_from_moments` |  |
| RandomVariate | [distributions](distributions.md): `Distribution::sample`, `Distribution::samples` |  |
| MatrixPlot, ArrayPlot | [plot](plot.md): `HeatLayer` |  |
| RotationMatrix | [quaternion](quaternion.md): `Quaternion::to_rotation_matrix` | Three dimensions |

| Partly | By | Missing |
| :-- | :-- | :-- |
| RowReduce, NullSpace, RangeSpace | [diophantine](diophantine.md): `hermite_normal_form`; [eigen](eigen.md): `eigenvectors_for`; [rational_null_space](rational_null_space.md): `rational_null_space` | No reduced row echelon form |
| CoreNilpotentDecomposition, DrazinInverse | [jordan](jordan.md): `rational_jordan_form` | No function of their own |
| RankDecomposition | [linear_systems](linear_systems.md): `rank_of` | The rank only |
| Projection, Normalized, ScalingMatrix, ShearingMatrix, ReflectionMatrix | [graphics](graphics.md): `Affine` | Plane maps for figures only |

**Missing**

- BunchKaufmanDecomposition (symmetric indefinite systems go through the general solver)
- HilbertMatrix, HankelMatrix, ToeplitzMatrix, VandermondeMatrix, CauchyMatrix (no constructors and no fast solvers for them)
- ArraySymbol, MatrixSymbol, VectorSymbol, Arrays, Matrices, Vectors, ArraySimplify, ArrayExpand, ArrayDot, ComponentExpand, NonThreadable, SymbolicDeltaProductArray, SymbolicIdentityArray, SymbolicOnesArray, SymbolicZerosArray (no matrices or vectors as symbols)
- WishartMatrixDistribution, MatrixPropertyDistribution (no random matrices)
- Permanent, Minors, Adjugate, Cross

**Outside the scope**

- Array, ArrayDepth, ArrayFlatten, ArrayQ, ArrayReduce, BlockLowerTriangularMatrix, BoxMatrix, CenterArray, ConstantArray, CrossMatrix, Diagonal, DiamondMatrix, Dimensions, DiskMatrix, Drop, Flatten, GaussianMatrix, HermitianMatrix, Inner, Join, LowerTriangularMatrix, LowerTriangularize, MatrixForm, MatrixQ, OrthogonalMatrix, PadLeft, PadRight, Part, Partition, PermutationMatrix, Plus, Position, Power, QuantityArray, SameTest, SymmetricMatrix, Take, TargetStructure, Times, Tolerance, Total, UnitaryMatrix, UpperTriangularMatrix, UpperTriangularize: storage, lists and wrappers: C++ containers and views do it

## Algebra

| Covered | By | Remark |
| :-- | :-- | :-- |
| Expand, ExpandAll, PolynomialMod, PolynomialRemainder, PolynomialQuotient, PolynomialQuotientRemainder | [expand](expand.md): `expand`; [bigratpoly](bigratpoly.md): `BigRationalPoly::divide` |  |
| Factor, FactorList, FactorSquareFree, FactorSquareFreeList, SquareFreeQ, IrreduciblePolynomialQ | [bigfactor](bigfactor.md): `factor_over_Q`; [polyexpr](polyexpr.md): `square_free_factor`; [pfd](pfd.md): `square_free_factorization`; [galois](galois.md): `is_irreducible`; [bigsplitfield](bigsplitfield.md): `factor_over_field`; [finite_field](finite_field.md): `PolynomialRing` | One variable |
| PolynomialGCD | [bigratpoly](bigratpoly.md): `BigRationalPoly::gcd`; [mvpoly](mvpoly.md): `mvgcd`; [modgcd](modgcd.md): `modular_gcd`; [polyexpr](polyexpr.md): `polynomial_gcd` |  |
| Apart, ApartSquareFree, PartialFractions, PartialFractionElements | [pfd](pfd.md): `partial_fractions`, `square_free_partial_fractions` |  |
| Resultant, Discriminant | [bigresultant](bigresultant.md): `resultant`, `discriminant` |  |
| GroebnerBasis, PolynomialReduce, PolynomialReduction, Eliminate | [groebner](groebner.md): `groebner_basis`, `divide`, `eliminate` |  |
| Cyclotomic | [diophantine](diophantine.md): `cyclotomic_polynomial` |  |
| HornerForm | [numeric](numeric.md): `eval`; [tape](tape.md): `Builder` | Evaluation, not a form of the expression |
| MinimalPolynomial | [finite_field](finite_field.md): `Field::minimal_polynomial`; [bigsplitfield](bigsplitfield.md): `adjoin_root` |  |
| AlgebraicNumber, ToNumberField | [bigalgnum](bigalgnum.md): `BigNumberField::create`, `BigAlgebraicNumber` |  |
| ContinuedFraction, Convergents | [contfrac](contfrac.md): `from_rational`, `convergents`, `quadratic_irrational_cf` |  |
| FiniteField, FiniteFieldElement, FiniteFieldElementNorm, FiniteFieldElementTrace, FiniteFieldElementPrimitiveQ, FiniteFieldIndex, FromFiniteFieldIndex, FrobeniusAutomorphism, ToFiniteField, FromFiniteField, PrimitivePolynomialQ | [finite_field](finite_field.md): `Field::extension`, `Field::norm`, `Field::trace`, `Field::is_primitive`, `Field::from_index`, `Field::frobenius` |  |
| GaussianIntegers | [complex](complex.md): `Complex`; [cmatrix](cmatrix.md): `ComplexMatrix` | Gaussian rationals; no factorization there except in `numberfield` |
| TraditionalForm | [latex](latex.md): `to_latex` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| PolynomialLCM, PolynomialExtendedGCD | [bigratpoly](bigratpoly.md): `BigRationalPoly::gcd`; [finite_field](finite_field.md): `PolynomialRing` | No function for the least common multiple |
| FullSimplify, Refine, PowerExpand, TrigExpand, PossibleZeroQ | [expr_operators](expr_operators.md): `elementary_form`, `vanishes`; [tensor_algebra](tensor_algebra.md): `prove_zero` | A zero test by enclosures and few rules; no angle sums, no assumptions |
| QuadraticIrrationalQ | [contfrac](contfrac.md): `quadratic_irrational_cf` | By its error |

**Missing**

- FactorTerms, FactorTermsList (also: no factorization in several variables)
- Together, Cancel, Numerator, Denominator, NumeratorDenominator, ExpandNumerator, ExpandDenominator (no rational function normal form of an expression)
- Collect, Exponent, MonomialList, CoefficientRules, Variables (not on expressions; `mvpoly` has terms, degree_in and variables for its own type)
- Subresultants, SubresultantPolynomials, SubresultantPolynomialRemainders (used inside, not exported)
- CylindricalDecomposition, CylindricalDecompositionFunction, GenericCylindricalDecomposition, SemialgebraicComponentInstances, Resolve, Exists, ForAll, SolveAlways (no quantifier elimination over the reals)
- RootApproximant (`diophantine.lll_reduce` is the tool for it)
- FiniteFieldEmbedding, Decompose, PolynomialSumOfSquaresList, SymmetricReduction, SymmetricPolynomial, RootReduce, RootSum

**Outside the scope**

- Element, NotElement, Integers, Rationals, Reals, Complexes, Algebraics, Booleans, Primes, NegativeIntegers, NegativeRationals, NegativeReals, NonNegativeIntegers, NonNegativeRationals, NonNegativeReals, NonPositiveIntegers, NonPositiveRationals, NonPositiveReals, PositiveIntegers, PositiveRationals, PositiveReals, ComplexityFunction, Extension, Modulus: domains and options: here a type for each domain

## Number theory

| Covered | By | Remark |
| :-- | :-- | :-- |
| DigitCount, DigitSum | [boolean_functions](boolean_functions.md): `sideways_sum`; [arithmetic_algorithms](arithmetic_algorithms.md): `to_base` |  |
| DirichletCharacter | [diophantine](diophantine.md): `dirichlet_character`, `character_value` |  |
| Divisors, DivisorSigma, EulerPhi, MoebiusMu, LiouvilleLambda, CarmichaelLambda | [integers](integers.md): `all_divisors`, `divisor_sigma`, `totient`, `moebius`, `liouville`, `carmichael_lambda` |  |
| DivisorSum | [integers](integers.md): `dirichlet_convolution` |  |
| FactorInteger | [integers](integers.md): `factor`, `elliptic_curve_factor` |  |
| FrobeniusNumber | [diophantine](diophantine.md): `frobenius_number` |  |
| FromContinuedFraction | [contfrac](contfrac.md): `reconstruct` |  |
| JacobiSymbol, KroneckerSymbol | [numbertheory](numbertheory.md): `jacobi_symbol`; [integers](integers.md): `kronecker_symbol` |  |
| LogIntegral | [special](special.md): `li` |  |
| NextPrime, Prime, PrimePi, PrimeQ, CompositeQ | [numbertheory](numbertheory.md): `next_prime`; [integers](integers.md): `nth_prime`, `prime_count`, `primality`, `certify_prime` |  |
| PrimeNu, PrimeOmega, PrimePowerQ | [integers](integers.md): `factor` | From the factorization |
| PrimitiveRoot, PrimitiveRootList, PowerModList | [integers](integers.md): `primitive_root`, `is_primitive_root`, `roots_mod` |  |
| NumberFieldDiscriminant, NumberFieldIntegralBasis, NumberFieldSignature, NumberFieldClassNumber, NumberFieldRootsOfUnity | [numberfield](numberfield.md): `Field::discriminant`, `Field::integral_basis`, `Field::signature`, `Field::class_group`, `Field::torsion_order` |  |
| AlgebraicNumberNorm, AlgebraicNumberTrace, AlgebraicNumberPolynomial, AlgebraicIntegerQ | [numberfield](numberfield.md): `Field::norm`, `Field::trace`, `Field::characteristic_polynomial`, `Field::is_integral` |  |
| ExtendedGCD, CoprimeQ, LCM, Divisible, IntegerExponent | [numbertheory](numbertheory.md): `extended_gcd`; [bigint](bigint.md): `BigInt::gcd`; [padic](padic.md): `rational_valuation` |  |
| DedekindEta, EllipticTheta | [modular_functions](modular_functions.md): `dedekind_eta`; [theta_functions](theta_functions.md): `complex_theta`; [special](special.md): `jacobi_theta` |  |
| DirichletBeta, DirichletEta, HurwitzZeta, Gamma, LogGamma | [special](special.md): `dirichlet_beta`, `dirichlet_eta`, `hurwitz_zeta`, `complex_gamma`, `complex_log_gamma` |  |
| MixedRadix, NumberDecompose, NumberCompose | [arithmetic_algorithms](arithmetic_algorithms.md): `to_mixed_radix`, `from_mixed_radix` |  |
| BaseEncode, BaseDecode | [arithmetic_algorithms](arithmetic_algorithms.md): `to_base`, `from_base` |  |
| BesselI | [special](special.md): `bessel_i`, `complex_bessel_i` |  |
| Pi, E | [constants](constants.md): `pi`, `e` |  |
| RandomPrime | [numbertheory](numbertheory.md): `next_prime`; [integers](integers.md): `primality` | From a random start |
| PublicKey, PrivateKey, GenerateAsymmetricKeyPair, Encrypt, Decrypt | [numbertheory](numbertheory.md): `rsa_generate`, `rsa_encrypt`; [cryptographic_protocols](cryptographic_protocols.md): `elgamal_encrypt`, `paillier_encrypt` | Mathematics of the systems, not for protecting data |

| Partly | By | Missing |
| :-- | :-- | :-- |
| NumberFieldFundamentalUnits, NumberFieldRegulator | [numberfield](numberfield.md): `Field::fundamental_unit` | Real quadratic fields only |
| AlgebraicUnitQ, RootOfUnityQ, AlgebraicNumberDenominator | [numberfield](numberfield.md): `Field::norm` | From the norm; no function |
| Rationalize | [contfrac](contfrac.md): `convergents` | No function that finds the simplest rational within a tolerance |
| DigitalSignature | [cryptographic_protocols](cryptographic_protocols.md): `prove_knowledge` | Proof of knowledge only |

**Missing**

- DirichletL, DirichletLambda (DLMF work, BL-005d)
- MangoldtLambda, RamanujanTau, PartitionsQ, PerfectNumber, PerfectNumberQ, MersennePrimeExponent, MersennePrimeExponentQ, RiemannR, PrimeZetaP (the first three: BL-005d)
- RiemannSiegelZ, ZetaZero, RamanujanTauL, RamanujanTauTheta, RamanujanTauZ, NumberFieldNormRepresentatives, Khinchin, ChampernowneNumber

**Outside the scope**

- LatticeData: knowledge base
- Log, Log2, Sqrt, Tan, BitAnd, BitOr, BitXor, BitGet, BitSet, Complex, Integer, Rational, Real, Head, NumberQ, ExactNumberQ, InexactNumberQ, RealValuedNumberQ, IntegerLength, IntegerReverse, NumberDigit, NumberExpand, MantissaExponent, RealExponent, ByteArray, CharacterCounts, FromCharacterCode, ToCharacterCode, Hash, FileHash: the C++ language and standard library, or text

## Special functions

| Covered | By | Remark |
| :-- | :-- | :-- |
| AiryAi, AiryBi, AiryAiPrime, AiryBiPrime | [special](special.md): `airy_ai`, `airy_bi`, `complex_airy_ai`, `complex_airy_bi` |  |
| BesselJZero | [pde_separation](pde_separation.md): `bessel_j_zero` |  |
| BesselJ, BesselY, BesselK, HankelH1, HankelH2 | [bessel_complex_order](bessel_complex_order.md): `bessel_j_of_order`, `bessel_y_of_order`, `bessel_k_of_order`, `hankel_1_of_order`, `hankel_2_of_order` |  |
| SphericalBesselJ, SphericalBesselY, SphericalHankelH1, SphericalHankelH2 | [special](special.md): `sph_bessel_j`, `sph_bessel_y`, `sph_hankel_1`, `sph_hankel_2` |  |
| KelvinBer, KelvinBei, KelvinKer, KelvinKei | [bessel_complex_order](bessel_complex_order.md): `kelvin_ber_of_order`, `kelvin_bei_of_order`, `kelvin_ker_of_order`, `kelvin_kei_of_order` |  |
| StruveH, StruveL, AngerJ, WeberE, LommelS1, LommelS2 | [special](special.md): `struve_h`, `struve_l`, `anger_j`, `weber_e`; [struve_lommel](struve_lommel.md): `lommel_s`, `lommel_second` |  |
| ScorerGi, ScorerHi, ScorerGiPrime, ScorerHiPrime | [scorer](scorer.md): `scorer_gi`, `scorer_hi`, `scorer_gi_prime`, `scorer_hi_prime` |  |
| Beta, BetaRegularized, GammaRegularized, InverseBetaRegularized, InverseGammaRegularized, Pochhammer, BarnesG | [special](special.md): `beta`, `betainc`, `gammainc_p`, `gammainc_q`, `betainc_inverse`, `gammainc_p_inverse`, `pochhammer`, `barnes_g`; [incomplete_gamma](incomplete_gamma.md): `incomplete_beta` |  |
| Subfactorial | [bigcombinatorics](bigcombinatorics.md): `subfactorial` |  |
| Erf, Erfc, Erfi, DawsonF, FresnelC, FresnelS, FresnelF, FresnelG, InverseErf, InverseErfc | [special](special.md): `complex_erf`, `complex_erfc`, `erfi`, `dawson`, `fresnel_c`, `fresnel_s`, `normal_quantile`; [error_integrals](error_integrals.md): `fresnel_auxiliary_f`, `fresnel_auxiliary_g` |  |
| ExpIntegralE, ExpIntegralEi, SinIntegral, CosIntegral, SinhIntegral, CoshIntegral | [incomplete_gamma](incomplete_gamma.md): `generalized_exponential_integral`; [special](special.md): `ei`, `si`, `ci`, `shi`, `chi` |  |
| EllipticK, EllipticE, EllipticF, EllipticPi, ArithmeticGeometricMean | [elliptic_integrals](elliptic_integrals.md): `complex_elliptic_k`, `complex_elliptic_e`, `complex_elliptic_f`, `complex_elliptic_pi`; [special](special.md): `agm` |  |
| CarlsonRF, CarlsonRC, CarlsonRD, CarlsonRG, CarlsonRJ, CarlsonRK, CarlsonRE | [elliptic_integrals](elliptic_integrals.md): `complex_carlson_rf`, `complex_carlson_rc`, `complex_carlson_rd`, `complex_carlson_rg`, `complex_carlson_rj`, `carlson_r` | The last two are a constant times R_F and R_G |
| JacobiSN, JacobiCN, JacobiDN, JacobiCD, JacobiCS, JacobiDC, JacobiDS, JacobiNC, JacobiND, JacobiNS, JacobiSC, JacobiSD, JacobiAmplitude, JacobiEpsilon, JacobiZeta, JacobiZN | [elliptic_functions](elliptic_functions.md): `complex_jacobi_elliptic`, `complex_jacobi_ratio`, `jacobi_amplitude`, `jacobi_epsilon`, `jacobi_zeta` |  |
| NevilleThetaC, NevilleThetaD, NevilleThetaN, NevilleThetaS, EllipticThetaPrime | [theta_functions](theta_functions.md): `neville_theta`, `complex_theta` |  |
| SiegelTheta | [riemann_theta](riemann_theta.md): `riemann_theta` |  |
| WeierstrassP, WeierstrassPPrime, WeierstrassSigma, WeierstrassZeta, WeierstrassInvariants, WeierstrassInvariantG2, WeierstrassInvariantG3, WeierstrassHalfPeriods, WeierstrassHalfPeriodW1, WeierstrassHalfPeriodW2, WeierstrassHalfPeriodW3, WeierstrassE1, WeierstrassE2, WeierstrassE3 | [elliptic_functions](elliptic_functions.md): `complex_weierstrass_p`, `complex_weierstrass_p_prime`, `complex_weierstrass_sigma`, `complex_weierstrass_zeta`, `lattice_invariants`, `lattice_from_invariants`, `lattice_roots` |  |
| KleinInvariantJ, ModularLambda | [modular_functions](modular_functions.md): `klein_invariant`, `modular_lambda` |  |
| ChebyshevT, ChebyshevU, GegenbauerC, HermiteH, JacobiP, LaguerreL, LegendreP, LegendreQ, SphericalHarmonicY | [orthopoly](orthopoly.md): `chebyshev_t`, `chebyshev_u`, `hermite_phys`; [special](special.md): `gegenbauer_poly`, `jacobi_poly`, `gen_laguerre_poly`, `spherical_harmonic`; [legendre_general](legendre_general.md): `legendre_p_general`, `legendre_q_general` |  |
| WignerD | [angular_momentum](angular_momentum.md): `wigner_big_d`, `wigner_small_d` |  |
| Hypergeometric0F1, Hypergeometric1F1, Hypergeometric2F1, HypergeometricPFQ, HypergeometricU, Hypergeometric0F1Regularized, Hypergeometric1F1Regularized, Hypergeometric2F1Regularized, HypergeometricPFQRegularized, WhittakerM, WhittakerW, ParabolicCylinderD | [hypergeometric_functions](hypergeometric_functions.md): `complex_hypergeom_pfq`, `olver_m`, `olver_f`, `tricomi_u`, `ball_regularized_pfq`; [special](special.md): `whittaker_m`, `whittaker_w`, `parabolic_cylinder_d` |  |
| QHypergeometricPFQ, QPochhammer, QBinomial, QGamma | [q_functions](q_functions.md): `basic_hypergeometric`, `q_pochhammer`, `q_gamma`; [q_polynomials](q_polynomials.md): `q_binomial` |  |
| CoulombF, CoulombG | [special](special.md): `coulomb_wave` |  |
| MathieuC, MathieuS, MathieuCharacteristicA, MathieuCharacteristicB, MathieuCharacteristicExponent | [special](special.md): `mathieu_ce`, `mathieu_se`, `mathieu_a`, `mathieu_b`; [floquet](floquet.md): `mathieu_exponent` | Periodic functions |
| SpheroidalEigenvalue, SpheroidalS1, SpheroidalS2 | [special](special.md): `prolate_cv`, `oblate_cv`, `prolate_radial1`, `prolate_radial2`, `oblate_radial1`, `oblate_radial2` |  |
| MittagLefflerE, ProductLog | [fractional](fractional.md): `mittag_leffler`; [special](special.md): `lambert_w` |  |
| HurwitzLerchPhi | [special](special.md): `lerch_phi` |  |
| EulerGamma | [constants](constants.md): `euler_mascheroni` |  |
| MandelbrotSetMemberQ, JuliaSetIterationCount | [fractals](fractals.md): `mandelbrot_membership`, `julia_membership` |  |
| ChiSquareDistribution, PoissonDistribution | [distributions](distributions.md): `chi_squared_distribution`, `poisson_distribution` |  |
| RandomInteger, RandomReal, RandomChoice | [rng](rng.md): `Rng`; [random_sampling](random_sampling.md): `uniform_below`, `AliasTable` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| InverseJacobiSN, InverseJacobiCN, InverseJacobiDN, InverseJacobiCD, InverseJacobiCS, InverseJacobiDC, InverseJacobiDS, InverseJacobiNC, InverseJacobiND, InverseJacobiNS, InverseJacobiSC, InverseJacobiSD | [special](special.md): `elliptic_f` | As elliptic integrals; no functions of their own |
| WeierstrassEta1, WeierstrassEta2, WeierstrassEta3 | [elliptic_functions](elliptic_functions.md): `complex_weierstrass_zeta` | As values of zeta |
| ZernikeR | [collocation](collocation.md): `disk_analysis` | As a transform on the disk, no function |
| CoulombH1, CoulombH2 | [special](special.md): `coulomb_wave` | G + i F by the caller; attractive case BL-005f |
| SpheroidalPS, SpheroidalPSPrime, SpheroidalS1Prime, SpheroidalS2Prime | [special](special.md): `prolate_angular`, `oblate_angular` | Flammer's normalization |
| TrigToExp, InverseFunction | [sde_reduction](sde_reduction.md): `invert_expression` | Inverses of elementary expressions only |

**Missing**

- AiryAiZero, AiryBiZero, BesselYZero (zeros)
- AppellF1, AppellF2, AppellF3, AppellF4, MeijerG, FoxH, BilateralHypergeometricPFQ (BL-005c for the first five)
- MathieuCPrime, MathieuSPrime (BL-005f)
- SpheroidalQS, SpheroidalQSPrime, SpheroidalJoiningFactor, SpheroidalRadialFactor (BL-005f)
- HeunG, HeunC, HeunB, HeunD, HeunT, HeunGPrime, HeunCPrime, HeunBPrime, HeunDPrime, HeunTPrime, LameC, LameS, LameCPrime, LameSPrime, LameEigenvalueA, LameEigenvalueB (BL-005f)
- LommelT1, LommelT2, LogBarnesG, Hyperfactorial, CarlsonRM, EllipticLog, EllipticExp, EllipticExpPrime, EllipticNomeQ, InverseEllipticNomeQ, InverseWeierstrassP, QPolyGamma, GeneralizedPolyLog, HarmonicPolyLog, MultiplePolyLog, MultipleZeta, RiemannSiegelTheta, RiemannXi, StieltjesGamma, CantorStaircase

**Outside the scope**

- ArcCos, ArcCosh, ArcSin, ArcSinh, ArcTan, ArcTanh, Cos, Cosh, CubeRoot, Degree, Exp, Log10, Sin, Sinc, Sinh, Surd, Tanh, MathematicalFunctionData: the C++ standard library, and symbols of `symbolic`

## Discrete mathematics

| Covered | By | Remark |
| :-- | :-- | :-- |
| BooleanMinimize, BooleanConvert, BooleanTable, BooleanFunction | [boolean_functions](boolean_functions.md): `minimal_cover`, `algebraic_normal_form`, `TruthTable`, `Bdd` |  |
| SatisfiableQ | [sat](sat.md): `cdcl`, `dpll`; [boolean_functions](boolean_functions.md): `Bdd` |  |
| FindCycle, FindGraphIsomorphism, FindShortestPath, FindSpanningTree, Graph, TreeGraph | [graph_algorithms](graph_algorithms.md): `shortest_cycle`, `shortest_route`; [graph](graph.md): `find_isomorphism`, `minimum_spanning_forest`, `Graph::make`; [search](search.md): `dijkstra` |  |
| GroupElements, GroupElementQ, GroupOrder, PermutationGroup, GroupGenerators, GroupOrbits, GroupStabilizer, GroupStabilizerChain, GroupCentralizer, GroupElementToWord | [permutation_group](permutation_group.md): `Group::elements`, `Group::contains`, `Group::order`, `Group::make`, `Group::generators`, `Group::orbits`, `Group::stabilizer`, `Group::base`, `Group::strong_generators`, `Group::centralizer`, `Group::word` |  |
| GroupElementFromWord, GroupActionBase, CycleIndexPolynomial | [permutation_group](permutation_group.md): `Permutation::then`, `Group::base`, `Group::cycle_index` |  |
| AbelianGroup, AlternatingGroup, CyclicGroup, DihedralGroup, SymmetricGroup, MathieuGroupM24 | [abelian_group](abelian_group.md): `AbelianGroup::from_orders`; [permutation_group](permutation_group.md): `alternating_group`, `cyclic_group`, `dihedral_group`, `symmetric_group`, `mathieu_group` |  |
| Signature | [permutation_group](permutation_group.md): `Permutation::sign` |  |
| Permutations, Subsets, Tuples | [combinatorial_generation](combinatorial_generation.md): `permutations_of`, `combinations_of`, `tuples` |  |
| RandomSample, RandomPermutation | [random_sampling](random_sampling.md): `floyd_sample`, `random_permutation`; [permutation_group](permutation_group.md): `Group::random_element` |  |
| TuringMachine | [automata](automata.md): `TuringMachine` |  |
| Multinomial | [bigcombinatorics](bigcombinatorics.md): `multinomial` |  |
| ClebschGordan, ThreeJSymbol, SixJSymbol | [angular_momentum](angular_momentum.md): `clebsch_gordan`, `wigner_3j`, `wigner_6j` |  |
| DeBruijnSequence, ShiftRegisterSequence | [combinatorial_generation](combinatorial_generation.md): `de_bruijn_sequence` |  |
| Cycles, InversePermutation, PermutationCycles, PermutationList, PermutationOrder, PermutationPower, PermutationProduct, PermutationReplace, Permute | [permutation_group](permutation_group.md): `Permutation::from_cycles`, `Permutation::inverse`, `Permutation::cycles`, `Permutation::order`, `Permutation::power`, `Permutation::then`, `Permutation::image` |  |
| TreePlot | [diagram](diagram.md): `expression_tree`, `draw` |  |
| MandelbrotSetIterationCount | [fractals](fractals.md): `mandelbrot_membership` |  |
| JuliaSetPlot, MandelbrotSetPlot | [field_plots](field_plots.md): `julia_plot`, `mandelbrot_plot` |  |

**Missing**

- ConwayGroupCo1, HigmanSimsGroupHS (other sporadic groups)
- CantorMesh, HilbertCurve, JuliaSetBoettcher, JuliaSetPoints, KochCurve, MandelbrotSetBoettcher, MandelbrotSetDistance, MengerMesh, PeanoCurve, SierpinskiCurve, SierpinskiMesh (attractors of affine maps exist as points (`fractals.ifs_attractor`), no curves, no pictures)
- GroupSetwiseStabilizer, RightCosetRepresentative, GroupMultiplicationTable, GroupElementPosition, CayleyGraph, FiniteGroupCount, FiniteAbelianGroupCount, SubstitutionSystem, RulePlot, BellY, PolygonalNumber, RudinShapiro, ThueMorse, MinkowskiQuestionMark

**Outside the scope**

- KaryTree: lists
- FiniteGroupData, KnotData, Groupings, GenerateSymmetricKey, ClusteringTree: knowledge base, lists, keys
- PermutationCyclesQ, PermutationLength, PermutationListQ, PermutationMax, PermutationMin, PermutationSupport, FindPermutation: one line on the images of a permutation
- AnglePath, And, Or, Complement, DisjointQ, Intersection, Union, Ordering, Sort, ReplaceList, StringReplaceList, StringReplace, AnglePath3D, NestList, NestWhileList, FixedPoint, FixedPointList, Nest, NestGraph, NestWhile, ReplaceRepeated: the C++ language and standard library

## Graphs

| Covered | By | Remark |
| :-- | :-- | :-- |
| AdjacencyGraph, AdjacencyMatrix, AdjacencyList, EdgeList, IncidenceList, KirchhoffMatrix | [graph](graph.md): `Graph::make`, `Graph::edges`, `spanning_tree_count` | The matrices are used inside; the caller builds them from the edges |
| BetweennessCentrality, ClosenessCentrality, DegreeCentrality, EigenvectorCentrality, HITSCentrality, KatzCentrality, PageRankCentrality | [graph_algorithms](graph_algorithms.md): `betweenness_centrality`, `closeness_centrality`, `vertex_degrees`, `eigenvector_centrality`, `hubs_and_authorities`, `katz_centrality`, `page_rank` |  |
| BreadthFirstScan, DepthFirstScan | [search](search.md): `bfs`, `dfs_iterative` |  |
| CommunityGraphPlot, FindGraphCommunities | [graph_algorithms](graph_algorithms.md): `louvain_communities`, `label_propagation`; [diagram](diagram.md): `draw` |  |
| CompleteGraph, CycleGraph, PathGraph, PetersenGraph, GridGraph, CirculantGraph, HypercubeGraph, TuranGraph | [graph](graph.md): `complete_graph`, `cycle_graph`, `path_graph`, `petersen_graph`, `grid_graph`; [graph_algorithms](graph_algorithms.md): `circulant_graph`, `hypercube_graph`; [extremal_combinatorics](extremal_combinatorics.md): `turan_graph` |  |
| TorusGraph | [graph_algorithms](graph_algorithms.md): `graph_product` |  |
| ConnectedComponents, WeaklyConnectedComponents, ConnectedGraphQ | [graph](graph.md): `connected_components`, `strongly_connected_components` |  |
| FindClique | [graph](graph.md): `maximum_clique`; [graph_algorithms](graph_algorithms.md): `maximal_cliques` |  |
| FindMaximumFlow, EdgeCapacity | [graph](graph.md): `max_flow`, `min_cost_flow` |  |
| GlobalClusteringCoefficient, LocalClusteringCoefficient, MeanClusteringCoefficient | [graph_algorithms](graph_algorithms.md): `clustering`, `triangle_counts` |  |
| GraphDistance, GraphDistanceMatrix, GraphDiameter, GraphRadius, VertexEccentricity, MeanGraphDistance | [graph_algorithms](graph_algorithms.md): `shortest_route`, `johnson_all_pairs`, `diameter`; [graph](graph.md): `floyd_warshall` |  |
| HamiltonianGraphQ, FindHamiltonianCycle | [backtracking](backtracking.md): `hamiltonian_cycle` |  |
| IsomorphicGraphQ | [graph](graph.md): `find_isomorphism` |  |
| RandomGraph, BernoulliGraphDistribution, BarabasiAlbertGraphDistribution, WattsStrogatzGraphDistribution, UniformGraphDistribution | [graph_algorithms](graph_algorithms.md): `erdos_renyi_graph`, `barabasi_albert_graph`, `watts_strogatz_graph`, `random_regular_graph` |  |
| VertexDegree, VertexInDegree, VertexOutDegree, EdgeCount, VertexCount, GraphDensity | [graph_algorithms](graph_algorithms.md): `vertex_degrees`; [graph](graph.md): `Graph::edge_count`, `Graph::vertex_count` |  |
| GraphLayout, GraphPlot, LayeredGraphPlot, GraphEmbedding, TreeForm | [diagram](diagram.md): `place`, `draw`, `expression_tree` |  |
| AcyclicGraphQ, BipartiteGraphQ, EulerianGraphQ, PlanarGraphQ, PlanarGraph, PlanarFaceList, TreeGraphQ | [graph](graph.md): `topological_order`, `bipartition`, `euler_walk`; [graph_algorithms](graph_algorithms.md): `planarity` | From their results |
| ChromaticPolynomial, VertexChromaticNumber, FindVertexColoring, FindPlanarColoring, EdgeChromaticNumber, FindEdgeColoring | [graph](graph.md): `chromatic_polynomial`, `optimal_colouring`; [graph_realization](graph_realization.md): `edge_colouring`, `fewest_edge_colours` |  |
| TuttePolynomial | [matroids](matroids.md): `tutte_polynomial`, `graphic_matroid` |  |
| EdgeConnectivity | [graph_algorithms](graph_algorithms.md): `global_minimum_cut` |  |
| FindIndependentEdgeSet, FindEdgeCover, FindVertexCover, FindPostmanTour | [graph](graph.md): `maximum_matching`; [graph_algorithms](graph_algorithms.md): `maximum_weight_matching`, `minimum_vertex_cover`, `chinese_postman` | The edge cover follows from the matching |
| KCoreComponents | [graph_algorithms](graph_algorithms.md): `core_numbers` |  |
| FlowPolynomial | [graph_polynomials](graph_polynomials.md): `flow_polynomial` |  |
| BuckyballGraph, ButterflyGraph, CompleteKaryTree, DeBruijnGraph, HararyGraph, KnightTourGraph, StarGraph, WheelGraph | [named_graphs](named_graphs.md): `named_graph`, `butterfly_graph`, `complete_tree`, `de_bruijn_graph`, `harary_graph`, `chess_graph`, `star_graph`, `wheel_graph` |  |
| GraphUnion, Subgraph, NeighborhoodGraph, VertexAdd, VertexDelete, EdgeAdd, RelationGraph | [graph_operations](graph_operations.md): `graph_union`, `induced_subgraph`, `edge_subgraph`, `neighbourhood_graph`, `extended_graph`, `without_vertices`, `relation_graph` |  |
| IncidenceMatrix, WeightedAdjacencyMatrix | [graph_operations](graph_operations.md): `incidence_matrix`, `adjacency_matrix` |  |
| EdgeBetweennessCentrality, EccentricityCentrality, LinkRankCentrality, RadialityCentrality, StatusCentrality | [graph_measures](graph_measures.md): `edge_betweenness`, `distance_summary`, `link_rank`, `radiality_centrality` | The eccentricity and the sum of the distances, not their reciprocals |
| GraphAssortativity, GraphReciprocity, MeanDegreeConnectivity, MeanNeighborDegree | [graph_measures](graph_measures.md): `assortativity`, `degree_assortativity`, `reciprocity`, `degree_connectivity`, `mean_neighbour_degrees` |  |
| VertexCorrelationSimilarity, VertexCosineSimilarity, VertexDiceSimilarity, VertexJaccardSimilarity | [graph_measures](graph_measures.md): `vertex_similarity` |  |
| FindKClan, FindKClique, FindKClub, FindKPlex, LuccioSamiComponents, LambdaComponents | [graph_measures](graph_measures.md): `cohesive_groups`, `closed_groups`; [graph_connectivity](graph_connectivity.md): `edge_connected_components` |  |
| VertexConnectivity | [graph_connectivity](graph_connectivity.md): `vertex_connectivity` |  |
| FindSubgraphIsomorphism, FindIsomorphicSubgraph, IsomorphicSubgraphQ | [subgraphs](subgraphs.md): `find_embedding`, `embeddings`, `copy_count` |  |
| GraphAutomorphismGroup, CanonicalGraph, EdgeTransitiveGraphQ, VertexTransitiveGraphQ | [graph_symmetry](graph_symmetry.md): `automorphism_group`, `canonical_form`, `transitivity` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| NExpectation, NProbability | [distributions](distributions.md): `Distribution::expectation`, `Distribution::cdf`; [random_variables](random_variables.md): `event_probability` | One variable |

**Missing**

- NearestNeighborGraph, GraphLinkEfficiency, GraphHub, VertexCapacity, GraphPropertyDistribution, GraphPlot3D, LayeredGraphPlot3D

**Outside the scope**

- AnnotationValue, BaseStyle, Button, CompleteGraphQ, Dashed, DirectedEdge, DirectedGraphQ, EdgeIndex, EdgeLabels, EdgeQ, EdgeRules, EdgeShapeFunction, EdgeStyle, EdgeWeight, EmptyGraphQ, EventHandler, ExampleData, Export, ExpressionGraph, GeoGraphPlot, GraphData, GraphHighlightStyle, GraphQ, GraphValuePlot, HighlightGraph, Hyperlink, Import, Labeled, LoopFreeGraphQ, MeshConnectivityGraph, MixedGraphQ, MoleculeGraph, MorphologicalGraph, MultigraphQ, Pane, PathGraphQ, Placed, PopupWindow, Red, SimpleGraphQ, Style, TaggedNestGraph, Tooltip, UndirectedEdge, UndirectedGraphQ, VertexCoordinates, VertexIndex, VertexLabels, VertexList, VertexQ, VertexShape, VertexShapeFunction, VertexSize, VertexStyle, VertexWeight, WeightedGraphQ: storage, styles, interfaces and data

## Geometry

| Covered | By | Remark |
| :-- | :-- | :-- |
| TriangulateMesh, PolygonDecomposition, SimplePolygonQ | [computational_geometry](computational_geometry.md): `triangulate_polygon`, `is_simple_polygon`, `locate` |  |
| Nearest, NearestFunction, EuclideanDistance | [spatial_index](spatial_index.md): `KdTree::nearest` |  |
| EulerCharacteristic, PolyhedronGenus | [homology](homology.md): `euler_characteristic`; [surfaces](surfaces.md): `classify_surface` |  |
| EulerAngles, EulerMatrix, RollPitchYawAngles, RollPitchYawMatrix, RotationTransform | [quaternion](quaternion.md): `Quaternion::from_euler`, `Quaternion::to_euler`, `Quaternion::to_rotation_matrix`, `Quaternion::rotate` |  |
| RegionGaussianCurvature, RegionMeanCurvature, RegionMaxCurvature, RegionMinCurvature | [diffgeom](diffgeom.md): `gaussian_curvature`, `mean_curvature`, `principal_curvatures` | Of a parametric surface |
| FindClusters | [multivariate](multivariate.md): `k_means`, `dbscan`, `gaussian_mixture`, `hierarchical_clustering` |  |
| Plot3D, DensityPlot | [space_plot](space_plot.md): `Plot3::surface`; [plot](plot.md): `HeatLayer` |  |
| Expectation, Probability | [distributions](distributions.md): `Distribution::expectation`; [random_variables](random_variables.md): `symbolic_expectation`, `event_probability` |  |
| Graphics3D | [space_plot](space_plot.md): `Plot3::surface`, `Plot3::isosurface` |  |
| AngleBisector, PerpendicularBisector, PlanarAngle, CircleThrough | [plane_geometry](plane_geometry.md): `bisector_at`, `angle_bisectors`, `perpendicular_bisector`, `angle_at`, `circle_through`, `on_one_circle` | Exact |
| AASTriangle, ASATriangle, SASTriangle, SSSTriangle | [triangle_geometry](triangle_geometry.md): `triangle_from_two_angles`, `triangle_from_one_side`, `triangle_from_two_sides`, `triangle_from_sides`, `triangles_from_opposite_angle` | Exact |
| PolygonAngle, Perimeter, ConvexPolygonQ, CanonicalizePolygon, WindingCount, CrossingCount | [polygon_geometry](polygon_geometry.md): `inner_angles`, `polygon_perimeter`, `is_convex_outline`, `tidy_outline`, `winding_counts` | Exact |
| Midpoint, InfiniteLine, CollinearPoints, PositivelyOrientedPoints, NegativelyOrientedPoints, VectorAngle, Circumsphere | [plane_geometry](plane_geometry.md): `midpoint`, `line_through`, `on_one_line`, `turn_of`, `angle_at`, `circle_through`; [space_geometry](space_geometry.md): `space_point_between`, `space_line_through`, `on_one_space_line`, `six_volumes`, `cosine_between`, `sphere_through` | Exact, in the plane and in space |
| CoplanarPoints, InfinitePlane, DihedralAngle | [space_geometry](space_geometry.md): `on_one_plane`, `plane_through`, `plane_across`, `dihedral_cosine` | Exact |
| Cube, Dodecahedron, Hexahedron, Icosahedron, Octahedron, Tetrahedron, Parallelepiped, Prism, Pyramid, Polyhedron | [polyhedra](polyhedra.md): `uniform_solid`, `convex_polyhedron`, `parallelepiped`, `prism_over`, `pyramid_over`, `polyhedron_volume`, `polyhedron_surface`, `polyhedron_centroid`, `polyhedron_moment` | Exact |
| ConvexPolyhedronQ, DualPolyhedron, PolyhedronAngle, TruncatedPolyhedron | [polyhedra](polyhedra.md): `is_convex_polyhedron`, `dual_polyhedron`, `corner_angle`, `edge_angle`, `truncated_polyhedron` | The dual and the truncation of convex polyhedra; solid angles as doubles |
| ConvexHullMesh, ConvexHullRegion | [computational_geometry](computational_geometry.md): `convex_hull`; [polyhedra](polyhedra.md): `convex_polyhedron` | Exact, in the plane and in space |
| AffineTransform, ReflectionTransform, ScalingTransform, ShearingTransform, TranslationTransform, TransformationFunction, TransformationMatrix, GeometricTransformation, Rotate, Scale, Translate | [plane_maps](plane_maps.md): `affine_plane_map`, `plane_stretch`, `plane_scaling`, `plane_shear`, `plane_translation`, `plane_rotation`; [space_maps](space_maps.md): `affine_space_map`, `space_stretch`, `space_scaling`, `space_translation`, `space_rotation`, `map_polyhedron` | Exact, in the plane and in space |
| CrossingPolygon, WindingPolygon | [plane_regions](plane_regions.md): `PlaneRegion::make`, `FillRule` | Exact |
| DensityPlot3D, SliceVectorPlot3D, SurfaceContourPlot3D, SurfaceDensityPlot3D | [space_plot](space_plot.md): `Plot3::density`, `Plot3::slice_vectors`, `Plot3::slice_contour`, `Plot3::slice_density`, `PatchSlice` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| DelaunayMesh, VoronoiMesh | [computational_geometry](computational_geometry.md): `convex_hull`, `delaunay_triangulation`, `voronoi_edges` | In the plane and for integer coordinates only |
| Polygon, Circle, Line, Rectangle, Point, Graphics | [graphics](graphics.md): `Polygon`, `Circle`, `Line`, `Rect`, `Scene` | As drawings, not as geometric objects |
| DiscretizeRegion, MeshCells, MeshCoordinates, MeshCellCount, MeshCellMeasure, MeshCellQuality, MeshPrimitives, MaxCellMeasure, MeshRefinementFunction | [finite_elements](finite_elements.md): `box_mesh`, `disk_mesh`, `SimplexMesh`, `check_mesh`, `refine_mesh`, `bisect_cells`, `select_cells` | Simple shapes only |
| RescalingTransform | [graphics](graphics.md): `Affine` | Plane maps for figures |
| ShortestCurveDistance | [diffgeom](diffgeom.md): `geodesic_equations` | The equations only |
| SurfaceArea | [diffgeom](diffgeom.md): `area_element` | The integrand |
| Triangle, TriangleCenter, TriangleConstruct, TriangleMeasurement | [triangle_geometry](triangle_geometry.md): `triangle_centre`, `triangle_circle`, `triangle_measures`, `pedal_triangle`, `euler_line` | In the plane; 17 centres; no function for a single altitude, median or cevian |
| RegularPolygon, RegionBounds, BoundingRegion | [polygon_geometry](polygon_geometry.md): `regular_outline`, `polygon_centroid`, `second_moments`, `polygon_moment`, `plane_bounds`, `smallest_circle` | Exact for polygons and points of the plane; regular polygons of 3, 4, 6, 8, 12 and 24 corners |
| Sphere, SolidAngle | [space_geometry](space_geometry.md): `SpaceSphere`, `sphere_meets_sphere`, `tetrahedron_measures`, `tetrahedron_insphere`, `solid_angle_at` | In space only; the solid angle of a corner with three edges |
| UniformPolyhedron, Cuboid, Simplex, SimplePolyhedronQ | [polyhedra](polyhedra.md): `uniform_solid`, `parallelepiped`, `pyramid_over`, `polyhedron_edges` | No snub or star solids; no dimension above 3; the surface is checked to be closed, not to be free of crossings |
| RegionCentroid, MomentOfInertia, RegionMoment | [polygon_geometry](polygon_geometry.md): `polygon_centroid`, `second_moments`, `polygon_moment`; [polyhedra](polyhedra.md): `polyhedron_centroid`, `polyhedron_inertia`, `polyhedron_moment` | Exact for polygons and polyhedra only |
| LinearFractionalTransform | [plane_maps](plane_maps.md): `projective_plane_map`, `map_point`, `map_line`, `map_conic` | Exact, in the plane only |
| Cylinder, Cone | [quadrics](quadrics.md): `round_cylinder`, `round_cone`, `quadric_kind`, `quadric_axes`, `quadric_section`, `lines_on_quadric` | The infinite surfaces, not the solids with a bottom and a top |
| RegionUnion, RegionIntersection, RegionDifference, RegionSymmetricDifference, BooleanRegion, RegionWithin, RegionDisjoint, RegionEqual, RegionBoundary | [plane_regions](plane_regions.md): `plane_union`, `plane_intersection`, `plane_difference`, `plane_symmetric_difference`, `is_region_within`, `regions_meet`, `PlaneRegion::loops` | Exact, for regions of the plane with straight sides |
| OuterPolygon, InnerPolygon | [plane_regions](plane_regions.md): `without_holes`, `holes_of_region` | As regions |

**Missing**

- HalfLine, HalfPlane, Parallelogram, RandomPolygon (exact plane and space geometry, BL-020d)
- FilledTorus, Torus, Tube, InnerPolyhedron, OuterPolyhedron, AugmentedPolyhedron, BeveledPolyhedron, CanonicalizePolyhedron, PolyhedronDecomposition, RandomPolyhedron (solids, BL-020d)
- CSGRegion, ParametricRegion, TransformedRegion, InverseTransformedRegion, RegionProduct, RegionResize, RegionConvert, RegionDilation, RegionErosion, RegionCongruent, RegionSimilar, RegionDimension, RegionEmbeddingDimension, RegionNearest, RegionNearestFunction, RegionMemberFunction, RegionDistanceFunction, SignedRegionDistance, RegionFarthestDistance, RegionHausdorffDistance, RandomPoint, CanonicalizeRegion, ConstantRegionQ, BoundedRegionQ, ConvexRegionQ, SolidRegionQ, ShellRegion, SubdivisionRegion (regions as objects)
- ArrayMesh, BoundaryDiscretizeRegion, BoundaryMesh, ConcaveHullMesh, ConnectedMeshComponents, DimensionalMeshComponents, FindMeshDefects, GradientFittedMesh, NearestMeshCells, ReconstructionMesh, Remesh, RepairMesh, SimplifyMesh, SmoothMesh (processing of meshes)
- FindGeometricConjectures, GeometricAssertion, GeometricScene, GeometricStep, GeometricTest, GeometricSolveValues, RandomInstance (geometric theorem proving)
- ListSurfacePlot3D, ListCurvePathPlot, FindCurvePath

**Outside the scope**

- AdjacentMeshCells, AnatomyData, Annotation, BoundaryDiscretizeGraphics, BoundaryMeshRegionQ, CSGRegionQ, CSGRegionTree, ChemicalData, Composition, DiscretizeGraphics, EdgeForm, FaceForm, GeoElevationData, GraphicsComplex, HighlightMesh, ImageMesh, LaminaData, MeshCellCentroid, MeshCellHighlight, MeshCellIndex, MeshCellLabel, MeshCellMarker, MeshCellShapeFunction, MeshCellStyle, MeshQualityGoal, MeshRegionQ, PlaneCurveData, PolygonCoordinates, PolyhedronCoordinates, Printout3D, RegionQ, SolidData, SpaceCurveData, SurfaceData, UnconstrainedParameters, VertexColors, VertexNormals: knowledge base, styles, storage

## Probability and statistics

| Covered | By | Remark |
| :-- | :-- | :-- |
| CDF, InverseCDF, HazardFunction, SurvivalFunction, Quantile, Median, Entropy | [distributions](distributions.md): `Distribution::cdf`, `Distribution::quantile`, `Distribution::hazard`, `Distribution::survival`, `Distribution::entropy`; [stats](stats.md): `quantile`, `median` |  |
| ARMAProcess, ARProcess, MAProcess, ARIMAProcess, SARIMAProcess, SARMAProcess, TimeSeriesModelFit, TimeSeriesForecast | [timeseries](timeseries.md): `fit_arima`, `arima_forecast`; [stochastic](stochastic.md): `ar_autocovariance`, `ma_autocovariance` |  |
| ARCHProcess, GARCHProcess | [timeseries](timeseries.md): `fit_garch`, `garch_forecast` |  |
| TimeSeriesInvertibility, WeakStationarity | [stochastic](stochastic.md): `ma_is_invertible`, `is_wss`, `ar_is_stationary` |  |
| CorrelationFunction, PartialCorrelationFunction, AbsoluteCorrelationFunction, AutocorrelationTest | [timeseries](timeseries.md): `sample_acf`, `sample_pacf`, `ljung_box` |  |
| UnitRootTest | [timeseries](timeseries.md): `adf_test`, `kpss_test` |  |
| KalmanFilter | [kalman](kalman.md): `kalman_update`, `ekf_update`, `ukf_update`; [smc](smc.md): `bootstrap_particle_filter` |  |
| CoxModelFit, SurvivalModelFit, LogRankTest | [survival](survival.md): `fit_cox`, `kaplan_meier`, `log_rank` |  |
| ContinuousMarkovProcess, DiscreteMarkovProcess, StationaryDistribution | [stochastic](stochastic.md): `ctmc_stationary_distribution`, `stationary_distribution`, `absorbing_analysis` |  |
| ItoProcess, StratonovichProcess, WienerProcess, TransformedProcess | [stochastic_calculus](stochastic_calculus.md): `ito_formula`, `convert_integral`; [sde](sde.md): `milstein`; [processes](processes.md): `BrownianMotion` |  |
| PoissonProcess, RenewalProcess, RandomWalkProcess, QueueingProcess | [processes](processes.md): `PoissonProcess`, `renewal_function`, `SimpleWalk`, `MarkovQueue`, `pollaczek_khinchine` |  |
| RandomFunction, FindProcessParameters | [processes](processes.md): `simulate_waits`; [sde](sde.md): `simulate_terminal`; [timeseries](timeseries.md): `fit_arima` |  |
| DistributionFitTest, PearsonChiSquareTest, IndependenceTest, FisherRatioTest | [nonparametric](nonparametric.md): `anderson_darling`, `ks_one_sample`; [hyptest](hyptest.md): `chi_squared_goodness_of_fit`, `chi_squared_independence`, `variance_ratio_f` |  |
| AndersonDarlingTest, KolmogorovSmirnovTest, ShapiroWilkTest, MannWhitneyTest, SignTest, SignedRankTest, SpearmanRankTest, KendallTauTest, SpearmanRho, KendallTau, LocationTest, LocationEquivalenceTest, VarianceTest | [nonparametric](nonparametric.md): `anderson_darling`, `ks_one_sample`, `ks_two_sample`, `shapiro_wilk`, `mann_whitney`, `sign_test`, `wilcoxon_signed_rank`, `spearman`, `kendall`, `kruskal_wallis`; [regression](regression.md): `anova_one_way` |  |
| TTest, PairedTTest, ZTest, PairedZTest | [hyptest](hyptest.md): `one_sample_t_squared`, `two_sample_t_squared`, `paired_t_squared`, `z_squared`; [statbase](statbase.md): `student_t_two_sided` |  |
| PillaiTrace, PillaiTraceTest, WilksW, WilksWTest | [multivariate](multivariate.md): `manova`, `canonical_correlation` |  |
| EmpiricalDistribution, SmoothKernelDistribution, KernelMixtureDistribution, SmoothHistogram, SmoothDensityHistogram | [nonparametric](nonparametric.md): `empirical_distribution`, `kernel_density`; [distributions](distributions.md): `empirical_distribution` | One variable |
| Histogram, BinCounts, HistogramDistribution, DensityHistogram, BoxWhiskerChart | [plot](plot.md): `histogram_bins`, `HistogramLayer`, `SpreadLayer`; [draw](draw.md): `box_plot` |  |
| InterquartileRange, Quartiles, Commonest | [stats](stats.md): `iqr`, `quantile`, `modes` |  |
| BernoulliDistribution, BetaDistribution, BinomialDistribution, DirichletDistribution, DiscreteUniformDistribution, ErlangDistribution, ExponentialDistribution, FrechetDistribution, GumbelDistribution, LevyDistribution, LogisticDistribution, LogNormalDistribution, MultinomialDistribution, MultinormalDistribution, ParetoDistribution, StudentTDistribution, UniformDistribution, WeibullDistribution, MixtureDistribution, TruncatedDistribution, OrderDistribution, MaxStableDistribution, CategoricalDistribution | [distributions](distributions.md): `bernoulli_distribution`, `beta_distribution`, `binomial_distribution`, `DirichletDistribution`, `gamma_distribution`, `exponential_distribution`, `frechet_distribution`, `gumbel_distribution`, `levy_distribution`, `logistic_distribution`, `lognormal_distribution`, `MultinomialDistribution`, `MultivariateNormal`, `pareto_distribution`, `student_t_distribution`, `weibull_distribution`, `mixture_distribution`, `truncated_distribution`, `order_statistic_distribution`, `generalized_extreme_value_distribution`, `finite_distribution` |  |
| BinormalDistribution | [exotics](exotics.md): `bivariate_normal_cdf`; [distributions](distributions.md): `MultivariateNormal` |  |
| BooleanCountingFunction, UnateQ | [boolean_functions](boolean_functions.md): `threshold_form`, `is_monotone` |  |
| SurvivalDistribution | [survival](survival.md): `kaplan_meier` |  |
| ProbitModelFit, DesignMatrix, ModelFit, ModelFitReport, FittedModel, FindDistribution | [regression](regression.md): `fit_glm`; [statbase](statbase.md): `with_intercept`; [statinfer](statinfer.md): `ols`; [distributions](distributions.md): `fit_distribution` |  |
| FindDistributionParameters, MomentConvert, ProbabilityDistribution | [distributions](distributions.md): `fit_distribution`; [moment_equations](moment_equations.md): `moment_from_cumulants`, `cumulant_from_moments`; [random_variables](random_variables.md): `JointDensity` |  |
| EditDistance, HammingDistance, NeedlemanWunschSimilarity, SequenceAlignment, SmithWatermanSimilarity | [search](search.md): `edit_distance`; [coding_theory](coding_theory.md): `hamming_distance`; [sequence_alignment](sequence_alignment.md): `align` |  |
| SquaredEuclideanDistance, DistanceFunction | [persistence](persistence.md): `squared_distances`; [spatial_index](spatial_index.md): `KdTree::within_distance` |  |
| RandomGeneratorState, RandomSeeding, SeedRandom, BlockRandom | [rng](rng.md): `Rng` |  |
| Histogram3D | [space_plot](space_plot.md): `Plot3::histogram` |  |
| DistributionChart, QuantilePlot, ProbabilityPlot, PairedHistogram, PairedSmoothHistogram | [plot](plot.md): `SpreadLayer`; [charts](charts.md): `quantile_plot`, `probability_plot`, `paired_histogram`, `paired_smooth_histogram` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| CorrelationTest, PearsonCorrelationTest | [nonparametric](nonparametric.md): `spearman`; [stats](stats.md): `pearson_correlation_squared` | No p-value for Pearson's coefficient as a function |
| MedianDeviation | [regression](regression.md): `robust_regression` | Inside only |
| StableDistribution | [jump_calculus](jump_calculus.md): `draw_stable`; [random_variables](random_variables.md): `density_from_characteristic` | Variates, and the density by inversion |
| WignerSemicircleDistribution, MarchenkoPasturDistribution | [free_probability](free_probability.md): `semicircle_moments`, `free_poisson_moments` | Moments only |
| LinearModel, PolynomialModel, ExponentialModel, PowerModel, LogModel, PeriodicModel, FormulaModel | [statinfer](statinfer.md): `ols`; [nlsolve](nlsolve.md): `levenberg_marquardt` | The caller writes the model |
| Conditioned | [random_variables](random_variables.md): `conditional_probability`, `conditional_expectation` | Finite distributions and joint densities |
| DamerauLevenshteinDistance | [search](search.md): `edit_distance` | Without transpositions |
| Dendrogram | [multivariate](multivariate.md): `cut_dendrogram` | The tree, no drawing |

**Missing**

- BiweightLocation, BiweightMidvariance, CentralFeature, ContraharmonicMean, GeometricMean, HarmonicMean, MeanDeviation, QnDispersion, SnDispersion, QuartileDeviation, QuartileSkewness, RootMeanSquare, SpatialMedian, TrimmedMean, TrimmedVariance, WinsorizedMean, WinsorizedVariance (robust and other location and scale statistics)
- CopulaDistribution, JohnsonDistribution, PearsonDistribution, TukeyLambdaDistribution, WakebyDistribution, MultivariateHypergeometricDistribution, MultivariatePoissonDistribution, MultivariateTDistribution, NegativeMultinomialDistribution, GompertzMakehamDistribution, HjorthDistribution, CensoredDistribution (other families)
- CircularOrthogonalMatrixDistribution, CircularQuaternionMatrixDistribution, CircularRealMatrixDistribution, CircularSymplecticMatrixDistribution, CircularUnitaryMatrixDistribution, GaussianOrthogonalMatrixDistribution, GaussianSymplecticMatrixDistribution, GaussianUnitaryMatrixDistribution, InverseWishartMatrixDistribution, MatrixNormalDistribution, MatrixTDistribution, TracyWidomDistribution (random matrices)
- BirnbaumImportance, BarlowProschanImportance, CriticalityFailureImportance, CriticalitySuccessImportance, FussellVeselyImportance, ImprovementImportance, RiskAchievementImportance, RiskReductionImportance, StructuralImportance, FailureDistribution, ReliabilityDistribution, StandbyDistribution, BooleanConsecutiveFunction (reliability of systems)
- PoissonPointProcess, BinomialPointProcess, CauchyPointProcess, DiggleGatesPointProcess, DiggleGrattonPointProcess, GibbsPointProcess, HardcorePointProcess, InhomogeneousPoissonPointProcess, MaternPointProcess, NeymanScottPointProcess, PenttinenPointProcess, StraussHardcorePointProcess, StraussPointProcess, ThomasPointProcess, VarianceGammaPointProcess, EstimatedPointProcess, FindPointProcessParameters, PointProcessFitTest, PointCountDistribution, RandomPointConfiguration, PointDensity, MeanPointDensity, HistogramPointDensity, SmoothPointDensity, RipleyK, BesagL, PairCorrelationG, NearestNeighborG, EmptySpaceF, SpatialJ, SpatialBinnedPointData, SpatialPointData (spatial statistics)
- KernelModelFit, LocalModelFit, NearestModel, PerceptronModel, DecisionTreeModel (`timeseries.stl_decompose` has a local regression inside)
- BrayCurtisDistance, CanberraDistance, CanonicalWarpingDistance, ChessboardDistance, CorrelationDistance, CosineDistance, DiceDissimilarity, JaccardDissimilarity, ManhattanDistance, MatchingDissimilarity, NormalizedSquaredEuclideanDistance, RogersTanimotoDissimilarity, RussellRaoDissimilarity, SokalSneathDissimilarity, WarpingDistance, YuleDissimilarity, BinaryDistance, DistanceMatrix, MeanShift (distances of vectors, and dynamic time warping)
- HypoexponentialDistribution, FARIMAProcess, AdjustTimeSeriesForecast, ToInvertibleTimeSeries, QueueingNetworkProcess, WhiteNoiseProcess, BaringhausHenzeTest, BlomqvistBeta, BlomqvistBetaTest, BrownForsytheTest, ConoverTest, CramerVonMisesTest, GoodmanKruskalGamma, GoodmanKruskalGammaTest, HoeffdingD, HoeffdingDTest, JarqueBeraALMTest, KuiperTest, LeveneTest, MardiaCombinedTest, MardiaKurtosisTest, MardiaSkewnessTest, SiegelTukeyTest, VarianceEquivalenceTest, WatsonUSquareTest, SpatialRandomnessTest, ProbabilityScalePlot, RarerProbability, SliceDistribution

**Outside the scope**

- AlternativeHypothesis, ColorDistance, ConfidenceLevel, ConfidenceTransform, DateDifference, DispersionEstimatorFunction, Distributed, DistanceTransform, EventData, EventSeries, FeatureDistance, FitDegree, GeoDistance, HypothesisTestData, ImageDistance, LinearOffsetFunction, LinkFunction, NominalVariables, PointProcessEstimator, PointProcessParameterAssumptions, PointProcessParameterQ, ProcessParameterAssumptions, ProcessParameterQ, RandomColor, RandomEntity, RandomImage, RandomWord, RankedMax, RankedMin, ResourceData, SignificanceLevel, StrataVariables, TakeLargest, TakeSmallest, TemporalData, TimeSeries, TravelDistance, TravelTime, VarianceEstimatorFunction, VerifyTestAssumptions, WeightedData, Weights: options, storage, images, maps

## Signal processing

| Covered | By | Remark |
| :-- | :-- | :-- |
| ButterworthFilterModel, Chebyshev1FilterModel, Chebyshev2FilterModel, EllipticFilterModel, BesselFilterModel, BiquadraticFilterModel, ToDiscreteTimeModel | [filters](filters.md): `design_iir`, `analog_prototype`, `bilinear_transform`, `Section`; [linear_systems](linear_systems.md): `c2d` |  |
| LowpassFilter, HighpassFilter, BandpassFilter, BandstopFilter, RecurrenceFilter | [filters](filters.md): `fir_from_window`, `filter_sections`, `filter_forward_backward`, `filter_transfer` |  |
| LeastSquaresFilterKernel, EquirippleFilterKernel, FrequencySamplingFilterKernel | [filters](filters.md): `fir_least_squares`, `fir_minimax`, `fir_frequency_sampling` |  |
| BlackmanWindow, HammingWindow, KaiserWindow | [filters](filters.md): `blackman_window`, `hamming_window`, `kaiser_window`, `dpss_windows` |  |
| TransferFunctionPoles, TransferFunctionZeros, TransferFunctionTransform, StateSpaceModel | [filters](filters.md): `transfer_to_zpk`, `to_lowpass`, `transfer_to_state_space` |  |
| TimeSeriesResample | [filters](filters.md): `resample`, `decimate` |  |
| HistogramList | [plot](plot.md): `histogram_bins` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| DifferentiatorFilter, HilbertFilter, DerivativeFilter | [filters](filters.md): `savitzky_golay`, `fir_least_squares`; [transforms](transforms.md): `analytic_signal` | No kernel design for them |
| MeanFilter, GradientFilter | [dsp](dsp.md): `fir_filter`; [finite_differences](finite_differences.md): `differentiate_samples` | As a kernel of the caller |

**Missing**

- MaxDetect, MinDetect, CrossingDetect, FindAnomalies (no detection in samples)
- TimeSeriesAggregate

**Outside the scope**

- DirichletWindow: the constant 1
- AudioIdentify, AudioIntervals, AudioLocalMeasurements, AudioMeasurements, AudioPitchShift, AudioPlot, AudioReverb, BinaryReadList, Classify, ContourDetect, DeviceRead, EdgeDetect, FeatureSpacePlot, FindFaces, ImageMeasurements, NetModel, PitchRecognize, SpeechRecognize: sound, images, devices and machine learning

## Control

| Covered | By | Remark |
| :-- | :-- | :-- |
| ControllabilityMatrix, ObservabilityMatrix, ControllabilityGramian, ObservabilityGramian, ControllableModelQ, ObservableModelQ, ControllableDecomposition, ObservableDecomposition, KroneckerModelDecomposition, MinimalStateSpaceModel, InternallyBalancedDecomposition | [linear_systems](linear_systems.md): `controllability_matrix`, `observability_matrix`, `gramians`, `controllability`, `observability`, `kalman_decomposition`, `minimal_realization`, `balance` |  |
| DiscreteLQRegulatorGains, LQRegulatorGains, LQOutputRegulatorGains, StateFeedbackGains, EstimatorGains, LQEstimatorGains, DiscreteLQEstimatorGains, KalmanEstimator, LQGRegulator, EstimatorRegulator, StateOutputEstimator | [control_design](control_design.md): `lqr`, `place`, `ackermann`, `observer_gain`, `kalman_gain`, `lqg`, `lqi`, `observer_controller` |  |
| OutputResponse, StateResponse, InputOutputResponse, InputOutputResponseData | [linear_systems](linear_systems.md): `simulate`, `step_response`, `impulse_response`, `ramp_response` |  |
| PIDTune, PIDDerivativeFilter | [control_design](control_design.md): `tune_step`, `tune_ultimate`, `design_pid`, `pid_transfer` |  |
| SystemsModelDelay, SystemsModelDelayApproximate, SystemsModelFeedbackConnect, SystemsModelSeriesConnect, SmithDelayCompensator | [linear_systems](linear_systems.md): `absorb_delays`, `pade`, `feedback`, `series`; [control_design](control_design.md): `smith_predictor` |  |
| ToContinuousTimeModel, DiscreteInputOutputModel | [linear_systems](linear_systems.md): `d2c`; [control_design](control_design.md): `arx` |  |
| ModelPredictiveController | [control_design](control_design.md): `mpc` |  |
| GainMargins, PhaseMargins, GainPhaseMargins, StabilityMargins | [linear_systems](linear_systems.md): `margins`; [control](control.md): `stability_margins` |  |
| FeedbackLinearize, SystemsModelVectorRelativeOrders | [control_design](control_design.md): `feedback_linearization`, `relative_degree` |  |
| RootLocusPlot, PoleZeroPlot | [linear_systems](linear_systems.md): `root_locus`, `poles`; [control_plots](control_plots.md): `root_locus_plot`, `pole_zero_plot` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| DescriptorStateSpace | [dae](dae.md): `solve_linear_dae`; [normal_forms](normal_forms.md): `kronecker_form` | No model type |
| NonlinearStateSpaceModel, AffineStateSpaceModel | [control_design](control_design.md): `AffineSystem`; [simulation](simulation.md): `linearize_at` | Symbolic affine systems and simulation models |
| StateTransformationLinearize, LinearizingTransformationData | [control_design](control_design.md): `feedback_linearization` | Through the output only |

**Missing**

- OutputControllabilityMatrix, OutputControllableModelQ, JordanModelDecomposition, DualSystemsModel, StateSpaceTransform (one line each with the matrix functions)
- SystemsModelLinearity, CarlemanLinearize, AsymptoticOutputTracker, FullInformationOutputRegulator, LQRegulatorTrain, FeedbackSector

**Outside the scope**

- SystemsModelDelete, SystemsModelExtract, FeedbackSectorStyle, FeedbackType, NicholsGridLines, NyquistGridLines, PhaseRange, PIDFeedforward, PlotLayout, PoleZeroMarkers, StabilityMarginsStyle: options and styles

## Logic

| Covered | By | Remark |
| :-- | :-- | :-- |
| BooleanMaxterms, BooleanMinterms, BooleanVariables | [boolean_functions](boolean_functions.md): `table_of`, `depends_on` |  |
| SatisfiabilityCount, SatisfiabilityInstances, TautologyQ | [boolean_functions](boolean_functions.md): `Bdd`; [csp](csp.md): `solution_count`; [sat](sat.md): `IncrementalSat` | Tautology: the negation is unsatisfiable |
| Majority, Conjunction, Disjunction | [boolean_functions](boolean_functions.md): `threshold_form`, `combine` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| FindEquationalProof, AxiomaticTheory, ProofObject | [logic](logic.md): `solve` | Horn clauses by resolution; no equational reasoning (completion) and no proof object |

**Missing**

- TensorReduce, TrigReduce

**Outside the scope**

- BitLength, BitShiftLeft: the C++ language
- AllTrue, AnyTrue, NoneTrue, Equivalent, Implies, Nand, Nor, Not, Xor, Xnor: the C++ language

## Finance

| Covered | By | Remark |
| :-- | :-- | :-- |
| TimeValue, EffectiveInterest, Cashflow, Annuity, AnnuityDue | [finance](finance.md): `fv`, `pv`, `effect`, `nominal`, `npv`, `xnpv`, `pmt`, `CashflowSchedule`, `growing_annuity_pv` |  |
| FinancialBond | [finance](finance.md): `bond_price`, `bond_yield`, `accrued_interest`, `bond_duration`; [fixedincome](fixedincome.md): `odd_first_price`, `dv01` |  |
| FinancialDerivative | [pricing](pricing.md): `black_scholes_price`, `black_scholes_greeks`, `implied_volatility`, `longstaff_schwartz_american`, `digital_cash_or_nothing`; [exotics](exotics.md): `barrier_analytic`, `lookback_price`, `crr_binomial` |  |
| DayCount | [finance](finance.md): `year_fraction` |  |
| CurrencyConvert | [currency](currency.md): `RateTable::convert` | With rates of the caller |
| FinancialData | [marketdata](marketdata.md): `parse_quote`, `parse_bars` | Parses the answers of three providers |
| CandlestickChart, TradingChart, RenkoChart | [charts](charts.md): `trading_chart`, `renko_chart` |  |

**Missing**

- BusinessDayQ (no calendars of holidays)

**Outside the scope**

- InteractiveTradingChart, InflationAdjust, ServiceExecute, BlockchainBlockData, BlockchainData, BlockchainTransactionData, DateObject, DatePlus: services, data and calendar

## Units

| Covered | By | Remark |
| :-- | :-- | :-- |
| UnitConvert, UnitDimensions, CompatibleUnitQ, KnownUnitQ | [units](units.md): `convert_value`, `convert_exactly`, `Unit`, `are_compatible`, `UnitTable::parse`; [physical_units](physical_units.md): `convert_unit`, `dimension_name` | The last one by the error returned |
| QuantityMagnitude, QuantityUnit, QuantityQ, CommonUnits, QuantityForm | [quantities](quantities.md): `value_in`, `convert_quantity`, `quantity_text`, `rounded_text`; [units](units.md): `Quantity`; [level_units](level_units.md): `level_of` for decibels, pH and magnitudes |  |
| MixedUnit, MixedMagnitude | [quantities](quantities.md): `split_quantity`, `mixed_text`; [units](units.md): `UnitTable::parse_quantity` |  |
| UnitSimplify | [quantities](quantities.md): `simplify_unit`, `express_in`, `convert_with` |  |
| IndependentUnit, IndependentUnitDimension | [units](units.md): `UnitTable::define_base`, `UnitTable::define` | In a table of the user |
| QuantityVariableDimensions, DimensionalCombinations | [physical_units](physical_units.md): `dimension_of`; [units](units.md): `independent_groups`, `product_exponents`; [quantities](quantities.md): `pi_groups` |  |

| Partly | By | Missing |
| :-- | :-- | :-- |
| QuantityVariable | [physical_units](physical_units.md): `dimension_of`; [quantities](quantities.md): `evaluate_quantities` | Symbols get a dimension from the caller, not from the name of a physical quantity |
| NondimensionalizationTransform | [quantities](quantities.md): `pi_groups`; [physical_units](physical_units.md): `dimensionless_groups` | The groups only: no equation is rewritten |

**Missing**

- IndependentPhysicalQuantity (no names of physical quantities), QuantityDistribution (distributions take pure numbers)

**Outside the scope**

- DatedUnit, FormulaData, TargetUnits, QuantityVariableCanonicalUnit, QuantityVariableIdentifier, QuantityVariablePhysicalQuantity: knowledge base and options

## Visualization

| Covered | By | Remark |
| :-- | :-- | :-- |
| LogPlot, LogLogPlot, LogLinearPlot, ListLogLogPlot, ListLogLinearPlot, DateListLogPlot, DateListStepPlot | [draw](draw.md): `log_log_plot`; [plot](plot.md): `XyLayer`, `Options` |  |
| ParametricPlot, PolarPlot, ListPolarPlot | [draw](draw.md): `parametric_plot`, `polar_curve_plot`; [plot](plot.md): `polar_plot`, `CurveLayer` |  |
| ListPlot3D, ListContourPlot, ListDensityPlot, ListStreamPlot, ReliefPlot | [space_plot](space_plot.md): `Plot3::surface`; [plot](plot.md): `ContourLayer`, `HeatLayer`, `FieldLayer` |  |
| PieChart, BarLegend, LineLegend, PlotLegends, PlotLabels, Callout, Frame, Filling, Mesh, PlotStyle, Legended, Inset, GridLines | [plot](plot.md): `pie_chart`, `Options`, `Note`, `XyLayer` |  |
| GraphicsGrid, GraphicsRow, Grid, Column, Row, Multicolumn | [plot](plot.md): `plot_grid` |  |
| ColorFunction, ScalingFunctions | [plot](plot.md): `colormap`, `Options` |  |
| ParametricPlot3D, SphericalPlot3D, RevolutionPlot3D | [space_plot](space_plot.md): `Plot3::parametric`, `Plot3::curve`, `Plot3::spherical`, `Plot3::revolution` |  |
| SliceContourPlot3D, SliceDensityPlot3D, ListSliceContourPlot3D, ListSliceDensityPlot3D, ListSliceVectorPlot3D | [space_plot](space_plot.md): `Plot3::slice_contour`, `Plot3::slice_density`, `Plot3::slice_vectors`, `Volume::between`, `sampled_field` |  |
| ArrayPlot3D, ListContourPlot3D, ListDensityPlot3D, ListLinePlot3D, ListPointPlot3D | [space_plot](space_plot.md): `Plot3::voxels`, `Plot3::isosurface`, `Plot3::density`, `Plot3::line`, `Plot3::scatter` |  |
| ListStreamPlot3D, ListVectorPlot3D, StreamPlot3D, VectorDisplacementPlot3D, ListVectorDisplacementPlot3D | [space_plot](space_plot.md): `Plot3::streamlines`, `Plot3::vector_field`, `Plot3::displacement`, `sampled_field` |  |
| BarChart3D, BubbleChart3D, PieChart3D, RectangleChart3D, SectorChart3D, SmoothHistogram3D, ListFitPlot3D | [space_plot](space_plot.md): `Plot3::bars`, `Plot3::bubbles`, `Plot3::pie`, `Plot3::rectangles`, `Plot3::sectors`, `Plot3::smooth_histogram`, `Plot3::fitted` |  |
| BubbleChart, RectangleChart, SectorChart, PairedBarChart, PairwiseListPlot, StackedListPlot, StackedDateListPlot, TernaryListPlot, RadialAxisPlot | [charts](charts.md): `bubble_chart`, `rectangle_chart`, `sector_chart`, `paired_bars`, `scatter_matrix`, `stacked_areas`, `ternary_plot`, `radar_chart` |  |
| NumberLinePlot, TimelinePlot, WordCloud, DateHistogram, ChromaticityPlot | [charts](charts.md): `number_line`, `timeline_chart`, `word_cloud`, `date_histogram`, `chromaticity_plot` |  |
| ComplexArrayPlot, ComplexContourPlot, ComplexListPlot, ComplexRegionPlot, ComplexStreamPlot, ComplexVectorPlot | [field_plots](field_plots.md): `complex_array_plot`, `complex_contour_plot`, `complex_list_plot`, `complex_region_plot`, `plane_field_of`, `field_plot` |  |
| LineIntegralConvolutionPlot, ListLineIntegralConvolutionPlot, StreamDensityPlot, ListStreamDensityPlot, VectorDensityPlot, ListVectorDensityPlot, VectorDisplacementPlot, ListVectorDisplacementPlot | [field_plots](field_plots.md): `convolution_plot`, `field_plot`, `displacement_plot`, `sampled_plane_field` |  |
| ListFitPlot | [charts](charts.md): `fit_chart` | Polynomials |
| Animate | [animation](animation.md): `animate`, `of_frames`; from text `draw.animate` | No controls to stop it |

**Outside the scope**

- AnatomyPlot3D, AngularGauge, BarOrigin, BarSpacing, ChartElementFunction, ChartElements, ChartLabels, ChartLegends, ChartStyle, ChromaticityPlot3D, ClippingStyle, GeoBubbleChart, GeoHistogram, GeoListPlot, GeoRegionValuePlot, GeoSmoothHistogram, GeoStreamPlot, GeoVectorPlot, HorizontalGauge, IconData, ImageAssemble, ImageCollage, ImageSize, LabelingFunction, LegendAppearance, Manipulate, MeshFunctions, PlotFit, PlotFitElements, ReImLabels, ReImStyle, ReferenceLineStyle, SectorOrigin, SectorSpacing, StatusArea, StreamColorFunction, StreamMarkers, StreamPoints, StreamScale, StreamStyle, TabView, VectorAspectRatio, VectorColorFunction, VectorMarkers, VectorPoints, VectorRange, VectorScaling, VectorSizes, VectorStyle, VerticalGauge: styles, maps, images and interactive elements

## GAMS

The classes are those of the NIST Guide to Available Mathematical Software (<https://gams.nist.gov/>), read on 2026-12-23. The table groups the subclasses. The last column names the subclass codes where something is missing.

| Class | Covered by | Missing |
| :-- | :-- | :-- |
| A Arithmetic, error analysis | [bigint](bigint.md): `BigInt`; [bigrational](bigrational.md): `BigRational`; [bigfloat](bigfloat.md): `BigFloat`; [bigdecimal](bigdecimal.md): `BigDecimal`; [doubledouble](doubledouble.md): `DoubleDouble`; [complex](complex.md): `Complex`; [widefloat](widefloat.md): `WideReal`; [extrapolation](extrapolation.md): `levin_u`, `wynn_epsilon`; [interval_arithmetic](interval_arithmetic.md): `RealEnclosure`; [numerical_limits](numerical_limits.md): `infinite_sum`, `function_limit` | A4c: complex numbers of arbitrary precision |
| B Number theory | [integers](integers.md): `factor`, `primality`; [numbertheory](numbertheory.md): `crt`; [numberfield](numberfield.md): `Field` | The functions of BL-005d |
| C Elementary and special functions | see [dlmf-coverage](dlmf-coverage.md) | See there |
| D1 Vector and matrix operations | [linear_systems](linear_systems.md): `multiply`; [matrix_functions](matrix_functions.md): `ZMatrix`; [svd](svd.md): `matrix_norm_2`; [sparse_solvers](sparse_solvers.md): `apply_rows` | — |
| D2 Linear systems | [matrix_functions](matrix_functions.md): `dense_solve`; [bandsolve](bandsolve.md): `solve_banded`, `solve_tridiagonal`; [statbase](statbase.md): `spd_solve`; [sparse_solvers](sparse_solvers.md): `SparseLu`, `preconditioned_gmres`; [krylov](krylov.md): `minres`; [dense_solvers](dense_solvers.md): `RealLu`, `SymmetricFactors` | D2b2, D2c2, D2c4, D2d: banded positive definite, and complex banded, sparse and Hermitian systems |
| D3 Determinants | [bigmatrix](bigmatrix.md): `BigMatrix::determinant`; [statbase](statbase.md): `spd_log_determinant`; [dense_solvers](dense_solvers.md): `RealLu` | Determinants of banded and sparse matrices |
| D4 Eigenvalues | [statbase](statbase.md): `symmetric_eigen`; [eigensolve](eigensolve.md): `general_eigen`, `tridiagonal_eigenpairs`, `krylov_schur`, `lobpcg`; [matrix_functions](matrix_functions.md): `hermitian_eigen`; [numeric_forms](numeric_forms.md): `generalized_schur`; [jordan](jordan.md): `jordan_form` | D4a6, D4b5: a banded method of its own |
| D5 D6 QR and singular values | [numeric_forms](numeric_forms.md): `householder_qr`, `complex_svd`, `generalized_svd`; [svd](svd.md): `svd`; [eigensolve](eigensolve.md): `golub_kahan_svd`; [dense_solvers](dense_solvers.md): `minimum_norm_least_squares` | — |
| D7 Updates of decompositions | [dense_solvers](dense_solvers.md): `cholesky_update` | LU, QR and singular values after a change of rank one |
| D8 Other matrix equations | [linear_systems](linear_systems.md): `sylvester`, `lyapunov`, `discrete_lyapunov`; [control_design](control_design.md): `care`, `dare` | — |
| D9 Over- and underdetermined systems | [statbase](statbase.md): `householder_least_squares`; [regression](regression.md): `least_absolute_deviations`; [dense_solvers](dense_solvers.md): `minimum_norm_least_squares`, `equality_least_squares`, `bounded_least_squares` | D9a2: minimax; D9c: the generalized inverse as a matrix |
| E1 Interpolation in one variable | [splines](splines.md): `CubicSpline`, `HermiteSpline`; [interpolation](interpolation.md): `BarycentricInterpolant`; [collocation](collocation.md): `interpolate`; [grid_interpolation](grid_interpolation.md): `GridInterpolant` | Rational and trigonometric interpolation |
| E2 Interpolation in several variables | [blocks](blocks.md): `lookup_2d`; [grid_interpolation](grid_interpolation.md): `GridInterpolant`; [scattered_interpolation](scattered_interpolation.md): `RadialInterpolant` | — |
| F1 One equation | [scalar_root](scalar_root.md): `bracketed_zero`; [roots](roots.md): `isolate_real_roots`, `refine_root`; [numeric](numeric.md): `durand_kerner`; [numeigen](numeigen.md): `companion_eigenvalues`; [certified_roots](certified_roots.md): `enclose_roots`, `polynomial_root_discs` | — |
| F2 Systems of equations | [nlsolve](nlsolve.md): `newton`, `broyden`, `newton_krylov`, `anderson`, `parallel_multistart`; [certified_roots](certified_roots.md): `enclose_solutions`; [sparse_newton](sparse_newton.md): `solve_sparse_newton` | — |
| F3 G4 Service routines | — | G4c: a check of derivatives supplied by the user |
| G1 Unconstrained optimization | [optimize](optimize.md): `brent_minimize`, `bfgs`, `l_bfgs`, `newton_method`, `nelder_mead` | — |
| G2a G2c G2d Linear, integer and network problems | [lp](lp.md): `maximize`; [ipm](ipm.md): `solve_ipm`; [integer_programming](integer_programming.md): `maximize_integer`, `pack_bins`; [graph](graph.md): `min_cost_flow`, `assignment`; [graph_algorithms](graph_algorithms.md): `shortest_route` | G2a2: sparse constraints |
| G2e Quadratic programming | [control_design](control_design.md): `solve_qp` | G2e2: indefinite |
| G2f G2h Geometric and general nonlinear programming | [dense_solvers](dense_solvers.md): `bounded_least_squares` | General nonlinear functions with bounds, linear and nonlinear constraints |
| G2i Global solution | [metaheuristics](metaheuristics.md): `differential_evolution`, `cma_es`; [optimize](optimize.md): `multistart` | With proof (branch and bound over intervals) |
| G3 Optimal control | [control_design](control_design.md): `lqr`, `mpc`; [low_thrust](low_thrust.md): `minimum_energy_control` | General nonlinear optimal control |
| H1 Numerical differentiation | [extrapolation](extrapolation.md): `richardson_derivative`; [finite_differences](finite_differences.md): `differentiate_samples`, `stencil_weights`; [hypercomplex](hypercomplex.md): `derivative`, `multicomplex_derivative`; [numerical_limits](numerical_limits.md): `numerical_derivative` | — |
| H2a Quadrature in one dimension | [quadrature](quadrature.md): `integrate_adaptive`, `integrate_endpoint_singular`, `integrate_principal_value`, `gauss_jacobi`, `gauss_laguerre`, `gauss_hermite`; [oscillatory](oscillatory.md): `integrate_oscillatory`, `integrate_fourier` | H2a1b: data on a grid of unequal steps |
| H2b Quadrature in several dimensions | [quadrature](quadrature.md): `integrate_box`; [qmc](qmc.md): `adaptive_qmc`; [montecarlo](montecarlo.md): `integrate`; [region_quadrature](region_quadrature.md): `integrate_simplices`, `integrate_ball`, `integrate_sphere`, `integrate_unbounded_box` | — |
| I1a Initial value problems | [odesolve](odesolve.md): `solve_ivp`, `solve_separable`; [daenl](daenl.md): `solve_nonlinear_dae`; [dae](dae.md): `solve_nonlinear_index2_dae`; [sparse_stiff](sparse_stiff.md): `solve_sparse_stiff` | I1a1c: extrapolation methods; a sparse mass matrix |
| I1b Boundary value problems | [odesolve](odesolve.md): `solve_bvp_collocation`, `solve_bvp_shooting`; [collocation](collocation.md): `solve_collocation`; [pde_separation](pde_separation.md): `sturm_liouville_modes`; [parametric_bvp](parametric_bvp.md): `solve_parametric_bvp` | Singular ends |
| I2 Partial differential equations | [finite_elements](finite_elements.md): `solve_parabolic`, `solve_elliptic`, `solve_wave`; [finite_volumes](finite_volumes.md): `solve_finite_volumes`; [finite_differences](finite_differences.md): `solve_poisson_grid`; [spectral](spectral.md): `dg_advection_step`; [sparse_solvers](sparse_solvers.md): `solve_multigrid` | I2b1c: biharmonic; I2b3: eigenvalues on general domains; I2b2: nonlinear elliptic; I2b4a: triangulation of general domains |
| I3 Integral equations | [inteq](inteq.md): `fredholm2_separable`, `volterra2_picard`; [operator_theory](operator_theory.md): `integral_operator_eigenvalues`, `fredholm_determinant` | A general numerical solver (Nystrom, product integration) |
| J1 J2 Trigonometric transforms, convolutions | [transforms](transforms.md): `dft`, `dft_nd`, `real_dft`, `dct`, `dst`, `nufft_type1`; [fft](fft.md): `convolve` | — |
| J3 Laplace transforms | [laplace](laplace.md): `laplace_transform`, `inverse_laplace` | Numerical inversion |
| J4 Hilbert transforms | [transforms](transforms.md): `hilbert_transform` | Of a function |
| K1a Linear least squares | [statbase](statbase.md): `householder_least_squares`; [statinfer](statinfer.md): `weighted_ols`; [regression](regression.md): `elastic_net`; [dense_solvers](dense_solvers.md): `equality_least_squares`, `bounded_least_squares` | Splines, polynomials in an orthogonal basis |
| K1b Nonlinear least squares | [nlsolve](nlsolve.md): `levenberg_marquardt` | Covariance of the parameters; constraints |
| K2 Minimax approximation | [filters](filters.md): `fir_minimax` | Polynomials and rational functions (Remez, AAA) |
| K3 Least absolute value | [regression](regression.md): `least_absolute_deviations` | — |
| K4 K5 Other approximation, smoothing | [pade](pade.md): `pade`; [series](series.md): `taylor_polynomial`; [collocation](collocation.md): `fit_chebyshev`; [filters](filters.md): `savitzky_golay`; [scattered_interpolation](scattered_interpolation.md): `RadialInterpolant` | Smoothing splines; local regression as a function |
| L1 L2 Data summary and manipulation | [stats](stats.md): `mean`, `quantile`, `covariance_matrix` | Robust and trimmed statistics; missing values |
| L3 Statistical graphics | [plot](plot.md): `HistogramLayer`, `SpreadLayer`, `BarLayer`, `pie_chart`; [charts](charts.md): `quantile_plot`, `probability_plot`, `lag_plot`, `density_histogram`, `scatter_matrix`; [space_plot](space_plot.md): `Plot3::histogram` | — |
| L4 Data analysis | [nonparametric](nonparametric.md): `kernel_density`, `mann_whitney`, `anderson_darling`; [distributions](distributions.md): `fit_distribution`; [hyptest](hyptest.md): `chi_squared_independence` | Probability plots, tolerance limits, outlier tests |
| L5 L6 Distributions, random numbers | [distributions](distributions.md): `Distribution`, `MultivariateNormal`; [rng](rng.md): `Rng`; [random_sampling](random_sampling.md): `AliasTable`; [experiment](experiment.md): `latin_square` | Multivariate normal distribution function beyond two variables; random orthogonal and correlation matrices |
| L7 Analysis of variance | [regression](regression.md): `anova_one_way`, `anova_two_way`, `anova_repeated_measures`; [multivariate](multivariate.md): `manova`; [experiment](experiment.md): `d_optimal` | L7c, L7d: more than two factors |
| L8 Regression | [statinfer](statinfer.md): `ols`, `ridge`; [regression](regression.md): `fit_glm`, `robust_regression`, `quantile_regression` | Errors in variables, choice of variables, splines, inference for nonlinear models |
| L9 Categorical data | [nonparametric](nonparametric.md): `fisher_exact`, `fisher_exact_table`, `mcnemar` | Log-linear models by name (they are Poisson models of `fit_glm`), median polish |
| L10 Time series | [timeseries](timeseries.md): `fit_arima`, `arima_forecast`, `fit_var`; [spectra](spectra.md): `welch`, `burg`, `cross_spectrum` | Complex demodulation, transfer function models |
| L11 L12 L13 L14 L16 Multivariate analysis | [multivariate](multivariate.md): `factor_analysis`, `principal_components`, `canonical_correlation`, `fit_discriminant`, `k_means`, `hierarchical_clustering`, `classical_scaling` | Divisive clustering, distances between observations |
| L15 Survival analysis | [survival](survival.md): `kaplan_meier`, `fit_cox`, `fit_weibull` | — |
| L17 Statistical data sets | — | Outside: a store of data |
| M Simulation, stochastic modelling | [stochastic](stochastic.md): `stationary_distribution`; [processes](processes.md): `MarkovQueue`, `simulate_waits`; [graph_algorithms](graph_algorithms.md): `critical_path` | M3: reliability and quality control |
| N Data handling | [sorting](sorting.md): `merge_sort`, `external_sort`; [search_structures](search_structures.md): `AvlTree`; [boolean_functions](boolean_functions.md): `gathered` | N1: outside, input and output belong to the program |
| O Symbolic computation | [simplify](simplify.md): `simplify`; [diff](diff.md): `differentiate`; [symint](symint.md): `integrate` | See the tables above |
| P Computational geometry | [computational_geometry](computational_geometry.md): `convex_hull`, `delaunay_triangulation`; [spatial_index](spatial_index.md): `KdTree` | Three dimensions, BL-020d |
| Q Graphics | [plot](plot.md): `Plot`; [graphics](graphics.md): `to_svg` | See Visualization above |
| R Service routines | [catalog](catalog.md): `catalog_search`; [core](core.md): `to_string_view` | Machine constants: the C++ standard library |
| S Software development tools | — | Outside |
| Z Other | — | Outside |

## Pages used

- Numerical analysis: [NumericalEvaluationAndPrecision](https://reference.wolfram.com/language/guide/NumericalEvaluationAndPrecision.html), [NumericalFunctions](https://reference.wolfram.com/language/guide/NumericalFunctions.html), [PrecisionAndAccuracyControl](https://reference.wolfram.com/language/guide/PrecisionAndAccuracyControl.html), [IntervalArithmetic](https://reference.wolfram.com/language/guide/IntervalArithmetic.html), [NumbersWithUncertainty](https://reference.wolfram.com/language/guide/NumbersWithUncertainty.html), [CurveFittingAndApproximateFunctions](https://reference.wolfram.com/language/guide/CurveFittingAndApproximateFunctions.html), [DataTransformsAndSmoothing](https://reference.wolfram.com/language/guide/DataTransformsAndSmoothing.html)
- Calculus: [Calculus](https://reference.wolfram.com/language/guide/Calculus.html), [SeriesExpansions](https://reference.wolfram.com/language/guide/SeriesExpansions.html), [Asymptotics](https://reference.wolfram.com/language/guide/Asymptotics.html), [GeneralizedFunctions](https://reference.wolfram.com/language/guide/GeneralizedFunctions.html), [DiscreteCalculus](https://reference.wolfram.com/language/guide/DiscreteCalculus.html), [RecurrenceAndSumFunctions](https://reference.wolfram.com/language/guide/RecurrenceAndSumFunctions.html), [VectorAnalysis](https://reference.wolfram.com/language/guide/VectorAnalysis.html), [FunctionProperties](https://reference.wolfram.com/language/guide/FunctionProperties.html), [FunctionsOfComplexVariables](https://reference.wolfram.com/language/guide/FunctionsOfComplexVariables.html)
- Differential equations: [DifferentialEquations](https://reference.wolfram.com/language/guide/DifferentialEquations.html), [DifferentialEquationsWithEvents](https://reference.wolfram.com/language/guide/DifferentialEquationsWithEvents.html), [PDEModeling](https://reference.wolfram.com/language/guide/PDEModeling.html), [PDEModelingAndAnalysis](https://reference.wolfram.com/language/guide/PDEModelingAndAnalysis.html), [DifferentialOperators](https://reference.wolfram.com/language/guide/DifferentialOperators.html)
- Integral and discrete transforms: [IntegralTransforms](https://reference.wolfram.com/language/guide/IntegralTransforms.html), [SummationTransforms](https://reference.wolfram.com/language/guide/SummationTransforms.html), [FourierAnalysis](https://reference.wolfram.com/language/guide/FourierAnalysis.html), [Wavelets](https://reference.wolfram.com/language/guide/Wavelets.html)
- Equation solving: [EquationSolving](https://reference.wolfram.com/language/guide/EquationSolving.html), [PolynomialEquations](https://reference.wolfram.com/language/guide/PolynomialEquations.html), [Inequalities](https://reference.wolfram.com/language/guide/Inequalities.html), [DiophantineEquations](https://reference.wolfram.com/language/guide/DiophantineEquations.html), [ManipulatingEquations](https://reference.wolfram.com/language/guide/ManipulatingEquations.html)
- Optimization: [Optimization](https://reference.wolfram.com/language/guide/Optimization.html), [ConvexOptimization](https://reference.wolfram.com/language/guide/ConvexOptimization.html), [MatrixBasedMinimization](https://reference.wolfram.com/language/guide/MatrixBasedMinimization.html)
- Linear algebra and tensors: [MatricesAndLinearAlgebra](https://reference.wolfram.com/language/guide/MatricesAndLinearAlgebra.html), [MatrixOperations](https://reference.wolfram.com/language/guide/MatrixOperations.html), [MatrixDecompositions](https://reference.wolfram.com/language/guide/MatrixDecompositions.html), [MatrixPredicates](https://reference.wolfram.com/language/guide/MatrixPredicates.html), [ConstructingMatrices](https://reference.wolfram.com/language/guide/ConstructingMatrices.html), [StructuredArrays](https://reference.wolfram.com/language/guide/StructuredArrays.html), [SparseArrays](https://reference.wolfram.com/language/guide/SparseArrays.html), [LinearSystems](https://reference.wolfram.com/language/guide/LinearSystems.html), [Tensors](https://reference.wolfram.com/language/guide/Tensors.html), [SymbolicArrays](https://reference.wolfram.com/language/guide/SymbolicArrays.html)
- Algebra: [FormulaManipulation](https://reference.wolfram.com/language/guide/FormulaManipulation.html), [PolynomialAlgebra](https://reference.wolfram.com/language/guide/PolynomialAlgebra.html), [PolynomialFactoring](https://reference.wolfram.com/language/guide/PolynomialFactoring.html), [PolynomialDivision](https://reference.wolfram.com/language/guide/PolynomialDivision.html), [PolynomialSystems](https://reference.wolfram.com/language/guide/PolynomialSystems.html), [RationalFunctions](https://reference.wolfram.com/language/guide/RationalFunctions.html), [AlgebraicNumbers](https://reference.wolfram.com/language/guide/AlgebraicNumbers.html), [FiniteFields](https://reference.wolfram.com/language/guide/FiniteFields.html), [AssumptionsAndDomains](https://reference.wolfram.com/language/guide/AssumptionsAndDomains.html)
- Number theory: [NumberTheory](https://reference.wolfram.com/language/guide/NumberTheory.html), [NumberTheoreticFunctions](https://reference.wolfram.com/language/guide/NumberTheoreticFunctions.html), [PrimeNumbers](https://reference.wolfram.com/language/guide/PrimeNumbers.html), [MultiplicativeNumberTheory](https://reference.wolfram.com/language/guide/MultiplicativeNumberTheory.html), [AdditiveNumberTheory](https://reference.wolfram.com/language/guide/AdditiveNumberTheory.html), [AnalyticNumberTheory](https://reference.wolfram.com/language/guide/AnalyticNumberTheory.html), [AlgebraicNumberTheory](https://reference.wolfram.com/language/guide/AlgebraicNumberTheory.html), [ContinuedFractionsAndRationalApproximations](https://reference.wolfram.com/language/guide/ContinuedFractionsAndRationalApproximations.html), [RepresentationOfNumbers](https://reference.wolfram.com/language/guide/RepresentationOfNumbers.html), [CryptographicNumberTheory](https://reference.wolfram.com/language/guide/CryptographicNumberTheory.html)
- Special functions: [SpecialFunctions](https://reference.wolfram.com/language/guide/SpecialFunctions.html), [MathematicalFunctions](https://reference.wolfram.com/language/guide/MathematicalFunctions.html), [ElementaryFunctions](https://reference.wolfram.com/language/guide/ElementaryFunctions.html), [ComplexNumbers](https://reference.wolfram.com/language/guide/ComplexNumbers.html), [InverseFunctions](https://reference.wolfram.com/language/guide/InverseFunctions.html), [GammaFunctionsAndRelatedFunctions](https://reference.wolfram.com/language/guide/GammaFunctionsAndRelatedFunctions.html), [ErrorAndExponentialIntegralFunctions](https://reference.wolfram.com/language/guide/ErrorAndExponentialIntegralFunctions.html), [BesselRelatedFunctions](https://reference.wolfram.com/language/guide/BesselRelatedFunctions.html), [EllipticIntegrals](https://reference.wolfram.com/language/guide/EllipticIntegrals.html), [EllipticFunctions](https://reference.wolfram.com/language/guide/EllipticFunctions.html), [HypergeometricFunctions](https://reference.wolfram.com/language/guide/HypergeometricFunctions.html), [ZetaFunctionsAndPolylogarithms](https://reference.wolfram.com/language/guide/ZetaFunctionsAndPolylogarithms.html), [MathieuAndRelatedFunctions](https://reference.wolfram.com/language/guide/MathieuAndRelatedFunctions.html), [SpheroidalAndRelatedFunctions](https://reference.wolfram.com/language/guide/SpheroidalAndRelatedFunctions.html), [HeunAndRelatedFunctions](https://reference.wolfram.com/language/guide/HeunAndRelatedFunctions.html), [QFunctions](https://reference.wolfram.com/language/guide/QFunctions.html)
- Discrete mathematics: [DiscreteMathematics](https://reference.wolfram.com/language/guide/DiscreteMathematics.html), [CombinatorialFunctions](https://reference.wolfram.com/language/guide/CombinatorialFunctions.html), [Permutations](https://reference.wolfram.com/language/guide/Permutations.html), [GroupTheory](https://reference.wolfram.com/language/guide/GroupTheory.html), [IntegerSequences](https://reference.wolfram.com/language/guide/IntegerSequences.html), [ComputationalSystemsAndDiscovery](https://reference.wolfram.com/language/guide/ComputationalSystemsAndDiscovery.html), [IteratedMapsAndFractals](https://reference.wolfram.com/language/guide/IteratedMapsAndFractals.html)
- Graphs: [GraphsAndNetworks](https://reference.wolfram.com/language/guide/GraphsAndNetworks.html), [GraphConstructionAndRepresentation](https://reference.wolfram.com/language/guide/GraphConstructionAndRepresentation.html), [GraphPropertiesAndMeasurements](https://reference.wolfram.com/language/guide/GraphPropertiesAndMeasurements.html), [GraphPredicates](https://reference.wolfram.com/language/guide/GraphPredicates.html), [ComputationOnGraphs](https://reference.wolfram.com/language/guide/ComputationOnGraphs.html), [SocialNetworks](https://reference.wolfram.com/language/guide/SocialNetworks.html), [GraphVisualization](https://reference.wolfram.com/language/guide/GraphVisualization.html)
- Geometry: [PlaneGeometry](https://reference.wolfram.com/language/guide/PlaneGeometry.html), [SolidGeometry](https://reference.wolfram.com/language/guide/SolidGeometry.html), [GeometricComputation](https://reference.wolfram.com/language/guide/GeometricComputation.html), [GeometricTransforms](https://reference.wolfram.com/language/guide/GeometricTransforms.html), [ComputationalGeometry](https://reference.wolfram.com/language/guide/ComputationalGeometry.html), [GeometricPropertiesAndMeasures](https://reference.wolfram.com/language/guide/GeometricPropertiesAndMeasures.html), [GeometricSolvers](https://reference.wolfram.com/language/guide/GeometricSolvers.html), [MeshRegions](https://reference.wolfram.com/language/guide/MeshRegions.html), [DerivedRegions](https://reference.wolfram.com/language/guide/DerivedRegions.html), [Polygons](https://reference.wolfram.com/language/guide/Polygons.html), [Polyhedra](https://reference.wolfram.com/language/guide/Polyhedra.html), [SyntheticGeometry](https://reference.wolfram.com/language/guide/SyntheticGeometry.html)
- Probability and statistics: [ProbabilityAndStatistics](https://reference.wolfram.com/language/guide/ProbabilityAndStatistics.html), [DescriptiveStatistics](https://reference.wolfram.com/language/guide/DescriptiveStatistics.html), [HypothesisTests](https://reference.wolfram.com/language/guide/HypothesisTests.html), [ParametricStatisticalDistributions](https://reference.wolfram.com/language/guide/ParametricStatisticalDistributions.html), [MatrixDistributions](https://reference.wolfram.com/language/guide/MatrixDistributions.html), [RandomProcesses](https://reference.wolfram.com/language/guide/RandomProcesses.html), [TimeSeriesProcesses](https://reference.wolfram.com/language/guide/TimeSeriesProcesses.html), [SurvivalAnalysis](https://reference.wolfram.com/language/guide/SurvivalAnalysis.html), [Reliability](https://reference.wolfram.com/language/guide/Reliability.html), [SpatialPointProcesses](https://reference.wolfram.com/language/guide/SpatialPointProcesses.html), [StatisticalModelAnalysis](https://reference.wolfram.com/language/guide/StatisticalModelAnalysis.html), [RandomNumberGeneration](https://reference.wolfram.com/language/guide/RandomNumberGeneration.html), [RandomVariables](https://reference.wolfram.com/language/guide/RandomVariables.html), [DistanceAndSimilarityMeasures](https://reference.wolfram.com/language/guide/DistanceAndSimilarityMeasures.html)
- Signal processing: [SignalProcessing](https://reference.wolfram.com/language/guide/SignalProcessing.html), [SignalFilteringAndFilterDesign](https://reference.wolfram.com/language/guide/SignalFilteringAndFilterDesign.html), [SignalAnalysis](https://reference.wolfram.com/language/guide/SignalAnalysis.html), [SignalTransforms](https://reference.wolfram.com/language/guide/SignalTransforms.html)
- Control: [ControlSystems](https://reference.wolfram.com/language/guide/ControlSystems.html), [DesignUsingStateSpaceModels](https://reference.wolfram.com/language/guide/DesignUsingStateSpaceModels.html), [AnalysisOfStateSpaceModels](https://reference.wolfram.com/language/guide/AnalysisOfStateSpaceModels.html), [ClassicalAnalysisAndDesign](https://reference.wolfram.com/language/guide/ClassicalAnalysisAndDesign.html), [NonlinearControlSystems](https://reference.wolfram.com/language/guide/NonlinearControlSystems.html), [DelayControlSystems](https://reference.wolfram.com/language/guide/DelayControlSystems.html), [DescriptorControlSystems](https://reference.wolfram.com/language/guide/DescriptorControlSystems.html)
- Logic: [LogicAndBooleanAlgebra](https://reference.wolfram.com/language/guide/LogicAndBooleanAlgebra.html), [BooleanComputation](https://reference.wolfram.com/language/guide/BooleanComputation.html), [TheoremProving](https://reference.wolfram.com/language/guide/TheoremProving.html)
- Finance: [Finance](https://reference.wolfram.com/language/guide/Finance.html), [FinancialAndEconomicData](https://reference.wolfram.com/language/guide/FinancialAndEconomicData.html)
- Units: [Units](https://reference.wolfram.com/language/guide/Units.html)
- Visualization: [FunctionVisualization](https://reference.wolfram.com/language/guide/FunctionVisualization.html), [DataVisualization](https://reference.wolfram.com/language/guide/DataVisualization.html), [StatisticalVisualization](https://reference.wolfram.com/language/guide/StatisticalVisualization.html), [VectorVisualization](https://reference.wolfram.com/language/guide/VectorVisualization.html), [ComplexVisualization](https://reference.wolfram.com/language/guide/ComplexVisualization.html), [ChartingAndInformationVisualization](https://reference.wolfram.com/language/guide/ChartingAndInformationVisualization.html)
