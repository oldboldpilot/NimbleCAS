# NimbleCAS — C++23 high-performance Computer Algebra System.
# @author Olumuyiwa Oluwasanmi
#
# Build (on the clang-23 server): scripts/build.sh
# See docs/QUICKSTART.md.

cmake_minimum_required(VERSION 3.30)
project(NimbleCAS LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(WIN32)
  option(NIMBLECAS_SHARED_PLUGINS "Build NimbleCAS modules as dynamically linked DI plugin shared libraries" OFF)
else()
  option(NIMBLECAS_SHARED_PLUGINS "Build NimbleCAS modules as dynamically linked DI plugin shared libraries" ON)
endif()
if(NIMBLECAS_SHARED_PLUGINS)
  set(NIMBLECAS_MODULE_LINK_TYPE SHARED)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
  # A library that is linked again does not link its users again: they load the new one.
  set(CMAKE_LINK_DEPENDS_NO_SHARED ON)
  set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
  if(APPLE)
    set(CMAKE_BUILD_RPATH "@loader_path")
  elseif(UNIX)
    set(CMAKE_BUILD_RPATH "\$ORIGIN")
  endif()
else()
  set(NIMBLECAS_MODULE_LINK_TYPE STATIC)
endif()

# An interface unit that changes without meaning something else (a comment, a line break) keeps its
# BMI, and what imports it is not compiled again; see cmake/keep_bmi.py.
find_package(Python3 COMPONENTS Interpreter QUIET)
option(NIMBLECAS_KEEP_BMI "Keep the BMI of an interface that means the same" ON)
if(NIMBLECAS_KEEP_BMI AND Python3_Interpreter_FOUND AND NOT CMAKE_CXX_COMPILER_LAUNCHER)
  set(CMAKE_CXX_COMPILER_LAUNCHER "${Python3_EXECUTABLE}" -S -E "${CMAKE_SOURCE_DIR}/cmake/keep_bmi.py")
endif()

# Emit compile_commands.json for clang-tidy / editor tooling (Code Policy Rule 34).
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
# Sweep stale .pcm/.modmap when the compiler changes in place (an apt or overlay upgrade keeps
# the path, so CMake and Ninja see nothing). Included from the fastjson submodule rather than
# copied: the guard is kept byte-identical across this ecosystem, and including the one copy
# makes that true by construction. It runs once per configure and must precede every target.
include(${CMAKE_SOURCE_DIR}/external/fastestjsoninthewest/cmake/ToolchainBMIGuard.cmake)
include(LibcxxLocate)    # ask clang++ where ITS libc++ is (feeds the two below)
include(CanonicalFlags)   # global canonical compile/link flags (Rule 50)
include(StdModule)        # std_module target providing `import std` (Rules 12/41)
include(NimblecasPlugin)  # loosely-coupled DI ports & SHARED plugin helpers

# ---- nimblecas.core : basic types, CowPtr, Result/std::expected error handling ----
add_library(nimblecas_core ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_core PUBLIC
  FILE_SET CXX_MODULES FILES src/core/core.cppm)
target_sources(nimblecas_core PRIVATE src/core/core.cpp)
target_link_libraries(nimblecas_core PUBLIC std_module)

# ---- nimblecas.railway : steps that stop at the first error, arithmetic on Result<T> ----
add_library(nimblecas_railway ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_railway PUBLIC
  FILE_SET CXX_MODULES FILES src/railway/railway.cppm)
target_link_libraries(nimblecas_railway PUBLIC nimblecas_core std_module)

# ---- nimblecas.plugin : DI container & dynamic shared-library plugin loader ----
# Shared in every build: a program and the plugins that it loads must see the same announcements.
add_library(nimblecas_plugin SHARED)
set_target_properties(nimblecas_plugin PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
target_sources(nimblecas_plugin PUBLIC
  FILE_SET CXX_MODULES FILES src/plugin/plugin.cppm)
target_sources(nimblecas_plugin PRIVATE src/plugin/plugin.cpp)
target_link_libraries(nimblecas_plugin PUBLIC nimblecas_core std_module)
if(NOT WIN32 AND NOT NIMBLECAS_SHARED_PLUGINS)
  # A program and the plugins that it loads each carry the port interfaces then, and libc++ tells
  # two types apart by the address of their type_info: a plugin is cast to its port only when it
  # uses the program's copy, so the program has to export its symbols.
  target_link_options(nimblecas_plugin INTERFACE
    "$<$<STREQUAL:$<TARGET_PROPERTY:TYPE>,EXECUTABLE>:-rdynamic>")
endif()
if(UNIX AND NOT APPLE)
  target_link_libraries(nimblecas_plugin PUBLIC ${CMAKE_DL_LIBS})
endif()
# service() names a plugin library without a folder; the loader finds it through the run path of this one.
if(APPLE)
  set_target_properties(nimblecas_plugin PROPERTIES BUILD_RPATH "@loader_path;@loader_path/plugins"
    INSTALL_RPATH "@loader_path;@loader_path/plugins")
elseif(UNIX)
  set_target_properties(nimblecas_plugin PROPERTIES BUILD_RPATH "$ORIGIN;$ORIGIN/plugins"
    INSTALL_RPATH "$ORIGIN;$ORIGIN/plugins")
endif()

# ---- Thin DI port interfaces (must only import leaf/core/plugin modules) ----
nimblecas_add_port(nimblecas_port_special
  SOURCES src/ports/port_special.cppm)
nimblecas_add_port(nimblecas_port_sde
  SOURCES src/ports/port_sde.cppm)
nimblecas_add_port(nimblecas_port_distributed
  SOURCES src/ports/port_distributed.cppm)
nimblecas_add_port(nimblecas_port_dsp
  SOURCES src/ports/port_dsp.cppm)
nimblecas_add_port(nimblecas_port_kalman
  SOURCES src/ports/port_kalman.cppm)
nimblecas_add_port(nimblecas_port_mvpoly
  SOURCES src/ports/port_mvpoly.cppm)
nimblecas_add_port(nimblecas_port_sched
  SOURCES src/ports/port_sched.cppm)
nimblecas_add_port(nimblecas_port_linear_solver
  SOURCES src/ports/port_linear_solver.cppm)

# ---- fastjson : vendored fastestjsoninthewest C++23 JSON parser (Code Policy Rule 37) ----
# Submodule at external/fastestjsoninthewest. Only the core `import fastjson` module is
# wired in; the OpenMP-accelerated fastjson_parallel variant is intentionally excluded
# (the canonical flags are TBB-only and drop -fopenmp, Rule 50/103). Inherits the global
# canonical flags via add_compile_options so its BMI is config-compatible with the rest.
add_library(nimblecas_fastjson ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fastjson PUBLIC
  FILE_SET CXX_MODULES FILES external/fastestjsoninthewest/modules/fastjson.cppm)
target_link_libraries(nimblecas_fastjson PUBLIC std_module)

# ---- nimblecas.parallel : fork-join runtime & tree combinators (TBB / standard library) ----
add_library(nimblecas_parallel ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_parallel PUBLIC
  FILE_SET CXX_MODULES FILES src/parallel/parallel.cppm)
target_sources(nimblecas_parallel PRIVATE src/parallel/parallel.cpp)
target_link_libraries(nimblecas_parallel PUBLIC std_module)
if(NOT WIN32)
  # Intel oneTBB backend on Linux/macOS (Windows uses the standard library).
  # Linked when present; if absent the module compiles to its serial fallback.
  find_library(NIMBLECAS_TBB_LIB NAMES tbb)
  if(NIMBLECAS_TBB_LIB)
    target_link_libraries(nimblecas_parallel PUBLIC "${NIMBLECAS_TBB_LIB}")
  else()
    message(WARNING "oneTBB not found; nimblecas.parallel will use the serial fallback.")
  endif()
endif()

# ---- nimblecas.symbolic : expression trees, FreeOf, Substitute (Cohen) ----
add_library(nimblecas_symbolic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_symbolic PUBLIC
  FILE_SET CXX_MODULES FILES src/symbolic/symbolic.cppm)
target_sources(nimblecas_symbolic PRIVATE src/symbolic/symbolic.cpp)
target_link_libraries(nimblecas_symbolic PUBLIC nimblecas_parallel nimblecas_core std_module)
# ---- nimblecas.cache : concurrent hash-consing / memoization ----
add_library(nimblecas_cache ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cache PUBLIC
  FILE_SET CXX_MODULES FILES src/cache/cache.cppm)
target_sources(nimblecas_cache PRIVATE src/cache/cache.cpp)
target_link_libraries(nimblecas_cache PUBLIC nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.simplify : Cohen automatic simplification ----
add_library(nimblecas_simplify ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_simplify PUBLIC
  FILE_SET CXX_MODULES FILES src/simplify/simplify.cppm)
target_sources(nimblecas_simplify PRIVATE src/simplify/simplify.cpp)
target_link_libraries(nimblecas_simplify
  PUBLIC nimblecas_symbolic nimblecas_parallel nimblecas_cache nimblecas_core std_module)

# ---- nimblecas.simd : multi-register SIMD engine with dynamic dispatch ----
add_library(nimblecas_simd ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_simd PUBLIC
  FILE_SET CXX_MODULES FILES src/simd/simd.cppm)
target_sources(nimblecas_simd PRIVATE src/simd/simd.cpp)
target_link_libraries(nimblecas_simd PUBLIC std_module)

# ---- nimblecas.polynomial : dense univariate polynomial arithmetic (SIMD eval) ----
add_library(nimblecas_polynomial ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_polynomial PUBLIC
  FILE_SET CXX_MODULES FILES src/polynomial/polynomial.cppm)
target_sources(nimblecas_polynomial PRIVATE src/polynomial/polynomial.cpp)
target_link_libraries(nimblecas_polynomial PUBLIC nimblecas_simd nimblecas_parallel nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.polyexpr : Expr <-> Polynomial bridge ----
add_library(nimblecas_polyexpr ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_polyexpr PUBLIC
  FILE_SET CXX_MODULES FILES src/polyexpr/polyexpr.cppm)
target_sources(nimblecas_polyexpr PRIVATE src/polyexpr/polyexpr.cpp)
target_link_libraries(nimblecas_polyexpr
  PUBLIC nimblecas_polynomial nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.ratpoly : polynomials over the rationals Q[x] (division, gcd) ----
add_library(nimblecas_ratpoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ratpoly PUBLIC
  FILE_SET CXX_MODULES FILES src/ratpoly/ratpoly.cppm
  src/ratpoly/rational.cppm)
target_sources(nimblecas_ratpoly PRIVATE src/ratpoly/rational.cpp)
target_sources(nimblecas_ratpoly PRIVATE src/ratpoly/ratpoly.cpp)
target_link_libraries(nimblecas_ratpoly
  PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.wavelets : wavelet transforms (Haar exact over Q; db/sym/coif/bior numerical) ----
add_library(nimblecas_wavelets ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wavelets PUBLIC
  FILE_SET CXX_MODULES FILES src/wavelets/filters.cppm src/wavelets/wavelets.cppm)
target_sources(nimblecas_wavelets PRIVATE src/wavelets/filters.cpp src/wavelets/wavelets.cpp)
target_link_libraries(nimblecas_wavelets
  PUBLIC nimblecas_ratpoly nimblecas_polynomial nimblecas_parallel nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.matrix : dense exact-rational matrices (§7.2) ----
add_library(nimblecas_matrix ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matrix PUBLIC
  FILE_SET CXX_MODULES FILES src/matrix/matrix.cppm)
target_sources(nimblecas_matrix PRIVATE src/matrix/matrix.cpp)
target_link_libraries(nimblecas_matrix
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.krylov : Krylov subspace methods (exact CG/Arnoldi/Lanczos over Q + numerical GMRES/etc.) ----
add_library(nimblecas_krylov ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_krylov PUBLIC
  FILE_SET CXX_MODULES FILES src/krylov/krylov.cppm
  src/krylov/iteration.cppm)
target_sources(nimblecas_krylov PRIVATE src/krylov/krylov.cpp)
target_link_libraries(nimblecas_krylov
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.dense_matrix : the dense matrix of doubles or complex doubles ----
add_library(nimblecas_dense_matrix ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dense_matrix PUBLIC
  FILE_SET CXX_MODULES FILES src/dense_matrix/dense_matrix.cppm)
target_link_libraries(nimblecas_dense_matrix PUBLIC nimblecas_core std_module)
add_executable(dense_matrix_tests tests/dense_matrix_tests.cpp)
target_link_libraries(dense_matrix_tests PRIVATE nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME dense_matrix_tests COMMAND dense_matrix_tests)

# ---- nimblecas.eigensolve : eigenvalues, singular values and pseudospectra in double precision ----
add_library(nimblecas_eigensolve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_eigensolve PUBLIC
  FILE_SET CXX_MODULES FILES src/eigensolve/eigensolve.cppm)
target_sources(nimblecas_eigensolve PRIVATE
  src/eigensolve/dense.cpp src/eigensolve/iterative.cpp src/eigensolve/nonlinear.cpp)
target_link_libraries(nimblecas_eigensolve PUBLIC nimblecas_dense_matrix nimblecas_core std_module)

# ---- nimblecas.collocation : collocation, coefficient and element spectral methods ----
add_library(nimblecas_collocation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_collocation PUBLIC
  FILE_SET CXX_MODULES FILES src/collocation/collocation.cppm)
target_sources(nimblecas_collocation PRIVATE
  src/collocation/collocation.cpp src/collocation/bases.cpp)
target_link_libraries(nimblecas_collocation
  PUBLIC nimblecas_dense_matrix nimblecas_quadrature nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_eigensolve nimblecas_spectral nimblecas_fft)

# ---- nimblecas.stats : descriptive statistics & covariance matrix (§7.7) ----
add_library(nimblecas_stats ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_stats PUBLIC
  FILE_SET CXX_MODULES FILES src/stats/stats.cppm)
target_sources(nimblecas_stats PRIVATE src/stats/stats.cpp)
target_link_libraries(nimblecas_stats
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.stochastic : stochastic-process analysis (Markov/WSS/ARMA/PSD) ----
add_library(nimblecas_stochastic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_stochastic PUBLIC
  FILE_SET CXX_MODULES FILES src/stochastic/stochastic.cppm)
target_sources(nimblecas_stochastic PRIVATE src/stochastic/stochastic.cpp)
target_link_libraries(nimblecas_stochastic
  PUBLIC nimblecas_stats nimblecas_matrix nimblecas_roots nimblecas_ratpoly
         nimblecas_polynomial nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools nimblecas_semigroup)

# ---- nimblecas.hmm : discrete hidden Markov models, exact over Q ----
add_library(nimblecas_hmm ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hmm PUBLIC
  FILE_SET CXX_MODULES FILES src/hmm/hmm.cppm)
target_sources(nimblecas_hmm PRIVATE src/hmm/hmm.cpp)
target_link_libraries(nimblecas_hmm
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.combinatorics : factorial/binomial/Bernoulli/Stirling (§7.18) ----
add_library(nimblecas_combinatorics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_combinatorics PUBLIC
  FILE_SET CXX_MODULES FILES src/combinatorics/combinatorics.cppm)
target_sources(nimblecas_combinatorics PRIVATE src/combinatorics/combinatorics.cpp)
target_link_libraries(nimblecas_combinatorics
  PUBLIC nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.orthopoly : classical orthogonal polynomials (§7.16) ----
add_library(nimblecas_orthopoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_orthopoly PUBLIC
  FILE_SET CXX_MODULES FILES src/orthopoly/orthopoly.cppm)
target_sources(nimblecas_orthopoly PRIVATE src/orthopoly/orthopoly.cpp)
target_link_libraries(nimblecas_orthopoly
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.spectral : spectral methods (Galerkin/collocation/Fourier/SEM/DG) ----
add_library(nimblecas_spectral ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_spectral PUBLIC
  FILE_SET CXX_MODULES FILES src/spectral/spectral.cppm)
target_sources(nimblecas_spectral PRIVATE src/spectral/spectral.cpp)
target_link_libraries(nimblecas_spectral
  PUBLIC nimblecas_orthopoly nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
         nimblecas_railway nimblecas_core std_module)
nimblecas_use_service(nimblecas_spectral nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.fft : fast Fourier transform (numeric radix-2 CT + Bluestein) (§7.3) ----
add_library(nimblecas_fft ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fft PUBLIC
  FILE_SET CXX_MODULES FILES src/fft/fft.cppm)
target_sources(nimblecas_fft PRIVATE src/fft/fft.cpp)
target_link_libraries(nimblecas_fft
  PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.transforms : any-length and n-d DFT, DCT/DST, chirp-z, NTT, FrFT, NUFFT ----
add_library(nimblecas_transforms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_transforms PUBLIC
  FILE_SET CXX_MODULES FILES src/transforms/transforms.cppm)
target_sources(nimblecas_transforms PRIVATE src/transforms/transforms.cpp)
target_link_libraries(nimblecas_transforms
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_fft)

# ---- nimblecas.filters : windows, IIR and FIR design, forms, filtering, multirate ----
add_library(nimblecas_filters ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_filters PUBLIC
  FILE_SET CXX_MODULES FILES src/filters/filters.cppm)
target_sources(nimblecas_filters PRIVATE
  src/filters/design.cpp
  src/filters/forms.cpp
  src/filters/fir.cpp)
target_link_libraries(nimblecas_filters
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_transforms nimblecas_bigint nimblecas_numeigen)

# ---- nimblecas.spectra : spectral estimation, subspace methods, time-frequency, cepstrum ----
add_library(nimblecas_spectra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_spectra PUBLIC
  FILE_SET CXX_MODULES FILES src/spectra/spectra.cppm)
target_sources(nimblecas_spectra PRIVATE
  src/spectra/estimate.cpp
  src/spectra/time_frequency.cpp)
target_link_libraries(nimblecas_spectra
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_timeseries nimblecas_transforms nimblecas_filters nimblecas_numeigen)

# ---- nimblecas.adaptive : adaptive filters, Wiener, smoothing, detection, modulation ----
add_library(nimblecas_adaptive ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_adaptive PUBLIC
  FILE_SET CXX_MODULES FILES src/adaptive/adaptive.cppm)
target_sources(nimblecas_adaptive PRIVATE
  src/adaptive/filtering.cpp
  src/adaptive/communication.cpp)
target_link_libraries(nimblecas_adaptive
  PUBLIC nimblecas_kalman nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_transforms nimblecas_special)

# ---- nimblecas.wavelet_design : exact wavelet derivations, lifting, denoising, best basis ----
add_library(nimblecas_wavelet_design ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wavelet_design PUBLIC
  FILE_SET CXX_MODULES FILES src/wavelet_design/wavelet_design.cppm)
target_sources(nimblecas_wavelet_design PRIVATE
  src/wavelet_design/derive.cpp
  src/wavelet_design/process.cpp)
target_link_libraries(nimblecas_wavelet_design
  PUBLIC nimblecas_wavelets nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_numeigen)

# ---- nimblecas.interval_wavelets : orthogonal wavelets with edge filters on an interval ----
add_library(nimblecas_interval_wavelets ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_interval_wavelets PUBLIC
  FILE_SET CXX_MODULES FILES src/interval_wavelets/interval_wavelets.cppm)
target_sources(nimblecas_interval_wavelets PRIVATE src/interval_wavelets/interval_wavelets.cpp)
target_link_libraries(nimblecas_interval_wavelets
  PUBLIC nimblecas_wavelet_design nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_wavelets nimblecas_wide_dense nimblecas_widefloat nimblecas_railway)

# ---- nimblecas.dual_tree : dual-tree complex wavelets, Hilbert pairs of wavelet bases ----
add_library(nimblecas_dual_tree ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dual_tree PUBLIC
  FILE_SET CXX_MODULES FILES src/dual_tree/dual_tree.cppm)
target_sources(nimblecas_dual_tree PRIVATE
  src/dual_tree/dual_tree.cpp)
target_link_libraries(nimblecas_dual_tree
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_wavelets nimblecas_wide_dense nimblecas_widefloat nimblecas_railway)
add_executable(dual_tree_tests tests/dual_tree_tests.cpp)
target_link_libraries(dual_tree_tests
  PRIVATE nimblecas_dual_tree nimblecas_wavelets nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME dual_tree_tests COMMAND dual_tree_tests)

# ---- nimblecas.roots : rational-root finding over Q[x] (§7.21) ----
add_library(nimblecas_roots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_roots PUBLIC
  FILE_SET CXX_MODULES FILES src/roots/roots.cppm
  src/roots/real_roots.cppm)
target_sources(nimblecas_roots PRIVATE src/roots/real_roots.cpp)
target_sources(nimblecas_roots PRIVATE src/roots/roots.cpp)
target_link_libraries(nimblecas_roots
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_ratpoly
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigfactor)

# ---- nimblecas.complex : exact Gaussian-rational complex numbers (§7.1) ----
add_library(nimblecas_complex ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_complex PUBLIC
  FILE_SET CXX_MODULES FILES src/complex/complex.cppm)
target_sources(nimblecas_complex PRIVATE src/complex/complex.cpp)
target_link_libraries(nimblecas_complex
  PUBLIC nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.hypercomplex_products : products of coefficients of doubled and Clifford algebras ----
add_library(nimblecas_hypercomplex_products ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hypercomplex_products PUBLIC
  FILE_SET CXX_MODULES FILES src/hypercomplex_products/hypercomplex_products.cppm)
target_sources(nimblecas_hypercomplex_products PRIVATE src/hypercomplex_products/hypercomplex_products.cpp)
target_link_libraries(nimblecas_hypercomplex_products
  PUBLIC nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint)

# ---- nimblecas.quaternion : quaternions, rotations, octonions ----
add_library(nimblecas_quaternion ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quaternion PUBLIC
  FILE_SET CXX_MODULES FILES src/quaternion/quaternion.cppm)
target_sources(nimblecas_quaternion PRIVATE src/quaternion/quaternion.cpp)
target_link_libraries(nimblecas_quaternion
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products)

# ---- nimblecas.hypercomplex : dual, split-complex, multicomplex, Clifford ----
add_library(nimblecas_hypercomplex ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hypercomplex PUBLIC
  FILE_SET CXX_MODULES FILES src/hypercomplex/hypercomplex.cppm
  src/hypercomplex/signature.cppm)
target_sources(nimblecas_hypercomplex PRIVATE src/hypercomplex/hypercomplex.cpp)
target_link_libraries(nimblecas_hypercomplex
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products)

# ---- nimblecas.cayley_dickson : algebras of dimension 2^n by doubling ----
add_library(nimblecas_cayley_dickson ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cayley_dickson PUBLIC
  FILE_SET CXX_MODULES FILES src/cayley_dickson/cayley_dickson.cppm
  src/cayley_dickson/symbolic.cppm
  src/cayley_dickson/quaternion.cppm)
target_sources(nimblecas_cayley_dickson PRIVATE src/cayley_dickson/quaternion.cpp)
target_sources(nimblecas_cayley_dickson PRIVATE src/cayley_dickson/cayley_dickson.cpp)
target_link_libraries(nimblecas_cayley_dickson
  PUBLIC nimblecas_bigrational nimblecas_quaternion nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products nimblecas_bigint nimblecas_bigmatrix nimblecas_dense_solvers nimblecas_expand nimblecas_statbase)

# ---- nimblecas.cayley_dickson_laws : laws, zero divisors and derivations of these algebras ----
add_library(nimblecas_cayley_dickson_laws ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cayley_dickson_laws PUBLIC
  FILE_SET CXX_MODULES FILES src/cayley_dickson_laws/cayley_dickson_laws.cppm)
target_sources(nimblecas_cayley_dickson_laws PRIVATE src/cayley_dickson_laws/cayley_dickson_laws.cpp)
target_link_libraries(nimblecas_cayley_dickson_laws
  PUBLIC nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_integers nimblecas_padic nimblecas_rational_null_space)

# ---- nimblecas.octonion_symmetry : Fano plane, tables and automorphisms of the octonions ----
add_library(nimblecas_octonion_symmetry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_octonion_symmetry PUBLIC
  FILE_SET CXX_MODULES FILES src/octonion_symmetry/octonion_symmetry.cppm)
target_sources(nimblecas_octonion_symmetry PRIVATE src/octonion_symmetry/octonion_symmetry.cpp)
target_link_libraries(nimblecas_octonion_symmetry
  PUBLIC nimblecas_cayley_dickson_laws nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.hypercomplex_integers : integers of quaternions and octonions, products of sums of squares ----
add_library(nimblecas_hypercomplex_integers ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hypercomplex_integers PUBLIC
  FILE_SET CXX_MODULES FILES src/hypercomplex_integers/hypercomplex_integers.cppm)
target_sources(nimblecas_hypercomplex_integers PRIVATE src/hypercomplex_integers/hypercomplex_integers.cpp)
target_link_libraries(nimblecas_hypercomplex_integers
  PUBLIC nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_diophantine nimblecas_integers)

# ---- nimblecas.clifford_algebra : Clifford algebras of any quadratic form, exact, double and symbolic ----
add_library(nimblecas_clifford_algebra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_clifford_algebra PUBLIC
  FILE_SET CXX_MODULES FILES src/clifford_algebra/clifford_algebra.cppm
  src/clifford_algebra/symbolic.cppm
  src/clifford_algebra/multivector.cppm)
target_sources(nimblecas_clifford_algebra PRIVATE src/clifford_algebra/multivector.cpp)
target_sources(nimblecas_clifford_algebra PRIVATE src/clifford_algebra/clifford_algebra.cpp)
target_link_libraries(nimblecas_clifford_algebra
  PUBLIC nimblecas_hypercomplex nimblecas_bigrational nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products nimblecas_bigint nimblecas_bigmatrix nimblecas_dense_solvers nimblecas_expand nimblecas_normal_forms nimblecas_statbase)

# ---- nimblecas.clifford_structure : Clifford algebras as matrix algebras over R, C and H, spinor modules ----
add_library(nimblecas_clifford_structure ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_clifford_structure PUBLIC
  FILE_SET CXX_MODULES FILES src/clifford_structure/clifford_structure.cppm)
target_sources(nimblecas_clifford_structure PRIVATE src/clifford_structure/clifford_structure.cpp)
target_link_libraries(nimblecas_clifford_structure
  PUBLIC nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_quaternion nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products)

# ---- nimblecas.gamma_matrices : gamma matrices, spinors, traces and Fierz identities in any dimension ----
add_library(nimblecas_gamma_matrices ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_gamma_matrices PUBLIC
  FILE_SET CXX_MODULES FILES src/gamma_matrices/gamma_matrices.cppm)
target_sources(nimblecas_gamma_matrices PRIVATE src/gamma_matrices/gamma_matrices.cpp)
target_link_libraries(nimblecas_gamma_matrices
  PUBLIC nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_cmatrix nimblecas_complex nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_hypercomplex_products nimblecas_bigint nimblecas_ratpoly nimblecas_symbolic)

# ---- nimblecas.clifford_blades : blades as subspaces: factors, join, meet, projection ----
add_library(nimblecas_clifford_blades ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_clifford_blades PUBLIC
  FILE_SET CXX_MODULES FILES src/clifford_blades/clifford_blades.cppm)
target_sources(nimblecas_clifford_blades PRIVATE src/clifford_blades/clifford_blades.cpp)
target_link_libraries(nimblecas_clifford_blades
  PUBLIC nimblecas_clifford_algebra nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_normal_forms nimblecas_rational_null_space)

# ---- nimblecas.clifford_versors : versors, rotors and motors: matrices, exponentials, logarithms, interpolation ----
add_library(nimblecas_clifford_versors ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_clifford_versors PUBLIC
  FILE_SET CXX_MODULES FILES src/clifford_versors/clifford_versors.cppm)
target_sources(nimblecas_clifford_versors PRIVATE src/clifford_versors/versors.cpp src/clifford_versors/motions.cpp)
target_link_libraries(nimblecas_clifford_versors
  PUBLIC nimblecas_clifford_algebra nimblecas_quaternion nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_normal_forms nimblecas_numeigen nimblecas_statbase)

# ---- nimblecas.projective_algebra : projective geometric algebra of space: planes, lines, points, motors ----
add_library(nimblecas_projective_algebra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_projective_algebra PUBLIC
  FILE_SET CXX_MODULES FILES src/projective_algebra/projective_algebra.cppm)
target_sources(nimblecas_projective_algebra PRIVATE src/projective_algebra/projective_algebra.cpp)
target_link_libraries(nimblecas_projective_algebra
  PUBLIC nimblecas_clifford_algebra nimblecas_quaternion nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_clifford_versors)

# ---- nimblecas.conformal_algebra : conformal geometric algebra of space: spheres, circles, point pairs ----
add_library(nimblecas_conformal_algebra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_conformal_algebra PUBLIC
  FILE_SET CXX_MODULES FILES src/conformal_algebra/conformal_algebra.cppm)
target_sources(nimblecas_conformal_algebra PRIVATE src/conformal_algebra/conformal_algebra.cpp)
target_link_libraries(nimblecas_conformal_algebra
  PUBLIC nimblecas_clifford_algebra nimblecas_quaternion nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_clifford_blades nimblecas_clifford_versors nimblecas_projective_algebra)

# ---- nimblecas.clifford_calculus : vector derivative, monogenic functions, forms with a constant metric, Grassmann variables ----
add_library(nimblecas_clifford_calculus ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_clifford_calculus PUBLIC
  FILE_SET CXX_MODULES FILES src/clifford_calculus/clifford_calculus.cppm)
target_sources(nimblecas_clifford_calculus PRIVATE src/clifford_calculus/clifford_calculus.cpp)
target_link_libraries(nimblecas_clifford_calculus
  PUBLIC nimblecas_clifford_algebra nimblecas_bigrational nimblecas_forms nimblecas_symbolic nimblecas_tensor_algebra nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigmatrix nimblecas_diff nimblecas_integers)

# ---- nimblecas.weyl_algebra : differential operators with polynomial coefficients ----
add_library(nimblecas_weyl_algebra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_weyl_algebra PUBLIC
  FILE_SET CXX_MODULES FILES src/weyl_algebra/weyl_algebra.cppm)
target_sources(nimblecas_weyl_algebra PRIVATE src/weyl_algebra/weyl_algebra.cpp)
target_link_libraries(nimblecas_weyl_algebra
  PUBLIC nimblecas_bigrational nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.eta_quotients : eta quotients as modular forms: level, character, cusps, relations ----
add_library(nimblecas_eta_quotients ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_eta_quotients PUBLIC
  FILE_SET CXX_MODULES FILES src/eta_quotients/eta_quotients.cppm)
target_sources(nimblecas_eta_quotients PRIVATE src/eta_quotients/eta_quotients.cpp)
target_link_libraries(nimblecas_eta_quotients
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_q_products nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_modular_functions)

# ---- nimblecas.q_products : infinite products as power series in q ----
add_library(nimblecas_q_products ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_q_products PUBLIC
  FILE_SET CXX_MODULES FILES src/q_products/q_products.cppm)
target_sources(nimblecas_q_products PRIVATE src/q_products/q_products.cpp)
target_link_libraries(nimblecas_q_products
  PUBLIC nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.multiple_gamma : the Barnes G function, hyperfactorial, double sine, Barnes double zeta and the constant of Glaisher and Kinkelin ----
add_library(nimblecas_multiple_gamma ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_multiple_gamma PUBLIC
  FILE_SET CXX_MODULES FILES src/multiple_gamma/multiple_gamma.cppm)
target_sources(nimblecas_multiple_gamma PRIVATE src/multiple_gamma/multiple_gamma.cpp)
target_link_libraries(nimblecas_multiple_gamma
  PUBLIC  nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.euler_products : Euler products over the primes through zeta and beta values: the prime zeta function and classical constants ----
add_library(nimblecas_euler_products ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_euler_products PUBLIC
  FILE_SET CXX_MODULES FILES src/euler_products/euler_products.cppm)
target_sources(nimblecas_euler_products PRIVATE src/euler_products/euler_products.cpp)
target_link_libraries(nimblecas_euler_products
  PUBLIC  nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.mittag_leffler : Mittag-Leffler expansions: cot, csc, tan, sec, digamma and given principal parts ----
add_library(nimblecas_mittag_leffler ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mittag_leffler PUBLIC
  FILE_SET CXX_MODULES FILES src/mittag_leffler/mittag_leffler.cppm)
target_sources(nimblecas_mittag_leffler PRIVATE src/mittag_leffler/mittag_leffler.cpp)
target_link_libraries(nimblecas_mittag_leffler
  PUBLIC  nimblecas_core std_module)

# ---- nimblecas.blaschke_maps : finite Blaschke products as maps of the disc, and Nevanlinna-Pick interpolation ----
add_library(nimblecas_blaschke_maps ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_blaschke_maps PUBLIC
  FILE_SET CXX_MODULES FILES src/blaschke_maps/blaschke_maps.cppm)
target_sources(nimblecas_blaschke_maps PRIVATE src/blaschke_maps/blaschke_maps.cpp)
target_link_libraries(nimblecas_blaschke_maps
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_certified_roots)

# ---- nimblecas.entire_growth : the order, type, genus and exponent of convergence of an entire function, exactly ----
add_library(nimblecas_entire_growth ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_entire_growth PUBLIC
  FILE_SET CXX_MODULES FILES src/entire_growth/entire_growth.cppm)
target_sources(nimblecas_entire_growth PRIVATE src/entire_growth/entire_growth.cpp)
target_link_libraries(nimblecas_entire_growth
  PUBLIC nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_simplify nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions)

# ---- nimblecas.big_complex : complex numbers of any precision with a bound of their error ----
add_library(nimblecas_big_complex ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_big_complex PUBLIC
  FILE_SET CXX_MODULES FILES src/big_complex/big_complex.cppm)
target_sources(nimblecas_big_complex PRIVATE src/big_complex/big_complex.cpp)
target_link_libraries(nimblecas_big_complex
  PUBLIC nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball nimblecas_core std_module
  PRIVATE nimblecas_railway)

# ---- nimblecas.big_zeta : gamma, polygamma and zeta functions with any number of digits ----
add_library(nimblecas_big_zeta ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_big_zeta PUBLIC
  FILE_SET CXX_MODULES FILES src/big_zeta/big_zeta.cppm)
target_sources(nimblecas_big_zeta PRIVATE src/big_zeta/big_zeta.cpp src/big_zeta/gamma.cpp)
target_link_libraries(nimblecas_big_zeta
  PUBLIC nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_diophantine nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bernoulli_polynomials)

# ---- nimblecas.hadamard_products : Hadamard factorization of entire functions, exactly, and its value ----
add_library(nimblecas_hadamard_products ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hadamard_products PUBLIC
  FILE_SET CXX_MODULES FILES src/hadamard_products/hadamard_products.cppm)
target_sources(nimblecas_hadamard_products PRIVATE src/hadamard_products/hadamard_products.cpp)
target_link_libraries(nimblecas_hadamard_products
  PUBLIC nimblecas_symbolic nimblecas_big_complex nimblecas_entire_growth nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_bigint nimblecas_bigrational nimblecas_bernoulli_polynomials nimblecas_symconst nimblecas_simplify nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions nimblecas_big_ball nimblecas_big_zeta)

# ---- nimblecas.euler_constants : products over all primes with any number of digits ----
add_library(nimblecas_euler_constants ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_euler_constants PUBLIC
  FILE_SET CXX_MODULES FILES src/euler_constants/euler_constants.cppm)
target_sources(nimblecas_euler_constants PRIVATE src/euler_constants/euler_constants.cpp)
target_link_libraries(nimblecas_euler_constants
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_big_ball nimblecas_core std_module
  PRIVATE nimblecas_bernoulli_polynomials nimblecas_big_complex nimblecas_big_zeta)

# ---- nimblecas.schur_interpolation : Nevanlinna-Pick interpolation by the algorithm of Schur, exactly ----
add_library(nimblecas_schur_interpolation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_schur_interpolation PUBLIC
  FILE_SET CXX_MODULES FILES src/schur_interpolation/schur_interpolation.cppm)
target_sources(nimblecas_schur_interpolation PRIVATE src/schur_interpolation/schur_interpolation.cpp)
target_link_libraries(nimblecas_schur_interpolation
  PUBLIC nimblecas_exact_complex nimblecas_core std_module
  PRIVATE nimblecas_bigrational)

# ---- nimblecas.exact_complex : numbers a + b i with rational parts, their polynomials and quotients ----
add_library(nimblecas_exact_complex ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_exact_complex PUBLIC
  FILE_SET CXX_MODULES FILES src/exact_complex/exact_complex.cppm)
target_sources(nimblecas_exact_complex PRIVATE src/exact_complex/exact_complex.cpp)
target_link_libraries(nimblecas_exact_complex
  PUBLIC nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_bigint)

# ---- nimblecas.barnes_functions : multiple zeta, gamma and sine functions of Barnes with any number of digits ----
add_library(nimblecas_barnes_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_barnes_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/barnes_functions/barnes_functions.cppm)
target_sources(nimblecas_barnes_functions PRIVATE src/barnes_functions/barnes_functions.cpp)
target_link_libraries(nimblecas_barnes_functions
  PUBLIC nimblecas_big_ball nimblecas_big_complex nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_bernoulli_polynomials nimblecas_big_zeta)

# ---- nimblecas.polynomial_zeros : all complex zeros of a polynomial with a proof for each, and their sides of the unit circle ----
add_library(nimblecas_polynomial_zeros ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_polynomial_zeros PUBLIC
  FILE_SET CXX_MODULES FILES src/polynomial_zeros/polynomial_zeros.cppm)
target_sources(nimblecas_polynomial_zeros PRIVATE src/polynomial_zeros/polynomial_zeros.cpp)
target_link_libraries(nimblecas_polynomial_zeros
  PUBLIC nimblecas_big_complex nimblecas_exact_complex nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball)

# ---- nimblecas.inner_outer : inner and outer factors of functions of the disc ----
add_library(nimblecas_inner_outer ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_inner_outer PUBLIC
  FILE_SET CXX_MODULES FILES src/inner_outer/inner_outer.cppm)
target_sources(nimblecas_inner_outer PRIVATE src/inner_outer/inner_outer.cpp)
target_link_libraries(nimblecas_inner_outer
  PUBLIC nimblecas_big_complex nimblecas_exact_complex nimblecas_polynomial_zeros nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_bigint nimblecas_bigrational nimblecas_big_ball nimblecas_big_zeta nimblecas_fft)

# ---- nimblecas.quantum : exact non-commutative operator algebra (§7.15) ----
add_library(nimblecas_quantum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quantum PUBLIC
  FILE_SET CXX_MODULES FILES src/quantum/quantum.cppm)
target_sources(nimblecas_quantum PRIVATE src/quantum/quantum.cpp)
target_link_libraries(nimblecas_quantum
  PUBLIC nimblecas_complex nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.recurrence : linear constant-coefficient recurrences (§7.9) ----
add_library(nimblecas_recurrence ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_recurrence PUBLIC
  FILE_SET CXX_MODULES FILES src/recurrence/recurrence.cppm)
target_sources(nimblecas_recurrence PRIVATE src/recurrence/recurrence.cpp)
target_link_libraries(nimblecas_recurrence
  PUBLIC nimblecas_symbolic nimblecas_matrix nimblecas_roots nimblecas_ratpoly
         nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational
         nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.rsolve : closed forms, powering, Gosper and the master theorem (�7.9) ----
# ---- nimblecas.rsolve : closed forms, powering, Gosper and the master theorem (§7.9) ----
add_library(nimblecas_rsolve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rsolve PUBLIC
  FILE_SET CXX_MODULES FILES src/rsolve/rsolve.cppm)
target_sources(nimblecas_rsolve PRIVATE src/rsolve/rsolve.cpp)
target_link_libraries(nimblecas_rsolve
  PUBLIC nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_symbolic
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_expr_operators nimblecas_bigint)

# ---- nimblecas.implicit : implicit differentiation, implicit series, Lagrange inversion ----
add_library(nimblecas_implicit ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_implicit PUBLIC
  FILE_SET CXX_MODULES FILES src/implicit/implicit.cppm)
target_sources(nimblecas_implicit PRIVATE src/implicit/implicit.cpp)
target_link_libraries(nimblecas_implicit
  PUBLIC nimblecas_bigpowerseries nimblecas_bigrational nimblecas_symbolic nimblecas_railway nimblecas_core
         std_module
  PRIVATE nimblecas_diff nimblecas_simplify nimblecas_bigint)

# ---- nimblecas.operator_method : inverse-operator solution of linear ODEs ----
add_library(nimblecas_operator_method ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_operator_method PUBLIC
  FILE_SET CXX_MODULES FILES src/operator_method/operator_method.cppm)
target_sources(nimblecas_operator_method PRIVATE src/operator_method/operator_method.cpp)
target_link_libraries(nimblecas_operator_method
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_expr_operators nimblecas_rsolve nimblecas_bigint)

# ---- nimblecas.numeric : numeric root-finders (Newton/bisection/secant) (§7.14) ----
add_library(nimblecas_numeric ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numeric PUBLIC
  FILE_SET CXX_MODULES FILES src/numeric/numeric.cppm)
target_sources(nimblecas_numeric PRIVATE src/numeric/numeric.cpp)
target_link_libraries(nimblecas_numeric
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.optimize : unconstrained numerical optimization over R^n (+ implicit filtering) ----
add_library(nimblecas_optimize ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_optimize PUBLIC
  FILE_SET CXX_MODULES FILES src/optimize/optimize.cppm)
target_sources(nimblecas_optimize PRIVATE src/optimize/optimize.cpp)
target_link_libraries(nimblecas_optimize
  PUBLIC nimblecas_parallel nimblecas_railway nimblecas_core std_module)
nimblecas_use_service(nimblecas_optimize nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.nlsolve : iterative solvers for F(x)=0 in R^n (Kelley) (§7.14) ----
add_library(nimblecas_nlsolve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_nlsolve PUBLIC
  FILE_SET CXX_MODULES FILES src/nlsolve/nlsolve.cppm)
target_sources(nimblecas_nlsolve PRIVATE src/nlsolve/nlsolve.cpp)
target_link_libraries(nimblecas_nlsolve
  PUBLIC nimblecas_parallel nimblecas_railway nimblecas_core std_module)
nimblecas_use_service(nimblecas_nlsolve nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.extrapolation : sequence acceleration (Richardson/Romberg/Aitken/Wynn) ----
add_library(nimblecas_extrapolation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_extrapolation PUBLIC
  FILE_SET CXX_MODULES FILES src/extrapolation/extrapolation.cppm)
target_sources(nimblecas_extrapolation PRIVATE src/extrapolation/extrapolation.cpp)
target_link_libraries(nimblecas_extrapolation
  PUBLIC nimblecas_ratpoly nimblecas_polynomial nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.lp : exact-rational linear programming (Simplex) (§7.22) ----
add_library(nimblecas_lp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_lp PUBLIC
  FILE_SET CXX_MODULES FILES src/lp/lp.cppm)
target_sources(nimblecas_lp PRIVATE src/lp/lp.cpp)
target_link_libraries(nimblecas_lp
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly)

# ---- nimblecas.compsense : compressed sensing / sparse recovery (exact BP via LP dual) ----
add_library(nimblecas_compsense ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_compsense PUBLIC
  FILE_SET CXX_MODULES FILES src/compsense/compsense.cppm)
target_sources(nimblecas_compsense PRIVATE src/compsense/compsense.cpp)
target_link_libraries(nimblecas_compsense
  PUBLIC nimblecas_lp nimblecas_matrix nimblecas_ratpoly nimblecas_parallel nimblecas_railway nimblecas_core std_module)
nimblecas_use_service(nimblecas_compsense nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.rng : parallelisable counter-based RNG (Threefry-2x64) (§7.8 dependency) ----
add_library(nimblecas_rng ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rng PUBLIC
  FILE_SET CXX_MODULES FILES src/rng/rng.cppm)
target_sources(nimblecas_rng PRIVATE src/rng/rng.cpp)
target_link_libraries(nimblecas_rng
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.eigen : exact spectral primitives (Faddeev-LeVerrier) (§7.10 dependency) ----
add_library(nimblecas_eigen ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_eigen PUBLIC
  FILE_SET CXX_MODULES FILES src/eigen/eigen.cppm)
target_sources(nimblecas_eigen PRIVATE src/eigen/eigen.cpp)
target_link_libraries(nimblecas_eigen
  PUBLIC nimblecas_bigeigen nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_matrix nimblecas_roots nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.sde : stochastic ODE integrators (Euler-Maruyama, Milstein) on the RNG ----
add_library(nimblecas_sde ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sde PUBLIC
  FILE_SET CXX_MODULES FILES src/sde/sde.cppm)
target_sources(nimblecas_sde PRIVATE src/sde/sde.cpp)
target_link_libraries(nimblecas_sde
  PUBLIC nimblecas_nlsolve nimblecas_parallel nimblecas_rng nimblecas_core std_module)

# ---- nimblecas.montecarlo : Monte Carlo integration & rejection sampling (§7.8) ----
add_library(nimblecas_montecarlo ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_montecarlo PUBLIC
  FILE_SET CXX_MODULES FILES src/montecarlo/montecarlo.cppm)
target_sources(nimblecas_montecarlo PRIVATE src/montecarlo/montecarlo.cpp)
target_link_libraries(nimblecas_montecarlo
  PUBLIC nimblecas_parallel nimblecas_rng nimblecas_core std_module
  PRIVATE nimblecas_statbase)

# ---- nimblecas.qmc : quasi-Monte Carlo low-discrepancy sequences & adaptive integration (§7.8) ----
add_library(nimblecas_qmc ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_qmc PUBLIC
  FILE_SET CXX_MODULES FILES src/qmc/qmc.cppm)
target_sources(nimblecas_qmc PRIVATE src/qmc/qmc.cpp)
target_link_libraries(nimblecas_qmc
  PUBLIC nimblecas_rng nimblecas_ratpoly nimblecas_parallel nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.powerseries : truncated formal power series over Q (§7.4/7.5 dependency) ----
add_library(nimblecas_powerseries ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_powerseries PUBLIC
  FILE_SET CXX_MODULES FILES src/powerseries/powerseries.cppm)
target_sources(nimblecas_powerseries PRIVATE src/powerseries/powerseries.cpp)
target_link_libraries(nimblecas_powerseries
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.dynamics : linear/affine stability via Routh-Hurwitz + eigen (§7.10) ----
add_library(nimblecas_dynamics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dynamics PUBLIC
  FILE_SET CXX_MODULES FILES src/dynamics/dynamics.cppm)
target_sources(nimblecas_dynamics PRIVATE src/dynamics/dynamics.cpp src/dynamics/stability.cpp)
target_link_libraries(nimblecas_dynamics
  PUBLIC nimblecas_eigen nimblecas_roots nimblecas_bigratpoly nimblecas_bigrational
         nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigeigen nimblecas_bigmatrix)

# ---- nimblecas.analysis : conditioning, convergence & Lyapunov stability (§7.10) ----
add_library(nimblecas_analysis ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_analysis PUBLIC
  FILE_SET CXX_MODULES FILES src/analysis/analysis.cppm)
target_sources(nimblecas_analysis PRIVATE src/analysis/analysis.cpp)
target_link_libraries(nimblecas_analysis
  PUBLIC nimblecas_dynamics nimblecas_eigen nimblecas_matrix nimblecas_ratpoly
         nimblecas_polynomial nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_matstruct nimblecas_matdecomp nimblecas_semigroup nimblecas_eigensolve)

# ---- nimblecas.semigroup : operator theory & C0-semigroups (finite-dim realization) ----
add_library(nimblecas_semigroup ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_semigroup PUBLIC
  FILE_SET CXX_MODULES FILES src/semigroup/semigroup.cppm)
target_sources(nimblecas_semigroup PRIVATE src/semigroup/semigroup.cpp)
target_link_libraries(nimblecas_semigroup
  PUBLIC nimblecas_matexp nimblecas_dynamics nimblecas_eigen nimblecas_matrix
         nimblecas_roots nimblecas_ratpoly nimblecas_polynomial nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools nimblecas_bigeigen nimblecas_bigmatrix nimblecas_bigrational)

# ---- nimblecas.control : linear control systems (TF/SS, stability criteria, Bode) ----
add_library(nimblecas_control ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_control PUBLIC
  FILE_SET CXX_MODULES FILES src/control/control.cppm)
target_sources(nimblecas_control PRIVATE src/control/control.cpp)
target_link_libraries(nimblecas_control
  PUBLIC nimblecas_dynamics nimblecas_roots nimblecas_complex nimblecas_matrix
         nimblecas_ratpoly nimblecas_polynomial nimblecas_parallel nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_analysis)

# ---- nimblecas.pade : [m/n] Pade approximants for resummation (§7.4/7.5) ----
add_library(nimblecas_pade ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pade PUBLIC
  FILE_SET CXX_MODULES FILES src/pade/pade.cppm)
target_sources(nimblecas_pade PRIVATE src/pade/pade.cpp)
target_link_libraries(nimblecas_pade
  PUBLIC nimblecas_powerseries nimblecas_bigratpoly nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core
         std_module)

# ---- nimblecas.matexp : exact-rational matrix exponentials (§7.2/7.19) ----
add_library(nimblecas_matexp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matexp PUBLIC
  FILE_SET CXX_MODULES FILES src/matexp/matexp.cppm)
target_sources(nimblecas_matexp PRIVATE src/matexp/matexp.cpp)
target_link_libraries(nimblecas_matexp
  PUBLIC nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.lie : matrix Lie algebras & Lie transforms over Q ----
add_library(nimblecas_lie ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_lie PUBLIC
  FILE_SET CXX_MODULES FILES src/lie/lie.cppm)
target_sources(nimblecas_lie PRIVATE src/lie/lie.cpp)
target_link_libraries(nimblecas_lie
  PUBLIC nimblecas_matexp nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational)

# ---- nimblecas.mcmc : Metropolis-Hastings MCMC on the parallel RNG (§7.8) ----
add_library(nimblecas_mcmc ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mcmc PUBLIC
  FILE_SET CXX_MODULES FILES src/mcmc/mcmc.cppm)
target_sources(nimblecas_mcmc PRIVATE src/mcmc/mcmc.cpp)
target_link_libraries(nimblecas_mcmc
  PUBLIC nimblecas_rng nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_statbase)

# ---- nimblecas.matdecomp : exact LU decomposition + structure predicates (§7.2) ----
add_library(nimblecas_matdecomp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matdecomp PUBLIC
  FILE_SET CXX_MODULES FILES src/matdecomp/matdecomp.cppm)
target_sources(nimblecas_matdecomp PRIVATE src/matdecomp/matdecomp.cpp)
target_link_libraries(nimblecas_matdecomp
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.matstruct : structured matrices + exact LDL^T/Cholesky/Hessenberg (§7.2) ----
add_library(nimblecas_matstruct ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matstruct PUBLIC
  FILE_SET CXX_MODULES FILES src/matstruct/matstruct.cppm)
target_sources(nimblecas_matstruct PRIVATE src/matstruct/matstruct.cpp)
target_link_libraries(nimblecas_matstruct
  PUBLIC nimblecas_matdecomp nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.interpolation : exact polynomial interpolation over Q ----
add_library(nimblecas_interpolation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_interpolation PUBLIC
  FILE_SET CXX_MODULES FILES src/interpolation/interpolation.cppm)
target_sources(nimblecas_interpolation PRIVATE src/interpolation/interpolation.cpp)
target_link_libraries(nimblecas_interpolation
  PUBLIC nimblecas_ratpoly nimblecas_polynomial nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.splines : exact splines / Bezier / B-spline / NURBS over Q (§7) ----
add_library(nimblecas_splines ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_splines PUBLIC
  FILE_SET CXX_MODULES FILES src/splines/splines.cppm)
target_sources(nimblecas_splines PRIVATE src/splines/splines.cpp)
target_link_libraries(nimblecas_splines
  PUBLIC nimblecas_bandsolve nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.cmatrix : complex (Gaussian-rational) matrices (§7.2, §7.15 dep) ----
add_library(nimblecas_cmatrix ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cmatrix PUBLIC
  FILE_SET CXX_MODULES FILES src/cmatrix/cmatrix.cppm)
target_sources(nimblecas_cmatrix PRIVATE src/cmatrix/cmatrix.cpp)
target_link_libraries(nimblecas_cmatrix
  PUBLIC nimblecas_complex nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.search : graph/tree search & dynamic programming (parallel algorithmics) ----
add_library(nimblecas_search ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_search PUBLIC
  FILE_SET CXX_MODULES FILES src/search/search.cppm)
target_sources(nimblecas_search PRIVATE src/search/search.cpp)
target_link_libraries(nimblecas_search
  PUBLIC nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.csp : finite-domain constraint satisfaction (AC-3, backtracking, FC) ----
add_library(nimblecas_csp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_csp PUBLIC
  FILE_SET CXX_MODULES FILES src/csp/csp.cppm)
target_sources(nimblecas_csp PRIVATE src/csp/csp.cpp)
target_link_libraries(nimblecas_csp
  PUBLIC nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.doubledouble : ~106-bit extended-precision float (SIMD-batched) ----
add_library(nimblecas_doubledouble ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_doubledouble PUBLIC
  FILE_SET CXX_MODULES FILES src/doubledouble/doubledouble.cppm)
target_sources(nimblecas_doubledouble PRIVATE src/doubledouble/doubledouble.cpp)
target_link_libraries(nimblecas_doubledouble
  PUBLIC nimblecas_simd nimblecas_core std_module)

# ---- nimblecas.fixed_integer : unsigned integers of a fixed number of 64-bit words ----
add_library(nimblecas_fixed_integer ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fixed_integer PUBLIC
  FILE_SET CXX_MODULES FILES src/fixed_integer/fixed_integer.cppm)
target_link_libraries(nimblecas_fixed_integer PUBLIC std_module)

# ---- nimblecas.bigint : arbitrary-precision signed integer (Knuth Algorithm D, modpow) ----
add_library(nimblecas_bigint ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigint PUBLIC
  FILE_SET CXX_MODULES FILES src/bigint/bigint.cppm)
target_sources(nimblecas_bigint PRIVATE src/bigint/bigint.cpp)
target_link_libraries(nimblecas_bigint
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_fixed_integer)

# ---- nimblecas.bigfloat : arbitrary-precision software binary float on the BigInt mantissa ----
add_library(nimblecas_bigfloat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigfloat PUBLIC
  FILE_SET CXX_MODULES FILES src/bigfloat/bigfloat.cppm)
target_sources(nimblecas_bigfloat PRIVATE src/bigfloat/bigfloat.cpp)
target_link_libraries(nimblecas_bigfloat
  PUBLIC nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.numbertheory : crypto primitives on BigInt (modinv, Miller-Rabin, CRT, RSA) ----
add_library(nimblecas_numbertheory ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numbertheory PUBLIC
  FILE_SET CXX_MODULES FILES src/numbertheory/numbertheory.cppm)
target_sources(nimblecas_numbertheory PRIVATE src/numbertheory/numbertheory.cpp)
target_link_libraries(nimblecas_numbertheory
  PUBLIC nimblecas_bigint nimblecas_rng nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.integers : primality proofs, factoring, arithmetic functions, roots and logarithms mod m ----
add_library(nimblecas_integers ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_integers PUBLIC
  FILE_SET CXX_MODULES FILES src/integers/integers.cppm)
target_sources(nimblecas_integers PRIVATE src/integers/integers.cpp)
target_link_libraries(nimblecas_integers
  PUBLIC nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_numbertheory)

# ---- nimblecas.diophantine : linear, Pell and quadratic equations, sums of squares, characters, LLL ----
add_library(nimblecas_diophantine ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_diophantine PUBLIC
  FILE_SET CXX_MODULES FILES src/diophantine/diophantine.cppm)
target_sources(nimblecas_diophantine PRIVATE src/diophantine/diophantine.cpp)
target_link_libraries(nimblecas_diophantine
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_integers nimblecas_numbertheory)

# ---- nimblecas.padic : p-adic numbers with precision, Hensel lifting, Hilbert symbols, quadratic forms ----
add_library(nimblecas_padic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_padic PUBLIC
  FILE_SET CXX_MODULES FILES src/padic/padic.cppm)
target_sources(nimblecas_padic PRIVATE src/padic/padic.cpp)
target_link_libraries(nimblecas_padic
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_integers nimblecas_numbertheory nimblecas_bigratpoly)

# ---- nimblecas.finite_field : GF(p^n) and polynomial factoring over it ----
add_library(nimblecas_finite_field ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_finite_field PUBLIC
  FILE_SET CXX_MODULES FILES src/finite_field/finite_field.cppm)
target_sources(nimblecas_finite_field PRIVATE src/finite_field/finite_field.cpp)
target_link_libraries(nimblecas_finite_field
  PUBLIC nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_integers nimblecas_numbertheory)

# ---- nimblecas.permutation_group : Schreier-Sims, group structure, characters, Polya counting ----
add_library(nimblecas_permutation_group ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_permutation_group PUBLIC
  FILE_SET CXX_MODULES FILES src/permutation_group/permutation_group.cppm)
target_sources(nimblecas_permutation_group PRIVATE src/permutation_group/permutation_group.cpp)
target_link_libraries(nimblecas_permutation_group
  PUBLIC nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_finite_field nimblecas_integers)

# ---- nimblecas.abelian_group : finitely generated abelian groups and Q[x]-modules ----
add_library(nimblecas_abelian_group ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_abelian_group PUBLIC
  FILE_SET CXX_MODULES FILES src/abelian_group/abelian_group.cppm)
target_sources(nimblecas_abelian_group PRIVATE src/abelian_group/abelian_group.cpp)
target_link_libraries(nimblecas_abelian_group
  PUBLIC nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigfactor nimblecas_homology nimblecas_integers)

# ---- nimblecas.galois : Galois groups over Q up to degree 5 ----
add_library(nimblecas_galois ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_galois PUBLIC
  FILE_SET CXX_MODULES FILES src/galois/galois.cppm)
target_sources(nimblecas_galois PRIVATE src/galois/galois.cpp)
target_link_libraries(nimblecas_galois
  PUBLIC nimblecas_permutation_group nimblecas_bigratpoly nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_finite_field nimblecas_homology nimblecas_numbertheory nimblecas_bigrational)

# ---- nimblecas.numberfield : rings of integers, ideals, quadratic class groups and units ----
add_library(nimblecas_numberfield ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numberfield PUBLIC
  FILE_SET CXX_MODULES FILES src/numberfield/numberfield.cppm)
target_sources(nimblecas_numberfield PRIVATE src/numberfield/numberfield.cpp)
target_link_libraries(nimblecas_numberfield
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_bigratpoly nimblecas_bigmatrix nimblecas_bigfactor nimblecas_integers
          nimblecas_diophantine nimblecas_finite_field nimblecas_roots)

# ---- nimblecas.constants : arbitrary-precision math constants (pi, e, gamma, ...) on BigFloat ----
add_library(nimblecas_constants ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_constants PUBLIC
  FILE_SET CXX_MODULES FILES src/constants/constants.cppm)
target_sources(nimblecas_constants PRIVATE src/constants/constants.cpp)
target_link_libraries(nimblecas_constants
  PUBLIC nimblecas_bigfloat nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.bigrational : exact unbounded rational on BigInt (no overflow ceiling) ----
add_library(nimblecas_bigrational ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigrational PUBLIC
  FILE_SET CXX_MODULES FILES src/bigrational/bigrational.cppm)
target_sources(nimblecas_bigrational PRIVATE src/bigrational/bigrational.cpp)
target_link_libraries(nimblecas_bigrational
  PUBLIC nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.bigpowerseries : big-backed truncated power series Q[[x]]/(x^N) over BigRational --
add_library(nimblecas_bigpowerseries ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigpowerseries PUBLIC
  FILE_SET CXX_MODULES FILES src/bigpowerseries/bigpowerseries.cppm)
target_sources(nimblecas_bigpowerseries PRIVATE src/bigpowerseries/bigpowerseries.cpp)
target_link_libraries(nimblecas_bigpowerseries
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigratpoly : dense univariate polynomial over BigRational (unbounded) ----
add_library(nimblecas_bigratpoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigratpoly PUBLIC
  FILE_SET CXX_MODULES FILES src/bigratpoly/bigratpoly.cppm
  src/bigratpoly/ratpoly.cppm)
target_sources(nimblecas_bigratpoly PRIVATE src/bigratpoly/ratpoly.cpp)
target_sources(nimblecas_bigratpoly PRIVATE src/bigratpoly/bigratpoly.cpp)
target_link_libraries(nimblecas_bigratpoly
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigresultant : Euclidean-PRS resultant/discriminant over BigRational (unbounded) --
add_library(nimblecas_bigresultant ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigresultant PUBLIC
  FILE_SET CXX_MODULES FILES src/bigresultant/bigresultant.cppm)
target_sources(nimblecas_bigresultant PRIVATE src/bigresultant/bigresultant.cpp)
target_link_libraries(nimblecas_bigresultant
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.bigalgnum : number field / algebraic number over BigRational (unbounded) ----------
add_library(nimblecas_bigalgnum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigalgnum PUBLIC
  FILE_SET CXX_MODULES FILES src/bigalgnum/bigalgnum.cppm)
target_sources(nimblecas_bigalgnum PRIVATE src/bigalgnum/bigalgnum.cpp)
target_link_libraries(nimblecas_bigalgnum
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigalgpoly : dense polynomial over a BigNumberField (unbounded) ------------------
add_library(nimblecas_bigalgpoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigalgpoly PUBLIC
  FILE_SET CXX_MODULES FILES src/bigalgpoly/bigalgpoly.cppm)
target_sources(nimblecas_bigalgpoly PRIVATE src/bigalgpoly/bigalgpoly.cpp)
target_link_libraries(nimblecas_bigalgpoly
  PUBLIC nimblecas_bigalgnum nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigfactor : Kronecker factorization over Q for BigRationalPoly (unbounded) -------
add_library(nimblecas_bigfactor ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigfactor PUBLIC
  FILE_SET CXX_MODULES FILES src/bigfactor/bigfactor.cppm)
target_sources(nimblecas_bigfactor PRIVATE src/bigfactor/bigfactor.cpp)
target_link_libraries(nimblecas_bigfactor
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigmatrix : big-backed dense matrix over BigRational (exact Bareiss determinant) --
add_library(nimblecas_bigmatrix ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigmatrix PUBLIC
  FILE_SET CXX_MODULES FILES src/bigmatrix/bigmatrix.cppm
  src/bigmatrix/matrix.cppm)
target_sources(nimblecas_bigmatrix PRIVATE src/bigmatrix/matrix.cpp)
target_sources(nimblecas_bigmatrix PRIVATE src/bigmatrix/bigmatrix.cpp)
target_link_libraries(nimblecas_bigmatrix
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_matrix nimblecas_ratpoly
         nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.graph : exact algorithms on explicit finite graphs ----
add_library(nimblecas_graph ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph PUBLIC
  FILE_SET CXX_MODULES FILES src/graph/graph.cppm
  src/graph/spanning_trees.cppm)
target_sources(nimblecas_graph PRIVATE src/graph/spanning_trees.cpp)
target_sources(nimblecas_graph PRIVATE
  src/graph/graph.cpp
  src/graph/graph_paths.cpp
  src/graph/graph_matching.cpp
  src/graph/graph_exact.cpp)
target_link_libraries(nimblecas_graph
  PUBLIC nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_bigrational)

# ---- nimblecas.bigfrobenius : minimal polynomial / invariant factors over BigRational (unbounded) --
add_library(nimblecas_bigfrobenius ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigfrobenius PUBLIC
  FILE_SET CXX_MODULES FILES src/bigfrobenius/bigfrobenius.cppm)
target_sources(nimblecas_bigfrobenius PRIVATE src/bigfrobenius/bigfrobenius.cpp)
target_link_libraries(nimblecas_bigfrobenius
  PUBLIC nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
         nimblecas_core std_module)

# ---- nimblecas.bigeigen : exact characteristic polynomials & rational eigenvalues over BigRational --
add_library(nimblecas_bigeigen ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigeigen PUBLIC
  FILE_SET CXX_MODULES FILES src/bigeigen/bigeigen.cppm)
target_sources(nimblecas_bigeigen PRIVATE src/bigeigen/bigeigen.cpp)
target_link_libraries(nimblecas_bigeigen
  PUBLIC nimblecas_bigfactor nimblecas_bigratpoly nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint nimblecas_matrix
         nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigsplitfield : Trager splitting-field construction over Q (unbounded) -----------
add_library(nimblecas_bigsplitfield ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigsplitfield PUBLIC
  FILE_SET CXX_MODULES FILES src/bigsplitfield/bigsplitfield.cppm)
target_sources(nimblecas_bigsplitfield PRIVATE src/bigsplitfield/bigsplitfield.cpp)
target_link_libraries(nimblecas_bigsplitfield
  PUBLIC nimblecas_bigalgnum nimblecas_bigalgpoly nimblecas_bigfactor nimblecas_bigresultant
         nimblecas_bigfrobenius nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational
         nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_field_tower)

# ---- nimblecas.symconst : symbolic math constants (pi, e, gamma, phi) leaves + numeric bridge ----
add_library(nimblecas_symconst ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_symconst PUBLIC
  FILE_SET CXX_MODULES FILES src/symconst/symconst.cppm)
target_sources(nimblecas_symconst PRIVATE src/symconst/symconst.cpp)
target_link_libraries(nimblecas_symconst
  PUBLIC nimblecas_symbolic nimblecas_constants nimblecas_bigfloat nimblecas_core std_module)

# ---- nimblecas.bigcombinatorics : unbounded exact integer combinatorics (BigInt-backed) ----
add_library(nimblecas_bigcombinatorics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigcombinatorics PUBLIC
  FILE_SET CXX_MODULES FILES src/bigcombinatorics/bigcombinatorics.cppm)
target_sources(nimblecas_bigcombinatorics PRIVATE src/bigcombinatorics/bigcombinatorics.cpp)
target_link_libraries(nimblecas_bigcombinatorics
  PUBLIC nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.int128 : native 128-bit integer & rational (overflow-checked middle tier) ----
add_library(nimblecas_int128 ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_int128 PUBLIC
  FILE_SET CXX_MODULES FILES src/int128/int128.cppm)
target_sources(nimblecas_int128 PRIVATE src/int128/int128.cpp)
target_link_libraries(nimblecas_int128 PUBLIC nimblecas_core std_module)

# ---- nimblecas.bitset : branchless / bit-parallel fixed-capacity bit set ----
add_library(nimblecas_bitset ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bitset PUBLIC
  FILE_SET CXX_MODULES FILES src/bitset/bitset.cppm)
target_link_libraries(nimblecas_bitset PUBLIC nimblecas_core std_module)

# ---- nimblecas.bitcsp : branchless bitset-domain CSP (AC-3, bitmask N-queens) ----
add_library(nimblecas_bitcsp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bitcsp PUBLIC
  FILE_SET CXX_MODULES FILES src/bitcsp/bitcsp.cppm)
target_sources(nimblecas_bitcsp PRIVATE src/bitcsp/bitcsp.cpp)
target_link_libraries(nimblecas_bitcsp
  PUBLIC nimblecas_bitset nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.sat : internal parallel SAT solver (DPLL/CDCL/WalkSAT/GSAT, distributed) ----
add_library(nimblecas_sat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sat PUBLIC
  FILE_SET CXX_MODULES FILES src/sat/sat.cppm)
target_sources(nimblecas_sat PRIVATE src/sat/sat.cpp)
target_sources(nimblecas_sat PRIVATE src/sat/incremental.cpp)
target_link_libraries(nimblecas_sat
  PUBLIC nimblecas_rng nimblecas_parallel nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.library : functions called by name with run-time values ----
add_library(nimblecas_library ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_library PUBLIC
  FILE_SET CXX_MODULES FILES src/library/library.cppm
  src/library/conversion_bigrational.cppm
  src/library/conversion_symbolic.cppm
  src/library/conversion_rational.cppm
  src/library/conversion_ratpoly.cppm
  src/library/conversion_bigratpoly.cppm
  src/library/conversion_matrix.cppm
  src/library/conversion_bigmatrix.cppm
  src/library/conversion_dense_matrix.cppm
  src/library/conversion_graphics.cppm)
target_sources(nimblecas_library PRIVATE src/library/library.cpp
  src/library/conversion_bigrational.cpp
  src/library/conversion_symbolic.cpp
  src/library/conversion_rational.cpp
  src/library/conversion_ratpoly.cpp
  src/library/conversion_bigratpoly.cpp
  src/library/conversion_matrix.cpp
  src/library/conversion_bigmatrix.cpp
  src/library/conversion_dense_matrix.cpp)
target_link_libraries(nimblecas_library
  PUBLIC nimblecas_dense_matrix nimblecas_bigmatrix nimblecas_matrix nimblecas_bigratpoly nimblecas_ratpoly nimblecas_bigrational
         nimblecas_bigint nimblecas_reader nimblecas_simplify nimblecas_symbolic nimblecas_graphics nimblecas_railway nimblecas_core
         std_module
  PRIVATE nimblecas_evalnum)

# ---- nimblecas.catalog : every exported function, searchable at run time ----
add_library(nimblecas_catalog ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_catalog PUBLIC
  FILE_SET CXX_MODULES FILES src/catalog/catalog.cppm)
target_sources(nimblecas_catalog PRIVATE
  src/catalog/catalog.cpp src/catalog/search.cpp src/catalog/registry.cpp
  src/catalog/data.cpp)
target_link_libraries(nimblecas_catalog PUBLIC std_module)

# ---- nimblecas.umbral : Sheffer sequences, delta operators, Riordan arrays ----
add_library(nimblecas_umbral ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_umbral PUBLIC
  FILE_SET CXX_MODULES FILES src/umbral/umbral.cppm)
target_sources(nimblecas_umbral PRIVATE src/umbral/umbral.cpp)
target_link_libraries(nimblecas_umbral
  PUBLIC nimblecas_bigpowerseries nimblecas_bigratpoly nimblecas_bigrational nimblecas_railway nimblecas_core std_module)
# ---- nimblecas.homology : exact homology of chain, simplicial and cubical complexes ----
add_library(nimblecas_homology ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_homology PUBLIC
  FILE_SET CXX_MODULES FILES src/homology/homology.cppm)
target_sources(nimblecas_homology PRIVATE src/homology/homology.cpp)
target_link_libraries(nimblecas_homology PUBLIC nimblecas_bigint nimblecas_railway nimblecas_core std_module)
target_link_libraries(nimblecas_homology PRIVATE nimblecas_bigrational)

# ---- nimblecas.persistence : persistent homology, diagram distances, Morse theory, simplicial maps ----
add_library(nimblecas_persistence ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_persistence PUBLIC
  FILE_SET CXX_MODULES FILES src/persistence/persistence.cppm)
target_sources(nimblecas_persistence PRIVATE src/persistence/persistence.cpp)
target_link_libraries(nimblecas_persistence
  PUBLIC nimblecas_homology nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.knots : knot and link invariants from planar diagrams and braid words ----
add_library(nimblecas_knots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_knots PUBLIC
  FILE_SET CXX_MODULES FILES src/knots/knots.cppm)
target_sources(nimblecas_knots PRIVATE src/knots/knots.cpp)
target_link_libraries(nimblecas_knots PUBLIC nimblecas_homology nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.surfaces : surfaces, group presentations, 3- and 4-manifold invariants ----
add_library(nimblecas_surfaces ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_surfaces PUBLIC
  FILE_SET CXX_MODULES FILES src/surfaces/surfaces.cppm)
target_sources(nimblecas_surfaces PRIVATE src/surfaces/surfaces.cpp)
target_link_libraries(nimblecas_surfaces
  PUBLIC nimblecas_homology nimblecas_knots nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.homotopy : simplicial sets, Steenrod squares, minimal models, spheres ----
add_library(nimblecas_homotopy ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_homotopy PUBLIC
  FILE_SET CXX_MODULES FILES src/homotopy/homotopy.cppm)
target_sources(nimblecas_homotopy PRIVATE src/homotopy/homotopy.cpp)
target_link_libraries(nimblecas_homotopy
  PUBLIC nimblecas_homology nimblecas_surfaces nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.stationary : Jacobi, Gauss-Seidel, SOR and SSOR ----
add_library(nimblecas_stationary ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_stationary PUBLIC
  FILE_SET CXX_MODULES FILES src/stationary/stationary.cppm)
target_sources(nimblecas_stationary PRIVATE src/stationary/stationary.cpp)
target_link_libraries(nimblecas_stationary PUBLIC nimblecas_core std_module)

# ---- nimblecas.quadrature : adaptive, tanh-sinh, principal-value and box integration, Gauss rules ----
add_library(nimblecas_quadrature ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quadrature PUBLIC
  FILE_SET CXX_MODULES FILES src/quadrature/quadrature.cppm)
target_sources(nimblecas_quadrature PRIVATE src/quadrature/quadrature.cpp)
target_link_libraries(nimblecas_quadrature PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.numerical_limits : infinite sums and products, limits and derivatives with error estimates ----
add_library(nimblecas_numerical_limits ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numerical_limits PUBLIC
  FILE_SET CXX_MODULES FILES src/numerical_limits/numerical_limits.cppm)
target_sources(nimblecas_numerical_limits PRIVATE src/numerical_limits/numerical_limits.cpp)
target_link_libraries(nimblecas_numerical_limits
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_extrapolation)

# ---- nimblecas.oscillatory : adaptive Levin collocation, Fourier and Hankel integrals ----
add_library(nimblecas_oscillatory ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_oscillatory PUBLIC
  FILE_SET CXX_MODULES FILES src/oscillatory/oscillatory.cppm)
target_sources(nimblecas_oscillatory PRIVATE src/oscillatory/oscillatory.cpp)
target_link_libraries(nimblecas_oscillatory
  PUBLIC nimblecas_quadrature nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_matrix_functions nimblecas_numerical_limits nimblecas_special)

# ---- nimblecas.interval_arithmetic : intervals with outward rounding, and derivatives over them ----
add_library(nimblecas_interval_arithmetic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_interval_arithmetic PUBLIC
  FILE_SET CXX_MODULES FILES src/interval_arithmetic/interval_arithmetic.cppm)
target_sources(nimblecas_interval_arithmetic PRIVATE src/interval_arithmetic/interval_arithmetic.cpp)
target_link_libraries(nimblecas_interval_arithmetic PUBLIC nimblecas_core std_module)

# ---- nimblecas.certified_roots : all zeros of functions, systems and polynomials, with proofs ----
add_library(nimblecas_certified_roots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_certified_roots PUBLIC
  FILE_SET CXX_MODULES FILES src/certified_roots/certified_roots.cppm)
target_sources(nimblecas_certified_roots PRIVATE src/certified_roots/certified_roots.cpp)
target_link_libraries(nimblecas_certified_roots
  PUBLIC nimblecas_interval_arithmetic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_matrix_functions)

# ---- nimblecas.grid_interpolation : linear, spline and monotone interpolation on a rectangular grid ----
add_library(nimblecas_grid_interpolation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_grid_interpolation PUBLIC
  FILE_SET CXX_MODULES FILES src/grid_interpolation/grid_interpolation.cppm)
target_sources(nimblecas_grid_interpolation PRIVATE src/grid_interpolation/grid_interpolation.cpp)
target_link_libraries(nimblecas_grid_interpolation
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_sparse_solvers nimblecas_stationary)

# ---- nimblecas.dense_solvers : dense linear systems and least squares with error estimates ----
add_library(nimblecas_dense_solvers ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dense_solvers PUBLIC
  FILE_SET CXX_MODULES FILES src/dense_solvers/dense_solvers.cppm)
target_sources(nimblecas_dense_solvers PRIVATE src/dense_solvers/dense_solvers.cpp)
target_link_libraries(nimblecas_dense_solvers
  PUBLIC nimblecas_port_linear_solver nimblecas_statbase nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.qr_updates : a QR factorization that follows changes of its matrix ----
add_library(nimblecas_qr_updates ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_qr_updates PUBLIC
  FILE_SET CXX_MODULES FILES src/qr_updates/qr_updates.cppm)
target_sources(nimblecas_qr_updates PRIVATE src/qr_updates/qr_updates.cpp)
target_link_libraries(nimblecas_qr_updates
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module)

# ---- nimblecas.attitude : the attitude of a spacecraft from directions, at one time and filtered ----
add_library(nimblecas_attitude ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_attitude PUBLIC
  FILE_SET CXX_MODULES FILES src/attitude/attitude.cppm)
target_sources(nimblecas_attitude PRIVATE src/attitude/attitude.cpp)
target_link_libraries(nimblecas_attitude
  PUBLIC nimblecas_astrodynamics nimblecas_core std_module
  PRIVATE nimblecas_quaternion nimblecas_railway nimblecas_statbase)

# ---- nimblecas.attitude_control : the rotation of a spacecraft with wheels and its control ----
add_library(nimblecas_attitude_control ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_attitude_control PUBLIC
  FILE_SET CXX_MODULES FILES src/attitude_control/attitude_control.cppm)
target_sources(nimblecas_attitude_control PRIVATE src/attitude_control/attitude_control.cpp)
target_link_libraries(nimblecas_attitude_control
  PUBLIC nimblecas_attitude nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_odesolve nimblecas_statbase)

# ---- nimblecas.bounded_thrust : transfers of least fuel or time with bounded thrust ----
add_library(nimblecas_bounded_thrust ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bounded_thrust PUBLIC
  FILE_SET CXX_MODULES FILES src/bounded_thrust/bounded_thrust.cppm)
target_sources(nimblecas_bounded_thrust PRIVATE src/bounded_thrust/bounded_thrust.cpp)
target_link_libraries(nimblecas_bounded_thrust
  PUBLIC nimblecas_astrodynamics nimblecas_core std_module
  PRIVATE nimblecas_dense_solvers nimblecas_odesolve nimblecas_railway nimblecas_statbase)

# ---- nimblecas.electronic_parts : electronic components for the simulation ----
add_library(nimblecas_electronic_parts ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_electronic_parts PUBLIC
  FILE_SET CXX_MODULES FILES src/electronic_parts/electronic_parts.cppm)
target_sources(nimblecas_electronic_parts PRIVATE src/electronic_parts/electronic_parts.cpp)
target_link_libraries(nimblecas_electronic_parts
  PUBLIC nimblecas_simulation std_module
  PRIVATE nimblecas_symbolic)

# ---- nimblecas.thermo_elasticity : elasticity and heat conduction coupled both ways ----
add_library(nimblecas_thermo_elasticity ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_thermo_elasticity PUBLIC
  FILE_SET CXX_MODULES FILES src/thermo_elasticity/thermo_elasticity.cppm)
target_sources(nimblecas_thermo_elasticity PRIVATE src/thermo_elasticity/thermo_elasticity.cpp)
target_link_libraries(nimblecas_thermo_elasticity
  PUBLIC nimblecas_finite_elements nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_sparse_solvers nimblecas_stationary)

# ---- nimblecas.fluid_structure : a viscous fluid and an elastic body solved as one ----
add_library(nimblecas_fluid_structure ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fluid_structure PUBLIC
  FILE_SET CXX_MODULES FILES src/fluid_structure/fluid_structure.cppm)
target_sources(nimblecas_fluid_structure PRIVATE src/fluid_structure/fluid_structure.cpp)
target_link_libraries(nimblecas_fluid_structure
  PUBLIC nimblecas_finite_elements nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_sparse_solvers nimblecas_stationary)

# ---- nimblecas.mechanical_parts : mechanical components for the simulation ----
add_library(nimblecas_mechanical_parts ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mechanical_parts PUBLIC
  FILE_SET CXX_MODULES FILES src/mechanical_parts/mechanical_parts.cppm)
target_sources(nimblecas_mechanical_parts PRIVATE src/mechanical_parts/mechanical_parts.cpp)
target_link_libraries(nimblecas_mechanical_parts
  PUBLIC nimblecas_simulation std_module
  PRIVATE nimblecas_symbolic)

# ---- nimblecas.scattered_interpolation : radial functions through scattered data, with smoothing and cross-validation ----
add_library(nimblecas_scattered_interpolation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_scattered_interpolation PUBLIC
  FILE_SET CXX_MODULES FILES src/scattered_interpolation/scattered_interpolation.cppm)
target_sources(nimblecas_scattered_interpolation PRIVATE src/scattered_interpolation/scattered_interpolation.cpp)
target_link_libraries(nimblecas_scattered_interpolation
  PUBLIC nimblecas_dense_solvers nimblecas_spatial_index nimblecas_core std_module
  PRIVATE nimblecas_statbase)

# ---- nimblecas.region_quadrature : integrals over simplices, balls, spheres and unbounded boxes ----
add_library(nimblecas_region_quadrature ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_region_quadrature PUBLIC
  FILE_SET CXX_MODULES FILES src/region_quadrature/region_quadrature.cppm)
target_sources(nimblecas_region_quadrature PRIVATE src/region_quadrature/region_quadrature.cpp)
target_link_libraries(nimblecas_region_quadrature
  PUBLIC nimblecas_quadrature nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.parametric_bvp : boundary value problems with unknown parameters and inner conditions ----
add_library(nimblecas_parametric_bvp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_parametric_bvp PUBLIC
  FILE_SET CXX_MODULES FILES src/parametric_bvp/parametric_bvp.cppm)
target_sources(nimblecas_parametric_bvp PRIVATE src/parametric_bvp/parametric_bvp.cpp)
target_link_libraries(nimblecas_parametric_bvp
  PUBLIC nimblecas_odesolve nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.sparse_newton : sparse Jacobians by differences and Newton's method with them ----
add_library(nimblecas_sparse_newton ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sparse_newton PUBLIC
  FILE_SET CXX_MODULES FILES src/sparse_newton/sparse_newton.cppm)
target_sources(nimblecas_sparse_newton PRIVATE src/sparse_newton/sparse_newton.cpp)
target_link_libraries(nimblecas_sparse_newton
  PUBLIC nimblecas_stationary nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_sparse_solvers)

# ---- nimblecas.sparse_stiff : large stiff systems with sparse Jacobians ----
add_library(nimblecas_sparse_stiff ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sparse_stiff PUBLIC
  FILE_SET CXX_MODULES FILES src/sparse_stiff/sparse_stiff.cppm)
target_sources(nimblecas_sparse_stiff PRIVATE src/sparse_stiff/sparse_stiff.cpp)
target_link_libraries(nimblecas_sparse_stiff
  PUBLIC nimblecas_odesolve nimblecas_sparse_newton nimblecas_stationary nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_sparse_solvers)

# ---- nimblecas.conic_programming : linear, second-order cone and semidefinite programs ----
add_library(nimblecas_conic_programming ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_conic_programming PUBLIC
  FILE_SET CXX_MODULES FILES src/conic_programming/conic_programming.cppm)
target_sources(nimblecas_conic_programming PRIVATE src/conic_programming/conic_programming.cpp)
target_link_libraries(nimblecas_conic_programming
  PUBLIC nimblecas_statbase nimblecas_core std_module
  PRIVATE nimblecas_svd)

# ---- nimblecas.odesolve : numerical initial and boundary value problems ----
add_library(nimblecas_odesolve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_odesolve PUBLIC
  FILE_SET CXX_MODULES FILES src/odesolve/odesolve.cppm)
target_sources(nimblecas_odesolve PRIVATE
  FILE_SET odesolve_internal TYPE CXX_MODULES FILES src/odesolve/steppers.cppm)
target_sources(nimblecas_odesolve PRIVATE
  src/odesolve/driver.cpp
  src/odesolve/explicit.cpp
  src/odesolve/stiff.cpp
  src/odesolve/geometric.cpp
  src/odesolve/adams.cpp
  src/odesolve/bvp.cpp)
target_link_libraries(nimblecas_odesolve PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.linear_systems : state-space, transfer-function and zero-pole-gain models ----
add_library(nimblecas_linear_systems ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_linear_systems PUBLIC
  FILE_SET CXX_MODULES FILES src/linear_systems/linear_systems.cppm
  src/linear_systems/exact.cppm
  src/linear_systems/symbolic.cppm)
target_sources(nimblecas_linear_systems PRIVATE
  src/linear_systems/kernel.cpp
  src/linear_systems/models.cpp
  src/linear_systems/frequency.cpp
  src/linear_systems/response.cpp
  src/linear_systems/exact.cpp
  src/linear_systems/symbolic.cpp)
target_link_libraries(nimblecas_linear_systems
  PUBLIC nimblecas_dense_matrix nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_symbolic
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_numeigen nimblecas_simplify nimblecas_expand nimblecas_eigensolve)

# ---- nimblecas.control_design : Riccati equations, synthesis, PID, MPC, identification ----
add_library(nimblecas_control_design ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_control_design PUBLIC
  FILE_SET CXX_MODULES FILES src/control_design/control_design.cppm)
target_sources(nimblecas_control_design PRIVATE
  src/control_design/common.cpp
  src/control_design/synthesis.cpp
  src/control_design/classical.cpp
  src/control_design/mpc.cpp
  src/control_design/nonlinear.cpp
  src/control_design/ident.cpp)
target_link_libraries(nimblecas_control_design
  PUBLIC nimblecas_linear_systems nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_bigrational nimblecas_bigratpoly nimblecas_simplify nimblecas_expand
          nimblecas_diff nimblecas_evalnum nimblecas_odesolve)

# ---- nimblecas.robust_control : H2 and H-infinity design with direct terms, structured singular value ----
add_library(nimblecas_robust_control ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_robust_control PUBLIC
  FILE_SET CXX_MODULES FILES src/robust_control/robust_control.cppm)
target_sources(nimblecas_robust_control PRIVATE src/robust_control/synthesis.cpp src/robust_control/mu.cpp)
target_link_libraries(nimblecas_robust_control
  PUBLIC nimblecas_linear_systems nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_control_design nimblecas_eigensolve nimblecas_conic_programming)

# ---- nimblecas.simulation : component and block models, index reduction, events ----
add_library(nimblecas_tape ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tape PUBLIC FILE_SET CXX_MODULES FILES src/tape/tape.cppm)
target_sources(nimblecas_tape PRIVATE src/tape/tape.cpp)
target_link_libraries(nimblecas_tape PUBLIC nimblecas_symbolic nimblecas_railway nimblecas_core std_module)
add_executable(tape_tests tests/tape_tests.cpp)
target_link_libraries(tape_tests
  PRIVATE nimblecas_tape nimblecas_symbolic nimblecas_evalnum nimblecas_diff nimblecas_core
          nimblecas_testing std_module)
add_test(NAME tape_tests COMMAND tape_tests)
add_library(nimblecas_simulation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_simulation PUBLIC
  FILE_SET CXX_MODULES FILES src/simulation/simulation.cppm)
target_sources(nimblecas_simulation PRIVATE
  FILE_SET simulation_internal TYPE CXX_MODULES FILES src/simulation/solver.cppm)
target_sources(nimblecas_simulation PRIVATE
  src/simulation/model.cpp
  src/simulation/structure.cpp
  src/simulation/simulate.cpp src/simulation/codegen.cpp src/simulation/scales.cpp
  src/simulation/library.cpp)
target_link_libraries(nimblecas_simulation
  PUBLIC nimblecas_linear_systems nimblecas_tape nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_simplify nimblecas_diff nimblecas_evalnum nimblecas_graph nimblecas_odesolve)

add_library(nimblecas_multiphysics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_multiphysics PUBLIC FILE_SET CXX_MODULES FILES src/multiphysics/multiphysics.cppm)
target_sources(nimblecas_multiphysics PRIVATE src/multiphysics/components.cpp src/multiphysics/units.cpp)
target_link_libraries(nimblecas_multiphysics
  PUBLIC nimblecas_simulation nimblecas_symbolic nimblecas_core std_module)
add_executable(multiphysics_tests tests/multiphysics_tests.cpp)
target_link_libraries(multiphysics_tests
  PRIVATE nimblecas_multiphysics nimblecas_simulation nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME multiphysics_tests COMMAND multiphysics_tests)

add_library(nimblecas_blocks ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_blocks PUBLIC FILE_SET CXX_MODULES FILES src/blocks/blocks.cppm)
target_sources(nimblecas_blocks PRIVATE src/blocks/blocks.cpp)
target_link_libraries(nimblecas_blocks
  PUBLIC nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic nimblecas_railway nimblecas_core
         std_module
  PRIVATE nimblecas_reader nimblecas_evalnum nimblecas_optimize)

# ---- nimblecas.model_diagrams : simulation models as block diagrams and networks ----
add_library(nimblecas_model_diagrams ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_model_diagrams PUBLIC
  FILE_SET CXX_MODULES FILES src/model_diagrams/model_diagrams.cppm)
target_sources(nimblecas_model_diagrams PRIVATE src/model_diagrams/model_diagrams.cpp)
target_link_libraries(nimblecas_model_diagrams
  PUBLIC nimblecas_simulation nimblecas_diagram nimblecas_graphics nimblecas_core std_module
  PRIVATE nimblecas_blocks nimblecas_railway)
add_executable(model_diagrams_tests tests/model_diagrams_tests.cpp)
target_link_libraries(model_diagrams_tests
  PRIVATE nimblecas_model_diagrams nimblecas_simulation nimblecas_diagram nimblecas_graphics nimblecas_render_checks nimblecas_core
          nimblecas_testing std_module)
add_test(NAME model_diagrams_tests COMMAND model_diagrams_tests)

# The generated step of one model, compiled into the test.
# ---- nimblecas.cosimulation : units that exchange signals at communication points ----
add_library(nimblecas_cosimulation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cosimulation PUBLIC
  FILE_SET CXX_MODULES FILES src/cosimulation/cosimulation.cppm)
target_sources(nimblecas_cosimulation PRIVATE src/cosimulation/cosimulation.cpp)
target_link_libraries(nimblecas_cosimulation
  PUBLIC nimblecas_simulation nimblecas_core std_module
  PRIVATE nimblecas_railway)

add_executable(cosimulation_tests tests/cosimulation_tests.cpp)
target_link_libraries(cosimulation_tests
  PRIVATE nimblecas_cosimulation nimblecas_simulation nimblecas_symbolic nimblecas_railway nimblecas_core nimblecas_testing std_module)
add_test(NAME cosimulation_tests COMMAND cosimulation_tests)

# ---- nimblecas.hybrid_automata : modes, guards and resets, composition, runs ----
add_library(nimblecas_hybrid_automata ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hybrid_automata PUBLIC
  FILE_SET CXX_MODULES FILES src/hybrid_automata/hybrid_automata.cppm)
target_sources(nimblecas_hybrid_automata PRIVATE src/hybrid_automata/hybrid_automata.cpp)
target_link_libraries(nimblecas_hybrid_automata
  PUBLIC nimblecas_simulation nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_odesolve nimblecas_tape)

add_executable(hybrid_automata_tests tests/hybrid_automata_tests.cpp)
target_link_libraries(hybrid_automata_tests
  PRIVATE nimblecas_hybrid_automata nimblecas_simulation nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME hybrid_automata_tests COMMAND hybrid_automata_tests)

# The generated step of one model, compiled into the test.
add_executable(step_generator tests/step_generator.cpp)
target_link_libraries(step_generator
  PRIVATE nimblecas_blocks nimblecas_simulation nimblecas_symbolic nimblecas_core std_module)
add_custom_command(
  OUTPUT ${CMAKE_BINARY_DIR}/generated/plant_step.inc
         ${CMAKE_BINARY_DIR}/generated/plant_hybrid.inc
         ${CMAKE_BINARY_DIR}/generated/plant_loop.inc
  COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/generated
  COMMAND $<TARGET_FILE:step_generator>
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/generated
  DEPENDS step_generator
  VERBATIM)
add_executable(blocks_tests tests/blocks_tests.cpp ${CMAKE_BINARY_DIR}/generated/plant_step.inc
                            ${CMAKE_BINARY_DIR}/generated/plant_hybrid.inc
                            ${CMAKE_BINARY_DIR}/generated/plant_loop.inc)
target_include_directories(blocks_tests PRIVATE ${CMAKE_BINARY_DIR}/generated tests)
target_link_libraries(blocks_tests
  PRIVATE nimblecas_blocks nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME blocks_tests COMMAND blocks_tests)

add_library(nimblecas_multibody ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_multibody PUBLIC FILE_SET CXX_MODULES FILES src/multibody/multibody.cppm)
target_sources(nimblecas_multibody PRIVATE src/multibody/multibody.cpp)
target_link_libraries(nimblecas_multibody
  PUBLIC nimblecas_quaternion nimblecas_simulation nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_odesolve)
add_executable(multibody_tests tests/multibody_tests.cpp)
target_link_libraries(multibody_tests
  PRIVATE nimblecas_multibody nimblecas_quaternion nimblecas_special nimblecas_core
          nimblecas_testing std_module)
add_test(NAME multibody_tests COMMAND multibody_tests)

add_library(nimblecas_thermofluid ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_thermofluid PUBLIC FILE_SET CXX_MODULES FILES src/thermofluid/thermofluid.cppm)
target_sources(nimblecas_thermofluid PRIVATE src/thermofluid/thermofluid.cpp)
target_link_libraries(nimblecas_thermofluid
  PUBLIC nimblecas_simulation nimblecas_symbolic nimblecas_core std_module)
add_executable(thermofluid_tests tests/thermofluid_tests.cpp)
target_link_libraries(thermofluid_tests
  PRIVATE nimblecas_thermofluid nimblecas_multiphysics nimblecas_simulation nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME thermofluid_tests COMMAND thermofluid_tests)

add_library(nimblecas_modelica ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_modelica PUBLIC FILE_SET CXX_MODULES FILES src/modelica/modelica.cppm)
target_sources(nimblecas_modelica PRIVATE src/modelica/modelica.cpp)
target_link_libraries(nimblecas_modelica
  PUBLIC nimblecas_simulation nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_symbolic nimblecas_evalnum)
add_executable(modelica_tests tests/modelica_tests.cpp)
target_link_libraries(modelica_tests
  PRIVATE nimblecas_modelica nimblecas_simulation nimblecas_core nimblecas_testing std_module)
add_test(NAME modelica_tests COMMAND modelica_tests)

add_library(nimblecas_plate_fields ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_plate_fields PUBLIC FILE_SET CXX_MODULES FILES src/plate_fields/plate_fields.cppm)
target_sources(nimblecas_plate_fields PRIVATE src/plate_fields/plate_fields.cpp)
target_link_libraries(nimblecas_plate_fields
  PUBLIC nimblecas_simulation nimblecas_finite_elements nimblecas_eigensolve nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_symbolic nimblecas_sparse_solvers nimblecas_stationary)
add_executable(plate_fields_tests tests/plate_fields_tests.cpp)
target_link_libraries(plate_fields_tests
  PRIVATE nimblecas_plate_fields nimblecas_simulation nimblecas_finite_elements nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME plate_fields_tests COMMAND plate_fields_tests)

add_library(nimblecas_fields ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fields PUBLIC FILE_SET CXX_MODULES FILES src/fields/fields.cppm)
target_sources(nimblecas_fields PRIVATE src/fields/fields.cpp)
target_link_libraries(nimblecas_fields
  PUBLIC nimblecas_simulation nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_collocation nimblecas_eigensolve)
add_executable(fields_tests tests/fields_tests.cpp)
target_link_libraries(fields_tests
  PRIVATE nimblecas_fields nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME fields_tests COMMAND fields_tests)

# ---- nimblecas.maxsat : weighted partial MaxSAT (core-guided, linear search, branch and bound) ----
add_library(nimblecas_maxsat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_maxsat PUBLIC
  FILE_SET CXX_MODULES FILES src/maxsat/maxsat.cppm)
target_sources(nimblecas_maxsat PRIVATE src/maxsat/maxsat.cpp)
target_link_libraries(nimblecas_maxsat
  PUBLIC nimblecas_sat nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.logic : logic programming — unification + SLD resolution (OR-parallel) ----
add_library(nimblecas_logic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_logic PUBLIC
  FILE_SET CXX_MODULES FILES src/logic/logic.cppm)
target_sources(nimblecas_logic PRIVATE src/logic/logic.cpp)
target_link_libraries(nimblecas_logic
  PUBLIC nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.logic_parser : Prolog reader and writer (source text <-> terms) ----
add_library(nimblecas_logic_parser ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_logic_parser PUBLIC
  FILE_SET CXX_MODULES FILES src/logic_parser/logic_parser.cppm)
target_sources(nimblecas_logic_parser PRIVATE src/logic_parser/logic_parser.cpp)
target_link_libraries(nimblecas_logic_parser
  PUBLIC nimblecas_logic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.logic_index : batched first-argument clause probe (CPU SIMD + TBB) ----
add_library(nimblecas_logic_index ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_logic_index PUBLIC
  FILE_SET CXX_MODULES FILES src/logic_index/logic_index.cppm)
target_sources(nimblecas_logic_index PRIVATE src/logic_index/logic_index.cpp)
target_link_libraries(nimblecas_logic_index
  PUBLIC nimblecas_logic nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.logic_compile : Prolog to C++ / CUDA / Triton source ----
add_library(nimblecas_logic_compile ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_logic_compile PUBLIC
  FILE_SET CXX_MODULES FILES src/logic_compile/logic_compile.cppm)
target_sources(nimblecas_logic_compile PRIVATE src/logic_compile/logic_compile.cpp)
target_link_libraries(nimblecas_logic_compile
  PUBLIC nimblecas_logic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.logic_dist : SLD resolution as a task graph (serial / parallel / SGEE) ----
add_library(nimblecas_logic_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_logic_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/logic_dist/logic_dist.cppm)
target_sources(nimblecas_logic_dist PRIVATE src/logic_dist/logic_dist.cpp)
target_link_libraries(nimblecas_logic_dist
  PUBLIC nimblecas_logic nimblecas_logic_parser nimblecas_taskdag nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_task_batches nimblecas_byte_stream)

# ---- nimblecas.task_batches : batches of independent named tasks ----
add_library(nimblecas_task_batches ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_task_batches PUBLIC
  FILE_SET CXX_MODULES FILES src/task_batches/task_batches.cppm)
target_sources(nimblecas_task_batches PRIVATE src/task_batches/task_batches.cpp)
target_link_libraries(nimblecas_task_batches PUBLIC nimblecas_taskdag nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.byte_stream : integers and text in the payloads between processes ----
add_library(nimblecas_byte_stream ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_byte_stream PUBLIC
  FILE_SET CXX_MODULES FILES src/byte_stream/byte_stream.cppm)
target_link_libraries(nimblecas_byte_stream PUBLIC nimblecas_core std_module)

# ---- nimblecas.search_dist : distributed graph search (serial / parallel / SGEE) ----
add_library(nimblecas_search_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_search_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/search_dist/search_dist.cppm)
target_sources(nimblecas_search_dist PRIVATE src/search_dist/search_dist.cpp)
target_link_libraries(nimblecas_search_dist
  PUBLIC nimblecas_search nimblecas_taskdag nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_task_batches nimblecas_byte_stream)

# ---- nimblecas.sat_compile : a CNF formula emitted as parallel C++, CUDA and Triton ----
add_library(nimblecas_sat_compile ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sat_compile PUBLIC
  FILE_SET CXX_MODULES FILES src/sat_compile/sat_compile.cppm)
target_sources(nimblecas_sat_compile PRIVATE src/sat_compile/sat_compile.cpp)
target_link_libraries(nimblecas_sat_compile
  PUBLIC nimblecas_sat nimblecas_core std_module)

# ---- nimblecas.sat_dist : distributed SAT (portfolio and cube-and-conquer) ----
add_library(nimblecas_sat_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sat_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/sat_dist/sat_dist.cppm)
target_sources(nimblecas_sat_dist PRIVATE src/sat_dist/sat_dist.cpp)
target_link_libraries(nimblecas_sat_dist
  PUBLIC nimblecas_sat nimblecas_taskdag nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_task_batches nimblecas_byte_stream)

# ---- nimblecas.planning_dist : distributed SAS+ planning (parallel f-layer expansion) ----
add_library(nimblecas_planning_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_planning_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/planning_dist/planning_dist.cppm)
target_sources(nimblecas_planning_dist PRIVATE src/planning_dist/planning_dist.cpp)
target_link_libraries(nimblecas_planning_dist
  PUBLIC nimblecas_planning nimblecas_taskdag nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_task_batches nimblecas_byte_stream)

# ---- nimblecas.csp_compile : a finite-domain CSP emitted as C++23, CUDA or Triton source ----
add_library(nimblecas_csp_compile ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_csp_compile PUBLIC
  FILE_SET CXX_MODULES FILES src/csp_compile/csp_compile.cppm)
target_sources(nimblecas_csp_compile PRIVATE src/csp_compile/csp_compile.cpp)
target_link_libraries(nimblecas_csp_compile
  PUBLIC nimblecas_csp nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.csp_dist : distributed CSP (exact prefix partition, model counting) ----
add_library(nimblecas_csp_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_csp_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/csp_dist/csp_dist.cppm)
target_sources(nimblecas_csp_dist PRIVATE src/csp_dist/csp_dist.cpp)
target_link_libraries(nimblecas_csp_dist
  PUBLIC nimblecas_csp nimblecas_taskdag nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_task_batches nimblecas_byte_stream)

# ---- nimblecas.planning : SAS+ tasks, delete-relaxation heuristics, heuristic search ----
add_library(nimblecas_planning ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_planning PUBLIC
  FILE_SET CXX_MODULES FILES src/planning/planning.cppm)
target_sources(nimblecas_planning PRIVATE src/planning/planning.cpp)
target_link_libraries(nimblecas_planning
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.bandsolve : exact banded & tridiagonal linear solvers (§7.2) ----
add_library(nimblecas_bandsolve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bandsolve PUBLIC
  FILE_SET CXX_MODULES FILES src/bandsolve/bandsolve.cppm)
target_sources(nimblecas_bandsolve PRIVATE src/bandsolve/bandsolve.cpp)
target_link_libraries(nimblecas_bandsolve
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_parallel nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly)

# ---- nimblecas.perturbation : ADM/HPM/HAM ODE solvers via exact power series (§7) ----
add_library(nimblecas_perturbation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_perturbation PUBLIC
  FILE_SET CXX_MODULES FILES src/perturbation/perturbation.cppm)
target_sources(nimblecas_perturbation PRIVATE src/perturbation/perturbation.cpp)
target_link_libraries(nimblecas_perturbation
  PUBLIC nimblecas_powerseries nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.ode : exact power-series ODE systems & higher-order solver ----
add_library(nimblecas_ode ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ode PUBLIC
  FILE_SET CXX_MODULES FILES src/ode/ode.cppm)
target_sources(nimblecas_ode PRIVATE src/ode/ode.cpp)
target_link_libraries(nimblecas_ode
  PUBLIC nimblecas_powerseries nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.dde : exact delay differential equations via the method of steps ----
add_library(nimblecas_dde ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dde PUBLIC
  FILE_SET CXX_MODULES FILES src/dde/dde.cppm)
target_sources(nimblecas_dde PRIVATE src/dde/dde.cpp)
target_link_libraries(nimblecas_dde
  PUBLIC nimblecas_powerseries nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.dae : exact linear index-1 differential-algebraic equations ----
add_library(nimblecas_dae ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dae PUBLIC
  FILE_SET CXX_MODULES FILES src/dae/dae.cppm)
target_sources(nimblecas_dae PRIVATE src/dae/dae.cpp)
target_link_libraries(nimblecas_dae
  PUBLIC nimblecas_ode nimblecas_matrix nimblecas_powerseries nimblecas_ratpoly
         nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.daenl : nonlinear / higher-index DAEs (Pantelides + Tier-1 series) ----
add_library(nimblecas_daenl ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_daenl PUBLIC
  FILE_SET CXX_MODULES FILES src/daenl/daenl.cppm)
target_sources(nimblecas_daenl PRIVATE src/daenl/daenl.cpp)
target_link_libraries(nimblecas_daenl
  PUBLIC nimblecas_dae nimblecas_ode nimblecas_powerseries nimblecas_matrix
         nimblecas_ratpoly nimblecas_nlsolve nimblecas_evalnum nimblecas_diff
         nimblecas_simplify nimblecas_symbolic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.pde : exact linear evolution PDEs via power series in time ----
add_library(nimblecas_pde ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pde PUBLIC
  FILE_SET CXX_MODULES FILES src/pde/pde.cppm)
target_sources(nimblecas_pde PRIVATE src/pde/pde.cpp)
target_link_libraries(nimblecas_pde
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.pfd : partial-fraction decomposition over Q[x] (Yun + Bezout) ----
add_library(nimblecas_pfd ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pfd PUBLIC
  FILE_SET CXX_MODULES FILES src/pfd/pfd.cppm)
target_sources(nimblecas_pfd PRIVATE src/pfd/pfd.cpp)
target_link_libraries(nimblecas_pfd
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.resultant : resultant & discriminant over Q[x] ----
add_library(nimblecas_resultant ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_resultant PUBLIC
  FILE_SET CXX_MODULES FILES src/resultant/resultant.cppm)
target_sources(nimblecas_resultant PRIVATE src/resultant/resultant.cpp)
target_link_libraries(nimblecas_resultant
  PUBLIC nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.ratint : rational-function integration (Hermite reduction) ----
add_library(nimblecas_ratint ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ratint PUBLIC
  FILE_SET CXX_MODULES FILES src/ratint/ratint.cppm)
target_sources(nimblecas_ratint PRIVATE src/ratint/ratint.cpp)
target_link_libraries(nimblecas_ratint
  PUBLIC nimblecas_pfd nimblecas_bigratpoly nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.rothstein : Rothstein-Trager logarithmic integration ----
add_library(nimblecas_rothstein ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rothstein PUBLIC
  FILE_SET CXX_MODULES FILES src/rothstein/rothstein.cppm)
target_sources(nimblecas_rothstein PRIVATE src/rothstein/rothstein.cpp)
target_link_libraries(nimblecas_rothstein
  PUBLIC nimblecas_bigresultant nimblecas_bigfactor nimblecas_algnum nimblecas_algpoly
         nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.integrate : rational-function integration capstone (Hermite + RT) ----
add_library(nimblecas_integrate ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_integrate PUBLIC
  FILE_SET CXX_MODULES FILES src/integrate/integrate.cppm)
target_sources(nimblecas_integrate PRIVATE src/integrate/integrate.cpp)
target_link_libraries(nimblecas_integrate
  PUBLIC nimblecas_ratint nimblecas_rothstein nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.rational_tools : small exact computations that many modules need ----
add_library(nimblecas_rational_tools ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rational_tools PUBLIC
  FILE_SET CXX_MODULES FILES src/rational_tools/rational_tools.cppm)
target_sources(nimblecas_rational_tools PRIVATE src/rational_tools/rational_tools.cpp)
target_link_libraries(nimblecas_rational_tools PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.expression_ratio : expressions as rational numbers, linear forms and ratios of polynomials ----
add_library(nimblecas_expression_ratio ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_expression_ratio PUBLIC
  FILE_SET CXX_MODULES FILES src/expression_ratio/expression_ratio.cppm)
target_sources(nimblecas_expression_ratio PRIVATE src/expression_ratio/expression_ratio.cpp)
target_link_libraries(nimblecas_expression_ratio PUBLIC nimblecas_symbolic nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.pdenum : numerical PDE methods — FDM/FEM/FVM/method-of-lines (§7.2) ----
add_library(nimblecas_pdenum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pdenum PUBLIC
  FILE_SET CXX_MODULES FILES src/pdenum/pdenum.cppm)
target_sources(nimblecas_pdenum PRIVATE src/pdenum/pdenum.cpp)
target_link_libraries(nimblecas_pdenum
  PUBLIC nimblecas_bandsolve nimblecas_matrix nimblecas_ratpoly nimblecas_parallel
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)
nimblecas_use_service(nimblecas_pdenum nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.inteq : integral equations (Fredholm/Volterra; ADM/HPM/HAM) ----
add_library(nimblecas_inteq ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_inteq PUBLIC
  FILE_SET CXX_MODULES FILES src/inteq/inteq.cppm)
target_sources(nimblecas_inteq PRIVATE src/inteq/inteq.cpp)
target_link_libraries(nimblecas_inteq
  PUBLIC nimblecas_integrate nimblecas_laplace nimblecas_simplify nimblecas_matrix
         nimblecas_symbolic nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.diff : symbolic differentiation ----
add_library(nimblecas_diff ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_diff PUBLIC
  FILE_SET CXX_MODULES FILES src/diff/diff.cppm)
target_sources(nimblecas_diff PRIVATE src/diff/diff.cpp)
target_link_libraries(nimblecas_diff
  PUBLIC nimblecas_simplify nimblecas_symbolic nimblecas_parallel nimblecas_cache
         nimblecas_core std_module)

# ---- nimblecas.vectorcalc : vector calculus (grad/div/curl/laplacian/jacobian/hessian) ----
add_library(nimblecas_vectorcalc ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_vectorcalc PUBLIC
  FILE_SET CXX_MODULES FILES src/vectorcalc/vectorcalc.cppm)
target_sources(nimblecas_vectorcalc PRIVATE src/vectorcalc/vectorcalc.cpp)
target_link_libraries(nimblecas_vectorcalc
  PUBLIC nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.limits : symbolic limits / L'Hopital (§7) ----
add_library(nimblecas_limits ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_limits PUBLIC
  FILE_SET CXX_MODULES FILES src/limits/limits.cppm)
target_sources(nimblecas_limits PRIVATE src/limits/limits.cpp)
target_link_libraries(nimblecas_limits
  PUBLIC nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.tensor : tensor calculus / differential geometry (§7, extends 7.19) ----
add_library(nimblecas_tensor ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tensor PUBLIC
  FILE_SET CXX_MODULES FILES src/tensor/tensor.cppm
  src/tensor/metric.cppm)
target_sources(nimblecas_tensor PRIVATE src/tensor/tensor.cpp)
target_link_libraries(nimblecas_tensor
  PUBLIC nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.forms : differential forms / exterior calculus (wedge/d/hodge) ----
add_library(nimblecas_forms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_forms PUBLIC
  FILE_SET CXX_MODULES FILES src/forms/forms.cppm)
target_sources(nimblecas_forms PRIVATE src/forms/forms.cpp)
target_link_libraries(nimblecas_forms
  PUBLIC nimblecas_diff nimblecas_expand nimblecas_simplify nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.smc : Sequential Monte Carlo / particle filtering (§7.8, numerical) ----
add_library(nimblecas_smc ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_smc PUBLIC
  FILE_SET CXX_MODULES FILES src/smc/smc.cppm)
target_sources(nimblecas_smc PRIVATE src/smc/smc.cpp)
target_link_libraries(nimblecas_smc
  PUBLIC nimblecas_rng nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.reader : text -> Expr parser (eval surface for REPL / execdoc) ----
add_library(nimblecas_reader ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_reader PUBLIC
  FILE_SET CXX_MODULES FILES src/reader/reader.cppm)
target_sources(nimblecas_reader PRIVATE src/reader/reader.cpp)
target_link_libraries(nimblecas_reader
  PUBLIC nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.execdoc : executable document engine / live notebooks (§7.13) ----
add_library(nimblecas_execdoc ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_execdoc PUBLIC
  FILE_SET CXX_MODULES FILES src/execdoc/execdoc.cppm)
target_sources(nimblecas_execdoc PRIVATE src/execdoc/execdoc.cpp)
target_link_libraries(nimblecas_execdoc
  PUBLIC nimblecas_reader nimblecas_latex nimblecas_diff nimblecas_simplify
         nimblecas_symbolic nimblecas_core std_module nimblecas_library nimblecas_graphics
  PRIVATE nimblecas_animation)

# ---- nimblecas.mechanics : Hamiltonian mechanics, phase space, action-angle ----
add_library(nimblecas_mechanics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mechanics PUBLIC
  FILE_SET CXX_MODULES FILES src/mechanics/mechanics.cppm)
target_sources(nimblecas_mechanics PRIVATE src/mechanics/mechanics.cpp)
target_link_libraries(nimblecas_mechanics
  PUBLIC nimblecas_expand nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.special : Abramowitz & Stegun / DLMF special functions & norms ----
add_library(nimblecas_special ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_special PUBLIC
  FILE_SET CXX_MODULES FILES src/special/special.cppm src/special/special_dd.cppm)
# Implementation units of the BL-002 catalogue completions (Code Policy Rule 72).
target_sources(nimblecas_special PRIVATE
  src/special/special.cpp
  src/special/special_real.cpp
  src/special/special_families.cpp
  src/special/special_complex.cpp
  src/special/special_classical.cpp)
target_link_libraries(nimblecas_special
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_spheroidal_functions)

# ---- nimblecas.distributions : probability distributions as values ----
add_library(nimblecas_distributions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_distributions PUBLIC
  FILE_SET CXX_MODULES FILES src/distributions/distributions.cppm src/distributions/law.cppm)
target_sources(nimblecas_distributions PRIVATE
  src/distributions/kernel.cpp
  src/distributions/law.cpp
  src/distributions/continuous.cpp
  src/distributions/discrete.cpp
  src/distributions/derived.cpp
  src/distributions/fit.cpp
  src/distributions/multivariate.cpp)
target_link_libraries(nimblecas_distributions
  PUBLIC nimblecas_rng nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special nimblecas_quadrature)

# ---- nimblecas.random_variables : expectation, conditioning, combinations and limits ----
add_library(nimblecas_random_variables ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_random_variables PUBLIC
  FILE_SET CXX_MODULES FILES src/random_variables/random_variables.cppm)
target_sources(nimblecas_random_variables PRIVATE
  FILE_SET random_variables_internal TYPE CXX_MODULES FILES src/random_variables/numeric.cppm)
target_sources(nimblecas_random_variables PRIVATE
  src/random_variables/exact.cpp
  src/random_variables/symbolic.cpp
  src/random_variables/events.cpp
  src/random_variables/combine.cpp
  src/random_variables/transforms.cpp)
target_link_libraries(nimblecas_random_variables
  PUBLIC nimblecas_distributions nimblecas_bigrational nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_quadrature nimblecas_expand nimblecas_simplify)

# ---- nimblecas.processes : laws and simulated paths of stochastic processes ----
add_library(nimblecas_processes ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_processes PUBLIC
  FILE_SET CXX_MODULES FILES src/processes/processes.cppm)
target_sources(nimblecas_processes PRIVATE
  FILE_SET processes_internal TYPE CXX_MODULES FILES src/processes/tools.cppm)
target_sources(nimblecas_processes PRIVATE
  src/processes/counting.cpp
  src/processes/walks.cpp
  src/processes/diffusion.cpp
  src/processes/gaussian.cpp
  src/processes/queues.cpp
  src/processes/levy.cpp)
target_link_libraries(nimblecas_processes
  PUBLIC nimblecas_distributions nimblecas_rng nimblecas_core std_module
  PRIVATE nimblecas_random_variables nimblecas_quadrature nimblecas_special)

# ---- nimblecas.fractional : Mittag-Leffler, fractional integrals, derivatives and IVPs ----
add_library(nimblecas_fractional ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fractional PUBLIC
  FILE_SET CXX_MODULES FILES src/fractional/fractional.cppm)
target_sources(nimblecas_fractional PRIVATE
  FILE_SET fractional_internal TYPE CXX_MODULES FILES src/fractional/gamma.cppm)
target_sources(nimblecas_fractional PRIVATE
  src/fractional/gamma.cpp
  src/fractional/mittag_leffler.cpp
  src/fractional/power_sum.cpp
  src/fractional/operators.cpp)
target_link_libraries(nimblecas_fractional
  PUBLIC nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_doubledouble)

# ---- nimblecas.astrodynamics : numerical two-body astrodynamics and mission geometry ----
add_library(nimblecas_astrodynamics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_astrodynamics PUBLIC
  FILE_SET CXX_MODULES FILES src/astrodynamics/astrodynamics.cppm)
target_sources(nimblecas_astrodynamics PRIVATE
  src/astrodynamics/kepler.cpp
  src/astrodynamics/mission.cpp)
target_link_libraries(nimblecas_astrodynamics PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.astro_time : time scales, frames and low-precision ephemerides ----
add_library(nimblecas_astro_time ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_astro_time PUBLIC
  FILE_SET CXX_MODULES FILES src/astro_time/astro_time.cppm)
target_sources(nimblecas_astro_time PRIVATE
  src/astro_time/data.cpp
  src/astro_time/time.cpp
  src/astro_time/ephemeris.cpp)
target_link_libraries(nimblecas_astro_time PUBLIC nimblecas_astrodynamics nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.orbit_perturbations : perturbing forces, element rates, lifetime and SGP4 ----
add_library(nimblecas_orbit_perturbations ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_orbit_perturbations PUBLIC
  FILE_SET CXX_MODULES FILES src/orbit_perturbations/orbit_perturbations.cppm)
target_sources(nimblecas_orbit_perturbations PRIVATE
  src/orbit_perturbations/forces.cpp
  src/orbit_perturbations/propagation.cpp
  src/orbit_perturbations/sgp4.cpp)
target_link_libraries(nimblecas_orbit_perturbations
  PUBLIC nimblecas_astrodynamics nimblecas_odesolve nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.orbit_determination : initial orbits, least squares and filtering ----
add_library(nimblecas_orbit_determination ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_orbit_determination PUBLIC
  FILE_SET CXX_MODULES FILES src/orbit_determination/orbit_determination.cppm)
target_sources(nimblecas_orbit_determination PRIVATE
  src/orbit_determination/orbit_determination.cpp)
target_link_libraries(nimblecas_orbit_determination
  PUBLIC nimblecas_astrodynamics nimblecas_kalman nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.three_body : restricted problem, periodic orbits, N bodies, Hill ----
add_library(nimblecas_three_body ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_three_body PUBLIC
  FILE_SET CXX_MODULES FILES src/three_body/three_body.cppm)
target_sources(nimblecas_three_body PRIVATE src/three_body/three_body.cpp)
target_link_libraries(nimblecas_three_body
  PUBLIC nimblecas_astrodynamics nimblecas_odesolve nimblecas_core std_module)

# ---- nimblecas.regularisation : KS, Levi-Civita and Sundman variables ----
add_library(nimblecas_regularisation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_regularisation PUBLIC
  FILE_SET CXX_MODULES FILES src/regularisation/regularisation.cppm)
target_sources(nimblecas_regularisation PRIVATE src/regularisation/regularisation.cpp)
target_link_libraries(nimblecas_regularisation
  PUBLIC nimblecas_orbit_perturbations nimblecas_odesolve nimblecas_core std_module)

add_executable(regularisation_tests tests/regularisation_tests.cpp)
target_link_libraries(regularisation_tests
  PRIVATE nimblecas_regularisation nimblecas_testing std_module)
add_test(NAME regularisation_tests COMMAND regularisation_tests)

# ---- nimblecas.orbit_families : multiple shooting, family continuation, invariant tori, manifold connections ----
add_library(nimblecas_orbit_families ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_orbit_families PUBLIC
  FILE_SET CXX_MODULES FILES src/orbit_families/orbit_families.cppm)
target_sources(nimblecas_orbit_families PRIVATE src/orbit_families/orbit_families.cpp)
target_link_libraries(nimblecas_orbit_families
  PUBLIC nimblecas_three_body nimblecas_bifurcation nimblecas_nlsolve nimblecas_floquet nimblecas_eigensolve nimblecas_symbolic nimblecas_odesolve nimblecas_railway nimblecas_core std_module)

add_executable(orbit_families_tests tests/orbit_families_tests.cpp)
target_link_libraries(orbit_families_tests
  PRIVATE nimblecas_orbit_families nimblecas_testing std_module)
add_test(NAME orbit_families_tests COMMAND orbit_families_tests)

# ---- nimblecas.low_thrust : Q-law and minimum-energy collocation ----
add_library(nimblecas_low_thrust ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_low_thrust PUBLIC
  FILE_SET CXX_MODULES FILES src/low_thrust/low_thrust.cppm)
target_sources(nimblecas_low_thrust PRIVATE src/low_thrust/low_thrust.cpp)
target_link_libraries(nimblecas_low_thrust
  PUBLIC nimblecas_astrodynamics nimblecas_odesolve nimblecas_collocation nimblecas_quadrature nimblecas_eigensolve nimblecas_railway nimblecas_core std_module)

add_executable(low_thrust_tests tests/low_thrust_tests.cpp)
target_link_libraries(low_thrust_tests
  PRIVATE nimblecas_low_thrust nimblecas_testing std_module)
add_test(NAME low_thrust_tests COMMAND low_thrust_tests)

# ---- nimblecas.celestial : symbolic celestial mechanics / astrodynamics (composes the engine) ----
add_library(nimblecas_celestial ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_celestial PUBLIC
  FILE_SET CXX_MODULES FILES src/celestial/celestial.cppm)
target_sources(nimblecas_celestial PRIVATE src/celestial/celestial.cpp)
target_link_libraries(nimblecas_celestial
  PUBLIC nimblecas_mechanics nimblecas_dynamics nimblecas_algnum nimblecas_factor nimblecas_roots
         nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_matexp
         nimblecas_matrix nimblecas_tensor nimblecas_series nimblecas_vectorcalc nimblecas_latex
         nimblecas_powerseries nimblecas_expand nimblecas_diff nimblecas_simplify
         nimblecas_symbolic nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.calcvar : calculus of variations (Euler-Lagrange, Beltrami, constraints) ----
add_library(nimblecas_calcvar ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_calcvar PUBLIC
  FILE_SET CXX_MODULES FILES src/calcvar/calcvar.cppm)
target_sources(nimblecas_calcvar PRIVATE src/calcvar/calcvar.cpp)
target_link_libraries(nimblecas_calcvar
  PUBLIC nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_cache
         nimblecas_parallel nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.graphics : scenes of primitives as SVG, PNG, PDF and TikZ, without a library ----
add_library(nimblecas_graphics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graphics PUBLIC
  FILE_SET CXX_MODULES FILES src/graphics/graphics.cppm)
target_sources(nimblecas_graphics PRIVATE
  src/graphics/font.cpp src/graphics/scene.cpp src/graphics/raster.cpp src/graphics/pdf.cpp)
target_link_libraries(nimblecas_graphics PUBLIC nimblecas_railway nimblecas_core std_module)
# Readers of SVG, PNG, PDF and TikZ, shared by the tests of the renderers.
add_library(nimblecas_render_checks STATIC)
target_sources(nimblecas_render_checks PUBLIC FILE_SET CXX_MODULES FILES tests/support/render_checks.cppm)
target_sources(nimblecas_render_checks PRIVATE tests/support/render_checks.cpp)
target_link_libraries(nimblecas_render_checks PUBLIC std_module)

add_executable(graphics_tests tests/graphics_tests.cpp)
target_link_libraries(graphics_tests PRIVATE nimblecas_graphics nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME graphics_tests COMMAND graphics_tests)

# ---- nimblecas.animation : figures that move, as animated SVG and PNG ----
add_library(nimblecas_animation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_animation PUBLIC
  FILE_SET CXX_MODULES FILES src/animation/animation.cppm)
target_sources(nimblecas_animation PRIVATE src/animation/animation.cpp)
target_link_libraries(nimblecas_animation
  PUBLIC nimblecas_graphics nimblecas_core std_module
  PRIVATE nimblecas_railway)
add_executable(animation_tests tests/animation_tests.cpp)
target_link_libraries(animation_tests
  PRIVATE nimblecas_animation nimblecas_plot nimblecas_graphics nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME animation_tests COMMAND animation_tests)

# ---- nimblecas.plot : charts and function plots as graphics scenes ----
add_library(nimblecas_plot ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_plot PUBLIC
  FILE_SET CXX_MODULES FILES src/plot/plot.cppm)
target_sources(nimblecas_plot PRIVATE
  src/plot/scale.cpp src/plot/sample.cpp src/plot/render.cpp)
target_link_libraries(nimblecas_plot PUBLIC nimblecas_graphics nimblecas_railway nimblecas_core std_module)
add_executable(plot_tests tests/plot_tests.cpp)
target_link_libraries(plot_tests
  PRIVATE nimblecas_plot nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME plot_tests COMMAND plot_tests)

# ---- nimblecas.space_plot : plots and charts in space, with hidden surfaces ----
add_library(nimblecas_space_plot ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_space_plot PUBLIC
  FILE_SET CXX_MODULES FILES src/space_plot/space_plot.cppm
  src/space_plot/solids.cppm)
target_sources(nimblecas_space_plot PRIVATE src/space_plot/solids.cpp)
target_sources(nimblecas_space_plot PRIVATE
  src/space_plot/mesh.cpp src/space_plot/layers.cpp src/space_plot/charts.cpp src/space_plot/picture.cpp
  src/space_plot/visibility.cpp src/space_plot/paint.cpp)
target_link_libraries(nimblecas_space_plot
  PUBLIC nimblecas_plot nimblecas_graphics nimblecas_polyhedra nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_root_sums nimblecas_computational_geometry nimblecas_dense_solvers nimblecas_statbase)
add_executable(space_plot_tests tests/space_plot_tests.cpp)
target_link_libraries(space_plot_tests
  PRIVATE nimblecas_space_plot nimblecas_plot nimblecas_graphics nimblecas_polyhedra nimblecas_render_checks nimblecas_core
          nimblecas_testing std_module)
add_test(NAME space_plot_tests COMMAND space_plot_tests)

# ---- nimblecas.charts : charts of data, samples, times and words ----
add_library(nimblecas_charts ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_charts PUBLIC
  FILE_SET CXX_MODULES FILES src/charts/charts.cppm)
target_sources(nimblecas_charts PRIVATE
  src/charts/parts.cpp src/charts/bars.cpp src/charts/shapes.cpp src/charts/statistics.cpp src/charts/time.cpp
  src/charts/words.cpp)
target_link_libraries(nimblecas_charts
  PUBLIC nimblecas_plot nimblecas_graphics nimblecas_multivariate nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_dense_solvers nimblecas_statbase nimblecas_nonparametric nimblecas_special nimblecas_spectra)
add_executable(charts_tests tests/charts_tests.cpp)
target_link_libraries(charts_tests
  PRIVATE nimblecas_charts nimblecas_plot nimblecas_graphics nimblecas_multivariate nimblecas_statbase nimblecas_render_checks
          nimblecas_core nimblecas_testing std_module)
add_test(NAME charts_tests COMMAND charts_tests)

# ---- nimblecas.control_plots : Bode, Nyquist, Nichols, root locus and pole-zero plots ----
add_library(nimblecas_control_plots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_control_plots PUBLIC
  FILE_SET CXX_MODULES FILES src/control_plots/control_plots.cppm)
target_sources(nimblecas_control_plots PRIVATE src/control_plots/control_plots.cpp)
target_link_libraries(nimblecas_control_plots
  PUBLIC nimblecas_linear_systems nimblecas_plot nimblecas_graphics nimblecas_core std_module
  PRIVATE nimblecas_railway)
add_executable(control_plots_tests tests/control_plots_tests.cpp)
target_link_libraries(control_plots_tests
  PRIVATE nimblecas_control_plots nimblecas_linear_systems nimblecas_plot nimblecas_graphics nimblecas_render_checks nimblecas_core
          nimblecas_testing std_module)
add_test(NAME control_plots_tests COMMAND control_plots_tests)

# ---- nimblecas.field_plots : vector fields of the plane and functions of a complex variable ----
add_library(nimblecas_field_plots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_field_plots PUBLIC
  FILE_SET CXX_MODULES FILES src/field_plots/field_plots.cppm)
target_sources(nimblecas_field_plots PRIVATE src/field_plots/fields.cpp src/field_plots/complex.cpp)
target_link_libraries(nimblecas_field_plots
  PUBLIC nimblecas_plot nimblecas_graphics nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rng nimblecas_fractals nimblecas_planar_systems)
add_executable(field_plots_tests tests/field_plots_tests.cpp)
target_link_libraries(field_plots_tests
  PRIVATE nimblecas_field_plots nimblecas_plot nimblecas_graphics nimblecas_render_checks nimblecas_core nimblecas_testing
          std_module)
add_test(NAME field_plots_tests COMMAND field_plots_tests)

# ---- nimblecas.diagram : graphs, figures and charts of relations as graphics scenes ----
add_library(nimblecas_diagram ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_diagram PUBLIC
  FILE_SET CXX_MODULES FILES src/diagram/diagram.cppm)
target_sources(nimblecas_diagram PRIVATE
  src/diagram/layout.cpp src/diagram/planar.cpp src/diagram/figures.cpp)
target_link_libraries(nimblecas_diagram
  PUBLIC nimblecas_graphics nimblecas_graph nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_planar_graphs)
add_executable(diagram_tests tests/diagram_tests.cpp)
target_link_libraries(diagram_tests
  PRIVATE nimblecas_diagram nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME diagram_tests COMMAND diagram_tests)

# ---- nimblecas.knot_diagrams : knots and links drawn from their planar diagrams ----
add_library(nimblecas_knot_diagrams ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_knot_diagrams PUBLIC
  FILE_SET CXX_MODULES FILES src/knot_diagrams/knot_diagrams.cppm)
target_sources(nimblecas_knot_diagrams PRIVATE src/knot_diagrams/knot_diagrams.cpp)
target_link_libraries(nimblecas_knot_diagrams
  PUBLIC nimblecas_knots nimblecas_graphics nimblecas_core std_module
  PRIVATE nimblecas_graph nimblecas_planar_graphs nimblecas_railway)
add_library(nimblecas_link_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_link_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/link_arguments/link_arguments.cppm)
target_sources(nimblecas_link_arguments PRIVATE src/link_arguments/link_arguments.cpp)
target_link_libraries(nimblecas_link_arguments
  PUBLIC nimblecas_library nimblecas_knots std_module
  PRIVATE nimblecas_core)
add_executable(knot_diagrams_tests tests/knot_diagrams_tests.cpp)
target_link_libraries(knot_diagrams_tests
  PRIVATE nimblecas_knot_diagrams nimblecas_link_arguments nimblecas_library nimblecas_knots nimblecas_bigint nimblecas_graphics
          nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME knot_diagrams_tests COMMAND knot_diagrams_tests)

# ---- nimblecas.phase_diagrams : pure substances and mixtures of two ----
add_library(nimblecas_phase_diagrams ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_phase_diagrams PUBLIC
  FILE_SET CXX_MODULES FILES src/phase_diagrams/phase_diagrams.cppm)
target_sources(nimblecas_phase_diagrams PRIVATE src/phase_diagrams/phase_diagrams.cpp)
target_link_libraries(nimblecas_phase_diagrams
  PUBLIC nimblecas_plot nimblecas_graphics nimblecas_core std_module
  PRIVATE nimblecas_railway)
add_executable(phase_diagrams_tests tests/phase_diagrams_tests.cpp)
target_link_libraries(phase_diagrams_tests
  PRIVATE nimblecas_phase_diagrams nimblecas_plot nimblecas_graphics nimblecas_render_checks nimblecas_core nimblecas_testing std_module)
add_test(NAME phase_diagrams_tests COMMAND phase_diagrams_tests)

# ---- nimblecas.draw : plots and diagrams with plain arguments, for text to call ----
add_library(nimblecas_draw ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_draw PUBLIC
  FILE_SET CXX_MODULES FILES src/draw/draw.cppm)
target_sources(nimblecas_draw PRIVATE src/draw/draw.cpp)
target_link_libraries(nimblecas_draw
  PUBLIC nimblecas_plot nimblecas_space_plot nimblecas_diagram nimblecas_graphics nimblecas_graph nimblecas_matrix nimblecas_symbolic
         nimblecas_core std_module
  PRIVATE nimblecas_evalnum nimblecas_ratpoly)
add_executable(draw_tests tests/draw_tests.cpp)
target_link_libraries(draw_tests
  PRIVATE nimblecas_draw nimblecas_render_checks nimblecas_reader nimblecas_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME draw_tests COMMAND draw_tests)

# ---- nimblecas.svgplot : in-core standalone SVG-string plotter (visualization) ----
add_library(nimblecas_svgplot ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_svgplot PUBLIC
  FILE_SET CXX_MODULES FILES src/svgplot/svgplot.cppm)
target_sources(nimblecas_svgplot PRIVATE src/svgplot/svgplot.cpp)
target_link_libraries(nimblecas_svgplot PUBLIC nimblecas_core std_module)

# ---- nimblecas.latex : Expr -> LaTeX exporter (§7.12) ----
add_library(nimblecas_latex ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_latex PUBLIC
  FILE_SET CXX_MODULES FILES src/latex/latex.cppm)
target_sources(nimblecas_latex PRIVATE src/latex/latex.cpp)
target_link_libraries(nimblecas_latex
  PUBLIC nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.evalnum : numeric (double) evaluation of a symbolic Expr ----
add_library(nimblecas_evalnum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_evalnum PUBLIC
  FILE_SET CXX_MODULES FILES src/evalnum/evalnum.cppm)
target_sources(nimblecas_evalnum PRIVATE src/evalnum/evalnum.cpp)
target_link_libraries(nimblecas_evalnum
  PUBLIC nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_railway)

# ---- nimblecas.webexport : JSON export bridge for the WebGPU/WASM front-end ----
add_library(nimblecas_webexport ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_webexport PUBLIC
  FILE_SET CXX_MODULES FILES src/webexport/webexport.cppm)
target_sources(nimblecas_webexport PRIVATE src/webexport/webexport.cpp)
target_link_libraries(nimblecas_webexport
  PUBLIC nimblecas_latex nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.series : Taylor series via the diff engine (§7.3) ----
add_library(nimblecas_series ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_series PUBLIC
  FILE_SET CXX_MODULES FILES src/series/series.cppm)
target_sources(nimblecas_series PRIVATE src/series/series.cpp)
target_link_libraries(nimblecas_series
  PUBLIC nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.laplace : table-driven symbolic Laplace transform (§7.6) ----
add_library(nimblecas_laplace ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_laplace PUBLIC
  FILE_SET CXX_MODULES FILES src/laplace/laplace.cppm)
target_sources(nimblecas_laplace PRIVATE src/laplace/laplace.cpp)
target_link_libraries(nimblecas_laplace
  PUBLIC nimblecas_pfd nimblecas_ratpoly nimblecas_simplify nimblecas_symbolic
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_expression_ratio nimblecas_rational_tools)

# ---- nimblecas.ztransform : symbolic unilateral Z-transform & rational inverse ----
add_library(nimblecas_ztransform ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ztransform PUBLIC
  FILE_SET CXX_MODULES FILES src/ztransform/ztransform.cppm)
target_sources(nimblecas_ztransform PRIVATE src/ztransform/ztransform.cpp)
target_link_libraries(nimblecas_ztransform
  PUBLIC nimblecas_pfd nimblecas_ratpoly nimblecas_simplify nimblecas_symbolic
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_expression_ratio nimblecas_rational_tools)

# ---- nimblecas.kalman : Linear KF, Extended KF (EKF), Unscented KF (UKF) ----
add_library(nimblecas_kalman ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_kalman PUBLIC
  FILE_SET CXX_MODULES FILES src/kalman/kalman.cppm)
target_sources(nimblecas_kalman PRIVATE src/kalman/kalman.cpp)
target_link_libraries(nimblecas_kalman
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.dsp : windowed FIR, bilinear Butterworth/Chebyshev-I IIR, freqz ----
add_library(nimblecas_dsp ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dsp PUBLIC
  FILE_SET CXX_MODULES FILES src/dsp/dsp.cppm)
target_sources(nimblecas_dsp PRIVATE src/dsp/dsp.cpp)
target_link_libraries(nimblecas_dsp
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.jit : Flat Polish Notation bytecode compiler & evaluator (ROADMAP §5) ----
add_library(nimblecas_jit ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_jit PUBLIC
  FILE_SET CXX_MODULES FILES src/jit/jit.cppm)
target_sources(nimblecas_jit PRIVATE src/jit/jit.cpp)
target_link_libraries(nimblecas_jit
  PUBLIC nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.testing : internal test framework (Rule 39 — no GTest/Catch2) ----
add_library(nimblecas_testing STATIC)
target_sources(nimblecas_testing PUBLIC
  FILE_SET CXX_MODULES FILES src/testing/testing.cppm)
# With nimblecas.railway for every test program, which chains the results that it checks.
target_link_libraries(nimblecas_testing PUBLIC nimblecas_railway std_module)

# ---- nimblecas.fuzz : internal fuzz tester (Rule 76) ----
add_library(nimblecas_fuzz STATIC)
target_sources(nimblecas_fuzz PUBLIC
  FILE_SET CXX_MODULES FILES src/testing/fuzz.cppm)
target_sources(nimblecas_fuzz PRIVATE src/testing/fuzz.cpp)
target_link_libraries(nimblecas_fuzz PUBLIC nimblecas_testing nimblecas_core std_module)

# ---- nimblecas.numeigen : numeric all-eigenvalue solver (structure-aware QR/Jacobi) (§7.2) ----
add_library(nimblecas_numeigen ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numeigen PUBLIC
  FILE_SET CXX_MODULES FILES src/numeigen/numeigen.cppm)
target_sources(nimblecas_numeigen PRIVATE src/numeigen/numeigen.cpp)
target_link_libraries(nimblecas_numeigen
  PUBLIC nimblecas_qrschur nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.solve : exact closed-form roots (radicals ≤ quartic) + companion eigenvalues (§7.21) ----
add_library(nimblecas_solve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_solve PUBLIC
  FILE_SET CXX_MODULES FILES src/solve/solve.cppm)
target_sources(nimblecas_solve PRIVATE src/solve/solve.cpp)
target_link_libraries(nimblecas_solve
  PUBLIC nimblecas_factor nimblecas_numeigen nimblecas_roots nimblecas_symbolic
         nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.ipm : primal–dual interior-point LP (Mehrotra, numerical) (§7.22) ----
add_library(nimblecas_ipm ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ipm PUBLIC
  FILE_SET CXX_MODULES FILES src/ipm/ipm.cppm)
target_sources(nimblecas_ipm PRIVATE src/ipm/ipm.cpp)
target_link_libraries(nimblecas_ipm
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.singpert : singular perturbation, matched asymptotic expansions (§7.4) ----
add_library(nimblecas_singpert ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_singpert PUBLIC
  FILE_SET CXX_MODULES FILES src/singpert/singpert.cppm)
target_sources(nimblecas_singpert PRIVATE src/singpert/singpert.cpp)
target_link_libraries(nimblecas_singpert
  PUBLIC nimblecas_symbolic nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.probdist : distribution catalog, MGF/PGF, moments, cumulants, tail bounds (§7.7) ----
add_library(nimblecas_probdist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_probdist PUBLIC
  FILE_SET CXX_MODULES FILES src/probdist/probdist.cppm)
target_sources(nimblecas_probdist PRIVATE src/probdist/probdist.cpp)
target_link_libraries(nimblecas_probdist
  PUBLIC nimblecas_simplify nimblecas_diff nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_railway)

# ---- nimblecas.expand : algebraic expansion of an Expr (distribute + multinomial) (§7.20) ----
add_library(nimblecas_expand ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_expand PUBLIC
  FILE_SET CXX_MODULES FILES src/expand/expand.cppm)
target_sources(nimblecas_expand PRIVATE src/expand/expand.cpp)
target_link_libraries(nimblecas_expand
  PUBLIC nimblecas_simplify nimblecas_combinatorics nimblecas_symbolic nimblecas_core std_module)

# ---- nimblecas.factor : exact factorization over Q (Yun + Kronecker) (§7.17/§7.21) ----
add_library(nimblecas_factor ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_factor PUBLIC
  FILE_SET CXX_MODULES FILES src/factor/factor.cppm)
target_sources(nimblecas_factor PRIVATE src/factor/factor.cpp)
target_link_libraries(nimblecas_factor
  PUBLIC nimblecas_bigfactor nimblecas_bigratpoly nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.statinfer : inferential statistics & regression (OLS/ridge/WLS, R²) (§7.7.5) ----
add_library(nimblecas_statinfer ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_statinfer PUBLIC
  FILE_SET CXX_MODULES FILES src/statinfer/statinfer.cppm)
target_sources(nimblecas_statinfer PRIVATE src/statinfer/statinfer.cpp)
target_link_libraries(nimblecas_statinfer
  PUBLIC nimblecas_stats nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.statbase : real matrices, sample summaries and tail probabilities ----
add_library(nimblecas_statbase ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_statbase PUBLIC
  FILE_SET CXX_MODULES FILES src/statbase/statbase.cppm)
target_sources(nimblecas_statbase PRIVATE src/statbase/statbase.cpp)
target_link_libraries(nimblecas_statbase
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.regression : GLMs, ANOVA, multiple comparisons, robust and penalized regression ----
add_library(nimblecas_regression ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_regression PUBLIC
  FILE_SET CXX_MODULES FILES src/regression/regression.cppm)
target_sources(nimblecas_regression PRIVATE
  src/regression/glm.cpp
  src/regression/anova.cpp
  src/regression/robust.cpp)
target_link_libraries(nimblecas_regression
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rng nimblecas_special)

# ---- nimblecas.nonparametric : rank tests, goodness of fit, exact tests, resampling, KDE ----
add_library(nimblecas_nonparametric ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_nonparametric PUBLIC
  FILE_SET CXX_MODULES FILES src/nonparametric/nonparametric.cppm)
target_sources(nimblecas_nonparametric PRIVATE
  src/nonparametric/ranks.cpp
  src/nonparametric/fit.cpp)
target_link_libraries(nimblecas_nonparametric
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special nimblecas_rng)

# ---- nimblecas.multivariate : PCA, factor/canonical/discriminant analysis, MANOVA, clustering ----
add_library(nimblecas_multivariate ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_multivariate PUBLIC
  FILE_SET CXX_MODULES FILES src/multivariate/multivariate.cppm)
target_sources(nimblecas_multivariate PRIVATE
  src/multivariate/models.cpp
  src/multivariate/cluster.cpp)
target_link_libraries(nimblecas_multivariate
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rng)

# ---- nimblecas.robust_statistics : trimming, pairwise medians, robust scales, minimum covariance determinant ----
add_library(nimblecas_robust_statistics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_robust_statistics PUBLIC
  FILE_SET CXX_MODULES FILES src/robust_statistics/robust_statistics.cppm)
target_sources(nimblecas_robust_statistics PRIVATE
  src/robust_statistics/robust_statistics.cpp
  src/robust_statistics/covariance.cpp)
target_link_libraries(nimblecas_robust_statistics
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_statbase nimblecas_multivariate nimblecas_random_sampling nimblecas_rng
          nimblecas_special)

# ---- nimblecas.random_matrices : ensembles, Tracy-Widom, level spacing, semicircle, Marchenko-Pastur ----
add_library(nimblecas_random_matrices ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_random_matrices PUBLIC
  FILE_SET CXX_MODULES FILES src/random_matrices/random_matrices.cppm)
target_sources(nimblecas_random_matrices PRIVATE
  src/random_matrices/sampling.cpp
  src/random_matrices/laws.cpp
  src/random_matrices/determinants.cpp)
target_link_libraries(nimblecas_random_matrices
  PUBLIC nimblecas_dense_matrix nimblecas_rng nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_portable_math nimblecas_eigensolve nimblecas_statbase nimblecas_special nimblecas_quadrature nimblecas_widefloat)

# ---- nimblecas.timeseries : ARIMA, GARCH, smoothing, unit roots, VAR, decomposition ----
add_library(nimblecas_timeseries ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_timeseries PUBLIC
  FILE_SET CXX_MODULES FILES src/timeseries/timeseries.cppm)
target_sources(nimblecas_timeseries PRIVATE
  src/timeseries/series.cpp
  src/timeseries/state.cpp)
target_link_libraries(nimblecas_timeseries
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_optimize)

# ---- nimblecas.survival : Kaplan-Meier, log-rank, Cox and parametric fits ----
add_library(nimblecas_survival ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_survival PUBLIC
  FILE_SET CXX_MODULES FILES src/survival/survival.cppm)
target_sources(nimblecas_survival PRIVATE src/survival/survival.cpp)
target_link_libraries(nimblecas_survival
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.bayes : conjugate families ----
add_library(nimblecas_bayes ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bayes PUBLIC
  FILE_SET CXX_MODULES FILES src/bayes/bayes.cppm)
target_sources(nimblecas_bayes PRIVATE src/bayes/bayes.cpp)
target_link_libraries(nimblecas_bayes
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.experiment : designs, optimal exchange and power ----
add_library(nimblecas_experiment ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_experiment PUBLIC
  FILE_SET CXX_MODULES FILES src/experiment/experiment.cppm)
target_sources(nimblecas_experiment PRIVATE src/experiment/experiment.cpp)
target_link_libraries(nimblecas_experiment
  PUBLIC nimblecas_statbase nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rng nimblecas_special)

# ---- nimblecas.symint : Expr-level symbolic integration (§7.19) ----
add_library(nimblecas_symint ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_symint PUBLIC
  FILE_SET CXX_MODULES FILES src/symint/symint.cppm)
target_sources(nimblecas_symint PRIVATE src/symint/symint.cpp)
target_sources(nimblecas_symint PRIVATE src/symint/definite.cpp)
target_link_libraries(nimblecas_symint
  PUBLIC nimblecas_integrate nimblecas_rothstein nimblecas_polyexpr nimblecas_polynomial
         nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_ratpoly
         nimblecas_core std_module
  PRIVATE nimblecas_roots nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint)

# ---- nimblecas.risch : transcendental and special-function integration, verified by differentiation ----
add_library(nimblecas_risch ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_risch PUBLIC
  FILE_SET CXX_MODULES FILES src/risch/risch.cppm)
target_sources(nimblecas_risch PRIVATE src/risch/risch.cpp)
target_link_libraries(nimblecas_risch
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_simplify nimblecas_diff nimblecas_expr_operators nimblecas_symint
          nimblecas_rewrite nimblecas_zero_test nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly
          nimblecas_ratpoly nimblecas_integrate nimblecas_rothstein nimblecas_algnum nimblecas_algpoly)
add_executable(risch_tests tests/risch_tests.cpp)
target_link_libraries(risch_tests
  PRIVATE nimblecas_risch nimblecas_symint nimblecas_diff nimblecas_expr_operators nimblecas_expr_points nimblecas_simplify
          nimblecas_symbolic nimblecas_reader nimblecas_evalnum nimblecas_core nimblecas_testing std_module)
add_test(NAME risch_tests COMMAND risch_tests)

# ---- nimblecas.kronprod : Kronecker/direct/Hadamard products, vec/unvec (§7.2) ----
add_library(nimblecas_kronprod ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_kronprod PUBLIC
  FILE_SET CXX_MODULES FILES src/kronprod/kronprod.cppm)
target_sources(nimblecas_kronprod PRIVATE src/kronprod/kronprod.cpp)
target_link_libraries(nimblecas_kronprod
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.qrschur : QR decomposition + real Schur form (§7.2) ----
add_library(nimblecas_qrschur ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_qrschur PUBLIC
  FILE_SET CXX_MODULES FILES src/qrschur/qrschur.cppm)
target_sources(nimblecas_qrschur PRIVATE src/qrschur/qrschur.cpp)
target_link_libraries(nimblecas_qrschur
  PUBLIC nimblecas_matrix nimblecas_ratpoly nimblecas_core std_module)

# ---- nimblecas.cheigen : numeric eigenvalues of complex matrices (§7.2) ----
add_library(nimblecas_cheigen ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cheigen PUBLIC
  FILE_SET CXX_MODULES FILES src/cheigen/cheigen.cppm)
target_sources(nimblecas_cheigen PRIVATE src/cheigen/cheigen.cpp)
target_link_libraries(nimblecas_cheigen
  PUBLIC nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly
         nimblecas_core std_module
  PRIVATE nimblecas_eigensolve)

# ---- nimblecas.laurent : truncated Laurent series over Q (§7) ----
add_library(nimblecas_laurent ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_laurent PUBLIC
  FILE_SET CXX_MODULES FILES src/laurent/laurent.cppm)
target_sources(nimblecas_laurent PRIVATE src/laurent/laurent.cpp)
target_link_libraries(nimblecas_laurent
  PUBLIC nimblecas_powerseries nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.contfrac : continued fractions + Viskovatov (§7) ----
add_library(nimblecas_contfrac ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_contfrac PUBLIC
  FILE_SET CXX_MODULES FILES src/contfrac/contfrac.cppm)
target_sources(nimblecas_contfrac PRIVATE src/contfrac/contfrac.cpp)
target_link_libraries(nimblecas_contfrac
  PUBLIC nimblecas_bigratpoly nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.hyptest : hypothesis tests + MLE (score/Fisher) (§7.7) ----
add_library(nimblecas_hyptest ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hyptest PUBLIC
  FILE_SET CXX_MODULES FILES src/hyptest/hyptest.cppm)
target_sources(nimblecas_hyptest PRIVATE src/hyptest/hyptest.cpp)
target_link_libraries(nimblecas_hyptest
  PUBLIC nimblecas_statinfer nimblecas_probdist nimblecas_diff nimblecas_simplify
         nimblecas_stats nimblecas_matrix nimblecas_symbolic nimblecas_ratpoly
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_tools)

# ---- nimblecas.pdeham : PDE homotopy analysis method, h-bar deformation (§7) ----
add_library(nimblecas_pdeham ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pdeham PUBLIC
  FILE_SET CXX_MODULES FILES src/pdeham/pdeham.cppm)
target_sources(nimblecas_pdeham PRIVATE src/pdeham/pdeham.cpp)
target_link_libraries(nimblecas_pdeham
  PUBLIC nimblecas_expand nimblecas_diff nimblecas_simplify nimblecas_symbolic
         nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.frobenius : rational (Frobenius) canonical form over Q (§7.2) ----
add_library(nimblecas_frobenius ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_frobenius PUBLIC
  FILE_SET CXX_MODULES FILES src/frobenius/frobenius.cppm)
target_sources(nimblecas_frobenius PRIVATE src/frobenius/frobenius.cpp)
target_link_libraries(nimblecas_frobenius
  PUBLIC nimblecas_bigfrobenius nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.algnum : simple algebraic extension field Q(alpha)=Q[x]/(m) (§7.1/§7.2) ----
add_library(nimblecas_algnum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_algnum PUBLIC
  FILE_SET CXX_MODULES FILES src/algnum/algnum.cppm)
target_sources(nimblecas_algnum PRIVATE src/algnum/algnum.cpp)
target_link_libraries(nimblecas_algnum
  PUBLIC nimblecas_factor nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
         nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.algpoly : dense univariate polynomials over Q(alpha) (§7 substrate) ----
add_library(nimblecas_algpoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_algpoly PUBLIC
  FILE_SET CXX_MODULES FILES src/algpoly/algpoly.cppm)
target_sources(nimblecas_algpoly PRIVATE src/algpoly/algpoly.cpp)
target_link_libraries(nimblecas_algpoly
  PUBLIC nimblecas_algnum nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.svd : numeric thin SVD (one-sided Jacobi) + polar; exact sigma^2 slice ----
add_library(nimblecas_svd ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_svd PUBLIC
  FILE_SET CXX_MODULES FILES src/svd/svd.cppm)
target_sources(nimblecas_svd PRIVATE src/svd/svd.cpp)
target_sources(nimblecas_svd PRIVATE src/svd/svd_norms.cpp)
target_link_libraries(nimblecas_svd
  PUBLIC nimblecas_eigensolve nimblecas_eigen nimblecas_matrix nimblecas_ratpoly nimblecas_core
         std_module)

# ---- nimblecas.taskdag : deterministic single-node task-DAG scheduler (NOT distributed) ----
add_library(nimblecas_taskdag ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_taskdag PUBLIC
  FILE_SET CXX_MODULES FILES src/taskdag/taskdag.cppm)
target_sources(nimblecas_taskdag PRIVATE src/taskdag/taskdag.cpp)
target_link_libraries(nimblecas_taskdag
  PUBLIC nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.taskdag_sched : cost-aware task scheduling & deterministic ordering ----
add_library(nimblecas_taskdag_sched ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_taskdag_sched PUBLIC
  FILE_SET CXX_MODULES FILES src/taskdag_sched/taskdag_sched.cppm)
target_sources(nimblecas_taskdag_sched PRIVATE src/taskdag_sched/taskdag_sched.cpp)
target_link_libraries(nimblecas_taskdag_sched
  PUBLIC nimblecas_taskdag nimblecas_parallel nimblecas_core std_module)

# ---- nimblecas.memo_dist : content-addressed distributed memoization (hash-consing) ----
add_library(nimblecas_memo_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_memo_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/memo_dist/memo_dist.cppm)
target_sources(nimblecas_memo_dist PRIVATE src/memo_dist/memo_dist.cpp)
target_link_libraries(nimblecas_memo_dist
  PUBLIC nimblecas_taskdag nimblecas_core std_module)

# ---- nimblecas.taskdag_sgee : SGEE distributed task-DAG backend (C++23 module ABI) ----
option(NIMBLECAS_SGEE "Enable the SGEE distributed taskdag backend" OFF)
option(NIMBLECAS_SGEE_GRPC "Enable the cross-process gRPC SGEE distributed backend" OFF)
set(NIMBLECAS_SGEE_ROOT "" CACHE PATH "Root of a built StochasticGraphExecutionEngine")
set(NIMBLECAS_SGEE_PREFIX "${NIMBLECAS_SGEE_ROOT}/install" CACHE PATH
  "Where that StochasticGraphExecutionEngine is installed")

add_library(nimblecas_taskdag_sgee ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_taskdag_sgee PUBLIC
  FILE_SET CXX_MODULES FILES src/taskdag_sgee/taskdag_sgee.cppm)
target_link_libraries(nimblecas_taskdag_sgee
  PUBLIC nimblecas_taskdag_sched nimblecas_memo_dist nimblecas_taskdag nimblecas_core std_module)

if(NIMBLECAS_SGEE OR NIMBLECAS_SGEE_GRPC)
  # The package that `cmake --install` of SGEE writes; its build tree has none.
  find_package(SGEE CONFIG HINTS "${NIMBLECAS_SGEE_PREFIX}" REQUIRED)
  # Its interfaces are compiled again here, so they need this build's std module and
  # library flags: a precompiled module with other flags cannot be imported.
  set_property(TARGET SGEE::sgee APPEND PROPERTY
    IMPORTED_CXX_MODULES_COMPILE_OPTIONS -fexperimental-library)
  set_property(TARGET SGEE::sgee APPEND PROPERTY
    IMPORTED_CXX_MODULES_LINK_LIBRARIES std_module)
  target_link_libraries(nimblecas_taskdag_sgee PUBLIC SGEE::sgee)
  get_target_property(_sgee_definitions SGEE::sgee INTERFACE_COMPILE_DEFINITIONS)
  if(NIMBLECAS_SGEE_GRPC AND NOT "SGEE_USE_GRPC" IN_LIST _sgee_definitions)
    message(FATAL_ERROR "NIMBLECAS_SGEE_GRPC needs an SGEE that was built with gRPC, and the one in "
      "${SGEE_DIR} was not: see docs/reference/taskdag_sgee.md.")
  endif()
endif()

if(NIMBLECAS_SGEE)
  target_sources(nimblecas_taskdag_sgee PRIVATE src/taskdag_sgee/sgee_backend_broker.cpp)
  target_compile_definitions(nimblecas_taskdag_sgee PUBLIC NIMBLECAS_SGEE)
else()
  target_sources(nimblecas_taskdag_sgee PRIVATE src/taskdag_sgee/sgee_backend_stub.cpp)
endif()

if(NIMBLECAS_SGEE_GRPC)
  find_package(gRPC CONFIG QUIET)
  target_sources(nimblecas_taskdag_sgee PRIVATE src/taskdag_sgee/sgee_backend_grpc.cpp)
  if(TARGET gRPC::grpc++)
    target_link_libraries(nimblecas_taskdag_sgee PRIVATE gRPC::grpc++)
  endif()
  target_compile_definitions(nimblecas_taskdag_sgee PUBLIC NIMBLECAS_SGEE_GRPC)
  set(NIMBLECAS_SGEE_GRPC_LIB_DIR "${NIMBLECAS_SGEE_ROOT}/build-grpc/lib")
else()
  target_sources(nimblecas_taskdag_sgee PRIVATE src/taskdag_sgee/sgee_grpc_backend_stub.cpp)
endif()

# ---- nimblecas.filter : Binary Fuse / XOR filters (ROADMAP §9) ----
add_library(nimblecas_filter ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_filter PUBLIC
  FILE_SET CXX_MODULES FILES src/filter/filter.cppm)
target_sources(nimblecas_filter PRIVATE src/filter/filter.cpp)
target_link_libraries(nimblecas_filter
  PUBLIC nimblecas_rng nimblecas_core std_module)

# ---- nimblecas.mvpoly : sparse multivariate polynomials over Q[x_1,...,x_n] & multivariate GCD ----
add_library(nimblecas_mvpoly ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mvpoly PUBLIC
  FILE_SET CXX_MODULES FILES src/mvpoly/mvpoly.cppm)
target_sources(nimblecas_mvpoly PRIVATE src/mvpoly/mvpoly.cpp src/mvpoly/modular_gcd.cpp src/mvpoly/packed.cpp)
target_link_libraries(nimblecas_mvpoly
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.tensor_algebra : tensor fields of any rank over Expr, and a zero test ----
add_library(nimblecas_tensor_algebra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tensor_algebra PUBLIC
  FILE_SET CXX_MODULES FILES src/tensor_algebra/tensor_algebra.cppm
  src/tensor_algebra/zero.cppm)
target_sources(nimblecas_tensor_algebra PRIVATE
  src/tensor_algebra/tensor_algebra.cpp src/tensor_algebra/zero.cpp)
target_link_libraries(nimblecas_tensor_algebra
  PUBLIC nimblecas_tensor nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_diff nimblecas_simplify nimblecas_mvpoly nimblecas_zero_test nimblecas_bigrational nimblecas_bigint)

# ---- nimblecas.diffgeom : curves and surfaces over Expr ----
add_library(nimblecas_diffgeom ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_diffgeom PUBLIC
  FILE_SET CXX_MODULES FILES src/diffgeom/diffgeom.cppm)
target_sources(nimblecas_diffgeom PRIVATE src/diffgeom/diffgeom.cpp)
target_link_libraries(nimblecas_diffgeom
  PUBLIC nimblecas_tensor_algebra nimblecas_quadrature nimblecas_tensor nimblecas_symbolic
         nimblecas_core std_module
  PRIVATE nimblecas_diff nimblecas_evalnum)
# ---- nimblecas.ball_evaluation : values of expressions with a proved bound of the error, any number of bits ----
add_library(nimblecas_ball_evaluation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_ball_evaluation PUBLIC
  FILE_SET CXX_MODULES FILES src/ball_evaluation/ball_evaluation.cppm)
target_sources(nimblecas_ball_evaluation PRIVATE src/ball_evaluation/ball_evaluation.cpp)
target_link_libraries(nimblecas_ball_evaluation
  PUBLIC nimblecas_core nimblecas_symbolic nimblecas_bigrational nimblecas_big_ball std_module
  PRIVATE nimblecas_bigint nimblecas_bigfloat)
add_executable(ball_evaluation_tests tests/ball_evaluation_tests.cpp)
target_link_libraries(ball_evaluation_tests
  PRIVATE nimblecas_ball_evaluation nimblecas_big_ball nimblecas_bigfloat nimblecas_bigrational nimblecas_bigint nimblecas_reader
          nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME ball_evaluation_tests COMMAND ball_evaluation_tests)

# ---- nimblecas.elementary_tower : expressions in a field with all relations of its generators known (Risch) ----
add_library(nimblecas_elementary_tower ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_elementary_tower PUBLIC
  FILE_SET CXX_MODULES FILES src/elementary_tower/elementary_tower.cppm)
target_sources(nimblecas_elementary_tower PRIVATE src/elementary_tower/elementary_tower.cpp)
target_link_libraries(nimblecas_elementary_tower
  PUBLIC nimblecas_core nimblecas_symbolic nimblecas_bigrational nimblecas_mvpoly std_module
  PRIVATE nimblecas_railway nimblecas_simplify nimblecas_diff nimblecas_bigint nimblecas_bigratpoly nimblecas_integers nimblecas_diophantine nimblecas_rational_null_space nimblecas_root_sums
          nimblecas_roots nimblecas_big_ball nimblecas_ball_evaluation)
add_executable(elementary_tower_tests tests/elementary_tower_tests.cpp)
target_link_libraries(elementary_tower_tests
  PRIVATE nimblecas_elementary_tower nimblecas_ball_evaluation nimblecas_big_ball nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint nimblecas_reader nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME elementary_tower_tests COMMAND elementary_tower_tests)

# ---- nimblecas.zero_test : is an expression identically 0, with a proof or the evidence ----
add_library(nimblecas_zero_test ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_zero_test PUBLIC
  FILE_SET CXX_MODULES FILES src/zero_test/zero_test.cppm)
target_sources(nimblecas_zero_test PRIVATE src/zero_test/zero_test.cpp)
target_link_libraries(nimblecas_zero_test
  PUBLIC nimblecas_core nimblecas_symbolic nimblecas_bigrational std_module
  PRIVATE nimblecas_bigint nimblecas_ball_evaluation nimblecas_elementary_tower)
add_executable(zero_test_tests tests/zero_test_tests.cpp)
target_link_libraries(zero_test_tests
  PRIVATE nimblecas_zero_test nimblecas_bigrational nimblecas_bigint nimblecas_reader nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME zero_test_tests COMMAND zero_test_tests)

# ---- nimblecas.rewrite : rational normal form, collection, selected expansion and assumptions on expressions ----
add_library(nimblecas_rewrite ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rewrite PUBLIC
  FILE_SET CXX_MODULES FILES src/rewrite/rewrite.cppm)
target_sources(nimblecas_rewrite PRIVATE src/rewrite/rewrite.cpp)
target_link_libraries(nimblecas_rewrite
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_simplify nimblecas_expand nimblecas_expr_operators nimblecas_mvpoly
          nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_bigratpoly nimblecas_pfd nimblecas_factor
          nimblecas_complex_expressions)
add_executable(rewrite_tests tests/rewrite_tests.cpp)
target_link_libraries(rewrite_tests
  PRIVATE nimblecas_rewrite nimblecas_expr_operators nimblecas_expr_points nimblecas_evalnum nimblecas_simplify
          nimblecas_complex_expressions nimblecas_symbolic nimblecas_reader nimblecas_core nimblecas_testing std_module)
add_test(NAME rewrite_tests COMMAND rewrite_tests)

# ---- nimblecas.mvresultant : coefficients, pseudo-division, subresultants and resultants in one variable ----
add_library(nimblecas_mvresultant ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mvresultant PUBLIC
  FILE_SET CXX_MODULES FILES src/mvresultant/mvresultant.cppm)
target_sources(nimblecas_mvresultant PRIVATE src/mvresultant/mvresultant.cpp)
target_link_libraries(nimblecas_mvresultant
  PUBLIC nimblecas_mvpoly nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(mvresultant_tests tests/mvresultant_tests.cpp)
target_link_libraries(mvresultant_tests
  PRIVATE nimblecas_mvresultant nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME mvresultant_tests COMMAND mvresultant_tests)

# ---- nimblecas.groebner : Groebner bases and ideal operations over Q[x_1,...,x_n] ----
add_library(nimblecas_groebner ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_groebner PUBLIC
  FILE_SET CXX_MODULES FILES src/groebner/groebner.cppm)
target_sources(nimblecas_groebner PRIVATE src/groebner/groebner.cpp)
target_link_libraries(nimblecas_groebner
  PUBLIC nimblecas_mvpoly nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational
         nimblecas_bigint nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_roots)

# ---- nimblecas.algebraic_geometry : plane curves and elliptic curves over Q and F_p ----
add_library(nimblecas_algebraic_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_algebraic_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/algebraic_geometry/algebraic_geometry.cppm)
target_sources(nimblecas_algebraic_geometry PRIVATE
  src/algebraic_geometry/algebraic_geometry.cpp)
target_link_libraries(nimblecas_algebraic_geometry
  PUBLIC nimblecas_groebner nimblecas_mvpoly nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_numbertheory nimblecas_bigint)

# ---- nimblecas.modgcd : distributed modular polynomial GCD math core (Brown's GCD for Z[x]) ----
add_library(nimblecas_modgcd ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_modgcd PUBLIC
  FILE_SET CXX_MODULES FILES src/modgcd/modgcd.cppm)
target_sources(nimblecas_modgcd PRIVATE src/modgcd/modgcd.cpp)
target_link_libraries(nimblecas_modgcd
  PUBLIC nimblecas_polynomial nimblecas_numbertheory nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.modgcd_dist : distributed modular polynomial GCD driver ----
add_library(nimblecas_modgcd_dist ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_modgcd_dist PUBLIC
  FILE_SET CXX_MODULES FILES src/modgcd_dist/modgcd_dist.cppm)
target_sources(nimblecas_modgcd_dist PRIVATE src/modgcd_dist/modgcd_dist.cpp)
target_link_libraries(nimblecas_modgcd_dist
  PUBLIC nimblecas_modgcd nimblecas_taskdag nimblecas_polynomial nimblecas_numbertheory
         nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.field_tower : factoring over number fields and adjoining roots, for both kinds of numbers ----
add_library(nimblecas_field_tower ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_field_tower PUBLIC
  FILE_SET CXX_MODULES FILES src/field_tower/field_tower.cppm)
target_link_libraries(nimblecas_field_tower PUBLIC nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.splitfield : Trager factorization / root adjunction / splitting fields ----
add_library(nimblecas_splitfield ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_splitfield PUBLIC
  FILE_SET CXX_MODULES FILES src/splitfield/splitfield.cppm)
target_sources(nimblecas_splitfield PRIVATE src/splitfield/splitfield.cpp)
target_link_libraries(nimblecas_splitfield
  PUBLIC nimblecas_algnum nimblecas_algpoly nimblecas_factor nimblecas_resultant
         nimblecas_frobenius nimblecas_matrix nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_field_tower)

# ---- nimblecas.jordan : Jordan canonical form A = P J P^-1, over Q and over Q(alpha) (§7.2) ----
add_library(nimblecas_jordan ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_jordan PUBLIC
  FILE_SET CXX_MODULES FILES src/jordan/jordan.cppm)
target_sources(nimblecas_jordan PRIVATE src/jordan/jordan.cpp)
target_link_libraries(nimblecas_jordan
  PUBLIC nimblecas_bigmatrix nimblecas_bigeigen nimblecas_bigfactor nimblecas_splitfield nimblecas_algnum nimblecas_eigen nimblecas_factor nimblecas_roots
         nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
         nimblecas_bigsplitfield nimblecas_bigalgnum nimblecas_bigratpoly nimblecas_bigrational
         nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.probmethod : the Probabilistic Method — existence proofs, LLL, Ramsey (§7.18) ----
add_library(nimblecas_probmethod ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_probmethod PUBLIC
  FILE_SET CXX_MODULES FILES src/probmethod/probmethod.cppm)
target_sources(nimblecas_probmethod PRIVATE src/probmethod/probmethod.cpp)
target_link_libraries(nimblecas_probmethod
  PUBLIC nimblecas_bigcombinatorics nimblecas_bigint nimblecas_ratpoly nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.bigdecimal : exact base-10 scaled decimal (money type + boundary quantizer) ----
add_library(nimblecas_bigdecimal ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bigdecimal PUBLIC
  FILE_SET CXX_MODULES FILES src/bigdecimal/bigdecimal.cppm)
target_sources(nimblecas_bigdecimal PRIVATE src/bigdecimal/bigdecimal.cpp)
target_link_libraries(nimblecas_bigdecimal
  PUBLIC nimblecas_bigrational nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.finance : financial suite (TVM, cashflow, bonds, depreciation, dates) ----
add_library(nimblecas_finance ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_finance PUBLIC
  FILE_SET CXX_MODULES FILES src/finance/finance.cppm
  src/finance/money.cppm
  src/finance/date.cppm)
target_sources(nimblecas_finance PRIVATE src/finance/money.cpp src/finance/date.cpp)
target_sources(nimblecas_finance PRIVATE src/finance/finance.cpp)
target_link_libraries(nimblecas_finance
  PUBLIC nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.currency : exact FX — money, rate graph, cross rates, arbitrage, forwards ----
add_library(nimblecas_currency ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_currency PUBLIC
  FILE_SET CXX_MODULES FILES src/currency/currency.cppm)
target_sources(nimblecas_currency PRIVATE src/currency/currency.cpp)
target_link_libraries(nimblecas_currency
  PUBLIC nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint nimblecas_core std_module)

# ---- nimblecas.pricing : options/instrument pricing (trinomial trees, MC, LSM, plotting) ----
add_library(nimblecas_pricing ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pricing PUBLIC
  FILE_SET CXX_MODULES FILES src/pricing/pricing.cppm
  src/pricing/plots.cppm)
target_sources(nimblecas_pricing PRIVATE src/pricing/plots.cpp)
target_sources(nimblecas_pricing PRIVATE src/pricing/pricing.cpp)
target_sources(nimblecas_pricing PRIVATE src/pricing/normal.cpp)
target_link_libraries(nimblecas_pricing
  PUBLIC nimblecas_svgplot nimblecas_rng nimblecas_parallel nimblecas_simd nimblecas_core std_module
  PRIVATE nimblecas_special)

# ---- nimblecas.marketdata : provider-agnostic quote ingestion (Yahoo/Alpha Vantage/Alpaca) ----
add_library(nimblecas_marketdata ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_marketdata PUBLIC
  FILE_SET CXX_MODULES FILES src/marketdata/marketdata.cppm)
target_sources(nimblecas_marketdata PRIVATE src/marketdata/marketdata.cpp)
target_link_libraries(nimblecas_marketdata
  PUBLIC nimblecas_fastjson nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.futures : cost-of-carry forward/futures valuation + futures strategies ----
add_library(nimblecas_futures ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_futures PUBLIC
  FILE_SET CXX_MODULES FILES src/futures/futures.cppm)
target_sources(nimblecas_futures PRIVATE src/futures/futures.cpp)
target_link_libraries(nimblecas_futures
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.optstrat : composable option trading strategies + expiry-P&L analytics ----
add_library(nimblecas_optstrat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_optstrat PUBLIC
  FILE_SET CXX_MODULES FILES src/optstrat/optstrat.cppm)
target_sources(nimblecas_optstrat PRIVATE src/optstrat/optstrat.cpp)
target_link_libraries(nimblecas_optstrat
  PUBLIC nimblecas_pricing nimblecas_core std_module)

# ---- nimblecas.fxstrat : currency strategies (Garman-Kohlhagen, CIP, carry trade) ----
add_library(nimblecas_fxstrat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fxstrat PUBLIC
  FILE_SET CXX_MODULES FILES src/fxstrat/fxstrat.cppm)
target_sources(nimblecas_fxstrat PRIVATE src/fxstrat/fxstrat.cpp)
target_link_libraries(nimblecas_fxstrat
  PUBLIC nimblecas_pricing nimblecas_core std_module)

# ---- nimblecas.bondstrat : bond portfolio construction & relative value ----
add_library(nimblecas_bondstrat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bondstrat PUBLIC
  FILE_SET CXX_MODULES FILES src/bondstrat/bondstrat.cppm)
target_sources(nimblecas_bondstrat PRIVATE src/bondstrat/bondstrat.cpp)
target_link_libraries(nimblecas_bondstrat
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_mmstrat)

# ---- nimblecas.mmstrat : money-market strategies (repo, discount, deposit strips) ----
add_library(nimblecas_mmstrat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mmstrat PUBLIC
  FILE_SET CXX_MODULES FILES src/mmstrat/mmstrat.cppm)
target_sources(nimblecas_mmstrat PRIVATE src/mmstrat/mmstrat.cpp)
target_link_libraries(nimblecas_mmstrat
  PUBLIC nimblecas_core std_module)

# ---- nimblecas.analytics : portfolio & risk analytics (Sharpe, VaR/CVaR, MV optimization) ----
add_library(nimblecas_analytics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_analytics PUBLIC
  FILE_SET CXX_MODULES FILES src/analytics/analytics.cppm)
target_sources(nimblecas_analytics PRIVATE src/analytics/analytics.cpp)
target_link_libraries(nimblecas_analytics
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_statbase nimblecas_special)

# ---- nimblecas.portfolio : integrated risk report + ridge-regularized LU mean-variance ----
add_library(nimblecas_portfolio ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_portfolio PUBLIC
  FILE_SET CXX_MODULES FILES src/portfolio/portfolio.cppm)
target_sources(nimblecas_portfolio PRIVATE src/portfolio/portfolio.cpp)
target_link_libraries(nimblecas_portfolio
  PUBLIC nimblecas_analytics nimblecas_railway nimblecas_core std_module)
nimblecas_use_service(nimblecas_portfolio nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- nimblecas.exotics : exotic-option pricing (CRR, barrier/lookback closed forms, CN PDE, basket MC) ----
add_library(nimblecas_exotics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_exotics PUBLIC
  FILE_SET CXX_MODULES FILES src/exotics/exotics.cppm)
target_sources(nimblecas_exotics PRIVATE src/exotics/exotics.cpp)
target_link_libraries(nimblecas_exotics
  PUBLIC nimblecas_pricing nimblecas_core std_module
  PRIVATE nimblecas_quadrature nimblecas_rng nimblecas_statbase)

# ---- nimblecas.yieldcurve : term-structure toolkit (Curve, conversions, bootstrap, NS/Svensson, Hull-White) ----
add_library(nimblecas_yieldcurve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_yieldcurve PUBLIC
  FILE_SET CXX_MODULES FILES src/yieldcurve/yieldcurve.cppm)
target_sources(nimblecas_yieldcurve PRIVATE src/yieldcurve/yieldcurve.cpp)
target_link_libraries(nimblecas_yieldcurve
  PUBLIC nimblecas_finance nimblecas_bigrational nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_nlsolve nimblecas_statbase)

# ---- nimblecas.fixedincome : sensitivities, cashflows, odd-period pricing, z-spread, FRN ----
add_library(nimblecas_fixedincome ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fixedincome PUBLIC
  FILE_SET CXX_MODULES FILES src/fixedincome/fixedincome.cppm)
target_sources(nimblecas_fixedincome PRIVATE src/fixedincome/fixedincome.cpp)
target_link_libraries(nimblecas_fixedincome
  PUBLIC nimblecas_finance nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint nimblecas_railway nimblecas_core std_module)

# ---- nimblecas.riskextra : constrained frontier (active-set QP), LPM, EW moments, corr2cov, CVaR-optimal LP ----
add_library(nimblecas_riskextra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_riskextra PUBLIC
  FILE_SET CXX_MODULES FILES src/riskextra/riskextra.cppm)
target_sources(nimblecas_riskextra PRIVATE src/riskextra/riskextra.cpp)
target_link_libraries(nimblecas_riskextra
  PUBLIC nimblecas_rng nimblecas_core std_module)
nimblecas_use_service(nimblecas_riskextra nimblecas_port_linear_solver nimblecas_linear_solver_plugin)

# ---- tests ----
enable_testing()

add_executable(bigdecimal_tests tests/bigdecimal_tests.cpp)
target_link_libraries(bigdecimal_tests
  PRIVATE nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME bigdecimal_tests COMMAND bigdecimal_tests)

add_executable(finance_tests tests/finance_tests.cpp)
target_link_libraries(finance_tests
  PRIVATE nimblecas_finance nimblecas_date_arguments nimblecas_library nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME finance_tests COMMAND finance_tests)

add_executable(currency_tests tests/currency_tests.cpp)
target_link_libraries(currency_tests
  PRIVATE nimblecas_currency nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME currency_tests COMMAND currency_tests)

add_executable(pricing_tests tests/pricing_tests.cpp)
target_link_libraries(pricing_tests
  PRIVATE nimblecas_pricing nimblecas_svgplot nimblecas_rng nimblecas_parallel nimblecas_simd
          nimblecas_core nimblecas_testing std_module)
add_test(NAME pricing_tests COMMAND pricing_tests)

add_executable(marketdata_tests tests/marketdata_tests.cpp)
target_link_libraries(marketdata_tests
  PRIVATE nimblecas_marketdata nimblecas_fastjson nimblecas_core
          nimblecas_testing std_module)
add_test(NAME marketdata_tests COMMAND marketdata_tests)

add_executable(futures_tests tests/futures_tests.cpp)
target_link_libraries(futures_tests
  PRIVATE nimblecas_futures nimblecas_core nimblecas_testing std_module)
add_test(NAME futures_tests COMMAND futures_tests)

add_executable(optstrat_tests tests/optstrat_tests.cpp)
target_link_libraries(optstrat_tests
  PRIVATE nimblecas_optstrat nimblecas_pricing nimblecas_svgplot nimblecas_rng
          nimblecas_core nimblecas_testing std_module)
add_test(NAME optstrat_tests COMMAND optstrat_tests)

add_executable(fxstrat_tests tests/fxstrat_tests.cpp)
target_link_libraries(fxstrat_tests
  PRIVATE nimblecas_fxstrat nimblecas_pricing nimblecas_svgplot nimblecas_rng
          nimblecas_core nimblecas_testing std_module)
add_test(NAME fxstrat_tests COMMAND fxstrat_tests)

add_executable(bondstrat_tests tests/bondstrat_tests.cpp)
target_link_libraries(bondstrat_tests
  PRIVATE nimblecas_bondstrat nimblecas_core nimblecas_testing std_module)
add_test(NAME bondstrat_tests COMMAND bondstrat_tests)

add_executable(mmstrat_tests tests/mmstrat_tests.cpp)
target_link_libraries(mmstrat_tests
  PRIVATE nimblecas_mmstrat nimblecas_core nimblecas_testing std_module)
add_test(NAME mmstrat_tests COMMAND mmstrat_tests)

add_executable(analytics_tests tests/analytics_tests.cpp)
target_link_libraries(analytics_tests
  PRIVATE nimblecas_analytics nimblecas_core nimblecas_testing std_module)
add_test(NAME analytics_tests COMMAND analytics_tests)

add_executable(portfolio_tests tests/portfolio_tests.cpp)
target_link_libraries(portfolio_tests
  PRIVATE nimblecas_portfolio nimblecas_analytics nimblecas_core nimblecas_testing std_module)
add_test(NAME portfolio_tests COMMAND portfolio_tests)

add_executable(exotics_tests tests/exotics_tests.cpp)
target_link_libraries(exotics_tests
  PRIVATE nimblecas_exotics nimblecas_pricing nimblecas_rng nimblecas_core
          nimblecas_testing std_module)
add_test(NAME exotics_tests COMMAND exotics_tests)

add_executable(yieldcurve_tests tests/yieldcurve_tests.cpp)
target_link_libraries(yieldcurve_tests
  PRIVATE nimblecas_yieldcurve nimblecas_finance nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME yieldcurve_tests COMMAND yieldcurve_tests)

add_executable(fixedincome_tests tests/fixedincome_tests.cpp)
target_link_libraries(fixedincome_tests
  PRIVATE nimblecas_fixedincome nimblecas_finance nimblecas_bigdecimal nimblecas_bigrational
          nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME fixedincome_tests COMMAND fixedincome_tests)

add_executable(riskextra_tests tests/riskextra_tests.cpp)
target_link_libraries(riskextra_tests
  PRIVATE nimblecas_riskextra nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME riskextra_tests COMMAND riskextra_tests)

# Throughput micro-benchmark: scalar counter_u64 vs the AVX-512 batched RNG core.
add_executable(rng_bench examples/rng_bench.cpp)
target_link_libraries(rng_bench PRIVATE nimblecas_rng nimblecas_core std_module)

# Published stiff test problems through nimblecas.simulation (docs/reference/simulation_benchmarks.md).
add_executable(simulation_bench examples/simulation_bench.cpp)
target_link_libraries(simulation_bench
  PRIVATE nimblecas_simulation nimblecas_symbolic nimblecas_core std_module)

# Comprehensive worked-examples showcase across the full financial stack (buildable + runnable).
add_executable(finance_showcase examples/finance_showcase.cpp)
target_link_libraries(finance_showcase
  PRIVATE nimblecas_portfolio nimblecas_analytics nimblecas_pricing nimblecas_svgplot
          nimblecas_rng nimblecas_currency nimblecas_finance nimblecas_bigdecimal
          nimblecas_bigrational nimblecas_bigint nimblecas_simplify nimblecas_diff
          nimblecas_symbolic nimblecas_railway nimblecas_core std_module)

add_executable(security_tests tests/security_tests.cpp)
target_link_libraries(security_tests
  PRIVATE nimblecas_portfolio nimblecas_analytics nimblecas_pricing nimblecas_svgplot
          nimblecas_rng nimblecas_finance nimblecas_bigdecimal nimblecas_bigrational
          nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME security_tests COMMAND security_tests)

add_executable(numeigen_tests tests/numeigen_tests.cpp)
target_link_libraries(numeigen_tests
  PRIVATE nimblecas_numeigen nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME numeigen_tests COMMAND numeigen_tests)

add_executable(solve_tests tests/solve_tests.cpp)
target_link_libraries(solve_tests
  PRIVATE nimblecas_solve nimblecas_factor nimblecas_numeigen nimblecas_roots nimblecas_symbolic
          nimblecas_polynomial nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME solve_tests COMMAND solve_tests)

add_executable(ipm_tests tests/ipm_tests.cpp)
target_link_libraries(ipm_tests
  PRIVATE nimblecas_ipm nimblecas_core nimblecas_testing std_module)
add_test(NAME ipm_tests COMMAND ipm_tests)

add_executable(singpert_tests tests/singpert_tests.cpp)
target_link_libraries(singpert_tests
  PRIVATE nimblecas_singpert nimblecas_symbolic nimblecas_ratpoly nimblecas_core
          nimblecas_testing std_module)
add_test(NAME singpert_tests COMMAND singpert_tests)

add_executable(probdist_tests tests/probdist_tests.cpp)
target_link_libraries(probdist_tests
  PRIVATE nimblecas_probdist nimblecas_simplify nimblecas_diff nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME probdist_tests COMMAND probdist_tests)

add_executable(expand_tests tests/expand_tests.cpp)
target_link_libraries(expand_tests
  PRIVATE nimblecas_expand nimblecas_simplify nimblecas_combinatorics nimblecas_symbolic
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME expand_tests COMMAND expand_tests)

add_executable(factor_tests tests/factor_tests.cpp)
target_link_libraries(factor_tests
  PRIVATE nimblecas_factor nimblecas_polynomial nimblecas_ratpoly nimblecas_core
          nimblecas_testing std_module)
add_test(NAME factor_tests COMMAND factor_tests)

add_executable(statinfer_tests tests/statinfer_tests.cpp)
target_link_libraries(statinfer_tests
  PRIVATE nimblecas_statinfer nimblecas_stats nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME statinfer_tests COMMAND statinfer_tests)

add_executable(symint_tests tests/symint_tests.cpp)
target_link_libraries(symint_tests
  PRIVATE nimblecas_symint nimblecas_integrate nimblecas_rothstein nimblecas_polyexpr
          nimblecas_polynomial nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME symint_tests COMMAND symint_tests)

add_executable(kronprod_tests tests/kronprod_tests.cpp)
target_link_libraries(kronprod_tests
  PRIVATE nimblecas_kronprod nimblecas_matrix nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME kronprod_tests COMMAND kronprod_tests)

add_executable(qrschur_tests tests/qrschur_tests.cpp)
target_link_libraries(qrschur_tests
  PRIVATE nimblecas_qrschur nimblecas_numeigen nimblecas_matrix nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME qrschur_tests COMMAND qrschur_tests)

add_executable(cheigen_tests tests/cheigen_tests.cpp)
target_link_libraries(cheigen_tests
  PRIVATE nimblecas_cheigen nimblecas_cmatrix nimblecas_complex nimblecas_numeigen
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME cheigen_tests COMMAND cheigen_tests)

add_executable(laurent_tests tests/laurent_tests.cpp)
target_link_libraries(laurent_tests
  PRIVATE nimblecas_laurent nimblecas_powerseries nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME laurent_tests COMMAND laurent_tests)

add_executable(contfrac_tests tests/contfrac_tests.cpp)
target_link_libraries(contfrac_tests
  PRIVATE nimblecas_contfrac nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME contfrac_tests COMMAND contfrac_tests)

add_executable(hyptest_tests tests/hyptest_tests.cpp)
target_link_libraries(hyptest_tests
  PRIVATE nimblecas_hyptest nimblecas_statinfer nimblecas_probdist nimblecas_stats
          nimblecas_simplify nimblecas_diff nimblecas_symbolic nimblecas_matrix
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME hyptest_tests COMMAND hyptest_tests)

add_executable(pdeham_tests tests/pdeham_tests.cpp)
target_link_libraries(pdeham_tests
  PRIVATE nimblecas_pdeham nimblecas_pde nimblecas_expand nimblecas_diff nimblecas_simplify
          nimblecas_symbolic nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME pdeham_tests COMMAND pdeham_tests)

add_executable(frobenius_tests tests/frobenius_tests.cpp)
target_link_libraries(frobenius_tests
  PRIVATE nimblecas_frobenius nimblecas_eigen nimblecas_matrix nimblecas_roots
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME frobenius_tests COMMAND frobenius_tests)

add_executable(algnum_tests tests/algnum_tests.cpp)
target_link_libraries(algnum_tests
  PRIVATE nimblecas_algnum nimblecas_factor nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME algnum_tests COMMAND algnum_tests)

add_executable(algpoly_tests tests/algpoly_tests.cpp)
target_link_libraries(algpoly_tests
  PRIVATE nimblecas_algpoly nimblecas_algnum nimblecas_factor nimblecas_matrix
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME algpoly_tests COMMAND algpoly_tests)

add_executable(svd_tests tests/svd_tests.cpp)
target_link_libraries(svd_tests
  PRIVATE nimblecas_svd nimblecas_qrschur nimblecas_eigen nimblecas_matrix
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME svd_tests COMMAND svd_tests)

add_executable(taskdag_tests tests/taskdag_tests.cpp)
target_link_libraries(taskdag_tests
  PRIVATE nimblecas_taskdag nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME taskdag_tests COMMAND taskdag_tests)

add_executable(memo_dist_tests tests/memo_dist_tests.cpp)
target_link_libraries(memo_dist_tests
  PRIVATE nimblecas_memo_dist nimblecas_taskdag nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME memo_dist_tests COMMAND memo_dist_tests)

add_executable(taskdag_sched_tests tests/taskdag_sched_tests.cpp)
target_link_libraries(taskdag_sched_tests
  PRIVATE nimblecas_taskdag_sched nimblecas_taskdag nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME taskdag_sched_tests COMMAND taskdag_sched_tests)

add_executable(taskdag_sgee_tests tests/taskdag_sgee_tests.cpp)
target_link_libraries(taskdag_sgee_tests
  PRIVATE nimblecas_taskdag_sgee nimblecas_taskdag_sched nimblecas_taskdag nimblecas_core
          nimblecas_testing std_module)
add_test(NAME taskdag_sgee_tests COMMAND taskdag_sgee_tests)

add_executable(taskdag_sgee_memo_tests tests/taskdag_sgee_memo_tests.cpp)
target_link_libraries(taskdag_sgee_memo_tests
  PRIVATE nimblecas_taskdag_sgee nimblecas_memo_dist nimblecas_taskdag nimblecas_core
          nimblecas_testing std_module)
add_test(NAME taskdag_sgee_memo_tests COMMAND taskdag_sgee_memo_tests)

# Cross-process gRPC integration test + its worker binary (NIMBLECAS_SGEE_GRPC=ON only). The test
# spawns a real sgee_queue_node (path from the NIMBLECAS_SGEE_QUEUE_NODE env var) and two worker
# processes; it honestly skips (CTest 77) when that env var is unset.
if(NIMBLECAS_SGEE_GRPC)
  # Child processes, ports and queue nodes, shared by the cluster tests and their workers.
  add_library(nimblecas_process_checks STATIC)
  target_sources(nimblecas_process_checks
    PUBLIC FILE_SET CXX_MODULES FILES tests/support/process_checks.cppm
    PRIVATE tests/support/process_checks.cpp)
  target_link_libraries(nimblecas_process_checks PUBLIC nimblecas_core std_module)

  add_executable(taskdag_sgee_grpc_worker tests/taskdag_sgee_grpc_worker.cpp)
  target_link_libraries(taskdag_sgee_grpc_worker
    PRIVATE nimblecas_process_checks nimblecas_taskdag_sgee nimblecas_taskdag nimblecas_core std_module)
  set_target_properties(taskdag_sgee_grpc_worker PROPERTIES
    BUILD_RPATH "${NIMBLECAS_SGEE_GRPC_LIB_DIR}")

  add_executable(taskdag_sgee_grpc_tests tests/taskdag_sgee_grpc_tests.cpp)
  target_link_libraries(taskdag_sgee_grpc_tests
    PRIVATE nimblecas_process_checks nimblecas_taskdag_sgee nimblecas_taskdag nimblecas_core nimblecas_testing std_module)
  set_target_properties(taskdag_sgee_grpc_tests PROPERTIES
    BUILD_RPATH "${NIMBLECAS_SGEE_GRPC_LIB_DIR}")
  add_dependencies(taskdag_sgee_grpc_tests taskdag_sgee_grpc_worker)
  add_test(NAME taskdag_sgee_grpc_tests COMMAND taskdag_sgee_grpc_tests)
  set_tests_properties(taskdag_sgee_grpc_tests PROPERTIES
    SKIP_RETURN_CODE 77
    ENVIRONMENT "NIMBLECAS_SGEE_GRPC_WORKER=$<TARGET_FILE:taskdag_sgee_grpc_worker>;NIMBLECAS_SGEE_QUEUE_NODE=${NIMBLECAS_SGEE_ROOT}/build-grpc/sgee_queue_node")

  add_executable(taskdag_sgee_grpc_cluster_tests tests/taskdag_sgee_grpc_cluster_tests.cpp)
  target_link_libraries(taskdag_sgee_grpc_cluster_tests
    PRIVATE nimblecas_process_checks nimblecas_taskdag_sgee nimblecas_taskdag nimblecas_core nimblecas_testing std_module)
  set_target_properties(taskdag_sgee_grpc_cluster_tests PROPERTIES
    BUILD_RPATH "${NIMBLECAS_SGEE_GRPC_LIB_DIR}")
  add_dependencies(taskdag_sgee_grpc_cluster_tests taskdag_sgee_grpc_worker)
  add_test(NAME taskdag_sgee_grpc_cluster_tests COMMAND taskdag_sgee_grpc_cluster_tests)
  set_tests_properties(taskdag_sgee_grpc_cluster_tests PROPERTIES
    SKIP_RETURN_CODE 77
    RUN_SERIAL TRUE
    ENVIRONMENT "NIMBLECAS_SGEE_GRPC_WORKER=$<TARGET_FILE:taskdag_sgee_grpc_worker>;NIMBLECAS_SGEE_QUEUE_NODE=${NIMBLECAS_SGEE_ROOT}/build-grpc/sgee_queue_node;NIMBLECAS_GEN_TEST_CERTS_SH=${CMAKE_CURRENT_SOURCE_DIR}/tests/gen_test_certs.sh")

  add_executable(modgcd_sgee_worker tests/modgcd_sgee_worker.cpp)
  target_link_libraries(modgcd_sgee_worker
    PRIVATE nimblecas_process_checks nimblecas_modgcd_dist nimblecas_taskdag_sgee nimblecas_taskdag nimblecas_modgcd
            nimblecas_polynomial nimblecas_numbertheory nimblecas_bigint nimblecas_core std_module)
  set_target_properties(modgcd_sgee_worker PROPERTIES
    BUILD_RPATH "${NIMBLECAS_SGEE_GRPC_LIB_DIR}")

  add_executable(modgcd_sgee_grpc_cluster_tests tests/modgcd_sgee_grpc_cluster_tests.cpp)
  target_link_libraries(modgcd_sgee_grpc_cluster_tests
    PRIVATE nimblecas_process_checks nimblecas_modgcd_dist nimblecas_modgcd nimblecas_polynomial nimblecas_numbertheory nimblecas_bigint
            nimblecas_taskdag_sgee nimblecas_taskdag nimblecas_core nimblecas_testing std_module)
  set_target_properties(modgcd_sgee_grpc_cluster_tests PROPERTIES
    BUILD_RPATH "${NIMBLECAS_SGEE_GRPC_LIB_DIR}")
  add_dependencies(modgcd_sgee_grpc_cluster_tests modgcd_sgee_worker)
  add_test(NAME modgcd_sgee_grpc_cluster_tests COMMAND modgcd_sgee_grpc_cluster_tests)
  set_tests_properties(modgcd_sgee_grpc_cluster_tests PROPERTIES
    SKIP_RETURN_CODE 77
    RUN_SERIAL TRUE
    ENVIRONMENT "NIMBLECAS_MODGCD_GRPC_WORKER=$<TARGET_FILE:modgcd_sgee_worker>;NIMBLECAS_SGEE_QUEUE_NODE=${NIMBLECAS_SGEE_ROOT}/build-grpc/sgee_queue_node;NIMBLECAS_GEN_TEST_CERTS_SH=${CMAKE_CURRENT_SOURCE_DIR}/tests/gen_test_certs.sh")
endif()

add_executable(filter_tests tests/filter_tests.cpp)
target_link_libraries(filter_tests
  PRIVATE nimblecas_filter nimblecas_core nimblecas_testing std_module)
add_test(NAME filter_tests COMMAND filter_tests)

add_executable(mvpoly_tests tests/mvpoly_tests.cpp)
target_link_libraries(mvpoly_tests
  PRIVATE nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME mvpoly_tests COMMAND mvpoly_tests)

add_executable(groebner_tests tests/groebner_tests.cpp)
target_link_libraries(groebner_tests
  PRIVATE nimblecas_groebner nimblecas_mvpoly nimblecas_bigmatrix nimblecas_bigratpoly
          nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME groebner_tests COMMAND groebner_tests)

add_executable(algebraic_geometry_tests tests/algebraic_geometry_tests.cpp)
target_link_libraries(algebraic_geometry_tests
  PRIVATE nimblecas_algebraic_geometry nimblecas_groebner nimblecas_mvpoly
          nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME algebraic_geometry_tests COMMAND algebraic_geometry_tests)

add_executable(modgcd_tests tests/modgcd_tests.cpp)
target_link_libraries(modgcd_tests
  PRIVATE nimblecas_modgcd nimblecas_polynomial nimblecas_numbertheory nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME modgcd_tests COMMAND modgcd_tests)

add_executable(modgcd_dist_tests tests/modgcd_dist_tests.cpp)
target_link_libraries(modgcd_dist_tests
  PRIVATE nimblecas_modgcd_dist nimblecas_modgcd nimblecas_taskdag_sgee nimblecas_taskdag
          nimblecas_polynomial nimblecas_numbertheory nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME modgcd_dist_tests COMMAND modgcd_dist_tests)

add_executable(splitfield_tests tests/splitfield_tests.cpp)
target_link_libraries(splitfield_tests
  PRIVATE nimblecas_splitfield nimblecas_algnum nimblecas_algpoly nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME splitfield_tests COMMAND splitfield_tests)

add_executable(jordan_tests tests/jordan_tests.cpp)
target_link_libraries(jordan_tests
  PRIVATE nimblecas_jordan nimblecas_splitfield nimblecas_algnum nimblecas_eigen nimblecas_factor
          nimblecas_roots nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_bigsplitfield nimblecas_bigalgnum nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME jordan_tests COMMAND jordan_tests)

add_executable(probmethod_tests tests/probmethod_tests.cpp)
target_link_libraries(probmethod_tests
  PRIVATE nimblecas_probmethod nimblecas_bigcombinatorics nimblecas_bigint
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME probmethod_tests COMMAND probmethod_tests)

add_executable(railway_tests tests/railway_tests.cpp)
target_link_libraries(railway_tests PRIVATE nimblecas_railway nimblecas_core nimblecas_testing std_module)
add_test(NAME railway_tests COMMAND railway_tests)

add_executable(core_tests tests/core_tests.cpp)
target_link_libraries(core_tests PRIVATE nimblecas_core nimblecas_testing std_module)
add_test(NAME core_tests COMMAND core_tests)

add_executable(matrix_tests tests/matrix_tests.cpp)
target_link_libraries(matrix_tests
  PRIVATE nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME matrix_tests COMMAND matrix_tests)

add_executable(krylov_tests tests/krylov_tests.cpp)
target_link_libraries(krylov_tests
  PRIVATE nimblecas_krylov nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME krylov_tests COMMAND krylov_tests)

add_executable(stats_tests tests/stats_tests.cpp)
target_link_libraries(stats_tests
  PRIVATE nimblecas_stats nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME stats_tests COMMAND stats_tests)

add_executable(stochastic_tests tests/stochastic_tests.cpp)
target_link_libraries(stochastic_tests
  PRIVATE nimblecas_stochastic nimblecas_stats nimblecas_matrix nimblecas_roots
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME stochastic_tests COMMAND stochastic_tests)

add_executable(hmm_tests tests/hmm_tests.cpp)
target_link_libraries(hmm_tests
  PRIVATE nimblecas_hmm nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME hmm_tests COMMAND hmm_tests)

add_executable(combinatorics_tests tests/combinatorics_tests.cpp)
target_link_libraries(combinatorics_tests
  PRIVATE nimblecas_combinatorics nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME combinatorics_tests COMMAND combinatorics_tests)

add_executable(orthopoly_tests tests/orthopoly_tests.cpp)
target_link_libraries(orthopoly_tests
  PRIVATE nimblecas_orthopoly nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME orthopoly_tests COMMAND orthopoly_tests)

add_executable(spectral_tests tests/spectral_tests.cpp)
target_link_libraries(spectral_tests
  PRIVATE nimblecas_roots nimblecas_spectral nimblecas_orthopoly nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME spectral_tests COMMAND spectral_tests)

add_executable(transforms_tests tests/transforms_tests.cpp)
target_link_libraries(transforms_tests
  PRIVATE nimblecas_transforms nimblecas_core nimblecas_testing std_module)
add_test(NAME transforms_tests COMMAND transforms_tests)

add_executable(filters_tests tests/filters_tests.cpp)
target_link_libraries(filters_tests
  PRIVATE nimblecas_filters nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME filters_tests COMMAND filters_tests)

add_executable(spectra_tests tests/spectra_tests.cpp)
target_link_libraries(spectra_tests
  PRIVATE nimblecas_spectra nimblecas_core nimblecas_testing std_module)
add_test(NAME spectra_tests COMMAND spectra_tests)

add_executable(adaptive_tests tests/adaptive_tests.cpp)
target_link_libraries(adaptive_tests
  PRIVATE nimblecas_adaptive nimblecas_core nimblecas_testing std_module)
add_test(NAME adaptive_tests COMMAND adaptive_tests)

add_executable(wavelet_design_tests tests/wavelet_design_tests.cpp)
target_link_libraries(wavelet_design_tests
  PRIVATE nimblecas_wavelet_design nimblecas_core nimblecas_testing std_module)
add_test(NAME wavelet_design_tests COMMAND wavelet_design_tests)
add_executable(interval_wavelets_tests tests/interval_wavelets_tests.cpp)
target_link_libraries(interval_wavelets_tests
  PRIVATE nimblecas_interval_wavelets nimblecas_wavelet_design nimblecas_wavelets nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME interval_wavelets_tests COMMAND interval_wavelets_tests)

add_executable(fft_tests tests/fft_tests.cpp)
target_link_libraries(fft_tests
  PRIVATE nimblecas_fft nimblecas_core nimblecas_testing std_module)
add_test(NAME fft_tests COMMAND fft_tests)

add_executable(semigroup_tests tests/semigroup_tests.cpp)
target_link_libraries(semigroup_tests
  PRIVATE nimblecas_semigroup nimblecas_matexp nimblecas_dynamics nimblecas_eigen
          nimblecas_matrix nimblecas_roots nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME semigroup_tests COMMAND semigroup_tests)

add_executable(roots_tests tests/roots_tests.cpp)
target_link_libraries(roots_tests
  PRIVATE nimblecas_roots nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME roots_tests COMMAND roots_tests)

add_executable(complex_tests tests/complex_tests.cpp)
target_link_libraries(complex_tests
  PRIVATE nimblecas_complex nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME complex_tests COMMAND complex_tests)

add_executable(quantum_tests tests/quantum_tests.cpp)
target_link_libraries(quantum_tests
  PRIVATE nimblecas_quantum nimblecas_complex nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME quantum_tests COMMAND quantum_tests)

add_executable(recurrence_tests tests/recurrence_tests.cpp)
target_link_libraries(recurrence_tests
  PRIVATE nimblecas_recurrence nimblecas_symbolic nimblecas_simplify nimblecas_matrix
          nimblecas_roots nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME recurrence_tests COMMAND recurrence_tests)

add_executable(rsolve_tests tests/rsolve_tests.cpp)
target_link_libraries(rsolve_tests
  PRIVATE nimblecas_rsolve nimblecas_evalnum nimblecas_bigmatrix nimblecas_bigratpoly
          nimblecas_bigrational nimblecas_bigint nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME rsolve_tests COMMAND rsolve_tests)

add_executable(implicit_tests tests/implicit_tests.cpp)
target_link_libraries(implicit_tests
  PRIVATE nimblecas_implicit nimblecas_evalnum nimblecas_bigpowerseries nimblecas_bigrational
          nimblecas_bigint nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME implicit_tests COMMAND implicit_tests)

add_executable(operator_method_tests tests/operator_method_tests.cpp)
target_link_libraries(operator_method_tests
  PRIVATE nimblecas_operator_method nimblecas_evalnum nimblecas_bigratpoly nimblecas_bigrational
          nimblecas_bigint nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME operator_method_tests COMMAND operator_method_tests)

add_executable(numeric_tests tests/numeric_tests.cpp)
target_link_libraries(numeric_tests
  PRIVATE nimblecas_numeric nimblecas_core nimblecas_testing std_module)
add_test(NAME numeric_tests COMMAND numeric_tests)

add_executable(compsense_tests tests/compsense_tests.cpp)
target_link_libraries(compsense_tests
  PRIVATE nimblecas_compsense nimblecas_lp nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME compsense_tests COMMAND compsense_tests)

add_executable(optimize_tests tests/optimize_tests.cpp)
target_link_libraries(optimize_tests
  PRIVATE nimblecas_optimize nimblecas_core nimblecas_testing std_module)
add_test(NAME optimize_tests COMMAND optimize_tests)

add_executable(nlsolve_tests tests/nlsolve_tests.cpp)
target_link_libraries(nlsolve_tests
  PRIVATE nimblecas_nlsolve nimblecas_core nimblecas_testing std_module)
add_test(NAME nlsolve_tests COMMAND nlsolve_tests)

add_executable(extrapolation_tests tests/extrapolation_tests.cpp)
target_link_libraries(extrapolation_tests
  PRIVATE nimblecas_extrapolation nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME extrapolation_tests COMMAND extrapolation_tests)

add_executable(wavelets_tests tests/wavelets_tests.cpp)
target_link_libraries(wavelets_tests
  PRIVATE nimblecas_wavelets nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME wavelets_tests COMMAND wavelets_tests)

add_executable(qmc_tests tests/qmc_tests.cpp)
target_link_libraries(qmc_tests
  PRIVATE nimblecas_qmc nimblecas_montecarlo nimblecas_rng nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME qmc_tests COMMAND qmc_tests)

add_executable(lp_tests tests/lp_tests.cpp)
target_link_libraries(lp_tests
  PRIVATE nimblecas_lp nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME lp_tests COMMAND lp_tests)

add_executable(rng_tests tests/rng_tests.cpp)
target_link_libraries(rng_tests
  PRIVATE nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME rng_tests COMMAND rng_tests)

add_executable(eigen_tests tests/eigen_tests.cpp)
target_link_libraries(eigen_tests
  PRIVATE nimblecas_eigen nimblecas_matrix nimblecas_roots nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME eigen_tests COMMAND eigen_tests)

add_executable(powerseries_tests tests/powerseries_tests.cpp)
target_link_libraries(powerseries_tests
  PRIVATE nimblecas_powerseries nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME powerseries_tests COMMAND powerseries_tests)

add_executable(montecarlo_tests tests/montecarlo_tests.cpp)
target_link_libraries(montecarlo_tests
  PRIVATE nimblecas_montecarlo nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME montecarlo_tests COMMAND montecarlo_tests)

add_executable(dynamics_tests tests/dynamics_tests.cpp)
target_link_libraries(dynamics_tests
  PRIVATE nimblecas_dynamics nimblecas_eigen nimblecas_roots nimblecas_bigratpoly
          nimblecas_bigrational nimblecas_matrix nimblecas_ratpoly nimblecas_core
          nimblecas_testing std_module)
add_test(NAME dynamics_tests COMMAND dynamics_tests)

add_executable(pade_tests tests/pade_tests.cpp)
target_link_libraries(pade_tests
  PRIVATE nimblecas_pade nimblecas_powerseries nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME pade_tests COMMAND pade_tests)

add_executable(matexp_tests tests/matexp_tests.cpp)
target_link_libraries(matexp_tests
  PRIVATE nimblecas_matexp nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME matexp_tests COMMAND matexp_tests)

add_executable(lie_tests tests/lie_tests.cpp)
target_link_libraries(lie_tests
  PRIVATE nimblecas_lie nimblecas_matexp nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME lie_tests COMMAND lie_tests)

add_executable(matstruct_tests tests/matstruct_tests.cpp)
target_link_libraries(matstruct_tests
  PRIVATE nimblecas_matstruct nimblecas_matdecomp nimblecas_eigen nimblecas_roots
          nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME matstruct_tests COMMAND matstruct_tests)

add_executable(interpolation_tests tests/interpolation_tests.cpp)
target_link_libraries(interpolation_tests
  PRIVATE nimblecas_roots nimblecas_interpolation nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME interpolation_tests COMMAND interpolation_tests)

add_executable(splines_tests tests/splines_tests.cpp)
target_link_libraries(splines_tests
  PRIVATE nimblecas_splines nimblecas_bandsolve nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME splines_tests COMMAND splines_tests)

add_executable(mcmc_tests tests/mcmc_tests.cpp)
target_link_libraries(mcmc_tests
  PRIVATE nimblecas_mcmc nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME mcmc_tests COMMAND mcmc_tests)

add_executable(matdecomp_tests tests/matdecomp_tests.cpp)
target_link_libraries(matdecomp_tests
  PRIVATE nimblecas_matdecomp nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME matdecomp_tests COMMAND matdecomp_tests)

add_executable(cmatrix_tests tests/cmatrix_tests.cpp)
target_link_libraries(cmatrix_tests
  PRIVATE nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME cmatrix_tests COMMAND cmatrix_tests)

add_executable(logic_tests tests/logic_tests.cpp)
target_link_libraries(logic_tests
  PRIVATE nimblecas_logic nimblecas_logic_parser nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME logic_tests COMMAND logic_tests)

add_executable(logic_parser_tests tests/logic_parser_tests.cpp)
target_link_libraries(logic_parser_tests
  PRIVATE nimblecas_logic_parser nimblecas_logic nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME logic_parser_tests COMMAND logic_parser_tests)

add_executable(logic_index_tests tests/logic_index_tests.cpp)
target_link_libraries(logic_index_tests
  PRIVATE nimblecas_logic_index nimblecas_logic_parser nimblecas_logic nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME logic_index_tests COMMAND logic_index_tests)

add_executable(logic_compile_tests tests/logic_compile_tests.cpp)
target_link_libraries(logic_compile_tests
  PRIVATE nimblecas_logic_compile nimblecas_logic_parser nimblecas_logic nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME logic_compile_tests COMMAND logic_compile_tests)

# The SIMD runtime that the emitted C++ includes, compiled as that C++ compiles it.
add_executable(simd_batch_tests tests/simd_batch_tests.cpp)
target_include_directories(simd_batch_tests PRIVATE src/logic_compile/runtime)
target_link_libraries(simd_batch_tests PRIVATE nimblecas_testing std_module)
add_test(NAME simd_batch_tests COMMAND simd_batch_tests)

add_executable(doubledouble_tests tests/doubledouble_tests.cpp)
target_link_libraries(doubledouble_tests
  PRIVATE nimblecas_doubledouble nimblecas_simd nimblecas_core nimblecas_testing std_module)
add_test(NAME doubledouble_tests COMMAND doubledouble_tests)

add_executable(bigint_tests tests/bigint_tests.cpp)
target_link_libraries(bigint_tests
  PRIVATE nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME bigint_tests COMMAND bigint_tests)

add_executable(bigcombinatorics_tests tests/bigcombinatorics_tests.cpp)
target_link_libraries(bigcombinatorics_tests
  PRIVATE nimblecas_bigcombinatorics nimblecas_combinatorics nimblecas_bigint nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME bigcombinatorics_tests COMMAND bigcombinatorics_tests)

add_executable(bigmatrix_tests tests/bigmatrix_tests.cpp)
target_link_libraries(bigmatrix_tests
  PRIVATE nimblecas_bigmatrix nimblecas_matrix nimblecas_bigrational nimblecas_bigint
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME bigmatrix_tests COMMAND bigmatrix_tests)

add_executable(bigeigen_tests tests/bigeigen_tests.cpp)
target_link_libraries(bigeigen_tests
  PRIVATE nimblecas_bigeigen nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint
          nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME bigeigen_tests COMMAND bigeigen_tests)

add_executable(symconst_tests tests/symconst_tests.cpp)
target_link_libraries(symconst_tests
  PRIVATE nimblecas_symconst nimblecas_constants nimblecas_bigfloat nimblecas_bigint
          nimblecas_diff nimblecas_simplify nimblecas_symbolic nimblecas_cache
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME symconst_tests COMMAND symconst_tests)

add_executable(bigpowerseries_tests tests/bigpowerseries_tests.cpp)
target_link_libraries(bigpowerseries_tests
  PRIVATE nimblecas_bigpowerseries nimblecas_powerseries nimblecas_bigrational nimblecas_bigint
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME bigpowerseries_tests COMMAND bigpowerseries_tests)

add_executable(bigratpoly_tests tests/bigratpoly_tests.cpp)
target_link_libraries(bigratpoly_tests
  PRIVATE nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME bigratpoly_tests COMMAND bigratpoly_tests)

add_executable(bigresultant_tests tests/bigresultant_tests.cpp)
target_link_libraries(bigresultant_tests
  PRIVATE nimblecas_bigresultant nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME bigresultant_tests COMMAND bigresultant_tests)

add_executable(bigalgnum_tests tests/bigalgnum_tests.cpp)
target_link_libraries(bigalgnum_tests
  PRIVATE nimblecas_bigalgnum nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME bigalgnum_tests COMMAND bigalgnum_tests)

add_executable(bigalgpoly_tests tests/bigalgpoly_tests.cpp)
target_link_libraries(bigalgpoly_tests
  PRIVATE nimblecas_bigalgpoly nimblecas_bigalgnum nimblecas_bigratpoly nimblecas_bigrational
          nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME bigalgpoly_tests COMMAND bigalgpoly_tests)

add_executable(bigfrobenius_tests tests/bigfrobenius_tests.cpp)
target_link_libraries(bigfrobenius_tests
  PRIVATE nimblecas_bigfrobenius nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational
          nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME bigfrobenius_tests COMMAND bigfrobenius_tests)

add_executable(bigfactor_tests tests/bigfactor_tests.cpp)
target_link_libraries(bigfactor_tests
  PRIVATE nimblecas_bigfactor nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME bigfactor_tests COMMAND bigfactor_tests)

add_executable(bigsplitfield_tests tests/bigsplitfield_tests.cpp)
target_link_libraries(bigsplitfield_tests
  PRIVATE nimblecas_bigsplitfield nimblecas_bigalgnum nimblecas_bigalgpoly nimblecas_bigratpoly
          nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME bigsplitfield_tests COMMAND bigsplitfield_tests)

add_executable(bigrational_tests tests/bigrational_tests.cpp)
target_link_libraries(bigrational_tests
  PRIVATE nimblecas_bigrational nimblecas_bigint nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME bigrational_tests COMMAND bigrational_tests)

add_executable(numbertheory_tests tests/numbertheory_tests.cpp)
target_link_libraries(numbertheory_tests
  PRIVATE nimblecas_numbertheory nimblecas_bigint nimblecas_rng nimblecas_core
          nimblecas_testing std_module)
add_test(NAME numbertheory_tests COMMAND numbertheory_tests)

add_executable(integers_tests tests/integers_tests.cpp)
target_link_libraries(integers_tests
  PRIVATE nimblecas_integers nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME integers_tests COMMAND integers_tests)

add_executable(finite_field_tests tests/finite_field_tests.cpp)
target_link_libraries(finite_field_tests
  PRIVATE nimblecas_finite_field nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME finite_field_tests COMMAND finite_field_tests)

add_executable(permutation_group_tests tests/permutation_group_tests.cpp)
target_link_libraries(permutation_group_tests
  PRIVATE nimblecas_permutation_group nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME permutation_group_tests COMMAND permutation_group_tests)

add_executable(abelian_group_tests tests/abelian_group_tests.cpp)
target_link_libraries(abelian_group_tests
  PRIVATE nimblecas_abelian_group nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational
          nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME abelian_group_tests COMMAND abelian_group_tests)

add_executable(galois_tests tests/galois_tests.cpp)
target_link_libraries(galois_tests
  PRIVATE nimblecas_galois nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME galois_tests COMMAND galois_tests)

add_executable(numberfield_tests tests/numberfield_tests.cpp)
target_link_libraries(numberfield_tests
  PRIVATE nimblecas_numberfield nimblecas_bigrational nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME numberfield_tests COMMAND numberfield_tests)

add_executable(diophantine_tests tests/diophantine_tests.cpp)
target_link_libraries(diophantine_tests
  PRIVATE nimblecas_diophantine nimblecas_bigrational nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME diophantine_tests COMMAND diophantine_tests)

add_executable(padic_tests tests/padic_tests.cpp)
target_link_libraries(padic_tests
  PRIVATE nimblecas_padic nimblecas_bigrational nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME padic_tests COMMAND padic_tests)

add_executable(bigfloat_tests tests/bigfloat_tests.cpp)
target_link_libraries(bigfloat_tests
  PRIVATE nimblecas_bigfloat nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME bigfloat_tests COMMAND bigfloat_tests)

add_executable(constants_tests tests/constants_tests.cpp)
target_link_libraries(constants_tests
  PRIVATE nimblecas_constants nimblecas_bigfloat nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME constants_tests COMMAND constants_tests)

add_executable(int128_tests tests/int128_tests.cpp)
target_link_libraries(int128_tests
  PRIVATE nimblecas_int128 nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME int128_tests COMMAND int128_tests)

add_executable(bitset_tests tests/bitset_tests.cpp)
target_link_libraries(bitset_tests
  PRIVATE nimblecas_bitset nimblecas_core nimblecas_testing std_module)
add_test(NAME bitset_tests COMMAND bitset_tests)

add_executable(bitcsp_tests tests/bitcsp_tests.cpp)
target_link_libraries(bitcsp_tests
  PRIVATE nimblecas_bitcsp nimblecas_bitset nimblecas_csp nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME bitcsp_tests COMMAND bitcsp_tests)

add_executable(sat_tests tests/sat_tests.cpp)
target_link_libraries(sat_tests
  PRIVATE nimblecas_sat nimblecas_rng nimblecas_parallel nimblecas_core nimblecas_testing
          std_module)
add_test(NAME sat_tests COMMAND sat_tests)
add_executable(library_tests tests/library_tests.cpp)
target_link_libraries(library_tests PRIVATE nimblecas_library nimblecas_testing std_module)
add_test(NAME library_tests COMMAND library_tests)
add_executable(catalog_tests tests/catalog_tests.cpp)
target_link_libraries(catalog_tests PRIVATE nimblecas_catalog nimblecas_testing std_module)
add_test(NAME catalog_tests COMMAND catalog_tests)
add_executable(catalog_search tools/catalog_search.cpp)
target_link_libraries(catalog_search PRIVATE nimblecas_catalog std_module)
add_executable(umbral_tests tests/umbral_tests.cpp)
target_link_libraries(umbral_tests
  PRIVATE nimblecas_umbral nimblecas_core nimblecas_testing std_module)
add_test(NAME umbral_tests COMMAND umbral_tests)
add_executable(homology_tests tests/homology_tests.cpp)
target_link_libraries(homology_tests
  PRIVATE nimblecas_homology nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME homology_tests COMMAND homology_tests)
add_executable(persistence_tests tests/persistence_tests.cpp)
target_link_libraries(persistence_tests
  PRIVATE nimblecas_persistence nimblecas_homology nimblecas_bigrational nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME persistence_tests COMMAND persistence_tests)
add_executable(knots_tests tests/knots_tests.cpp)
target_link_libraries(knots_tests
  PRIVATE nimblecas_knots nimblecas_homology nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME knots_tests COMMAND knots_tests)
add_executable(surfaces_tests tests/surfaces_tests.cpp)
target_link_libraries(surfaces_tests
  PRIVATE nimblecas_surfaces nimblecas_homology nimblecas_knots nimblecas_bigint nimblecas_core
          nimblecas_testing std_module)
add_test(NAME surfaces_tests COMMAND surfaces_tests)
add_executable(homotopy_tests tests/homotopy_tests.cpp)
target_link_libraries(homotopy_tests
  PRIVATE nimblecas_homotopy nimblecas_homology nimblecas_surfaces nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME homotopy_tests COMMAND homotopy_tests)
add_executable(stationary_tests tests/stationary_tests.cpp)
target_link_libraries(stationary_tests
  PRIVATE nimblecas_stationary nimblecas_core nimblecas_testing std_module)
add_test(NAME stationary_tests COMMAND stationary_tests)
add_executable(eigensolve_tests tests/eigensolve_tests.cpp)
target_link_libraries(eigensolve_tests
  PRIVATE nimblecas_eigensolve nimblecas_core nimblecas_testing std_module)
add_test(NAME eigensolve_tests COMMAND eigensolve_tests)

add_executable(collocation_tests tests/collocation_tests.cpp)
target_link_libraries(collocation_tests
  PRIVATE nimblecas_collocation nimblecas_eigensolve nimblecas_quadrature nimblecas_core nimblecas_testing std_module)
add_test(NAME collocation_tests COMMAND collocation_tests)

add_executable(quadrature_tests tests/quadrature_tests.cpp)
target_link_libraries(quadrature_tests
  PRIVATE nimblecas_quadrature nimblecas_core nimblecas_testing std_module)
add_test(NAME quadrature_tests COMMAND quadrature_tests)

add_executable(conic_programming_tests tests/conic_programming_tests.cpp)
target_link_libraries(conic_programming_tests
  PRIVATE nimblecas_conic_programming nimblecas_statbase nimblecas_core nimblecas_testing std_module)
add_test(NAME conic_programming_tests COMMAND conic_programming_tests)

add_executable(sparse_stiff_tests tests/sparse_stiff_tests.cpp)
target_link_libraries(sparse_stiff_tests
  PRIVATE nimblecas_sparse_stiff nimblecas_odesolve nimblecas_sparse_newton nimblecas_stationary nimblecas_core nimblecas_testing std_module)
add_test(NAME sparse_stiff_tests COMMAND sparse_stiff_tests)

add_executable(sparse_newton_tests tests/sparse_newton_tests.cpp)
target_link_libraries(sparse_newton_tests
  PRIVATE nimblecas_sparse_newton nimblecas_stationary nimblecas_core nimblecas_testing std_module)
add_test(NAME sparse_newton_tests COMMAND sparse_newton_tests)

add_executable(parametric_bvp_tests tests/parametric_bvp_tests.cpp)
target_link_libraries(parametric_bvp_tests
  PRIVATE nimblecas_parametric_bvp nimblecas_odesolve nimblecas_core nimblecas_testing std_module)
add_test(NAME parametric_bvp_tests COMMAND parametric_bvp_tests)

add_executable(region_quadrature_tests tests/region_quadrature_tests.cpp)
target_link_libraries(region_quadrature_tests
  PRIVATE nimblecas_region_quadrature nimblecas_quadrature nimblecas_core nimblecas_testing std_module)
add_test(NAME region_quadrature_tests COMMAND region_quadrature_tests)

add_executable(scattered_interpolation_tests tests/scattered_interpolation_tests.cpp)
target_link_libraries(scattered_interpolation_tests
  PRIVATE nimblecas_scattered_interpolation nimblecas_core nimblecas_testing std_module)
add_test(NAME scattered_interpolation_tests COMMAND scattered_interpolation_tests)

add_executable(dense_solvers_tests tests/dense_solvers_tests.cpp)
target_link_libraries(dense_solvers_tests
  PRIVATE nimblecas_dense_solvers nimblecas_statbase nimblecas_core nimblecas_testing std_module)
add_test(NAME dense_solvers_tests COMMAND dense_solvers_tests)

add_executable(qr_updates_tests tests/qr_updates_tests.cpp)
target_link_libraries(qr_updates_tests
  PRIVATE nimblecas_qr_updates nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME qr_updates_tests COMMAND qr_updates_tests)

add_executable(attitude_tests tests/attitude_tests.cpp)
target_link_libraries(attitude_tests
  PRIVATE nimblecas_attitude nimblecas_core nimblecas_testing std_module)
add_test(NAME attitude_tests COMMAND attitude_tests)

add_executable(attitude_control_tests tests/attitude_control_tests.cpp)
target_link_libraries(attitude_control_tests
  PRIVATE nimblecas_attitude_control nimblecas_attitude nimblecas_core nimblecas_testing std_module)
add_test(NAME attitude_control_tests COMMAND attitude_control_tests)

add_executable(bounded_thrust_tests tests/bounded_thrust_tests.cpp)
target_link_libraries(bounded_thrust_tests
  PRIVATE nimblecas_bounded_thrust nimblecas_astrodynamics nimblecas_core nimblecas_testing std_module)
add_test(NAME bounded_thrust_tests COMMAND bounded_thrust_tests)

add_executable(electronic_parts_tests tests/electronic_parts_tests.cpp)
target_link_libraries(electronic_parts_tests
  PRIVATE nimblecas_electronic_parts nimblecas_simulation nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME electronic_parts_tests COMMAND electronic_parts_tests)

add_executable(thermo_elasticity_tests tests/thermo_elasticity_tests.cpp)
target_link_libraries(thermo_elasticity_tests
  PRIVATE nimblecas_thermo_elasticity nimblecas_finite_elements nimblecas_core nimblecas_testing std_module)
add_test(NAME thermo_elasticity_tests COMMAND thermo_elasticity_tests)

add_executable(fluid_structure_tests tests/fluid_structure_tests.cpp)
target_link_libraries(fluid_structure_tests
  PRIVATE nimblecas_fluid_structure nimblecas_finite_elements nimblecas_core nimblecas_testing std_module)
add_test(NAME fluid_structure_tests COMMAND fluid_structure_tests)

add_executable(mechanical_parts_tests tests/mechanical_parts_tests.cpp)
target_link_libraries(mechanical_parts_tests
  PRIVATE nimblecas_mechanical_parts nimblecas_simulation nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME mechanical_parts_tests COMMAND mechanical_parts_tests)

add_executable(grid_interpolation_tests tests/grid_interpolation_tests.cpp)
target_link_libraries(grid_interpolation_tests
  PRIVATE nimblecas_grid_interpolation nimblecas_core nimblecas_testing std_module)
add_test(NAME grid_interpolation_tests COMMAND grid_interpolation_tests)

add_executable(numerical_limits_tests tests/numerical_limits_tests.cpp)
target_link_libraries(numerical_limits_tests
  PRIVATE nimblecas_numerical_limits nimblecas_core nimblecas_testing std_module)
add_test(NAME numerical_limits_tests COMMAND numerical_limits_tests)

add_executable(oscillatory_tests tests/oscillatory_tests.cpp)
target_link_libraries(oscillatory_tests
  PRIVATE nimblecas_oscillatory nimblecas_quadrature nimblecas_core nimblecas_testing std_module)
add_test(NAME oscillatory_tests COMMAND oscillatory_tests)

add_executable(interval_arithmetic_tests tests/interval_arithmetic_tests.cpp)
target_link_libraries(interval_arithmetic_tests
  PRIVATE nimblecas_interval_arithmetic nimblecas_core nimblecas_testing std_module)
add_test(NAME interval_arithmetic_tests COMMAND interval_arithmetic_tests)

add_executable(certified_roots_tests tests/certified_roots_tests.cpp)
target_link_libraries(certified_roots_tests
  PRIVATE nimblecas_certified_roots nimblecas_interval_arithmetic nimblecas_core nimblecas_testing std_module)
add_test(NAME certified_roots_tests COMMAND certified_roots_tests)

add_executable(odesolve_tests tests/odesolve_tests.cpp)
target_link_libraries(odesolve_tests
  PRIVATE nimblecas_odesolve nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME odesolve_tests COMMAND odesolve_tests)
add_executable(maxsat_tests tests/maxsat_tests.cpp)
target_link_libraries(maxsat_tests
  PRIVATE nimblecas_maxsat nimblecas_core nimblecas_testing std_module)
add_test(NAME maxsat_tests COMMAND maxsat_tests)

add_executable(graph_tests tests/graph_tests.cpp)
target_link_libraries(graph_tests
  PRIVATE nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_tests COMMAND graph_tests)

add_executable(search_tests tests/search_tests.cpp)
target_link_libraries(search_tests
  PRIVATE nimblecas_search nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME search_tests COMMAND search_tests)

add_executable(rational_tools_tests tests/rational_tools_tests.cpp)
target_link_libraries(rational_tools_tests PRIVATE nimblecas_rational_tools nimblecas_matrix nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME rational_tools_tests COMMAND rational_tools_tests)

add_executable(expression_ratio_tests tests/expression_ratio_tests.cpp)
target_link_libraries(expression_ratio_tests PRIVATE nimblecas_expression_ratio nimblecas_symbolic nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME expression_ratio_tests COMMAND expression_ratio_tests)

add_executable(field_tower_tests tests/field_tower_tests.cpp)
target_link_libraries(field_tower_tests PRIVATE nimblecas_field_tower nimblecas_splitfield nimblecas_bigsplitfield nimblecas_algnum nimblecas_algpoly
  nimblecas_bigalgnum nimblecas_bigrational nimblecas_bigratpoly nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME field_tower_tests COMMAND field_tower_tests)

add_executable(task_batches_tests tests/task_batches_tests.cpp)
target_link_libraries(task_batches_tests PRIVATE nimblecas_task_batches nimblecas_taskdag nimblecas_core nimblecas_testing std_module)
add_test(NAME task_batches_tests COMMAND task_batches_tests)

add_executable(byte_stream_tests tests/byte_stream_tests.cpp)
target_link_libraries(byte_stream_tests PRIVATE nimblecas_byte_stream nimblecas_core nimblecas_testing std_module)
add_test(NAME byte_stream_tests COMMAND byte_stream_tests)

add_executable(search_dist_tests tests/search_dist_tests.cpp)
target_link_libraries(search_dist_tests
  PRIVATE nimblecas_search_dist nimblecas_search nimblecas_taskdag nimblecas_taskdag_sgee
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME search_dist_tests COMMAND search_dist_tests)

add_executable(sat_compile_tests tests/sat_compile_tests.cpp)
target_link_libraries(sat_compile_tests
  PRIVATE nimblecas_sat_compile nimblecas_sat nimblecas_rng nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME sat_compile_tests COMMAND sat_compile_tests)

add_executable(sat_dist_tests tests/sat_dist_tests.cpp)
target_link_libraries(sat_dist_tests
  PRIVATE nimblecas_sat_dist nimblecas_sat nimblecas_taskdag nimblecas_taskdag_sgee nimblecas_parallel
          nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME sat_dist_tests COMMAND sat_dist_tests)

add_executable(planning_dist_tests tests/planning_dist_tests.cpp)
target_link_libraries(planning_dist_tests
  PRIVATE nimblecas_planning_dist nimblecas_planning nimblecas_byte_stream nimblecas_taskdag nimblecas_taskdag_sgee
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME planning_dist_tests COMMAND planning_dist_tests)

add_executable(csp_compile_tests tests/csp_compile_tests.cpp)
target_link_libraries(csp_compile_tests
  PRIVATE nimblecas_csp_compile nimblecas_csp nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME csp_compile_tests COMMAND csp_compile_tests)

add_executable(csp_dist_tests tests/csp_dist_tests.cpp)
target_link_libraries(csp_dist_tests
  PRIVATE nimblecas_csp_dist nimblecas_csp nimblecas_taskdag nimblecas_taskdag_sgee
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME csp_dist_tests COMMAND csp_dist_tests)

add_executable(logic_dist_tests tests/logic_dist_tests.cpp)
target_link_libraries(logic_dist_tests
  PRIVATE nimblecas_logic_dist nimblecas_logic_parser nimblecas_logic
          nimblecas_taskdag nimblecas_taskdag_sgee nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME logic_dist_tests COMMAND logic_dist_tests)

add_executable(planning_tests tests/planning_tests.cpp)
target_link_libraries(planning_tests
  PRIVATE nimblecas_planning nimblecas_core nimblecas_testing std_module)
add_test(NAME planning_tests COMMAND planning_tests)

add_executable(csp_tests tests/csp_tests.cpp)
target_link_libraries(csp_tests
  PRIVATE nimblecas_csp nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME csp_tests COMMAND csp_tests)

add_executable(bandsolve_tests tests/bandsolve_tests.cpp)
target_link_libraries(bandsolve_tests
  PRIVATE nimblecas_bandsolve nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME bandsolve_tests COMMAND bandsolve_tests)

add_executable(sde_tests tests/sde_tests.cpp)
target_link_libraries(sde_tests
  PRIVATE nimblecas_sde nimblecas_nlsolve nimblecas_parallel nimblecas_rng nimblecas_core
          nimblecas_testing std_module)
add_test(NAME sde_tests COMMAND sde_tests)

add_executable(dae_tests tests/dae_tests.cpp)
target_link_libraries(dae_tests
  PRIVATE nimblecas_dae nimblecas_ode nimblecas_matrix nimblecas_powerseries nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME dae_tests COMMAND dae_tests)

add_executable(daenl_tests tests/daenl_tests.cpp)
target_link_libraries(daenl_tests
  PRIVATE nimblecas_daenl nimblecas_dae nimblecas_powerseries nimblecas_symbolic
          nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME daenl_tests COMMAND daenl_tests)

add_executable(pde_tests tests/pde_tests.cpp)
target_link_libraries(pde_tests
  PRIVATE nimblecas_pde nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME pde_tests COMMAND pde_tests)

add_executable(dde_tests tests/dde_tests.cpp)
target_link_libraries(dde_tests
  PRIVATE nimblecas_dde nimblecas_powerseries nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME dde_tests COMMAND dde_tests)

add_executable(ode_tests tests/ode_tests.cpp)
target_link_libraries(ode_tests
  PRIVATE nimblecas_ode nimblecas_perturbation nimblecas_powerseries nimblecas_ratpoly
          nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME ode_tests COMMAND ode_tests)

add_executable(perturbation_tests tests/perturbation_tests.cpp)
target_link_libraries(perturbation_tests
  PRIVATE nimblecas_perturbation nimblecas_powerseries nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME perturbation_tests COMMAND perturbation_tests)

add_executable(svgplot_tests tests/svgplot_tests.cpp)
target_link_libraries(svgplot_tests
  PRIVATE nimblecas_svgplot nimblecas_core nimblecas_testing std_module)
add_test(NAME svgplot_tests COMMAND svgplot_tests)

add_executable(latex_tests tests/latex_tests.cpp)
target_link_libraries(latex_tests
  PRIVATE nimblecas_latex nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME latex_tests COMMAND latex_tests)

add_executable(evalnum_tests tests/evalnum_tests.cpp)
target_link_libraries(evalnum_tests
  PRIVATE nimblecas_evalnum nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME evalnum_tests COMMAND evalnum_tests)

add_executable(webexport_tests tests/webexport_tests.cpp)
target_link_libraries(webexport_tests
  PRIVATE nimblecas_webexport nimblecas_latex nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME webexport_tests COMMAND webexport_tests)

add_executable(series_tests tests/series_tests.cpp)
target_link_libraries(series_tests
  PRIVATE nimblecas_series nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME series_tests COMMAND series_tests)

add_executable(laplace_tests tests/laplace_tests.cpp)
target_link_libraries(laplace_tests
  PRIVATE nimblecas_laplace nimblecas_simplify nimblecas_symbolic nimblecas_cache
          nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME laplace_tests COMMAND laplace_tests)

add_executable(ztransform_tests tests/ztransform_tests.cpp)
target_link_libraries(ztransform_tests
  PRIVATE nimblecas_ztransform nimblecas_simplify nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME ztransform_tests COMMAND ztransform_tests)

add_executable(kalman_tests tests/kalman_tests.cpp)
target_link_libraries(kalman_tests
  PRIVATE nimblecas_kalman nimblecas_core nimblecas_testing std_module)
add_test(NAME kalman_tests COMMAND kalman_tests)

add_executable(dsp_tests tests/dsp_tests.cpp)
target_link_libraries(dsp_tests
  PRIVATE nimblecas_dsp nimblecas_core nimblecas_testing std_module)
add_test(NAME dsp_tests COMMAND dsp_tests)

add_executable(jit_tests tests/jit_tests.cpp)
target_link_libraries(jit_tests
  PRIVATE nimblecas_jit nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME jit_tests COMMAND jit_tests)

add_executable(symbolic_tests tests/symbolic_tests.cpp)
target_link_libraries(symbolic_tests
  PRIVATE nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME symbolic_tests COMMAND symbolic_tests)

add_executable(simplify_tests tests/simplify_tests.cpp)
target_link_libraries(simplify_tests
  PRIVATE nimblecas_simplify nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME simplify_tests COMMAND simplify_tests)

add_executable(cache_tests tests/cache_tests.cpp)
target_link_libraries(cache_tests
  PRIVATE nimblecas_cache nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME cache_tests COMMAND cache_tests)

add_executable(diff_tests tests/diff_tests.cpp)
target_link_libraries(diff_tests
  PRIVATE nimblecas_diff nimblecas_parallel nimblecas_simplify nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME diff_tests COMMAND diff_tests)

add_executable(vectorcalc_tests tests/vectorcalc_tests.cpp)
target_link_libraries(vectorcalc_tests
  PRIVATE nimblecas_vectorcalc nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME vectorcalc_tests COMMAND vectorcalc_tests)

add_executable(limits_tests tests/limits_tests.cpp)
target_link_libraries(limits_tests
  PRIVATE nimblecas_limits nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME limits_tests COMMAND limits_tests)

add_executable(tensor_algebra_tests tests/tensor_algebra_tests.cpp)
target_link_libraries(tensor_algebra_tests
  PRIVATE nimblecas_tensor_algebra nimblecas_tensor nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME tensor_algebra_tests COMMAND tensor_algebra_tests)

add_executable(diffgeom_tests tests/diffgeom_tests.cpp)
target_link_libraries(diffgeom_tests
  PRIVATE nimblecas_diffgeom nimblecas_tensor_algebra nimblecas_tensor nimblecas_evalnum
          nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME diffgeom_tests COMMAND diffgeom_tests)

add_executable(tensor_tests tests/tensor_tests.cpp)
target_link_libraries(tensor_tests
  PRIVATE nimblecas_tensor nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME tensor_tests COMMAND tensor_tests)

add_executable(forms_tests tests/forms_tests.cpp)
target_link_libraries(forms_tests
  PRIVATE nimblecas_forms nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME forms_tests COMMAND forms_tests)

add_executable(smc_tests tests/smc_tests.cpp)
target_link_libraries(smc_tests
  PRIVATE nimblecas_smc nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME smc_tests COMMAND smc_tests)

add_executable(reader_tests tests/reader_tests.cpp)
target_link_libraries(reader_tests
  PRIVATE nimblecas_reader nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME reader_tests COMMAND reader_tests)

add_executable(execdoc_tests tests/execdoc_tests.cpp)
target_link_libraries(execdoc_tests
  PRIVATE nimblecas_execdoc nimblecas_render_checks nimblecas_library nimblecas_standard_library nimblecas_reader nimblecas_latex nimblecas_diff
          nimblecas_simplify nimblecas_symbolic nimblecas_cache nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME execdoc_tests COMMAND execdoc_tests)

add_executable(execdoc_multimethod_tests tests/execdoc_multimethod_tests.cpp)
target_link_libraries(execdoc_multimethod_tests
  PRIVATE nimblecas_execdoc nimblecas_reader nimblecas_latex nimblecas_diff
          nimblecas_simplify nimblecas_symbolic nimblecas_cache nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME execdoc_multimethod_tests COMMAND execdoc_multimethod_tests)

add_executable(mechanics_tests tests/mechanics_tests.cpp)
target_link_libraries(mechanics_tests
  PRIVATE nimblecas_mechanics nimblecas_expand nimblecas_diff nimblecas_simplify
          nimblecas_symbolic nimblecas_cache nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME mechanics_tests COMMAND mechanics_tests)

add_executable(special_tests tests/special_tests.cpp)
target_link_libraries(special_tests
  PRIVATE nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME special_tests COMMAND special_tests)

add_executable(special_real_tests tests/special_real_tests.cpp)
target_link_libraries(special_real_tests
  PRIVATE nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME special_real_tests COMMAND special_real_tests)

add_executable(special_families_tests tests/special_families_tests.cpp)
target_link_libraries(special_families_tests
  PRIVATE nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME special_families_tests COMMAND special_families_tests)

add_executable(special_complex_tests tests/special_complex_tests.cpp)
target_link_libraries(special_complex_tests
  PRIVATE nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME special_complex_tests COMMAND special_complex_tests)

add_executable(special_classical_tests tests/special_classical_tests.cpp)
target_link_libraries(special_classical_tests
  PRIVATE nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME special_classical_tests COMMAND special_classical_tests)

add_executable(fractional_tests tests/fractional_tests.cpp)
target_link_libraries(fractional_tests
  PRIVATE nimblecas_fractional nimblecas_core nimblecas_testing std_module)
add_test(NAME fractional_tests COMMAND fractional_tests)
add_executable(quaternion_tests tests/quaternion_tests.cpp)
target_link_libraries(quaternion_tests
  PRIVATE nimblecas_quaternion nimblecas_core nimblecas_testing std_module)
add_test(NAME quaternion_tests COMMAND quaternion_tests)

add_executable(hypercomplex_products_tests tests/hypercomplex_products_tests.cpp)
target_link_libraries(hypercomplex_products_tests
  PRIVATE nimblecas_hypercomplex_products nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME hypercomplex_products_tests COMMAND hypercomplex_products_tests)

add_executable(hypercomplex_tests tests/hypercomplex_tests.cpp)
target_link_libraries(hypercomplex_tests
  PRIVATE nimblecas_hypercomplex nimblecas_core nimblecas_testing std_module)
add_test(NAME hypercomplex_tests COMMAND hypercomplex_tests)

add_executable(cayley_dickson_tests tests/cayley_dickson_tests.cpp)
target_link_libraries(cayley_dickson_tests
  PRIVATE nimblecas_cayley_dickson nimblecas_quaternion nimblecas_bigrational nimblecas_bigint nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME cayley_dickson_tests COMMAND cayley_dickson_tests)

add_executable(inner_outer_tests tests/inner_outer_tests.cpp)
target_link_libraries(inner_outer_tests
  PRIVATE nimblecas_inner_outer nimblecas_bigint nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_exact_complex nimblecas_polynomial_zeros
          nimblecas_core nimblecas_testing std_module)
add_test(NAME inner_outer_tests COMMAND inner_outer_tests)

add_executable(polynomial_zeros_tests tests/polynomial_zeros_tests.cpp)
target_link_libraries(polynomial_zeros_tests
  PRIVATE nimblecas_polynomial_zeros nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_exact_complex
          nimblecas_core nimblecas_testing std_module)
add_test(NAME polynomial_zeros_tests COMMAND polynomial_zeros_tests)

add_executable(barnes_functions_tests tests/barnes_functions_tests.cpp)
target_link_libraries(barnes_functions_tests
  PRIVATE nimblecas_barnes_functions nimblecas_railway nimblecas_bigfloat nimblecas_big_ball nimblecas_big_complex nimblecas_big_zeta
          nimblecas_core nimblecas_testing std_module)
add_test(NAME barnes_functions_tests COMMAND barnes_functions_tests)

add_executable(exact_complex_tests tests/exact_complex_tests.cpp)
target_link_libraries(exact_complex_tests
  PRIVATE nimblecas_exact_complex nimblecas_bigint nimblecas_bigrational
          nimblecas_core nimblecas_testing std_module)
add_test(NAME exact_complex_tests COMMAND exact_complex_tests)

add_executable(schur_interpolation_tests tests/schur_interpolation_tests.cpp)
target_link_libraries(schur_interpolation_tests
  PRIVATE nimblecas_schur_interpolation nimblecas_bigint nimblecas_bigrational nimblecas_exact_complex
          nimblecas_core nimblecas_testing std_module)
add_test(NAME schur_interpolation_tests COMMAND schur_interpolation_tests)

add_executable(euler_constants_tests tests/euler_constants_tests.cpp)
target_link_libraries(euler_constants_tests
  PRIVATE nimblecas_euler_constants nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball
          nimblecas_core nimblecas_testing std_module)
add_test(NAME euler_constants_tests COMMAND euler_constants_tests)

add_executable(hadamard_products_tests tests/hadamard_products_tests.cpp)
target_link_libraries(hadamard_products_tests
  PRIVATE nimblecas_hadamard_products nimblecas_symbolic nimblecas_expr_operators nimblecas_bigfloat nimblecas_big_ball nimblecas_big_complex nimblecas_big_zeta nimblecas_entire_growth
          nimblecas_core nimblecas_testing std_module)
add_test(NAME hadamard_products_tests COMMAND hadamard_products_tests)

add_executable(big_zeta_tests tests/big_zeta_tests.cpp)
target_link_libraries(big_zeta_tests
  PRIVATE nimblecas_big_zeta nimblecas_railway nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_diophantine
          nimblecas_core nimblecas_testing std_module)
add_test(NAME big_zeta_tests COMMAND big_zeta_tests)

add_executable(big_complex_tests tests/big_complex_tests.cpp)
target_link_libraries(big_complex_tests
  PRIVATE nimblecas_big_complex nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball
          nimblecas_core nimblecas_testing std_module)
add_test(NAME big_complex_tests COMMAND big_complex_tests)

add_executable(entire_growth_tests tests/entire_growth_tests.cpp)
target_link_libraries(entire_growth_tests
  PRIVATE nimblecas_entire_growth nimblecas_complex_expressions nimblecas_tensor_algebra nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_expr_operators
          nimblecas_core nimblecas_testing std_module)
add_test(NAME entire_growth_tests COMMAND entire_growth_tests)

add_executable(blaschke_maps_tests tests/blaschke_maps_tests.cpp)
target_link_libraries(blaschke_maps_tests
  PRIVATE nimblecas_blaschke_maps 
          nimblecas_core nimblecas_testing std_module)
add_test(NAME blaschke_maps_tests COMMAND blaschke_maps_tests)

add_executable(mittag_leffler_tests tests/mittag_leffler_tests.cpp)
target_link_libraries(mittag_leffler_tests
  PRIVATE nimblecas_mittag_leffler 
          nimblecas_core nimblecas_testing std_module)
add_test(NAME mittag_leffler_tests COMMAND mittag_leffler_tests)

add_executable(euler_products_tests tests/euler_products_tests.cpp)
target_link_libraries(euler_products_tests
  PRIVATE nimblecas_euler_products nimblecas_special
          nimblecas_core nimblecas_testing std_module)
add_test(NAME euler_products_tests COMMAND euler_products_tests)

add_executable(multiple_gamma_tests tests/multiple_gamma_tests.cpp)
target_link_libraries(multiple_gamma_tests
  PRIVATE nimblecas_multiple_gamma nimblecas_special
          nimblecas_core nimblecas_testing std_module)
add_test(NAME multiple_gamma_tests COMMAND multiple_gamma_tests)

add_executable(q_products_tests tests/q_products_tests.cpp)
target_link_libraries(q_products_tests
  PRIVATE nimblecas_q_products nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME q_products_tests COMMAND q_products_tests)

add_executable(eta_quotients_tests tests/eta_quotients_tests.cpp)
target_link_libraries(eta_quotients_tests
  PRIVATE nimblecas_eta_quotients nimblecas_bigint nimblecas_bigrational nimblecas_q_products
          nimblecas_core nimblecas_testing std_module)
add_test(NAME eta_quotients_tests COMMAND eta_quotients_tests)

add_executable(weyl_algebra_tests tests/weyl_algebra_tests.cpp)
target_link_libraries(weyl_algebra_tests
  PRIVATE nimblecas_weyl_algebra nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME weyl_algebra_tests COMMAND weyl_algebra_tests)

add_executable(clifford_calculus_tests tests/clifford_calculus_tests.cpp)
target_link_libraries(clifford_calculus_tests
  PRIVATE nimblecas_clifford_calculus nimblecas_clifford_algebra nimblecas_bigrational nimblecas_bigint nimblecas_forms nimblecas_symbolic nimblecas_tensor_algebra
          nimblecas_core nimblecas_testing std_module)
add_test(NAME clifford_calculus_tests COMMAND clifford_calculus_tests)

add_executable(conformal_algebra_tests tests/conformal_algebra_tests.cpp)
target_link_libraries(conformal_algebra_tests
  PRIVATE nimblecas_conformal_algebra nimblecas_clifford_algebra nimblecas_clifford_versors nimblecas_projective_algebra nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME conformal_algebra_tests COMMAND conformal_algebra_tests)

add_executable(projective_algebra_tests tests/projective_algebra_tests.cpp)
target_link_libraries(projective_algebra_tests
  PRIVATE nimblecas_projective_algebra nimblecas_clifford_algebra nimblecas_clifford_versors nimblecas_quaternion nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME projective_algebra_tests COMMAND projective_algebra_tests)

add_executable(clifford_versors_tests tests/clifford_versors_tests.cpp)
target_link_libraries(clifford_versors_tests
  PRIVATE nimblecas_clifford_versors nimblecas_clifford_algebra nimblecas_quaternion nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME clifford_versors_tests COMMAND clifford_versors_tests)

add_executable(clifford_blades_tests tests/clifford_blades_tests.cpp)
target_link_libraries(clifford_blades_tests
  PRIVATE nimblecas_clifford_blades nimblecas_clifford_algebra nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME clifford_blades_tests COMMAND clifford_blades_tests)

add_executable(gamma_matrices_tests tests/gamma_matrices_tests.cpp)
target_link_libraries(gamma_matrices_tests
  PRIVATE nimblecas_gamma_matrices nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly nimblecas_symbolic nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME gamma_matrices_tests COMMAND gamma_matrices_tests)

add_executable(clifford_structure_tests tests/clifford_structure_tests.cpp)
target_link_libraries(clifford_structure_tests
  PRIVATE nimblecas_clifford_structure nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_quaternion nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME clifford_structure_tests COMMAND clifford_structure_tests)

add_executable(clifford_algebra_tests tests/clifford_algebra_tests.cpp)
target_link_libraries(clifford_algebra_tests
  PRIVATE nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_bigrational nimblecas_bigint nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME clifford_algebra_tests COMMAND clifford_algebra_tests)

add_executable(hypercomplex_integers_tests tests/hypercomplex_integers_tests.cpp)
target_link_libraries(hypercomplex_integers_tests
  PRIVATE nimblecas_hypercomplex_integers nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME hypercomplex_integers_tests COMMAND hypercomplex_integers_tests)

add_executable(octonion_symmetry_tests tests/octonion_symmetry_tests.cpp)
target_link_libraries(octonion_symmetry_tests
  PRIVATE nimblecas_octonion_symmetry nimblecas_cayley_dickson_laws nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME octonion_symmetry_tests COMMAND octonion_symmetry_tests)

add_executable(cayley_dickson_laws_tests tests/cayley_dickson_laws_tests.cpp)
target_link_libraries(cayley_dickson_laws_tests
  PRIVATE nimblecas_cayley_dickson_laws nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint
          nimblecas_core nimblecas_testing std_module)
add_test(NAME cayley_dickson_laws_tests COMMAND cayley_dickson_laws_tests)

add_executable(distributions_tests tests/distributions_tests.cpp)
target_link_libraries(distributions_tests
  PRIVATE nimblecas_distributions nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME distributions_tests COMMAND distributions_tests)

add_executable(random_variables_tests tests/random_variables_tests.cpp)
target_link_libraries(random_variables_tests
  PRIVATE nimblecas_random_variables nimblecas_distributions nimblecas_evalnum nimblecas_bigrational
          nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME random_variables_tests COMMAND random_variables_tests)

add_executable(processes_tests tests/processes_tests.cpp)
target_link_libraries(processes_tests
  PRIVATE nimblecas_processes nimblecas_distributions nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME processes_tests COMMAND processes_tests)

# ---- nimblecas.testing itself ----
add_executable(testing_tests tests/testing_tests.cpp)
target_link_libraries(testing_tests PRIVATE nimblecas_testing std_module)
add_test(NAME testing_tests COMMAND testing_tests)

# ---- Fuzz tests (Rule 76) ----
add_executable(fuzz_tests tests/fuzz_tests.cpp)
target_link_libraries(fuzz_tests
  PRIVATE nimblecas_fuzz nimblecas_testing nimblecas_core std_module)
add_test(NAME fuzz_tests COMMAND fuzz_tests)

# nimblecas_add_fuzz(<module> [extra libraries...]): the target <module>_fuzz from
# tests/fuzz/<module>_fuzz.cpp. The timeout turns a hang into a failure.
add_library(nimblecas_scene_fuzz STATIC)
target_sources(nimblecas_scene_fuzz PUBLIC FILE_SET CXX_MODULES FILES tests/support/scene_fuzz.cppm)
target_sources(nimblecas_scene_fuzz PRIVATE tests/support/scene_fuzz.cpp)
target_link_libraries(nimblecas_scene_fuzz
  PUBLIC nimblecas_fuzz nimblecas_plot nimblecas_graphics nimblecas_render_checks nimblecas_core std_module)

function(nimblecas_add_fuzz module)
  add_executable(${module}_fuzz tests/fuzz/${module}_fuzz.cpp)
  target_link_libraries(${module}_fuzz
    PRIVATE nimblecas_${module} nimblecas_fuzz nimblecas_core std_module ${ARGN})
  add_test(NAME ${module}_fuzz COMMAND ${module}_fuzz)
  set_tests_properties(${module}_fuzz PROPERTIES LABELS fuzz TIMEOUT 300)
endfunction()
nimblecas_add_fuzz(risch nimblecas_symint nimblecas_diff nimblecas_expr_operators nimblecas_simplify nimblecas_symbolic nimblecas_evalnum nimblecas_rewrite nimblecas_ratpoly nimblecas_integrate nimblecas_rothstein nimblecas_algnum nimblecas_algpoly nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(ball_evaluation nimblecas_big_ball nimblecas_bigfloat nimblecas_bigrational nimblecas_bigint nimblecas_evalnum nimblecas_symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(zero_test nimblecas_symbolic nimblecas_bigrational nimblecas_bigint nimblecas_evalnum nimblecas_fuzz_exact)
nimblecas_add_fuzz(elementary_tower nimblecas_ball_evaluation nimblecas_big_ball nimblecas_symbolic nimblecas_bigrational nimblecas_bigint nimblecas_fuzz_exact)
nimblecas_add_fuzz(rewrite nimblecas_expr_operators nimblecas_symbolic nimblecas_bigrational nimblecas_bigint nimblecas_evalnum nimblecas_complex_expressions nimblecas_fuzz_exact)
nimblecas_add_fuzz(mvresultant nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint nimblecas_bigratpoly nimblecas_bigresultant nimblecas_bigmatrix)
nimblecas_add_fuzz(core)
nimblecas_add_fuzz(railway)
nimblecas_add_fuzz(byte_stream)
nimblecas_add_fuzz(field_tower nimblecas_bigalgnum nimblecas_bigrational nimblecas_bigratpoly nimblecas_bigalgpoly nimblecas_bigfactor nimblecas_bigfrobenius nimblecas_bigmatrix nimblecas_bigresultant)
nimblecas_add_fuzz(rational_tools nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(search_dist nimblecas_search nimblecas_taskdag nimblecas_fuzz_damage)
nimblecas_add_fuzz(expression_ratio nimblecas_rational_tools nimblecas_symbolic nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(semigroup nimblecas_rational_tools nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(sat_dist nimblecas_sat nimblecas_taskdag nimblecas_fuzz_damage)
nimblecas_add_fuzz(planning_dist nimblecas_planning nimblecas_taskdag nimblecas_fuzz_damage)
nimblecas_add_fuzz(task_batches nimblecas_taskdag)
nimblecas_add_fuzz(montecarlo)
nimblecas_add_fuzz(taskdag_sched nimblecas_taskdag nimblecas_parallel)
nimblecas_add_fuzz(sat_compile nimblecas_sat)
nimblecas_add_fuzz(modgcd_dist nimblecas_polynomial nimblecas_bigint nimblecas_numbertheory nimblecas_taskdag nimblecas_modgcd)
nimblecas_add_fuzz(hmm nimblecas_ratpoly nimblecas_matrix)
nimblecas_add_fuzz(interpolation nimblecas_ratpoly nimblecas_roots)
nimblecas_add_fuzz(extrapolation nimblecas_ratpoly)
nimblecas_add_fuzz(stats nimblecas_ratpoly nimblecas_matrix)
nimblecas_add_fuzz(numeric)
nimblecas_add_fuzz(mcmc)
nimblecas_add_fuzz(perturbation nimblecas_ratpoly nimblecas_powerseries)
nimblecas_add_fuzz(polyexpr nimblecas_polynomial nimblecas_symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(pdeham nimblecas_ratpoly nimblecas_symbolic)
nimblecas_add_fuzz(daenl nimblecas_ratpoly nimblecas_symbolic nimblecas_powerseries nimblecas_dae)
nimblecas_add_fuzz(ode nimblecas_ratpoly nimblecas_powerseries)
nimblecas_add_fuzz(laplace nimblecas_symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(ztransform nimblecas_symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(fft)
nimblecas_add_fuzz(evalnum nimblecas_symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(singpert nimblecas_evalnum nimblecas_symbolic nimblecas_ratpoly)
nimblecas_add_fuzz(integrate nimblecas_ratpoly nimblecas_rothstein)
nimblecas_add_fuzz(dynamics nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(dsp)
nimblecas_add_fuzz(doubledouble nimblecas_bigfloat)
nimblecas_add_fuzz(constants nimblecas_bigfloat)
nimblecas_add_fuzz(dde nimblecas_ratpoly nimblecas_powerseries)
nimblecas_add_fuzz(special)

# Damaged payloads, shared by the fuzz tests of the distributed modules.
add_library(nimblecas_fuzz_damage STATIC)
target_sources(nimblecas_fuzz_damage PUBLIC
  FILE_SET CXX_MODULES FILES tests/fuzz/damage.cppm)
target_link_libraries(nimblecas_fuzz_damage PUBLIC nimblecas_taskdag nimblecas_core std_module)

# Domains for the exact and symbolic types, shared by the fuzz tests of the modules that use them.
add_library(nimblecas_fuzz_exact STATIC)
target_sources(nimblecas_fuzz_exact PUBLIC
  FILE_SET CXX_MODULES FILES tests/fuzz/exact.cppm
  tests/fuzz/exact_bigrational.cppm
  tests/fuzz/exact_rational.cppm
  tests/fuzz/exact_ratpoly.cppm
  tests/fuzz/exact_polynomial.cppm
  tests/fuzz/exact_bigratpoly.cppm
  tests/fuzz/exact_matrix.cppm
  tests/fuzz/exact_symbolic.cppm
  tests/fuzz/exact_values.cppm
  tests/fuzz/exact_bigmatrix.cppm)
target_sources(nimblecas_fuzz_exact PRIVATE tests/fuzz/exact.cpp
  tests/fuzz/exact_bigrational.cpp
  tests/fuzz/exact_rational.cpp
  tests/fuzz/exact_ratpoly.cpp
  tests/fuzz/exact_matrix.cpp
  tests/fuzz/exact_symbolic.cpp
  tests/fuzz/exact_values.cpp
  tests/fuzz/exact_bigmatrix.cpp)
target_link_libraries(nimblecas_fuzz_exact
  PUBLIC nimblecas_fuzz nimblecas_bigmatrix nimblecas_matrix nimblecas_bigratpoly nimblecas_ratpoly
         nimblecas_polynomial nimblecas_bigrational nimblecas_bigint nimblecas_symbolic
         nimblecas_core std_module)
# Domains for graphs, shared by the fuzz tests of the graph modules.
add_library(nimblecas_fuzz_graphs STATIC)
target_sources(nimblecas_fuzz_graphs PUBLIC
  FILE_SET CXX_MODULES FILES tests/fuzz/graphs.cppm)
target_sources(nimblecas_fuzz_graphs PRIVATE tests/fuzz/graphs.cpp)
target_link_libraries(nimblecas_fuzz_graphs
  PUBLIC nimblecas_fuzz nimblecas_graph nimblecas_core std_module)
nimblecas_add_fuzz(bigint nimblecas_fuzz_exact)
nimblecas_add_fuzz(ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(sat)
nimblecas_add_fuzz(wavelets nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(wavelet_design)
nimblecas_add_fuzz(dual_tree nimblecas_wavelets nimblecas_dense_matrix)
nimblecas_add_fuzz(interval_wavelets nimblecas_wavelet_design nimblecas_wavelets nimblecas_dense_matrix)
nimblecas_add_fuzz(adaptive)
nimblecas_add_fuzz(spectra)
nimblecas_add_fuzz(filters nimblecas_ratpoly)
nimblecas_add_fuzz(filter nimblecas_rng)
nimblecas_add_fuzz(transforms nimblecas_bigint nimblecas_fft)
nimblecas_add_fuzz(maxsat)
nimblecas_add_fuzz(eigensolve)
nimblecas_add_fuzz(dense_matrix)
nimblecas_add_fuzz(collocation nimblecas_eigensolve nimblecas_quadrature)
nimblecas_add_fuzz(quadrature)
nimblecas_add_fuzz(conic_programming nimblecas_statbase nimblecas_lp nimblecas_ratpoly)
nimblecas_add_fuzz(sparse_stiff nimblecas_odesolve nimblecas_sparse_newton nimblecas_stationary)
nimblecas_add_fuzz(sparse_newton nimblecas_stationary)
nimblecas_add_fuzz(parametric_bvp nimblecas_odesolve)
nimblecas_add_fuzz(region_quadrature nimblecas_quadrature)
nimblecas_add_fuzz(scattered_interpolation)
nimblecas_add_fuzz(dense_solvers nimblecas_statbase)
nimblecas_add_fuzz(grid_interpolation)
nimblecas_add_fuzz(numerical_limits)
nimblecas_add_fuzz(oscillatory nimblecas_quadrature)
nimblecas_add_fuzz(interval_arithmetic nimblecas_bigfloat nimblecas_doubledouble)
nimblecas_add_fuzz(certified_roots nimblecas_interval_arithmetic)
nimblecas_add_fuzz(distributions nimblecas_quadrature nimblecas_rng nimblecas_special)
nimblecas_add_fuzz(processes nimblecas_distributions nimblecas_rng)
nimblecas_add_fuzz(random_variables nimblecas_distributions nimblecas_evalnum nimblecas_bigrational nimblecas_symbolic)
nimblecas_add_fuzz(odesolve)
nimblecas_add_fuzz(kalman)
nimblecas_add_fuzz(astrodynamics)
nimblecas_add_fuzz(astro_time)
nimblecas_add_fuzz(orbit_perturbations)
nimblecas_add_fuzz(orbit_determination)
nimblecas_add_fuzz(three_body)
nimblecas_add_fuzz(low_thrust)
nimblecas_add_fuzz(orbit_families)
nimblecas_add_fuzz(regularisation)
nimblecas_add_fuzz(stationary)
nimblecas_add_fuzz(library nimblecas_fuzz_exact nimblecas_value_fuzz nimblecas_dense_matrix)
nimblecas_add_fuzz(execdoc nimblecas_bigint nimblecas_library nimblecas_standard_library nimblecas_symbolic)
nimblecas_add_fuzz(catalog)
nimblecas_add_fuzz(umbral nimblecas_fuzz_exact)
nimblecas_add_fuzz(fractional nimblecas_fuzz_exact)
nimblecas_add_fuzz(graph nimblecas_bigint)
nimblecas_add_fuzz(integers nimblecas_fuzz_exact)
nimblecas_add_fuzz(finite_field nimblecas_bigint)
nimblecas_add_fuzz(permutation_group nimblecas_bigint)
nimblecas_add_fuzz(abelian_group nimblecas_fuzz_exact nimblecas_bigfrobenius)
nimblecas_add_fuzz(galois nimblecas_finite_field nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(numberfield nimblecas_finite_field nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(diophantine nimblecas_fuzz_exact)
nimblecas_add_fuzz(padic nimblecas_fuzz_exact nimblecas_integers)

# ---- nimblecas.sorting : internal and external sorting, selection, merging, networks ----
add_library(nimblecas_sorting ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sorting PUBLIC
  FILE_SET CXX_MODULES FILES src/sorting/sorting.cppm)
target_sources(nimblecas_sorting PRIVATE src/sorting/sorting.cpp)
target_link_libraries(nimblecas_sorting
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(sorting_tests tests/sorting_tests.cpp)
target_link_libraries(sorting_tests
  PRIVATE nimblecas_sorting nimblecas_core nimblecas_testing std_module)
add_test(NAME sorting_tests COMMAND sorting_tests)
nimblecas_add_fuzz(sorting)

# ---- nimblecas.tableaux : Young tableaux, hook lengths, Robinson-Schensted-Knuth, jeu de taquin ----
add_library(nimblecas_tableaux ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tableaux PUBLIC
  FILE_SET CXX_MODULES FILES src/tableaux/tableaux.cppm)
target_sources(nimblecas_tableaux PRIVATE src/tableaux/tableaux.cpp)
target_link_libraries(nimblecas_tableaux
  PUBLIC nimblecas_bigint nimblecas_core std_module)
add_executable(tableaux_tests tests/tableaux_tests.cpp)
target_link_libraries(tableaux_tests
  PRIVATE nimblecas_tableaux nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME tableaux_tests COMMAND tableaux_tests)
nimblecas_add_fuzz(tableaux nimblecas_bigint)

# ---- nimblecas.search_structures : ordered search, balanced trees, tries, hashing, priority queues ----
add_library(nimblecas_search_structures ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_search_structures PUBLIC
  FILE_SET CXX_MODULES FILES src/search_structures/search_structures.cppm)
target_sources(nimblecas_search_structures PRIVATE src/search_structures/search_structures.cpp)
target_link_libraries(nimblecas_search_structures
  PUBLIC nimblecas_rng nimblecas_core std_module)
add_executable(search_structures_tests tests/search_structures_tests.cpp)
target_link_libraries(search_structures_tests
  PRIVATE nimblecas_search_structures nimblecas_core nimblecas_testing std_module)
add_test(NAME search_structures_tests COMMAND search_structures_tests)
nimblecas_add_fuzz(search_structures)

# ---- nimblecas.string_search : matching, suffix arrays and automata, palindromes, approximate search ----
add_library(nimblecas_string_search ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_string_search PUBLIC
  FILE_SET CXX_MODULES FILES src/string_search/string_search.cppm)
target_sources(nimblecas_string_search PRIVATE src/string_search/string_search.cpp)
target_link_libraries(nimblecas_string_search
  PUBLIC nimblecas_core std_module)
add_executable(string_search_tests tests/string_search_tests.cpp)
target_link_libraries(string_search_tests
  PRIVATE nimblecas_string_search nimblecas_core nimblecas_testing std_module)
add_test(NAME string_search_tests COMMAND string_search_tests)
nimblecas_add_fuzz(string_search nimblecas_search)

# ---- nimblecas.combinatorial_generation : lazy sequences of combinatorial objects with ranks ----
add_library(nimblecas_combinatorial_generation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_combinatorial_generation PUBLIC
  FILE_SET CXX_MODULES FILES src/combinatorial_generation/combinatorial_generation.cppm)
target_sources(nimblecas_combinatorial_generation PRIVATE src/combinatorial_generation/combinatorial_generation.cpp)
target_link_libraries(nimblecas_combinatorial_generation
  PUBLIC nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_bigcombinatorics)
add_executable(combinatorial_generation_tests tests/combinatorial_generation_tests.cpp)
target_link_libraries(combinatorial_generation_tests
  PRIVATE nimblecas_combinatorial_generation nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME combinatorial_generation_tests COMMAND combinatorial_generation_tests)
nimblecas_add_fuzz(combinatorial_generation nimblecas_bigint nimblecas_bigcombinatorics)

# ---- nimblecas.boolean_functions : truth tables, covers, chains, decision diagrams, words ----
add_library(nimblecas_boolean_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_boolean_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/boolean_functions/boolean_functions.cppm)
target_sources(nimblecas_boolean_functions PRIVATE src/boolean_functions/boolean_functions.cpp src/boolean_functions/bits.cpp src/boolean_functions/diagrams.cpp)
target_link_libraries(nimblecas_boolean_functions
  PUBLIC nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_ratpoly nimblecas_lp)
add_executable(boolean_functions_tests tests/boolean_functions_tests.cpp)
target_link_libraries(boolean_functions_tests
  PRIVATE nimblecas_boolean_functions nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME boolean_functions_tests COMMAND boolean_functions_tests)
nimblecas_add_fuzz(boolean_functions nimblecas_bigint)

# ---- nimblecas.random_tests : random number generators, their theory and tests ----
add_library(nimblecas_random_tests ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_random_tests PUBLIC
  FILE_SET CXX_MODULES FILES src/random_tests/random_tests.cppm)
target_sources(nimblecas_random_tests PRIVATE src/random_tests/random_tests.cpp)
target_link_libraries(nimblecas_random_tests
  PUBLIC nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_integers nimblecas_diophantine nimblecas_special)
add_executable(random_tests_tests tests/random_tests_tests.cpp)
target_link_libraries(random_tests_tests
  PRIVATE nimblecas_random_tests nimblecas_bigint nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME random_tests_tests COMMAND random_tests_tests)
nimblecas_add_fuzz(random_tests nimblecas_bigint)

# ---- nimblecas.arithmetic_algorithms : fast long arithmetic, number systems, addition chains ----
add_library(nimblecas_arithmetic_algorithms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_arithmetic_algorithms PUBLIC
  FILE_SET CXX_MODULES FILES src/arithmetic_algorithms/arithmetic_algorithms.cppm)
target_sources(nimblecas_arithmetic_algorithms PRIVATE src/arithmetic_algorithms/arithmetic_algorithms.cpp src/arithmetic_algorithms/common_divisor.cpp src/arithmetic_algorithms/long_arithmetic.cpp)
target_link_libraries(nimblecas_arithmetic_algorithms
  PUBLIC nimblecas_bigint nimblecas_core std_module)
add_executable(arithmetic_algorithms_tests tests/arithmetic_algorithms_tests.cpp)
target_link_libraries(arithmetic_algorithms_tests
  PRIVATE nimblecas_arithmetic_algorithms nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME arithmetic_algorithms_tests COMMAND arithmetic_algorithms_tests)
nimblecas_add_fuzz(arithmetic_algorithms nimblecas_bigint)

# ---- nimblecas.classic_algorithms : trees, Huffman codes, storage models, squares, cycles ----
add_library(nimblecas_classic_algorithms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_classic_algorithms PUBLIC
  FILE_SET CXX_MODULES FILES src/classic_algorithms/classic_algorithms.cppm)
target_sources(nimblecas_classic_algorithms PRIVATE src/classic_algorithms/classic_algorithms.cpp src/classic_algorithms/trees.cpp)
target_link_libraries(nimblecas_classic_algorithms
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_finite_field)
add_executable(classic_algorithms_tests tests/classic_algorithms_tests.cpp)
target_link_libraries(classic_algorithms_tests
  PRIVATE nimblecas_classic_algorithms nimblecas_core nimblecas_testing std_module)
add_test(NAME classic_algorithms_tests COMMAND classic_algorithms_tests)
nimblecas_add_fuzz(classic_algorithms)

# ---- nimblecas.random_sampling : samples, shuffles, reservoirs, tables of aliases ----
add_library(nimblecas_random_sampling ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_random_sampling PUBLIC
  FILE_SET CXX_MODULES FILES src/random_sampling/random_sampling.cppm)
target_sources(nimblecas_random_sampling PRIVATE src/random_sampling/random_sampling.cpp)
target_link_libraries(nimblecas_random_sampling
  PUBLIC nimblecas_rng nimblecas_core std_module)
add_executable(random_sampling_tests tests/random_sampling_tests.cpp)
target_link_libraries(random_sampling_tests
  PRIVATE nimblecas_random_sampling nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME random_sampling_tests COMMAND random_sampling_tests)
nimblecas_add_fuzz(random_sampling nimblecas_rng)

# ---- nimblecas.spatial_index : k-d trees, range trees, interval trees, grid files, inverted files ----
add_library(nimblecas_spatial_index ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_spatial_index PUBLIC
  FILE_SET CXX_MODULES FILES src/spatial_index/spatial_index.cppm)
target_sources(nimblecas_spatial_index PRIVATE src/spatial_index/spatial_index.cpp)
target_link_libraries(nimblecas_spatial_index
  PUBLIC nimblecas_core std_module)
add_executable(spatial_index_tests tests/spatial_index_tests.cpp)
target_link_libraries(spatial_index_tests
  PRIVATE nimblecas_spatial_index nimblecas_core nimblecas_testing std_module)
add_test(NAME spatial_index_tests COMMAND spatial_index_tests)
nimblecas_add_fuzz(spatial_index)

# ---- nimblecas.table_field : small finite fields with tables ----
add_library(nimblecas_table_field ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_table_field PUBLIC
  FILE_SET CXX_MODULES FILES src/table_field/table_field.cppm)
target_sources(nimblecas_table_field PRIVATE src/table_field/table_field.cpp)
target_link_libraries(nimblecas_table_field
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_finite_field)
add_executable(table_field_tests tests/table_field_tests.cpp)
target_link_libraries(table_field_tests
  PRIVATE nimblecas_table_field nimblecas_core nimblecas_testing std_module)
add_test(NAME table_field_tests COMMAND table_field_tests)
nimblecas_add_fuzz(table_field nimblecas_bigint nimblecas_finite_field)

# ---- nimblecas.coding_theory : error-correcting codes over small fields ----
add_library(nimblecas_coding_theory ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_coding_theory PUBLIC
  FILE_SET CXX_MODULES FILES src/coding_theory/coding_theory.cppm)
target_sources(nimblecas_coding_theory PRIVATE src/coding_theory/coding_theory.cpp)
target_link_libraries(nimblecas_coding_theory
  PUBLIC nimblecas_bigint nimblecas_table_field nimblecas_core std_module
  PRIVATE nimblecas_bigcombinatorics)
add_executable(coding_theory_tests tests/coding_theory_tests.cpp)
target_link_libraries(coding_theory_tests
  PRIVATE nimblecas_coding_theory nimblecas_bigint nimblecas_table_field nimblecas_core nimblecas_testing std_module)
add_test(NAME coding_theory_tests COMMAND coding_theory_tests)
nimblecas_add_fuzz(coding_theory nimblecas_bigint nimblecas_table_field)

# ---- nimblecas.posets : finite partially ordered sets and lattices ----
add_library(nimblecas_posets ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_posets PUBLIC
  FILE_SET CXX_MODULES FILES src/posets/posets.cppm)
target_sources(nimblecas_posets PRIVATE src/posets/posets.cpp)
target_link_libraries(nimblecas_posets
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_combinatorial_generation nimblecas_integers)
add_executable(posets_tests tests/posets_tests.cpp)
target_link_libraries(posets_tests
  PRIVATE nimblecas_posets nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME posets_tests COMMAND posets_tests)
nimblecas_add_fuzz(posets nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.designs : block designs, finite geometries, difference sets, Hadamard matrices ----
add_library(nimblecas_designs ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_designs PUBLIC
  FILE_SET CXX_MODULES FILES src/designs/designs.cppm)
target_sources(nimblecas_designs PRIVATE src/designs/designs.cpp)
target_link_libraries(nimblecas_designs
  PUBLIC nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_integers nimblecas_table_field)
add_executable(designs_tests tests/designs_tests.cpp)
target_link_libraries(designs_tests
  PRIVATE nimblecas_designs nimblecas_coding_theory nimblecas_core nimblecas_testing std_module)
add_test(NAME designs_tests COMMAND designs_tests)
nimblecas_add_fuzz(designs nimblecas_table_field)

# ---- nimblecas.automata : finite automata, regular expressions, grammars, Turing machines ----
add_library(nimblecas_automata ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_automata PUBLIC
  FILE_SET CXX_MODULES FILES src/automata/automata.cppm)
target_sources(nimblecas_automata PRIVATE src/automata/automata.cpp)
target_link_libraries(nimblecas_automata
  PUBLIC nimblecas_bigint nimblecas_core std_module)
add_executable(automata_tests tests/automata_tests.cpp)
target_link_libraries(automata_tests
  PRIVATE nimblecas_automata nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME automata_tests COMMAND automata_tests)
nimblecas_add_fuzz(automata nimblecas_bigint)

# ---- nimblecas.matroids : independence in vectors and graphs, the greedy algorithm, intersection ----
add_library(nimblecas_matroids ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matroids PUBLIC
  FILE_SET CXX_MODULES FILES src/matroids/matroids.cppm)
target_sources(nimblecas_matroids PRIVATE src/matroids/matroids.cpp)
target_link_libraries(nimblecas_matroids
  PUBLIC nimblecas_bigint nimblecas_table_field nimblecas_core std_module)
add_executable(matroids_tests tests/matroids_tests.cpp)
target_link_libraries(matroids_tests
  PRIVATE nimblecas_matroids nimblecas_bigint nimblecas_table_field nimblecas_core nimblecas_testing std_module)
add_test(NAME matroids_tests COMMAND matroids_tests)
nimblecas_add_fuzz(matroids nimblecas_bigint nimblecas_table_field)

# ---- nimblecas.integer_programming : branch and cut, knapsacks, bins, coins ----
add_library(nimblecas_integer_programming ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_integer_programming PUBLIC
  FILE_SET CXX_MODULES FILES src/integer_programming/integer_programming.cppm)
target_sources(nimblecas_integer_programming PRIVATE src/integer_programming/integer_programming.cpp)
target_link_libraries(nimblecas_integer_programming
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_diophantine)
add_executable(integer_programming_tests tests/integer_programming_tests.cpp)
target_link_libraries(integer_programming_tests
  PRIVATE nimblecas_integer_programming nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME integer_programming_tests COMMAND integer_programming_tests)
nimblecas_add_fuzz(integer_programming nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.graph_realization : graphs with given degrees, codes of trees, colours for edges ----
add_library(nimblecas_graph_realization ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_realization PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_realization/graph_realization.cppm)
target_sources(nimblecas_graph_realization PRIVATE src/graph_realization/graph_realization.cpp)
target_link_libraries(nimblecas_graph_realization
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_core std_module)
add_executable(graph_realization_tests tests/graph_realization_tests.cpp)
target_link_libraries(graph_realization_tests
  PRIVATE nimblecas_graph_realization nimblecas_bigint nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_realization_tests COMMAND graph_realization_tests)
nimblecas_add_fuzz(graph_realization nimblecas_bigint nimblecas_graph)

# ---- nimblecas.extremal_combinatorics : Turan, Ramsey, Kruskal and Katona, sunflowers ----
add_library(nimblecas_extremal_combinatorics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_extremal_combinatorics PUBLIC
  FILE_SET CXX_MODULES FILES src/extremal_combinatorics/extremal_combinatorics.cppm)
target_sources(nimblecas_extremal_combinatorics PRIVATE src/extremal_combinatorics/extremal_combinatorics.cpp)
target_link_libraries(nimblecas_extremal_combinatorics
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_graph nimblecas_core std_module)
add_executable(extremal_combinatorics_tests tests/extremal_combinatorics_tests.cpp)
target_link_libraries(extremal_combinatorics_tests
  PRIVATE nimblecas_extremal_combinatorics nimblecas_bigint nimblecas_bigrational nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME extremal_combinatorics_tests COMMAND extremal_combinatorics_tests)
nimblecas_add_fuzz(extremal_combinatorics nimblecas_bigint nimblecas_bigrational nimblecas_graph)

# ---- nimblecas.computational_geometry : hulls, closest pairs, triangulations, Voronoi diagrams, polygons ----
add_library(nimblecas_computational_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_computational_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/computational_geometry/computational_geometry.cppm
  src/computational_geometry/place.cppm)
target_sources(nimblecas_computational_geometry PRIVATE src/computational_geometry/computational_geometry.cpp)
target_link_libraries(nimblecas_computational_geometry
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_int128)
add_executable(computational_geometry_tests tests/computational_geometry_tests.cpp)
target_link_libraries(computational_geometry_tests
  PRIVATE nimblecas_computational_geometry nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME computational_geometry_tests COMMAND computational_geometry_tests)
nimblecas_add_fuzz(computational_geometry nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.root_sums : exact sums of rational multiples of square roots ----
add_library(nimblecas_root_sums ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_root_sums PUBLIC
  FILE_SET CXX_MODULES FILES src/root_sums/root_sums.cppm)
target_sources(nimblecas_root_sums PRIVATE src/root_sums/root_sums.cpp)
target_link_libraries(nimblecas_root_sums
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_core std_module)
add_executable(root_sums_tests tests/root_sums_tests.cpp)
target_link_libraries(root_sums_tests
  PRIVATE nimblecas_root_sums nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME root_sums_tests COMMAND root_sums_tests)
nimblecas_add_fuzz(root_sums nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.plane_geometry : exact points, lines, circles and angles of the plane ----
add_library(nimblecas_plane_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_plane_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/plane_geometry/plane_geometry.cppm)
target_sources(nimblecas_plane_geometry PRIVATE src/plane_geometry/plane_geometry.cpp)
target_link_libraries(nimblecas_plane_geometry
  PUBLIC nimblecas_bigrational nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(plane_geometry_tests tests/plane_geometry_tests.cpp)
target_link_libraries(plane_geometry_tests
  PRIVATE nimblecas_plane_geometry nimblecas_bigint nimblecas_bigrational nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME plane_geometry_tests COMMAND plane_geometry_tests)
nimblecas_add_fuzz(plane_geometry nimblecas_bigint nimblecas_bigrational nimblecas_root_sums)

# ---- nimblecas.triangle_geometry : exact triangles, their centres and circles ----
add_library(nimblecas_triangle_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_triangle_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/triangle_geometry/triangle_geometry.cppm)
target_sources(nimblecas_triangle_geometry PRIVATE src/triangle_geometry/triangle_geometry.cpp)
target_link_libraries(nimblecas_triangle_geometry
  PUBLIC nimblecas_plane_geometry nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational)
add_executable(triangle_geometry_tests tests/triangle_geometry_tests.cpp)
target_link_libraries(triangle_geometry_tests
  PRIVATE nimblecas_triangle_geometry nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME triangle_geometry_tests COMMAND triangle_geometry_tests)
nimblecas_add_fuzz(triangle_geometry nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_root_sums)

# ---- nimblecas.polygon_geometry : exact measures of polygons, winding, enclosing circles ----
add_library(nimblecas_polygon_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_polygon_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/polygon_geometry/polygon_geometry.cppm)
target_sources(nimblecas_polygon_geometry PRIVATE src/polygon_geometry/polygon_geometry.cpp)
target_link_libraries(nimblecas_polygon_geometry
  PUBLIC nimblecas_plane_geometry nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational)
add_executable(polygon_geometry_tests tests/polygon_geometry_tests.cpp)
target_link_libraries(polygon_geometry_tests
  PRIVATE nimblecas_polygon_geometry nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME polygon_geometry_tests COMMAND polygon_geometry_tests)
nimblecas_add_fuzz(polygon_geometry nimblecas_bigint nimblecas_bigrational nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_root_sums)

# ---- nimblecas.space_geometry : exact points, planes, lines, spheres and tetrahedra ----
add_library(nimblecas_space_geometry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_space_geometry PUBLIC
  FILE_SET CXX_MODULES FILES src/space_geometry/space_geometry.cppm)
target_sources(nimblecas_space_geometry PRIVATE src/space_geometry/space_geometry.cpp)
target_link_libraries(nimblecas_space_geometry
  PUBLIC nimblecas_bigrational nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(space_geometry_tests tests/space_geometry_tests.cpp)
target_link_libraries(space_geometry_tests
  PRIVATE nimblecas_space_geometry nimblecas_bigint nimblecas_bigrational nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME space_geometry_tests COMMAND space_geometry_tests)
nimblecas_add_fuzz(space_geometry nimblecas_bigint nimblecas_bigrational nimblecas_root_sums)

# ---- nimblecas.polyhedra : exact polyhedra: hulls, uniform solids, duals, volumes, moments ----
add_library(nimblecas_polyhedra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_polyhedra PUBLIC
  FILE_SET CXX_MODULES FILES src/polyhedra/polyhedra.cppm)
target_sources(nimblecas_polyhedra PRIVATE src/polyhedra/polyhedra.cpp)
target_link_libraries(nimblecas_polyhedra
  PUBLIC nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_root_sums nimblecas_space_geometry nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_polygon_geometry)
add_executable(polyhedra_tests tests/polyhedra_tests.cpp)
target_link_libraries(polyhedra_tests
  PRIVATE nimblecas_polyhedra nimblecas_bigint nimblecas_bigrational nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_root_sums nimblecas_space_geometry nimblecas_core nimblecas_testing std_module)
add_test(NAME polyhedra_tests COMMAND polyhedra_tests)
nimblecas_add_fuzz(polyhedra nimblecas_bigint nimblecas_bigrational nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_polygon_geometry nimblecas_root_sums nimblecas_space_geometry)

# ---- nimblecas.conics : exact conics: kinds, axes, foci, tangents, intersections ----
add_library(nimblecas_conics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_conics PUBLIC
  FILE_SET CXX_MODULES FILES src/conics/conics.cppm)
target_sources(nimblecas_conics PRIVATE src/conics/conics.cpp)
target_link_libraries(nimblecas_conics
  PUBLIC nimblecas_plane_geometry nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigfactor nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly)
add_executable(conics_tests tests/conics_tests.cpp)
target_link_libraries(conics_tests
  PRIVATE nimblecas_conics nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME conics_tests COMMAND conics_tests)
nimblecas_add_fuzz(conics nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_root_sums)

# ---- nimblecas.plane_maps : exact motions, similarities, affine and projective maps of the plane ----
add_library(nimblecas_plane_maps ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_plane_maps PUBLIC
  FILE_SET CXX_MODULES FILES src/plane_maps/plane_maps.cppm)
target_sources(nimblecas_plane_maps PRIVATE src/plane_maps/plane_maps.cpp)
target_link_libraries(nimblecas_plane_maps
  PUBLIC nimblecas_conics nimblecas_plane_geometry nimblecas_root_sums nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational)
add_executable(plane_maps_tests tests/plane_maps_tests.cpp)
target_link_libraries(plane_maps_tests
  PRIVATE nimblecas_plane_maps nimblecas_bigint nimblecas_bigrational nimblecas_conics nimblecas_plane_geometry nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME plane_maps_tests COMMAND plane_maps_tests)
nimblecas_add_fuzz(plane_maps nimblecas_bigint nimblecas_bigrational nimblecas_conics nimblecas_plane_geometry nimblecas_root_sums)

# ---- nimblecas.space_maps : exact affine maps and motions of space ----
add_library(nimblecas_space_maps ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_space_maps PUBLIC
  FILE_SET CXX_MODULES FILES src/space_maps/space_maps.cppm)
target_sources(nimblecas_space_maps PRIVATE src/space_maps/space_maps.cpp)
target_link_libraries(nimblecas_space_maps
  PUBLIC nimblecas_plane_geometry nimblecas_polyhedra nimblecas_root_sums nimblecas_space_geometry nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational)
add_executable(space_maps_tests tests/space_maps_tests.cpp)
target_link_libraries(space_maps_tests
  PRIVATE nimblecas_space_maps nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_polyhedra nimblecas_root_sums nimblecas_space_geometry nimblecas_core nimblecas_testing std_module)
add_test(NAME space_maps_tests COMMAND space_maps_tests)
nimblecas_add_fuzz(space_maps nimblecas_bigint nimblecas_bigrational nimblecas_plane_geometry nimblecas_polyhedra nimblecas_root_sums nimblecas_space_geometry)

# ---- nimblecas.quadrics : exact quadrics of space ----
add_library(nimblecas_quadrics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quadrics PUBLIC
  FILE_SET CXX_MODULES FILES src/quadrics/quadrics.cppm)
target_sources(nimblecas_quadrics PRIVATE src/quadrics/quadrics.cpp)
target_link_libraries(nimblecas_quadrics
  PUBLIC nimblecas_conics nimblecas_root_sums nimblecas_space_geometry nimblecas_space_maps nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigfactor nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly)
add_executable(quadrics_tests tests/quadrics_tests.cpp)
target_link_libraries(quadrics_tests
  PRIVATE nimblecas_quadrics nimblecas_bigint nimblecas_bigrational nimblecas_conics nimblecas_plane_geometry nimblecas_root_sums nimblecas_space_geometry nimblecas_space_maps nimblecas_core nimblecas_testing std_module)
add_test(NAME quadrics_tests COMMAND quadrics_tests)
nimblecas_add_fuzz(quadrics nimblecas_bigint nimblecas_bigmatrix nimblecas_bigrational nimblecas_conics nimblecas_plane_geometry nimblecas_root_sums nimblecas_space_geometry nimblecas_space_maps)

# ---- nimblecas.plane_regions : exact regions of the plane with straight sides, and their set operations ----
add_library(nimblecas_plane_regions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_plane_regions PUBLIC
  FILE_SET CXX_MODULES FILES src/plane_regions/plane_regions.cppm)
target_sources(nimblecas_plane_regions PRIVATE src/plane_regions/plane_regions.cpp)
target_link_libraries(nimblecas_plane_regions
  PUBLIC nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_root_sums nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_polygon_geometry)
add_executable(plane_regions_tests tests/plane_regions_tests.cpp)
target_link_libraries(plane_regions_tests
  PRIVATE nimblecas_plane_regions nimblecas_bigint nimblecas_bigrational nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_root_sums nimblecas_core nimblecas_testing std_module)
add_test(NAME plane_regions_tests COMMAND plane_regions_tests)
nimblecas_add_fuzz(plane_regions nimblecas_bigint nimblecas_bigrational nimblecas_computational_geometry nimblecas_plane_geometry nimblecas_polygon_geometry nimblecas_root_sums)

# ---- nimblecas.cryptographic_protocols : exchange of keys, commitments, proofs of knowledge, shared secrets ----
add_library(nimblecas_cryptographic_protocols ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_cryptographic_protocols PUBLIC
  FILE_SET CXX_MODULES FILES src/cryptographic_protocols/cryptographic_protocols.cppm)
target_sources(nimblecas_cryptographic_protocols PRIVATE src/cryptographic_protocols/cryptographic_protocols.cpp)
target_link_libraries(nimblecas_cryptographic_protocols
  PUBLIC nimblecas_bigint nimblecas_core std_module
  PRIVATE nimblecas_integers nimblecas_numbertheory)
add_executable(cryptographic_protocols_tests tests/cryptographic_protocols_tests.cpp)
target_link_libraries(cryptographic_protocols_tests
  PRIVATE nimblecas_cryptographic_protocols nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME cryptographic_protocols_tests COMMAND cryptographic_protocols_tests)
nimblecas_add_fuzz(cryptographic_protocols nimblecas_bigint)

# ---- nimblecas.sequence_alignment : alignments with scores, of two texts and of many ----
add_library(nimblecas_sequence_alignment ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sequence_alignment PUBLIC
  FILE_SET CXX_MODULES FILES src/sequence_alignment/sequence_alignment.cppm)
target_sources(nimblecas_sequence_alignment PRIVATE src/sequence_alignment/sequence_alignment.cpp)
target_link_libraries(nimblecas_sequence_alignment
  PUBLIC nimblecas_core std_module)
add_executable(sequence_alignment_tests tests/sequence_alignment_tests.cpp)
target_link_libraries(sequence_alignment_tests
  PRIVATE nimblecas_sequence_alignment nimblecas_core nimblecas_testing std_module)
add_test(NAME sequence_alignment_tests COMMAND sequence_alignment_tests)
nimblecas_add_fuzz(sequence_alignment)

# ---- nimblecas.combinatorial_classes : numbers of objects of each size, from how they are built ----
add_library(nimblecas_combinatorial_classes ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_combinatorial_classes PUBLIC
  FILE_SET CXX_MODULES FILES src/combinatorial_classes/combinatorial_classes.cppm)
target_sources(nimblecas_combinatorial_classes PRIVATE src/combinatorial_classes/combinatorial_classes.cpp)
target_link_libraries(nimblecas_combinatorial_classes
  PUBLIC nimblecas_bigint nimblecas_core std_module)
add_executable(combinatorial_classes_tests tests/combinatorial_classes_tests.cpp)
target_link_libraries(combinatorial_classes_tests
  PRIVATE nimblecas_combinatorial_classes nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME combinatorial_classes_tests COMMAND combinatorial_classes_tests)
nimblecas_add_fuzz(combinatorial_classes nimblecas_bigint)

# ---- nimblecas.association_rules : items that are often together, and rules from them ----
add_library(nimblecas_association_rules ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_association_rules PUBLIC
  FILE_SET CXX_MODULES FILES src/association_rules/association_rules.cppm)
target_sources(nimblecas_association_rules PRIVATE src/association_rules/association_rules.cpp)
target_link_libraries(nimblecas_association_rules
  PUBLIC nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(association_rules_tests tests/association_rules_tests.cpp)
target_link_libraries(association_rules_tests
  PRIVATE nimblecas_association_rules nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME association_rules_tests COMMAND association_rules_tests)
nimblecas_add_fuzz(association_rules nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.evolutionary_trees : trees from distances, fewest changes, splits ----
add_library(nimblecas_evolutionary_trees ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_evolutionary_trees PUBLIC
  FILE_SET CXX_MODULES FILES src/evolutionary_trees/evolutionary_trees.cppm)
target_sources(nimblecas_evolutionary_trees PRIVATE src/evolutionary_trees/evolutionary_trees.cpp)
target_link_libraries(nimblecas_evolutionary_trees
  PUBLIC nimblecas_bigrational nimblecas_core std_module
  PRIVATE nimblecas_bigint)
add_executable(evolutionary_trees_tests tests/evolutionary_trees_tests.cpp)
target_link_libraries(evolutionary_trees_tests
  PRIVATE nimblecas_evolutionary_trees nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME evolutionary_trees_tests COMMAND evolutionary_trees_tests)
nimblecas_add_fuzz(evolutionary_trees nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.matrix_functions : exp(tA) and f(A), exact over Q and numeric over C (BL-035a) ----
add_library(nimblecas_matrix_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matrix_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/matrix_functions/matrix_functions.cppm
  src/matrix_functions/lie.cppm
  src/matrix_functions/symbolic.cppm)
target_sources(nimblecas_matrix_functions PRIVATE src/matrix_functions/lie.cpp src/matrix_functions/symbolic.cpp)
target_sources(nimblecas_matrix_functions PRIVATE
  src/matrix_functions/matrix_functions.cpp src/matrix_functions/numeric.cpp)
target_link_libraries(nimblecas_matrix_functions
  PUBLIC nimblecas_dense_matrix nimblecas_matrix nimblecas_ratpoly nimblecas_symbolic nimblecas_bigrational
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_expr_operators nimblecas_rational_tools nimblecas_eigensolve nimblecas_simplify nimblecas_eigen nimblecas_bigratpoly
          nimblecas_bigint)
add_executable(matrix_functions_tests tests/matrix_functions_tests.cpp)
target_link_libraries(matrix_functions_tests
  PRIVATE nimblecas_matrix_functions nimblecas_matexp nimblecas_evalnum nimblecas_testing
          nimblecas_matrix nimblecas_ratpoly nimblecas_symbolic nimblecas_bigrational
          nimblecas_bigint nimblecas_core std_module)
add_test(NAME matrix_functions_tests COMMAND matrix_functions_tests)
nimblecas_add_fuzz(matrix_functions nimblecas_fuzz_exact nimblecas_matexp nimblecas_matrix
                   nimblecas_ratpoly nimblecas_bigrational nimblecas_symbolic)

# ---- nimblecas.normal_forms : exact canonical forms over Q and Q[x] (BL-035b) ----
add_library(nimblecas_normal_forms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_normal_forms PUBLIC
  FILE_SET CXX_MODULES FILES src/normal_forms/normal_forms.cppm)
target_sources(nimblecas_normal_forms PRIVATE src/normal_forms/normal_forms.cpp)
target_link_libraries(nimblecas_normal_forms
  PUBLIC nimblecas_matrix nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigratpoly
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_ratpoly nimblecas_bigint nimblecas_bigfactor nimblecas_jordan
          nimblecas_eigen)
add_executable(normal_forms_tests tests/normal_forms_tests.cpp)
target_link_libraries(normal_forms_tests
  PRIVATE nimblecas_normal_forms nimblecas_testing nimblecas_matrix nimblecas_bigmatrix
          nimblecas_bigrational nimblecas_bigratpoly nimblecas_ratpoly nimblecas_bigint
          nimblecas_core std_module)
add_test(NAME normal_forms_tests COMMAND normal_forms_tests)
nimblecas_add_fuzz(normal_forms nimblecas_fuzz_exact nimblecas_matrix nimblecas_bigmatrix
                   nimblecas_bigrational nimblecas_bigratpoly nimblecas_ratpoly nimblecas_bigint)
nimblecas_add_fuzz(graphics nimblecas_render_checks)
nimblecas_add_fuzz(plot nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(animation nimblecas_graphics nimblecas_render_checks nimblecas_scene_fuzz)
nimblecas_add_fuzz(space_plot nimblecas_plot nimblecas_graphics nimblecas_polyhedra nimblecas_render_checks)
nimblecas_add_fuzz(charts nimblecas_plot nimblecas_graphics nimblecas_multivariate nimblecas_scene_fuzz)
nimblecas_add_fuzz(field_plots nimblecas_plot nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(control_plots nimblecas_linear_systems nimblecas_plot nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(phase_diagrams nimblecas_plot nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(model_diagrams nimblecas_simulation nimblecas_diagram nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(draw nimblecas_graphics nimblecas_matrix nimblecas_symbolic nimblecas_render_checks)
nimblecas_add_fuzz(diagram nimblecas_graphics nimblecas_graph nimblecas_graph_algorithms nimblecas_symbolic nimblecas_scene_fuzz)

# ---- nimblecas.numeric_forms : unitary and symplectic factorizations in double (BL-035b) ----
add_library(nimblecas_numeric_forms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numeric_forms PUBLIC
  FILE_SET CXX_MODULES FILES src/numeric_forms/numeric_forms.cppm)
target_sources(nimblecas_numeric_forms PRIVATE src/numeric_forms/numeric_forms.cpp)
target_link_libraries(nimblecas_numeric_forms
  PUBLIC nimblecas_dense_matrix nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_matrix_functions nimblecas_eigensolve)
add_executable(numeric_forms_tests tests/numeric_forms_tests.cpp)
target_link_libraries(numeric_forms_tests
  PRIVATE nimblecas_numeric_forms nimblecas_matrix_functions nimblecas_testing
          nimblecas_core std_module)
add_test(NAME numeric_forms_tests COMMAND numeric_forms_tests)
nimblecas_add_fuzz(numeric_forms nimblecas_matrix_functions)

# ---- nimblecas.*_arguments : how text gives the types of each area, for the bindings that name them ----
add_library(nimblecas_function_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_function_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/function_arguments/function_arguments.cppm)
target_sources(nimblecas_function_arguments PRIVATE src/function_arguments/function_arguments.cpp)
target_link_libraries(nimblecas_function_arguments
  PUBLIC nimblecas_library std_module
  PRIVATE nimblecas_symbolic nimblecas_evalnum nimblecas_complex_expressions nimblecas_reader nimblecas_plot nimblecas_field_plots)
add_library(nimblecas_space_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_space_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/space_arguments/space_arguments.cppm)
target_sources(nimblecas_space_arguments PRIVATE src/space_arguments/space_arguments.cpp)
target_link_libraries(nimblecas_space_arguments
  PUBLIC nimblecas_library nimblecas_space_plot std_module
  PRIVATE nimblecas_core nimblecas_function_arguments)
add_library(nimblecas_color_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_color_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/color_arguments/color_arguments.cppm)
target_sources(nimblecas_color_arguments PRIVATE src/color_arguments/color_arguments.cpp)
target_link_libraries(nimblecas_color_arguments
  PUBLIC nimblecas_library nimblecas_graphics std_module)
add_library(nimblecas_chart_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_chart_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/chart_arguments/chart_arguments.cppm)
target_sources(nimblecas_chart_arguments PRIVATE src/chart_arguments/chart_arguments.cpp)
target_link_libraries(nimblecas_chart_arguments
  PUBLIC nimblecas_library nimblecas_charts std_module
  PRIVATE nimblecas_symbolic)
add_library(nimblecas_graph_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_arguments/graph_arguments.cppm)
target_sources(nimblecas_graph_arguments PRIVATE src/graph_arguments/graph_arguments.cpp)
target_link_libraries(nimblecas_graph_arguments
  PUBLIC nimblecas_library nimblecas_graph std_module
  PRIVATE nimblecas_core)
add_library(nimblecas_unit_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_unit_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/unit_arguments/unit_arguments.cppm)
target_sources(nimblecas_unit_arguments PRIVATE src/unit_arguments/unit_arguments.cpp)
target_link_libraries(nimblecas_unit_arguments
  PUBLIC nimblecas_library nimblecas_units std_module
  PRIVATE nimblecas_core nimblecas_bigrational nimblecas_quantities)
add_library(nimblecas_system_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_system_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/system_arguments/system_arguments.cppm)
target_sources(nimblecas_system_arguments PRIVATE src/system_arguments/system_arguments.cpp)
target_link_libraries(nimblecas_system_arguments
  PUBLIC nimblecas_library nimblecas_linear_systems std_module
  PRIVATE nimblecas_core nimblecas_railway nimblecas_symbolic nimblecas_evalnum nimblecas_rewrite nimblecas_expr_operators)
add_library(nimblecas_date_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_date_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/date_arguments/date_arguments.cppm)
target_sources(nimblecas_date_arguments PRIVATE src/date_arguments/date_arguments.cpp)
target_link_libraries(nimblecas_date_arguments
  PUBLIC nimblecas_library nimblecas_finance std_module
  PRIVATE nimblecas_core)
add_library(nimblecas_tensor_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tensor_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/tensor_arguments/tensor_arguments.cppm)
target_sources(nimblecas_tensor_arguments PRIVATE src/tensor_arguments/tensor_arguments.cpp)
target_link_libraries(nimblecas_tensor_arguments
  PUBLIC nimblecas_library nimblecas_tensor_algebra std_module
  PRIVATE nimblecas_core nimblecas_symbolic)
add_library(nimblecas_root_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_root_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/root_arguments/root_arguments.cppm)
target_sources(nimblecas_root_arguments PRIVATE src/root_arguments/root_arguments.cpp)
target_link_libraries(nimblecas_root_arguments
  PUBLIC nimblecas_library nimblecas_root_sums std_module
  PRIVATE nimblecas_core nimblecas_bigrational nimblecas_symbolic nimblecas_reader)
add_library(nimblecas_solid_arguments ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_solid_arguments PUBLIC
  FILE_SET CXX_MODULES FILES src/solid_arguments/solid_arguments.cppm)
target_sources(nimblecas_solid_arguments PRIVATE src/solid_arguments/solid_arguments.cpp)
target_link_libraries(nimblecas_solid_arguments
  PUBLIC nimblecas_library nimblecas_polyhedra std_module
  PRIVATE nimblecas_core nimblecas_root_sums nimblecas_space_geometry nimblecas_root_arguments)
add_executable(argument_readers_tests tests/argument_readers_tests.cpp)
target_link_libraries(argument_readers_tests
  PRIVATE nimblecas_function_arguments nimblecas_space_arguments nimblecas_color_arguments nimblecas_chart_arguments nimblecas_graph_arguments nimblecas_unit_arguments
          nimblecas_system_arguments nimblecas_tensor_arguments nimblecas_root_arguments nimblecas_solid_arguments
          nimblecas_bigrational nimblecas_charts nimblecas_graph nimblecas_graphics nimblecas_library nimblecas_linear_systems
          nimblecas_polyhedra nimblecas_root_sums nimblecas_space_plot nimblecas_statbase nimblecas_tensor_algebra nimblecas_units nimblecas_core nimblecas_testing std_module)
add_test(NAME argument_readers_tests COMMAND argument_readers_tests)
add_library(nimblecas_value_fuzz STATIC)
target_sources(nimblecas_value_fuzz PUBLIC FILE_SET CXX_MODULES FILES tests/support/value_fuzz.cppm)
target_sources(nimblecas_value_fuzz PRIVATE tests/support/value_fuzz.cpp)
target_link_libraries(nimblecas_value_fuzz PUBLIC nimblecas_fuzz nimblecas_library std_module PRIVATE nimblecas_bigrational)
nimblecas_add_fuzz(function_arguments nimblecas_symbolic nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(space_arguments nimblecas_space_plot nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(color_arguments nimblecas_graphics nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(chart_arguments nimblecas_charts nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(graph_arguments nimblecas_bigrational nimblecas_graph nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(unit_arguments nimblecas_bigrational nimblecas_units nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(system_arguments nimblecas_linear_systems nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(date_arguments nimblecas_finance nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(tensor_arguments nimblecas_symbolic nimblecas_tensor_algebra nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(link_arguments nimblecas_knots nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(knot_diagrams nimblecas_knots nimblecas_graphics nimblecas_scene_fuzz)
nimblecas_add_fuzz(root_arguments nimblecas_bigrational nimblecas_root_sums nimblecas_library nimblecas_value_fuzz)
nimblecas_add_fuzz(solid_arguments nimblecas_bigrational nimblecas_root_sums nimblecas_space_geometry nimblecas_polyhedra nimblecas_library nimblecas_value_fuzz)

# ---- nimblecas.standard_library : every function that text can call, bound from the interfaces ----
include(src/standard_library/sources.cmake)
add_library(nimblecas_standard_library ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_standard_library PUBLIC
  FILE_SET CXX_MODULES FILES src/standard_library/standard_library.cppm
  src/standard_library/figures.cppm)
target_sources(nimblecas_standard_library PRIVATE
  src/standard_library/standard_library.cpp src/standard_library/figures.cpp ${NIMBLECAS_BINDING_SOURCES})
target_link_libraries(nimblecas_standard_library
  PUBLIC nimblecas_library nimblecas_graphics nimblecas_core std_module
  PRIVATE ${NIMBLECAS_BINDING_LIBRARIES} nimblecas_animation nimblecas_railway)
add_executable(standard_library_tests tests/standard_library_tests.cpp)
target_link_libraries(standard_library_tests
  PRIVATE nimblecas_standard_library nimblecas_library nimblecas_graphics nimblecas_core nimblecas_testing std_module)
add_test(NAME standard_library_tests COMMAND standard_library_tests)
add_executable(gallery_tests tests/gallery_tests.cpp)
target_link_libraries(gallery_tests
  PRIVATE nimblecas_standard_library nimblecas_library nimblecas_execdoc nimblecas_animation nimblecas_plot nimblecas_graphics nimblecas_render_checks
          nimblecas_core nimblecas_testing std_module)
add_test(NAME gallery_tests COMMAND gallery_tests)
nimblecas_add_fuzz(standard_library nimblecas_library nimblecas_graphics nimblecas_bigrational)
# What the functions return, compared: the same thing under different names.
add_executable(catalog_behaviour_tests tests/catalog_behaviour_tests.cpp)
target_link_libraries(catalog_behaviour_tests
  PRIVATE nimblecas_standard_library nimblecas_library nimblecas_homology nimblecas_evalnum nimblecas_symbolic nimblecas_bigmatrix
          nimblecas_matrix nimblecas_bigratpoly nimblecas_ratpoly nimblecas_bigrational nimblecas_bigint nimblecas_fuzz
          nimblecas_core nimblecas_testing std_module)
add_test(NAME catalog_behaviour_tests COMMAND catalog_behaviour_tests)
set_tests_properties(catalog_behaviour_tests PROPERTIES TIMEOUT 1200)

# ---- nimblecas.stochastic_calculus : symbolic calculus of Ito and Stratonovich ----
add_library(nimblecas_stochastic_calculus ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_stochastic_calculus PUBLIC
  FILE_SET CXX_MODULES FILES src/stochastic_calculus/stochastic_calculus.cppm)
target_sources(nimblecas_stochastic_calculus PRIVATE src/stochastic_calculus/stochastic_calculus.cpp)
target_link_libraries(nimblecas_stochastic_calculus
  PUBLIC nimblecas_railway nimblecas_core nimblecas_ratpoly nimblecas_symbolic std_module
  PRIVATE nimblecas_simplify nimblecas_expand nimblecas_diff nimblecas_symint nimblecas_evalnum)
add_executable(stochastic_calculus_tests tests/stochastic_calculus_tests.cpp)
target_link_libraries(stochastic_calculus_tests
  PRIVATE nimblecas_stochastic_calculus nimblecas_reader nimblecas_diff nimblecas_evalnum
          nimblecas_testing std_module)
add_test(NAME stochastic_calculus_tests COMMAND stochastic_calculus_tests)
nimblecas_add_fuzz(stochastic_calculus nimblecas_symbolic nimblecas_ratpoly nimblecas_diff nimblecas_evalnum
                   nimblecas_fuzz_exact)

# Comparison of expressions by their values, for tests.
add_library(nimblecas_expr_points STATIC)
target_sources(nimblecas_expr_points PUBLIC
  FILE_SET CXX_MODULES FILES tests/expr_points.cppm)
target_sources(nimblecas_expr_points PRIVATE tests/expr_points.cpp)
target_link_libraries(nimblecas_expr_points
  PUBLIC nimblecas_core nimblecas_symbolic std_module
  PUBLIC nimblecas_reader nimblecas_evalnum nimblecas_testing)

# ---- nimblecas.expr_operators : arithmetic operators and questions for expressions ----
add_library(nimblecas_expr_operators ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_expr_operators PUBLIC
  FILE_SET CXX_MODULES FILES src/expr_operators/expr_operators.cppm
  src/expr_operators/exact.cppm)
target_sources(nimblecas_expr_operators PRIVATE src/expr_operators/exact.cpp)
target_sources(nimblecas_expr_operators PRIVATE src/expr_operators/expr_operators.cpp)
target_link_libraries(nimblecas_expr_operators
  PUBLIC nimblecas_railway nimblecas_core nimblecas_ratpoly nimblecas_bigrational nimblecas_symbolic std_module
  PRIVATE nimblecas_bigratpoly nimblecas_simplify nimblecas_expand nimblecas_diff nimblecas_tensor_algebra)
add_executable(expr_operators_tests tests/expr_operators_tests.cpp)
target_link_libraries(expr_operators_tests
  PRIVATE nimblecas_expr_operators nimblecas_expr_points nimblecas_evalnum nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME expr_operators_tests COMMAND expr_operators_tests)
nimblecas_add_fuzz(expr_operators nimblecas_diff nimblecas_expr_points nimblecas_fuzz_exact nimblecas_symbolic
                   nimblecas_bigint nimblecas_evalnum nimblecas_bigrational nimblecas_ratpoly)

# ---- nimblecas.moment_equations : moments of stochastic differential equations ----
add_library(nimblecas_moment_equations ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_moment_equations PUBLIC
  FILE_SET CXX_MODULES FILES src/moment_equations/moment_equations.cppm)
target_sources(nimblecas_moment_equations PRIVATE src/moment_equations/moment_equations.cpp)
target_link_libraries(nimblecas_moment_equations
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_stochastic_calculus std_module
  PRIVATE nimblecas_bigrational nimblecas_mvpoly nimblecas_simplify nimblecas_expand nimblecas_combinatorics
          nimblecas_expr_operators)
add_executable(moment_equations_tests tests/moment_equations_tests.cpp)
target_link_libraries(moment_equations_tests
  PRIVATE nimblecas_moment_equations nimblecas_expr_operators nimblecas_expr_points nimblecas_stochastic_calculus
          nimblecas_ratpoly nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME moment_equations_tests COMMAND moment_equations_tests)
nimblecas_add_fuzz(moment_equations nimblecas_stochastic_calculus nimblecas_simplify nimblecas_expr_operators nimblecas_expr_points
                   nimblecas_diff nimblecas_symbolic nimblecas_ratpoly nimblecas_fuzz_exact)

# ---- nimblecas.sde_reduction : equations that a change of variable makes linear ----
add_library(nimblecas_sde_reduction ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sde_reduction PUBLIC
  FILE_SET CXX_MODULES FILES src/sde_reduction/sde_reduction.cppm)
target_sources(nimblecas_sde_reduction PRIVATE src/sde_reduction/sde_reduction.cpp)
target_link_libraries(nimblecas_sde_reduction
  PUBLIC nimblecas_core nimblecas_symbolic nimblecas_stochastic_calculus std_module
  PRIVATE nimblecas_ratpoly nimblecas_simplify nimblecas_diff nimblecas_symint
          nimblecas_tensor_algebra nimblecas_expr_operators)
add_executable(sde_reduction_tests tests/sde_reduction_tests.cpp)
target_link_libraries(sde_reduction_tests
  PRIVATE nimblecas_sde_reduction nimblecas_expr_operators nimblecas_expr_points nimblecas_stochastic_calculus
          nimblecas_ratpoly nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME sde_reduction_tests COMMAND sde_reduction_tests)
nimblecas_add_fuzz(sde_reduction nimblecas_stochastic_calculus nimblecas_expr_operators nimblecas_expr_points
                   nimblecas_diff nimblecas_symbolic nimblecas_ratpoly nimblecas_fuzz_exact)

# ---- nimblecas.jump_calculus : Levy processes and equations with jumps ----
add_library(nimblecas_jump_calculus ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_jump_calculus PUBLIC
  FILE_SET CXX_MODULES FILES src/jump_calculus/jump_calculus.cppm)
target_sources(nimblecas_jump_calculus PRIVATE src/jump_calculus/jump_calculus.cpp src/jump_calculus/stable_draws.cpp)
target_link_libraries(nimblecas_jump_calculus
  PUBLIC nimblecas_railway nimblecas_core nimblecas_rng nimblecas_symbolic std_module
  PRIVATE nimblecas_simplify nimblecas_diff nimblecas_evalnum nimblecas_expr_operators)
add_executable(jump_calculus_tests tests/jump_calculus_tests.cpp)
target_link_libraries(jump_calculus_tests
  PRIVATE nimblecas_jump_calculus nimblecas_expr_operators nimblecas_expr_points nimblecas_reader nimblecas_evalnum nimblecas_rng
          nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME jump_calculus_tests COMMAND jump_calculus_tests)
nimblecas_add_fuzz(jump_calculus nimblecas_expr_operators nimblecas_expr_points nimblecas_rng nimblecas_diff nimblecas_symbolic
                   nimblecas_evalnum nimblecas_fuzz_exact)

# ---- nimblecas.malliavin : Wiener chaos and the Malliavin calculus, exact ----
add_library(nimblecas_malliavin ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_malliavin PUBLIC
  FILE_SET CXX_MODULES FILES src/malliavin/malliavin.cppm)
target_sources(nimblecas_malliavin PRIVATE src/malliavin/malliavin.cpp)
target_link_libraries(nimblecas_malliavin PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational std_module)
add_executable(malliavin_tests tests/malliavin_tests.cpp)
target_link_libraries(malliavin_tests
  PRIVATE nimblecas_malliavin nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME malliavin_tests COMMAND malliavin_tests)
nimblecas_add_fuzz(malliavin nimblecas_bigrational)

# ---- nimblecas.rough_paths : signatures, log-signatures and rough differential equations ----
add_library(nimblecas_rough_paths ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rough_paths PUBLIC
  FILE_SET CXX_MODULES FILES src/rough_paths/rough_paths.cppm)
target_sources(nimblecas_rough_paths PRIVATE src/rough_paths/rough_paths.cpp)
target_link_libraries(nimblecas_rough_paths
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigmatrix nimblecas_bigrational nimblecas_symbolic std_module
  PRIVATE nimblecas_combinatorial_generation nimblecas_diff nimblecas_evalnum nimblecas_expr_operators
          nimblecas_odesolve)
add_executable(rough_paths_tests tests/rough_paths_tests.cpp)
target_link_libraries(rough_paths_tests
  PRIVATE nimblecas_rough_paths nimblecas_bigmatrix nimblecas_bigrational nimblecas_expr_points nimblecas_reader
          nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME rough_paths_tests COMMAND rough_paths_tests)
nimblecas_add_fuzz(rough_paths nimblecas_bigmatrix nimblecas_bigrational nimblecas_symbolic)

# ---- nimblecas.quantum_stochastic : the Ito table of Hudson and Parthasarathy ----
add_library(nimblecas_quantum_stochastic ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quantum_stochastic PUBLIC
  FILE_SET CXX_MODULES FILES src/quantum_stochastic/quantum_stochastic.cppm)
target_sources(nimblecas_quantum_stochastic PRIVATE src/quantum_stochastic/quantum_stochastic.cpp)
target_link_libraries(nimblecas_quantum_stochastic PUBLIC nimblecas_railway nimblecas_core nimblecas_cmatrix std_module PRIVATE nimblecas_complex nimblecas_ratpoly)
add_executable(quantum_stochastic_tests tests/quantum_stochastic_tests.cpp)
target_link_libraries(quantum_stochastic_tests
  PRIVATE nimblecas_quantum_stochastic nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME quantum_stochastic_tests COMMAND quantum_stochastic_tests)
nimblecas_add_fuzz(quantum_stochastic nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly)

# ---- nimblecas.free_probability : free cumulants, convolutions and the free Ito formula ----
add_library(nimblecas_free_probability ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_free_probability PUBLIC
  FILE_SET CXX_MODULES FILES src/free_probability/free_probability.cppm)
target_sources(nimblecas_free_probability PRIVATE src/free_probability/free_probability.cpp)
target_link_libraries(nimblecas_free_probability PUBLIC nimblecas_railway nimblecas_core nimblecas_bigpowerseries nimblecas_bigrational nimblecas_bigratpoly std_module PRIVATE nimblecas_umbral)
add_executable(free_probability_tests tests/free_probability_tests.cpp)
target_link_libraries(free_probability_tests
  PRIVATE nimblecas_free_probability nimblecas_bigpowerseries nimblecas_bigrational nimblecas_bigratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME free_probability_tests COMMAND free_probability_tests)
nimblecas_add_fuzz(free_probability nimblecas_bigpowerseries nimblecas_bigrational nimblecas_bigratpoly)

# ---- nimblecas.fractional_brownian : fractional Brownian motion, Young and Wick-Ito integrals ----
add_library(nimblecas_fractional_brownian ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fractional_brownian PUBLIC
  FILE_SET CXX_MODULES FILES src/fractional_brownian/fractional_brownian.cppm)
target_sources(nimblecas_fractional_brownian PRIVATE src/fractional_brownian/fractional_brownian.cpp)
target_link_libraries(nimblecas_fractional_brownian
  PUBLIC nimblecas_railway nimblecas_core nimblecas_rng nimblecas_symbolic std_module
  PRIVATE nimblecas_diff nimblecas_evalnum nimblecas_expr_operators nimblecas_fft nimblecas_special)
add_executable(fractional_brownian_tests tests/fractional_brownian_tests.cpp)
target_link_libraries(fractional_brownian_tests
  PRIVATE nimblecas_fractional_brownian nimblecas_rng nimblecas_symbolic nimblecas_reader nimblecas_expr_points nimblecas_core nimblecas_testing std_module)
add_test(NAME fractional_brownian_tests COMMAND fractional_brownian_tests)
nimblecas_add_fuzz(fractional_brownian nimblecas_diff nimblecas_expr_operators nimblecas_expr_points nimblecas_rng nimblecas_symbolic)

# ---- nimblecas.backward_sde : backward equations: closed forms, a grid scheme, regression ----
add_library(nimblecas_backward_sde ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_backward_sde PUBLIC
  FILE_SET CXX_MODULES FILES src/backward_sde/backward_sde.cppm)
target_sources(nimblecas_backward_sde PRIVATE src/backward_sde/closed_forms.cpp src/backward_sde/schemes.cpp)
target_link_libraries(nimblecas_backward_sde
  PUBLIC nimblecas_railway nimblecas_core nimblecas_rng nimblecas_symbolic std_module
  PRIVATE nimblecas_diff nimblecas_expr_operators nimblecas_quadrature nimblecas_special nimblecas_statbase)
add_executable(backward_sde_tests tests/backward_sde_tests.cpp)
target_link_libraries(backward_sde_tests
  PRIVATE nimblecas_backward_sde nimblecas_rng nimblecas_symbolic nimblecas_reader nimblecas_expr_points nimblecas_core nimblecas_testing std_module)
add_test(NAME backward_sde_tests COMMAND backward_sde_tests)
nimblecas_add_fuzz(backward_sde nimblecas_evalnum nimblecas_expr_operators nimblecas_expr_points nimblecas_rng nimblecas_symbolic)

# ---- nimblecas.manifold_sde : equations on level sets, spheres and matrix groups ----
add_library(nimblecas_manifold_sde ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_manifold_sde PUBLIC
  FILE_SET CXX_MODULES FILES src/manifold_sde/manifold_sde.cppm)
target_sources(nimblecas_manifold_sde PRIVATE src/manifold_sde/manifold_sde.cpp)
target_link_libraries(nimblecas_manifold_sde
  PUBLIC nimblecas_railway nimblecas_core nimblecas_rng nimblecas_dense_matrix nimblecas_stochastic_calculus nimblecas_symbolic std_module
  PRIVATE nimblecas_linear_systems nimblecas_diff nimblecas_expr_operators nimblecas_ratpoly nimblecas_special)
add_executable(manifold_sde_tests tests/manifold_sde_tests.cpp)
target_link_libraries(manifold_sde_tests
  PRIVATE nimblecas_manifold_sde nimblecas_linear_systems nimblecas_ratpoly nimblecas_rng nimblecas_stochastic_calculus nimblecas_symbolic nimblecas_reader nimblecas_expr_points nimblecas_core nimblecas_testing std_module)
add_test(NAME manifold_sde_tests COMMAND manifold_sde_tests)
nimblecas_add_fuzz(manifold_sde nimblecas_expr_operators nimblecas_expr_points nimblecas_linear_systems nimblecas_ratpoly nimblecas_rng nimblecas_stochastic_calculus nimblecas_symbolic)

# ---- nimblecas.g_expectation : the sublinear expectation of Peng ----
add_library(nimblecas_g_expectation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_g_expectation PUBLIC
  FILE_SET CXX_MODULES FILES src/g_expectation/g_expectation.cppm)
target_sources(nimblecas_g_expectation PRIVATE src/g_expectation/g_expectation.cpp)
target_link_libraries(nimblecas_g_expectation
  PUBLIC nimblecas_core nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic std_module
  PRIVATE nimblecas_diff nimblecas_expr_operators nimblecas_roots nimblecas_special)
add_executable(g_expectation_tests tests/g_expectation_tests.cpp)
target_link_libraries(g_expectation_tests
  PRIVATE nimblecas_g_expectation nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_reader nimblecas_expr_points nimblecas_core nimblecas_testing std_module)
add_test(NAME g_expectation_tests COMMAND g_expectation_tests)
nimblecas_add_fuzz(g_expectation nimblecas_fuzz_exact nimblecas_bigrational nimblecas_bigratpoly nimblecas_diff nimblecas_expr_operators nimblecas_expr_points nimblecas_symbolic)

# ---- nimblecas.angular_momentum : 3j, 6j and 9j symbols, rotation matrices ----
add_library(nimblecas_angular_momentum ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_angular_momentum PUBLIC
  FILE_SET CXX_MODULES FILES src/angular_momentum/angular_momentum.cppm)
target_sources(nimblecas_angular_momentum PRIVATE src/angular_momentum/angular_momentum.cpp)
target_link_libraries(nimblecas_angular_momentum
  PUBLIC nimblecas_railway nimblecas_core nimblecas_ratpoly nimblecas_bigrational std_module
  PRIVATE nimblecas_bigint nimblecas_bigcombinatorics)
add_executable(angular_momentum_tests tests/angular_momentum_tests.cpp)
target_link_libraries(angular_momentum_tests PRIVATE nimblecas_angular_momentum nimblecas_testing std_module)
add_test(NAME angular_momentum_tests COMMAND angular_momentum_tests)
nimblecas_add_fuzz(angular_momentum nimblecas_ratpoly nimblecas_bigrational nimblecas_fuzz_exact)

# ---- nimblecas.nuclear : masses, decay, shell model, reactions ----
add_library(nimblecas_nuclear ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_nuclear PUBLIC
  FILE_SET CXX_MODULES FILES src/nuclear/nuclear.cppm)
target_sources(nimblecas_nuclear PRIVATE src/nuclear/nuclear.cpp)
target_link_libraries(nimblecas_nuclear PUBLIC nimblecas_railway nimblecas_core std_module)
add_executable(nuclear_tests tests/nuclear_tests.cpp)
target_link_libraries(nuclear_tests PRIVATE nimblecas_nuclear nimblecas_testing std_module)
add_test(NAME nuclear_tests COMMAND nuclear_tests)
nimblecas_add_fuzz(nuclear)

# ---- nimblecas.operator_theory : generation theorems, product formulae, Fredholm index (BL-025g) ----
add_library(nimblecas_operator_theory ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_operator_theory PUBLIC
  FILE_SET CXX_MODULES FILES src/operator_theory/operator_theory.cppm)
target_sources(nimblecas_operator_theory PRIVATE
  src/operator_theory/exact.cpp src/operator_theory/numerical.cpp)
target_link_libraries(nimblecas_operator_theory
  PUBLIC nimblecas_tensor_algebra nimblecas_dense_matrix nimblecas_matrix nimblecas_ratpoly nimblecas_symbolic
         nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_matrix_functions nimblecas_semigroup nimblecas_linear_systems nimblecas_roots nimblecas_bigratpoly nimblecas_bigrational
          nimblecas_bigint nimblecas_quadrature nimblecas_reader nimblecas_diff nimblecas_simplify)
add_executable(operator_theory_tests tests/operator_theory_tests.cpp)
target_link_libraries(operator_theory_tests
  PRIVATE nimblecas_operator_theory nimblecas_matrix_functions nimblecas_matrix nimblecas_ratpoly nimblecas_symbolic
          nimblecas_tensor_algebra nimblecas_evalnum nimblecas_testing nimblecas_core std_module)
add_test(NAME operator_theory_tests COMMAND operator_theory_tests)
nimblecas_add_fuzz(operator_theory nimblecas_fuzz_exact nimblecas_matrix_functions nimblecas_matrix nimblecas_ratpoly
                   nimblecas_symbolic nimblecas_tensor_algebra nimblecas_evalnum)

# ---- nimblecas.rational_null_space : the null space of a sparse rational matrix ----
add_library(nimblecas_rational_null_space ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_rational_null_space PUBLIC
  FILE_SET CXX_MODULES FILES src/rational_null_space/rational_null_space.cppm)
target_sources(nimblecas_rational_null_space PRIVATE src/rational_null_space/rational_null_space.cpp)
target_link_libraries(nimblecas_rational_null_space PUBLIC nimblecas_bigrational nimblecas_railway nimblecas_core std_module)
add_executable(rational_null_space_tests tests/rational_null_space_tests.cpp)
target_link_libraries(rational_null_space_tests
  PRIVATE nimblecas_rational_null_space nimblecas_bigrational nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME rational_null_space_tests COMMAND rational_null_space_tests)
nimblecas_add_fuzz(rational_null_space nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint)

# ---- nimblecas.pde_analysis : types, characteristics, reductions, Green's functions (BL-025f) ----
add_library(nimblecas_pde_analysis ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pde_analysis PUBLIC
  FILE_SET CXX_MODULES FILES src/pde_analysis/pde_analysis.cppm
  src/pde_analysis/evolution.cppm
  src/pde_analysis/type.cppm)
target_sources(nimblecas_pde_analysis PRIVATE src/pde_analysis/type.cpp)
target_sources(nimblecas_pde_analysis PRIVATE src/pde_analysis/evolution.cpp)
target_sources(nimblecas_pde_analysis PRIVATE
  src/pde_analysis/equations.cpp src/pde_analysis/solutions.cpp)
target_link_libraries(nimblecas_pde_analysis
  PUBLIC nimblecas_operator_theory nimblecas_tensor_algebra nimblecas_bigmatrix nimblecas_bigrational nimblecas_ratpoly
         nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_null_space nimblecas_normal_forms nimblecas_odesolve nimblecas_symint nimblecas_expand nimblecas_evalnum nimblecas_reader
          nimblecas_diff nimblecas_simplify nimblecas_bigratpoly nimblecas_bigint)
add_executable(pde_analysis_tests tests/pde_analysis_tests.cpp)
target_link_libraries(pde_analysis_tests
  PRIVATE nimblecas_pde_analysis nimblecas_operator_theory nimblecas_tensor_algebra nimblecas_bigmatrix nimblecas_bigrational
          nimblecas_ratpoly nimblecas_symbolic nimblecas_reader nimblecas_evalnum nimblecas_testing nimblecas_core std_module)
add_test(NAME pde_analysis_tests COMMAND pde_analysis_tests)
nimblecas_add_fuzz(pde_analysis nimblecas_fuzz_exact nimblecas_operator_theory nimblecas_tensor_algebra nimblecas_bigmatrix
                   nimblecas_bigrational nimblecas_ratpoly nimblecas_symbolic nimblecas_reader nimblecas_evalnum)

# ---- nimblecas.pde_symmetry : Lie point symmetries, conservation laws, Noether (BL-025f) ----
add_library(nimblecas_pde_symmetry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pde_symmetry PUBLIC
  FILE_SET CXX_MODULES FILES src/pde_symmetry/pde_symmetry.cppm)
target_sources(nimblecas_pde_symmetry PRIVATE src/pde_symmetry/pde_symmetry.cpp)
target_link_libraries(nimblecas_pde_symmetry
  PUBLIC nimblecas_pde_analysis nimblecas_tensor_algebra nimblecas_ratpoly nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_rational_null_space nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint nimblecas_diff nimblecas_simplify)
add_executable(pde_symmetry_tests tests/pde_symmetry_tests.cpp)
target_link_libraries(pde_symmetry_tests
  PRIVATE nimblecas_pde_symmetry nimblecas_pde_analysis nimblecas_tensor_algebra nimblecas_ratpoly nimblecas_symbolic
          nimblecas_reader nimblecas_testing nimblecas_core std_module)
add_test(NAME pde_symmetry_tests COMMAND pde_symmetry_tests)
nimblecas_add_fuzz(pde_symmetry nimblecas_fuzz_exact nimblecas_pde_analysis nimblecas_tensor_algebra nimblecas_ratpoly
                   nimblecas_symbolic nimblecas_reader)

# ---- nimblecas.pde_separation : separation of variables, Sturm-Liouville, eigenfunction series (BL-025f) ----
add_library(nimblecas_pde_separation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_pde_separation PUBLIC
  FILE_SET CXX_MODULES FILES src/pde_separation/pde_separation.cppm
  src/pde_separation/equations.cppm)
target_sources(nimblecas_pde_separation PRIVATE src/pde_separation/equations.cpp)
target_sources(nimblecas_pde_separation PRIVATE src/pde_separation/pde_separation.cpp)
target_link_libraries(nimblecas_pde_separation
  PUBLIC nimblecas_pde_analysis nimblecas_collocation nimblecas_tensor_algebra nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_quadrature nimblecas_eigensolve nimblecas_special nimblecas_evalnum nimblecas_expand nimblecas_diff)
add_executable(pde_separation_tests tests/pde_separation_tests.cpp)
target_link_libraries(pde_separation_tests
  PRIVATE nimblecas_pde_separation nimblecas_pde_analysis nimblecas_collocation nimblecas_tensor_algebra nimblecas_symbolic
          nimblecas_reader nimblecas_testing nimblecas_core std_module)
add_test(NAME pde_separation_tests COMMAND pde_separation_tests)
nimblecas_add_fuzz(pde_separation nimblecas_fuzz_exact nimblecas_pde_analysis nimblecas_collocation nimblecas_tensor_algebra
                   nimblecas_special nimblecas_evalnum nimblecas_symbolic nimblecas_reader)

# ---- nimblecas.sparse_solvers : sparse assembly, direct solution, preconditioned Krylov, multigrid (BL-025f) ----
add_library(nimblecas_sparse_solvers ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_sparse_solvers PUBLIC
  FILE_SET CXX_MODULES FILES src/sparse_solvers/sparse_solvers.cppm)
target_sources(nimblecas_sparse_solvers PRIVATE src/sparse_solvers/sparse_solvers.cpp)
target_link_libraries(nimblecas_sparse_solvers PUBLIC nimblecas_stationary nimblecas_krylov nimblecas_railway nimblecas_core std_module)
add_executable(sparse_solvers_tests tests/sparse_solvers_tests.cpp)
target_link_libraries(sparse_solvers_tests
  PRIVATE nimblecas_sparse_solvers nimblecas_stationary nimblecas_krylov nimblecas_testing nimblecas_core std_module)
add_test(NAME sparse_solvers_tests COMMAND sparse_solvers_tests)
nimblecas_add_fuzz(sparse_solvers nimblecas_stationary nimblecas_krylov)

# ---- nimblecas.finite_elements : P1 and P2 elements in 2-D and 3-D (BL-025f) ----
add_library(nimblecas_finite_elements ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_finite_elements PUBLIC
  FILE_SET CXX_MODULES FILES src/finite_elements/finite_elements.cppm)
target_sources(nimblecas_finite_elements PRIVATE
  src/finite_elements/mesh.cpp src/finite_elements/problems.cpp)
target_link_libraries(nimblecas_finite_elements
  PUBLIC nimblecas_sparse_solvers nimblecas_stationary nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_quadrature nimblecas_krylov)
add_executable(finite_elements_tests tests/finite_elements_tests.cpp)
target_link_libraries(finite_elements_tests
  PRIVATE nimblecas_finite_elements nimblecas_sparse_solvers nimblecas_stationary nimblecas_testing nimblecas_core std_module)
add_test(NAME finite_elements_tests COMMAND finite_elements_tests)
nimblecas_add_fuzz(finite_elements nimblecas_sparse_solvers nimblecas_stationary)

# ---- nimblecas.finite_volumes : hyperbolic conservation laws (BL-025f) ----
add_library(nimblecas_finite_volumes ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_finite_volumes PUBLIC
  FILE_SET CXX_MODULES FILES src/finite_volumes/finite_volumes.cppm)
target_sources(nimblecas_finite_volumes PRIVATE src/finite_volumes/finite_volumes.cpp)
target_link_libraries(nimblecas_finite_volumes PUBLIC nimblecas_core std_module)
add_executable(finite_volumes_tests tests/finite_volumes_tests.cpp)
target_link_libraries(finite_volumes_tests
  PRIVATE nimblecas_finite_volumes nimblecas_testing nimblecas_core std_module)
add_test(NAME finite_volumes_tests COMMAND finite_volumes_tests)
nimblecas_add_fuzz(finite_volumes)

# ---- nimblecas.finite_differences : stencils, analysis of schemes, rectangles (BL-025f) ----
add_library(nimblecas_finite_differences ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_finite_differences PUBLIC
  FILE_SET CXX_MODULES FILES src/finite_differences/finite_differences.cppm)
target_sources(nimblecas_finite_differences PRIVATE
  src/finite_differences/schemes.cpp src/finite_differences/grids.cpp)
target_link_libraries(nimblecas_finite_differences
  PUBLIC nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigratpoly nimblecas_roots nimblecas_stationary nimblecas_krylov nimblecas_sparse_solvers)
add_executable(finite_differences_tests tests/finite_differences_tests.cpp)
target_link_libraries(finite_differences_tests
  PRIVATE nimblecas_finite_differences nimblecas_bigrational nimblecas_testing nimblecas_core std_module)
add_test(NAME finite_differences_tests COMMAND finite_differences_tests)
nimblecas_add_fuzz(finite_differences nimblecas_bigrational)

# ---- nimblecas.scalar_root : zero of a function between two points (BL-025c) ----
add_library(nimblecas_scalar_root ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_scalar_root PUBLIC
  FILE_SET CXX_MODULES FILES src/scalar_root/scalar_root.cppm)
target_sources(nimblecas_scalar_root PRIVATE src/scalar_root/scalar_root.cpp)
target_link_libraries(nimblecas_scalar_root PUBLIC nimblecas_core std_module)
add_executable(scalar_root_tests tests/scalar_root_tests.cpp)
target_link_libraries(scalar_root_tests PRIVATE nimblecas_scalar_root nimblecas_testing nimblecas_core std_module)
add_test(NAME scalar_root_tests COMMAND scalar_root_tests)
nimblecas_add_fuzz(scalar_root)

# ---- nimblecas.thermodynamics : relations, equations of state, saturation (BL-025c) ----
add_library(nimblecas_thermodynamics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_thermodynamics PUBLIC
  FILE_SET CXX_MODULES FILES src/thermodynamics/thermodynamics.cppm)
target_sources(nimblecas_thermodynamics PRIVATE src/thermodynamics/relations.cpp src/thermodynamics/fluids.cpp)
target_link_libraries(nimblecas_thermodynamics
  PUBLIC nimblecas_symbolic nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_scalar_root nimblecas_tensor_algebra nimblecas_diff nimblecas_simplify)
add_executable(thermodynamics_tests tests/thermodynamics_tests.cpp)
target_link_libraries(thermodynamics_tests
  PRIVATE nimblecas_thermodynamics nimblecas_tensor_algebra nimblecas_symbolic nimblecas_reader nimblecas_testing nimblecas_core std_module)
add_test(NAME thermodynamics_tests COMMAND thermodynamics_tests)
nimblecas_add_fuzz(thermodynamics nimblecas_symbolic nimblecas_reader nimblecas_evalnum)

# ---- nimblecas.mixtures : activity models, vapour-liquid and chemical equilibrium (BL-025c) ----
add_library(nimblecas_mixtures ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mixtures PUBLIC
  FILE_SET CXX_MODULES FILES src/mixtures/mixtures.cppm)
target_sources(nimblecas_mixtures PRIVATE src/mixtures/mixtures.cpp)
target_link_libraries(nimblecas_mixtures
  PUBLIC nimblecas_thermodynamics nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_scalar_root nimblecas_eigensolve)
add_executable(mixtures_tests tests/mixtures_tests.cpp)
target_link_libraries(mixtures_tests
  PRIVATE nimblecas_mixtures nimblecas_thermodynamics nimblecas_testing nimblecas_core std_module)
add_test(NAME mixtures_tests COMMAND mixtures_tests)
nimblecas_add_fuzz(mixtures nimblecas_thermodynamics)

# ---- nimblecas.thermal_cycles : engines and refrigerators (BL-025c) ----
add_library(nimblecas_thermal_cycles ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_thermal_cycles PUBLIC
  FILE_SET CXX_MODULES FILES src/thermal_cycles/thermal_cycles.cppm)
target_sources(nimblecas_thermal_cycles PRIVATE src/thermal_cycles/thermal_cycles.cpp)
target_link_libraries(nimblecas_thermal_cycles
  PUBLIC nimblecas_thermodynamics nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_scalar_root)
add_executable(thermal_cycles_tests tests/thermal_cycles_tests.cpp)
target_link_libraries(thermal_cycles_tests
  PRIVATE nimblecas_thermal_cycles nimblecas_thermodynamics nimblecas_testing nimblecas_core std_module)
add_test(NAME thermal_cycles_tests COMMAND thermal_cycles_tests)
nimblecas_add_fuzz(thermal_cycles nimblecas_thermodynamics)

# ---- nimblecas.heat_conduction : resistances, fins, transients (BL-025c) ----
add_library(nimblecas_heat_conduction ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_heat_conduction PUBLIC
  FILE_SET CXX_MODULES FILES src/heat_conduction/heat_conduction.cppm)
target_sources(nimblecas_heat_conduction PRIVATE src/heat_conduction/heat_conduction.cpp)
target_link_libraries(nimblecas_heat_conduction
  PUBLIC nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_scalar_root nimblecas_special nimblecas_pde_separation)
add_executable(heat_conduction_tests tests/heat_conduction_tests.cpp)
target_link_libraries(heat_conduction_tests PRIVATE nimblecas_heat_conduction nimblecas_testing nimblecas_core std_module)
add_test(NAME heat_conduction_tests COMMAND heat_conduction_tests)
nimblecas_add_fuzz(heat_conduction)

# ---- nimblecas.heat_convection : correlations and heat exchangers (BL-025c) ----
add_library(nimblecas_heat_convection ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_heat_convection PUBLIC
  FILE_SET CXX_MODULES FILES src/heat_convection/heat_convection.cppm)
target_sources(nimblecas_heat_convection PRIVATE src/heat_convection/heat_convection.cpp)
target_link_libraries(nimblecas_heat_convection PUBLIC nimblecas_core std_module PRIVATE nimblecas_scalar_root)
add_executable(heat_convection_tests tests/heat_convection_tests.cpp)
target_link_libraries(heat_convection_tests PRIVATE nimblecas_heat_convection nimblecas_testing nimblecas_core std_module)
add_test(NAME heat_convection_tests COMMAND heat_convection_tests)
nimblecas_add_fuzz(heat_convection)

# ---- nimblecas.heat_radiation : blackbodies, view factors and enclosures (BL-025c) ----
add_library(nimblecas_heat_radiation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_heat_radiation PUBLIC
  FILE_SET CXX_MODULES FILES src/heat_radiation/heat_radiation.cppm)
target_sources(nimblecas_heat_radiation PRIVATE src/heat_radiation/heat_radiation.cpp)
target_link_libraries(nimblecas_heat_radiation PUBLIC nimblecas_core std_module PRIVATE nimblecas_special nimblecas_eigensolve)
add_executable(heat_radiation_tests tests/heat_radiation_tests.cpp)
target_link_libraries(heat_radiation_tests PRIVATE nimblecas_heat_radiation nimblecas_testing nimblecas_core std_module)
add_test(NAME heat_radiation_tests COMMAND heat_radiation_tests)
nimblecas_add_fuzz(heat_radiation)

# ---- nimblecas.physical_units : units and dimensional analysis (BL-025c) ----
add_library(nimblecas_physical_units ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_physical_units PUBLIC
  FILE_SET CXX_MODULES FILES src/physical_units/physical_units.cppm)
target_sources(nimblecas_physical_units PRIVATE src/physical_units/physical_units.cpp)
target_link_libraries(nimblecas_physical_units PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_ratpoly nimblecas_bigint nimblecas_bigrational std_module
  PRIVATE nimblecas_units nimblecas_simplify)
add_executable(physical_units_tests tests/physical_units_tests.cpp)
target_link_libraries(physical_units_tests PRIVATE nimblecas_physical_units nimblecas_reader nimblecas_testing nimblecas_symbolic nimblecas_ratpoly nimblecas_bigint nimblecas_bigrational nimblecas_core std_module)
add_test(NAME physical_units_tests COMMAND physical_units_tests)
nimblecas_add_fuzz(physical_units nimblecas_fuzz_exact nimblecas_symbolic nimblecas_ratpoly nimblecas_bigint nimblecas_bigrational)

# ---- nimblecas.statistical_mechanics : ensembles, quantum gases, spin models ----
add_library(nimblecas_statistical_mechanics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_statistical_mechanics PUBLIC
  FILE_SET CXX_MODULES FILES src/statistical_mechanics/statistical_mechanics.cppm)
target_sources(nimblecas_statistical_mechanics PRIVATE src/statistical_mechanics/statistical_mechanics.cpp)
target_link_libraries(nimblecas_statistical_mechanics
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_diff nimblecas_simplify nimblecas_special nimblecas_quadrature)
add_executable(statistical_mechanics_tests tests/statistical_mechanics_tests.cpp)
target_link_libraries(statistical_mechanics_tests
  PRIVATE nimblecas_statistical_mechanics nimblecas_reader nimblecas_evalnum nimblecas_testing std_module)
add_test(NAME statistical_mechanics_tests COMMAND statistical_mechanics_tests)
nimblecas_add_fuzz(statistical_mechanics nimblecas_symbolic nimblecas_reader nimblecas_evalnum)

# ---- nimblecas.wave_mechanics : the Schroedinger equation for one particle ----
add_library(nimblecas_wave_mechanics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wave_mechanics PUBLIC
  FILE_SET CXX_MODULES FILES src/wave_mechanics/wave_mechanics.cppm)
target_sources(nimblecas_wave_mechanics PRIVATE src/wave_mechanics/wave_mechanics.cpp)
target_link_libraries(nimblecas_wave_mechanics
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_special nimblecas_quadrature)
add_executable(wave_mechanics_tests tests/wave_mechanics_tests.cpp)
target_link_libraries(wave_mechanics_tests PRIVATE nimblecas_wave_mechanics nimblecas_testing std_module)
add_test(NAME wave_mechanics_tests COMMAND wave_mechanics_tests)
nimblecas_add_fuzz(wave_mechanics)

# ---- nimblecas.widefloat : numbers of 512 bits with elementary functions and Gamma ----
add_library(nimblecas_widefloat ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_widefloat PUBLIC
  FILE_SET CXX_MODULES FILES src/widefloat/widefloat.cppm)
target_sources(nimblecas_widefloat PRIVATE src/widefloat/widefloat.cpp)
target_link_libraries(nimblecas_widefloat
  PUBLIC nimblecas_fixed_integer nimblecas_core std_module)
add_executable(widefloat_tests tests/widefloat_tests.cpp)
target_link_libraries(widefloat_tests PRIVATE nimblecas_widefloat nimblecas_testing std_module)
add_test(NAME widefloat_tests COMMAND widefloat_tests)
nimblecas_add_fuzz(widefloat nimblecas_bigfloat)
add_executable(fixed_integer_tests tests/fixed_integer_tests.cpp)
target_link_libraries(fixed_integer_tests PRIVATE nimblecas_fixed_integer nimblecas_testing std_module)
add_test(NAME fixed_integer_tests COMMAND fixed_integer_tests)
nimblecas_add_fuzz(fixed_integer nimblecas_bigint)

# ---- nimblecas.elliptic_integrals : complex, symmetric and Bulirsch integrals (DLMF 19) ----
add_library(nimblecas_elliptic_integrals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_elliptic_integrals PUBLIC
  FILE_SET CXX_MODULES FILES src/elliptic_integrals/elliptic_integrals.cppm)
target_sources(nimblecas_elliptic_integrals PRIVATE src/elliptic_integrals/elliptic_integrals.cpp src/elliptic_integrals/inverse_jacobi.cpp)
target_link_libraries(nimblecas_elliptic_integrals
  PUBLIC nimblecas_railway nimblecas_core nimblecas_widefloat std_module)
add_executable(elliptic_integrals_tests tests/elliptic_integrals_tests.cpp)
target_link_libraries(elliptic_integrals_tests PRIVATE nimblecas_elliptic_integrals nimblecas_special nimblecas_testing std_module)
add_test(NAME elliptic_integrals_tests COMMAND elliptic_integrals_tests)
nimblecas_add_fuzz(elliptic_integrals nimblecas_special nimblecas_quadrature nimblecas_elliptic_functions)

# ---- nimblecas.theta_functions : theta functions of a complex argument (DLMF 20) ----
add_library(nimblecas_theta_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_theta_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/theta_functions/theta_functions.cppm)
target_sources(nimblecas_theta_functions PRIVATE src/theta_functions/theta_functions.cpp)
target_link_libraries(nimblecas_theta_functions
  PUBLIC nimblecas_core nimblecas_widefloat std_module)
add_executable(theta_functions_tests tests/theta_functions_tests.cpp)
target_link_libraries(theta_functions_tests PRIVATE nimblecas_theta_functions nimblecas_testing std_module)
add_test(NAME theta_functions_tests COMMAND theta_functions_tests)
nimblecas_add_fuzz(theta_functions nimblecas_widefloat)

# ---- nimblecas.elliptic_functions : Jacobi and Weierstrass functions of a complex argument (DLMF 22, 23) ----
add_library(nimblecas_elliptic_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_elliptic_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/elliptic_functions/elliptic_functions.cppm)
target_sources(nimblecas_elliptic_functions PRIVATE src/elliptic_functions/elliptic_functions.cpp)
target_link_libraries(nimblecas_elliptic_functions
  PUBLIC nimblecas_railway nimblecas_core nimblecas_special std_module PRIVATE nimblecas_widefloat nimblecas_theta_functions)
add_executable(elliptic_functions_tests tests/elliptic_functions_tests.cpp)
target_link_libraries(elliptic_functions_tests PRIVATE nimblecas_elliptic_functions nimblecas_testing std_module)
add_test(NAME elliptic_functions_tests COMMAND elliptic_functions_tests)
nimblecas_add_fuzz(elliptic_functions nimblecas_special nimblecas_quadrature nimblecas_elliptic_integrals)

# ---- nimblecas.modular_functions : lambda, J and eta (DLMF 23.15) ----
add_library(nimblecas_modular_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_modular_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/modular_functions/modular_functions.cppm)
target_sources(nimblecas_modular_functions PRIVATE src/modular_functions/modular_functions.cpp)
target_link_libraries(nimblecas_modular_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_theta_functions)
add_executable(modular_functions_tests tests/modular_functions_tests.cpp)
target_link_libraries(modular_functions_tests PRIVATE nimblecas_modular_functions nimblecas_testing std_module)
add_test(NAME modular_functions_tests COMMAND modular_functions_tests)
nimblecas_add_fuzz(modular_functions nimblecas_elliptic_functions nimblecas_elliptic_integrals)

# ---- nimblecas.riemann_theta : theta functions of several variables (DLMF 21) ----
add_library(nimblecas_riemann_theta ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_riemann_theta PUBLIC
  FILE_SET CXX_MODULES FILES src/riemann_theta/riemann_theta.cppm)
target_sources(nimblecas_riemann_theta PRIVATE src/riemann_theta/riemann_theta.cpp)
target_link_libraries(nimblecas_riemann_theta
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat)
add_executable(riemann_theta_tests tests/riemann_theta_tests.cpp)
target_link_libraries(riemann_theta_tests PRIVATE nimblecas_riemann_theta nimblecas_testing std_module)
add_test(NAME riemann_theta_tests COMMAND riemann_theta_tests)
nimblecas_add_fuzz(riemann_theta nimblecas_theta_functions)

# ---- nimblecas.q_functions : q-gamma, q-exponential and basic hypergeometric functions (DLMF 5.18, 17) ----
add_library(nimblecas_q_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_q_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/q_functions/q_functions.cppm)
target_sources(nimblecas_q_functions PRIVATE src/q_functions/q_functions.cpp)
target_link_libraries(nimblecas_q_functions
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_widefloat)
add_executable(q_functions_tests tests/q_functions_tests.cpp)
target_link_libraries(q_functions_tests PRIVATE nimblecas_q_functions nimblecas_testing std_module)
add_test(NAME q_functions_tests COMMAND q_functions_tests)
nimblecas_add_fuzz(q_functions)

# ---- nimblecas.q_polynomials : exact q-binomials and q-orthogonal polynomials (DLMF 18.27, 18.28) ----
add_library(nimblecas_q_polynomials ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_q_polynomials PUBLIC
  FILE_SET CXX_MODULES FILES src/q_polynomials/q_polynomials.cppm)
target_sources(nimblecas_q_polynomials PRIVATE src/q_polynomials/q_polynomials.cpp)
target_link_libraries(nimblecas_q_polynomials
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_bigratpoly std_module)
add_executable(q_polynomials_tests tests/q_polynomials_tests.cpp)
target_link_libraries(q_polynomials_tests PRIVATE nimblecas_q_polynomials nimblecas_orthopoly nimblecas_testing std_module)
add_test(NAME q_polynomials_tests COMMAND q_polynomials_tests)
nimblecas_add_fuzz(q_polynomials nimblecas_ratpoly nimblecas_bigcombinatorics nimblecas_fuzz_exact)

# ---- nimblecas.hypergeometric_functions : Kummer, Tricomi, Gauss and pFq with complex parameters (DLMF 13, 15, 16) ----
add_library(nimblecas_hypergeometric_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hypergeometric_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/hypergeometric_functions/hypergeometric_functions.cppm)
target_sources(nimblecas_hypergeometric_functions PRIVATE src/hypergeometric_functions/hypergeometric_functions.cpp src/hypergeometric_functions/pfq_continued.cpp)
target_link_libraries(nimblecas_hypergeometric_functions
  PUBLIC nimblecas_core nimblecas_widefloat std_module)
add_executable(hypergeometric_functions_tests tests/hypergeometric_functions_tests.cpp)
target_link_libraries(hypergeometric_functions_tests PRIVATE nimblecas_hypergeometric_functions nimblecas_testing std_module)
add_test(NAME hypergeometric_functions_tests COMMAND hypergeometric_functions_tests)
nimblecas_add_fuzz(hypergeometric_functions nimblecas_widefloat)

# ---- nimblecas.incomplete_gamma : incomplete gamma and beta functions, exponential, sine and cosine integrals (DLMF 6, 8) ----
add_library(nimblecas_incomplete_gamma ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_incomplete_gamma PUBLIC
  FILE_SET CXX_MODULES FILES src/incomplete_gamma/incomplete_gamma.cppm)
target_sources(nimblecas_incomplete_gamma PRIVATE src/incomplete_gamma/incomplete_gamma.cpp)
target_link_libraries(nimblecas_incomplete_gamma
  PUBLIC nimblecas_core nimblecas_widefloat nimblecas_hypergeometric_functions std_module)
add_executable(incomplete_gamma_tests tests/incomplete_gamma_tests.cpp)
target_link_libraries(incomplete_gamma_tests PRIVATE nimblecas_incomplete_gamma nimblecas_testing std_module)
add_test(NAME incomplete_gamma_tests COMMAND incomplete_gamma_tests)
nimblecas_add_fuzz(incomplete_gamma)

# ---- nimblecas.error_integrals : integrals related to erfc (DLMF 7) ----
add_library(nimblecas_error_integrals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_error_integrals PUBLIC
  FILE_SET CXX_MODULES FILES src/error_integrals/error_integrals.cppm)
target_sources(nimblecas_error_integrals PRIVATE src/error_integrals/error_integrals.cpp)
target_link_libraries(nimblecas_error_integrals
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(error_integrals_tests tests/error_integrals_tests.cpp)
target_link_libraries(error_integrals_tests PRIVATE nimblecas_error_integrals nimblecas_testing std_module)
add_test(NAME error_integrals_tests COMMAND error_integrals_tests)
nimblecas_add_fuzz(error_integrals)

# ---- nimblecas.bessel_complex_order : Bessel functions of complex order, Kelvin functions of order nu (DLMF 10) ----
add_library(nimblecas_bessel_complex_order ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bessel_complex_order PUBLIC
  FILE_SET CXX_MODULES FILES src/bessel_complex_order/bessel_complex_order.cppm)
target_sources(nimblecas_bessel_complex_order PRIVATE src/bessel_complex_order/bessel_complex_order.cpp)
target_link_libraries(nimblecas_bessel_complex_order
  PUBLIC nimblecas_core nimblecas_widefloat nimblecas_hypergeometric_functions std_module)
add_executable(bessel_complex_order_tests tests/bessel_complex_order_tests.cpp)
target_link_libraries(bessel_complex_order_tests PRIVATE nimblecas_bessel_complex_order nimblecas_testing std_module)
add_test(NAME bessel_complex_order_tests COMMAND bessel_complex_order_tests)
nimblecas_add_fuzz(bessel_complex_order)

# ---- nimblecas.struve_lommel : Struve K and M, Lommel, associated Anger-Weber functions (DLMF 11) ----
add_library(nimblecas_struve_lommel ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_struve_lommel PUBLIC
  FILE_SET CXX_MODULES FILES src/struve_lommel/struve_lommel.cppm)
target_sources(nimblecas_struve_lommel PRIVATE src/struve_lommel/struve_lommel.cpp)
target_link_libraries(nimblecas_struve_lommel
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_bessel_complex_order)
add_executable(struve_lommel_tests tests/struve_lommel_tests.cpp)
target_link_libraries(struve_lommel_tests PRIVATE nimblecas_struve_lommel nimblecas_testing std_module)
add_test(NAME struve_lommel_tests COMMAND struve_lommel_tests)
nimblecas_add_fuzz(struve_lommel nimblecas_hypergeometric_functions nimblecas_widefloat)

# ---- nimblecas.scorer : Scorer's functions (DLMF 9.12) ----
add_library(nimblecas_scorer ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_scorer PUBLIC
  FILE_SET CXX_MODULES FILES src/scorer/scorer.cppm)
target_sources(nimblecas_scorer PRIVATE src/scorer/scorer.cpp)
target_link_libraries(nimblecas_scorer
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(scorer_tests tests/scorer_tests.cpp)
target_link_libraries(scorer_tests PRIVATE nimblecas_scorer nimblecas_testing std_module)
add_test(NAME scorer_tests COMMAND scorer_tests)
nimblecas_add_fuzz(scorer nimblecas_hypergeometric_functions nimblecas_widefloat)

# ---- nimblecas.parabolic_cylinder_w : parabolic cylinder functions W and U-bar (DLMF 12) ----
add_library(nimblecas_parabolic_cylinder_w ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_parabolic_cylinder_w PUBLIC
  FILE_SET CXX_MODULES FILES src/parabolic_cylinder_w/parabolic_cylinder_w.cppm)
target_sources(nimblecas_parabolic_cylinder_w PRIVATE src/parabolic_cylinder_w/parabolic_cylinder_w.cpp)
target_link_libraries(nimblecas_parabolic_cylinder_w
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(parabolic_cylinder_w_tests tests/parabolic_cylinder_w_tests.cpp)
target_link_libraries(parabolic_cylinder_w_tests PRIVATE nimblecas_parabolic_cylinder_w nimblecas_testing std_module)
add_test(NAME parabolic_cylinder_w_tests COMMAND parabolic_cylinder_w_tests)
nimblecas_add_fuzz(parabolic_cylinder_w nimblecas_hypergeometric_functions nimblecas_widefloat)

# ---- nimblecas.legendre_general : Legendre functions of general degree and order (DLMF 14) ----
add_library(nimblecas_legendre_general ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_legendre_general PUBLIC
  FILE_SET CXX_MODULES FILES src/legendre_general/legendre_general.cppm)
target_sources(nimblecas_legendre_general PRIVATE src/legendre_general/legendre_general.cpp)
target_link_libraries(nimblecas_legendre_general
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(legendre_general_tests tests/legendre_general_tests.cpp)
target_link_libraries(legendre_general_tests PRIVATE nimblecas_legendre_general nimblecas_testing std_module)
add_test(NAME legendre_general_tests COMMAND legendre_general_tests)
nimblecas_add_fuzz(legendre_general nimblecas_hypergeometric_functions nimblecas_widefloat)

# ---- nimblecas.wide_dense : small dense matrices in 512 bits ----
add_library(nimblecas_wide_dense ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wide_dense PUBLIC
  FILE_SET CXX_MODULES FILES src/wide_dense/wide_dense.cppm)
target_sources(nimblecas_wide_dense PRIVATE src/wide_dense/wide_dense.cpp)
target_link_libraries(nimblecas_wide_dense
  PUBLIC nimblecas_widefloat nimblecas_dense_matrix nimblecas_core std_module PRIVATE nimblecas_railway)
add_executable(wide_dense_tests tests/wide_dense_tests.cpp)
target_link_libraries(wide_dense_tests PRIVATE nimblecas_wide_dense nimblecas_widefloat nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME wide_dense_tests COMMAND wide_dense_tests)
nimblecas_add_fuzz(wide_dense nimblecas_widefloat nimblecas_dense_matrix)

# ---- nimblecas.wide_tridiagonal : eigenpairs of tridiagonal matrices in 512 bits ----
add_library(nimblecas_wide_tridiagonal ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wide_tridiagonal PUBLIC
  FILE_SET CXX_MODULES FILES src/wide_tridiagonal/wide_tridiagonal.cppm)
target_sources(nimblecas_wide_tridiagonal PRIVATE src/wide_tridiagonal/wide_tridiagonal.cpp)
target_link_libraries(nimblecas_wide_tridiagonal
  PUBLIC nimblecas_core nimblecas_widefloat std_module)
add_executable(wide_tridiagonal_tests tests/wide_tridiagonal_tests.cpp)
target_link_libraries(wide_tridiagonal_tests PRIVATE nimblecas_wide_tridiagonal nimblecas_widefloat nimblecas_testing std_module)
add_test(NAME wide_tridiagonal_tests COMMAND wide_tridiagonal_tests)
nimblecas_add_fuzz(wide_tridiagonal nimblecas_widefloat)

# ---- nimblecas.wide_linear_ode : continuation of solutions of linear differential equations in 512 bits ----
add_library(nimblecas_wide_linear_ode ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wide_linear_ode PUBLIC
  FILE_SET CXX_MODULES FILES src/wide_linear_ode/wide_linear_ode.cppm)
target_sources(nimblecas_wide_linear_ode PRIVATE src/wide_linear_ode/wide_linear_ode.cpp)
target_link_libraries(nimblecas_wide_linear_ode
  PUBLIC nimblecas_core nimblecas_widefloat nimblecas_hypergeometric_functions std_module)
add_executable(wide_linear_ode_tests tests/wide_linear_ode_tests.cpp)
target_link_libraries(wide_linear_ode_tests PRIVATE nimblecas_wide_linear_ode nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_testing std_module)
add_test(NAME wide_linear_ode_tests COMMAND wide_linear_ode_tests)
nimblecas_add_fuzz(wide_linear_ode nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.coulomb_functions : Coulomb functions H, f, h, s, c (DLMF 33) ----
add_library(nimblecas_coulomb_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_coulomb_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/coulomb_functions/coulomb_functions.cppm)
target_sources(nimblecas_coulomb_functions PRIVATE src/coulomb_functions/coulomb_functions.cpp)
target_link_libraries(nimblecas_coulomb_functions
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_special)
add_executable(coulomb_functions_tests tests/coulomb_functions_tests.cpp)
target_link_libraries(coulomb_functions_tests PRIVATE nimblecas_coulomb_functions nimblecas_testing std_module)
add_test(NAME coulomb_functions_tests COMMAND coulomb_functions_tests)
nimblecas_add_fuzz(coulomb_functions nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.mathieu_functions : Mathieu functions of real order, second solutions and radial functions (DLMF 28) ----
add_library(nimblecas_mathieu_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mathieu_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/mathieu_functions/mathieu_functions.cppm)
target_sources(nimblecas_mathieu_functions PRIVATE src/mathieu_functions/mathieu_functions.cpp)
target_link_libraries(nimblecas_mathieu_functions
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_wide_pencil nimblecas_wide_tridiagonal nimblecas_bessel_complex_order)
add_executable(mathieu_functions_tests tests/mathieu_functions_tests.cpp)
target_link_libraries(mathieu_functions_tests PRIVATE nimblecas_mathieu_functions nimblecas_testing std_module)
add_test(NAME mathieu_functions_tests COMMAND mathieu_functions_tests)
nimblecas_add_fuzz(mathieu_functions nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_special)

# ---- nimblecas.lame_functions : Lame functions and polynomials (DLMF 29) ----
add_library(nimblecas_lame_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_lame_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/lame_functions/lame_functions.cppm)
target_sources(nimblecas_lame_functions PRIVATE src/lame_functions/lame_functions.cpp)
target_link_libraries(nimblecas_lame_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_wide_tridiagonal)
add_executable(lame_functions_tests tests/lame_functions_tests.cpp)
target_link_libraries(lame_functions_tests PRIVATE nimblecas_lame_functions nimblecas_testing std_module)
add_test(NAME lame_functions_tests COMMAND lame_functions_tests)
nimblecas_add_fuzz(lame_functions nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_special nimblecas_elliptic_functions)

# ---- nimblecas.heun_functions : Heun functions (DLMF 31) ----
add_library(nimblecas_heun_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_heun_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/heun_functions/heun_functions.cppm)
target_sources(nimblecas_heun_functions PRIVATE src/heun_functions/heun_functions.cpp)
target_link_libraries(nimblecas_heun_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_wide_tridiagonal nimblecas_wide_linear_ode)
add_executable(heun_functions_tests tests/heun_functions_tests.cpp)
target_link_libraries(heun_functions_tests PRIVATE nimblecas_heun_functions nimblecas_testing std_module)
add_test(NAME heun_functions_tests COMMAND heun_functions_tests)
nimblecas_add_fuzz(heun_functions nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.spheroidal_functions : spheroidal wave functions (DLMF 30) ----
add_library(nimblecas_spheroidal_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_spheroidal_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/spheroidal_functions/spheroidal_functions.cppm)
target_sources(nimblecas_spheroidal_functions PRIVATE src/spheroidal_functions/spheroidal_functions.cpp)
target_link_libraries(nimblecas_spheroidal_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_bessel_complex_order nimblecas_wide_pencil nimblecas_wide_tridiagonal nimblecas_wide_linear_ode)
add_executable(spheroidal_functions_tests tests/spheroidal_functions_tests.cpp)
target_link_libraries(spheroidal_functions_tests PRIVATE nimblecas_spheroidal_functions nimblecas_testing std_module)
add_test(NAME spheroidal_functions_tests COMMAND spheroidal_functions_tests)
nimblecas_add_fuzz(spheroidal_functions nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_special)

# ---- nimblecas.painleve : the Painleve equations (DLMF 32) ----
add_library(nimblecas_painleve ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_painleve PUBLIC
  FILE_SET CXX_MODULES FILES src/painleve/painleve.cppm)
target_sources(nimblecas_painleve PRIVATE src/painleve/painleve.cpp)
target_link_libraries(nimblecas_painleve
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat)
add_executable(painleve_tests tests/painleve_tests.cpp)
target_link_libraries(painleve_tests PRIVATE nimblecas_painleve nimblecas_testing std_module)
add_test(NAME painleve_tests COMMAND painleve_tests)
nimblecas_add_fuzz(painleve nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_railway)

# ---- nimblecas.appell_functions : Appell's functions F1 to F4 (DLMF 16.13) ----
add_library(nimblecas_appell_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_appell_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/appell_functions/appell_functions.cppm)
target_sources(nimblecas_appell_functions PRIVATE src/appell_functions/appell_functions.cpp)
target_link_libraries(nimblecas_appell_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(appell_functions_tests tests/appell_functions_tests.cpp)
target_link_libraries(appell_functions_tests PRIVATE nimblecas_appell_functions nimblecas_testing std_module)
add_test(NAME appell_functions_tests COMMAND appell_functions_tests)
nimblecas_add_fuzz(appell_functions nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.meijer_g : Meijer's G-function (DLMF 16.17) ----
add_library(nimblecas_meijer_g ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_meijer_g PUBLIC
  FILE_SET CXX_MODULES FILES src/meijer_g/meijer_g.cppm)
target_sources(nimblecas_meijer_g PRIVATE src/meijer_g/meijer_g.cpp)
target_link_libraries(nimblecas_meijer_g
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(meijer_g_tests tests/meijer_g_tests.cpp)
target_link_libraries(meijer_g_tests PRIVATE nimblecas_meijer_g nimblecas_testing std_module)
add_test(NAME meijer_g_tests COMMAND meijer_g_tests)
nimblecas_add_fuzz(meijer_g nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.matrix_argument_functions : functions of matrix argument (DLMF 35) ----
add_library(nimblecas_matrix_argument_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matrix_argument_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/matrix_argument_functions/matrix_argument_functions.cppm)
target_sources(nimblecas_matrix_argument_functions PRIVATE src/matrix_argument_functions/matrix_argument_functions.cpp)
target_link_libraries(nimblecas_matrix_argument_functions
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_bessel_complex_order)
add_executable(matrix_argument_functions_tests tests/matrix_argument_functions_tests.cpp)
target_link_libraries(matrix_argument_functions_tests PRIVATE nimblecas_matrix_argument_functions nimblecas_testing std_module)
add_test(NAME matrix_argument_functions_tests COMMAND matrix_argument_functions_tests)
nimblecas_add_fuzz(matrix_argument_functions nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.diffraction_integrals : integrals with coalescing saddles (DLMF 36) ----
add_library(nimblecas_diffraction_integrals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_diffraction_integrals PUBLIC
  FILE_SET CXX_MODULES FILES src/diffraction_integrals/diffraction_integrals.cppm)
target_sources(nimblecas_diffraction_integrals PRIVATE src/diffraction_integrals/diffraction_integrals.cpp)
target_link_libraries(nimblecas_diffraction_integrals
  PUBLIC nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(diffraction_integrals_tests tests/diffraction_integrals_tests.cpp)
target_link_libraries(diffraction_integrals_tests PRIVATE nimblecas_diffraction_integrals nimblecas_testing std_module)
add_test(NAME diffraction_integrals_tests COMMAND diffraction_integrals_tests)
nimblecas_add_fuzz(diffraction_integrals nimblecas_widefloat nimblecas_hypergeometric_functions)

# ---- nimblecas.askey_scheme : the polynomials of the Askey scheme over the rationals ----
add_library(nimblecas_askey_scheme ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_askey_scheme PUBLIC
  FILE_SET CXX_MODULES FILES src/askey_scheme/askey_scheme.cppm)
target_sources(nimblecas_askey_scheme PRIVATE src/askey_scheme/askey_scheme.cpp)
target_link_libraries(nimblecas_askey_scheme
  PUBLIC nimblecas_core nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly std_module)
add_executable(askey_scheme_tests tests/askey_scheme_tests.cpp)
target_link_libraries(askey_scheme_tests PRIVATE nimblecas_askey_scheme nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_testing std_module)
add_test(NAME askey_scheme_tests COMMAND askey_scheme_tests)
nimblecas_add_fuzz(askey_scheme nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_bigcombinatorics)

# ---- nimblecas.bernoulli_polynomials : polynomials of Bernoulli and Euler ----
add_library(nimblecas_bernoulli_polynomials ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bernoulli_polynomials PUBLIC
  FILE_SET CXX_MODULES FILES src/bernoulli_polynomials/bernoulli_polynomials.cppm)
target_sources(nimblecas_bernoulli_polynomials PRIVATE src/bernoulli_polynomials/bernoulli_polynomials.cpp)
target_link_libraries(nimblecas_bernoulli_polynomials
  PUBLIC nimblecas_core nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_diophantine std_module PRIVATE nimblecas_bigpowerseries)
add_executable(bernoulli_polynomials_tests tests/bernoulli_polynomials_tests.cpp)
target_link_libraries(bernoulli_polynomials_tests PRIVATE nimblecas_bernoulli_polynomials nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_diophantine nimblecas_testing std_module)
add_test(NAME bernoulli_polynomials_tests COMMAND bernoulli_polynomials_tests)
nimblecas_add_fuzz(bernoulli_polynomials nimblecas_bigint nimblecas_bigpowerseries nimblecas_bigrational nimblecas_bigratpoly nimblecas_diophantine nimblecas_umbral nimblecas_bigcombinatorics)

# ---- nimblecas.arithmetic_functions : more functions of number theory ----
add_library(nimblecas_arithmetic_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_arithmetic_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/arithmetic_functions/arithmetic_functions.cppm)
target_sources(nimblecas_arithmetic_functions PRIVATE src/arithmetic_functions/arithmetic_functions.cpp)
target_link_libraries(nimblecas_arithmetic_functions
  PUBLIC nimblecas_core nimblecas_bigint nimblecas_bigrational std_module PRIVATE nimblecas_bigratpoly nimblecas_integers nimblecas_bernoulli_polynomials)
add_executable(arithmetic_functions_tests tests/arithmetic_functions_tests.cpp)
target_link_libraries(arithmetic_functions_tests PRIVATE nimblecas_arithmetic_functions nimblecas_bigint nimblecas_bigrational nimblecas_testing std_module)
add_test(NAME arithmetic_functions_tests COMMAND arithmetic_functions_tests)
nimblecas_add_fuzz(arithmetic_functions nimblecas_bigint nimblecas_bigrational nimblecas_integers nimblecas_diophantine)

# ---- nimblecas.partition_functions : counts of partitions and lattice paths ----
add_library(nimblecas_partition_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_partition_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/partition_functions/partition_functions.cppm)
target_sources(nimblecas_partition_functions PRIVATE src/partition_functions/partition_functions.cpp)
target_link_libraries(nimblecas_partition_functions
  PUBLIC nimblecas_core nimblecas_bigint std_module PRIVATE nimblecas_bigcombinatorics)
add_executable(partition_functions_tests tests/partition_functions_tests.cpp)
target_link_libraries(partition_functions_tests PRIVATE nimblecas_partition_functions nimblecas_bigint nimblecas_testing std_module)
add_test(NAME partition_functions_tests COMMAND partition_functions_tests)
nimblecas_add_fuzz(partition_functions nimblecas_bigint nimblecas_bigcombinatorics nimblecas_q_polynomials nimblecas_bigrational nimblecas_bigratpoly)

# ---- nimblecas.zeta_functions : zeta functions of complex arguments ----
add_library(nimblecas_zeta_functions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_zeta_functions PUBLIC
  FILE_SET CXX_MODULES FILES src/zeta_functions/zeta_functions.cppm)
target_sources(nimblecas_zeta_functions PRIVATE src/zeta_functions/zeta_functions.cpp)
target_link_libraries(nimblecas_zeta_functions
  PUBLIC nimblecas_core nimblecas_diophantine std_module PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_bernoulli_polynomials nimblecas_widefloat nimblecas_hypergeometric_functions)
add_executable(zeta_functions_tests tests/zeta_functions_tests.cpp)
target_link_libraries(zeta_functions_tests PRIVATE nimblecas_zeta_functions nimblecas_diophantine nimblecas_testing std_module)
add_test(NAME zeta_functions_tests COMMAND zeta_functions_tests)
nimblecas_add_fuzz(zeta_functions nimblecas_diophantine nimblecas_bigratpoly nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_special nimblecas_bigint nimblecas_bigrational nimblecas_bernoulli_polynomials)

# ---- nimblecas.confluent_heun : confluent forms of Heun's equation (DLMF 31.12) ----
add_library(nimblecas_confluent_heun ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_confluent_heun PUBLIC
  FILE_SET CXX_MODULES FILES src/confluent_heun/confluent_heun.cppm)
target_sources(nimblecas_confluent_heun PRIVATE src/confluent_heun/confluent_heun.cpp)
target_link_libraries(nimblecas_confluent_heun
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_widefloat nimblecas_hypergeometric_functions nimblecas_wide_linear_ode)
add_executable(confluent_heun_tests tests/confluent_heun_tests.cpp)
target_link_libraries(confluent_heun_tests PRIVATE nimblecas_confluent_heun nimblecas_hypergeometric_functions nimblecas_testing std_module)
add_test(NAME confluent_heun_tests COMMAND confluent_heun_tests)
nimblecas_add_fuzz(confluent_heun nimblecas_hypergeometric_functions nimblecas_special)

# ---- nimblecas.painleve_rational : rational solutions of Painleve equations (DLMF 32.8) ----
add_library(nimblecas_painleve_rational ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_painleve_rational PUBLIC
  FILE_SET CXX_MODULES FILES src/painleve_rational/painleve_rational.cppm)
target_sources(nimblecas_painleve_rational PRIVATE src/painleve_rational/painleve_rational.cpp)
target_link_libraries(nimblecas_painleve_rational
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_bigratpoly std_module PRIVATE nimblecas_bigint)
add_executable(painleve_rational_tests tests/painleve_rational_tests.cpp)
target_link_libraries(painleve_rational_tests PRIVATE nimblecas_painleve_rational nimblecas_bigrational nimblecas_bigratpoly nimblecas_testing std_module)
add_test(NAME painleve_rational_tests COMMAND painleve_rational_tests)
nimblecas_add_fuzz(painleve_rational nimblecas_bigrational nimblecas_bigratpoly)

# ---- nimblecas.painleve_transformations : symmetries and Baecklund transformations of Painleve equations (DLMF 32.7) ----
add_library(nimblecas_painleve_transformations ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_painleve_transformations PUBLIC
  FILE_SET CXX_MODULES FILES src/painleve_transformations/painleve_transformations.cppm)
target_sources(nimblecas_painleve_transformations PRIVATE src/painleve_transformations/painleve_transformations.cpp)
target_link_libraries(nimblecas_painleve_transformations
  PUBLIC nimblecas_railway nimblecas_core nimblecas_painleve std_module PRIVATE nimblecas_widefloat)
add_executable(painleve_transformations_tests tests/painleve_transformations_tests.cpp)
target_link_libraries(painleve_transformations_tests PRIVATE nimblecas_painleve_transformations nimblecas_painleve nimblecas_testing std_module)
add_test(NAME painleve_transformations_tests COMMAND painleve_transformations_tests)
nimblecas_add_fuzz(painleve_transformations nimblecas_painleve)

# ---- nimblecas.big_elementary : elementary functions of a complex number to any precision ----
add_library(nimblecas_big_elementary ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_big_elementary PUBLIC
  FILE_SET CXX_MODULES FILES src/big_elementary/big_elementary.cppm)
target_sources(nimblecas_big_elementary PRIVATE src/big_elementary/big_elementary.cpp)
target_link_libraries(nimblecas_big_elementary
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigfloat std_module PRIVATE nimblecas_bigint nimblecas_big_ball)
add_executable(big_elementary_tests tests/big_elementary_tests.cpp)
target_link_libraries(big_elementary_tests PRIVATE nimblecas_big_elementary nimblecas_bigint nimblecas_bigfloat nimblecas_testing std_module)
add_test(NAME big_elementary_tests COMMAND big_elementary_tests)
add_library(nimblecas_wide_elementary STATIC)
target_sources(nimblecas_wide_elementary PUBLIC FILE_SET CXX_MODULES FILES tests/support/wide_elementary.cppm)
target_sources(nimblecas_wide_elementary PRIVATE tests/support/wide_elementary.cpp)
target_link_libraries(nimblecas_wide_elementary PUBLIC nimblecas_big_elementary nimblecas_widefloat std_module)
nimblecas_add_fuzz(big_elementary nimblecas_bigfloat nimblecas_bigint nimblecas_widefloat nimblecas_wide_elementary)

# ---- nimblecas.big_ball : real numbers of any precision with a bound of their error ----
add_library(nimblecas_big_ball ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_big_ball PUBLIC
  FILE_SET CXX_MODULES FILES src/big_ball/big_ball.cppm)
target_sources(nimblecas_big_ball PRIVATE src/big_ball/big_ball.cpp)
target_link_libraries(nimblecas_big_ball
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigint nimblecas_bigfloat std_module PRIVATE nimblecas_constants)
add_executable(big_ball_tests tests/big_ball_tests.cpp)
target_link_libraries(big_ball_tests PRIVATE nimblecas_big_ball nimblecas_bigint nimblecas_bigfloat nimblecas_testing std_module)
add_test(NAME big_ball_tests COMMAND big_ball_tests)
nimblecas_add_fuzz(big_ball nimblecas_bigint nimblecas_bigfloat nimblecas_widefloat)

# ---- nimblecas.elementary : elementary functions of real and complex doubles, correctly rounded and the same everywhere ----
add_library(nimblecas_elementary ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_elementary PUBLIC
  FILE_SET CXX_MODULES FILES src/elementary/elementary.cppm src/elementary/pairs.cppm src/elementary/tables.cppm src/elementary/kernels.cppm
  src/elementary/formulas.cppm src/elementary/dispatch.cppm src/elementary/real_kernels.cppm)
target_sources(nimblecas_elementary PRIVATE src/elementary/real.cpp src/elementary/complex.cpp src/elementary/many.cpp)
# The vectors are arguments of functions that are always inlined, never of calls.
target_compile_options(nimblecas_elementary PRIVATE -Wno-psabi)
target_link_libraries(nimblecas_elementary
  PUBLIC nimblecas_core nimblecas_big_elementary std_module)
add_executable(elementary_tests tests/elementary_tests.cpp)
target_link_libraries(elementary_tests PRIVATE nimblecas_elementary nimblecas_bigfloat nimblecas_bigint nimblecas_testing std_module)
add_test(NAME elementary_tests COMMAND elementary_tests)
nimblecas_add_fuzz(elementary nimblecas_big_elementary nimblecas_widefloat nimblecas_wide_elementary)

# ---- nimblecas.wide_pencil : eigenvalues of D + p M followed from p = 0 to a complex p, in 512 bits ----
add_library(nimblecas_wide_pencil ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_wide_pencil PUBLIC
  FILE_SET CXX_MODULES FILES src/wide_pencil/wide_pencil.cppm)
target_sources(nimblecas_wide_pencil PRIVATE src/wide_pencil/wide_pencil.cpp)
target_link_libraries(nimblecas_wide_pencil
  PUBLIC nimblecas_core nimblecas_widefloat nimblecas_wide_tridiagonal std_module)
add_executable(wide_pencil_tests tests/wide_pencil_tests.cpp)
target_link_libraries(wide_pencil_tests PRIVATE nimblecas_wide_pencil nimblecas_railway nimblecas_widefloat nimblecas_wide_tridiagonal nimblecas_testing std_module)
add_test(NAME wide_pencil_tests COMMAND wide_pencil_tests)
nimblecas_add_fuzz(wide_pencil nimblecas_railway nimblecas_widefloat nimblecas_wide_tridiagonal)

# ---- nimblecas.quantum_states : density matrices, channels, entanglement, open systems ----
add_library(nimblecas_quantum_states ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quantum_states PUBLIC
  FILE_SET CXX_MODULES FILES src/quantum_states/quantum_states.cppm)
target_sources(nimblecas_quantum_states PRIVATE src/quantum_states/quantum_states.cpp)
target_link_libraries(nimblecas_quantum_states PUBLIC nimblecas_dense_matrix nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_eigensolve nimblecas_gamma_matrices nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly)
add_executable(quantum_states_tests tests/quantum_states_tests.cpp)
target_link_libraries(quantum_states_tests PRIVATE nimblecas_quantum_states nimblecas_dense_matrix nimblecas_testing std_module)
add_test(NAME quantum_states_tests COMMAND quantum_states_tests)
nimblecas_add_fuzz(quantum_states nimblecas_dense_matrix)
# ---- nimblecas.floquet : periodic linear systems, Hill, Mathieu, periodic orbits ----
add_library(nimblecas_floquet ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_floquet PUBLIC
  FILE_SET CXX_MODULES FILES src/floquet/floquet.cppm)
target_sources(nimblecas_floquet PRIVATE src/floquet/floquet.cpp)
target_link_libraries(nimblecas_floquet
  PUBLIC nimblecas_railway nimblecas_core nimblecas_odesolve std_module PRIVATE nimblecas_numeigen nimblecas_special)
add_executable(floquet_tests tests/floquet_tests.cpp)
target_link_libraries(floquet_tests
  PRIVATE nimblecas_floquet nimblecas_odesolve nimblecas_special nimblecas_core nimblecas_testing std_module)
add_test(NAME floquet_tests COMMAND floquet_tests)
nimblecas_add_fuzz(floquet nimblecas_odesolve nimblecas_special)
foreach(module statbase regression nonparametric multivariate timeseries survival bayes experiment)
  add_executable(${module}_tests tests/${module}_tests.cpp)
  target_link_libraries(${module}_tests
    PRIVATE nimblecas_${module} nimblecas_statbase nimblecas_core nimblecas_testing std_module)
  add_test(NAME ${module}_tests COMMAND ${module}_tests)
  nimblecas_add_fuzz(${module} nimblecas_statbase)
endforeach()

add_executable(robust_statistics_tests tests/robust_statistics_tests.cpp)
target_link_libraries(robust_statistics_tests
  PRIVATE nimblecas_robust_statistics nimblecas_dense_matrix nimblecas_core nimblecas_testing std_module)
add_test(NAME robust_statistics_tests COMMAND robust_statistics_tests)
nimblecas_add_fuzz(robust_statistics nimblecas_dense_matrix nimblecas_railway)

add_executable(random_matrices_tests tests/random_matrices_tests.cpp)
target_link_libraries(random_matrices_tests
  PRIVATE nimblecas_random_matrices nimblecas_dense_matrix nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME random_matrices_tests COMMAND random_matrices_tests)
nimblecas_add_fuzz(random_matrices nimblecas_dense_matrix nimblecas_railway nimblecas_rng)

# ---- nimblecas.planar_systems : planar autonomous systems ----
add_library(nimblecas_planar_systems ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_planar_systems PUBLIC
  FILE_SET CXX_MODULES FILES src/planar_systems/planar_systems.cppm)
target_sources(nimblecas_planar_systems PRIVATE src/planar_systems/planar_systems.cpp)
target_link_libraries(nimblecas_planar_systems
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_bigratpoly nimblecas_mvpoly nimblecas_roots
         nimblecas_odesolve nimblecas_floquet std_module
  PRIVATE nimblecas_bigint)
add_executable(planar_systems_tests tests/planar_systems_tests.cpp)
target_link_libraries(planar_systems_tests
  PRIVATE nimblecas_planar_systems nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME planar_systems_tests COMMAND planar_systems_tests)
nimblecas_add_fuzz(planar_systems nimblecas_bigrational nimblecas_bigint nimblecas_bigratpoly
                   nimblecas_mvpoly nimblecas_roots nimblecas_odesolve nimblecas_floquet)

# ---- nimblecas.centre_manifold : centre manifolds and normal forms ----
add_library(nimblecas_centre_manifold ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_centre_manifold PUBLIC
  FILE_SET CXX_MODULES FILES src/centre_manifold/centre_manifold.cppm)
target_sources(nimblecas_centre_manifold PRIVATE src/centre_manifold/centre_manifold.cpp)
target_link_libraries(nimblecas_centre_manifold
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_mvpoly std_module
  PRIVATE nimblecas_bigint nimblecas_floquet)
add_executable(centre_manifold_tests tests/centre_manifold_tests.cpp)
target_link_libraries(centre_manifold_tests
  PRIVATE nimblecas_centre_manifold nimblecas_mvpoly nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME centre_manifold_tests COMMAND centre_manifold_tests)
nimblecas_add_fuzz(centre_manifold nimblecas_mvpoly nimblecas_bigrational)

# ---- nimblecas.bifurcation : continuation and normal forms ----
add_library(nimblecas_bifurcation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_bifurcation PUBLIC
  FILE_SET CXX_MODULES FILES src/bifurcation/bifurcation.cppm)
target_sources(nimblecas_bifurcation PRIVATE src/bifurcation/bifurcation.cpp)
target_link_libraries(nimblecas_bifurcation
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_floquet std_module
  PRIVATE nimblecas_diff nimblecas_evalnum nimblecas_odesolve nimblecas_centre_manifold nimblecas_tape)
add_executable(bifurcation_tests tests/bifurcation_tests.cpp)
target_link_libraries(bifurcation_tests
  PRIVATE nimblecas_bifurcation nimblecas_floquet nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME bifurcation_tests COMMAND bifurcation_tests)
nimblecas_add_fuzz(bifurcation nimblecas_floquet nimblecas_symbolic)

# ---- nimblecas.planar_graphs : faces, duals and straight-line drawings ----
add_library(nimblecas_planar_graphs ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_planar_graphs PUBLIC
  FILE_SET CXX_MODULES FILES src/planar_graphs/planar_graphs.cppm)
target_sources(nimblecas_planar_graphs PRIVATE src/planar_graphs/planar_graphs.cpp)
target_link_libraries(nimblecas_planar_graphs
  PUBLIC nimblecas_graph nimblecas_core std_module
  PRIVATE nimblecas_graph_algorithms nimblecas_sparse_solvers nimblecas_stationary)
add_executable(planar_graphs_tests tests/planar_graphs_tests.cpp)
target_link_libraries(planar_graphs_tests
  PRIVATE nimblecas_planar_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME planar_graphs_tests COMMAND planar_graphs_tests)
nimblecas_add_fuzz(planar_graphs nimblecas_fuzz_graphs nimblecas_graph_algorithms nimblecas_graph)
# ---- nimblecas.graph_operations : graphs made from graphs ----
add_library(nimblecas_graph_operations ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_operations PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_operations/graph_operations.cppm)
target_sources(nimblecas_graph_operations PRIVATE src/graph_operations/graph_operations.cpp)
target_link_libraries(nimblecas_graph_operations
  PUBLIC nimblecas_graph nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_graph_algorithms)
add_executable(graph_operations_tests tests/graph_operations_tests.cpp)
target_link_libraries(graph_operations_tests
  PRIVATE nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_operations_tests COMMAND graph_operations_tests)
nimblecas_add_fuzz(graph_operations nimblecas_fuzz_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.graph_symmetry : canonical forms, isomorphisms, automorphism groups ----
add_library(nimblecas_graph_symmetry ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_symmetry PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_symmetry/graph_symmetry.cppm)
target_sources(nimblecas_graph_symmetry PRIVATE src/graph_symmetry/graph_symmetry.cpp)
target_link_libraries(nimblecas_graph_symmetry
  PUBLIC nimblecas_permutation_group nimblecas_graph nimblecas_bigint nimblecas_railway nimblecas_core std_module)
add_executable(graph_symmetry_tests tests/graph_symmetry_tests.cpp)
target_link_libraries(graph_symmetry_tests
  PRIVATE nimblecas_graph_symmetry nimblecas_permutation_group nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_symmetry_tests COMMAND graph_symmetry_tests)
nimblecas_add_fuzz(graph_symmetry nimblecas_fuzz_graphs nimblecas_permutation_group nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.named_graphs : families of graphs and graphs with a name ----
add_library(nimblecas_named_graphs ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_named_graphs PUBLIC
  FILE_SET CXX_MODULES FILES src/named_graphs/named_graphs.cppm)
target_sources(nimblecas_named_graphs PRIVATE src/named_graphs/families.cpp src/named_graphs/named.cpp)
target_link_libraries(nimblecas_named_graphs
  PUBLIC nimblecas_graph nimblecas_core std_module
  PRIVATE nimblecas_graph_algorithms nimblecas_table_field nimblecas_coding_theory)
add_executable(named_graphs_tests tests/named_graphs_tests.cpp)
target_link_libraries(named_graphs_tests
  PRIVATE nimblecas_named_graphs nimblecas_subgraphs nimblecas_graph_symmetry nimblecas_graph_operations nimblecas_planar_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME named_graphs_tests COMMAND named_graphs_tests)
nimblecas_add_fuzz(named_graphs nimblecas_fuzz_graphs nimblecas_graph_symmetry nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph)
# ---- nimblecas.subgraphs : subgraph isomorphism, homomorphisms, cores and minors ----
add_library(nimblecas_subgraphs ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_subgraphs PUBLIC
  FILE_SET CXX_MODULES FILES src/subgraphs/subgraphs.cppm)
target_sources(nimblecas_subgraphs PRIVATE src/subgraphs/subgraphs.cpp)
target_link_libraries(nimblecas_subgraphs
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bitset nimblecas_graph_operations nimblecas_graph_symmetry)
add_executable(subgraphs_tests tests/subgraphs_tests.cpp)
target_link_libraries(subgraphs_tests
  PRIVATE nimblecas_subgraphs nimblecas_named_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME subgraphs_tests COMMAND subgraphs_tests)
nimblecas_add_fuzz(subgraphs nimblecas_fuzz_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.graph_polynomials : Tutte, chromatic, flow, reliability, matching and independence polynomials ----
add_library(nimblecas_graph_polynomials ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_polynomials PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_polynomials/graph_polynomials.cppm)
target_sources(nimblecas_graph_polynomials PRIVATE src/graph_polynomials/graph_polynomials.cpp)
target_link_libraries(nimblecas_graph_polynomials
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_railway nimblecas_core std_module)
add_executable(graph_polynomials_tests tests/graph_polynomials_tests.cpp)
target_link_libraries(graph_polynomials_tests
  PRIVATE nimblecas_graph_polynomials nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_polynomials_tests COMMAND graph_polynomials_tests)
nimblecas_add_fuzz(graph_polynomials nimblecas_fuzz_graphs nimblecas_planar_graphs nimblecas_matroids nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.graph_spectra : eigenvalues, characteristic polynomials, resistances, regularity ----
add_library(nimblecas_graph_spectra ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_spectra PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_spectra/graph_spectra.cppm)
target_sources(nimblecas_graph_spectra PRIVATE src/graph_spectra/graph_spectra.cpp)
target_link_libraries(nimblecas_graph_spectra
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_graph_operations nimblecas_graph nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigeigen nimblecas_bigmatrix nimblecas_statbase)
add_executable(graph_spectra_tests tests/graph_spectra_tests.cpp)
target_link_libraries(graph_spectra_tests
  PRIVATE nimblecas_graph_spectra nimblecas_named_graphs nimblecas_graph_operations nimblecas_graph nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_spectra_tests COMMAND graph_spectra_tests)
nimblecas_add_fuzz(graph_spectra nimblecas_fuzz_graphs nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint nimblecas_bigrational)
# ---- nimblecas.graph_widths : tree and path decompositions, bounds for the clique width ----
add_library(nimblecas_graph_widths ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_widths PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_widths/graph_widths.cppm)
target_sources(nimblecas_graph_widths PRIVATE src/graph_widths/graph_widths.cpp)
target_link_libraries(nimblecas_graph_widths
  PUBLIC nimblecas_graph nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bitset)
add_executable(graph_widths_tests tests/graph_widths_tests.cpp)
target_link_libraries(graph_widths_tests
  PRIVATE nimblecas_graph_widths nimblecas_named_graphs nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_widths_tests COMMAND graph_widths_tests)
nimblecas_add_fuzz(graph_widths nimblecas_fuzz_graphs nimblecas_graph_algorithms nimblecas_graph_operations nimblecas_graph)
# ---- nimblecas.hypergraphs : edges with any number of vertices: transversals, packings, colours, kinds of cycles ----
add_library(nimblecas_hypergraphs ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hypergraphs PUBLIC
  FILE_SET CXX_MODULES FILES src/hypergraphs/hypergraphs.cppm)
target_sources(nimblecas_hypergraphs PRIVATE src/hypergraphs/hypergraphs.cpp)
target_link_libraries(nimblecas_hypergraphs
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_graph_algorithms nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_backtracking nimblecas_boolean_functions nimblecas_combinatorial_generation nimblecas_graph_operations nimblecas_graph_symmetry)
add_executable(hypergraphs_tests tests/hypergraphs_tests.cpp)
target_link_libraries(hypergraphs_tests
  PRIVATE nimblecas_hypergraphs nimblecas_graph nimblecas_graph_algorithms nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME hypergraphs_tests COMMAND hypergraphs_tests)
nimblecas_add_fuzz(hypergraphs nimblecas_fuzz_graphs nimblecas_graph nimblecas_graph_algorithms nimblecas_bigint)
# ---- nimblecas.graph_connectivity : disjoint routes, separators, blocks, ears, strong orientations ----
add_library(nimblecas_graph_connectivity ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_connectivity PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_connectivity/graph_connectivity.cppm)
target_sources(nimblecas_graph_connectivity PRIVATE src/graph_connectivity/graph_connectivity.cpp)
target_link_libraries(nimblecas_graph_connectivity
  PUBLIC nimblecas_graph nimblecas_graph_algorithms nimblecas_railway nimblecas_core std_module)
add_executable(graph_connectivity_tests tests/graph_connectivity_tests.cpp)
target_link_libraries(graph_connectivity_tests
  PRIVATE nimblecas_graph_connectivity nimblecas_named_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_connectivity_tests COMMAND graph_connectivity_tests)
nimblecas_add_fuzz(graph_connectivity nimblecas_fuzz_graphs nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph)
# ---- nimblecas.graph_enumeration : routes, cycles and spanning trees one by one; circuits and trees counted ----
add_library(nimblecas_graph_enumeration ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_enumeration PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_enumeration/graph_enumeration.cppm)
target_sources(nimblecas_graph_enumeration PRIVATE src/graph_enumeration/graph_enumeration.cpp)
target_link_libraries(nimblecas_graph_enumeration
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_graph_connectivity nimblecas_core std_module
  PRIVATE nimblecas_bigmatrix nimblecas_bigrational nimblecas_bitset nimblecas_graph_algorithms)
add_executable(graph_enumeration_tests tests/graph_enumeration_tests.cpp)
target_link_libraries(graph_enumeration_tests
  PRIVATE nimblecas_graph_enumeration nimblecas_graph_algorithms nimblecas_named_graphs nimblecas_graph_operations nimblecas_graph_connectivity nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_enumeration_tests COMMAND graph_enumeration_tests)
nimblecas_add_fuzz(graph_enumeration nimblecas_fuzz_graphs nimblecas_graph_connectivity nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.graph_covers : covers by edges, routes and cliques, feedback edges, greatest cuts ----
add_library(nimblecas_graph_covers ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_covers PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_covers/graph_covers.cppm)
target_sources(nimblecas_graph_covers PRIVATE src/graph_covers/graph_covers.cpp)
target_link_libraries(nimblecas_graph_covers
  PUBLIC nimblecas_graph nimblecas_graph_algorithms nimblecas_graph_connectivity nimblecas_core std_module)
add_executable(graph_covers_tests tests/graph_covers_tests.cpp)
target_link_libraries(graph_covers_tests
  PRIVATE nimblecas_graph_covers nimblecas_graph_connectivity nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_covers_tests COMMAND graph_covers_tests)
nimblecas_add_fuzz(graph_covers nimblecas_fuzz_graphs nimblecas_graph_operations nimblecas_graph_connectivity nimblecas_graph_algorithms nimblecas_graph)
# ---- nimblecas.graph_measures : distances, mixing, similarity of vertices, cohesive groups ----
add_library(nimblecas_graph_measures ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_measures PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_measures/graph_measures.cppm)
target_sources(nimblecas_graph_measures PRIVATE src/graph_measures/graph_measures.cpp src/graph_measures/groups.cpp)
target_link_libraries(nimblecas_graph_measures
  PUBLIC nimblecas_bigint nimblecas_graph nimblecas_graph_algorithms nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigrational nimblecas_bitset nimblecas_graph_operations)
add_executable(graph_measures_tests tests/graph_measures_tests.cpp)
target_link_libraries(graph_measures_tests
  PRIVATE nimblecas_graph_measures nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_measures_tests COMMAND graph_measures_tests)
nimblecas_add_fuzz(graph_measures nimblecas_fuzz_graphs nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph nimblecas_bigint)
# ---- nimblecas.graph_classes : comparability, permutation, interval, split, threshold and perfect graphs ----
add_library(nimblecas_graph_classes ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_classes PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_classes/graph_classes.cppm)
target_sources(nimblecas_graph_classes PRIVATE src/graph_classes/graph_classes.cpp)
target_link_libraries(nimblecas_graph_classes
  PUBLIC nimblecas_graph nimblecas_core std_module
  PRIVATE nimblecas_bitset nimblecas_graph_algorithms)
add_executable(graph_classes_tests tests/graph_classes_tests.cpp)
target_link_libraries(graph_classes_tests
  PRIVATE nimblecas_graph_classes nimblecas_named_graphs nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_classes_tests COMMAND graph_classes_tests)
nimblecas_add_fuzz(graph_classes nimblecas_fuzz_graphs nimblecas_named_graphs nimblecas_graph_operations nimblecas_graph_algorithms nimblecas_graph)
# ---- nimblecas.units : units of measurement: exact sizes, dimensions, tables that a user can extend ----
add_library(nimblecas_units ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_units PUBLIC
  FILE_SET CXX_MODULES FILES src/units/units.cppm)
target_sources(nimblecas_units PRIVATE src/units/unit_scale.cpp src/units/unit_products.cpp src/units/unit_table.cpp src/units/unit_rows.cpp src/units/unit_groups.cpp)
target_link_libraries(nimblecas_units
  PUBLIC nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigfloat nimblecas_constants nimblecas_integers nimblecas_rational_null_space)
add_executable(units_tests tests/units_tests.cpp)
target_link_libraries(units_tests
  PRIVATE nimblecas_units nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME units_tests COMMAND units_tests)
nimblecas_add_fuzz(units nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly)
# ---- nimblecas.quantities : numbers with units: arithmetic, functions, mixed units, systems of units ----
add_library(nimblecas_quantities ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_quantities PUBLIC
  FILE_SET CXX_MODULES FILES src/quantities/quantities.cppm)
target_sources(nimblecas_quantities PRIVATE src/quantities/quantities.cpp src/quantities/quantity_text.cpp)
target_link_libraries(nimblecas_quantities
  PUBLIC nimblecas_units nimblecas_symbolic nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_evalnum nimblecas_physical_units)
add_executable(quantities_tests tests/quantities_tests.cpp)
target_link_libraries(quantities_tests
  PRIVATE nimblecas_quantities nimblecas_units nimblecas_reader nimblecas_symbolic nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly nimblecas_core nimblecas_testing std_module)
add_test(NAME quantities_tests COMMAND quantities_tests)
nimblecas_add_fuzz(quantities nimblecas_units nimblecas_symbolic nimblecas_bigint nimblecas_bigrational nimblecas_ratpoly)
# ---- nimblecas.level_units : decibel, neper, pH, magnitudes, intervals, with their references ----
add_library(nimblecas_level_units ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_level_units PUBLIC
  FILE_SET CXX_MODULES FILES src/level_units/level_units.cppm)
target_sources(nimblecas_level_units PRIVATE src/level_units/level_units.cpp)
target_link_libraries(nimblecas_level_units
  PUBLIC nimblecas_units nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_bigrational nimblecas_quantities)
add_executable(level_units_tests tests/level_units_tests.cpp)
target_link_libraries(level_units_tests
  PRIVATE nimblecas_level_units nimblecas_bigrational nimblecas_quantities nimblecas_units nimblecas_core nimblecas_testing std_module)
add_test(NAME level_units_tests COMMAND level_units_tests)
nimblecas_add_fuzz(level_units nimblecas_bigrational nimblecas_quantities nimblecas_units)
# ---- nimblecas.exact_green : Green functions of linear ordinary differential equations, exactly ----
add_library(nimblecas_exact_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_exact_green PUBLIC
  FILE_SET CXX_MODULES FILES src/exact_green/exact_green.cppm)
target_sources(nimblecas_exact_green PRIVATE src/exact_green/exact_green.cpp src/exact_green/waves.cpp)
target_link_libraries(nimblecas_exact_green
  PUBLIC nimblecas_symbolic nimblecas_matrix nimblecas_pde_separation nimblecas_tensor_algebra nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_diff nimblecas_evalnum nimblecas_expand nimblecas_expr_operators nimblecas_matrix_functions nimblecas_operator_method nimblecas_ratpoly nimblecas_simplify nimblecas_symint)
add_executable(exact_green_tests tests/exact_green_tests.cpp)
target_link_libraries(exact_green_tests
  PRIVATE nimblecas_exact_green nimblecas_evalnum nimblecas_expr_operators nimblecas_matrix nimblecas_pde_separation nimblecas_ratpoly nimblecas_reader nimblecas_symbolic nimblecas_tensor_algebra nimblecas_core nimblecas_testing std_module)
add_test(NAME exact_green_tests COMMAND exact_green_tests)
nimblecas_add_fuzz(exact_green nimblecas_evalnum nimblecas_expr_operators nimblecas_matrix nimblecas_ratpoly nimblecas_reader nimblecas_symbolic nimblecas_tensor_algebra)
# ---- nimblecas.numerical_green : Green functions of linear ordinary differential equations with variable coefficients ----
add_library(nimblecas_numerical_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_numerical_green PUBLIC
  FILE_SET CXX_MODULES FILES src/numerical_green/numerical_green.cppm)
target_sources(nimblecas_numerical_green PRIVATE src/numerical_green/numerical_green.cpp)
target_link_libraries(nimblecas_numerical_green
  PUBLIC nimblecas_collocation nimblecas_eigensolve nimblecas_matrix_functions nimblecas_pde_separation nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_diff nimblecas_evalnum nimblecas_quadrature nimblecas_symbolic)
add_executable(numerical_green_tests tests/numerical_green_tests.cpp)
target_link_libraries(numerical_green_tests
  PRIVATE nimblecas_numerical_green nimblecas_collocation nimblecas_eigensolve nimblecas_exact_green nimblecas_matrix_functions nimblecas_pde_separation nimblecas_symbolic nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME numerical_green_tests COMMAND numerical_green_tests)
nimblecas_add_fuzz(numerical_green nimblecas_quadrature nimblecas_collocation nimblecas_eigensolve nimblecas_matrix_functions nimblecas_pde_separation nimblecas_symbolic)
# ---- nimblecas.singular_green : Green functions of equations of the second order with infinite or singular ends ----
add_library(nimblecas_singular_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_singular_green PUBLIC
  FILE_SET CXX_MODULES FILES src/singular_green/singular_green.cppm)
target_sources(nimblecas_singular_green PRIVATE src/singular_green/singular_green.cpp)
target_link_libraries(nimblecas_singular_green
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_bessel_complex_order nimblecas_hypergeometric_functions nimblecas_legendre_general nimblecas_special nimblecas_widefloat)
add_executable(singular_green_tests tests/singular_green_tests.cpp)
target_link_libraries(singular_green_tests
  PRIVATE nimblecas_singular_green nimblecas_numerical_green nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME singular_green_tests COMMAND singular_green_tests)
nimblecas_add_fuzz(singular_green )
# ---- nimblecas.free_green : Green functions of partial differential equations in all of space ----
add_library(nimblecas_free_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_free_green PUBLIC
  FILE_SET CXX_MODULES FILES src/free_green/free_green.cppm)
target_sources(nimblecas_free_green PRIVATE src/free_green/free_green.cpp)
target_link_libraries(nimblecas_free_green
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_linear_systems nimblecas_railway nimblecas_bessel_complex_order nimblecas_hypergeometric_functions nimblecas_quadrature nimblecas_special nimblecas_widefloat)
add_executable(free_green_tests tests/free_green_tests.cpp)
target_link_libraries(free_green_tests
  PRIVATE nimblecas_free_green nimblecas_linear_systems nimblecas_core nimblecas_testing std_module)
add_test(NAME free_green_tests COMMAND free_green_tests)
nimblecas_add_fuzz(free_green nimblecas_linear_systems nimblecas_quadrature)
# ---- nimblecas.product_green : Green functions on products of lines, half lines, intervals and circles ----
add_library(nimblecas_product_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_product_green PUBLIC
  FILE_SET CXX_MODULES FILES src/product_green/product_green.cppm)
target_sources(nimblecas_product_green PRIVATE src/product_green/factors.cpp src/product_green/product_green.cpp src/product_green/solutions.cpp)
target_link_libraries(nimblecas_product_green
  PUBLIC nimblecas_free_green nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_quadrature nimblecas_special)
add_executable(product_green_tests tests/product_green_tests.cpp)
target_link_libraries(product_green_tests
  PRIVATE nimblecas_product_green nimblecas_free_green nimblecas_core nimblecas_testing std_module)
add_test(NAME product_green_tests COMMAND product_green_tests)
nimblecas_add_fuzz(product_green nimblecas_free_green nimblecas_quadrature)
# ---- nimblecas.planar_green : Green functions of the Laplacian in the plane by conformal maps ----
add_library(nimblecas_planar_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_planar_green PUBLIC
  FILE_SET CXX_MODULES FILES src/planar_green/planar_green.cppm)
target_sources(nimblecas_planar_green PRIVATE src/planar_green/planar_green.cpp)
target_link_libraries(nimblecas_planar_green
  PUBLIC nimblecas_conformal_maps nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_quadrature)
add_executable(planar_green_tests tests/planar_green_tests.cpp)
target_link_libraries(planar_green_tests
  PRIVATE nimblecas_planar_green nimblecas_product_green nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME planar_green_tests COMMAND planar_green_tests)
nimblecas_add_fuzz(planar_green )
# ---- nimblecas.tensor_green : Green tensors of elasticity and of slow flow ----
add_library(nimblecas_tensor_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_tensor_green PUBLIC
  FILE_SET CXX_MODULES FILES src/tensor_green/tensor_green.cppm)
target_sources(nimblecas_tensor_green PRIVATE src/tensor_green/tensor_green.cpp)
target_link_libraries(nimblecas_tensor_green
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_linear_systems nimblecas_matrix_functions nimblecas_railway nimblecas_free_green nimblecas_special)
add_executable(tensor_green_tests tests/tensor_green_tests.cpp)
target_link_libraries(tensor_green_tests
  PRIVATE nimblecas_tensor_green nimblecas_linear_systems nimblecas_matrix_functions nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME tensor_green_tests COMMAND tensor_green_tests)
nimblecas_add_fuzz(tensor_green nimblecas_linear_systems nimblecas_matrix_functions)
# ---- nimblecas.round_green : Green functions on discs, balls, shells, wedges, cylinders and spheres ----
add_library(nimblecas_round_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_round_green PUBLIC
  FILE_SET CXX_MODULES FILES src/round_green/round_green.cppm)
target_sources(nimblecas_round_green PRIVATE src/round_green/round_green.cpp src/round_green/wedge.cpp)
target_link_libraries(nimblecas_round_green
  PUBLIC nimblecas_product_green nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_free_green nimblecas_legendre_general nimblecas_quadrature nimblecas_singular_green nimblecas_special)
add_executable(round_green_tests tests/round_green_tests.cpp)
target_link_libraries(round_green_tests
  PRIVATE nimblecas_round_green nimblecas_free_green nimblecas_product_green nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME round_green_tests COMMAND round_green_tests)
nimblecas_add_fuzz(round_green nimblecas_free_green nimblecas_product_green nimblecas_quadrature)
# ---- nimblecas.layer_potentials : layer potentials and boundary integral equations in the plane ----
add_library(nimblecas_layer_potentials ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_layer_potentials PUBLIC
  FILE_SET CXX_MODULES FILES src/layer_potentials/layer_potentials.cppm)
target_sources(nimblecas_layer_potentials PRIVATE src/layer_potentials/layer_potentials.cpp)
target_link_libraries(nimblecas_layer_potentials
  PUBLIC nimblecas_product_green nimblecas_core std_module
  PRIVATE nimblecas_railway nimblecas_free_green nimblecas_matrix_functions nimblecas_special)
add_executable(layer_potentials_tests tests/layer_potentials_tests.cpp)
target_link_libraries(layer_potentials_tests
  PRIVATE nimblecas_layer_potentials nimblecas_planar_green nimblecas_product_green nimblecas_round_green nimblecas_core nimblecas_railway nimblecas_testing std_module)
add_test(NAME layer_potentials_tests COMMAND layer_potentials_tests)
nimblecas_add_fuzz(layer_potentials nimblecas_free_green nimblecas_product_green)
# ---- nimblecas.particle_kernels : Green functions of one quantum particle: oscillator and Coulomb ----
add_library(nimblecas_particle_kernels ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_particle_kernels PUBLIC
  FILE_SET CXX_MODULES FILES src/particle_kernels/particle_kernels.cppm)
target_sources(nimblecas_particle_kernels PRIVATE src/particle_kernels/particle_kernels.cpp)
target_link_libraries(nimblecas_particle_kernels
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_bessel_complex_order nimblecas_hypergeometric_functions nimblecas_railway nimblecas_widefloat)
add_executable(particle_kernels_tests tests/particle_kernels_tests.cpp)
target_link_libraries(particle_kernels_tests
  PRIVATE nimblecas_particle_kernels  nimblecas_core nimblecas_testing std_module)
add_test(NAME particle_kernels_tests COMMAND particle_kernels_tests)
nimblecas_add_fuzz(particle_kernels nimblecas_railway)
# ---- nimblecas.field_propagators : propagators of a free scalar field ----
add_library(nimblecas_field_propagators ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_field_propagators PUBLIC
  FILE_SET CXX_MODULES FILES src/field_propagators/field_propagators.cppm)
target_sources(nimblecas_field_propagators PRIVATE src/field_propagators/field_propagators.cpp)
target_link_libraries(nimblecas_field_propagators
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_free_green nimblecas_railway nimblecas_special)
add_executable(field_propagators_tests tests/field_propagators_tests.cpp)
target_link_libraries(field_propagators_tests
  PRIVATE nimblecas_field_propagators nimblecas_free_green nimblecas_core nimblecas_testing std_module)
add_test(NAME field_propagators_tests COMMAND field_propagators_tests)
nimblecas_add_fuzz(field_propagators nimblecas_railway)
# ---- nimblecas.spectral_green : spectral functions, sums over frequencies and components of Keldysh ----
add_library(nimblecas_spectral_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_spectral_green PUBLIC
  FILE_SET CXX_MODULES FILES src/spectral_green/spectral_green.cppm)
target_sources(nimblecas_spectral_green PRIVATE src/spectral_green/spectral_green.cpp)
target_link_libraries(nimblecas_spectral_green
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_quadrature nimblecas_railway)
add_executable(spectral_green_tests tests/spectral_green_tests.cpp)
target_link_libraries(spectral_green_tests
  PRIVATE nimblecas_spectral_green  nimblecas_core nimblecas_testing std_module)
add_test(NAME spectral_green_tests COMMAND spectral_green_tests)
nimblecas_add_fuzz(spectral_green nimblecas_railway)
# ---- nimblecas.matsubara_sums : exact sums over the frequencies of Matsubara ----
add_library(nimblecas_matsubara_sums ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_matsubara_sums PUBLIC
  FILE_SET CXX_MODULES FILES src/matsubara_sums/matsubara_sums.cppm)
target_sources(nimblecas_matsubara_sums PRIVATE src/matsubara_sums/matsubara_sums.cpp)
target_link_libraries(nimblecas_matsubara_sums
  PUBLIC nimblecas_spectral_green nimblecas_symbolic nimblecas_core std_module
  PRIVATE nimblecas_diff nimblecas_expr_operators nimblecas_railway nimblecas_simplify)
add_executable(matsubara_sums_tests tests/matsubara_sums_tests.cpp)
target_link_libraries(matsubara_sums_tests
  PRIVATE nimblecas_matsubara_sums nimblecas_evalnum nimblecas_expr_operators nimblecas_spectral_green nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME matsubara_sums_tests COMMAND matsubara_sums_tests)
nimblecas_add_fuzz(matsubara_sums nimblecas_evalnum nimblecas_railway nimblecas_spectral_green nimblecas_symbolic)
# ---- nimblecas.point_interactions : Green functions, levels and scattering of delta potentials ----
add_library(nimblecas_point_interactions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_point_interactions PUBLIC
  FILE_SET CXX_MODULES FILES src/point_interactions/point_interactions.cppm)
target_sources(nimblecas_point_interactions PRIVATE src/point_interactions/point_interactions.cpp)
target_link_libraries(nimblecas_point_interactions
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_bessel_complex_order nimblecas_hypergeometric_functions nimblecas_railway nimblecas_special nimblecas_widefloat)
add_executable(point_interactions_tests tests/point_interactions_tests.cpp)
target_link_libraries(point_interactions_tests
  PRIVATE nimblecas_point_interactions  nimblecas_core nimblecas_testing std_module)
add_test(NAME point_interactions_tests COMMAND point_interactions_tests)
nimblecas_add_fuzz(point_interactions nimblecas_railway nimblecas_dense_matrix)
# ---- nimblecas.dyson_series : equations of Dyson and of Lippmann and Schwinger for matrices ----
add_library(nimblecas_dyson_series ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_dyson_series PUBLIC
  FILE_SET CXX_MODULES FILES src/dyson_series/dyson_series.cppm)
target_sources(nimblecas_dyson_series PRIVATE src/dyson_series/dyson_series.cpp)
target_link_libraries(nimblecas_dyson_series
  PUBLIC nimblecas_dense_matrix nimblecas_core std_module
  PRIVATE nimblecas_matrix_functions nimblecas_railway)
add_executable(dyson_series_tests tests/dyson_series_tests.cpp)
target_link_libraries(dyson_series_tests
  PRIVATE nimblecas_dyson_series nimblecas_dense_matrix nimblecas_point_interactions nimblecas_core nimblecas_testing std_module)
add_test(NAME dyson_series_tests COMMAND dyson_series_tests)
nimblecas_add_fuzz(dyson_series nimblecas_railway nimblecas_dense_matrix)
# ---- nimblecas.lippmann_schwinger : scattering by partial waves in momentum space and series of Born ----
add_library(nimblecas_lippmann_schwinger ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_lippmann_schwinger PUBLIC
  FILE_SET CXX_MODULES FILES src/lippmann_schwinger/lippmann_schwinger.cppm)
target_sources(nimblecas_lippmann_schwinger PRIVATE src/lippmann_schwinger/lippmann_schwinger.cpp)
target_link_libraries(nimblecas_lippmann_schwinger
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_collocation nimblecas_eigensolve nimblecas_matrix_functions nimblecas_quadrature nimblecas_railway nimblecas_special)
add_executable(lippmann_schwinger_tests tests/lippmann_schwinger_tests.cpp)
target_link_libraries(lippmann_schwinger_tests
  PRIVATE nimblecas_lippmann_schwinger nimblecas_special nimblecas_wave_mechanics nimblecas_core nimblecas_testing std_module)
add_test(NAME lippmann_schwinger_tests COMMAND lippmann_schwinger_tests)
nimblecas_add_fuzz(lippmann_schwinger nimblecas_railway nimblecas_wave_mechanics)
# ---- nimblecas.lattice_green : Green functions of tight-binding lattices, recursion ----
add_library(nimblecas_lattice_green ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_lattice_green PUBLIC
  FILE_SET CXX_MODULES FILES src/lattice_green/lattice_green.cppm)
target_sources(nimblecas_lattice_green PRIVATE src/lattice_green/lattice_green.cpp)
target_link_libraries(nimblecas_lattice_green
  PUBLIC  nimblecas_core std_module
  PRIVATE nimblecas_elliptic_integrals nimblecas_railway)
add_executable(lattice_green_tests tests/lattice_green_tests.cpp)
target_link_libraries(lattice_green_tests
  PRIVATE nimblecas_lattice_green  nimblecas_core nimblecas_testing std_module)
add_test(NAME lattice_green_tests COMMAND lattice_green_tests)
nimblecas_add_fuzz(lattice_green nimblecas_railway)
# ---- nimblecas.connecting_orbits : homoclinic and heteroclinic orbits ----
add_library(nimblecas_connecting_orbits ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_connecting_orbits PUBLIC
  FILE_SET CXX_MODULES FILES src/connecting_orbits/connecting_orbits.cppm)
target_sources(nimblecas_connecting_orbits PRIVATE src/connecting_orbits/connecting_orbits.cpp)
target_link_libraries(nimblecas_connecting_orbits
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bifurcation std_module
  PRIVATE nimblecas_tape nimblecas_symbolic nimblecas_diff nimblecas_evalnum nimblecas_odesolve)
add_executable(connecting_orbits_tests tests/connecting_orbits_tests.cpp)
target_link_libraries(connecting_orbits_tests
  PRIVATE nimblecas_connecting_orbits nimblecas_bifurcation nimblecas_symbolic nimblecas_core nimblecas_testing std_module)
add_test(NAME connecting_orbits_tests COMMAND connecting_orbits_tests)
nimblecas_add_fuzz(connecting_orbits nimblecas_bifurcation nimblecas_symbolic)

# ---- nimblecas.discrete_maps : maps and symbolic dynamics ----
add_library(nimblecas_discrete_maps ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_discrete_maps PUBLIC
  FILE_SET CXX_MODULES FILES src/discrete_maps/discrete_maps.cppm)
target_sources(nimblecas_discrete_maps PRIVATE src/discrete_maps/discrete_maps.cpp)
target_link_libraries(nimblecas_discrete_maps
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigint std_module
  PRIVATE nimblecas_floquet)
add_executable(discrete_maps_tests tests/discrete_maps_tests.cpp)
target_link_libraries(discrete_maps_tests
  PRIVATE nimblecas_discrete_maps nimblecas_bigint nimblecas_core nimblecas_testing std_module)
add_test(NAME discrete_maps_tests COMMAND discrete_maps_tests)
nimblecas_add_fuzz(discrete_maps nimblecas_bigint)

# ---- nimblecas.chaos : Lyapunov spectra, dimensions, embedding, 0-1 test ----
add_library(nimblecas_chaos ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_chaos PUBLIC
  FILE_SET CXX_MODULES FILES src/chaos/chaos.cppm)
target_sources(nimblecas_chaos PRIVATE src/chaos/chaos.cpp)
target_link_libraries(nimblecas_chaos
  PUBLIC nimblecas_railway nimblecas_core nimblecas_odesolve nimblecas_discrete_maps std_module)
add_executable(chaos_tests tests/chaos_tests.cpp)
target_link_libraries(chaos_tests
  PRIVATE nimblecas_chaos nimblecas_discrete_maps nimblecas_odesolve nimblecas_core nimblecas_testing std_module)
add_test(NAME chaos_tests COMMAND chaos_tests)
nimblecas_add_fuzz(chaos nimblecas_discrete_maps nimblecas_odesolve)

# ---- nimblecas.fractals : IFS dimension, Mandelbrot and Julia membership ----
add_library(nimblecas_fractals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_fractals PUBLIC
  FILE_SET CXX_MODULES FILES src/fractals/fractals.cppm)
target_sources(nimblecas_fractals PRIVATE src/fractals/fractals.cpp)
target_link_libraries(nimblecas_fractals
  PUBLIC nimblecas_core nimblecas_planar_systems std_module)
add_executable(fractals_tests tests/fractals_tests.cpp)
target_link_libraries(fractals_tests
  PRIVATE nimblecas_fractals nimblecas_planar_systems nimblecas_core nimblecas_testing std_module)
add_test(NAME fractals_tests COMMAND fractals_tests)
nimblecas_add_fuzz(fractals nimblecas_planar_systems)

# ---- nimblecas.hamiltonian_systems : symplectic integrators and Melnikov function ----
add_library(nimblecas_hamiltonian_systems ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_hamiltonian_systems PUBLIC
  FILE_SET CXX_MODULES FILES src/hamiltonian_systems/hamiltonian_systems.cppm)
target_sources(nimblecas_hamiltonian_systems PRIVATE src/hamiltonian_systems/hamiltonian_systems.cpp)
target_link_libraries(nimblecas_hamiltonian_systems
  PUBLIC nimblecas_railway nimblecas_core nimblecas_odesolve std_module)
add_executable(hamiltonian_systems_tests tests/hamiltonian_systems_tests.cpp)
target_link_libraries(hamiltonian_systems_tests
  PRIVATE nimblecas_hamiltonian_systems nimblecas_odesolve nimblecas_core nimblecas_testing std_module)
add_test(NAME hamiltonian_systems_tests COMMAND hamiltonian_systems_tests)
nimblecas_add_fuzz(hamiltonian_systems nimblecas_odesolve)

# ---- nimblecas.conley_morse : Morse decomposition on a box grid ----
add_library(nimblecas_conley_morse ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_conley_morse PUBLIC
  FILE_SET CXX_MODULES FILES src/conley_morse/conley_morse.cppm)
target_sources(nimblecas_conley_morse PRIVATE src/conley_morse/conley_morse.cpp)
target_link_libraries(nimblecas_conley_morse
  PUBLIC nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_graph)
add_executable(conley_morse_tests tests/conley_morse_tests.cpp)
target_link_libraries(conley_morse_tests
  PRIVATE nimblecas_conley_morse nimblecas_core nimblecas_testing std_module)
add_test(NAME conley_morse_tests COMMAND conley_morse_tests)
nimblecas_add_fuzz(conley_morse )
# ---- nimblecas.portable_math : log, exp and variates with the same bits on every platform ----
add_library(nimblecas_portable_math ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_portable_math PUBLIC
  FILE_SET CXX_MODULES FILES src/portable_math/portable_math.cppm)
target_sources(nimblecas_portable_math PRIVATE src/portable_math/portable_math.cpp)
target_link_libraries(nimblecas_portable_math PUBLIC nimblecas_rng nimblecas_core std_module)
add_executable(portable_math_tests tests/portable_math_tests.cpp)
target_link_libraries(portable_math_tests
  PRIVATE nimblecas_portable_math nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME portable_math_tests COMMAND portable_math_tests)
nimblecas_add_fuzz(portable_math nimblecas_rng)

# ---- nimblecas.game_search : minimax to Monte Carlo trees, bandits, nimbers ----
add_library(nimblecas_game_search ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_game_search PUBLIC
  FILE_SET CXX_MODULES FILES src/game_search/game_search.cppm)
target_sources(nimblecas_game_search PRIVATE
  src/game_search/game_search.cpp
  src/game_search/game_montecarlo.cpp
  src/game_search/game_impartial.cpp)
target_link_libraries(nimblecas_game_search
  PUBLIC nimblecas_rng nimblecas_bigmatrix nimblecas_bigrational nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_portable_math nimblecas_bigint)
add_executable(game_search_tests tests/game_search_tests.cpp)
target_link_libraries(game_search_tests
  PRIVATE nimblecas_game_search nimblecas_rng nimblecas_bigmatrix nimblecas_bigrational nimblecas_core
          nimblecas_testing std_module)
add_test(NAME game_search_tests COMMAND game_search_tests)
nimblecas_add_fuzz(game_search nimblecas_rng nimblecas_bigmatrix nimblecas_bigrational)

# ---- nimblecas.backtracking : pruned search, branch and bound, exact cover, tours ----
add_library(nimblecas_backtracking ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_backtracking PUBLIC
  FILE_SET CXX_MODULES FILES src/backtracking/backtracking.cppm)
target_sources(nimblecas_backtracking PRIVATE
  src/backtracking/backtracking.cpp
  src/backtracking/exact_cover.cpp
  src/backtracking/tours.cpp)
target_link_libraries(nimblecas_backtracking PUBLIC nimblecas_graph nimblecas_railway nimblecas_core std_module)
add_executable(backtracking_tests tests/backtracking_tests.cpp)
target_link_libraries(backtracking_tests
  PRIVATE nimblecas_backtracking nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME backtracking_tests COMMAND backtracking_tests)
nimblecas_add_fuzz(backtracking nimblecas_graph)

# ---- nimblecas.metaheuristics : annealing, evolution, swarms, local search, tours ----
add_library(nimblecas_metaheuristics ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_metaheuristics PUBLIC
  FILE_SET CXX_MODULES FILES src/metaheuristics/metaheuristics.cppm)
target_sources(nimblecas_metaheuristics PRIVATE
  src/metaheuristics/candidate_search.cpp
  src/metaheuristics/real_search.cpp
  src/metaheuristics/tour_search.cpp)
target_link_libraries(nimblecas_metaheuristics
  PUBLIC nimblecas_rng nimblecas_railway nimblecas_core std_module PRIVATE nimblecas_portable_math)
add_executable(metaheuristics_tests tests/metaheuristics_tests.cpp)
target_link_libraries(metaheuristics_tests
  PRIVATE nimblecas_metaheuristics nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME metaheuristics_tests COMMAND metaheuristics_tests)
nimblecas_add_fuzz(metaheuristics nimblecas_rng)

# ---- nimblecas.graph_algorithms : routes, cuts, trees and structure on nimblecas.graph ----
add_library(nimblecas_graph_algorithms ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_graph_algorithms PUBLIC
  FILE_SET CXX_MODULES FILES src/graph_algorithms/graph_algorithms.cppm)
target_sources(nimblecas_graph_algorithms PRIVATE
  src/graph_algorithms/routes.cpp
  src/graph_algorithms/cuts_and_trees.cpp
  src/graph_algorithms/moving_routes.cpp
  src/graph_algorithms/generators.cpp
  src/graph_algorithms/structure.cpp
  src/graph_algorithms/planarity.cpp
  src/graph_algorithms/networks.cpp)
target_link_libraries(nimblecas_graph_algorithms
  PUBLIC nimblecas_graph nimblecas_railway nimblecas_core std_module
  PRIVATE nimblecas_graph_realization nimblecas_backtracking nimblecas_search nimblecas_rng)
add_executable(graph_algorithms_tests tests/graph_algorithms_tests.cpp)
target_link_libraries(graph_algorithms_tests
  PRIVATE nimblecas_graph_algorithms nimblecas_graph nimblecas_core nimblecas_testing std_module)
add_test(NAME graph_algorithms_tests COMMAND graph_algorithms_tests)
nimblecas_add_fuzz(graph_algorithms nimblecas_graph)
# ---- nimblecas.connecting_orbits : homoclinic and heteroclinic orbits ----

# ---- nimblecas.discrete_maps : maps and symbolic dynamics ----

# ---- nimblecas.chaos : Lyapunov spectra, dimensions, embedding, 0-1 test ----

# ---- nimblecas.square_roots : one form for numbers with nested square roots ----
add_library(nimblecas_square_roots ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_square_roots PUBLIC
  FILE_SET CXX_MODULES FILES src/square_roots/square_roots.cppm)
target_sources(nimblecas_square_roots PRIVATE src/square_roots/square_roots.cpp)
target_link_libraries(nimblecas_square_roots
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_root_sums nimblecas_simplify nimblecas_expand nimblecas_expr_operators)
add_executable(square_roots_tests tests/square_roots_tests.cpp)
target_link_libraries(square_roots_tests
  PRIVATE nimblecas_square_roots nimblecas_symbolic nimblecas_reader nimblecas_evalnum nimblecas_core nimblecas_testing std_module)
add_test(NAME square_roots_tests COMMAND square_roots_tests)
nimblecas_add_fuzz(square_roots nimblecas_symbolic nimblecas_evalnum nimblecas_fuzz_exact)

# ---- nimblecas.complex_expressions : values, parts and the Cauchy-Riemann test of complex expressions ----
add_library(nimblecas_complex_expressions ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_complex_expressions PUBLIC
  FILE_SET CXX_MODULES FILES src/complex_expressions/complex_expressions.cppm)
target_sources(nimblecas_complex_expressions PRIVATE src/complex_expressions/complex_expressions.cpp)
target_link_libraries(nimblecas_complex_expressions
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_tensor_algebra std_module
  PRIVATE nimblecas_bigrational nimblecas_ratpoly nimblecas_simplify nimblecas_expand nimblecas_diff nimblecas_symint nimblecas_evalnum nimblecas_expr_operators nimblecas_special nimblecas_square_roots)
add_executable(complex_expressions_tests tests/complex_expressions_tests.cpp)
target_link_libraries(complex_expressions_tests
  PRIVATE nimblecas_complex_expressions nimblecas_symbolic nimblecas_tensor_algebra nimblecas_reader nimblecas_evalnum nimblecas_expr_operators nimblecas_core nimblecas_testing std_module)
add_test(NAME complex_expressions_tests COMMAND complex_expressions_tests)
nimblecas_add_fuzz(complex_expressions nimblecas_symbolic nimblecas_tensor_algebra nimblecas_evalnum nimblecas_expr_operators nimblecas_fuzz_exact)

# ---- nimblecas.singularities : poles, residues, Laurent coefficients and zeros of expressions ----
add_library(nimblecas_singularities ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_singularities PUBLIC
  FILE_SET CXX_MODULES FILES src/singularities/singularities.cppm)
target_sources(nimblecas_singularities PRIVATE src/singularities/singularities.cpp)
target_link_libraries(nimblecas_singularities
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_ratpoly nimblecas_simplify nimblecas_expand nimblecas_solve nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions)
add_executable(singularities_tests tests/singularities_tests.cpp)
target_link_libraries(singularities_tests
  PRIVATE nimblecas_singularities nimblecas_symbolic nimblecas_reader nimblecas_expr_operators nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME singularities_tests COMMAND singularities_tests)
nimblecas_add_fuzz(singularities nimblecas_symbolic nimblecas_complex_expressions nimblecas_fuzz_exact)

# ---- nimblecas.contour_integrals : contours, the residue theorem, argument principle and real integrals ----
add_library(nimblecas_contour_integrals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_contour_integrals PUBLIC
  FILE_SET CXX_MODULES FILES src/contour_integrals/contour_integrals.cppm)
target_sources(nimblecas_contour_integrals PRIVATE src/contour_integrals/contour_integrals.cpp)
target_link_libraries(nimblecas_contour_integrals
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_bigrational nimblecas_bigratpoly nimblecas_quadrature std_module
  PRIVATE nimblecas_simplify nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions nimblecas_singularities)
add_executable(contour_integrals_tests tests/contour_integrals_tests.cpp)
target_link_libraries(contour_integrals_tests
  PRIVATE nimblecas_contour_integrals nimblecas_symbolic nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_quadrature nimblecas_reader nimblecas_expr_operators nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME contour_integrals_tests COMMAND contour_integrals_tests)
nimblecas_add_fuzz(contour_integrals nimblecas_symbolic nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_quadrature nimblecas_complex_expressions nimblecas_evalnum nimblecas_fuzz_exact)

# ---- nimblecas.conformal_maps : Moebius maps, the sphere, Joukowski, Schwarz-Christoffel ----
add_library(nimblecas_conformal_maps ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_conformal_maps PUBLIC
  FILE_SET CXX_MODULES FILES src/conformal_maps/conformal_maps.cppm)
target_sources(nimblecas_conformal_maps PRIVATE src/conformal_maps/conformal_maps.cpp)
target_link_libraries(nimblecas_conformal_maps
  PUBLIC nimblecas_railway nimblecas_core nimblecas_ratpoly nimblecas_complex nimblecas_symbolic std_module
  PRIVATE nimblecas_quadrature nimblecas_nlsolve nimblecas_expr_operators nimblecas_complex_expressions)
add_executable(conformal_maps_tests tests/conformal_maps_tests.cpp)
target_link_libraries(conformal_maps_tests
  PRIVATE nimblecas_conformal_maps nimblecas_ratpoly nimblecas_complex nimblecas_symbolic nimblecas_reader nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME conformal_maps_tests COMMAND conformal_maps_tests)
nimblecas_add_fuzz(conformal_maps nimblecas_ratpoly nimblecas_complex nimblecas_symbolic nimblecas_complex_expressions)

# ---- nimblecas.analytic_continuation : continuation along paths, cuts, monodromy of algebraic functions ----
add_library(nimblecas_analytic_continuation ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_analytic_continuation PUBLIC
  FILE_SET CXX_MODULES FILES src/analytic_continuation/analytic_continuation.cppm)
target_sources(nimblecas_analytic_continuation PRIVATE src/analytic_continuation/analytic_continuation.cpp)
target_link_libraries(nimblecas_analytic_continuation
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_contour_integrals std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_bigresultant nimblecas_expr_operators nimblecas_complex_expressions)
add_executable(analytic_continuation_tests tests/analytic_continuation_tests.cpp)
target_link_libraries(analytic_continuation_tests
  PRIVATE nimblecas_analytic_continuation nimblecas_symbolic nimblecas_reader nimblecas_complex_expressions nimblecas_contour_integrals nimblecas_core nimblecas_testing std_module)
add_test(NAME analytic_continuation_tests COMMAND analytic_continuation_tests)
nimblecas_add_fuzz(analytic_continuation nimblecas_symbolic nimblecas_complex_expressions nimblecas_contour_integrals nimblecas_fuzz_exact)

# ---- nimblecas.infinite_products : infinite products in closed form and by value ----
add_library(nimblecas_infinite_products ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_infinite_products PUBLIC
  FILE_SET CXX_MODULES FILES src/infinite_products/infinite_products.cppm)
target_sources(nimblecas_infinite_products PRIVATE src/infinite_products/infinite_products.cpp)
target_link_libraries(nimblecas_infinite_products
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_simplify nimblecas_expr_operators nimblecas_singularities nimblecas_complex_expressions)
add_executable(infinite_products_tests tests/infinite_products_tests.cpp)
target_link_libraries(infinite_products_tests
  PRIVATE nimblecas_infinite_products nimblecas_symbolic nimblecas_reader nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME infinite_products_tests COMMAND infinite_products_tests)
nimblecas_add_fuzz(infinite_products nimblecas_symbolic nimblecas_complex_expressions)

# ---- nimblecas.gauge_scales : gauge functions, expansions in them and dominant balance ----
add_library(nimblecas_gauge_scales ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_gauge_scales PUBLIC
  FILE_SET CXX_MODULES FILES src/gauge_scales/gauge_scales.cppm)
target_sources(nimblecas_gauge_scales PRIVATE src/gauge_scales/gauge_scales.cpp)
target_link_libraries(nimblecas_gauge_scales
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_symbolic std_module
  PRIVATE nimblecas_bigint nimblecas_simplify nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions)
add_executable(gauge_scales_tests tests/gauge_scales_tests.cpp)
target_link_libraries(gauge_scales_tests
  PRIVATE nimblecas_gauge_scales nimblecas_bigint nimblecas_bigrational nimblecas_symbolic nimblecas_reader nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME gauge_scales_tests COMMAND gauge_scales_tests)
nimblecas_add_fuzz(gauge_scales nimblecas_bigint nimblecas_bigrational nimblecas_symbolic nimblecas_tensor_algebra nimblecas_complex_expressions nimblecas_fuzz_exact)

# ---- nimblecas.convex_gauge : the Minkowski gauge, support function and polar set of a convex body ----
add_library(nimblecas_convex_gauge ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_convex_gauge PUBLIC
  FILE_SET CXX_MODULES FILES src/convex_gauge/convex_gauge.cppm)
target_sources(nimblecas_convex_gauge PRIVATE src/convex_gauge/convex_gauge.cpp)
target_link_libraries(nimblecas_convex_gauge
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic nimblecas_ratpoly nimblecas_matrix std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_lp nimblecas_expr_operators nimblecas_complex_expressions)
add_executable(convex_gauge_tests tests/convex_gauge_tests.cpp)
target_link_libraries(convex_gauge_tests
  PRIVATE nimblecas_convex_gauge nimblecas_symbolic nimblecas_ratpoly nimblecas_matrix nimblecas_reader nimblecas_complex_expressions nimblecas_core nimblecas_testing std_module)
add_test(NAME convex_gauge_tests COMMAND convex_gauge_tests)
nimblecas_add_fuzz(convex_gauge nimblecas_symbolic nimblecas_ratpoly nimblecas_matrix nimblecas_complex_expressions)

# ---- nimblecas.reduction_formulae : reduction formulae for integrals ----
add_library(nimblecas_reduction_formulae ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_reduction_formulae PUBLIC
  FILE_SET CXX_MODULES FILES src/reduction_formulae/reduction_formulae.cppm)
target_sources(nimblecas_reduction_formulae PRIVATE src/reduction_formulae/reduction_formulae.cpp)
target_link_libraries(nimblecas_reduction_formulae
  PUBLIC nimblecas_railway nimblecas_core nimblecas_symbolic std_module
  PRIVATE nimblecas_bigint nimblecas_bigrational nimblecas_simplify nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions nimblecas_symint)
add_executable(reduction_formulae_tests tests/reduction_formulae_tests.cpp)
target_link_libraries(reduction_formulae_tests
  PRIVATE nimblecas_reduction_formulae nimblecas_symbolic nimblecas_diff nimblecas_evalnum nimblecas_reader nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_core nimblecas_testing std_module)
add_test(NAME reduction_formulae_tests COMMAND reduction_formulae_tests)
nimblecas_add_fuzz(reduction_formulae nimblecas_symbolic nimblecas_diff nimblecas_evalnum nimblecas_expr_operators nimblecas_quadrature)

# ---- nimblecas.parameter_integrals : integrals with a parameter, Leibniz and Feynman ----
add_library(nimblecas_parameter_integrals ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_parameter_integrals PUBLIC
  FILE_SET CXX_MODULES FILES src/parameter_integrals/parameter_integrals.cppm)
target_sources(nimblecas_parameter_integrals PRIVATE src/parameter_integrals/parameter_integrals.cpp)
target_link_libraries(nimblecas_parameter_integrals
  PUBLIC nimblecas_railway nimblecas_core nimblecas_ratpoly nimblecas_symbolic nimblecas_quadrature std_module
  PRIVATE nimblecas_simplify nimblecas_expand nimblecas_diff nimblecas_evalnum nimblecas_expr_operators nimblecas_tensor_algebra nimblecas_complex_expressions nimblecas_reduction_formulae)
add_executable(parameter_integrals_tests tests/parameter_integrals_tests.cpp)
target_link_libraries(parameter_integrals_tests
  PRIVATE nimblecas_parameter_integrals nimblecas_ratpoly nimblecas_symbolic nimblecas_evalnum nimblecas_reader nimblecas_quadrature nimblecas_core nimblecas_testing std_module)
add_test(NAME parameter_integrals_tests COMMAND parameter_integrals_tests)
nimblecas_add_fuzz(parameter_integrals nimblecas_ratpoly nimblecas_symbolic nimblecas_evalnum nimblecas_expr_operators nimblecas_quadrature)

# ---- nimblecas.delay_systems : systems of delay equations, variable and state-dependent delays ----
add_library(nimblecas_delay_systems ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_delay_systems PUBLIC
  FILE_SET CXX_MODULES FILES src/delay_systems/delay_systems.cppm)
target_sources(nimblecas_delay_systems PRIVATE src/delay_systems/delay_systems.cpp)
target_link_libraries(nimblecas_delay_systems
  PUBLIC nimblecas_railway nimblecas_core  std_module
  PRIVATE nimblecas_quadrature)
add_executable(delay_systems_tests tests/delay_systems_tests.cpp)
target_link_libraries(delay_systems_tests
  PRIVATE nimblecas_delay_systems  nimblecas_core nimblecas_testing std_module)
add_test(NAME delay_systems_tests COMMAND delay_systems_tests)
nimblecas_add_fuzz(delay_systems nimblecas_odesolve)

# ---- nimblecas.delay_stability : characteristic roots and stability of linear delay equations ----
add_library(nimblecas_delay_stability ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_delay_stability PUBLIC
  FILE_SET CXX_MODULES FILES src/delay_stability/delay_stability.cppm)
target_sources(nimblecas_delay_stability PRIVATE src/delay_stability/delay_stability.cpp)
target_link_libraries(nimblecas_delay_stability
  PUBLIC nimblecas_railway nimblecas_core nimblecas_eigensolve std_module
  PRIVATE nimblecas_collocation nimblecas_contour_integrals)
add_executable(delay_stability_tests tests/delay_stability_tests.cpp)
target_link_libraries(delay_stability_tests
  PRIVATE nimblecas_delay_stability nimblecas_eigensolve nimblecas_core nimblecas_testing std_module)
add_test(NAME delay_stability_tests COMMAND delay_stability_tests)
nimblecas_add_fuzz(delay_stability nimblecas_eigensolve)

# ---- nimblecas.decomposition_methods : Adomian decomposition and homotopy methods for systems and boundary values ----
add_library(nimblecas_decomposition_methods ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_decomposition_methods PUBLIC
  FILE_SET CXX_MODULES FILES src/decomposition_methods/decomposition_methods.cppm)
target_sources(nimblecas_decomposition_methods PRIVATE src/decomposition_methods/decomposition_methods.cpp)
target_link_libraries(nimblecas_decomposition_methods
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic std_module
  PRIVATE nimblecas_bigint nimblecas_bigmatrix nimblecas_diff nimblecas_evalnum nimblecas_expand nimblecas_expr_operators nimblecas_integers nimblecas_simplify)
add_executable(decomposition_methods_tests tests/decomposition_methods_tests.cpp)
target_link_libraries(decomposition_methods_tests
  PRIVATE nimblecas_decomposition_methods nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_reader nimblecas_expand nimblecas_core nimblecas_testing std_module)
add_test(NAME decomposition_methods_tests COMMAND decomposition_methods_tests)
nimblecas_add_fuzz(decomposition_methods nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_evalnum nimblecas_expr_operators)

# ---- nimblecas.probabilistic_bounds : alteration, Janson, Suen, entropy and martingale bounds ----
add_library(nimblecas_probabilistic_bounds ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_probabilistic_bounds PUBLIC
  FILE_SET CXX_MODULES FILES src/probabilistic_bounds/probabilistic_bounds.cppm)
target_sources(nimblecas_probabilistic_bounds PRIVATE src/probabilistic_bounds/probabilistic_bounds.cpp)
target_link_libraries(nimblecas_probabilistic_bounds
  PUBLIC nimblecas_railway nimblecas_core nimblecas_bigint nimblecas_bigrational std_module
  PRIVATE nimblecas_bigcombinatorics nimblecas_integers)
add_executable(probabilistic_bounds_tests tests/probabilistic_bounds_tests.cpp)
target_link_libraries(probabilistic_bounds_tests
  PRIVATE nimblecas_probabilistic_bounds nimblecas_bigint nimblecas_bigrational nimblecas_core nimblecas_testing std_module)
add_test(NAME probabilistic_bounds_tests COMMAND probabilistic_bounds_tests)
nimblecas_add_fuzz(probabilistic_bounds nimblecas_bigint nimblecas_bigrational nimblecas_graph nimblecas_graph_algorithms)

# ---- nimblecas.mcp : Model Context Protocol server, and its program ----
add_library(nimblecas_mcp_server ${NIMBLECAS_MODULE_LINK_TYPE})
target_sources(nimblecas_mcp_server PUBLIC
  FILE_SET CXX_MODULES FILES src/mcp/mcp.cppm)
target_sources(nimblecas_mcp_server PRIVATE src/mcp/mcp.cpp src/mcp/reference.cpp src/mcp/pages.cpp)
# The pages come in with #embed, which is standard in C and in C++26.
set_source_files_properties(src/mcp/pages.cpp PROPERTIES COMPILE_OPTIONS -Wno-c23-extensions)
target_link_libraries(nimblecas_mcp_server
  PUBLIC nimblecas_library std_module
  PRIVATE nimblecas_fastjson nimblecas_catalog nimblecas_execdoc nimblecas_animation nimblecas_symbolic nimblecas_bigrational
          nimblecas_graphics nimblecas_core)
add_executable(nimblecas_mcp tools/nimblecas_mcp.cpp)
target_link_libraries(nimblecas_mcp PRIVATE nimblecas_mcp_server nimblecas_standard_library std_module)
add_executable(mcp_tests tests/mcp_tests.cpp)
target_link_libraries(mcp_tests
  PRIVATE nimblecas_mcp_server nimblecas_catalog nimblecas_standard_library nimblecas_fastjson nimblecas_testing std_module)
add_test(NAME mcp_tests COMMAND mcp_tests)
add_executable(mcp_fuzz tests/fuzz/mcp_fuzz.cpp)
target_link_libraries(mcp_fuzz
  PRIVATE nimblecas_mcp_server nimblecas_library nimblecas_catalog nimblecas_bigint nimblecas_fastjson
          nimblecas_fuzz nimblecas_fuzz_exact nimblecas_core std_module)
add_test(NAME mcp_fuzz COMMAND mcp_fuzz)
set_tests_properties(mcp_fuzz PROPERTIES LABELS fuzz TIMEOUT 300)
nimblecas_add_fuzz(quaternion nimblecas_fuzz_exact)
nimblecas_add_fuzz(hypercomplex_products nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(hypercomplex nimblecas_fuzz_exact nimblecas_quaternion nimblecas_complex)
nimblecas_add_fuzz(cayley_dickson_laws nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(octonion_symmetry nimblecas_cayley_dickson_laws nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(hypercomplex_integers nimblecas_cayley_dickson nimblecas_bigmatrix nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(clifford_algebra nimblecas_fuzz_exact nimblecas_hypercomplex nimblecas_ratpoly nimblecas_bigrational nimblecas_bigint nimblecas_symbolic)
nimblecas_add_fuzz(clifford_structure nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_quaternion nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(gamma_matrices nimblecas_clifford_algebra nimblecas_hypercomplex nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(clifford_blades nimblecas_clifford_algebra nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(clifford_versors nimblecas_clifford_algebra nimblecas_quaternion nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(projective_algebra nimblecas_clifford_algebra nimblecas_clifford_versors nimblecas_plane_geometry nimblecas_quaternion nimblecas_root_sums nimblecas_space_geometry nimblecas_space_maps nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(conformal_algebra nimblecas_clifford_algebra nimblecas_clifford_versors nimblecas_projective_algebra nimblecas_root_sums nimblecas_space_geometry nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(clifford_calculus nimblecas_clifford_algebra nimblecas_bigrational nimblecas_bigint nimblecas_bigmatrix nimblecas_forms nimblecas_normal_forms nimblecas_symbolic nimblecas_tensor_algebra)
nimblecas_add_fuzz(weyl_algebra nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(eta_quotients nimblecas_bigint nimblecas_bigrational nimblecas_integers nimblecas_q_products)
nimblecas_add_fuzz(q_products nimblecas_bigint)
nimblecas_add_fuzz(multiple_gamma nimblecas_special)
nimblecas_add_fuzz(euler_products nimblecas_special)
nimblecas_add_fuzz(mittag_leffler )
nimblecas_add_fuzz(blaschke_maps )
nimblecas_add_fuzz(entire_growth nimblecas_complex_expressions nimblecas_tensor_algebra nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_symbolic nimblecas_expr_operators)
nimblecas_add_fuzz(big_complex nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball)
nimblecas_add_fuzz(big_zeta nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_diophantine nimblecas_special nimblecas_zeta_functions)
nimblecas_add_fuzz(hadamard_products nimblecas_symbolic nimblecas_expr_operators nimblecas_bigfloat nimblecas_big_ball nimblecas_big_complex nimblecas_big_zeta nimblecas_entire_growth)
nimblecas_add_fuzz(euler_constants nimblecas_bigint nimblecas_bigfloat nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_big_zeta nimblecas_euler_products)
nimblecas_add_fuzz(schur_interpolation nimblecas_bigint nimblecas_bigrational nimblecas_exact_complex)
nimblecas_add_fuzz(exact_complex nimblecas_bigint nimblecas_bigrational)
nimblecas_add_fuzz(barnes_functions nimblecas_bigfloat nimblecas_big_ball nimblecas_big_complex)
nimblecas_add_fuzz(polynomial_zeros nimblecas_bigint nimblecas_bigrational nimblecas_bigratpoly nimblecas_big_ball nimblecas_big_complex nimblecas_exact_complex nimblecas_linear_systems)
nimblecas_add_fuzz(inner_outer nimblecas_bigint nimblecas_bigrational nimblecas_big_ball nimblecas_big_complex nimblecas_exact_complex nimblecas_polynomial_zeros nimblecas_schur_interpolation)
nimblecas_add_fuzz(cayley_dickson nimblecas_fuzz_exact nimblecas_quaternion nimblecas_ratpoly nimblecas_bigrational nimblecas_bigint nimblecas_symbolic)
nimblecas_add_fuzz(diffgeom nimblecas_tensor_algebra nimblecas_tensor nimblecas_diff
                   nimblecas_evalnum nimblecas_quadrature nimblecas_symbolic)
nimblecas_add_fuzz(tensor_algebra nimblecas_zero_test nimblecas_fuzz_exact nimblecas_tensor nimblecas_diff nimblecas_evalnum
                   nimblecas_symbolic)
nimblecas_add_fuzz(bigrational nimblecas_fuzz_exact)
nimblecas_add_fuzz(polynomial nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(matrix nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigmatrix nimblecas_fuzz_exact)
nimblecas_add_fuzz(symbolic nimblecas_fuzz_exact)
nimblecas_add_fuzz(simplify nimblecas_fuzz_exact nimblecas_evalnum)
nimblecas_add_fuzz(expand nimblecas_fuzz_exact)
nimblecas_add_fuzz(roots nimblecas_fuzz_exact)
nimblecas_add_fuzz(factor nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigfactor nimblecas_fuzz_exact)
nimblecas_add_fuzz(contfrac nimblecas_fuzz_exact)
nimblecas_add_fuzz(pade nimblecas_fuzz_exact nimblecas_powerseries)
nimblecas_add_fuzz(series nimblecas_fuzz_exact)
nimblecas_add_fuzz(orthopoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(pfd nimblecas_fuzz_exact)
nimblecas_add_fuzz(solve nimblecas_fuzz_exact)
nimblecas_add_fuzz(bandsolve nimblecas_fuzz_exact nimblecas_matrix nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(bitset)
nimblecas_add_fuzz(cache nimblecas_fuzz_exact nimblecas_symbolic)
nimblecas_add_fuzz(bitcsp nimblecas_bitset)
nimblecas_add_fuzz(csp nimblecas_bigint)
nimblecas_add_fuzz(analysis nimblecas_fuzz_exact nimblecas_ratpoly nimblecas_matrix nimblecas_dynamics)
nimblecas_add_fuzz(analytics)
nimblecas_add_fuzz(csp_compile nimblecas_csp nimblecas_bigint)
nimblecas_add_fuzz(csp_dist nimblecas_csp nimblecas_bigint nimblecas_taskdag)
nimblecas_add_fuzz(logic nimblecas_bigint)
nimblecas_add_fuzz(logic_parser nimblecas_logic)
nimblecas_add_fuzz(logic_index nimblecas_logic)
nimblecas_add_fuzz(logic_dist nimblecas_logic nimblecas_taskdag)
nimblecas_add_fuzz(logic_compile nimblecas_logic nimblecas_logic_parser)
nimblecas_add_fuzz(ipm nimblecas_lp nimblecas_ratpoly)
nimblecas_add_fuzz(nlsolve)
nimblecas_add_fuzz(svd nimblecas_eigensolve nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(qrschur nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(numeigen nimblecas_ratpoly)
nimblecas_add_fuzz(krylov nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(cheigen nimblecas_cmatrix nimblecas_complex nimblecas_ratpoly)
nimblecas_add_fuzz(matstruct nimblecas_matrix nimblecas_ratpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(finance nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(portfolio nimblecas_analytics)
nimblecas_add_fuzz(bondstrat)
nimblecas_add_fuzz(mmstrat)
nimblecas_add_fuzz(futures)
nimblecas_add_fuzz(fxstrat nimblecas_pricing)
nimblecas_add_fuzz(optstrat nimblecas_pricing)
nimblecas_add_fuzz(svgplot)
nimblecas_add_fuzz(pricing nimblecas_svgplot)
nimblecas_add_fuzz(marketdata)
nimblecas_add_fuzz(fixedincome nimblecas_finance nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(lp nimblecas_fuzz_exact nimblecas_bigrational nimblecas_bigratpoly)
nimblecas_add_fuzz(memo_dist nimblecas_taskdag nimblecas_parallel)
nimblecas_add_fuzz(vectorcalc nimblecas_fuzz_exact nimblecas_symbolic nimblecas_bigrational)
nimblecas_add_fuzz(lie nimblecas_fuzz_exact nimblecas_matrix nimblecas_bigrational nimblecas_bigratpoly)
nimblecas_add_fuzz(forms nimblecas_fuzz_exact nimblecas_symbolic nimblecas_bigrational)
nimblecas_add_fuzz(latex nimblecas_fuzz_exact nimblecas_symbolic nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(reader nimblecas_fuzz_exact nimblecas_symbolic nimblecas_simplify nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(symint nimblecas_fuzz_exact nimblecas_symbolic nimblecas_ratpoly)
nimblecas_add_fuzz(mvpoly nimblecas_fuzz_exact nimblecas_bigrational)
nimblecas_add_fuzz(limits nimblecas_fuzz_exact nimblecas_symbolic)
nimblecas_add_fuzz(modgcd nimblecas_fuzz_exact nimblecas_polynomial nimblecas_bigratpoly)
nimblecas_add_fuzz(recurrence nimblecas_fuzz_exact nimblecas_symbolic)
nimblecas_add_fuzz(eigen nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigeigen nimblecas_fuzz_exact nimblecas_bigmatrix nimblecas_bigint)
nimblecas_add_fuzz(matexp nimblecas_fuzz_exact)
nimblecas_add_fuzz(matdecomp nimblecas_fuzz_exact)
nimblecas_add_fuzz(kronprod nimblecas_fuzz_exact)
nimblecas_add_fuzz(tensor nimblecas_fuzz_exact nimblecas_diff)
nimblecas_add_fuzz(jordan nimblecas_fuzz_exact nimblecas_algnum nimblecas_bigalgnum)
nimblecas_add_fuzz(bigfrobenius nimblecas_fuzz_exact nimblecas_bigmatrix nimblecas_bigratpoly)
nimblecas_add_fuzz(frobenius nimblecas_fuzz_exact nimblecas_bigmatrix nimblecas_bigratpoly)
nimblecas_add_fuzz(splitfield nimblecas_fuzz_exact nimblecas_algnum nimblecas_algpoly)
nimblecas_add_fuzz(bigsplitfield nimblecas_fuzz_exact nimblecas_bigalgnum nimblecas_bigalgpoly)
nimblecas_add_fuzz(ratint nimblecas_fuzz_exact)
nimblecas_add_fuzz(rothstein nimblecas_fuzz_exact nimblecas_algnum nimblecas_algpoly)
nimblecas_add_fuzz(diff nimblecas_fuzz_exact nimblecas_evalnum)
nimblecas_add_fuzz(powerseries nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigpowerseries nimblecas_fuzz_exact)
nimblecas_add_fuzz(laurent nimblecas_fuzz_exact)
nimblecas_add_fuzz(complex nimblecas_fuzz_exact)
nimblecas_add_fuzz(cmatrix nimblecas_fuzz_exact)
nimblecas_add_fuzz(combinatorics nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigcombinatorics nimblecas_fuzz_exact)
nimblecas_add_fuzz(numbertheory nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigdecimal nimblecas_fuzz_exact)
nimblecas_add_fuzz(int128 nimblecas_fuzz_exact)
nimblecas_add_fuzz(currency nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigfloat nimblecas_fuzz_exact)
nimblecas_add_fuzz(algnum nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigalgnum nimblecas_fuzz_exact)
nimblecas_add_fuzz(resultant nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigresultant nimblecas_fuzz_exact)
nimblecas_add_fuzz(algpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(bigalgpoly nimblecas_fuzz_exact)
nimblecas_add_fuzz(homology nimblecas_bigint)
nimblecas_add_fuzz(homotopy nimblecas_homology nimblecas_surfaces nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(surfaces nimblecas_homology nimblecas_knots nimblecas_bigint)
nimblecas_add_fuzz(knots nimblecas_homology nimblecas_bigint)
nimblecas_add_fuzz(persistence nimblecas_homology nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(groebner nimblecas_mvpoly nimblecas_resultant nimblecas_ratpoly
                   nimblecas_bigmatrix nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint)
nimblecas_add_fuzz(algebraic_geometry nimblecas_groebner nimblecas_mvpoly nimblecas_bigrational
                   nimblecas_bigint)
nimblecas_add_fuzz(implicit nimblecas_fuzz_exact nimblecas_evalnum nimblecas_bigpowerseries nimblecas_bigrational
                   nimblecas_bigint nimblecas_symbolic)
nimblecas_add_fuzz(operator_method nimblecas_fuzz_exact nimblecas_diff nimblecas_simplify nimblecas_evalnum
                   nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint
                   nimblecas_symbolic)
nimblecas_add_fuzz(rsolve nimblecas_fuzz_exact nimblecas_evalnum nimblecas_bigmatrix
                   nimblecas_bigratpoly nimblecas_bigrational nimblecas_bigint nimblecas_symbolic)

add_executable(linear_systems_tests tests/linear_systems_tests.cpp)
target_link_libraries(linear_systems_tests
  PRIVATE nimblecas_linear_systems nimblecas_evalnum nimblecas_bigrational nimblecas_bigratpoly
          nimblecas_bigmatrix nimblecas_symbolic nimblecas_testing nimblecas_core std_module)
add_test(NAME linear_systems_tests COMMAND linear_systems_tests)
nimblecas_add_fuzz(linear_systems nimblecas_evalnum nimblecas_bigrational nimblecas_bigratpoly
                   nimblecas_bigmatrix nimblecas_symbolic)

add_executable(robust_control_tests tests/robust_control_tests.cpp)
target_link_libraries(robust_control_tests
  PRIVATE nimblecas_robust_control nimblecas_linear_systems nimblecas_dense_matrix nimblecas_railway nimblecas_core nimblecas_testing std_module)
add_test(NAME robust_control_tests COMMAND robust_control_tests)
add_executable(control_design_tests tests/control_design_tests.cpp)
target_link_libraries(control_design_tests
  PRIVATE nimblecas_control_design nimblecas_linear_systems nimblecas_evalnum nimblecas_symbolic
          nimblecas_core nimblecas_testing std_module)
add_test(NAME control_design_tests COMMAND control_design_tests)
nimblecas_add_fuzz(control_design nimblecas_linear_systems nimblecas_evalnum nimblecas_symbolic
                   nimblecas_diff)

add_executable(simulation_tests tests/simulation_tests.cpp)
target_link_libraries(simulation_tests
  PRIVATE nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME simulation_tests COMMAND simulation_tests)
nimblecas_add_fuzz(simulation nimblecas_linear_systems nimblecas_symbolic)
nimblecas_add_fuzz(jit nimblecas_symbolic nimblecas_evalnum)
nimblecas_add_fuzz(mechanical_parts nimblecas_mechanical_parts nimblecas_simulation nimblecas_symbolic)
nimblecas_add_fuzz(fluid_structure nimblecas_fluid_structure nimblecas_finite_elements)
nimblecas_add_fuzz(thermo_elasticity nimblecas_thermo_elasticity nimblecas_finite_elements)
nimblecas_add_fuzz(electronic_parts nimblecas_electronic_parts nimblecas_simulation nimblecas_symbolic)
nimblecas_add_fuzz(bounded_thrust nimblecas_bounded_thrust nimblecas_astrodynamics)
nimblecas_add_fuzz(attitude_control nimblecas_attitude_control nimblecas_attitude)
nimblecas_add_fuzz(attitude nimblecas_attitude)
nimblecas_add_fuzz(qr_updates nimblecas_qr_updates nimblecas_dense_matrix)
nimblecas_add_fuzz(hybrid_automata nimblecas_hybrid_automata nimblecas_simulation nimblecas_symbolic nimblecas_railway)
nimblecas_add_fuzz(cosimulation nimblecas_cosimulation nimblecas_simulation nimblecas_symbolic nimblecas_linear_systems nimblecas_railway)
nimblecas_add_fuzz(robust_control nimblecas_robust_control nimblecas_linear_systems nimblecas_dense_matrix nimblecas_railway)
nimblecas_add_fuzz(celestial nimblecas_symbolic nimblecas_ratpoly nimblecas_powerseries nimblecas_vectorcalc nimblecas_bigrational nimblecas_dynamics nimblecas_mechanics nimblecas_evalnum nimblecas_railway)
nimblecas_add_fuzz(probdist nimblecas_symbolic nimblecas_complex_expressions nimblecas_evalnum nimblecas_quadrature nimblecas_railway)
nimblecas_add_fuzz(exotics nimblecas_pricing nimblecas_quadrature nimblecas_railway)
nimblecas_add_fuzz(riskextra nimblecas_widefloat nimblecas_railway)
nimblecas_add_fuzz(sde nimblecas_core)
nimblecas_add_fuzz(rng nimblecas_core)
nimblecas_add_fuzz(pdenum nimblecas_matrix nimblecas_ratpoly nimblecas_rational_tools)
nimblecas_add_fuzz(pde nimblecas_ratpoly)
nimblecas_add_fuzz(yieldcurve nimblecas_widefloat nimblecas_bigrational nimblecas_finance)
nimblecas_add_fuzz(simd nimblecas_widefloat)
nimblecas_add_fuzz(tape nimblecas_symbolic nimblecas_evalnum nimblecas_diff)
nimblecas_add_fuzz(plate_fields nimblecas_plate_fields nimblecas_simulation nimblecas_finite_elements nimblecas_symbolic)
nimblecas_add_fuzz(modelica nimblecas_modelica nimblecas_simulation)
nimblecas_add_fuzz(thermofluid nimblecas_thermofluid nimblecas_simulation)
nimblecas_add_fuzz(multibody nimblecas_multibody nimblecas_simulation nimblecas_quaternion)
nimblecas_add_fuzz(blocks nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic nimblecas_evalnum nimblecas_tape)
nimblecas_add_fuzz(fields nimblecas_simulation nimblecas_linear_systems nimblecas_symbolic)
nimblecas_add_fuzz(multiphysics nimblecas_simulation nimblecas_symbolic)

if(Python3_Interpreter_FOUND)
  # Before every build: a change of one interface may not compile dozens of sources (scripts/coupling.py), and every
  # target links the modules that its sources import. Everything depends on nimblecas_core, so nothing is compiled before.
  add_custom_target(nimblecas_prebuild_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/coupling.py
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/module_links.py
    COMMENT "Coupling and links of the modules" VERBATIM)
  add_dependencies(nimblecas_core nimblecas_prebuild_check)
  add_test(NAME coupling_test
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/coupling_test.py)
  add_test(NAME keep_bmi_test
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/keep_bmi_test.py ${CMAKE_CXX_COMPILER})
  add_test(NAME fuzz_coverage
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/fuzz_tests.py check)
  add_test(NAME policy_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/policy_check.py)
  add_test(NAME module_links_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/module_links.py)
  add_test(NAME reference_pages_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/reference_pages.py)
  add_test(NAME catalog_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/catalog.py check)
  # The search answers the questions of tests/catalog_questions.txt, and is the same in both languages.
  add_test(NAME catalog_questions
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/catalog.py questions $<TARGET_FILE:catalog_search>)
  # No new declaration is near one that another module has.
  add_test(NAME catalog_duplicates
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/catalog.py duplicates)
  add_test(NAME bindings_check
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/scripts/bindings.py check)
endif()

add_library(plugin_sample_shared SHARED tests/plugin_sample_shared.cpp)
target_link_libraries(plugin_sample_shared
  PRIVATE nimblecas_plugin nimblecas_core std_module)

nimblecas_add_plugin(nimblecas_special_plugin
  SOURCES src/plugins/special_plugin.cpp
  LIBS nimblecas_port_special nimblecas_special)

nimblecas_add_plugin(nimblecas_sde_plugin
  SOURCES src/plugins/sde_plugin.cpp
  LIBS nimblecas_port_sde nimblecas_sde)

nimblecas_add_plugin(nimblecas_dsp_plugin
  SOURCES src/plugins/dsp_plugin.cpp
  LIBS nimblecas_port_dsp nimblecas_dsp)

nimblecas_add_plugin(nimblecas_kalman_plugin
  SOURCES src/plugins/kalman_plugin.cpp
  LIBS nimblecas_port_kalman nimblecas_kalman)

nimblecas_add_plugin(nimblecas_mvpoly_plugin
  SOURCES src/plugins/mvpoly_plugin.cpp
  LIBS nimblecas_port_mvpoly nimblecas_mvpoly nimblecas_bigrational nimblecas_bigint)

nimblecas_add_plugin(nimblecas_linear_solver_plugin
  SOURCES src/plugins/linear_solver_plugin.cpp
  LIBS nimblecas_port_linear_solver nimblecas_dense_solvers)

nimblecas_add_plugin(nimblecas_sched_plugin
  SOURCES src/plugins/sched_plugin.cpp
  LIBS nimblecas_port_sched nimblecas_taskdag_sched nimblecas_taskdag nimblecas_parallel)

add_executable(plugin_tests tests/plugin_tests.cpp)
add_dependencies(plugin_tests
  plugin_sample_shared nimblecas_special_plugin nimblecas_sde_plugin
  nimblecas_dsp_plugin nimblecas_kalman_plugin nimblecas_mvpoly_plugin
  nimblecas_sched_plugin)
target_link_libraries(plugin_tests
  PRIVATE nimblecas_plugin nimblecas_port_special nimblecas_port_sde nimblecas_port_distributed
          nimblecas_port_dsp nimblecas_port_kalman nimblecas_port_mvpoly nimblecas_port_sched
          nimblecas_core nimblecas_testing std_module)
target_compile_definitions(plugin_tests PRIVATE
  NIMBLECAS_SAMPLE_PLUGIN_PATH="$<TARGET_FILE:plugin_sample_shared>"
  NIMBLECAS_LIBRARY_WITHOUT_SERVICES="$<TARGET_FILE:nimblecas_plugin>"
  NIMBLECAS_SPECIAL_PLUGIN_PATH="$<TARGET_FILE:nimblecas_special_plugin>"
  NIMBLECAS_SDE_PLUGIN_PATH="$<TARGET_FILE:nimblecas_sde_plugin>"
  NIMBLECAS_DSP_PLUGIN_PATH="$<TARGET_FILE:nimblecas_dsp_plugin>"
  NIMBLECAS_KALMAN_PLUGIN_PATH="$<TARGET_FILE:nimblecas_kalman_plugin>"
  NIMBLECAS_MVPOLY_PLUGIN_PATH="$<TARGET_FILE:nimblecas_mvpoly_plugin>"
  NIMBLECAS_SCHED_PLUGIN_PATH="$<TARGET_FILE:nimblecas_sched_plugin>")
add_test(NAME plugin_tests COMMAND plugin_tests)
add_executable(port_linear_solver_tests tests/port_linear_solver_tests.cpp)
target_link_libraries(port_linear_solver_tests
  PRIVATE nimblecas_port_linear_solver nimblecas_plugin nimblecas_nlsolve nimblecas_portfolio nimblecas_testing nimblecas_core std_module)
add_test(NAME port_linear_solver_tests COMMAND port_linear_solver_tests)
nimblecas_add_fuzz(port_linear_solver nimblecas_plugin)
add_dependencies(port_linear_solver_fuzz nimblecas_linear_solver_plugin)

add_executable(astrodynamics_tests tests/astrodynamics_tests.cpp)
target_link_libraries(astrodynamics_tests
  PRIVATE nimblecas_astrodynamics nimblecas_odesolve nimblecas_core nimblecas_testing std_module)
add_test(NAME astrodynamics_tests COMMAND astrodynamics_tests)
add_executable(astro_time_tests tests/astro_time_tests.cpp)
target_link_libraries(astro_time_tests
  PRIVATE nimblecas_astro_time nimblecas_core nimblecas_testing std_module)
add_test(NAME astro_time_tests COMMAND astro_time_tests)

add_executable(orbit_perturbations_tests tests/orbit_perturbations_tests.cpp)
target_link_libraries(orbit_perturbations_tests
  PRIVATE nimblecas_orbit_perturbations nimblecas_core nimblecas_testing std_module)
add_test(NAME orbit_perturbations_tests COMMAND orbit_perturbations_tests)

add_executable(orbit_determination_tests tests/orbit_determination_tests.cpp)
target_link_libraries(orbit_determination_tests
  PRIVATE nimblecas_orbit_determination nimblecas_core nimblecas_testing std_module)
add_test(NAME orbit_determination_tests COMMAND orbit_determination_tests)

add_executable(three_body_tests tests/three_body_tests.cpp)
target_link_libraries(three_body_tests
  PRIVATE nimblecas_three_body nimblecas_core nimblecas_testing std_module)
add_test(NAME three_body_tests COMMAND three_body_tests)
add_executable(celestial_tests tests/celestial_tests.cpp)
target_link_libraries(celestial_tests
  PRIVATE nimblecas_celestial nimblecas_latex nimblecas_mechanics nimblecas_testing std_module)
add_test(NAME celestial_tests COMMAND celestial_tests)

add_executable(calcvar_tests tests/calcvar_tests.cpp)
target_link_libraries(calcvar_tests
  PRIVATE nimblecas_calcvar nimblecas_diff nimblecas_simplify nimblecas_symbolic
          nimblecas_cache nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME calcvar_tests COMMAND calcvar_tests)

add_executable(analysis_tests tests/analysis_tests.cpp)
target_link_libraries(analysis_tests
  PRIVATE nimblecas_analysis nimblecas_dynamics nimblecas_eigen nimblecas_matrix
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME analysis_tests COMMAND analysis_tests)

add_executable(control_tests tests/control_tests.cpp)
target_link_libraries(control_tests
  PRIVATE nimblecas_control nimblecas_dynamics nimblecas_eigen nimblecas_matrix
          nimblecas_complex nimblecas_roots nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME control_tests COMMAND control_tests)

add_executable(simd_tests tests/simd_tests.cpp)
target_link_libraries(simd_tests PRIVATE nimblecas_simd nimblecas_testing std_module)
add_test(NAME simd_tests COMMAND simd_tests)

add_executable(polynomial_tests tests/polynomial_tests.cpp)
target_link_libraries(polynomial_tests
  PRIVATE nimblecas_polynomial nimblecas_simd nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME polynomial_tests COMMAND polynomial_tests)

add_executable(polyexpr_tests tests/polyexpr_tests.cpp)
target_link_libraries(polyexpr_tests
  PRIVATE nimblecas_polyexpr nimblecas_polynomial nimblecas_symbolic nimblecas_core
          nimblecas_testing std_module)
add_test(NAME polyexpr_tests COMMAND polyexpr_tests)

add_executable(ratpoly_tests tests/ratpoly_tests.cpp)
target_link_libraries(ratpoly_tests
  PRIVATE nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME ratpoly_tests COMMAND ratpoly_tests)

add_executable(pfd_tests tests/pfd_tests.cpp)
target_link_libraries(pfd_tests
  PRIVATE nimblecas_pfd nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME pfd_tests COMMAND pfd_tests)

add_executable(resultant_tests tests/resultant_tests.cpp)
target_link_libraries(resultant_tests
  PRIVATE nimblecas_resultant nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME resultant_tests COMMAND resultant_tests)

add_executable(ratint_tests tests/ratint_tests.cpp)
target_link_libraries(ratint_tests
  PRIVATE nimblecas_ratint nimblecas_pfd nimblecas_ratpoly nimblecas_polynomial
          nimblecas_core nimblecas_testing std_module)
add_test(NAME ratint_tests COMMAND ratint_tests)

add_executable(rothstein_tests tests/rothstein_tests.cpp)
target_link_libraries(rothstein_tests
  PRIVATE nimblecas_rothstein nimblecas_resultant nimblecas_algnum nimblecas_algpoly
          nimblecas_ratpoly nimblecas_polynomial nimblecas_core nimblecas_testing std_module)
add_test(NAME rothstein_tests COMMAND rothstein_tests)

add_executable(integrate_tests tests/integrate_tests.cpp)
target_link_libraries(integrate_tests
  PRIVATE nimblecas_integrate nimblecas_ratint nimblecas_rothstein nimblecas_pfd
          nimblecas_resultant nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME integrate_tests COMMAND integrate_tests)

add_executable(pdenum_tests tests/pdenum_tests.cpp)
target_link_libraries(pdenum_tests
  PRIVATE nimblecas_pdenum nimblecas_bandsolve nimblecas_matrix nimblecas_ratpoly
          nimblecas_polynomial nimblecas_parallel nimblecas_core nimblecas_testing std_module)
add_test(NAME pdenum_tests COMMAND pdenum_tests)

add_executable(inteq_tests tests/inteq_tests.cpp)
target_link_libraries(inteq_tests
  PRIVATE nimblecas_inteq nimblecas_integrate nimblecas_ratint nimblecas_rothstein
          nimblecas_pfd nimblecas_resultant nimblecas_laplace nimblecas_simplify
          nimblecas_cache nimblecas_matrix nimblecas_symbolic nimblecas_parallel
          nimblecas_ratpoly nimblecas_polynomial nimblecas_simd nimblecas_core
          nimblecas_testing std_module)
add_test(NAME inteq_tests COMMAND inteq_tests)

# ---- cross-module feature / integration tests ----
add_executable(pde_crossmethod_tests tests/pde_crossmethod_tests.cpp)
target_link_libraries(pde_crossmethod_tests
  PRIVATE nimblecas_pde nimblecas_pdenum nimblecas_bandsolve nimblecas_matrix
          nimblecas_ratpoly nimblecas_polynomial nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME pde_crossmethod_tests COMMAND pde_crossmethod_tests)

add_executable(inteq_crossmethod_tests tests/inteq_crossmethod_tests.cpp)
target_link_libraries(inteq_crossmethod_tests
  PRIVATE nimblecas_inteq nimblecas_integrate nimblecas_ratint nimblecas_rothstein
          nimblecas_pfd nimblecas_resultant nimblecas_laplace nimblecas_simplify
          nimblecas_cache nimblecas_matrix nimblecas_symbolic nimblecas_parallel
          nimblecas_ratpoly nimblecas_polynomial nimblecas_simd nimblecas_core
          nimblecas_testing std_module)
add_test(NAME inteq_crossmethod_tests COMMAND inteq_crossmethod_tests)

add_executable(feature_algebra_tests tests/feature_algebra_tests.cpp)
target_link_libraries(feature_algebra_tests
  PRIVATE nimblecas_complex nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME feature_algebra_tests COMMAND feature_algebra_tests)

add_executable(feature_symbolic_tests tests/feature_symbolic_tests.cpp)
target_link_libraries(feature_symbolic_tests
  PRIVATE nimblecas_diff nimblecas_series nimblecas_laplace nimblecas_vectorcalc
          nimblecas_latex nimblecas_polyexpr nimblecas_simplify nimblecas_symbolic
          nimblecas_polynomial nimblecas_cache nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME feature_symbolic_tests COMMAND feature_symbolic_tests)

add_executable(feature_linalg_tests tests/feature_linalg_tests.cpp)
target_link_libraries(feature_linalg_tests
  PRIVATE nimblecas_eigen nimblecas_matexp nimblecas_matdecomp nimblecas_bandsolve
          nimblecas_cmatrix nimblecas_lp nimblecas_stats nimblecas_matrix nimblecas_complex
          nimblecas_roots nimblecas_ratpoly nimblecas_polynomial nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME feature_linalg_tests COMMAND feature_linalg_tests)

add_executable(feature_polycalc_tests tests/feature_polycalc_tests.cpp)
target_link_libraries(feature_polycalc_tests
  PRIVATE nimblecas_integrate nimblecas_ratint nimblecas_rothstein nimblecas_pfd
          nimblecas_resultant nimblecas_roots nimblecas_recurrence nimblecas_orthopoly
          nimblecas_combinatorics nimblecas_ratpoly nimblecas_polynomial nimblecas_core
          nimblecas_testing std_module)
add_test(NAME feature_polycalc_tests COMMAND feature_polycalc_tests)

add_executable(feature_numprob_tests tests/feature_numprob_tests.cpp)
target_link_libraries(feature_numprob_tests
  PRIVATE nimblecas_numeric nimblecas_rng nimblecas_montecarlo nimblecas_mcmc nimblecas_pade
          nimblecas_powerseries nimblecas_dynamics nimblecas_eigen nimblecas_matrix
          nimblecas_ratpoly nimblecas_polynomial nimblecas_parallel nimblecas_core
          nimblecas_testing std_module)
add_test(NAME feature_numprob_tests COMMAND feature_numprob_tests)

add_executable(feature_reasoning_tests tests/feature_reasoning_tests.cpp)
target_link_libraries(feature_reasoning_tests
  PRIVATE nimblecas_search nimblecas_sat nimblecas_csp nimblecas_logic
          nimblecas_bitcsp nimblecas_bitset nimblecas_rng nimblecas_parallel
          nimblecas_core nimblecas_testing std_module)
add_test(NAME feature_reasoning_tests COMMAND feature_reasoning_tests)

add_executable(feature_diffeq_tests tests/feature_diffeq_tests.cpp)
target_link_libraries(feature_diffeq_tests
  PRIVATE nimblecas_ode nimblecas_dde nimblecas_dae nimblecas_perturbation nimblecas_sde
          nimblecas_powerseries nimblecas_matrix nimblecas_rng nimblecas_ratpoly
          nimblecas_core nimblecas_testing std_module)
add_test(NAME feature_diffeq_tests COMMAND feature_diffeq_tests)

add_executable(feature_arithmetic_tests tests/feature_arithmetic_tests.cpp)
target_link_libraries(feature_arithmetic_tests
  PRIVATE nimblecas_bigeigen nimblecas_bigmatrix nimblecas_bigpowerseries
          nimblecas_bigcombinatorics nimblecas_bigrational nimblecas_bigfloat
          nimblecas_bigint nimblecas_int128 nimblecas_numbertheory nimblecas_constants
          nimblecas_doubledouble nimblecas_matrix nimblecas_ratpoly nimblecas_polynomial
          nimblecas_simd nimblecas_rng nimblecas_core nimblecas_testing std_module)
add_test(NAME feature_arithmetic_tests COMMAND feature_arithmetic_tests)

add_executable(feature_applied_numerics_tests tests/feature_applied_numerics_tests.cpp)
target_link_libraries(feature_applied_numerics_tests
  PRIVATE nimblecas_interpolation nimblecas_spectral nimblecas_pdenum nimblecas_qmc
          nimblecas_extrapolation nimblecas_optimize nimblecas_nlsolve nimblecas_control
          nimblecas_stochastic nimblecas_dynamics nimblecas_eigen nimblecas_orthopoly
          nimblecas_bandsolve nimblecas_roots nimblecas_complex nimblecas_stats
          nimblecas_matrix nimblecas_rng nimblecas_ratpoly nimblecas_polynomial
          nimblecas_parallel nimblecas_simd nimblecas_core nimblecas_testing std_module)
add_test(NAME feature_applied_numerics_tests COMMAND feature_applied_numerics_tests)

add_executable(feature_applied_linalg_tests tests/feature_applied_linalg_tests.cpp)
target_link_libraries(feature_applied_linalg_tests
  PRIVATE nimblecas_matstruct nimblecas_lie nimblecas_krylov nimblecas_semigroup
          nimblecas_control nimblecas_analysis nimblecas_matexp nimblecas_matdecomp
          nimblecas_dynamics nimblecas_eigen nimblecas_roots nimblecas_matrix
          nimblecas_ratpoly nimblecas_polynomial nimblecas_complex nimblecas_core
          nimblecas_testing std_module)
add_test(NAME feature_applied_linalg_tests COMMAND feature_applied_linalg_tests)

# CPU profiling harness (perf / VTune) — a plain executable, not a ctest target.
add_executable(cpu_bench tools/cpu_bench.cpp)
target_link_libraries(cpu_bench
  PRIVATE nimblecas_polynomial nimblecas_simd nimblecas_core std_module)

# nimblecas.elementary next to the complex functions of the standard library: times and errors.
add_executable(elementary_bench tools/elementary_bench.cpp)
target_link_libraries(elementary_bench PRIVATE nimblecas_elementary nimblecas_big_elementary nimblecas_core std_module)

# Monte Carlo pricer perf harness (serial vs parallel European, Asian, Longstaff-Schwartz).
add_executable(mc_bench tools/mc_bench.cpp)
target_link_libraries(mc_bench
  PRIVATE nimblecas_pricing nimblecas_core std_module)

# nimblecas.montecarlo serial vs parallel estimators (bit-identity + throughput).
add_executable(montecarlo_bench tools/montecarlo_bench.cpp)
target_link_libraries(montecarlo_bench
  PRIVATE nimblecas_montecarlo nimblecas_parallel nimblecas_core std_module)

# Task DAG scheduler cost-aware ordering benchmark harness (ROADMAP §6.1 / M6).
add_executable(taskdag_sched_bench tools/taskdag_sched_bench.cpp)
target_link_libraries(taskdag_sched_bench
  PRIVATE nimblecas_taskdag_sched nimblecas_taskdag_sgee nimblecas_taskdag
          nimblecas_parallel nimblecas_core std_module)

# Content-addressed memoization benchmark harness (ROADMAP §6.2 item 2 / M7).
add_executable(memo_dist_bench tools/memo_dist_bench.cpp)
target_link_libraries(memo_dist_bench
  PRIVATE nimblecas_memo_dist nimblecas_taskdag_sgee nimblecas_taskdag
          nimblecas_parallel nimblecas_core std_module)

add_executable(parallel_tests tests/parallel_tests.cpp)
target_link_libraries(parallel_tests
  PRIVATE nimblecas_parallel nimblecas_testing std_module)
add_test(NAME parallel_tests COMMAND parallel_tests)

# ---- nimblecas.gpu : CUDA GPU acceleration (ROADMAP 5) — opt-in via -DNIMBLECAS_CUDA=ON --
# The .cu is compiled by nvcc INDEPENDENTLY (a custom command -> static archive), never
# through CMake's CUDA language, so the global clang/libc++ canonical flags (which nvcc
# cannot parse) never reach it. The kernels are reached through the functions of
# src/gpu/gpu_bridge.h; only spans and plain structs cross the nvcc <-> clang boundary.
# ---- nimblecas.memo_postgres : a DistributedMemo backed by a PostgreSQL table ----
#
# OPT-IN. This is the only module with a third-party runtime dependency (libpq), and the build is
# dependency-free by policy everywhere else, so it is OFF by default and nothing else imports it.
# Its tests likewise build only when it does, and the ones needing a live server skip themselves
# unless NIMBLECAS_POSTGRES_DSN names one -- a test that cannot reach a database reports that it
# did not run, rather than passing vacuously.
option(NIMBLECAS_POSTGRES "Build the PostgreSQL-backed distributed memo (requires libpq)" OFF)
if(NIMBLECAS_POSTGRES)
  find_package(PostgreSQL REQUIRED)
  add_library(nimblecas_memo_postgres ${NIMBLECAS_MODULE_LINK_TYPE})
  target_sources(nimblecas_memo_postgres PUBLIC
    FILE_SET CXX_MODULES FILES src/memo_postgres/memo_postgres.cppm)
  target_sources(nimblecas_memo_postgres PRIVATE src/memo_postgres/memo_postgres.cpp)
  target_link_libraries(nimblecas_memo_postgres
    PUBLIC nimblecas_memo_dist nimblecas_taskdag nimblecas_core std_module
    PRIVATE PostgreSQL::PostgreSQL)
  target_include_directories(nimblecas_memo_postgres PRIVATE ${PostgreSQL_INCLUDE_DIRS})

  add_executable(memo_postgres_tests tests/memo_postgres_tests.cpp)
  target_link_libraries(memo_postgres_tests
    PRIVATE nimblecas_memo_postgres nimblecas_memo_dist nimblecas_taskdag nimblecas_core
            nimblecas_testing std_module)
  add_test(NAME memo_postgres_tests COMMAND memo_postgres_tests)
  nimblecas_add_fuzz(memo_postgres nimblecas_memo_dist nimblecas_taskdag PostgreSQL::PostgreSQL)
endif()

option(NIMBLECAS_CUDA "Build the CUDA GPU kernels (requires nvcc)" OFF)
if(NIMBLECAS_CUDA AND NOT WIN32)
  # Allow user override via -DNIMBLECAS_NVCC=/path/to/nvcc; otherwise auto-detect.
  # NOTE: do NOT pre-seed NIMBLECAS_NVCC with an empty CACHE entry -- find_program
  # skips the search when its result variable already holds any value (including ""),
  # which silently leaves nvcc empty and collapses the custom command to a bare `cd`.
  if(NOT NIMBLECAS_NVCC)
    # Every installed toolkit, newest first, then CUDA_HOME, and PATH only as a last
    # resort. A distribution's own nvcc package puts an old compiler at /usr/bin/nvcc --
    # CUDA 12.0 on one of our Blackwell hosts, which cannot emit compute_120 at all -- so
    # searching PATH first picks the one toolkit guaranteed to fail. Globbing beats naming
    # a version: the hard-coded /usr/local/cuda-13.2 that used to sit here existed on
    # neither build machine.
    file(GLOB _cuda_bin_dirs "/usr/local/cuda-*/bin")
    list(SORT _cuda_bin_dirs COMPARE NATURAL ORDER DESCENDING)
    find_program(NIMBLECAS_NVCC_EXE nvcc
      HINTS ${_cuda_bin_dirs} /usr/local/cuda/bin ENV CUDA_HOME ENV PATH REQUIRED)
    set(NIMBLECAS_NVCC "${NIMBLECAS_NVCC_EXE}")
  endif()
  # The GPU architecture nvcc targets. `native` asks nvcc to detect it, which is the default;
  # override with -DNIMBLECAS_CUDA_ARCH=sm_120.
  #
  # This comment used to blame a WSL crash inside libnvidia-ptxjitcompiler on `native`, and
  # claim that naming a real architecture emits SASS and skips the JIT. Both halves were
  # wrong, and the advice did not work. `-arch=sm_120` embeds compute_120 PTX ALONGSIDE the
  # sm_120 cubin (that is what -arch means; only an explicit
  # `-gencode arch=compute_120,code=sm_120` drops the PTX), so the JIT is still reachable --
  # and the crash reproduced with sm_120 anyway. The real cause was outside this repository:
  # a hand-installed driver-535 userspace stack in /lib/x86_64-linux-gnu shadowing the WSL
  # GPU driver, so a 535-era PTX JIT was being driven by a 596 libcuda. Removing the stray
  # 535 libraries fixed it; no build flag here ever could.
  set(NIMBLECAS_CUDA_ARCH "native" CACHE STRING "nvcc -arch value (native, or e.g. sm_120)")
  get_filename_component(_cuda_bin "${NIMBLECAS_NVCC}" DIRECTORY)
  # Take cudart from the SAME toolkit as nvcc first: mixing a 13.x compiler with a 12.x
  # runtime is the other way this goes wrong quietly.
  file(GLOB _cuda_lib_dirs "/usr/local/cuda-*/lib64")
  list(SORT _cuda_lib_dirs COMPARE NATURAL ORDER DESCENDING)
  find_library(NIMBLECAS_CUDART cudart
    HINTS "${_cuda_bin}/../lib64" ${_cuda_lib_dirs} /usr/local/cuda/lib64 REQUIRED)
  get_filename_component(_cuda_libdir "${NIMBLECAS_CUDART}" DIRECTORY)

  set(_gpu_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_kernels.cu")
  set(_gpu_krylov_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_krylov_kernels.cu")
  set(_gpu_pricing_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_pricing_kernels.cu")
  set(_gpu_asian_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_asian_kernels.cu")
  set(_gpu_sweep_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_sweep_kernels.cu")
  set(_gpu_barrier_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_barrier_kernels.cu")
  set(_gpu_lsm_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_lsm_kernels.cu")
  set(_gpu_control_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_control_kernels.cu")
  set(_gpu_wavelet_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_wavelet_kernels.cu")
  set(_gpu_qmc_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_qmc_kernels.cu")
  set(_gpu_lmfit_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_lmfit_kernels.cu")
  set(_gpu_logic_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_logic_kernels.cu")
  set(_gpu_special_sde_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_special_sde_kernels.cu")
  set(_gpu_lib "${CMAKE_BINARY_DIR}/libnimblecas_gpu_kernels.a")
  add_custom_command(
    OUTPUT "${_gpu_lib}"
    COMMAND "${NIMBLECAS_NVCC}" -O3 -std=c++23 -arch=${NIMBLECAS_CUDA_ARCH} -Xcompiler -fPIC
            -DNIMBLECAS_GPU_CUDA
            -I "${CMAKE_SOURCE_DIR}/src/gpu" -lib
            "${_gpu_src}" "${_gpu_krylov_src}" "${_gpu_pricing_src}" "${_gpu_asian_src}" "${_gpu_sweep_src}" "${_gpu_barrier_src}" "${_gpu_lsm_src}" "${_gpu_control_src}" "${_gpu_wavelet_src}" "${_gpu_qmc_src}" "${_gpu_lmfit_src}" "${_gpu_logic_src}" "${_gpu_special_sde_src}" -o "${_gpu_lib}"
    DEPENDS "${_gpu_src}" "${_gpu_krylov_src}" "${_gpu_pricing_src}" "${_gpu_asian_src}" "${_gpu_sweep_src}" "${_gpu_barrier_src}" "${_gpu_lsm_src}" "${_gpu_control_src}" "${_gpu_wavelet_src}" "${_gpu_qmc_src}" "${_gpu_lmfit_src}" "${_gpu_logic_src}" "${_gpu_special_sde_src}"
            "${CMAKE_SOURCE_DIR}/src/gpu/gpu_bridge.h" "${CMAKE_SOURCE_DIR}/src/gpu/gpu_device_buffer.cuh"
            "${CMAKE_SOURCE_DIR}/src/gpu/gpu_random.cuh" "${CMAKE_SOURCE_DIR}/src/gpu/gpu_monte_carlo.cuh"
            "${CMAKE_SOURCE_DIR}/src/gpu/gpu_special_sde_device.cuh"

    VERBATIM
    COMMENT "nvcc: building CUDA GPU kernels (-arch=${NIMBLECAS_CUDA_ARCH})")
  add_custom_target(nimblecas_gpu_kernels DEPENDS "${_gpu_lib}")

  add_library(nimblecas_gpu ${NIMBLECAS_MODULE_LINK_TYPE})
  target_sources(nimblecas_gpu PUBLIC FILE_SET CXX_MODULES FILES src/gpu/gpu.cppm)
  target_include_directories(nimblecas_gpu PRIVATE "${CMAKE_SOURCE_DIR}/src/gpu")
  # The bridge passes cuda::std::span, the one span type that nvcc with libstdc++ and clang with
  # libc++ mangle alike. It must come from the toolkit of nvcc: another version may differ.
  target_compile_definitions(nimblecas_gpu PRIVATE NIMBLECAS_GPU_CUDA)
  find_path(NIMBLECAS_CUDA_STD cuda/std/span
    HINTS "${_cuda_bin}/../include/cccl" "${_cuda_bin}/../include" NO_DEFAULT_PATH REQUIRED)
  target_include_directories(nimblecas_gpu SYSTEM PRIVATE
    "${NIMBLECAS_CUDA_STD}" "${_cuda_bin}/../include")
  add_dependencies(nimblecas_gpu nimblecas_gpu_kernels)
  target_link_libraries(nimblecas_gpu
    PUBLIC nimblecas_core nimblecas_krylov nimblecas_pricing nimblecas_optstrat nimblecas_futures
           nimblecas_control nimblecas_wavelets nimblecas_qmc nimblecas_nlsolve
           nimblecas_special nimblecas_sde
           std_module "${_gpu_lib}" "${NIMBLECAS_CUDART}")

  add_executable(gpu_tests tests/gpu_tests.cpp)
  add_dependencies(gpu_tests nimblecas_gpu_kernels)
  target_link_libraries(gpu_tests
    PRIVATE nimblecas_gpu nimblecas_krylov nimblecas_logic_index nimblecas_pricing nimblecas_optstrat nimblecas_futures
            nimblecas_control nimblecas_wavelets nimblecas_qmc nimblecas_nlsolve
            nimblecas_core nimblecas_testing std_module)
  set_target_properties(gpu_tests PROPERTIES BUILD_RPATH "${_cuda_libdir}")
  add_test(NAME gpu_tests COMMAND gpu_tests)
  set_tests_properties(gpu_tests PROPERTIES SKIP_RETURN_CODE 77)

  nimblecas_add_fuzz(gpu nimblecas_krylov nimblecas_logic_index nimblecas_pricing nimblecas_optstrat
    nimblecas_futures nimblecas_control nimblecas_wavelets nimblecas_qmc nimblecas_special
    nimblecas_sde nimblecas_fft nimblecas_search nimblecas_ratpoly)
  add_dependencies(gpu_fuzz nimblecas_gpu_kernels)
  set_target_properties(gpu_fuzz PROPERTIES BUILD_RPATH "${_cuda_libdir}")
  set_tests_properties(gpu_fuzz PROPERTIES SKIP_RETURN_CODE 77)

  add_executable(gpu_deriv_bench tools/gpu_deriv_bench.cpp)
  add_dependencies(gpu_deriv_bench nimblecas_gpu_kernels)
  target_link_libraries(gpu_deriv_bench
    PRIVATE nimblecas_gpu nimblecas_pricing nimblecas_optstrat nimblecas_futures
            nimblecas_control nimblecas_wavelets nimblecas_qmc
            nimblecas_core std_module)
  set_target_properties(gpu_deriv_bench PROPERTIES BUILD_RPATH "${_cuda_libdir}")
endif()

# The bridge passes std::span, so hipcc must use the standard library of the module, libc++.
option(NIMBLECAS_ROCM "Build the ROCm/HIP GPU kernels for special/sde (requires hipcc)" OFF)
if(NIMBLECAS_ROCM AND NOT WIN32 AND NOT NIMBLECAS_CUDA)
  find_program(NIMBLECAS_HIPCC hipcc HINTS /opt/rocm/bin ENV ROCM_PATH REQUIRED)
  set(_rocm_src "${CMAKE_SOURCE_DIR}/src/gpu/gpu_rocm_kernels.hip.cpp")
  set(_rocm_obj "${CMAKE_BINARY_DIR}/gpu_rocm_kernels.o")
  add_custom_command(
    OUTPUT "${_rocm_obj}"
    COMMAND "${NIMBLECAS_HIPCC}" -O3 -std=c++23 -stdlib=libc++ -fPIC
            -I "${CMAKE_SOURCE_DIR}/src/gpu" -c "${_rocm_src}" -o "${_rocm_obj}"
    DEPENDS "${_rocm_src}" "${CMAKE_SOURCE_DIR}/src/gpu/gpu_bridge.h"
            "${CMAKE_SOURCE_DIR}/src/gpu/gpu_random.cuh"
            "${CMAKE_SOURCE_DIR}/src/gpu/gpu_special_sde_device.cuh"
    VERBATIM
    COMMENT "hipcc: building ROCm/HIP GPU kernels")
  add_custom_target(nimblecas_rocm_kernels DEPENDS "${_rocm_obj}")
  add_library(nimblecas_gpu ${NIMBLECAS_MODULE_LINK_TYPE})
  target_sources(nimblecas_gpu
    PUBLIC FILE_SET CXX_MODULES FILES src/gpu/gpu.cppm
    PRIVATE src/gpu/gpu_cuda_only.cpp)
  target_include_directories(nimblecas_gpu PRIVATE "${CMAKE_SOURCE_DIR}/src/gpu")
  add_dependencies(nimblecas_gpu nimblecas_rocm_kernels)
  target_link_libraries(nimblecas_gpu
    PUBLIC nimblecas_core nimblecas_krylov nimblecas_pricing nimblecas_optstrat nimblecas_futures
           nimblecas_control nimblecas_wavelets nimblecas_qmc nimblecas_nlsolve
           nimblecas_special nimblecas_sde std_module "${_rocm_obj}")
endif()

option(NIMBLECAS_METAL "Build the Apple Metal GPU kernels for special/sde (macOS)" OFF)
if(NIMBLECAS_METAL AND APPLE AND NOT NIMBLECAS_CUDA)
  add_library(nimblecas_gpu ${NIMBLECAS_MODULE_LINK_TYPE})
  target_sources(nimblecas_gpu
    PUBLIC FILE_SET CXX_MODULES FILES src/gpu/gpu.cppm
    PRIVATE src/gpu/gpu_metal.mm src/gpu/gpu_cuda_only.cpp)
  set_source_files_properties(src/gpu/gpu_metal.mm PROPERTIES COMPILE_OPTIONS -fobjc-arc)
  target_include_directories(nimblecas_gpu PRIVATE "${CMAKE_SOURCE_DIR}/src/gpu")
  target_compile_definitions(nimblecas_gpu PRIVATE
    NIMBLECAS_METAL_KERNEL_PATH="${CMAKE_SOURCE_DIR}/src/gpu/gpu_metal_kernels.metal")
  target_link_libraries(nimblecas_gpu
    PUBLIC nimblecas_core nimblecas_krylov nimblecas_pricing nimblecas_optstrat nimblecas_futures
           nimblecas_control nimblecas_wavelets nimblecas_qmc nimblecas_nlsolve
           nimblecas_special nimblecas_sde std_module
           "-framework Metal" "-framework Foundation")
  add_executable(gpu_metal_tests tests/gpu_metal_tests.cpp)
  target_link_libraries(gpu_metal_tests
    PRIVATE nimblecas_gpu nimblecas_sde nimblecas_special nimblecas_core nimblecas_testing
            std_module)
  add_test(NAME gpu_metal_tests COMMAND gpu_metal_tests)
  set_tests_properties(gpu_metal_tests PROPERTIES SKIP_RETURN_CODE 77)
endif()

# ---- Python bindings (nanobind, ROADMAP 10) — opt-in via -DNIMBLECAS_PYTHON=ON ----
option(NIMBLECAS_PYTHON "Build the nanobind Python bindings" OFF)
if(NIMBLECAS_PYTHON)
  find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
  find_package(nanobind CONFIG REQUIRED)

  nanobind_add_module(nimblecas_ext PROTECT_STACK src/bindings/bindings.cpp)
  target_link_libraries(nimblecas_ext
    PRIVATE nimblecas_pricing nimblecas_finance nimblecas_analytics nimblecas_currency
            nimblecas_bigdecimal nimblecas_bigrational nimblecas_bigint nimblecas_svgplot
            nimblecas_rng
            nimblecas_solve nimblecas_factor nimblecas_numeigen nimblecas_symint
            nimblecas_expand nimblecas_hyptest nimblecas_stats nimblecas_kronprod
            nimblecas_contfrac nimblecas_probdist nimblecas_qrschur nimblecas_cheigen
            nimblecas_cmatrix nimblecas_laurent nimblecas_frobenius nimblecas_dynamics
            nimblecas_algnum nimblecas_jordan nimblecas_matrix nimblecas_complex
            nimblecas_ratpoly nimblecas_diff nimblecas_simplify nimblecas_polyexpr
            nimblecas_polynomial nimblecas_symbolic nimblecas_simd nimblecas_core
            nimblecas_svd nimblecas_daenl nimblecas_splitfield nimblecas_evalnum std_module)

  # Expose the GPU submodule to Python only when the CUDA kernels are built.
  if(NIMBLECAS_CUDA AND NOT WIN32)
    add_dependencies(nimblecas_ext nimblecas_gpu_kernels)
    target_link_libraries(nimblecas_ext PRIVATE nimblecas_gpu)
    target_compile_definitions(nimblecas_ext PRIVATE NIMBLECAS_EXT_WITH_GPU)
  endif()

  add_test(NAME python_bindings
           COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_bindings.py)
  set_tests_properties(python_bindings PROPERTIES
    ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:nimblecas_ext>")
endif()

# Prolog compiler driver: Prolog source in, C++ / CUDA / Triton source out.
add_executable(prolog_compile tools/prolog_compile.cpp)
target_link_libraries(prolog_compile
  PRIVATE nimblecas_logic_compile nimblecas_logic_parser nimblecas_logic nimblecas_parallel
          nimblecas_core std_module)

add_executable(sat_compile tools/sat_compile.cpp)
target_link_libraries(sat_compile
  PRIVATE nimblecas_sat_compile nimblecas_sat nimblecas_rng nimblecas_parallel
          nimblecas_core std_module)

# The third emitter's front end, so every generator this repo ships can be driven from a shell
# and its output put through a compiler by scripts/verify-generated.sh.
add_executable(csp_compile tools/csp_compile.cpp)
target_link_libraries(csp_compile
  PRIVATE nimblecas_csp_compile nimblecas_csp nimblecas_parallel nimblecas_core std_module)

add_executable(jit_cases tools/jit_cases.cpp)
target_link_libraries(jit_cases PRIVATE nimblecas_jit nimblecas_symbolic nimblecas_core std_module)

