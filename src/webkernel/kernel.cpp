// NimbleCAS freestanding WebAssembly compute kernel.
// @author Olumuyiwa Oluwasanmi
//
// Compiled with clang's own wasm32 target, without Emscripten, libc or libc++:
//   scripts/build_wasm.sh   ->   web/kernel.wasm
//
// The browser front-end loads it to sample polynomials in the page. The whole CAS is a separate
// build (scripts/build-wasm-slice.sh).
//
// Exports, as JavaScript sees them:
//   coeff_capacity() -> i32              the number of slots in the coefficient buffer
//   coeff_buffer() -> i32                the offset of that buffer in the exported memory
//   poly_eval_buffer(n: i32, x: f64) -> f64
//                                        c[0] + c[1] x + ... + c[n-1] x^(n-1)
//
// JavaScript writes the coefficients through a Float64Array on "memory" at coeff_buffer().

namespace {

constexpr int capacity = 256;

// Low index, low degree. Zero until JavaScript writes to it.
double coefficients[capacity];

}  // namespace

[[clang::export_name("coeff_capacity")]] auto coeff_capacity() -> int { return capacity; }

[[clang::export_name("coeff_buffer")]] auto coeff_buffer() -> double (&)[capacity] {
    return coefficients;
}

// Horner. n is held to the capacity, so no caller can read outside the buffer.
[[clang::export_name("poly_eval_buffer")]] auto poly_eval_buffer(int n, double x) -> double {
    double value = 0.0;
    for (int i = (n < capacity ? n : capacity) - 1; i >= 0; --i) {
        value = value * x + coefficients[i];
    }
    return value;
}
