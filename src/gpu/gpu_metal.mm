// Apple Metal host bridge for nimblecas.gpu (compiled on macOS with -DNIMBLECAS_METAL=ON).
// @author Olumuyiwa Oluwasanmi
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <cstdint>
#include <span>
#include <vector>

#include "gpu_bridge.h"

namespace {

using namespace nimblecas::gpu_bridge;

auto get_metal_device() -> id<MTLDevice> {
    static id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    return dev;
}

auto get_metal_library(id<MTLDevice> dev) -> id<MTLLibrary> {
    static id<MTLLibrary> lib = nil;
    if (lib != nil) return lib;
    lib = [dev newDefaultLibrary];
    if (lib == nil) {
        const auto src = [NSString stringWithContentsOfFile:@NIMBLECAS_METAL_KERNEL_PATH
                                                   encoding:NSUTF8StringEncoding
                                                      error:nil];
        if (src != nil) {
            lib = [dev newLibraryWithSource:src options:nil error:nil];
        }
    }
    return lib;
}

// The n elements of a buffer in shared memory. MTLBuffer.contents is untyped.
template <typename T>
auto contents_of(id<MTLBuffer> buffer, std::size_t n) -> std::span<const T> {
    return {static_cast<const T*>(buffer.contents), n};
}

// `name` is the NSString of a kernel in gpu_metal_kernels.metal.
auto run_metal_special(auto name, HostView<const double> x, HostView<double> values,
                       HostView<int> status) -> int {
    if (x.empty()) return 0;
    @autoreleasepool {
        id<MTLDevice> dev = get_metal_device();
        if (!dev) return -1;
        id<MTLLibrary> lib = get_metal_library(dev);
        if (!lib) return -2;
        id<MTLFunction> fn = [lib newFunctionWithName:name];
        if (!fn) return -3;
        id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:nil];
        if (!pso) return -4;

        const NSUInteger n = x.size();
        const std::vector<float> xf(x.begin(), x.end());

        const NSUInteger fbytes = n * sizeof(float);
        const NSUInteger ibytes = n * sizeof(int);
        id<MTLBuffer> bx = [dev newBufferWithBytes:xf.data()
                                            length:fbytes
                                           options:MTLResourceStorageModeShared];
        id<MTLBuffer> bo = [dev newBufferWithLength:fbytes options:MTLResourceStorageModeShared];
        id<MTLBuffer> bs = [dev newBufferWithLength:ibytes options:MTLResourceStorageModeShared];

        id<MTLCommandQueue> q = [dev newCommandQueue];
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pso];
        [enc setBuffer:bx offset:0 atIndex:0];
        [enc setBuffer:bo offset:0 atIndex:1];
        [enc setBuffer:bs offset:0 atIndex:2];
        const NSUInteger tg = pso.maxTotalThreadsPerThreadgroup;
        [enc dispatchThreads:MTLSizeMake(n, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg < n ? tg : n, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) return -5;

        std::ranges::copy(contents_of<float>(bo, n), values.begin());
        std::ranges::copy(contents_of<int>(bs, n), status.begin());
        return 0;
    }
}

struct MetalSdeParams {
    int model;
    int scheme;
    float x0;
    float p1;
    float p2;
    float p3;
    float T;
    std::uint64_t steps;
    std::uint64_t seed;
};

}  // namespace

namespace nimblecas::gpu_bridge {

auto device_count() -> int {
    return get_metal_device() != nil ? 1 : 0;
}

auto lambert_w0_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return run_metal_special(@"lambert_w0_kernel", x, values, status);
}
auto dawson_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return run_metal_special(@"dawson_kernel", x, values, status);
}
auto erfi_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return run_metal_special(@"erfi_kernel", x, values, status);
}
auto dilog_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return run_metal_special(@"dilog_kernel", x, values, status);
}

auto sde_terminal_batch(const SdeProblem& problem, HostView<double> terminals) -> int {
    if (terminals.empty()) return 0;
    @autoreleasepool {
        id<MTLDevice> dev = get_metal_device();
        if (!dev) return -1;
        id<MTLLibrary> lib = get_metal_library(dev);
        if (!lib) return -2;
        id<MTLFunction> fn = [lib newFunctionWithName:@"sde_terminal_kernel"];
        if (!fn) return -3;
        id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:nil];
        if (!pso) return -4;

        const NSUInteger paths = terminals.size();
        const MetalSdeParams params{
            problem.model, problem.scheme, static_cast<float>(problem.x0),
            static_cast<float>(problem.p1), static_cast<float>(problem.p2),
            static_cast<float>(problem.p3), static_cast<float>(problem.T), problem.steps,
            problem.seed};
        id<MTLBuffer> bp = [dev newBufferWithBytes:&params
                                            length:sizeof(params)
                                           options:MTLResourceStorageModeShared];
        id<MTLBuffer> bo = [dev newBufferWithLength:paths * sizeof(float)
                                           options:MTLResourceStorageModeShared];
        id<MTLCommandQueue> q = [dev newCommandQueue];
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pso];
        [enc setBuffer:bp offset:0 atIndex:0];
        [enc setBuffer:bo offset:0 atIndex:1];
        const NSUInteger tg = pso.maxTotalThreadsPerThreadgroup;
        [enc dispatchThreads:MTLSizeMake(paths, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg < paths ? tg : paths, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) return -5;

        std::ranges::copy(contents_of<float>(bo, paths), terminals.begin());
        return 0;
    }
}

}  // namespace nimblecas::gpu_bridge
