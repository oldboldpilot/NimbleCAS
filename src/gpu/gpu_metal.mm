// Apple Metal host bridge for nimblecas.gpu (compiled on macOS with -DNIMBLECAS_METAL=ON).
// @author Olumuyiwa Oluwasanmi
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <stdint.h>
#include <vector>
#include "gpu_bridge.h"

namespace {

id<MTLDevice> get_metal_device() {
    static id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    return dev;
}

id<MTLLibrary> get_metal_library(id<MTLDevice> dev) {
    static id<MTLLibrary> lib = nil;
    if (lib != nil) return lib;
    NSError* err = nil;
    lib = [dev newDefaultLibrary];
    if (lib == nil) {
        NSString* path = @NIMBLECAS_METAL_KERNEL_PATH;
        NSString* src = [NSString stringWithContentsOfFile:path
                                                  encoding:NSUTF8StringEncoding
                                                     error:&err];
        if (src != nil) {
            lib = [dev newLibraryWithSource:src options:nil error:&err];
        }
    }
    return lib;
}

int run_metal_special(const char* fn_name, const double* x, int n, double* out, int* out_status) {
    if (n <= 0) return 0;
    @autoreleasepool {
        id<MTLDevice> dev = get_metal_device();
        if (!dev) return -1;
        id<MTLLibrary> lib = get_metal_library(dev);
        if (!lib) return -2;
        id<MTLFunction> fn = [lib newFunctionWithName:[NSString stringWithUTF8String:fn_name]];
        if (!fn) return -3;
        NSError* err = nil;
        id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:&err];
        if (!pso) return -4;

        std::vector<float> xf(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) xf[static_cast<size_t>(i)] = static_cast<float>(x[i]);

        const NSUInteger fbytes = static_cast<NSUInteger>(n) * sizeof(float);
        const NSUInteger ibytes = static_cast<NSUInteger>(n) * sizeof(int);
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
        [enc dispatchThreads:MTLSizeMake(static_cast<NSUInteger>(n), 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg < static_cast<NSUInteger>(n) ? tg : static_cast<NSUInteger>(n), 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) return -5;

        const auto* fo = static_cast<const float*>(bo.contents);
        const auto* st = static_cast<const int*>(bs.contents);
        for (int i = 0; i < n; ++i) {
            out[i] = static_cast<double>(fo[i]);
            out_status[i] = st[i];
        }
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
    uint64_t steps;
    uint64_t seed;
};

}  // namespace

extern "C" {

int nimblecas_gpu_device_count(void) {
    return get_metal_device() != nil ? 1 : 0;
}

int nimblecas_gpu_lambert_w0_batch(const double* x, int n, double* out, int* out_status) {
    return run_metal_special("lambert_w0_kernel", x, n, out, out_status);
}
int nimblecas_gpu_dawson_batch(const double* x, int n, double* out, int* out_status) {
    return run_metal_special("dawson_kernel", x, n, out, out_status);
}
int nimblecas_gpu_erfi_batch(const double* x, int n, double* out, int* out_status) {
    return run_metal_special("erfi_kernel", x, n, out, out_status);
}
int nimblecas_gpu_dilog_batch(const double* x, int n, double* out, int* out_status) {
    return run_metal_special("dilog_kernel", x, n, out, out_status);
}

int nimblecas_gpu_sde_terminal_batch(int model, int scheme, double x0, double p1, double p2,
                                     double p3, double T, uint64_t steps, uint64_t paths,
                                     uint64_t seed, double* out_terminals) {
    if (paths == 0) return 0;
    @autoreleasepool {
        id<MTLDevice> dev = get_metal_device();
        if (!dev) return -1;
        id<MTLLibrary> lib = get_metal_library(dev);
        if (!lib) return -2;
        id<MTLFunction> fn = [lib newFunctionWithName:@"sde_terminal_kernel"];
        if (!fn) return -3;
        NSError* err = nil;
        id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:&err];
        if (!pso) return -4;

        MetalSdeParams params{
            model, scheme, static_cast<float>(x0), static_cast<float>(p1),
            static_cast<float>(p2), static_cast<float>(p3), static_cast<float>(T), steps, seed};
        id<MTLBuffer> bp = [dev newBufferWithBytes:&params
                                            length:sizeof(params)
                                           options:MTLResourceStorageModeShared];
        id<MTLBuffer> bo = [dev newBufferWithLength:static_cast<NSUInteger>(paths) * sizeof(float)
                                           options:MTLResourceStorageModeShared];
        id<MTLCommandQueue> q = [dev newCommandQueue];
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pso];
        [enc setBuffer:bp offset:0 atIndex:0];
        [enc setBuffer:bo offset:0 atIndex:1];
        const NSUInteger tg = pso.maxTotalThreadsPerThreadgroup;
        [enc dispatchThreads:MTLSizeMake(static_cast<NSUInteger>(paths), 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg < static_cast<NSUInteger>(paths) ? tg : static_cast<NSUInteger>(paths), 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) return -5;

        const auto* fo = static_cast<const float*>(bo.contents);
        for (uint64_t i = 0; i < paths; ++i) {
            out_terminals[i] = static_cast<double>(fo[i]);
        }
        return 0;
    }
}

}  // extern "C"
