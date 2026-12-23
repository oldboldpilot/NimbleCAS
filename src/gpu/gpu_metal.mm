// Apple Metal host bridge for nimblecas.gpu (compiled on macOS with -DNIMBLECAS_METAL=ON).
// @author Olumuyiwa Oluwasanmi
//
// Compiled with automatic reference counting, which owns every Objective-C object here.
//
// The kernels see arrays as buffer textures: such a texture knows its length, and Metal drops a
// write past its end.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <ranges>
#include <span>
#include <string>
#include <vector>

#include "gpu_bridge.h"

namespace {

using namespace nimblecas::gpu_bridge;

// The longest buffer texture that every GPU with this feature takes. Longer work is divided.
constexpr std::size_t kMostTexels = std::size_t{1} << 26U;

auto get_metal_device() -> id<MTLDevice> {
    static const id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    return dev;
}

auto get_metal_library(id<MTLDevice> dev) -> id<MTLLibrary> {
    static id<MTLLibrary> lib = nil;
    if (lib != nil) return lib;
    lib = [dev newDefaultLibrary];
    if (lib == nil) {
        const id src = [NSString stringWithContentsOfFile:@NIMBLECAS_METAL_KERNEL_PATH
                                                 encoding:NSUTF8StringEncoding
                                                    error:nil];
        if (src != nil) {
            lib = [dev newLibraryWithSource:src options:nil error:nil];
        }
    }
    return lib;
}

// A float or an int for each thread, in memory that the CPU and the GPU share.
template <typename T>
class Column {
public:
    // Without a texture when Metal refuses the size.
    Column(id<MTLDevice> dev, std::size_t n, MTLTextureUsage usage) : Column(dev, std::vector<T>(n), usage) {}
    Column(id<MTLDevice> dev, std::vector<T> values, MTLTextureUsage usage) : size_(values.size()) {
        constexpr MTLPixelFormat format = std::same_as<T, float> ? MTLPixelFormatR32Float : MTLPixelFormatR32Sint;
        // The one row of the texture has to end on a boundary that the device chooses.
        const std::size_t step = [dev minimumTextureBufferAlignmentForPixelFormat:format];
        const std::size_t bytes = (size_ * sizeof(T) + step - 1) / step * step;
        values.resize(bytes / sizeof(T));
        buffer_ = [dev newBufferWithBytes:values.data() length:bytes options:MTLResourceStorageModeShared];
        const id shape = [MTLTextureDescriptor textureBufferDescriptorWithPixelFormat:format
                                                                                width:size_
                                                                      resourceOptions:MTLResourceStorageModeShared
                                                                                usage:usage];
        texture_ = [buffer_ newTextureWithDescriptor:shape offset:0 bytesPerRow:bytes];
    }

    [[nodiscard]] auto texture() const -> id<MTLTexture> { return texture_; }
    [[nodiscard]] auto values() const -> std::vector<T> {
        std::vector<T> out(size_);
        const std::size_t bytes = size_ * sizeof(T);
        [[NSData dataWithBytesNoCopy:buffer_.contents length:bytes freeWhenDone:NO] getBytes:out.data()
                                                                                      length:bytes];
        return out;
    }

private:
    std::size_t size_;
    id<MTLBuffer> buffer_ = nil;
    id<MTLTexture> texture_ = nil;
};

// Runs the kernel with `threads` threads after `bind` has set its arguments. 0, or a negative code.
auto run_kernel(const std::string& name, std::size_t threads,
                const std::function<bool(id<MTLComputeCommandEncoder>)>& bind) -> int {
    const id<MTLDevice> dev = get_metal_device();
    if (!dev) return -1;
    const id<MTLLibrary> lib = get_metal_library(dev);
    if (!lib) return -2;
    const id<MTLFunction> fn = [lib newFunctionWithName:@(name.c_str())];
    if (!fn) return -3;
    const id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:nil];
    if (!pso) return -4;
    const id<MTLCommandBuffer> cb = [[dev newCommandQueue] commandBuffer];
    const id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:pso];
    const bool bound = bind(enc);
    if (bound) {
        const std::size_t group = std::min<std::size_t>(pso.maxTotalThreadsPerThreadgroup, threads);
        [enc dispatchThreads:MTLSizeMake(threads, 1, 1) threadsPerThreadgroup:MTLSizeMake(group, 1, 1)];
    }
    [enc endEncoding];
    if (!bound) return -6;
    [cb commit];
    [cb waitUntilCompleted];
    return cb.status == MTLCommandBufferStatusCompleted ? 0 : -5;
}

// `name` is a kernel of gpu_metal_kernels.metal that takes a value and gives a value and a status.
auto run_metal_special(const std::string& name, HostView<const double> x, HostView<double> values,
                       HostView<int> status) -> int {
    const id<MTLDevice> dev = get_metal_device();
    if (!dev) return -1;
    for (std::size_t done = 0; done < x.size(); done += kMostTexels) {
        @autoreleasepool {
            const std::size_t n = std::min(kMostTexels, x.size() - done);
            const auto part = x.subspan(done, n);
            const Column<float> in(dev, std::vector<float>(part.begin(), part.end()), MTLTextureUsageShaderRead);
            const Column<float> out(dev, n, MTLTextureUsageShaderWrite);
            const Column<int> codes(dev, n, MTLTextureUsageShaderWrite);
            const int code = run_kernel(name, n, [&](id<MTLComputeCommandEncoder> enc) {
                [enc setTexture:in.texture() atIndex:0];
                [enc setTexture:out.texture() atIndex:1];
                [enc setTexture:codes.texture() atIndex:2];
                return in.texture() != nil && out.texture() != nil && codes.texture() != nil;
            });
            if (code != 0) return code;
            std::ranges::copy(out.values(), values.subspan(done, n).begin());
            std::ranges::copy(codes.values(), status.subspan(done, n).begin());
        }
    }
    return 0;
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
    std::uint64_t first;  // the number of the first path
};

}  // namespace

namespace nimblecas::gpu_bridge {

auto device_count() -> int {
    return get_metal_device() != nil ? 1 : 0;
}

auto lambert_w0_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return run_metal_special("lambert_w0_kernel", x, values, status);
}
auto dawson_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return run_metal_special("dawson_kernel", x, values, status);
}
auto erfi_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return run_metal_special("erfi_kernel", x, values, status);
}
auto dilog_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return run_metal_special("dilog_kernel", x, values, status);
}

auto sde_terminal_batch(const SdeProblem& problem, HostView<double> terminals) -> int {
    const id<MTLDevice> dev = get_metal_device();
    if (!dev) return -1;
    for (std::size_t done = 0; done < terminals.size(); done += kMostTexels) {
        @autoreleasepool {
            const std::size_t paths = std::min(kMostTexels, terminals.size() - done);
            const std::array params{MetalSdeParams{
                problem.model, problem.scheme, static_cast<float>(problem.x0),
                static_cast<float>(problem.p1), static_cast<float>(problem.p2),
                static_cast<float>(problem.p3), static_cast<float>(problem.T), problem.steps,
                problem.seed, done}};
            const Column<float> out(dev, paths, MTLTextureUsageShaderWrite);
            const int code = run_kernel("sde_terminal_kernel", paths, [&](id<MTLComputeCommandEncoder> enc) {
                [enc setBytes:params.data() length:sizeof(params) atIndex:0];
                [enc setTexture:out.texture() atIndex:0];
                return out.texture() != nil;
            });
            if (code != 0) return code;
            std::ranges::copy(out.values(), terminals.subspan(done, paths).begin());
        }
    }
    return 0;
}

}  // namespace nimblecas::gpu_bridge
