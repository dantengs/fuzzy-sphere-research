#pragma once
#include "cuda_common.cuh"
namespace dqcuda {
__device__ inline int band_offset(int n, int channels, int diff) {
    return diff == 0 ? 0 : channels * (n + 2 * ((diff - 1) * n - (diff - 1) * diff / 2));
}
__global__ void band_assemble_kernel(dq_cuda_tables tab, int batch, const double *fields, Z *out,
                                     DeviceError *err, int slice) {
    int n = tab.n, d = 2 * n;
    size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= size_t(batch) * d * d)
        return;
    int b = int(idx / (d * d)), i = int(idx % (d * d)), row = i % d, col = i / d, ro = row / 2,
        co = col / 2, diff = abs(ro - co), orb = min(ro, co), parts = diff ? 2 : 1,
        lanes = parts * tab.channels;
    int offset = band_offset(n, tab.channels, diff);
    const double *f = fields + size_t(b) * n * n * tab.channels;
    const Z *pg = static_cast<const Z *>(tab.pauli);
    Z val = z(0);
    double norm = diff ? 0.7071067811865475244 : 1.;
    for (int ch = 0; ch < tab.channels; ++ch) {
        double re = 0, im = 0;
        for (int k = 0; k < n - diff; ++k) {
            double band = tab.bands[size_t(diff) * n * n + k * n + orb];
            re += band * f[offset + k * lanes + ch];
            if (diff)
                im += band * f[offset + k * lanes + tab.channels + ch];
        }
        if (ro < co)
            im = -im;
        val = add(val, mul(z(norm * re, norm * im), pg[4 * ch + 2 * (row % 2) + col % 2]));
    }
    out[idx] = val;
    if (!finite_z(val))
        error(err, 220, b, slice, i);
}

// One CTA per chain and orbital displacement. Project the real/imaginary
// coefficients once, then reuse them for all four spin entries and both
// orientations. This removes up to eight repeated length-(n-diff) dot products.
__global__ void band_assemble_projected_kernel(dq_cuda_tables tab, const double *fields,
                                              Z *out, DeviceError *err, int slice) {
    if (block_failed(err)) return;
    extern __shared__ Z shared[];
    int chain = blockIdx.x, diff = blockIdx.y, n = tab.n, d = 2 * n;
    int width = n - diff, channels = tab.channels;
    int lanes = (diff ? 2 : 1) * channels;
    double *local_fields = reinterpret_cast<double *>(shared);
    Z *projected = shared + size_t(n) * channels;
    const double *source = fields + size_t(chain) * n * n * channels +
                           band_offset(n, channels, diff);
    for (int i = threadIdx.x; i < width * lanes; i += blockDim.x)
        local_fields[i] = source[i];
    __syncthreads();
    double normalization = diff ? 0.7071067811865475244 : 1.;
    for (int i = threadIdx.x; i < width * channels; i += blockDim.x) {
        int orbital = i / channels, channel = i % channels;
        double real = 0., imag = 0.;
        for (int k = 0; k < width; ++k) {
            double coefficient = tab.bands[size_t(diff) * n * n + k * n + orbital];
            real += coefficient * local_fields[k * lanes + channel];
            if (diff)
                imag += coefficient * local_fields[k * lanes + channels + channel];
        }
        projected[i] = z(normalization * real, normalization * imag);
    }
    __syncthreads();
    const Z *pauli = static_cast<const Z *>(tab.pauli);
    Z *matrix = out + size_t(chain) * d * d;
    for (int i = threadIdx.x; i < 4 * width; i += blockDim.x) {
        int orbital = i / 4, spin_row = (i % 4) / 2, spin_col = i % 2;
        Z lower = z(0), upper = z(0);
        for (int channel = 0; channel < channels; ++channel) {
            Z coefficient = projected[orbital * channels + channel];
            Z generator = pauli[4 * channel + 2 * spin_row + spin_col];
            lower = add(lower, mul(coefficient, generator));
            if (diff) upper = add(upper, mul(conjz(coefficient), generator));
        }
        int row = 2 * (orbital + diff) + spin_row, col = 2 * orbital + spin_col;
        matrix[row + col * d] = lower;
        if (!finite_z(lower)) error(err, 220, chain, slice, row + col * d);
        if (diff) {
            row = 2 * orbital + spin_row;
            col = 2 * (orbital + diff) + spin_col;
            matrix[row + col * d] = upper;
            if (!finite_z(upper)) error(err, 220, chain, slice, row + col * d);
        }
    }
}
inline void band_assemble(Context &c, dq_cuda_tables tab, int batch, const double *fields, Z *out,
                          int slice = -1) {
    size_t shared_bytes = 2 * size_t(tab.n) * tab.channels * sizeof(Z);
    if (shared_fits(c, band_assemble_projected_kernel, shared_bytes)) {
        band_assemble_projected_kernel<<<dim3(batch, tab.n), 128, shared_bytes, c.stream>>>(
            tab, fields, out, c.err, slice);
        launch_check();
        return;
    }
    size_t count = size_t(batch) * 4 * tab.n * tab.n;
    band_assemble_kernel<<<int((count + 255) / 256), 256, 0, c.stream>>>(tab, batch, fields, out,
                                                                         c.err, slice);
    launch_check();
}
__global__ void band_traces_kernel(dq_cuda_tables tab, int batch, const Z *kernels, Z *out,
                                   DeviceError *err, int slice) {
    int n = tab.n, d = 2 * n, nf = n * n * tab.channels;
    size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= size_t(batch) * nf)
        return;
    int b = int(idx / nf), f = int(idx % nf), diff = 0, offset = 0;
    while (diff < n) {
        int len = (n - diff) * (diff ? 2 : 1) * tab.channels;
        if (f < offset + len)
            break;
        offset += len;
        ++diff;
    }
    int lanes = (diff ? 2 : 1) * tab.channels, k = (f - offset) / lanes,
        ch = (f - offset) % tab.channels, part = ((f - offset) % lanes) / tab.channels;
    const Z *kernel = kernels + size_t(b) * d * d;
    const Z *pg = static_cast<const Z *>(tab.pauli);
    Z result = z(0);
    double norm = diff ? 0.7071067811865475244 : 1.;
    for (int orb = 0; orb < n - diff; ++orb) {
        Z fwd = z(0), bwd = z(0);
        for (int vr = 0; vr < 2; ++vr)
            for (int vc = 0; vc < 2; ++vc) {
                Z g = pg[4 * ch + 2 * vr + vc];
                fwd = add(fwd, mul(g, kernel[2 * orb + vc + (2 * (orb + diff) + vr) * d]));
                if (diff)
                    bwd = add(bwd, mul(g, kernel[2 * (orb + diff) + vc + (2 * orb + vr) * d]));
            }
        Z paired = part ? mul(z(0, norm), sub(fwd, bwd)) : scale(add(fwd, bwd), norm);
        result = add(result, scale(paired, tab.bands[size_t(diff) * n * n + k * n + orb]));
    }
    out[idx] = result;
    if (!finite_z(result))
        error(err, 221, b, slice, f);
}
inline void band_traces(Context &c, dq_cuda_tables tab, int batch, const Z *kernels, Z *out,
                        int slice = -1) {
    size_t count = size_t(batch) * tab.n * tab.n * tab.channels;
    band_traces_kernel<<<int((count + 255) / 256), 256, 0, c.stream>>>(tab, batch, kernels, out,
                                                                       c.err, slice);
    launch_check();
}
} // namespace dqcuda
