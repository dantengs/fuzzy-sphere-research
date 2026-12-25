'''Blocked transport: independent host algebra and optional sm_80 integration tests.'''
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np


HERE = Path(__file__).resolve().parent
EPS = np.finfo(float).eps
SCALES = np.array([1., 2.**90, 2.**-90])


def noise(rng, shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def reflector(column):
    peak = max(abs(column.real).max(), abs(column.imag).max())
    scaled = column.real/peak + 1j*(column.imag/peak)
    length = np.linalg.norm(scaled)
    head = column[0]
    head_peak = max(abs(head.real), abs(head.imag))
    unit = complex(head.real/head_peak, head.imag/head_peak) if head_peak else 1.
    unit /= abs(unit)
    leading = np.sqrt(.5*(1.+abs(scaled[0])/length))
    vector = scaled*(.5/(length*leading))
    vector[0] = unit*leading
    return vector, -unit*(peak*length)


def blocked_qr(source, block):
    rows, size = source.shape
    panel = source.copy()
    vectors = np.zeros_like(source)
    factor = np.zeros((size, size), complex)
    for first in range(0, size, block):
        end = min(first+block, size)
        current, previous = slice(first, end), slice(0, first)
        for col in range(first, end):
            segment, pivot = reflector(panel[col:, col])
            vectors[col:, col] = segment
            rest = panel[col:, col+1:end]
            rest -= 2.*np.outer(segment, segment.conj() @ rest)
            panel[col:, col] = 0.
            panel[col, col] = pivot
            earlier = slice(first, col)
            factor[earlier, col] = -2.*(factor[earlier, earlier] @
                                        (vectors[col:, earlier].conj().T @ segment))
            factor[col, col] = 2.
        basis = vectors[:, current]
        diagonal = factor[current, current]
        trail = panel[:, end:]
        trail -= basis @ (diagonal.conj().T @ (basis.conj().T @ trail))
        cross = vectors[:, previous].conj().T @ basis
        for col in reversed(range(end-first)):
            cross[:, col] = -(cross[:, :col+1] @ diagonal[:col+1, col])
        factor[previous, current] = factor[previous, previous] @ cross
    full = np.eye(rows) - (vectors @ factor) @ vectors.conj().T
    upper = panel[:size].copy()
    pivots = upper.diagonal().copy()
    phase = pivots/abs(pivots)
    full[:, :size] *= phase
    upper *= phase.conj()[:, None]
    np.fill_diagonal(upper, abs(pivots))
    return full, upper


def recursive_inverse(upper):
    size = len(upper)
    result = np.zeros_like(upper)
    span = 8
    for col in range(size):
        for row in range(col, col-col%span-1, -1):
            inner = slice(row+1, col+1)
            result[row, col] = ((row == col) - upper[row, inner] @ result[inner, col])/upper[row, row]
    while span < size:
        for first in range(0, size-span, 2*span):
            left = slice(first, first+span)
            right = slice(first+span, min(first+2*span, size))
            result[left, right] = -result[left, left] @ (upper[left, right] @ result[right, right])
        span *= 2
    return result


def check_qr(case, source, full, upper):
    size = source.shape[-1]
    case.assertLessEqual(np.linalg.norm(full.conj().T @ full-np.eye(2*size)), 64*size**2*EPS)
    case.assertLessEqual(np.linalg.norm(full[:, :size] @ upper-source), 8*size*EPS*np.linalg.norm(source))
    case.assertEqual(np.count_nonzero(np.tril(upper, -1)), 0)
    case.assertTrue(np.all(upper.diagonal().imag == 0.))
    case.assertTrue(np.all(upper.diagonal().real > 0.))


def check_inverse(case, upper, actual):
    size = len(upper)
    reference = np.linalg.solve(upper, np.eye(size))
    case.assertEqual(np.count_nonzero(np.tril(actual, -1)), 0)
    case.assertLessEqual(np.linalg.norm(actual-reference), 8*size*EPS*np.linalg.norm(reference))
    case.assertLessEqual(np.linalg.norm(upper @ actual-np.eye(size)), 8*size*EPS*np.sqrt(size))


class Host(unittest.TestCase):
    def test_shared_scratch_odd_panels(self):
        for block in (8, 16):
            for size in range(12, 129):
                rest = max(0, size-block)
                capacity = block*max(1, rest, 2*min(16, rest))
                for first in range(0, size, block):
                    width = min(block, size-first)
                    needed = max(width, first*width, 2*width*min(16, size-first-width))
                    self.assertLessEqual(needed, capacity, (block, size, first))
        for size, qr_bytes, inverse_bytes in ((12,8960,2880), (13,10416,3376),
                                                (14,11968,3920), (15,13616,4496)):
            self.assertEqual(16*(3*size**2+64+16*(size-8)), qr_bytes)
            square = size**2
            self.assertEqual(16*(square+square//4), inverse_bytes)
            self.assertLessEqual(8*(size-8), square//4)
            self.assertLessEqual(16*2*size*8, 32768)

    def test_layer_error_enclosure(self):
        rng = np.random.default_rng(117)
        up = lambda value: np.nextafter(value, np.inf)
        for size in (3, 11, 12, 15):
            full = np.linalg.qr(noise(rng, (2*size, 2*size)))[0]
            other = np.linalg.qr(noise(rng, full.shape))[0]
            frame = up(1.+2.*64.*size**2*EPS)
            old = full*(1.+8.*size**2*EPS)
            new = other*(1.-8.*size**2*EPS)
            physical = new @ (np.eye(2*size)+.02*noise(rng, full.shape)) @ np.linalg.inv(old)
            perturbation = 1e-3*noise(rng, full.shape)
            ep = up(np.linalg.norm(perturbation)*(1.+32*size*EPS))
            occupied = up(frame*ep)
            projected = up(frame*occupied)
            self.assertLessEqual(np.linalg.norm(perturbation @ old[:, :size]), occupied)
            exact = np.linalg.solve(new, (physical+perturbation) @ old)
            nominal = np.linalg.solve(new, physical @ old)
            for start in (0, size):
                self.assertLessEqual(np.linalg.norm((exact-nominal)[start:start+size, size:]), projected)
            dnom, dtrue = nominal[size:, size:], exact[size:, size:]
            history = noise(rng, (size,size))
            history = history @ history.conj().T
            def padding(norm, delta):
                return up(np.linalg.norm(history)*up(delta*up(up(2.*norm)+delta)))
            self.assertLessEqual(np.linalg.norm(dtrue @ history @ dtrue.conj().T -
                                                dnom @ history @ dnom.conj().T),
                                 padding(up(np.linalg.norm(dnom)), projected))
            approx = np.linalg.inv(nominal[:size,:size])+.0001*noise(rng,(size,size))
            invnorm = up(np.linalg.norm(approx, 2))
            rho = up(np.linalg.norm(np.eye(size)-nominal[:size,:size] @ approx)+up(projected*invnorm))
            self.assertLess(rho, 1.)
            delta = up(up(invnorm*rho)/np.nextafter(1.-rho, -np.inf))
            target = np.linalg.inv(exact[:size,:size])
            self.assertLessEqual(np.linalg.norm(target-approx, 2), delta)
            self.assertLessEqual(np.linalg.norm(target.conj().T @ history @ target -
                                                approx.conj().T @ history @ approx),
                                 padding(invnorm, delta))

    def test_wy_cross_block_order_and_sign(self):
        rng = np.random.default_rng(2391)
        rows = 39
        identity = np.eye(rows, dtype=complex)
        def leaf(width):
            vectors = noise(rng, (rows, width))
            vectors /= np.linalg.norm(vectors, axis=0)
            factor = np.zeros((width, width), complex)
            product = identity.copy()
            for col in range(width):
                vector = vectors[:, col]
                factor[:col, col] = -2.*factor[:col, :col] @ (vectors[:, :col].conj().T @ vector)
                factor[col, col] = 2.
                product -= 2.*np.outer(product @ vector, vector.conj())
            return vectors, factor, product
        left, prior, qleft = leaf(17)
        right, block, qright = leaf(7)
        gram = left.conj().T @ right
        cross = prior @ (-(gram @ block))
        np.testing.assert_allclose(cross, -((prior @ gram) @ block), rtol=0., atol=16*EPS)
        factor = np.block([[prior, cross], [np.zeros((7, 17)), block]])
        vectors = np.column_stack((left, right))
        actual = identity-vectors @ factor @ vectors.conj().T
        self.assertLessEqual(np.linalg.norm(actual-qleft @ qright), 64*EPS*np.sqrt(rows))

    def test_reflector_extreme_exponents(self):
        base = np.array([3+4j, 1-2j, -3j, 4], dtype=complex)
        for head in (3+4j, 0., complex(2.**-60, -2.**-60)):
            base[0] = head
            for scale in (2.**-950, 1., 2.**950):
                vector, pivot = reflector(base*scale)
                self.assertAlmostEqual(np.vdot(vector, vector).real, 1., delta=4*EPS)
                projected = base-2.*vector*np.vdot(vector, base)
                projected[0] -= pivot/scale
                self.assertLess(np.linalg.norm(projected), 8*EPS*np.linalg.norm(base))

    def test_wy_composition(self):
        rng = np.random.default_rng(2318)
        for size in (12, 13, 14, 15, 16, 17, 31, 48, 65, 96, 128):
            source = noise(rng, (2*size, size))
            for block in (8, 16):
                for scale in SCALES:
                    with self.subTest(size=size, block=block, scale=scale):
                        matrix = source*scale
                        check_qr(self, matrix, *blocked_qr(matrix, block))

    def test_doubling(self):
        rng = np.random.default_rng(3517)
        for size in (8, 9, 12, 13, 14, 15, 16, 17, 48, 63, 96, 128):
            upper = np.eye(size)+np.triu(noise(rng, (size, size)))*(.18/np.sqrt(size))
            for scale in SCALES:
                check_inverse(self, upper*scale, recursive_inverse(upper*scale))

    def test_crossover_and_line_endings(self):
        for path in (HERE/'cuda_common.cuh', HERE/'transport_kernel.cuh', Path(__file__)):
            self.assertNotIn(b'\r', path.read_bytes(), path.name)
        macros = (HERE/'cuda_common.cuh').read_text(encoding='utf8')
        for name, legacy, default in [('FRAME', 16, 11), ('EXPM', 32, 23)]:
            key = f'DQCUDA_FUSED_{name}_MAX'
            self.assertIn(f'#ifndef {key}\n#ifdef DQCUDA_FUSED_N16\n#define {key} {legacy}\n'
                          f'#else\n#define {key} {default}\n#endif\n#endif', macros)


@unittest.skipUnless((HERE/'libdqcp_cuda.so').is_file(), 'no built CUDA engine')
class GPU(unittest.TestCase):
    def test_complete_wy_qr(self):
        from cuda_gpu import CudaEngine
        engine = CudaEngine(1, 0., .05)
        rng = np.random.default_rng(4927)
        for size in (*range(12, 65), 96, 128):
            batch = noise(rng, (3, 2*size, size))*SCALES[:, None, None]
            full, upper = engine.complete_qr(batch)
            for idx, scale in enumerate(SCALES):
                with self.subTest(size=size, scale=scale):
                    check_qr(self, batch[idx], full[idx], upper[idx])

    def test_transport_certificates(self):
        from cuda_gpu import CudaEngine
        rng = np.random.default_rng(1793)
        for size in (16, 17, 48):
            engine = CudaEngine(size, 1., .02)
            trial = np.linalg.qr(noise(rng, (2*size, size)))[0]
            boost = np.array([[np.cosh(.04), np.sinh(.04)], [np.sinh(.04), np.cosh(.04)]])
            layer = np.kron(np.eye(size), boost)
            stats, frame = engine.transport(np.stack([layer]*4), trial)
            self.assertTrue(np.isfinite(stats).all())
            self.assertTrue(np.all((stats[:, 0]>0) & (stats[:, 0]<1e-5)))
            expected, upper = np.linalg.qr(np.linalg.matrix_power(layer, 4) @ trial)
            expected *= upper.diagonal()/abs(upper.diagonal())
            np.testing.assert_allclose(frame, expected, atol=1e-12, rtol=0.)
            self.assertAlmostEqual(stats[-1, 1], np.log(abs(upper.diagonal())).sum(), delta=1e-12)
            with self.assertRaises(FloatingPointError):
                engine.transport((1.01*layer)[None], trial)

@unittest.skipUnless((HERE/'libdqcp_cuda.so').is_file(), 'no built CUDA engine')
class KernelShim(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        shim = r'''
#include "transport_kernel.cuh"
using namespace dqcuda;
extern "C" int advance_test(int n,const Z* layer,const Z* trial,const double* ep,
                            double* stats,DeviceError* status) {
    try {
        Context ctx;
        size_t square=size_t(n)*n, bytes=transport_workspace_bytes(n,1);
        Allocation storage(bytes), scratch(bytes), numbers(9*sizeof(double));
        TransportWorkspace data(storage.p,n,1);
        double* sc=static_cast<double*>(numbers.p);
        TransportState state{data.occ,data.bv,data.pn,data.sn,sc,data.full};
        copy(ctx,data.gram,layer,4*square,cudaMemcpyHostToDevice);
        copy(ctx,data.qa,trial,2*square,cudaMemcpyHostToDevice);
        if (ep) copy(ctx,sc+8,ep,1,cudaMemcpyHostToDevice);
        transport_init(ctx,n,1,data.qa,state,scratch.p);
        transport_advance(ctx,n,1,data.gram,state,nullptr,scratch.p,0);
        transport_advance(ctx,n,1,data.gram,state,nullptr,scratch.p,1,ep ? sc+8 : nullptr);
        copy(ctx,status,ctx.err,1,cudaMemcpyDeviceToHost);
        copy(ctx,stats,sc,8,cudaMemcpyDeviceToHost);
        cuda_check(cudaStreamSynchronize(ctx.stream));
    } catch (const std::exception&) { return -1; }
    return 0;
}
extern "C" int qr_resources(int n,int* total,int* resident) {
    size_t bytes=wy_bytes<true>(n);
    cudaFuncAttributes attr{};
    auto status=cudaFuncGetAttributes(&attr,wy_factor_kernel<true>);
    if (status!=cudaSuccess) return int(status);
    *total=int(bytes+attr.sharedSizeBytes);
    status=cudaFuncSetAttribute(wy_factor_kernel<true>,cudaFuncAttributeMaxDynamicSharedMemorySize,int(bytes));
    if (status!=cudaSuccess) return int(status);
    return int(cudaOccupancyMaxActiveBlocksPerMultiprocessor(resident,wy_factor_kernel<true>,n<=20?64:128,bytes));
}
extern "C" int inverse_test(int n,bool shared,const Z* host_upper,Z* host_inverse,DeviceError* host_error) {
    size_t square=size_t(n)*n, bytes=sizeof(Z)*(square+square/4);
    Z* upper=nullptr;
    auto status=cudaMalloc(&upper,3*square*sizeof(Z)+sizeof(DeviceError));
    if (status!=cudaSuccess) return int(status);
    Z* inverse=upper+square;
    Z* work=inverse+square;
    auto* err=reinterpret_cast<DeviceError*>(work+square);
    status=cudaMemcpy(upper,host_upper,square*sizeof(Z),cudaMemcpyHostToDevice);
    if (status==cudaSuccess) status=cudaMemset(err,0,sizeof(DeviceError));
    if (status==cudaSuccess && shared) status=cudaFuncSetAttribute(triangular_inverse_kernel<true>,
        cudaFuncAttributeMaxDynamicSharedMemorySize,int(bytes));
    if (status==cudaSuccess) {
        if (shared) triangular_inverse_kernel<true><<<1,128,bytes>>>(n,upper,inverse,err,-1,work);
        else triangular_inverse_kernel<false><<<1,128>>>(n,upper,inverse,err,-1,work);
        status=cudaGetLastError();
    }
    if (status==cudaSuccess) status=cudaMemcpy(host_error,err,sizeof(DeviceError),cudaMemcpyDeviceToHost);
    if (status==cudaSuccess && !host_error->code)
        status=cudaMemcpy(host_inverse,inverse,square*sizeof(Z),cudaMemcpyDeviceToHost);
    auto released=cudaFree(upper);
    return int(status==cudaSuccess ? released : status);
}'''
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        libpath = Path(folder.name)/'transport_test.so'
        source = libpath.with_suffix('.cu')
        source.write_text(shim, encoding='utf8')
        subprocess.run([os.getenv('NVCC', 'nvcc'), '-std=c++17', '-O3', '-arch=sm_80',
                        '--prec-div=true', '--prec-sqrt=true', '-shared', '-Xcompiler=-fPIC',
                        '-I', str(HERE), str(source), '-o', str(libpath), '-lcublas'], check=True)
        cls.library = ctypes.CDLL(str(libpath))

    def test_layer_error_radius(self):
        launch = self.library.advance_test
        launch.argtypes = [ctypes.c_int]+[ctypes.c_void_p]*5
        for size in (3, 11, 12, 15, 24):
            layer = np.asfortranarray(np.eye(2*size, dtype=complex))
            trial = np.asfortranarray(layer[:, :size])
            for budget in (None, 0., 1e-13, 1e-2, -1., np.inf, np.nan):
                with self.subTest(size=size, budget=budget):
                    value = np.array(budget if budget is not None else 0., dtype=float)
                    stats, status = np.zeros(8), np.zeros(4, dtype=np.int32)
                    self.assertEqual(launch(size,layer.ctypes.data,trial.ctypes.data,
                                            value.ctypes.data if budget is not None else None,
                                            stats.ctypes.data,status.ctypes.data), 0)
                    if budget is None:
                        self.assertEqual(status[0], 0)
                        baseline = stats.copy()
                    elif budget == 0.:
                        self.assertEqual(status[0], 0)
                        np.testing.assert_array_equal(stats.view(np.uint64),baseline.view(np.uint64))
                    elif budget == 1e-13:
                        self.assertEqual(status[0], 0)
                        self.assertGreater(stats[0], baseline[0])
                        self.assertLess(stats[0], 1e-5)
                    else:
                        self.assertEqual(status[0], 110 if budget == 1e-2 else 117)

    def test_inverse_kernel(self):
        rng = np.random.default_rng(914)
        resources = self.library.qr_resources
        resources.argtypes = [ctypes.c_int]+[ctypes.POINTER(ctypes.c_int)]*2
        for size, expected in ((12,8960), (13,10416), (14,11968), (15,13616),
                               (16,15360), (24,32768), (32,37888), (48,79872)):
            total, resident = ctypes.c_int(), ctypes.c_int()
            self.assertEqual(resources(size, ctypes.byref(total), ctypes.byref(resident)), 0)
            self.assertEqual(total.value, expected)
            self.assertGreaterEqual(resident.value, 2, (size, total.value))
        launch = self.library.inverse_test
        launch.argtypes = [ctypes.c_int, ctypes.c_bool]+[ctypes.c_void_p]*3
        for size in (12, 13, 14, 15, 16, 17, 48, 63, 96, 128):
            upper = np.eye(size)+np.triu(noise(rng, (size, size)))*(.18/np.sqrt(size))
            for shared in ((True, False) if size<=63 else (False,)):
                for scale in (*SCALES, 0.):
                    data = np.asfortranarray(upper*scale)
                    inverse = np.empty_like(data)
                    error = np.zeros(4, dtype=np.int32)
                    self.assertEqual(launch(size, shared, *(v.ctypes.data for v in (data,inverse,error))), 0)
                    self.assertEqual(error[0].item(), 0 if scale else 114)
                    if scale:
                        check_inverse(self, upper*scale, inverse)


if __name__ == '__main__':
    unittest.main()

