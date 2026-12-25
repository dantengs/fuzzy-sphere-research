"""WP1 local certificates and native probes. Use --norms for the seeded workload survey."""
import ctypes
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import mpmath as mp
import numpy as np
from scipy.linalg import expm, lu_factor

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from so5_sphere_qmc.banded import BandedChannels

SOURCE = (HERE / 'expm_kernel.cuh').read_text()
TABLE = SOURCE.split('taylor36_coeff[] = {')[1].split('};')[0]
COEFF = [float.fromhex(word) for word in TABLE.strip().split(',')]
DEN = math.factorial(22)
THETA = 4.75


def squarings(norm):
    count = max(0, math.frexp(norm)[1] - 3) if norm > THETA else 0
    return count + int(math.ldexp(norm, -count) > THETA)


def grouped(matrix):
    count = squarings(np.linalg.norm(matrix, 1))
    scaled = matrix * 2.**-count
    ident = np.eye(len(matrix))
    second = scaled @ scaled
    third = second @ scaled
    powers = [ident, scaled, second, third, second @ second, second @ third]
    stride = third @ third
    blocks = [sum(coef * power for coef, power in zip(COEFF[start:start+6], powers))
              for start in range(0, 36, 6)]
    value = blocks.pop() + stride * COEFF[36]
    for block in reversed(blocks):
        value = block + stride @ value
    value /= float(DEN)
    for _ in range(count):
        value = value @ value
    return value


def norm_triplets(matrices):
    second = matrices @ matrices
    return [np.linalg.norm(power, 1, axis=(1, 2))**(1/degree)
            for degree, power in ((1, matrices), (2, second), (4, second @ second))]


def survey():
    rng = np.random.default_rng(421)
    for size in (16, 24, 32, 48, 64):
        for coupling, dt in ((1, .04), (1, .02), (4, .04)):
            channels = BandedChannels(size, coupling, dt)
            matrices = channels.assemble(rng.normal(size=(16, channels.n_fields)))
            print(size, coupling, dt, np.round(np.quantile(norm_triplets(matrices), [0,.5,1], axis=1).T, 3).tolist())
    rng = np.random.default_rng(313)
    for size, coupling in ((1, 0.), (5, 1.), (16, 4.), (17, 1.)):
        rng.normal(size=(3, BandedChannels(size, coupling, .04).n_fields))
        shape = (3, 2*size, 2*size)
        matrices = (rng.normal(size=shape) + 1j*rng.normal(size=shape))/(2*size)
        matrices[0] *= 0
        matrices[1] *= 2
        matrices[2] = 4j*(matrices[2] + matrices[2].conj().T)
        print('target', size, np.round(norm_triplets(matrices), 3).tolist())


class Host(unittest.TestCase):
    def test_stored_polynomial_certificate(self):
        self.assertEqual(len(COEFF), 37)
        self.assertEqual(Fraction(COEFF[0]), DEN)
        radius = Fraction(19, 4)
        # exp(radius)<128: first 17 terms plus a geometric majorant for the rest.
        self.assertLess(sum(radius**j/math.factorial(j) for j in range(17)) +
                        radius**17/math.factorial(17)/(1-radius/18), 128)
        defects = []
        for degree, value in enumerate(COEFF):
            exact = Fraction(DEN, math.factorial(degree))
            self.assertEqual(value, float(exact))
            defects.append(abs(Fraction(value)-exact)/DEN)
        self.assertFalse(any(defects[:23]))
        defect = sum(err*radius**j for j, err in enumerate(defects))
        tail = radius**37/math.factorial(37)/(1-radius/38)
        eta = 128*(defect + tail)
        # All powers in eta(t)/t have nonnegative exponents, so the endpoint
        # bounds the entire interval. log(I+E) commutes with the argument.
        self.assertLess(eta/(1-eta)/radius, Fraction(22, 100*2**53))
        with mp.workdps(90):
            for norm in np.geomspace(1e-8, 100., 121):
                scaled = mp.mpf(float(norm))/2**squarings(norm)
                for direction in (1, -1, 1j):
                    arg = scaled*direction
                    poly = mp.mpf(0)
                    for coef in reversed(COEFF):
                        poly = poly*arg + coef
                    poly /= DEN
                    self.assertLess(abs(mp.log(poly*mp.exp(-arg))/arg), mp.mpf(2)**-53)

    def test_selection(self):
        self.assertEqual(squarings(0.), 0)
        self.assertIn('ldexp(norm, -squarings) > 4.75', SOURCE)
        for exponent in range(1022):
            edge = math.ldexp(THETA, exponent)
            for value, expected in [(math.nextafter(edge, 0), exponent), (edge, exponent),
                                    (math.nextafter(edge, math.inf), exponent+1)]:
                self.assertEqual(squarings(value), expected)
                self.assertLessEqual(Fraction(value)/2**expected, Fraction(19, 4))

    def test_directed_column_sum(self):
        def upward(value):
            nearest = float(value)
            return math.nextafter(nearest, math.inf) if Fraction(nearest) < value else nearest

        for exponent in (0, 1, 4, 300):
            edge = math.ldexp(THETA, exponent)
            pieces = [edge] + [math.ulp(edge)/256]*64
            lanes = [0.]*32
            for row, entry in enumerate(pieces):
                lanes[row%32] = upward(Fraction(lanes[row%32])+Fraction(entry))
            for step in (16, 8, 4, 2, 1):
                lanes = [upward(Fraction(lanes[idx])+Fraction(lanes[idx+step])) for idx in range(step)]
            self.assertEqual(float(sum(map(Fraction,pieces))), edge)
            self.assertGreaterEqual(Fraction(lanes[0]), sum(map(Fraction,pieces)))
            self.assertEqual(squarings(lanes[0]), exponent+1)

    def test_banded_and_pseudo_unitarity(self):
        rng = np.random.default_rng(472)
        for size in (16, 24, 32, 48, 64):
            channels = BandedChannels(size, 1., .04)
            metric = np.diag(np.tile([1., -1.], size))
            for arg in channels.assemble(rng.normal(size=(3, channels.n_fields))):
                result = grouped(arg)
                self.assertLess(abs(result-expm(arg)).max(), 1e-12)
                self.assertLess(abs(result.conj().T @ metric @ result-metric).max(), 1e-12)

    def test_extreme_nonnormal_and_skew(self):
        rng = np.random.default_rng(17)
        for size in (10, 32, 96, 128):
            base = rng.normal(size=(size, size)) + 1j*rng.normal(size=(size, size))
            skew = base-base.conj().T
            skew /= np.linalg.norm(skew, 1)
            nilpotent = np.zeros_like(skew)
            nilpotent[0, -1] = 1j
            for raw in (skew, nilpotent):
                for norm in (0., .01, 4.75, 9.51, 100.):
                    arg = raw*norm
                    self.assertLess(abs(grouped(arg)-expm(arg)).max(), 1e-12)

    def test_panel_equations(self):
        rng = np.random.default_rng(390)
        for size in (32, 47, 48, 64, 96, 128):
            original = np.eye(size) + (rng.normal(size=(size,size))+1j*rng.normal(size=(size,size)))/size
            original = original[rng.permutation(size)]
            fact = original.copy()
            perm = np.arange(size)
            for start in range(0, size, 8):
                end = min(start+8, size)
                for col in range(start, end):
                    pivot = col+abs(fact[col:,col]).argmax()
                    perm[[pivot,col]] = perm[[col,pivot]]
                    fact[[pivot,col]] = fact[[col,pivot]]
                    fact[col+1:,col] /= fact[col,col]
                    fact[col+1:,col+1:end] -= np.outer(fact[col+1:,col], fact[col,col+1:end])
                for row in range(start,end):
                    fact[row,end:] -= fact[row,start:row] @ fact[start:row,end:]
                fact[end:,end:] -= fact[end:,start:end] @ fact[start:end,end:]
            rhs = rng.normal(size=(size,13)) + 1j*rng.normal(size=(size,13))
            sol = rhs[perm].copy()
            for start in range(0,size,8):
                end = min(start+8,size)
                for row in range(start,end):
                    sol[row] -= fact[row,start:row] @ sol[start:row]
                sol[end:] -= fact[end:,start:end] @ sol[start:end]
            for start in reversed(range(0,size,8)):
                end = min(start+8,size)
                for row in reversed(range(start,end)):
                    sol[row] = (sol[row]-fact[row,row+1:end] @ sol[row+1:end])/fact[row,row]
                sol[:start] -= fact[:start,start:end] @ sol[start:end]
            self.assertLess(abs(sol-np.linalg.solve(original,rhs)).max(), 1e-12)
            self.assertLess(abs(np.log(abs(np.diag(fact))).sum()-np.linalg.slogdet(original)[1]), 1e-12)

    def test_packed_inverse_merges(self):
        rng = np.random.default_rng(2701)
        for size in (1, 8, 9, 15, 16, 17, 23, 24, 31, 32, 33, 47, 48, 63, 64):
            raw = np.eye(size) + .6*(rng.normal(size=(size,size)) +
                                     1j*rng.normal(size=(size,size)))/math.sqrt(size)
            arg = raw[rng.permutation(size)]
            packed, piv = lu_factor(arg)
            def lower(block):
                return np.tril(block, -1) + np.eye(len(block))
            for start in range(0, size, 8):
                leaf = packed[start:start+8,start:start+8]
                leaf[:] = np.triu(np.linalg.inv(np.triu(leaf))) + np.tril(np.linalg.inv(lower(leaf)), -1)
            span = 8
            while span < size:
                for pair in range((size+span-1)//(2*span)):
                    cut = (2*pair+1)*span
                    left, right = slice(cut-span, cut), slice(cut, cut+span)
                    for head, foot, triangular in ((left,right,np.triu), (right,left,lower)):
                        cross = packed[head,foot]
                        tmp = cross @ triangular(packed[foot,foot])
                        cross[:] = -triangular(packed[head,head]) @ tmp
                span *= 2
            dest = np.arange(size)
            for step in reversed(range(size)):
                dest = np.where(dest == step, piv[step], np.where(dest == piv[step], step, dest))
            result = np.empty_like(arg)
            result[:,dest] = np.triu(packed) @ lower(packed)
            self.assertLess(abs(result-np.linalg.inv(arg)).max(), 1e-12)

    def test_mma_residual_budget(self):
        """PTX ISA 8.4, mma .f64: elementwise FMA precision and default RN.

        With 4-wide zero padding and two real MMAs per group per component,
        even separately rounded multiplies and adds cost <=16 ceil(n/4)
        roundings. Any reduction tree has at most this depth. The absolute
        dot bound is gamma times the sum of absolute products, so it does
        not require knowing the hardware's accumulation order. Nonzero
        guarded inputs lie between 2^-400 and 2^400: products are multiples
        of 2^-904 and no partial sum exceeds 32*2^800. Rounding cannot
        introduce finer spacing, hence neither underflow nor overflow is
        needed in this proof. Frobenius submultiplicativity for the arrays
        of absolute components gives <=2*gamma*||O||F*||X||F for both
        components together. The existing outward bound also adds slack
        for underflow. Only a strictly positive margin certifies a cut.
        """
        rng = np.random.default_rng(907)
        for size in range(9,17):
            groups = (size+3)//4
            operations = 8*size+4
            self.assertLessEqual(16*groups, operations)
            gamma = Fraction(operations, 2**52-operations)
            for _ in range(16):
                # Model each 4-product group with separately rounded products
                # and a balanced sum, rather than assuming a scalar FMA order.
                exps = rng.integers(-399,400,(4*groups,4))
                data = np.ldexp(rng.uniform(.5,1.,exps.shape)*rng.choice([-1.,1.],exps.shape),exps)
                data[size:] = 0.
                terms = [[Fraction(row[0])*Fraction(row[1]), -Fraction(row[2])*Fraction(row[3])]
                         for row in data]
                value = 0.
                for start in range(0,len(terms),4):
                    for part in range(2):
                        vals = [float(term[part]) for term in terms[start:start+4]]
                        value += (vals[0]+vals[1])+(vals[2]+vals[3])
                exact = sum(sum(term) for term in terms)
                absolute = sum(sum(map(abs,term)) for term in terms)
                self.assertLessEqual(abs(Fraction(value)-exact), gamma*absolute)

    def test_inverse_tile_schedule(self):
        for size in range(1,65):
            written = np.equal.outer(np.arange(size)//8,np.arange(size)//8).astype(int)
            span = 8
            while span < size:
                side = span//8
                pairs = (size+span-1)//(2*span)
                before = written.copy()
                for tile in range(pairs*2*side*side):
                    first = tile//(2*side*side)*2*span
                    cut = first+span
                    upper = not (tile//(side*side)%2)
                    head, foot = (first,cut) if upper else (cut,first)
                    row = head + 8*(tile%side)
                    col = foot + 8*((tile//side)%side)
                    rows = slice(row,min(row+8,head+span,size))
                    cols = slice(col,min(col+8,foot+span,size))
                    self.assertTrue(before[head:head+span,head:head+span].all())
                    self.assertTrue(before[foot:foot+span,foot:foot+span].all())
                    written[rows,cols] += 1
                span *= 2
            np.testing.assert_array_equal(written,np.ones_like(written))

    def test_sources(self):
        for name in ('expm_kernel.cuh', 'neumann.cuh', 'blocked_la.cuh', 'test_v4_wp1.py'):
            raw = (HERE / name).read_bytes()
            self.assertNotIn(b'\r', raw)
            if name.endswith('.cuh'):
                text = re.sub(r'//[^\n]*|/\*.*?\*/|"[^"\n]*"', '', raw.decode(), flags=re.S)
                stack = []
                for char in text:
                    if char in '([{': stack.append(char)
                    elif char in ')]}': self.assertEqual(stack.pop(), dict(zip(')]}', '([{'))[char])
                self.assertFalse(stack)
                self.assertNotRegex(text, r'cuda(?:Device|Stream)Synchronize')


@unittest.skipUnless((HERE/'libdqcp_cuda.so').exists(), 'native libdqcp_cuda.so absent')
class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from cuda_gpu.wrapper import CudaEngine
        cls.engine = CudaEngine(5, 1., .04)

    def test_expm(self):
        rng = np.random.default_rng(3421)
        for size in (10, 16, 32, 48, 64, 96, 128):
            base = rng.normal(size=(size, size)) + 1j*rng.normal(size=(size, size))
            skew = base - base.conj().T
            skew /= np.linalg.norm(skew, 1)
            edges = (.01495585217958292, .253939833006323, .9504178996162932,
                     2.097847961257068, 5.371920351148152) if size < 32 else (THETA,)
            last = edges[-1]
            edges += tuple(last*2**step for step in range(1, 6))
            norms = [0., 1e-8, 100.] + [edge*factor for edge in edges for factor in (1-1e-12, 1+1e-12)]
            args = np.stack([skew*norm for norm in norms] + [base/size])
            actual = self.engine.expm(args)
            for arg, result in zip(args, actual):
                self.assertLess(np.max(abs(result-expm(arg))), 1e-12, size)

    def test_neumann(self):
        rng = np.random.default_rng(678)
        for size in (9, 10, 16, 17, 24, 32, 33, 47, 48, 64, 96, 128):
            base = np.eye(size) + .1*(rng.normal(size=(size,size))+1j*rng.normal(size=(size,size)))/size
            permuted = base[rng.permutation(size)]
            batch = np.stack([permuted, permuted, permuted.copy()])
            batch[-1, 0] = 0.
            lower, fallback = self.engine.neumann(batch, [0., 2., 0.])
            np.testing.assert_equal(fallback, [False, True, True])
            self.assertGreater(lower[0], 0.)
            self.assertLessEqual(lower[0], np.linalg.svd(permuted, compute_uv=False)[-1])

    def test_small_witness_fallbacks(self):
        for size in (9, 15, 16):
            base = np.eye(size, dtype=complex)
            base[-1,0] = .25
            lower, fallback = self.engine.neumann(base, .6)
            self.assertFalse(fallback[0])
            self.assertGreater(lower[0], .6)
            base = np.roll(np.eye(size, dtype=complex), 1, axis=0)
            for exponent in (-410, 410):
                scale = math.ldexp(1., exponent)
                lower, fallback = self.engine.neumann(base*scale, 0.)
                self.assertFalse(fallback[0])
                self.assertTrue(0. < lower[0] <= scale)

    def test_lu_and_trsm(self):
        compiler = shutil.which('nvcc')
        self.assertIsNotNone(compiler, 'native development tests require nvcc on PATH')
        with tempfile.TemporaryDirectory() as directory:
            library = Path(directory)/'probe.so'
            source = Path(directory)/'probe.cu'
            source.write_text(PROBE)
            subprocess.run([compiler, '-std=c++17', '-arch=sm_80', '--prec-div=true', '--prec-sqrt=true',
                            '-shared', '-Xcompiler=-fPIC', '-I'+str(HERE), str(source), '-lcublas',
                            '-o', str(library)], check=True)
            probe = ctypes.CDLL(str(library)).probe
            probe.argtypes = [ctypes.c_int, ctypes.c_int]+[ctypes.c_void_p]*7
            rng = np.random.default_rng(713)
            for size in (9, 16, 17, 24, 32, 33, 47, 48, 64, 96, 128):
                arg = np.asfortranarray((3*np.eye(size)+(rng.normal(size=(size,size))+
                    1j*rng.normal(size=(size,size)))/size)[rng.permutation(size)])
                rhs = np.asfortranarray(rng.normal(size=(size,13))+1j*rng.normal(size=(size,13)))
                fact, sol = np.empty_like(arg), np.empty_like(rhs)
                piv, log = np.empty(size, np.int32), np.zeros(1)
                inverse = np.empty_like(arg)
                self.assertEqual(probe(size, 13, *(val.ctypes.data for val in (arg,rhs,fact,sol,piv,log,inverse))), 0)
                if size <= 64:
                    self.assertLess(abs(inverse-np.linalg.inv(arg)).max(), 1e-12)
                perm = np.arange(size)
                for idx, pivot in enumerate(piv):
                    self.assertTrue(idx <= pivot < size)
                    perm[[idx,pivot]] = perm[[pivot,idx]]
                self.assertLess(abs((np.tril(fact,-1)+np.eye(size))@np.triu(fact)-arg[perm]).max(), 1e-12)
                self.assertLess(abs(sol-np.linalg.solve(arg,rhs)).max(), 1e-12)
                self.assertLess(abs(log[0]-np.linalg.slogdet(arg)[1]), 1e-12)


PROBE = r'''#include "neumann.cuh"
using namespace dqcuda;
__global__ void trial(int n, const Z* lu, const int* piv, Z* out) {
    extern __shared__ Z stage[];
    for (int idx=threadIdx.x;idx<n*n;idx+=blockDim.x) stage[idx]=lu[idx];
    packed_lu_inverse(n,stage,piv,stage+n*n,out);
}
extern "C" int probe(int n, int cols, Z* a, Z* b, Z* factors, Z* solutions, int* pivots, double* logabs, Z* inverse) {
    try {
        Context ctx;
        Allocation mat(n*n*sizeof(Z)), rhs(n*cols*sizeof(Z)), lu(n*n*sizeof(Z)), out(n*cols*sizeof(Z));
        Allocation piv(n*sizeof(int)), logs(sizeof(double)), singular(sizeof(int));
        copy(ctx,(Z*)mat.p,a,n*n,cudaMemcpyHostToDevice);
        copy(ctx,(Z*)rhs.p,b,n*cols,cudaMemcpyHostToDevice);
        lu_factor(ctx,n,1,(Z*)mat.p,(Z*)lu.p,(int*)piv.p,(double*)logs.p,(int*)singular.p);
        lu_solve(ctx,n,cols,1,(Z*)lu.p,(int*)piv.p,(Z*)rhs.p,(Z*)out.p);
        if (n<=64) {
            Allocation threshold(sizeof(double)), lower(sizeof(double)), needs(sizeof(int));
            Allocation workspace(neumann_workspace_bytes(n,1));
            zero(ctx,(double*)threshold.p,1);
            launch_neumann(ctx,n,1,(Z*)mat.p,(double*)threshold.p,(Z*)lu.p,(int*)piv.p,
                           (double*)logs.p,(int*)singular.p,(double*)lower.p,(int*)needs.p,workspace.p);
            size_t bytes = 2*n*n*sizeof(Z);
            if (!shared_fits(ctx,trial,bytes)) return -2;
            trial<<<1,n<=16?64:256,bytes,ctx.stream>>>(n,(Z*)lu.p,(int*)piv.p,(Z*)mat.p);
            launch_check();
            copy(ctx,inverse,(Z*)mat.p,n*n,cudaMemcpyDeviceToHost);
        }
        copy(ctx,factors,(Z*)lu.p,n*n,cudaMemcpyDeviceToHost);
        copy(ctx,solutions,(Z*)out.p,n*cols,cudaMemcpyDeviceToHost);
        copy(ctx,pivots,(int*)piv.p,n,cudaMemcpyDeviceToHost);
        copy(ctx,logabs,(double*)logs.p,1,cudaMemcpyDeviceToHost);
        DeviceError status{};
        copy(ctx,&status,ctx.err,1,cudaMemcpyDeviceToHost);
        cuda_check(cudaStreamSynchronize(ctx.stream));
        return status.code;
    } catch (...) { return -1; }
}'''

if __name__ == '__main__':
    survey() if '--norms' in sys.argv else unittest.main()
