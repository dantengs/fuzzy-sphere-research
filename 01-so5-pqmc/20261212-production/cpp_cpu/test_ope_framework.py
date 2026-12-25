"""Independent Fock/ED tests and native three-point integration checks.

Run ``python -m unittest cpp_cpu.test_ope_framework``. Native tests require a
built library on the current OS. The continuum Monte Carlo check uses
independent-chain statistical tolerances and takes about one minute locally.
"""
from dataclasses import replace
from itertools import combinations
import math
import os
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm

_ROOT = str(Path(__file__).resolve().parents[1])
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from cpp_cpu.ed_ope import (SlaterFockOracle, ProjectedEDOracle, exact_ope_correlators,
                            ground_state_matrix_elements, pair_matrix,slater_pure_coefficients)
from cpp_cpu.ope import (TripleSpinRaisingPure, Triple1Body, TripleSpinRaisingPairSinglet,
                         build_triple_terms)
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.correlators import PropagatorCache


def configuration(n, seed=419, strength=.25, length=5):
    channel=BandedChannels(n,1.,.04)
    fields=np.random.default_rng(seed+n).normal(scale=strength,size=(length,channel.n_fields))
    return np.stack([expm(a) for a in channel.assemble(fields)])


def triple_greens(layers,cuts):
    cache=PropagatorCache(layers[:,None])
    t1,tm,t2=cuts
    return tuple(v for t in cuts for v in cache.equal_time(t)) + tuple(
        v for a,b in ((t1,tm),(tm,t2),(t1,t2)) for v in cache.displaced_pair(a,b)[4:])


def direct_triple_greens(layers,cuts):
    """Unstabilized direct Slater joins, for modest-condition regression only."""
    d=len(layers[0]); n=d//2
    prefix=[np.eye(d,dtype=complex)]
    for layer in layers: prefix.append(layer@prefix[-1])
    suffix=[np.eye(d,dtype=complex) for _ in range(len(layers)+1)]
    for i in reversed(range(len(layers))): suffix[i]=suffix[i+1]@layers[i]
    trial=[np.eye(d)[:,s::2] for s in (0,1)]
    def hole(a,b,s):
        t=trial[s]
        return prefix[a]@t@np.linalg.solve(t.T@prefix[-1]@t,t.T@suffix[b])
    equal=[hole(t,t,s) for t in cuts for s in (0,1)]
    displaced=[]; metric=np.diag([1.,-1.]*n)
    for a,b in ((cuts[0],cuts[1]),(cuts[1],cuts[2]),(cuts[0],cuts[2])):
        up,down=hole(a,b,0),hole(a,b,1)
        displaced.extend((up,down,metric@down.conj().T@metric,metric@up.conj().T@metric))
    return tuple(a[None] for a in equal+displaced)


def cauchy_binet(h1,hm,r1,rm):
    """Direct sum of squared minors, independent of spectral convolution."""
    r=r1+rm
    answer=0.
    for early in combinations(range(len(h1)),r1):
        for middle in combinations(range(len(hm)),rm):
            rows=np.vstack((h1[list(early)],hm[list(middle)]))
            for cols in combinations(range(len(h1)),r):
                answer+=abs(np.linalg.det(rows[:,cols]))**2
    return answer


class IndependentReferences(unittest.TestCase):
    def test_cauchy_binet_all_ranks_displaced_fock(self):
        for n in (2,3):
            layers=configuration(n)
            oracle=SlaterFockOracle(layers)
            cache=PropagatorCache(layers[:,None])
            for cuts in ((1,2,4),(0,3,5),(2,2,4)):
                for r1 in range(1,n):
                    for rm in range(1,n-r1+1):
                        for sign in (-1,1):
                            val=[]
                            for spin in (5,4): # up-raising uses down-hole Gram
                                h1=cache.displaced_pair(cuts[0],cuts[2])[spin][0]
                                hm=cache.displaced_pair(cuts[1],cuts[2])[spin][0]
                                val.append(cauchy_binet(h1,hm,r1,rm))
                            expected=(val[0]+sign*val[1])/2
                            np.testing.assert_allclose(oracle.pure(cuts,r1,rm,sign),expected,
                                                       atol=8e-14,rtol=0)

    def test_all_supported_ed_sizes_and_pure_ranks_at_zero_theta(self):
        for n in range(2,6):
            oracle=ProjectedEDOracle(n,1.,0.)
            for r1 in range(1,n):
                for rm in range(1,n-r1+1):
                    expected=math.comb(n,r1+rm)*math.comb(r1+rm,r1)
                    self.assertAlmostEqual(oracle.pure((0.,0.,0.),r1,rm).real,expected,places=12)

    def test_ward_identity_coincident_and_displaced(self):
        for n in (2,3):
            oracle=SlaterFockOracle(configuration(n))
            ward=Triple1Body('ward',valleym='identity',sm=-1,conjugate_sign=-1)
            for cuts in ((1,2,4),(2,2,2),(0,0,5)):
                three,mid,outer=oracle.evaluate(cuts,ward)
                np.testing.assert_allclose(three,2*outer,atol=1e-14,rtol=0)
                self.assertLess(abs(mid),1e-14)

    def test_full_sector_ed_matches_charge_restricted_ed(self):
        for n in (2,3):
            restricted=ProjectedEDOracle(n,1.,.25)
            full=ProjectedEDOracle(n,1.,.25,full_sectors=True)
            for spec in (TripleSpinRaisingPure('pure'),TripleSpinRaisingPairSinglet('S'),
                         Triple1Body('ward',valleym='identity',conjugate_sign=-1)):
                np.testing.assert_allclose(restricted.evaluate((.03,.11,.2),spec),
                                           full.evaluate((.03,.11,.2),spec),atol=8e-14,rtol=0)

    def test_ed_nonzero_m_cg_and_termwise_connected(self):
        spec=Triple1Body('J',L2=1,Lm=1,L1=0,valleym='identity',conjugate_sign=-1)
        terms=build_triple_terms(2,spec)
        self.assertGreater(len(terms),1)
        result=exact_ope_correlators(2,1.,.3,[(.02,.13,.27)],ope_operators=[spec])
        expected=0j
        for weight,late,middle,early in terms:
            one=replace(spec,terms=((1.,late.conj().T,middle,early),))
            part=exact_ope_correlators(2,1.,.3,[(.02,.13,.27)],ope_operators=[one])
            expected+=weight*part['connected']['J'][0]
        self.assertAlmostEqual(result['connected']['J'][0],expected.real,places=13)

    def test_ground_matrix_hermiticity_and_degenerate_overlap_data(self):
        for n in (2,3):
            result=ground_state_matrix_elements(n,1.,rank=1,singlet=0)
            np.testing.assert_allclose(result['matrix'],result['matrix'].conj().T,atol=1e-13)
            self.assertGreater(result['neutral_trial_overlap'],0)
            self.assertEqual(sum(map(len,result['degeneracy_groups'])),len(result['energies']))
            self.assertTrue(np.isfinite(result['overlap_projected_blocks']).all())

    def test_ground_ope_endpoint_overlaps_for_pure_cg_and_singlet(self):
        specs=(TripleSpinRaisingPure('p',1,2),Triple1Body('cg',L2=1,Lm=1,L1=0),
               TripleSpinRaisingPairSinglet('s'))
        for spec in specs:
            result=ground_state_matrix_elements(3,1.,spec=spec)
            self.assertGreater(len(result['terms']),0)
            for term in result['terms']:
                self.assertEqual(term['matrix'].shape,(len(term['late_overlaps']),len(term['early_overlaps'])))
                self.assertTrue(np.isfinite(term['overlap_projected_blocks']).all())


def native_available():
    try:
        from cpp_cpu.wrapper import load_lib
        return hasattr(load_lib(),'dq_measure_triple_plan')
    except (OSError,RuntimeError,FileNotFoundError):
        return False


@unittest.skipUnless(native_available(),'native OPE library unavailable on this platform')
class NativeFockParity(unittest.TestCase):
    def compare(self,n,layers,cuts,specs,tol=1e-13):
        from cpp_cpu.wrapper import measure_triple_cpp
        actual=measure_triple_cpp(n,1.,.04,triple_greens(layers,cuts),ope_operators=specs)
        oracle=SlaterFockOracle(layers)
        for spec in specs:
            wanted=oracle.evaluate(cuts,spec)
            component=np.real if spec.component=='real' else np.imag
            for group,index in ((0,0),(1,1),(2,2)):
                # For singlets the outer marginal is a real Gram norm even
                # when the channel measures Im(three) and Im(mid).
                select = np.real if group == 2 and isinstance(spec, TripleSpinRaisingPairSinglet) else component
                np.testing.assert_allclose(np.asarray(actual[group][spec.name])[...,0],
                                           select(wanted[index]),atol=tol,rtol=0,
                                           err_msg='%s group%d cuts%s'%(spec.name,group,cuts))
        return actual

    def test_all_pure_ranks_and_signs(self):
        for n in (2,3):
            specs=[TripleSpinRaisingPure('p%d%d%d'%(a,b,s),a,b,conjugate_sign=s)
                   for a in range(1,n) for b in range(1,n-a+1) for s in (1,)]
            for cuts in ((1,2,4),(0,3,5),(2,2,2)):
                self.compare(n,configuration(n),cuts,specs)

    def test_nontrivial_n6_all_pure_ranks_against_full_determinant(self):
        from cpp_cpu.wrapper import measure_triple_cpp
        n=6; layers=configuration(n,seed=53,strength=.4); cuts=(1,3,4)
        coefficients=slater_pure_coefficients(layers,cuts)
        specs=[TripleSpinRaisingPure('p%d_%d'%(a,b),a,b)
               for a in range(1,n) for b in range(1,n-a+1)]
        result=measure_triple_cpp(n,1.,.04,triple_greens(layers,cuts),ope_operators=specs)[0]
        for spec in specs:
            np.testing.assert_allclose(result[spec.name],coefficients[spec.rank1,spec.rankm].real,
                                       atol=1e-13,rtol=0)
        # A second physical seed isolates Green input rounding: its stabilized
        # QR construction differs from the determinant by up to1.85e-13 at
        # extensive values~65, while the direct well-conditioned join is3.6e-14.
        layers=configuration(n,seed=419,strength=.4)
        coefficients=slater_pure_coefficients(layers,cuts)
        result=measure_triple_cpp(n,1.,.04,direct_triple_greens(layers,cuts),ope_operators=specs)[0]
        for spec in specs:
            np.testing.assert_allclose(result[spec.name],coefficients[spec.rank1,spec.rankm].real,
                                       atol=1e-13,rtol=0)

    def test_signed_onebody_complex_dense_and_cg(self):
        n=3
        rng=np.random.default_rng(91)
        matrices=[(rng.normal(size=(2*n,2*n))+1j*rng.normal(size=(2*n,2*n)))/5 for _ in range(3)]
        specs=[]
        for sm in (-1,1):
            for conjugate in (-1,1):
                for component in ('real','imag'):
                    specs.append(Triple1Body('flip%d%d%s'%(sm,conjugate,component),sm=sm,
                        conjugate_sign=conjugate,terms=((.4+.3j,*matrices),),component=component))
        for signs in ((1,1,1),(-1,1,-1),(1,-1,-1),(-1,-1,-1)):
            specs.append(Triple1Body('diag%s'%str(signs),kind='diag_diag_diag',
                s2=signs[0],sm=signs[1],s1=signs[2],terms=((.7,*matrices),)))
        specs.append(Triple1Body('cg110',L2=1,Lm=1,L1=0,valleym='identity',conjugate_sign=-1))
        for cuts in ((1,2,4),(2,2,2)):
            self.compare(n,configuration(n),cuts,specs)

    def test_pair_singlet_and_stress_ranks_one_to_three(self):
        n=3
        specs=[TripleSpinRaisingPairSinglet('s%d_%d_%s'%(r,s,c),r,s,component=c)
               for r in (1,2,3) for s in (0,1,3) for c in ('real','imag')]
        for cuts in ((1,2,4),(2,2,2)):
            self.compare(n,configuration(n,strength=.1),cuts,specs)

    def test_singlet_complex_unequal_spin_density_and_extreme_blocks(self):
        from cpp_cpu.wrapper import measure_triple_cpp
        # Opposite tilts of the two middle edges multiply the cross block by
        # 2^1400 while leaving every complete Wick term unchanged.
        for n in (3, 5):
            d = 2*n
            rng = np.random.default_rng(931+n)
            greens = [(.03*rng.normal(size=(d,d)) +
                       .02j*rng.normal(size=(d,d))) for _ in range(18)]
            greens[14] = np.diag(np.linspace(.2, .9, d)).astype(complex)
            greens[15] = np.diag(np.linspace(.3, .8, d)).astype(complex)
            jmetric = np.diag([1.,-1.]*n)
            for offset in (6,10,14):
                greens[offset+2] = jmetric@greens[offset+1].conj().T@jmetric
                greens[offset+3] = jmetric@greens[offset].conj().T@jmetric
            kinds = (0,1,3) if n == 3 else (2,)
            specs = [TripleSpinRaisingPairSinglet('s%d_%d_%s'%(r,k,c),r,k,component=c)
                     for r in (1,2,3) for k in kinds for c in ('real','imag')]
            baseline = measure_triple_cpp(n,1.,.04,greens,ope_operators=specs)
            # The original unfactored Wick sum independently checks transpose
            # orientation, complex zeroth terms, and unequal spin densities.
            from so5_sphere_qmc.correlators import build_pair_wavefunctions
            modes = build_pair_wavefunctions(n)
            for kind in kinds:
                expected = np.zeros(3,complex)
                wavefunctions = modes[0] if kind == 3 else modes[kind]
                weights = modes[3] if kind == 3 else np.ones(len(wavefunctions))
                for spin in (0,1):
                    h = greens[15-spin]
                    _, sigma, vh = np.linalg.svd(h)
                    v = vh.conj().T
                    lu = greens[8+spin]@jmetric@h@v
                    ru = v.conj().T@jmetric@greens[12+spin]
                    ld = greens[11-spin]@v
                    rd = v.conj().T@jmetric@greens[16+spin]@jmetric@greens[7-spin]
                    cross = greens[8+spin]@jmetric@greens[7-spin]
                    zero = 0j; single = np.zeros(d,complex); pair = np.zeros((d,d),complex)
                    for mw, (_,_,_,wave) in zip(weights,wavefunctions):
                        factors = [(wave[a,c],2*a+vr,2*c+1-vr)
                                   for a,c in np.argwhere(wave != 0) for vr in (0,1)]
                        for ca,a,c in factors:
                            for cb,b,e in factors:
                                aa,bb,cc,ee = (c,e,a,b) if spin else (a,b,c,e)
                                w = mw*ca*cb
                                up,dn = greens[2+spin][aa,bb],greens[3-spin][cc,ee]
                                zero += w*up*dn
                                single += w*(dn*lu[aa]*ru[:,bb]-up*ld[cc]*rd[:,ee]-
                                             cross[aa,ee]*ld[cc]*ru[:,bb])
                                pair += w*(-np.outer(lu[aa]*ru[:,bb],ld[cc]*rd[:,ee])+
                                           np.outer(lu[aa]*rd[:,ee],ld[cc]*ru[:,bb]))
                    def elementary(degree,excluded=()):
                        return sum(math.prod(sigma[k]**2 for k in subset)
                                   for subset in combinations([k for k in range(d) if k not in excluded],degree))
                    for rank in (1,2,3):
                        value = zero*elementary(rank)
                        value += sum(single[i]*elementary(rank-1,(i,)) for i in range(d))
                        if rank > 1:
                            value += sum(pair[i,j]*elementary(rank-2,(i,j))
                                         for i in range(d) for j in range(d) if i != j)
                        expected[rank-1] += .5*value
                for spec in specs:
                    if spec.singlet == kind:
                        target = expected[spec.rank-1]
                        target = target.real if spec.component == 'real' else target.imag
                        np.testing.assert_allclose(baseline[0][spec.name],target,atol=1e-13,rtol=0)
            for exponent in (0, 300, 700):
                tilted = [a.copy() for a in greens]
                for k in (6,7,8,9): tilted[k] *= math.ldexp(1.,exponent)
                for k in (10,11,12,13): tilted[k] *= math.ldexp(1.,-exponent)
                result = measure_triple_cpp(n,1.,.04,tilted,ope_operators=specs)
                for row in range(3):
                    for spec in specs:
                        np.testing.assert_allclose(result[row][spec.name],baseline[row][spec.name],
                                                   atol=1e-13,rtol=0)
            # A second case spans 2000 bits in the cross matrix, retaining
            # subnormal-scale input components in both opposite edge tilts.
            exponents = np.repeat(np.linspace(-1000,0,n,dtype=int),2)
            graded = [a.copy() for a in greens]
            for k in (6,7,8,9): graded[k] = np.diag(np.exp2(exponents)).astype(complex)
            for k in (10,11,12,13): graded[k] = np.eye(d,dtype=complex)
            baseline = measure_triple_cpp(n,1.,.04,graded,ope_operators=specs)
            tilted = [a.copy() for a in graded]
            for k in (6,7,8,9): tilted[k] *= math.ldexp(1.,500)
            for k in (10,11,12,13): tilted[k] *= math.ldexp(1.,-500)
            result = measure_triple_cpp(n,1.,.04,tilted,ope_operators=specs)
            for row in range(3):
                for spec in specs:
                    np.testing.assert_allclose(result[row][spec.name],baseline[row][spec.name],
                                               atol=1e-13,rtol=0)

    def test_v4_n5_ranks_one_to_three_against_sector_fock(self):
        from cpp_cpu.wrapper import measure_triple_cpp
        n=5; layers=np.tile(np.eye(2*n),(2,1,1)); cuts=(0,1,2)
        specs=[TripleSpinRaisingPairSinglet('v4_%d'%r,r,2) for r in (1,2,3)]
        values=measure_triple_cpp(n,1.,.04,triple_greens(layers,cuts),ope_operators=specs)
        oracle=ProjectedEDOracle(n,1.,0.)
        for spec in specs:
            expected=oracle.evaluate((0.,0.,0.),spec)
            for row in range(3):
                np.testing.assert_allclose(values[row][spec.name],np.real(expected[row]),atol=1e-13,rtol=0)

    def test_graded_pure_spectrum(self):
        from cpp_cpu.wrapper import measure_triple_cpp
        # Physical paired boost layers give exponentially graded hole singular
        # values. Reference minors remain positive and retain the small modes.
        n=4
        a=np.zeros((2*n,2*n))
        for m,x in enumerate((0.,.5,4.,9.)):
            a[2*m,2*m+1]=a[2*m+1,2*m]=x
        layers=np.stack([expm(a)]*2)
        greens=triple_greens(layers,(0,0,2))
        specs=[TripleSpinRaisingPure('r%d'%r,1,r-1) for r in (2,3,4)]
        result=measure_triple_cpp(n,1.,.04,greens,ope_operators=specs)[0]
        for r,spec in zip((2,3,4),specs):
            expected=cauchy_binet(greens[14][0],greens[14][0],1,r-1)
            np.testing.assert_allclose(np.asarray(result[spec.name])[...,0],expected,atol=1e-24,rtol=2e-12)

    def test_graded_n6_n8_mixed_rank_23_33_and_all_splits(self):
        from decimal import Decimal,localcontext
        from cpp_cpu.wrapper import measure_triple_cpp
        for n in (6,8):
            boosts=np.linspace(0,12,n)
            holes=1/np.cosh(2*boosts); tangent=np.tanh(2*boosts)
            eq0=[np.zeros((2*n,2*n)) for _ in range(2)]
            for spin in (0,1):
                for m in range(n):
                    eq0[spin][2*m+spin,2*m+spin]=1
                    eq0[spin][2*m+spin,2*m+1-spin]=tangent[m]
            eq2=[a.T for a in eq0]
            hu=np.diag(np.ravel(np.column_stack((holes,np.zeros(n)))))
            hd=np.diag(np.ravel(np.column_stack((np.zeros(n),holes))))
            metric=np.diag([1.,-1.]*n)
            displaced=(hu,hd,metric@hd.T@metric,metric@hu.T@metric)
            coincident=(eq0[0],eq0[1],np.eye(2*n)-eq0[0],np.eye(2*n)-eq0[1])
            greens=tuple(a[None] for a in (*eq0,*eq0,*eq2,*coincident,*displaced,*displaced))
            specs=[TripleSpinRaisingPure('p%d_%d'%(a,b),a,b)
                   for a in range(1,n) for b in range(1,n-a+1)]
            result=measure_triple_cpp(n,1.,.04,greens,ope_operators=specs)[0]
            with localcontext() as context:
                context.prec=70
                e=[Decimal(1)]+[Decimal(0)]*n
                for h in holes:
                    lam=Decimal.from_float(float(h))**2
                    for rank in range(n,0,-1): e[rank]+=lam*e[rank-1]
                for spec in specs:
                    rank=spec.rank1+spec.rankm
                    expected=float(e[rank]*math.comb(rank,spec.rank1))
                    np.testing.assert_allclose(result[spec.name],expected,atol=0,rtol=3e-13,
                                               err_msg='%d/%s'%(n,spec.name))

    def test_replay_live_and_direct_entrypoints_same_sweep_ward(self):
        from cpp_cpu.wrapper import Engine,replay_inputs,run_chains_cpp,measure_triple_cpp
        n=2
        ward=Triple1Body('ward',valleym='identity',sm=-1,conjugate_sign=-1)
        triples=[(1,2,3),(2,2,2)]
        inputs=replay_inputs(n,1.,.04,8,3,5,781)
        engine=Engine(n,1.,.04)
        baseline=engine.run(*inputs,warmup=1,bridge_weight=.25)
        replay=engine.run(*inputs,warmup=1,bridge_weight=.25,ope_operators=[ward],ope_triples=triples)
        for key in ('samples','weights','accepts','final_fields','decisions'):
            np.testing.assert_array_equal(replay[key],baseline[key],err_msg=key)
        raw=np.asarray(replay['raw_triples'])
        np.testing.assert_allclose(raw[...,0,0],2*raw[...,2,0],atol=1e-14,rtol=0)
        common=dict(n=n,g=1.,theta=.32,slices=8,warmup=2,sweeps=4,chains=3,
                    rng_or_seed=181,step=.25,bridge_weight=.25,return_state=True)
        before=run_chains_cpp(**common)
        live=run_chains_cpp(**common,ope_operators=[ward],ope_triples=triples)
        for key in ('samples','weights','accepts','final_fields'):
            np.testing.assert_array_equal(live[key],before[key],err_msg=key)
        raw=np.asarray(live['raw_triples'])
        np.testing.assert_allclose(raw[...,0,0],2*raw[...,2,0],atol=1e-14,rtol=0)
        direct=measure_triple_cpp(n,1.,.04,triple_greens(configuration(n),(2,2,2)),ope_operators=[ward])
        np.testing.assert_allclose(direct[0]['ward'],2*direct[2]['ward'],atol=1e-14,rtol=0)

    def test_native_projected_monte_carlo_against_continuum_ed(self):
        from cpp_cpu.wrapper import run_chains_cpp
        specs=[TripleSpinRaisingPure('phi_phi_T',1,1),
               TripleSpinRaisingPure('phi_T_t3',1,2),
               Triple1Body('phi_phi_J',L2=1,Lm=1,L1=0,valleym='identity',conjugate_sign=-1),
               TripleSpinRaisingPairSinglet('phi_phi_S',1,0),
               TripleSpinRaisingPairSinglet('T_T_S',2,0),
               Triple1Body('ward',valleym='identity',sm=-1,conjugate_sign=-1)]
        n,dt,slices=3,.04,12
        triples=[(3,6,9)]
        output=run_chains_cpp(n,1.,dt*slices,slices,120,800,12,314159,.25,
                              bridge_weight=.25,ope_operators=specs,ope_triples=triples)
        reference=exact_ope_correlators(n,1.,dt*slices,np.asarray(triples)*dt,ope_operators=specs)
        from cpp_cpu.ope import summarize_ope_correlators
        summary=summarize_ope_correlators(output['ope_data'])
        from cpp_cpu.ope import CompiledTriplePlan
        # Scalar summaries occupy each descriptor's first packed column.
        plan=CompiledTriplePlan(n,specs)
        raw=np.asarray(output['raw_triples'])[:,:,0,0,:]
        weights=np.asarray(output['weights'])
        for index,spec in enumerate(specs):
            offset=plan.layout[index][1]
            numerator=np.sum(raw[:,:,offset]*weights,axis=0)
            denominator=np.sum(weights,axis=0)
            jack=(np.sum(numerator)-numerator)/(np.sum(denominator)-denominator)
            mean=np.sum(numerator)/np.sum(denominator)
            error=np.sqrt((len(jack)-1)*np.mean((jack-np.mean(jack))**2))
            expected=reference['three_point'][spec.name][0]
            # Five independent-chain jackknife standard errors, plus explicit
            # finite-dt allowance; this does not establish dt convergence.
            allowance=5*error+.02*max(1.,abs(expected))
            self.assertLess(abs(mean-expected),allowance,
                            '%s: QMC %.9g +/- %.3g; ED %.9g'%(spec.name,mean,error,expected))
            channel=summary['channels'][spec.name]
            connected=float(channel['connected']['value'][0])
            connected_se=float(channel['connected']['se'][0])
            target=reference['connected'][spec.name][0]
            self.assertLess(abs(connected-target),5*connected_se+.02*max(1.,abs(target)),spec.name)
            if spec.name=='ward':
                np.testing.assert_allclose(channel['ward_ratio']['value'],1.,atol=1e-14,rtol=0)
                self.assertLess(max(channel['ward_ratio']['se']),1e-14)
                np.testing.assert_allclose(channel['ward_ratio']['leave_one_out'],1.,atol=1e-14,rtol=0)
        # Independently propagate every factor in the physical pure/singlet
        # ratios; the native report deletes the identical chain in all factors.
        ed=ProjectedEDOracle(n,1.,dt*slices)
        def norm_pair(rank,times):
            out=0j
            for up in (True,False):
                out+=.5*ed.expectation(times,[lambda v,d:ed.power(v,d,rank,up),
                                              lambda v,d:ed.power(v,d,rank,not up)])
            return out.real
        for spec in specs:
            if isinstance(spec,Triple1Body): continue
            a,b,c=np.asarray(triples[0])*dt
            rank_early=spec.rank1 if isinstance(spec,TripleSpinRaisingPure) else spec.rank
            rank_late=spec.rank1+spec.rankm if isinstance(spec,TripleSpinRaisingPure) else spec.rank
            early=norm_pair(rank_early,(2*a-b,b)); late=norm_pair(rank_late,(b,2*c-b))
            if isinstance(spec,TripleSpinRaisingPure): middle=norm_pair(spec.rankm,(a,c))
            else:
                middle_op=lambda v,d:(ed.pair_operator(d,spec.singlet)@v,d)
                middle=(ed.expectation((a,c),[middle_op,middle_op])-
                        ed.expectation((a,),[middle_op])*ed.expectation((c,),[middle_op])).real
            target=reference['connected'][spec.name][0]/np.sqrt(early*late*middle)
            report=summary['channels'][spec.name]['ratio']
            value,se=float(report['value'][0]),float(report['se'][0])
            self.assertTrue(np.isfinite([value,se]).all(),spec.name)
            self.assertLess(abs(value-target),5*se+.03*max(1.,abs(target)),spec.name)


if __name__=='__main__':
    unittest.main()
