"""Prepare joint CUDA schedules and decode their per-chain sufficient statistics."""
import numpy as np

from cpp_cpu.ope import (CompiledTriplePlan, TriplePluginOperator, required_pairs_for_triples,
                         required_two_point_operators)
from cpp_cpu.operators import higher_order_operators, operator_spec, standard_operators
from cpp_cpu.wrapper import CompiledPlan, unpack_plan
from so5_sphere_qmc._xfloat import xf_chain_weights


def compile_triple_plan(n, specs):
    plan = specs if isinstance(specs, CompiledTriplePlan) else CompiledTriplePlan(n, specs)
    if plan.n != n:
        raise ValueError("OPE plan dimension differs from CUDA engine")
    if any(isinstance(op, TriplePluginOperator) for op in plan.specs):
        raise ValueError("the native CUDA OPE ABI supports built-in triple operators only")
    return plan


def joint_pair_plan(n, avg, base_plan, triple_plan, higher_order):
    base = (base_plan.operators if base_plan is not None else
            (higher_order_operators if higher_order else standard_operators)(n, avg_spatial=avg))
    ops = {op.name: op for op in base}
    for op in required_two_point_operators(triple_plan.specs, n):
        if op.name in ops and operator_spec(ops[op.name]) != operator_spec(op):
            raise ValueError("incompatible OPE normalization operator " + op.name)
        ops[op.name] = op
    if base_plan is not None and len(ops) == len(base_plan.operators):
        return base_plan
    return CompiledPlan(n, ops.values(), avg)


def joint_geometry(requested, slices, pairs):
    triples = []
    for triple in requested:
        if (np.ndim(triple) != 1 or len(triple) != 3 or
                any(isinstance(t, (bool,np.bool_)) or not isinstance(t, (int,np.integer))
                    for t in triple) or not 0 <= triple[0] <= triple[1] <= triple[2] <= slices):
            raise ValueError("expected integer triple 0 <= t1 <= tm <= t2 <= slices")
        triples.append(tuple(map(int,triple)))
    if not triples or len(set(triples)) != len(triples):
        raise ValueError("OPE time triples must be nonempty and unique")
    triples.sort()
    pairs = sorted(set(pairs).union(required_pairs_for_triples(triples,slices)))
    mapping = {}
    for a,b in pairs:
        mapping.setdefault(b-a,[]).append((a,b))
    return triples,pairs,mapping


def build_ope_data(plan, pair_plan, triples, pairs, triple_sums, pair_sums, weights_xf,
                   count, slices, dt):
    """Convert native numerators sharing their chain weight's exponent to CPU OPE data."""
    from cpp_cpu.ope_analysis import aggregate_ope_reduced
    chains = len(weights_xf[0])
    wm,we = xf_chain_weights(weights_xf,chains)

    def means(sums, npositions, width):
        a = np.asarray(sums,dtype=np.float64)
        if a.shape != (chains,npositions,3,width):
            raise ValueError("invalid per-chain numerator shape")
        if not np.isfinite(a).all() or np.any(a[wm==0] != 0):
            raise FloatingPointError("invalid per-chain OPE numerator")
        denom = wm[:,None,None,None]
        with np.errstate(over="raise",invalid="raise"):
            return np.divide(a,denom,out=np.full_like(a,np.nan),where=denom>0)

    pair_means = means(pair_sums,len(pairs),pair_plan.width)
    pair_data = dict(pairs=list(pairs),count=count,chain_weights_xf=(wm,we),
                     operator_plan_fingerprint=pair_plan.fingerprint)
    for i,key in enumerate(("means_2pt","means_1pt_t2","means_1pt_t1")):
        pair_data[key] = unpack_plan(pair_means[:,:,i,:],pair_plan,i!=0)
    triple_means = means(triple_sums,len(triples),plan.width)
    mantissa,shift = np.frexp(triple_sums)
    exponent = np.where(mantissa != 0, shift + we[:,None,None,None], 0)
    reduced = wm,we,mantissa,exponent,triple_means
    return aggregate_ope_reduced(reduced,count,triples,plan=plan,slices=slices,dt=dt,
                                 pair_data=pair_data)
