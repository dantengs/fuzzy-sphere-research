"""Serializable operator specifications and LLL spherical harmonics.

Matrices use orbital-major, valley-minor ordering. A_L and A_R are
single-particle insertion matrices. The kernel adjoints A_L at the late endpoint.
Pure ranks measure the spin-averaged elementary symmetric coefficient e_r;
inserted ranks measure its mixed derivative (no additional factorial).
"""
from __future__ import annotations

from dataclasses import dataclass, fields, replace
import hashlib
import json
import math
import numpy as np


def _integer(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError('%s must be an integer >= %s' % (name, minimum))
    return int(value)


def _matrix(value, size=None):
    if isinstance(value, str):
        names = {'tau_z': [[1, 0], [0, -1]], 'identity': np.eye(2), 'id': np.eye(2),
                 'I_tau': np.eye(2), 'I': np.eye(2), 'tz': [[1,0],[0,-1]], 'tau_x': [[0, 1], [1, 0]], 'tau_y': [[0, -1j], [1j, 0]]}
        if value not in names:
            raise ValueError('unknown valley matrix %r' % value)
        value = names[value]
    if isinstance(value, dict) and 'real' in value:
        value = np.asarray(value['real']) + 1j * np.asarray(value.get('imag', 0))
    a = np.asarray(value, dtype=np.complex128)
    if a.ndim != 2 or a.shape[0] != a.shape[1] or (size is not None and a.shape != (size, size)) or not np.isfinite(a).all():
        raise ValueError('expected a finite square matrix%s' % ('' if size is None else ' of size %d' % size))
    # Immutable tuples make specifications pickle-safe and immune to caller mutation.
    return tuple(tuple(complex(x) for x in row) for row in a)


@dataclass(frozen=True)
class SpinFlip1Body:
    """Sum of both spin-flip orientations, optionally averaged over M."""
    name: str
    L: int = 0
    valley: object = 'tau_z'
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    def __post_init__(self):
        _validate(self)
        object.__setattr__(self, 'valley', _matrix(self.valley, 2))


@dataclass(frozen=True)
class Diag1Body:
    """M=0 diagonal-spin density; spin_sign fixes the down-spin sign."""
    name: str
    L: int = 0
    valley: object = 'tau_z'
    spin_sign: int = -1
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    def __post_init__(self):
        _validate(self)
        if isinstance(self.spin_sign, bool) or self.spin_sign not in (-1, 1):
            raise ValueError('spin_sign must be -1 or +1')
        object.__setattr__(self, 'valley', _matrix(self.valley, 2))


@dataclass(frozen=True)
class PairSingletBlock:
    """Reference V0/V2/V4 singlet block with N-dependent width."""
    name: str = 'singlet_S'
    def __post_init__(self):
        _validate(self)


@dataclass(frozen=True)
class PairStress:
    """Reference pair stress channel (N >= 2)."""
    name: str = 'stress_Tmn'
    def __post_init__(self):
        _validate(self)


@dataclass(frozen=True)
class PairStressGEVP:
    """Unit-norm rank-two tensors in V0 and (when J >= 1) V2 pair space.

    M=None inherits the plan's spatial average; a specified M selects one
    diagnostic component. The late operator is adjointed before Wick contraction.
    """
    name: str = 'stress_Tmn_gevp'
    avg_spatial: object = None
    M: object = None
    component: str = 'real'
    convention_version: str = 'pair-stress-cg-v1'
    def __post_init__(self):
        _validate(self)
        if self.convention_version != 'pair-stress-cg-v1':
            raise ValueError('unsupported pair stress coefficient convention version')
        if self.M is not None:
            if isinstance(self.M, (bool, np.bool_)) or not isinstance(self.M, (int, np.integer)) or not -2 <= self.M <= 2:
                raise ValueError('M must be an integer in -2..2 or None')
            if self.avg_spatial is True:
                raise ValueError('a single M cannot be spatially averaged')
            object.__setattr__(self, 'M', int(self.M))


@dataclass(frozen=True)
class SpinRaisingPure:
    """Spin-averaged e_rank, normalized by 1/r! in the operator."""
    name: str
    rank: int = 3
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    legacy: bool = False
    def __post_init__(self):
        _validate(self)


@dataclass(frozen=True)
class SpinRaisingInserted:
    """Mixed derivative of e_rank with one Y_LM tensor valley insertion."""
    name: str
    rank: int = 3
    L: int = 1
    valley: object = 'tau_z'
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    legacy: bool = False
    def __post_init__(self):
        _validate(self)
        object.__setattr__(self, 'valley', _matrix(self.valley, 2))


@dataclass(frozen=True)
class SpinRaisingCustomMatrix:
    """Dense left/right insertion; left is adjointed in the contraction."""
    name: str
    rank: int
    A_L: object
    A_R: object = None
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    def __post_init__(self):
        _validate(self)
        left = _matrix(self.A_L)
        right = _matrix(self.A_R if self.A_R is not None else left)
        if len(left) != len(right) or len(left) % 2:
            raise ValueError('A_L and A_R must have equal even dimension 2N')
        object.__setattr__(self, 'A_L', left)
        object.__setattr__(self, 'A_R', right)


def _validate(op):
    if not isinstance(op.name, str) or not op.name.strip():
        raise ValueError('operator name must be a nonempty string')
    if hasattr(op, 'L'):
        _integer(op.L, 'L')
    if hasattr(op, 'rank'):
        _integer(op.rank, 'rank', 1)
    if hasattr(op, 'legacy') and not isinstance(op.legacy, bool):
        raise ValueError('legacy must be bool')
    if getattr(op, 'avg_spatial', None) is not None and not isinstance(op.avg_spatial, bool):
        raise ValueError('avg_spatial must be bool or None')
    if getattr(op, 'component', 'real') not in ('real', 'imag'):
        raise ValueError('component must be real or imag')
    if isinstance(getattr(op, 'scale', 1.0), (bool, complex)) or not np.isfinite(getattr(op, 'scale', 1.0)):
        raise ValueError('scale must be finite')


_TYPES = {x.__name__: x for x in (SpinFlip1Body, Diag1Body, PairSingletBlock, PairStress, PairStressGEVP,
                                SpinRaisingPure, SpinRaisingInserted, SpinRaisingCustomMatrix)}


def parse_operator_spec(spec):
    """Parse one dataclass or JSON-compatible dict (type/kind discriminator)."""
    if isinstance(spec, tuple(_TYPES.values())):
        return spec
    if isinstance(spec, str):
        if spec == 'hook_41':
            return SpinRaisingInserted(spec,4,1,'identity')
        if spec == 'ddt3':
            return SpinRaisingInserted(spec,3,2)
        if spec.startswith('ins:'):
            spec = 'inserted:' + spec[4:]
        if spec.startswith('t') and spec[1:].isdigit():
            return SpinRaisingPure(spec, int(spec[1:]))
        if spec.startswith('pure:'):
            _, name, rank = spec.split(':')
            return SpinRaisingPure(name, int(rank))
        if spec.startswith('inserted:'):
            parts = spec.split(':')
            if len(parts) not in (4, 5):
                raise ValueError('inserted syntax is inserted:name:rank:L[:valley]')
            return SpinRaisingInserted(parts[1], int(parts[2]), int(parts[3]), parts[4] if len(parts)==5 else 'tau_z')
        spec = json.loads(spec)
    if not isinstance(spec, dict):
        raise ValueError('operator must be a dataclass or specification dictionary')
    data = dict(spec)
    kind = data.pop('type') if 'type' in data else data.pop('kind', None)
    if kind not in _TYPES:
        raise ValueError('unknown operator type %r' % kind)
    return _TYPES[kind](**data)


def operator_spec(op):
    op = parse_operator_spec(op)
    result = {'type': type(op).__name__}
    for field in fields(op):
        value = getattr(op, field.name)
        if field.name in ('valley', 'A_L', 'A_R'):
            a = np.asarray(value, complex)
            value = {'real': a.real.tolist(), 'imag': a.imag.tolist()}
        elif isinstance(value, np.generic):
            value = value.item()
        result[field.name] = value
    return result


def operator_plan_fingerprint(operators, *, n=None, avg_spatial=True):
    payload = {'version': 1, 'n': None if n is None else _integer(n, 'n', 1), 'avg_spatial': bool(avg_spatial),
               'operators': [operator_spec(op) for op in operators]}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def standard_operators(n, *, avg_spatial=True):
    _integer(n, 'n', 1)
    ops = [SpinFlip1Body('phi_perp'), SpinFlip1Body('dphi', 1)]
    if n >= 3:
        ops.append(SpinFlip1Body('ddphi', 2))
    ops.append(SpinFlip1Body('current_J', 1, 'identity'))
    if n >= 3:
        ops.append(SpinFlip1Body('dJ', 2, 'identity'))
    ops += [Diag1Body('phi_para'), Diag1Body('dphi_para', 1)]
    if n >= 3:
        ops.append(Diag1Body('rho_odd_L2', 2, 'identity', 1))
    ops += [SpinRaisingPure('tensor_T', 2, 2.0, legacy=True), SpinRaisingInserted('dT', 2, legacy=True), PairSingletBlock()]
    if n >= 2:
        ops.append(PairStress())
    return [replace(op, avg_spatial=False) if not avg_spatial and hasattr(op, 'avg_spatial') else op for op in ops]


def higher_order_operators(n, *, avg_spatial=True):
    """Baseline plus seven reference channels, with the reference minimum N gates."""
    _integer(n, 'n', 1)
    ops = standard_operators(n, avg_spatial=avg_spatial)
    if n >= 3:
        ops += [SpinRaisingInserted('hook_21', 2, 1, 'identity'), SpinRaisingPure('t3', 3)]
    if n >= 4:
        ops += [SpinRaisingInserted('dt3', 3), SpinRaisingInserted('hook_31', 3, 1, 'identity'), SpinRaisingPure('t4', 4)]
    if n >= 5:
        ops += [SpinRaisingInserted('dt4', 4), SpinRaisingPure('t5', 5)]
    return [replace(op, avg_spatial=False) if not avg_spatial and hasattr(op, 'avg_spatial') else op for op in ops]


def calibration_operators(n, *, avg_spatial=True):
    """Calibration-only preset; legacy standard and higher-order presets stay fixed."""
    _integer(n, 'n', 1)
    available = {op.name: op for op in higher_order_operators(n, avg_spatial=avg_spatial)}
    if n >= 2:
        available['stress_Tmn_gevp'] = PairStressGEVP(avg_spatial=avg_spatial)
    names = ('phi_perp', 'phi_para', 'dphi', 'dphi_para', 'ddphi', 'current_J',
             'dJ', 'tensor_T', 'dT', 't3', 'dt3', 't4', 'dt4', 'singlet_S',
             'stress_Tmn', 'stress_Tmn_gevp')
    return [available[name] for name in names if name in available]


def onebody_tower_operators(n, *, avg_spatial=True):
    """Lightweight tower preset without singlet or stress pair blocks.

    The historical tensor_T/t3/t4 names retain their spin-raising definitions;
    "onebody_towers" names the campaign family, not a change of those operators.
    """
    n = _integer(n, 'n', 1)
    available = {op.name: op for op in higher_order_operators(n, avg_spatial=avg_spatial)
                 if getattr(op, 'L', 0) < n and getattr(op, 'rank', 1) <= n}
    names = ('phi_perp', 'phi_para', 'dphi', 'dphi_para', 'ddphi', 'current_J',
             'dJ', 'tensor_T', 'dT', 't3', 'dt3', 't4', 'dt4')
    return [available[name] for name in names if name in available]


def pair_stress_tensor_coefficients(J, M):
    """Return (m, C_m) with C=(-1)^(J-m) CG(J,m+M;J,-m|2,M).

    Each component has sum |C|^2=1; M=0 is the positive quadrupole.
    Closed rank-two ladder formulas avoid a symbolic CG dependency.
    """
    J = _integer(J, 'J', 1)
    if isinstance(M, (bool, np.bool_)) or not isinstance(M, (int, np.integer)) or not -2 <= M <= 2:
        raise ValueError('M must be an integer in -2..2')
    m = np.arange(max(-J, -J-M), min(J, J-M)+1, dtype=int)
    norm = math.sqrt(sum((3*x*x-J*(J+1))**2 for x in range(-J, J+1)))
    if M == 0:
        values = (3*m*m-J*(J+1))/norm
    elif abs(M) == 1:
        values = -M*(2*m+M)*np.sqrt(1.5*(J-M*m)*(J+M*m+1))/norm
    else:
        s = M//2
        values = np.sqrt(1.5*(J-s*m)*(J+s*m+1)*(J-s*m-1)*(J+s*m+2))/norm
    return m, values


def extended_high_rank_operators(n, *, max_rank=None, L=1, avg_spatial=True):
    _integer(n, 'n', 1)
    max_rank = 6 if max_rank is None else _integer(max_rank, 'max_rank', 1)
    _integer(L, 'L')
    ops = higher_order_operators(n, avg_spatial=avg_spatial)
    if n >= 5:
        ops += [SpinRaisingInserted('hook_41', 4, 1, 'identity'), SpinRaisingInserted('ddt3', 3, 2)]
    for rank in range(6, min(n, max_rank) + 1):
        ops.append(SpinRaisingPure('t%d' % rank, rank))
    for rank in range(5, min(n - 1, max_rank - 1) + 1):
        ops.append(SpinRaisingInserted('dt%d' % rank, rank, L))
    return [replace(op, avg_spatial=False) if not avg_spatial and hasattr(op, 'avg_spatial') else op for op in ops]


def spherical_harmonic_bands_any_l(n, lmax=2):
    """LLL Y_LM/Y_00 bands, including all L < N (higher L are zero).

    The maximal magnetic component is proportional to (-J_plus)^L.
    Descending the ladder with N+40 decimal digits prevents amplification of
    roundoff in the small projected high-L components. The norm is exactly
    N times product((N-k)/(N+k), k=1..L), before rounding to float64.
    """
    from decimal import Decimal, localcontext
    from so5_sphere_qmc.angular import spherical_harmonic_bands as low_bands
    n, lmax = _integer(n, 'n', 1), _integer(lmax, 'lmax')
    low = low_bands(n, lmax=2)
    result = {ell: low[ell] for ell in range(min(lmax,2)+1)}
    with localcontext() as ctx:
        ctx.prec = max(80, n+40)
        root = [Decimal(j*(n-j)).sqrt() for j in range(n+1)]
        norm = Decimal(n)
        for ell in range(1,min(n,lmax+1)):
            norm *= Decimal(n-ell)/Decimal(n+ell)
            if ell <= 2:
                continue
            values=[]
            for j in range(n-ell):
                product=Decimal(1)
                for k in range(1,ell+1):
                    product *= Decimal((j+k)*(n-j-k))
                values.append(product.sqrt())
            factor=(norm/sum(v*v for v in values)).sqrt() * (-1 if ell%2 else 1)
            values=[factor*v for v in values]
            modes={ell: np.array([float(v) for v in values])}
            for m in range(ell,0,-1):
                denom=Decimal((ell+m)*(ell-m+1)).sqrt()
                values=[((root[j+m]*values[j] if j<len(values) else 0)
                         -(root[j]*values[j-1] if j else 0))/denom
                        for j in range(n-m+1)]
                modes[m-1]=np.array([float(v) for v in values])
            result[ell]=tuple((m,modes[m]) for m in range(ell+1))
    for ell in range(max(n,3),lmax+1):
        result[ell]=tuple((m,np.zeros(n-m)) for m in range(min(ell,n-1)+1))
    for modes in result.values():
        for _,vec in modes:
            vec.setflags(write=False)
    return result


def spherical_harmonic_bands(n, lmax=2):
    """Alias for the arbitrary-L generator."""
    return spherical_harmonic_bands_any_l(n,lmax)


@dataclass(frozen=True)
class PluginOperator:
    """Registered C++ opcode >=1000 with explicit output/endpoint shapes.

    Raw and aggregated data preserve output_shape. Generic array components
    receive individual scalar curves in the summary. Register the evaluator
    in the C++ build before selecting its opcode.
    """
    name: str
    opcode: int
    output_shape: tuple = ()
    endpoint_shape: object = None
    rank: int = 1
    L: int = 0
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = None
    def __post_init__(self):
        _integer(self.opcode, 'opcode', 1000)
        _integer(self.rank, 'rank')
        _validate(self)
        shape = tuple(_integer(v, 'shape dimension', 1) for v in self.output_shape)
        endpoint = None if self.endpoint_shape is None else tuple(_integer(v, 'endpoint dimension', 1) for v in self.endpoint_shape)
        if endpoint is not None and math.prod(endpoint) > math.prod(shape):
            raise ValueError('endpoint output cannot exceed the channel slot width')
        object.__setattr__(self, 'output_shape', shape)
        object.__setattr__(self, 'endpoint_shape', endpoint)


_TYPES['PluginOperator'] = PluginOperator


@dataclass(frozen=True)
class OneBodyCustomMatrix:
    """Dense spin-summed one-body norm/cross correlator; late inserts A_L.H.

    kind='flip' sums the two spin-flip orientations, kind='diag' uses
    n_up(A)+spin_sign*n_down(A), including endpoint one-point functions.
    """
    name: str
    A_L: object
    A_R: object = None
    kind: str = 'diag'
    spin_sign: int = -1
    scale: float = 1.0
    component: str = 'real'
    avg_spatial: object = False
    def __post_init__(self):
        _validate(self)
        if self.kind not in ('diag','flip'):
            raise ValueError('kind must be diag or flip')
        if isinstance(self.spin_sign,bool) or self.spin_sign not in (-1,1):
            raise ValueError('spin_sign must be -1 or 1')
        if self.avg_spatial:
            raise ValueError('custom matrix specifies a single magnetic component')
        left=_matrix(self.A_L)
        right=_matrix(self.A_R if self.A_R is not None else left)
        if len(left)!=len(right) or len(left)%2:
            raise ValueError('A_L and A_R must have equal even dimension 2N')
        object.__setattr__(self,'A_L',left)
        object.__setattr__(self,'A_R',right)


_TYPES['OneBodyCustomMatrix'] = OneBodyCustomMatrix
