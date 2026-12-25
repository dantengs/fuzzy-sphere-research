"""Planning in physical time; no coupling-dependent implicit fallback."""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class TimePlan:
    dt: float
    slices: int
    theta: float
    pilot_ej: float
    pilot_ej_se: float
    requested_xmax: float
    actual_xmax: float
    lag_steps: tuple
    anchor_pairs: tuple
    exterior_steps: int
    status: str = 'PILOT_DESIGN_NOT_PROJECTION_CERTIFIED'


def plan_times(dt, pilot_ej, pilot_ej_se, *, x_max=2.25, lag_stride=1,
               exterior_time, n_anchors=6, extra_x=0.25):
    """Build reflected pairs (left,right) for every lag.

    x is the pilot energy ratio tau*EJ/2, not an assumption of conformality.
    exterior_time is the minimum distance of *each* insertion to its nearest
    projector boundary; it is not automatically a converged Theta. Stage
    lengths and rounded time grids must still be independently controlled.
    """
    floats=(dt,pilot_ej,pilot_ej_se,x_max,exterior_time,extra_x)
    if not all(math.isfinite(v) for v in floats) or dt<=0 or pilot_ej<=0 or pilot_ej_se<0 or x_max<=0 or exterior_time<=0 or extra_x<0:
        raise ValueError('invalid physical time or pilot')
    if pilot_ej_se>=pilot_ej:
        raise ValueError('pilot EJ is unresolved')
    if isinstance(lag_stride,bool) or not isinstance(lag_stride,int) or lag_stride<1:
        raise ValueError('lag_stride must be positive integer')
    if isinstance(n_anchors,bool) or not isinstance(n_anchors,int) or n_anchors<2 or n_anchors%2:
        raise ValueError('n_anchors must be a positive even integer')
    maxstep=math.ceil(2*(x_max+extra_x)/(pilot_ej*dt)/lag_stride)*lag_stride
    lags=tuple(range(0,maxstep+1,lag_stride))
    exterior=math.ceil(exterior_time/dt)
    # The longest lag still needs n_anchors distinct reflected starts.
    slices=2*exterior+maxstep+n_anchors-1
    if slices%2:slices+=1
    mappings=[]
    for lag in lags:
        left=exterior;right=slices-exterior-lag
        # Choose extremes and interior without duplicates, then reflect.
        half=n_anchors//2
        candidates=list(range(left,(left+right+1)//2))
        if len(candidates)<half:raise ValueError('not enough reflected anchors')
        if half==1:starts=[candidates[0]]
        else:starts=[candidates[(i*(len(candidates)-1))//(half-1)] for i in range(half)]
        starts=sorted(starts+[slices-lag-a for a in starts])
        pairs=tuple((a,a+lag) for a in starts)
        if len(set(pairs))!=n_anchors or any((slices-b,slices-a) not in pairs for a,b in pairs):
            raise ArithmeticError('reflection symmetry failed')
        mappings.append(pairs)
    return TimePlan(float(dt),slices,slices*dt,float(pilot_ej),float(pilot_ej_se),
                    float(x_max),maxstep*dt*pilot_ej/2,lags,tuple(mappings),exterior)
