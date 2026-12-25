"""Polynomial y'=sum c[k] y^k, RK4 plus derivatives in (y0_i,c) for each path."""
import numpy as np
from numba import njit


@njit(cache=False)
def evolve(start, time, c, step, count=0):
    nt, m, p = len(time), len(start), len(c)
    out = np.zeros((nt,m,p+2))
    out[0,:,0] = start
    out[0,:,1] = 1.
    # State per angle = (y, dy/dy0, dy/dc0, ..., dy/dcD)
    k = np.empty((5,p+2))
    y = np.empty(p+2)
    for i in range(1,nt):
        dt = time[i]-time[0 if count else i-1]
        nstep = count if count else max(int(np.ceil(abs(dt)/step)),1)
        h = dt/nstep
        for a in range(m):
            for j in range(p+2):
                y[j] = out[0 if count else i-1,a,j]
            for t in range(nstep):
                for j in range(p+2):
                    k[0,j]=0.
                for s in range(1,5):
                    b = 0.5*h if s<4 else h
                    z = y[0]+b*k[s-1,0]
                    if not np.isfinite(z) or abs(z)>100. or (count and (z<-.4 or z>1.8)):
                        return out, False
                    f, df = c[p-1], 0.
                    for l in range(p-2,-1,-1):
                        df = df*z + f
                        f = f*z+c[l]
                    k[s,0] = f
                    k[s,1] = df*(y[1]+b*k[s-1,1])
                    zpow=1.
                    for j in range(2,p+2):
                        k[s,j]=df*(y[j]+b*k[s-1,j])+zpow
                        zpow *= z
                for j in range(p+2):
                    y[j] += (h/6.)*(k[1,j]+2*k[2,j]+2*k[3,j]+k[4,j])
                if count and not (-.4 <= y[0] <= 1.8):
                    return out, False
            for j in range(p+2):
                out[i,a,j]=y[j]
    return out, np.all(np.isfinite(out))


def check():
    from scipy.integrate import solve_ivp
    start = np.array([0.024,0.23,0.41,0.58])
    time = np.array([0.,0.13,0.44,0.54,0.81,1.76])
    stats = []
    for c in [np.array([0.,.74,0.,0.]),np.array([0.,-.4,2.,-3.]),
              np.array([0.,-.5,1.2,-2.5,1.7])]:
        def rhs(_, y):
            return np.polynomial.polynomial.polyval(y,c)
        ref = solve_ivp(rhs,[time[0],time[-1]],start,t_eval=time,method="DOP853",
                        rtol=1e-13,atol=1e-14).y.T
        vals,ok = evolve(start,time,c,.015)
        assert ok
        err_y = np.max(abs(vals[:,:,0]-ref))
        err_j=0.
        for j in range(1,len(c)+2):
            h=1e-6
            dx = np.eye(1,len(c),j-2)[0]*h
            dy = h if j==1 else 0.
            a = evolve(start+dy,time,c+dx,.015)[0][:,:,0]
            b = evolve(start-dy,time,c-dx,.015)[0][:,:,0]
            err_j = max(err_j, np.max(abs((a-b)/(2*h)-vals[:,:,j])))
        stats.append(dict(c=c.tolist(),max_abs_DOP853=float(err_y),
                          max_abs_jac_finite_diff=float(err_j)))
        assert err_y<2e-9 and err_j<1e-7
    return stats


if __name__=='__main__':
    print(check())

@njit(cache=False)
def grid_trajectories(grid, times, c):
    # Independent scalar version without sensitivities, used for starts only.
    a = np.empty((len(times),len(grid)))
    for j in range(len(grid)):
        for i,t in enumerate(times):
            h=t/24.
            y=grid[j]
            for k in range(24):
                f=0.
                r=0.
                for l in range(4):
                    z=y+(h if l==3 else h/2)*f
                    if z<-.4 or z>1.8:
                        r=np.nan
                        break
                    f=(((c[4]*z+c[3])*z+c[2])*z+c[1])*z
                    r+=(1 if (l==0 or l==3) else 2)*f
                y+=h/6*r
                if not -.4<=y<=1.8:
                    y=np.nan
                    break
            a[i,j]=y
    return a

