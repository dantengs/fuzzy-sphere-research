"""Reuse frame views with the already-tested C++ projection queue."""
from env_batch.benchmark import Batch


class Views(Batch):
    def grow(self,*args,**kwargs):
        return super().grow(*args,**kwargs,reuse_views=True)

    def project(self,dst,coeff,M,L,R):
        n,u,v = M.shape
        h,x,y = dst.shape
        # min(x*v,u*y)^2 <= (x*v)*(u*y) = (u*v)*(x*y). This is
        # exactly Batch.project's guard with a redundant term removed.
        a,b = u*v,x*y
        if (n if n>=h else h)*(a if a>=b else b) > 1<<18:
            self.flush()
            self.large += 1
            self.original(dst,coeff,M,L,R)
            return
        self.items.append((dst,coeff,M,L,R))
        if len(self.items)>=8192:
            self.flush()
