#pragma once
#include "cuda_common.cuh"
#include "blocked_la.cuh"
#include <curand_kernel.h>

namespace dqcuda {
constexpr int threads=128;
using Philox=curandStatePhilox4_32_10_t;

__global__ void seeds_kernel(Philox* states,unsigned long long seed,unsigned long long offset) {
    const unsigned long long chain=offset+blockIdx.x;
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    curand_init(seed,chain*blockDim.x+threadIdx.x,0,&states[i]);
}
__global__ void draws_kernel(int nf,Philox* states,double* normals,double* uniforms) {
    const size_t lane=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    Philox state=states[lane];
    for (int j=threadIdx.x;j<nf;j+=blockDim.x)
        normals[size_t(blockIdx.x)*nf+j]=curand_normal_double(&state);
    if (threadIdx.x==0 && uniforms) uniforms[blockIdx.x]=1.-curand_uniform_double(&state);
    states[lane]=state;
}
__global__ void trial_kernel(int n,int spin,Z* trial) {
    const int d=2*n;
    for (int k=threadIdx.x;k<d*n;k+=blockDim.x)
        trial[size_t(blockIdx.x)*d*n+k]=z(k%d==2*(k/d)+spin?1.:0.);
}
// Batch-major physical matrices, column-major entries. A Python rotation
// has C-order entries and is shared by all chains.
__global__ void layer_batch(int d,int chains,const Z* a,Z* out,bool adj,bool host_order,
                            bool broadcast) {
    size_t off=broadcast?0:size_t(blockIdx.x%chains)*d*d;
    for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
        int t=(k%d)*d+k/d;
        Z v=a[off+((adj!=host_order)?t:k)];
        out[size_t(blockIdx.x)*d*d+k]=adj?conjz(v):v;
    }
}
__global__ void snapshot_cut(int count,size_t entries,const Z* q,Z* dest,const double* scalars,
                             double* radius,double* volume) {
    size_t idx=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (idx<entries) dest[idx]=q[idx];
    if (idx<size_t(count)) {radius[idx]=scalars[8*idx];volume[idx]=scalars[8*idx+1];}
}
__global__ void set_sweep_kernel(int value,int* sweep) { *sweep=value; }
__global__ void slice_meta(int count,int slice,int* slot,bool before,double constant,
                           const double* scalars,const double* bare_vol,const double* branch1,
                           const double* branch2,const double* bare_rad,const double* rad1,
                           const double* rad2,double* left_rad,double* right_rad,double* pref,DeviceError* err) {
    int chain=blockIdx.x*blockDim.x+threadIdx.x,term=blockIdx.y;
    if (chain>=count) return;
    if (!chain && !term) {
        if (err->code && err->slice==-2) err->slice=*slot;
        *slot=slice;
    }
    size_t item=size_t(term)*count+chain,live=before?chain:item;
    left_rad[item]=(term==0?bare_rad:term==1?rad1:rad2)[chain];
    right_rad[item]=scalars[8*live];
    if (term) {
        double branch=before?(term==1?branch1:branch2)[chain]:scalars[8*live+1];
        double bare=before?bare_vol[chain]:scalars[8*size_t(chain)+1];
        pref[item-count]=__dadd_rn(__dmul_rn(2.,__dsub_rn(branch,bare)),constant);
    }
}
__global__ void propose_kernel(DeviceError* e,int nf,int t,bool mala,const double* step,
                               const double* field,const double* gaussian,const double* drift,
                               double* proposal,double* forward,const int* sweep,size_t noise_stride) {
    if (block_failed(e)) return;
    if (sweep) gaussian+=size_t(*sweep)*noise_stride;
    int c=blockIdx.x;
    const double h=step[c],v=h*h,half=.5*v;
    if (!(h>0 && isfinite(2.*v) && half>=DBL_MIN && (mala || h<=1.))) {
        if (!threadIdx.x) error(e,401,c,t,0);
        return;
    }
    for (int j=threadIdx.x;j<nf;j+=blockDim.x) {
        const size_t k=size_t(c)*nf+j;
        double f=h*gaussian[k];
        // Match the replay protocol's elementwise proposal operation order.
        double x=mala?__dadd_rn(__dadd_rn(field[k],__dmul_rn(half,drift[k])),f):
                      __dadd_rn(__dmul_rn(sqrt(fmax(0.,__dsub_rn(1.,v))),field[k]),f);
        if (!isfinite(x)) { error(e,401,c,t,j); x=0.; }
        forward[k]=f; proposal[k]=x;
    }
}
__global__ void accept_kernel(DeviceError* e,int nf,int d,int t,int length,bool mala,double shift,
                              const double* old_logs,const double* new_logs,const double* step,
                              const double* uniforms,const double* proposal,const Z* candidate,
                              const double* drift,const double* forward,double* fields,Z* layers,
                              double* count,double* weights,uint8_t* decisions,
                              const int* sweep,uint8_t* selected,Z* replicas,int copies) {
    if (block_failed(e)) return;
    int c=blockIdx.x,tid=threadIdx.x;
    if (sweep) {
        size_t offset=size_t(*sweep)*length*gridDim.x;
        uniforms+=offset;
        if (decisions) decisions+=offset;
    }
    __shared__ double prior[threads],jump[threads];
    __shared__ int accept;
    double p=0.,j=0.,v=step[c]*step[c];
    if (mala) {
        for (int i=tid;i<nf;i+=blockDim.x) {
            size_t k=size_t(c)*nf+i;
            double x=fields[k],y=proposal[k],f=forward[k];
            double rev=__dsub_rn(__dsub_rn(x,y),__dmul_rn(.5*v,drift[k]));
            p=__dadd_rn(p,__dsub_rn(__dmul_rn(x,x),__dmul_rn(y,y)));
            j=__dadd_rn(j,__dsub_rn(__dmul_rn(f,f),__dmul_rn(rev,rev)));
        }
        prior[tid]=p; jump[tid]=j;
        __syncthreads();
        for (int stride=blockDim.x/2;stride;stride/=2) {
            if (tid<stride) {prior[tid]+=prior[tid+stride]; jump[tid]+=jump[tid+stride];}
            __syncthreads();
        }
    }
    if (tid==0) {
        const double old=old_logs[2*c+1],next=new_logs[2*c+1];
        double ratio=next-old;
        if (mala) ratio=__dadd_rn(ratio,__dadd_rn(__dmul_rn(.5,prior[0]),jump[0]/(2.*v)));
        const double u=uniforms[c];
        accept=0;
        if (!(isfinite(old) && next<INFINITY && ratio<INFINITY && u>=0. && u<1.))
            error(e,402,c,t,0);
        else {
            accept=log(u)<ratio;
            if (t+1==length) {
                const double *kept=(accept?new_logs:old_logs)+2*c;
                double w=exp((kept[0]-kept[1])+shift);
                if (!(isfinite(w) && w>=DBL_MIN)) {error(e,403,c,t,0); accept=0;}
                else weights[c]=w;
            }
            count[c]+=accept;
        }
        if (decisions) decisions[c]=static_cast<uint8_t>(accept);
        if (selected) selected[c]=static_cast<uint8_t>(accept);
    }
    __syncthreads();
    if (accept) {
        for (int i=tid;i<nf;i+=blockDim.x) fields[size_t(c)*nf+i]=proposal[size_t(c)*nf+i];
    }
    if (accept || replicas) {
        for (int i=tid;i<d*d;i+=blockDim.x) {
            size_t pos=size_t(c)*d*d+i;
            Z value=accept?candidate[pos]:layers[pos];
            if (accept) layers[pos]=value;
            if (replicas) for (int term=0;term<copies;++term)
                replicas[size_t(term)*gridDim.x*d*d+pos]=value;
        }
    }
}
__global__ void audit_old_logs(DeviceError* err,int slice,int count,bool checkpoint,bool fault,
                               const double* left,const double* scalars,const uint8_t* selected,
                               const double* old_logs,const double* new_logs,double* history) {
    if (block_failed(err)) return;
    int chain=blockIdx.x*blockDim.x+threadIdx.x;
    if (chain>=count) return;
    double* prior=history+4*size_t(chain);
    double lv=left[chain],rv=scalars[8*size_t(chain)+1];
    double delta=slice?2.*(__dsub_rn(prior[2],lv)+__dsub_rn(prior[3],rv)):0.;
    for (int component=0;component<2;++component) {
        size_t idx=2*size_t(chain)+component;
        double fresh=old_logs[idx];
        double estimate=fresh;
        if (slice) {
            estimate=__dadd_rn(prior[component],delta)+(fault?1.:0.);
            double diff=__dsub_ru(fmax(estimate,fresh),fmin(estimate,fresh));
            if (!(isfinite(estimate) && isfinite(fresh) && diff<=0x1p-40))
                error(err,408,chain,slice,component);
        }
        prior[component]=selected[chain]?new_logs[idx]:(checkpoint?fresh:estimate);
    }
    prior[2]=lv;prior[3]=rv;
}
__global__ void tune_kernel(int chains,int length,int sweep,bool recorded,bool adapt,bool mala,
                            double* step,const double* count,double* history,double* accepts) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j>=chains) return;
    if (recorded) accepts[j]+=count[j];
    if (adapt) {
        double target=mala?.57:.45;
        double next=exp(log(step[j])+(.35/sqrt(sweep+4.))*(count[j]/length-target));
        step[j]=fmax(.03,fmin(mala?2.5:.995,next));
    }
    if (history) history[j]=step[j];
}
__global__ void adjoint_kernel(int m,int n,const Z* a,Z* out) {
    size_t off=size_t(blockIdx.x)*m*n;
    for (int k=threadIdx.x;k<m*n;k+=blockDim.x)
        out[off+k]=conjz(a[off+(k%n)*m+k/n]);
}
__global__ void dual_kernel(DeviceError* e,int d,int t,const Z* a,Z* out,bool complement,
                            const Z* second=nullptr,Z* second_out=nullptr) {
    if (blockIdx.y) {a=second;out=second_out;}
    size_t off=size_t(blockIdx.x)*d*d;
    for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
        int r=k%d,c=k/d;
        Z b=scale(conjz(a[off+r*d+c]),(r^c)&1?-1.:1.);
        if (!finite_z(b)) {error(e,407,blockIdx.x,t,k);b=z(0);}
        out[off+k]=complement?sub(z(r==c?1.:0.),b):b;
    }
}
__global__ void ones_kernel(int count,double* out) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j<count) out[j]=1.;
}
__global__ void add_volume_kernel(int count,const double* l,const double* r,double* logdet) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<count) logdet[j]=(l[j]+r[j])+logdet[j];
}
__global__ void cross_kernel(DeviceError* e,int count,int n,int length,const double* logd,double* maxerr) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j>=count) return;
    double start=logd[j],mid=logd[count+j],end=logd[2*count+j];
    // Round the error outward and the acceptance threshold inward.
    double diff=fmax(__dsub_ru(fmax(mid,start),fmin(mid,start)),
                     __dsub_ru(fmax(mid,end),fmin(mid,end)));
    double tol=fmin(.01,__dmul_rd(64.*DBL_EPSILON,__dadd_rd(__dmul_rd(double(n),double(length)),fabs(mid))));
    if (!(isfinite(start)&&isfinite(mid)&&isfinite(end)&&diff<=tol)) error(e,404,j,length/2,0);
    maxerr[j]=fmax(maxerr[j],diff);
}
__global__ void idempotency_kernel(DeviceError* e,int d,int t,const Z* rho,const Z* sq,double* maxerr) {
    __shared__ double values[threads];
    double val=0.;
    for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
        size_t i=size_t(blockIdx.x)*d*d+k;
        Z a=rho[i],b=sq[i];
        double err=INFINITY;
        if (finite_z(a) && finite_z(b))
            err=abs_upper(z(__dsub_ru(fmax(a.x,b.x),fmin(a.x,b.x)),
                            __dsub_ru(fmax(a.y,b.y),fmin(a.y,b.y))));
        if (!(err<=1.e-7)) error(e,405,blockIdx.x,t,k);
        val=fmax(val,err);
    }
    values[threadIdx.x]=val;
    __syncthreads();
    for (int s=blockDim.x/2;s;s/=2) {
        if(int(threadIdx.x)<s) values[threadIdx.x]=fmax(values[threadIdx.x],values[threadIdx.x+s]);
        __syncthreads();
    }
    if (!threadIdx.x) maxerr[blockIdx.x]=fmax(maxerr[blockIdx.x],values[0]);
}
__global__ void backward_solve(DeviceError* e,int n,const Z* up,const Z* down,
                               Z* xu,Z* xd,int cut) {
    if (block_failed(e)) return;
    const int c=blockIdx.x;
    const Z* upper=(blockIdx.y?down:up)+size_t(c)*n*n;
    Z* rhs=(blockIdx.y?xd:xu)+size_t(c)*n*n*2;
    for (int col=threadIdx.x;col<2*n;col+=blockDim.x) {
        Z* x=rhs+col*n;
        for (int r=n-1;r>=0;--r) {
            Z v=x[r];
            for (int j=r+1;j<n;++j) v=sub(v,mul(upper[j*n+r],x[j]));
            Z diag=upper[r*n+r];
            if (!(absv(diag)>0. && finite_z(diag))) { error(e,406,c,cut,r); break; }
            v=cuCdiv(v,diag);
            if (!finite_z(v)) { error(e,406,c,cut,r); break; }
            x[r]=v;
        }
    }
}
constexpr int solve_tile_cols=32;
__global__ void backward_solve_panel(DeviceError* err,int n,const Z* up,const Z* down,
                                     Z* xu,Z* xd,int first_cut,int count) {
    if (block_failed(err)) return;
    int chain=blockIdx.x,first=blockIdx.z*solve_tile_cols,cols=min(solve_tile_cols,2*n-first);
    Z* rhs=(blockIdx.y?xd:xu)+(size_t(chain)*2*n+first)*n;
    extern __shared__ Z staged[];
    Z* panel=staged+cols*n;
    for(int idx=threadIdx.x;idx<cols*n;idx+=blockDim.x) staged[idx]=rhs[idx];
    for(int step=count-1;step>=0;--step) {
        int cut=first_cut+step;
        const Z* upper=(blockIdx.y?down:up)+(size_t(step)*gridDim.x+chain)*n*n;
        bool invalid=false;
        for(int row=threadIdx.x;row<n;row+=blockDim.x) {
            Z diag=upper[row*n+row];
            if (!(finite_z(diag) && absv(diag)>0.)) {
                error(err,406,chain,cut,row);
                invalid=true;
            }
        }
        if (__syncthreads_or(invalid)) return;
        for(int start=((n-1)/8)*8;start>=0;start-=8) {
            int width=min(8,n-start);
            for(int idx=threadIdx.x;idx<n*width;idx+=blockDim.x)
                panel[idx]=upper[start*n+idx];
            __syncthreads();
            panel_triangular<true>(n,width,cols,panel+start,staged+start);
            if (start) panel_update(n,start,cols,width,panel,staged+start,staged);
        }
        for(int idx=threadIdx.x;idx<n*cols;idx+=blockDim.x) {
            if (!finite_z(staged[idx])) {
                error(err,406,chain,cut,idx%n);
                invalid=true;
            }
        }
        if (__syncthreads_or(invalid)) return;
    }
    for(int idx=threadIdx.x;idx<cols*n;idx+=blockDim.x) rhs[idx]=staged[idx];
}
inline void solve_pair(Context& c,int n,int batch,const Z* up,const Z* down,Z* xu,Z* xd,
                       int first,int count,bool panel) {
    size_t stride=size_t(batch)*n*n;
    while(count) {
        int span=panel?std::min(8,count):1;
        count-=span;
        size_t off=size_t(count)*stride;
        if (panel) {
            size_t bytes=sizeof(Z)*n*(solve_tile_cols+8);
            backward_solve_panel<<<dim3(batch,2,(2*n+solve_tile_cols-1)/solve_tile_cols),128,bytes,c.stream>>>(
                c.err,n,up+off,down+off,xu,xd,first+count,span);
        } else {
            backward_solve<<<dim3(batch,2),128,0,c.stream>>>(c.err,n,up+off,down+off,xu,xd,first+count);
        }
        launch_check();
    }
}
}
