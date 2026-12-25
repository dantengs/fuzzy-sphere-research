#include "transfer.hpp"
#include "operators.hpp"
#include <cstdio>

using tg::Kernel;

// On failure, write a message without state contents. The Python wrapper
// supplies a 256-byte error buffer and checks each result.
extern "C" void* tg_create(int n,int spin,double dt,const double* z,const double* w,
                            int threads,int* dim,char* error) noexcept {
    try {
        Kernel* p=new Kernel(n,spin,dt,z,w,threads);
        *dim=p->layout.dim;
        return p;
    } catch (const std::exception& ex) {
        std::snprintf(error,256,"%s",ex.what());
        return nullptr;
    }
}
extern "C" void tg_free(void* p) noexcept { delete static_cast<Kernel*>(p); }

extern "C" int tg_steps(void* p,double* data,int steps,char* error) noexcept {
    try {
        static_cast<Kernel*>(p)->apply(data,steps);
        return 0;
    } catch (const std::exception& ex) {
        std::snprintf(error,256,"%s",ex.what());
        return 1;
    }
}
extern "C" int tg_operator(void* p,int mode,const double* coeff,int rows,
                          const double* x,double* y,char* error) noexcept {
    try {
        const Kernel& k=*static_cast<const Kernel*>(p);
        tg::apply_operator(k.cat,k.layout,k.threads,mode,coeff,rows,x,y);
        return 0;
    } catch (const std::exception& ex) {
        std::snprintf(error,256,"%s",ex.what());
        return 1;
    }
}
