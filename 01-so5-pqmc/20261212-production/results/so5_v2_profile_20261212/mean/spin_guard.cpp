// Second-stage guard for cancellation in the four Wick traces.
// Only the tensor result is overwritten. Binary64 input, extended-precision products.
#define spin_probe ordinary_spin
#include "../spin_probe.cpp"
#undef spin_probe
#include <limits>
static_assert(std::numeric_limits<long double>::digits>=64,"extended mantissa required");
using W = std::complex<long double>;
static unsigned long long checked=0, refined=0;
extern "C" unsigned long long count_rows(int high) { return high ? refined : checked; }

template<int d>
void check_tensors(const Z* g,const int* row,const double* val,Z* output) {
    constexpr int size=d*d;
    // The Frobenius norm to the fourth power gives the scale of quartic traces.
    // This ratio is a trigger, not a certified forward error bound.
    double norm2=0.;
    for(int i=0;i<size;++i) norm2+=std::norm(g[i]);
    ++checked;
    double smallest=std::numeric_limits<double>::max();
    for(int k=18;k<22;++k) smallest=std::min(smallest,std::abs(output[k]));
    smallest=std::min(smallest,std::abs((output[19]+output[20]+output[21])/3.));
    if(norm2*norm2<=4096.*std::max(1.,smallest)) return;
    ++refined;
    std::array<W,size> x,u,y;
    long double tr=0;
    for(int i=0;i<size;++i) {
        x[i]=W(sign(i/d)*g[i]);
        tr+=std::norm(x[i]);
    }
    for(int i=0;i<d;++i) for(int j=0;j<=i;++j) {
        W sum{};
        for(int k=0;k<d;++k) sum+=x[i*d+k]*std::conj(x[j*d+k]);
        u[i*d+j]=sum;
        u[j*d+i]=std::conj(sum);
    }
    for(int i=0;i<d;++i) for(int j=0;j<d;++j) {
        W sum{};
        for(int k=0;k<d;++k) sum+=u[i*d+k]*x[k*d+j];
        y[i*d+j]=sum;
    }
    for(int k=17;k<21;++k) {
        auto r=row+d*k;
        auto v=val+d*k;
        W f{},xc{},cx{},fxy{},fyx{};
        for(int i=0;i<d;++i) for(int j=0;j<d;++j) {
            int s=r[i]*d+r[j],ij=i*d+j;
            long double a=v[i],b=v[j];
            W conjx=std::conj(x[ij]);
            f+=a*b*x[s]*conjx;
            xc+=b*x[i*d+r[j]]*conjx;
            cx+=a*x[r[i]*d+j]*conjx;
            fxy+=a*b*x[s]*std::conj(y[ij]);
            fyx+=a*b*y[s]*conjx;
        }
        output[k+1]=Z(tr*f+xc*cx-fxy-fyx);
    }
}
extern "C" int spin_probe(int d, std::size_t count, const Z* input, const int* row,
                          const double* val, Z* output) {
    int rc=ordinary_spin(d,count,input,row,val,output);
    if(rc) return rc;
    for(std::size_t i=0;i<count;++i) {
        const Z *g=input+(4*i+2)*d*d;
        Z *out=output+i*24;
        switch(d) {
            case 4: check_tensors<4>(g,row,val,out); break;
            case 6: check_tensors<6>(g,row,val,out); break;
            case 8: check_tensors<8>(g,row,val,out); break;
            case 16: check_tensors<16>(g,row,val,out); break;
            case 24: check_tensors<24>(g,row,val,out); break;
            default: return 1;
        }
        for(int k=18;k<22;++k)
            if(!std::isfinite(out[k].real()) || !std::isfinite(out[k].imag())) return 4;
    }
    return 0;
}
