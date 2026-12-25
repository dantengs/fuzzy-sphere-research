#include "io.hpp"
#include "sampler.hpp"
#include "blas_lapack.hpp"
#include <cfenv>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace dqcp;
using transport::Matrix;

// Linker wrapper observes production outputs; it never changes a decision.
static std::ofstream trace;
static bool capture=false;
template<class T> void record(const T* p,size_t count) {
    if (capture) trace.write(reinterpret_cast<const char*>(p),count*sizeof(T));
}
#define LOCAL_ARGS int n,int slices,int chains,int branches,int shared,double cond,double delta, \
    const Z* old,const Z* proposed,const Z* trial,const Z* rotations,const Z* b0,const Z* b1,const Z* b2, \
    const double* l0,const double* l1,const double* l2,const double* logu,unsigned char* accept, \
    double* targets,double* weights,unsigned char* near_mask
extern "C" int __real_dqcp_v2_local_pass(LOCAL_ARGS) noexcept;
extern "C" int __wrap_dqcp_v2_local_pass(LOCAL_ARGS) noexcept {
    int rc=__real_dqcp_v2_local_pass(n,slices,chains,branches,shared,cond,delta,old,proposed,trial,
             rotations,b0,b1,b2,l0,l1,l2,logu,accept,targets,weights,near_mask);
    if (!rc && capture) {
        const auto k=size_t(slices)*chains;
        record(accept,k); record(targets,k); record(weights,k); record(near_mask,k);
    }
    return rc;
}
#undef LOCAL_ARGS

#ifdef DQCP_OVERLAP_AUDIT
template<class I> void matrix_checks() {
    transport::Lapack<I> lap(10,5);
    const double floor=640*std::numeric_limits<double>::epsilon();
    Matrix eye(5,5);
    for(int i=0;i<5;++i) eye(i,i)=1.;
    auto compare=[&](Matrix a, bool expect_pass, bool expect_screen, double f, double limit) {
        Matrix orig=a;
        auto prev=transport::overlap_audit;
        bool old_ok=true,new_ok=true;
        double old=0,now=0;
        try {lap.condition(orig,f,limit);old=lap.log_abs_det(orig);}
        catch(const std::runtime_error&) {old_ok=false;}
        try {now=lap.local_log_abs_det(a,f,limit);}
        catch(const std::runtime_error&) {new_ok=false;}
        check(old_ok==new_ok && old_ok==expect_pass,"different SVD gate decision");
        check(!old_ok || !std::memcmp(&old,&now,sizeof(old)),"logdet changed");
        check(transport::overlap_audit.passed-prev.passed==size_t(expect_screen),"screen path");
    };
    compare(eye,true,true,floor,1e10);
    Matrix p(5,5);
    for(int i=0;i<5;++i) p((i+1)%5,i)=Z(0,.75);
    compare(p,true,true,floor,1e10);
    Matrix z=eye;
    z(0,0)=.1; z(1,0)=Z(.6,.2); z(0,1)=Z(.3,-.6); z(1,1)=.25;
    compare(z,true,true,floor,1e10);
    for (auto d : {0.,0x1p-52,0x1p-40,0x1p-28,0x1p-17,0x1p-15,1.}) {
        z=eye; z(4,4)=d;
        compare(z,d>floor && d>=1e-10,d>=0x1p-16,floor,1e10);
    }
    z=eye; z(0,0)=.5;
    compare(z,true,false,floor,3);
    compare(z,false,false,floor,1.5);
    compare(z,false,false,.6,1e10);
    z=eye; z(0,0)=32.;
    compare(z,true,false,floor,1e10);
    z=eye; z(0,0)=std::numeric_limits<double>::quiet_NaN();
    compare(z,false,false,floor,1e10);
    I ipiv[]={1,2,3,4,5};
    auto certificate=[&](const Matrix& lu) {
        double a=lap.template certify_factors<0>(eye,lu,ipiv);
        double b=lap.template certify_factors<5>(eye,lu,ipiv);
        check(a==b,"generic/specialized disagreement");
        return a;
    };
    check(certificate(eye)==.25,"identity pivoting");
    z=eye;z(4,0)=.001;
    check(certificate(z)==0,"bad factor passed");
    ipiv[0]=2; check(certificate(eye)==0,"wrong permutation passed");
    ipiv[0]=0; check(certificate(eye)==0,"invalid pivot passed");
    check(transport::overlap_audit.mismatched==0,"shadow validation");
    transport::overlap_audit={};
}
#endif

static bool same(double a,double b) {return !std::memcmp(&a,&b,sizeof(double));}

struct Archive {
    std::vector<uint8_t> accept,jump,mid,hash;
    std::vector<uint64_t> words;
    std::vector<double> step,collective,log,weight;
    int cut;
    bool ordinary;
    explicit Archive(const Inputs& in)
        : accept(in.get<uint8_t>("accepted",{1600,200})),jump(in.get<uint8_t>("collective_accept",{1600})),
          mid(in.get<uint8_t>("weight_midpoint",{1600})),hash(in.get<uint8_t>("field_sha256",{288,32})),
          words(in.get<uint64_t>("rng_words",{1600,4})),step(in.get<double>("slice_steps",{1600})),
          collective(in.get<double>("collective_step",{1600})),log(in.get<double>("target",{1600})),
          weight(in.get<double>("reweight",{1600})),cut(in.get<int32_t>("cut",{1})[0]),
          ordinary(in.get<int32_t>("ordinary",{1})[0]!=0) {
        check(cut>=1024 && cut%2==0 && cut<=1598 && ordinary==(cut==1024),"invalid starting cut");
    }
    void verify_rng(Pcg64::Words w,int i) const {
        check(std::equal(w.begin(),w.end(),words.begin()+4*i),"changed RNG");
    }
    void verify_field(const std::vector<double>& x,int i) const {
        if(i+1<=1024 || (i+1)%2) return;
        auto digest=field_digest(x);
        check(std::equal(digest.begin(),digest.end(),hash.begin()+32*((i+1-1024)/2-1)),"field digest");
    }
    // Rebuild exactly the recorded prefix without invoking a sweep. Verify
    // every RNG state and every available field hash before reusing it.
    void restore(Sampler& s,const char* filename,bool create) const {
        auto& x=s.fields;
        size_t w=x.size()/200;
        if(create) {
            Pcg64 rng(s.rng_state());
            std::vector<double> shift(w);
            const double inv=1./std::sqrt(200.);
            for(int i=0;i<cut;++i) {
                const double h=i?step[i-1]:s.step, g=i?collective[i-1]:s.collective_step;
                const double a=std::sqrt(1.-h*h),b=std::sqrt(1.-g*g);
                for(int t=0;t<200;++t) {
                    for(size_t j=0;j<w;++j) {
                        const double y=rng.normal();
                        if(accept[i*200+t]) x[t*w+j]=a*x[t*w+j]+h*y;
                    }
                    rng.uniform();
                }
                std::fill(shift.begin(),shift.end(),0.);
                if(jump[i]) for(int t=0;t<200;++t) for(size_t j=0;j<w;++j) shift[j]+=x[t*w+j];
                for(double& v:shift) {
                    const double old=v*inv;
                    v=((b*old+g*rng.normal())-old)*inv;
                }
                rng.uniform();
                if(jump[i]) for(int t=0;t<200;++t) for(size_t j=0;j<w;++j) x[t*w+j]+=shift[j];
                verify_rng(rng.words(),i); verify_field(x,i);
            }
            std::ofstream out(filename,std::ios::binary);
            out.write(reinterpret_cast<const char*>(x.data()),sizeof(double)*x.size());
            out.close();check(out.good(),"could not cache starting field");
        } else {
            std::ifstream f(filename,std::ios::binary);
            f.read(reinterpret_cast<char*>(x.data()),sizeof(double)*x.size());
            check(f.good() && f.peek()==EOF,"cached field shape");
            verify_field(x,cut-1);
        }
        s.sweeps=cut; s.step=step[cut-1]; s.collective_step=collective[cut-1];
        s.log_target=log[cut-1]; s.reweight=weight[cut-1];
        Pcg64::Words w0;
        std::copy_n(words.data()+4*(cut-1),4,w0.begin());
        s.restore(w0);
    }
    void verify(const Sampler& s,const std::vector<uint8_t>& mask) const {
        const int i=s.sweeps-1;
        check(mask.size()==200 && std::equal(mask.begin(),mask.end(),accept.begin()+i*200),"local decisions");
        check(s.collective_accepted==jump[i] && s.weight_midpoint==mid[i],"collective decisions");
        check(same(s.step,step[i]) && same(s.collective_step,collective[i]),"step sizes");
        check(same(s.log_target,log[i]) && same(s.reweight,weight[i]),"committed weight");
        verify_rng(s.rng_state(),i); verify_field(s.fields,i);
        if(capture) {
            record(s.fields.data(),s.fields.size());record(s.layers.data(),s.layers.size());
            record(&s.reference_replays,1);record(&s.near_replays,1);
        }
    }
};

void run(char** argv) {
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    transport::blas.init(argv[3]);
    capture=std::string(argv[5])!="-";
    if(capture) trace.open(argv[5],std::ios::binary);
#ifdef DQCP_OVERLAP_AUDIT
    if(capture) transport::blas.dispatch([&](auto tag){matrix_checks<decltype(tag)>();});
#endif
    auto in=read_arrays(argv[1]);
    auto c=configuration(in);
    check(c.n==5 && c.g==1. && c.dt==.04 && c.slices==200 && c.warmup==1024 &&
          c.total()==1600 && c.measure_every==2 && c.bridge_weight==.25 &&
          c.collective_step==.25 && c.max_condition==1e10 && c.max_residual==1e-11,"model");
    Archive hist(read_arrays(argv[2]));
    Sampler s(c,in),warm=s;
    hist.restore(s,argv[4],std::string(argv[6])=="create");
    SamplingProfile profile;
    double elapsed=0;
    auto replay=[&](Sampler& path,int count) {
        for(int i=0;i<count;++i) {
            auto start=std::chrono::steady_clock::now();
            std::vector<uint8_t> mask;
            { SamplingScope scope(profile); mask=path.sweep(); }
            elapsed+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            hist.verify(path,mask);
        }
    };
    if(hist.ordinary) replay(warm,3);
    replay(s,hist.ordinary?4:2);
    if(capture) {trace.close();check(trace.good(),"trace write");}
    std::ifstream status("/proc/self/status");
    size_t rss=0; std::string line;
    while(std::getline(status,line)) if(line.rfind("VmHWM:",0)==0)
        std::istringstream(line.substr(6))>>rss;
    check(rss>0,"VmHWM");
    std::cout<<std::setprecision(17)<<"{\"profile\":"<<profile.json()
             <<",\"elapsed_s\":"<<elapsed<<",\"peak_kib\":"<<rss
             <<",\"replays\":"<<s.reference_replays+warm.reference_replays;
#ifdef DQCP_OVERLAP_AUDIT
    auto a=transport::overlap_audit;
    check(!a.mismatched && a.passed+a.fallback==size_t(hist.ordinary?7:2)*1200,"overlap count");
    check(a.checked==(DQCP_OVERLAP_SCREEN==2?a.passed:0),"shadow count");
    std::cout<<",\"passes\":"<<a.passed<<",\"fallbacks\":"<<a.fallback
             <<",\"shadow\":"<<a.checked<<",\"mismatches\":"<<a.mismatched;
#endif
    std::cout<<"}\n";
}
int main(int argc,char** argv) {
    if(argc!=7)return 2;
    try {run(argv);return 0;}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
