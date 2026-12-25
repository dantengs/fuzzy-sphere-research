#include "io.hpp"
#include "observables.cpp"  // profile the production-private Wick class in this TU
#include <cfenv>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

extern "C" int dqcp_v2_layer(int,int,const double*,std::size_t,const double*,
                             const double*,double,double,double*) noexcept;

namespace dqcp {
template<class F>
double us(int count, F f) {
    using Clock = std::chrono::steady_clock;
    auto begin = Clock::now();
    for (int i=0;i<count;++i) f();
    return std::chrono::duration<double,std::micro>(Clock::now()-begin).count() / count;
}

void run(char** argv) {
    check(std::fesetround(FE_TONEAREST)==0,"wrong rounding mode");
    auto in=read_arrays(argv[1]);
    auto c=configuration(in);
    check(c.n==5 && c.g==1 && c.slices==200 && c.dt==.04 && c.pairs.size()==12 &&
          c.relatives==std::vector<int>{0,2,4} && c.max_condition==1e10 &&
          c.max_residual==1e-11 && c.dd_threshold==400,"unexpected model");
    for (int i=0;i<12;++i) check(c.pairs[i]==std::make_pair(100-i,100+i),"unexpected cuts");
    transport::blas.init(argv[3]);
    auto fields=read_arrays(argv[2]).get<double>("fields",{200,size_t(c.width)});
    auto u=in.get<Z>("u_hat",{45,5});
    auto rho=in.get<double>("rho",{45});
    Vec layers(200*100);
    check(dqcp_v2_layer(5,200,fields.data(),c.width,reinterpret_cast<const double*>(u.data()),
                  rho.data(),1.,.04,reinterpret_cast<double*>(layers.data()))==0,"layer");
    Observables obs(c,in);
    SamplingProfile profile;
    Greens g;
    { SamplingScope scope(profile); g=greens(c,layers); }
    Measurement m=obs.measure(g);
    if (std::string(argv[4])!="-") {
        std::ofstream file(argv[4],std::ios::binary);
        auto save=[&](const Vec& x){file.write(reinterpret_cast<const char*>(x.data()),x.size()*sizeof(Z));};
        save(layers); save(g.packed); save(g.middle);
        save(m.singlet_one); save(m.singlet_two); save(m.components); save(m.spin);
        save(m.spin_one); save(m.structure); save({m.energy,m.m2});
        file.close();
        check(file.good(),"result write");
    }
    std::cout<<std::setprecision(17)<<"{\"profile\":"<<profile.json()
             <<",\"promoted\":"<<int(g.promoted)<<",\"refined\":"<<m.refined
             <<",\"condition\":"<<g.condition<<",\"spread\":"<<g.spread
             <<",\"qr_residual\":"<<g.qr_residual<<",\"projector_residual\":"<<g.projector_residual;
    if (std::string(argv[5])=="time") {
        auto row=in.get<int32_t>("op_row",{21,10});
        auto value=in.get<double>("op_value",{21,10});
        auto w=in.get<double>("w_anti",{3,9,5});
        Vec raw(12*25),late(3),early(3),two(12*9);
        size_t refined{};
        auto spin=[&](){check(!dqcp_v2_spin(10,12,g.packed.data(),row.data(),value.data(),
                                           raw.data(),1,&refined),"spin");};
        auto wick=[&](){
            Wick op(5,3,w.data());
            for(int i=0;i<12;++i)
                op.pair(g.packed.data()+400*i,early.data(),late.data(),two.data()+9*i);
        };
        volatile double guard{};
        auto green=[&](){auto x=greens(c,layers);guard=x.condition;};
        auto measure=[&](){auto x=obs.measure(g);guard=x.singlet_two.back().real();};
        auto both=[&](){auto x=obs.measure(greens(c,layers));guard=x.singlet_two.back().real();};
        for (int i=0;i<2;++i) {both();spin();wick();}
        double gt=us(12,green),mt=us(48,measure),st=us(48,spin),wt=us(48,wick),bt=us(12,both);
        check(std::isfinite(guard+two[0].real()+raw[0].real()),"invalid benchmark");
        std::cout<<",\"us\":{\"green\":"<<gt<<",\"obs\":"<<mt<<",\"spin\":"<<st
                 <<",\"wick\":"<<wt<<",\"both\":"<<bt<<"}";
    }
    // VmHWM is specific to this executable. Child getrusage can inherit a
    // peak from a large Python parent during fork, before exec.
    std::ifstream status("/proc/self/status");
    std::string line;
    size_t rss=0;
    while (std::getline(status,line))
        if (line.rfind("VmHWM:",0)==0) std::istringstream(line.substr(6))>>rss;
    check(rss>0,"VmHWM");
    std::cout<<",\"rss_kib\":"<<rss<<"}\n";
}
}
int main(int argc,char** argv) {
    if(argc!=6)return 2;
    try {dqcp::run(argv);return 0;}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
