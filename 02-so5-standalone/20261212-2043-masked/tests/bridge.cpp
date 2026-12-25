// Replay archived post-collective fields with the actual production function.
#include "sampler.hpp"
#include "blas_lapack.hpp"
#include "io.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) {
    using namespace dqcp;
    try {
        check(argc==3,"usage: bridge FIXTURE OPENBLAS");
        transport::blas.init(argv[2]);
        auto in=read_arrays(argv[1]);
        // Only this read-only fixed-field test adapts the pinned v2 fixture.
        // Never treat its old run ID as the identity of a runnable v3 chain.
        if (in.arrays.at("integers").shape==Shape{8}) {
            auto ints=in.get<int>("integers",{8});
            ints.push_back(implementation_revision);
            in.put<int>("integers",ints,{9});
        }
        auto c=configuration(in);
        auto count=in.arrays.at("sweeps").shape.at(0);
        auto indices=in.get<int>("sweeps",{count});
        auto fields=in.get<double>("fields",{count,size_t(c.slices),size_t(c.width)});
        auto target=in.get<double>("target",{count});
        auto weight=in.get<double>("weight",{count});
        Sampler sampler(c,in);
        const auto m=size_t(c.slices)*c.width;
        size_t exact=0;
        double worst=0;
        for(size_t i=0;i<count;++i){
            auto a=fields.begin()+i*m;
            auto [t,w]=sampler.evaluate_field(std::vector<double>(a,a+m));
            if(t==target[i] && w==weight[i])++exact;
            double error=std::max(std::abs(w-weight[i]),std::abs(t-target[i])/std::max(1.,std::abs(target[i])));
            if(error>64*std::numeric_limits<double>::epsilon())
                std::cerr<<"bridge mismatch at sweep "<<indices[i]<<'\n';
            worst=std::max(worst,error);
        }
        bool ok=worst<=64*std::numeric_limits<double>::epsilon();
        std::cout<<std::setprecision(17)<<"{\"fields\":"<<count<<",\"exact\":"<<exact
                 <<",\"max_scaled\":"<<worst<<",\"fixture_sha256\":\""<<hash_file(argv[1])
                 <<"\",\"passed\":"<<std::boolalpha<<ok<<"}\n";
        return ok?0:1;
    } catch(const std::exception& e){
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
