// Reconstruct selected measurement fields from committed decisions. No layer
// generation, Metropolis evaluation or BLAS is involved in this replay.
#include "io.hpp"
#include "rng.hpp"
#include <cfenv>
#include <cstdio>
#include <iostream>

#ifdef __FAST_MATH__
#error "Field replay requires IEEE floating-point semantics."
#endif

namespace {
using namespace dqcp;

void reconstruct(const Inputs& in,const Inputs& trajectory,std::FILE* output) {
    const Config c=configuration(in);
    const size_t sweeps=c.total(), length=c.slices, width=c.width, measurements=3*c.block_length;
    const auto accept=trajectory.get<uint8_t>("accepted",{sweeps,length});
    const auto jump=trajectory.get<uint8_t>("collective_accept",{sweeps});
    const auto steps=trajectory.get<double>("slice_steps",{sweeps});
    const auto jumps=trajectory.get<double>("collective_step",{sweeps});
    const auto words=trajectory.get<uint64_t>("rng_words",{sweeps,4});
    const auto indices=trajectory.get<int32_t>("indices",{trajectory.arrays.at("indices").shape.at(0)});
    std::vector<uint8_t> hashes;
    if (trajectory.arrays.count("field_sha256"))
        hashes=trajectory.get<uint8_t>("field_sha256",{measurements,32});
    for (size_t k=0;k<indices.size();++k)
        check(indices[k]>=0 && size_t(indices[k])<measurements && (!k || indices[k]>indices[k-1]),
              "measurement indices must be strictly increasing and in range");
    check(*std::max_element(accept.begin(),accept.end())<=1,"invalid local acceptance mask");

    const auto initial=in.get<uint64_t>("rng_state",{4});
    Pcg64 rng({initial[0],initial[1],initial[2],initial[3]});
    std::vector<double> fields(elements({length,width})), shift(width);
    if (!c.zeros) for (auto& x:fields) x=rng.normal();
    const double inv=1./std::sqrt(double(length));
    size_t selected=0, measurement=0;
    for (size_t i=0;i<sweeps;++i) {
        // Stored steps are post-adaptation. Rejected proposals still consume
        // all their draws. A discarded attempt never advances the stream.
        const double step=i ? steps[i-1] : c.step;
        const double collective=i ? jumps[i-1] : c.collective_step;
        check(0.<steps[i] && steps[i]<1. && jumps[i]>=0. && jumps[i]<1. &&
              (jumps[i]==0.)==(c.collective_step==0.) && jump[i]<=1 &&
              (collective>0. || !jump[i]),"invalid pCN trajectory controls");
        const double retained=std::sqrt(1.-step*step);
        for (size_t t=0;t<length;++t) {
            const bool take=accept[i*length+t];
            for (size_t f=0;f<width;++f) {
                const double noise=rng.normal();
                auto& x=fields[t*width+f];
                if (take) x=retained*x+step*noise;
            }
            rng.uniform();
        }
        if (collective>0.) {
            const double keep=std::sqrt(1.-collective*collective);
            std::fill(shift.begin(),shift.end(),0.);
            if (jump[i]) for (size_t t=0;t<length;++t)
                for (size_t f=0;f<width;++f) shift[f]+=fields[t*width+f];
            for (auto& value:shift) {
                const double old=value*inv;
                const double proposed=keep*old+collective*rng.normal();
                value=(proposed-old)*inv;
            }
            rng.uniform();
            if (jump[i]) for (size_t t=0;t<length;++t)
                for (size_t f=0;f<width;++f) fields[t*width+f]+=shift[f];
        }
        const auto state=rng.words();
        check(std::equal(state.begin(),state.end(),words.begin()+4*i),
              "PCG64 mismatch at sweep "+std::to_string(i));
        const int j=int(i)+1-c.warmup;
        if (j<=0 || j%c.measure_every) continue;
        if (!hashes.empty()) {
            const auto digest=field_digest(fields);
            check(std::equal(digest.begin(),digest.end(),hashes.begin()+32*measurement),
                  "field SHA-256 mismatch at measurement "+std::to_string(measurement));
        }
        if (selected<indices.size() && size_t(indices[selected])==measurement) {
            // read_arrays already requires a little-endian host and 8-byte doubles.
            check(std::fwrite(fields.data(),sizeof(double),fields.size(),output)==fields.size(),
                  "field output write failed");
            ++selected;
        }
        ++measurement;
    }
    check(selected==indices.size() && measurement==measurements,"incomplete replay");
}
} // namespace

int main(int argc,char** argv) {
    try {
        const bool streaming=argc==5 && std::string(argv[3])=="--stdout" && std::string(argv[4])=="-";
        dqcp::check(argc==4 || streaming,
                    "usage: dqcp_cpu_fields INPUT.bin TRAJECTORY.bin OUTPUT.bin | --stdout -");
        dqcp::check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
        const auto in=dqcp::read_arrays(argv[1]), trajectory=dqcp::read_arrays(argv[2]);
        dqcp::check(streaming || std::string(argv[3])!="--stdout","missing stdout marker");
        auto* output=streaming ? stdout : std::fopen(argv[3],"wbx");
        dqcp::check(output!=nullptr,"cannot exclusively create field output");
        try {
            reconstruct(in,trajectory,output);
            const int status=streaming ? std::fflush(output) : std::fclose(output);
            output=nullptr;
            dqcp::check(status==0,"field output close failed");
        } catch (...) {
            if (!streaming) {
                if (output) std::fclose(output);
                std::remove(argv[3]);
            }
            throw;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
