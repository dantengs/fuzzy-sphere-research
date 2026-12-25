#pragma once
#include "cuda_common.cuh"
#include <cstdlib>

namespace dqcuda {
class SliceGraphs {
    std::vector<cudaGraphExec_t> executable;
public:
    SliceGraphs(int n,int sweeps,bool disabled=false) {
        if (disabled) return;
        const char* setting=std::getenv("DQCUDA_GRAPHS");
        bool enabled=setting?std::strcmp(setting,"0")!=0:n<=16;
        if (enabled && (setting || sweeps>1)) executable.resize(2,nullptr);
    }
    bool enabled() const {return !executable.empty();}
    SliceGraphs(const SliceGraphs&)=delete;
    SliceGraphs& operator=(const SliceGraphs&)=delete;
    ~SliceGraphs() {
        for (auto exec:executable) if (exec) cudaGraphExecDestroy(exec);
    }
    template<class Body> void run(Context& c,bool second_half,Body body) {
        if (executable.empty()) { body(); return; }
        auto& exec=executable[second_half];
        if (!exec) {
            cudaGraph_t graph=nullptr;
            cuda_check(cudaStreamBeginCapture(c.stream,cudaStreamCaptureModeThreadLocal));
            try {
                body();
            } catch (...) {
                cudaStreamEndCapture(c.stream,&graph);
                if (graph) cudaGraphDestroy(graph);
                throw;
            }
            cudaError_t capture=cudaStreamEndCapture(c.stream,&graph);
            if (capture!=cudaSuccess) {
                if (graph) cudaGraphDestroy(graph);
                cuda_check(capture);
            }
            cudaError_t built=cudaGraphInstantiateWithFlags(&exec,graph,0);
            cudaGraphDestroy(graph);
            cuda_check(built);
        }
        cuda_check(cudaGraphLaunch(exec,c.stream));
    }
};
}
