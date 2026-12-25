// Fixed shifts form four disjoint matchings within each group of four SIMD
// packets per block. Reuse every angular image of a ket for all four bras.
static constexpr int stride=batches/matchings;
static_assert(matchings==4 && stride==16);
struct Work {
    Prepared left[matchings];
    Slater right[matchings];
};
using Group=std::array<Result,matchings*matchings>;
static void inputs(Work& w,int q,int base,const Pairs& pairs,const std::vector<History>& raw) {
    const auto [a,b]=pairs[q/(nt*levels*levels)];
    int t=(q/(levels*levels))%nt,u=(q/levels)%levels,v=q%levels;
    for(int p=0;p<matchings;++p) {
        int k=base+p*stride;
        w.left[p].state=gather(&raw[(a*batches+k)*lanes],t,u);
        reverse_phase(w.left[p].state);
        prepare(w.left[p]);
        w.right[p]=gather(&raw[(b*batches+k)*lanes],t,v);
    }
}
static Group basic_group(const Work& w,const Grid& grid) {
    Group g{};
    for(int p=0;p<matchings;++p) for(int d=0;d<matchings;++d)
        g[p*matchings+d]=projected(w.left[p],w.right[(p+d)%matchings],grid);
    return g;
}
static Group fast_group(const Work& w,const Grid& grid) {
    Group g{};
    for(int j=0;j<matchings;++j) for(const auto& node:grid) {
        Prepared r;
        r.state=rotate(w.right[j],node.rot);
        prepare(r);
        for(int p=0;p<matchings;++p) {
            int d=(j+matchings-p)%matchings;
            add(g[p*matchings+d],fast_contract(w.left[p],r),node.weight);
        }
    }
    return g;
}
static Tile fast_compute(int q,const Pairs& pairs,const Grid& grid,const std::vector<History>& raw,
                         const std::vector<Controls>& cv,const std::vector<Controls>& means) {
    const auto [a,b]=pairs[q/(nt*levels*levels)];
    int t=(q/(levels*levels))%nt,u=(q/levels)%levels,v=q%levels;
    Group done[stride];
    for(int k=0;k<stride;++k) {
        Work w;
        inputs(w,q,k,pairs,raw);
        done[k]=fast_group(w,grid);
    }
    // Restore the original p,d order for the paired residual and its control.
    Result sum{};
    for(int p=0;p<batches;++p) {
        int i=a*batches+p;
        for(int d=0;d<matchings;++d) {
            int j=b*batches+(p+d*stride)%batches;
            add(sum,done[p%stride][(p/stride)*matchings+d]);
            add(sum,control(cv[i][t][u],cv[j][t][v]),-1.);
        }
    }
    return {average(control(means[a][t][u],means[b][t][v]),lanes),
            average(sum,width*matchings)};
}
