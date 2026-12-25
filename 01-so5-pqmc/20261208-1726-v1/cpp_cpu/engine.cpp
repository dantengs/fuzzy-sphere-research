#include "engine.h"
#include "operators.hpp"
#include "triple_operators.hpp"
#include "xf_reduce.hpp"
#include <chrono>
#include <optional>
#ifdef DQCP_AUDIT_NEW
extern "C" size_t dq_allocation_count() noexcept;
#endif
using namespace dq;
namespace {
thread_local std::string error;
template <class F> const char *guarded(F op) {
    try {
        op();
        return nullptr;
    } catch (const std::exception &exc) {
        error = exc.what();
        return error.c_str();
    } catch (...) {
        return "unknown native exception";
    }
}
Mat load(int rows, int cols, const void *buffer) {
    auto src = static_cast<const Z *>(buffer);
    Mat out(rows, cols);
    for (int row = 0; row < rows; ++row)
        for (int col = 0; col < cols; ++col)
            out(row, col) = src[size_t(row) * cols + col];
    return out;
}
void store(const Mat &mat, void *buffer) {
    auto dst = static_cast<Z *>(buffer);
    for (int row = 0; row < mat.rows; ++row)
        for (int col = 0; col < mat.cols; ++col)
            dst[row * mat.cols + col] = mat(row, col);
}
Channels channels(const dq_tables &tbl) {
    return {tbl.n, tbl.channels, tbl.bands, static_cast<const Z *>(tbl.pauli), tbl.generator_norm};
}
Tables measurement_tables(const dq_tables &t) {
    return {t.n, t.modes, t.coupling, t.harm, t.pair, t.stress, t.cw,
            t.partner, t.group, t.quart, t.quartets, bool(t.avg)};
}
struct PairMeasurement {
    std::optional<CorrelatorEstimator> legacy;
    std::optional<PlanEstimator> planned;
    const size_t stride;
    PairMeasurement(const Tables &model, const TimeSlots &slots, const dq_operator_plan *plan)
        : stride(plan ? size_t(3) * plan->width : 60) {
        if (plan)
            planned.emplace(model, slots, *plan);
        else
            legacy.emplace(model, slots);
    }
    void reset() {
        if (planned)
            planned->reset();
        else
            legacy->reset();
    }
    void pair(int start, int end, const std::array<Mat, 8> &greens, double *out) {
        if (planned)
            planned->pair(start, end, greens, out);
        else
            legacy->pair(start, end, greens, out);
    }
};
struct TripleRequest {
    const dq_triple_plan *plan = nullptr;
    int count = 0;
    const int *times = nullptr;
    double *out = nullptr;
    void validate() const {
        need(count >= 0 && (!count || (plan && times && out)), "invalid triple measurement buffers");
    }
};
struct JointMeasurement {
    const int *pairs;
    int npairs;
    TripleRequest triples;
    TimeSlots slots;
    PropagatorCache cache;
    std::vector<int> order;
    std::optional<PairMeasurement> two;
    std::optional<TripleEstimator> three;
    JointMeasurement(const Tables &model, int length, const dq_operator_plan *pair_plan,
                     int count, const int *indices, TripleRequest request)
        : pairs(indices), npairs(count), triples(request),
          slots(length, pairs, npairs, triples.times, triples.count), cache(model.n, length, slots),
          order(npairs) {
        if (npairs) {
            two.emplace(model, slots, pair_plan);
            for (int i = 0; i < npairs; ++i)
                order[i] = i;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return TimeSlots::solve_order({pairs[2*a], pairs[2*a+1]},
                                              {pairs[2*b], pairs[2*b+1]});
            });
        }
        if (triples.count)
            three.emplace(model, slots, *triples.plan);
    }
    void measure(const Chain &state, size_t sample, double *corr) {
        cache.rebuild(state, false);
        if (three)
            cache.prepare_triple_edges(state);
        if (two) {
            two->reset();
            for (int idx : order) {
                const int start = pairs[2*idx], end = pairs[2*idx+1];
                two->pair(start, end, cache.greens(state, start, end),
                          corr + two->stride * (sample * npairs + idx));
            }
        }
        if (three) {
            three->reset();
            const size_t stride = size_t(3) * triples.plan->width;
            for (int i = 0; i < triples.count; ++i) {
                const int *t = triples.times + size_t(3) * i;
                three->triple(t[0], t[1], t[2], cache.greens_triple(state, t[0], t[1], t[2]),
                              triples.out + stride * (sample * triples.count + i));
            }
        }
    }
};

struct ReducedColumns {
    double *mantissa;
    int64_t *exponent;
    double *mean;
};

struct LiveReductionOutput {
    double *weight_m;
    int64_t *weight_e;
    ReducedColumns pairs, triples;
};

// One chain at a time shares a single configuration buffer and one exact
// accumulator per column. Only the exported rounded sums scale with chains.
struct LiveReduction {
    std::vector<double> pair, triple;
    xf::Reducer pair_sum, triple_sum;
    explicit LiveReduction(size_t pair_size, size_t triple_size)
        : pair(pair_size), triple(triple_size), pair_sum(pair_size), triple_sum(triple_size) {}
    void add(double weight) {
        pair_sum.add(weight, pair.data());
        triple_sum.add(weight, triple.data());
    }
    void finish(int chain, const LiveReductionOutput &out) {
        auto export_columns = [&](xf::Reducer &sum, size_t width, ReducedColumns columns) {
            const size_t offset = size_t(chain) * width;
            sum.finish(out.weight_m[chain], out.weight_e[chain],
                       columns.mantissa ? columns.mantissa + offset : nullptr,
                       columns.exponent ? columns.exponent + offset : nullptr,
                       width ? columns.mean + offset : nullptr);
            sum.reset();
        };
        export_columns(pair_sum, pair.size(), out.pairs);
        export_columns(triple_sum, triple.size(), out.triples);
    }
};
using Clock = std::chrono::steady_clock;
}
extern "C" const char *dq_init(const char *path) {
    return guarded([&] { blas.init(path); });
}
extern "C" const char *dq_target(const dq_tables *tbl, int count, int mala, const double *fields,
                                 const void *layer, const void *left, const void *right,
                                 const double *parameters, double *logs, double *drift) {
    return guarded([&] {
        need(count > 0, "no target components");
        auto ch = channels(*tbl);
        std::vector<Cut> lb(count), rb(count);
        std::vector<Term> terms;
        for (int idx = 0; idx < count; ++idx) {
            size_t offset = size_t(idx) * 2 * ch.n * ch.n;
            lb[idx] = {load(2 * ch.n, ch.n, static_cast<const Z *>(left) + offset),
                       parameters[3 * idx + 1]};
            rb[idx] = {load(2 * ch.n, ch.n, static_cast<const Z *>(right) + offset),
                       parameters[3 * idx + 2]};
            terms.push_back({&lb[idx], &rb[idx], parameters[3 * idx]});
        }
        TargetWork work(ch, count);
        BandWork bands(ch.n, ch.count);
        Target out{0, 0, std::vector<double>(ch.size())};
        target(ch, fields, load(2 * ch.n, 2 * ch.n, layer), terms, mala, work, bands, out);
        logs[0] = out.bare;
        logs[1] = out.total;
        if (mala)
            std::copy(out.drift.begin(), out.drift.end(), drift);
    });
}
extern "C" const char *dq_expm(int dim, const void *input, void *output) {
    return guarded([&] { store(expm(load(dim, dim, input)), output); });
}
extern "C" const char *dq_band(const dq_tables *tbl, const double *fields, const void *kernel,
                               void *assembled, void *traces) {
    return guarded([&] {
        auto ch = channels(*tbl);
        BandWork work(ch.n, ch.count);
        Mat mat(2 * ch.n, 2 * ch.n);
        std::vector<Z> vals(ch.size());
        ch.assemble(fields, mat, work);
        store(mat, assembled);
        ch.traces(load(2 * ch.n, 2 * ch.n, kernel), vals, work);
        std::copy(vals.begin(), vals.end(), static_cast<Z *>(traces));
    });
}
extern "C" const char *dq_transport(int n, int length, const void *layers, const void *initial,
                                    double *stats, void *out) {
    return guarded([&] {
        FrameWork work(n);
        Frame frame(load(2 * n, n, initial), work);
        Mat mat(2 * n, 2 * n);
        for (int time = 0; time < length; ++time) {
            auto src = static_cast<const Z *>(layers) + size_t(time) * 4 * n * n;
            for (int row = 0; row < mat.rows; ++row)
                for (int col = 0; col < mat.cols; ++col)
                    mat(row, col) = src[row * mat.cols + col];
            check_layer(mat, work);
            frame.advance(mat, work);
            double vals[] = {frame.rad,       frame.logvol, frame.gain, frame.linear,
                             frame.quadratic, frame.pnorm,  frame.snorm};
            std::copy_n(vals, 7, stats + 7 * time);
        }
        store(frame.q, out);
    });
}
extern "C" const char *dq_radius(double a0, double a2, double *out) {
    return guarded([&] { *out = radius(a0, a2); });
}
extern "C" const char *dq_join(int n, const void *ov, double scale, double left, double right) {
    return guarded([&] {
        JoinWork work(n);
        work.check(load(n, n, ov), scale, left, right);
    });
}
static const char *run_impl(const dq_tables *tbl, const dq_operator_plan *plan,
                              int length, int chains, int warmup, int sweeps,
                              int mala, int tune, double bw, int npairs, const int *pairs,
                              double *fields, const double *noise, const double *uniforms,
                              double *steps, uint8_t *accepts, double *history, double *weights,
                              double *obs, double *corr, double *times, TripleRequest triples = {},
                              const dq_extended_config *cfg=nullptr, double *fss=nullptr) {
    return guarded([&] {
        triples.validate();
        need(length >= 2 && !(length % 2) && chains > 0 && sweeps > 0 && warmup >= 0 && npairs >= 0,
             "invalid run shape");
        auto ch = channels(*tbl);
        Tables model = measurement_tables(*tbl);
        Layers rotations;
        if (bw > 0)
            for (int idx = 0; idx < 2; ++idx)
                rotations.push_back(
                    load(2 * ch.n, 2 * ch.n,
                         static_cast<const Z *>(tbl->rotations) + idx * 4 * ch.n * ch.n));
        std::fill_n(times, 3, 0.);
        int nf = cfg && cfg->propagator ? cfg->stages*ch.n*ch.n : ch.size();
        size_t stride = size_t(length) * chains;
        int tune_end = tune && warmup >= 20 ? int(.6 * warmup) : 0;
        MeasureWork measure(2 * ch.n);
        std::optional<FssWork> fss_work;
        if(cfg && cfg->fss_lmax>=0) { need(fss,"missing FSS output"); fss_work.emplace(ch.n,*cfg,bool(tbl->avg)); }
        std::optional<JointMeasurement> measurements;
        if (npairs || triples.count)
            measurements.emplace(model, length, plan, npairs, pairs, triples);
        std::vector<Chain> batch;
        batch.reserve(chains);
        for (int chain = 0; chain < chains; ++chain)
            batch.emplace_back(ch, rotations, bw, steps[chain], mala, length, fields + chain * nf,
                               chains * nf, cfg, tbl->coupling);
#ifdef DQCP_AUDIT_NEW
        const size_t allocation_start = dq_allocation_count();
#endif
        for (int sweep = 0; sweep < warmup + sweeps; ++sweep)
            for (int chain = 0; chain < chains; ++chain) {
                auto &state = batch[chain];
                size_t offset = sweep * stride + chain;
                auto mark = Clock::now();
                state.sweep(fields + chain * nf, noise + offset * nf, uniforms + offset, chains,
                            accepts + offset);
                if (sweep < tune_end) {
                    double rate = 0;
                    for (int time = 0; time < length; ++time)
                        rate += accepts[offset + time * chains];
                    state.step = std::clamp(
                        std::exp(std::log(state.step) + .35 / std::sqrt(sweep + 4.) *
                                                            (rate / length - (mala ? .57 : .45))),
                        .03, mala ? 2.5 : .995);
                }
                history[sweep * chains + chain] = steps[chain] = state.step;
                auto since = [&] {
                    auto now = Clock::now();
                    double elapsed = std::chrono::duration<double>(now - mark).count();
                    mark = now;
                    return elapsed;
                };
                times[0] += since();
                if (sweep < warmup)
                    continue;
                size_t slot = size_t(sweep - warmup) * chains + chain;
                weights[slot] = state.weight;
                int mid = length / 2;
                auto &left = state.left.bare[mid];
                auto &right = state.right[mid];
                auto &cut = state.targets.cut;
                coordinates(left, right, cut, cut.rhs, true);
                gemm(measure.rho, right.q, cut.rhs);
                model.midpoint(measure.rho, obs + 8 * slot, measure);
                if(fss_work) fss_work->measure(measure.rho,fss+slot*(3*(cfg->fss_lmax+1)+1));
                times[1] += since();
                if (measurements) {
                    measurements->measure(state, slot, corr);
                    times[2] += since();
                }
            }
#ifdef DQCP_AUDIT_NEW
        need(dq_allocation_count() == allocation_start,
             "native heap allocation inside dq_run sweep loop");
#endif
    });
}
static const char *run_live_impl(const dq_tables *tbl, const dq_operator_plan *plan,
                                   int length, int chains, int warmup,
                                   int sweeps, int mala, int tune, double bw, int measure_every,
                                   int measure_offset, int npairs, const int *pairs, double *fields,
                                   uint64_t *rng_states, double *steps, int64_t *accepts_out,
                                   double *weights, double *obs, double *corr, double *times,
                                   TripleRequest triples = {}, const LiveReductionOutput *output = nullptr,
                                   const dq_extended_config *cfg=nullptr, double *fss=nullptr) {
    return guarded([&] {
        need(length >= 2 && !(length % 2) && chains > 0 && sweeps > 0 && warmup >= 0 &&
                 npairs >= 0 && measure_every >= 1 && measure_offset >= 0,
             "invalid live run shape");
        need(warmup <= std::numeric_limits<int>::max() - sweeps, "too many sweeps");
        std::optional<LiveReduction> reduction;
        if (output) {
            need(triples.count > 0 && triples.plan && triples.plan->width > 0 && triples.times &&
                     (!npairs || (pairs && (!plan || plan->width > 0))),
                 "invalid compact measurement geometry");
            const size_t pair_size = size_t(npairs) * 3 * (plan ? plan->width : 20);
            const size_t triple_size = size_t(triples.count) * 3 * triples.plan->width;
            const size_t max_stride = std::vector<double>().max_size() / size_t(chains);
            need(pair_size <= max_stride && triple_size <= max_stride,
                 "compact output exceeds addressable memory");
            need(output->weight_m && output->weight_e && output->triples.mantissa &&
                     output->triples.exponent && output->triples.mean &&
                     (!npairs || (output->pairs.mean &&
                                  bool(output->pairs.mantissa) == bool(output->pairs.exponent))),
                 "missing compact reduction buffers");
            reduction.emplace(pair_size, triple_size);
            corr = reduction->pair.data();
            triples.out = reduction->triple.data();
        }
        triples.validate();
        auto ch = channels(*tbl);
        Tables model = measurement_tables(*tbl);
        Layers rotations;
        if (bw > 0)
            for (int idx = 0; idx < 2; ++idx)
                rotations.push_back(
                    load(2 * ch.n, 2 * ch.n,
                         static_cast<const Z *>(tbl->rotations) + idx * 4 * ch.n * ch.n));
        std::fill_n(times, 3, 0.);
        std::fill_n(accepts_out, chains, int64_t(0));
        int nf = cfg && cfg->propagator ? cfg->stages*ch.n*ch.n : ch.size();
        int tune_end = tune && warmup >= 20 ? int(.6 * warmup) : 0;
        int first_meas = (measure_every - (measure_offset % measure_every)) % measure_every;
        std::optional<JointMeasurement> measurements;
        if ((npairs || triples.count) && first_meas < sweeps)
            measurements.emplace(model, length, plan, npairs, pairs, triples);
        MeasureWork measure(2 * ch.n);
        std::optional<FssWork> fss_work;
        if(cfg && cfg->fss_lmax>=0) { need(fss,"missing FSS output"); fss_work.emplace(ch.n,*cfg,bool(tbl->avg)); }
        std::vector<Rng256> rngs;
        rngs.reserve(chains);
        for (int chain = 0; chain < chains; ++chain)
            rngs.emplace_back(rng_states + size_t(chain) * 4);
        std::vector<Chain> batch;
        batch.reserve(chains);
        for (int chain = 0; chain < chains; ++chain)
            batch.emplace_back(ch, rotations, bw, steps[chain], mala, length, fields + chain * nf,
                               chains * nf, cfg, tbl->coupling);
#ifdef DQCP_AUDIT_NEW
        const size_t allocation_start = dq_allocation_count();
#endif
        auto advance = [&](int sweep, int chain) {
            auto &state = batch[chain];
            auto mark = Clock::now();
            int sw_acc = 0;
            state.sweep_live(fields + chain * nf, rngs[chain], chains, sw_acc);
            if (sweep < tune_end) {
                state.step = std::clamp(
                    std::exp(std::log(state.step) +
                             .35 / std::sqrt(sweep + 4.) *
                                 (double(sw_acc) / length - (mala ? .57 : .45))),
                    .03, mala ? 2.5 : .995);
            }
            steps[chain] = state.step;
            auto since = [&] {
                auto now = Clock::now();
                double elapsed = std::chrono::duration<double>(now - mark).count();
                mark = now;
                return elapsed;
            };
            times[0] += since();
            if (sweep < warmup)
                return;
            accepts_out[chain] += sw_acc;
            int prod = sweep - warmup;
            size_t slot = size_t(prod) * chains + chain;
            weights[slot] = state.weight;
            int mid = length / 2;
            auto &left = state.left.bare[mid];
            auto &right = state.right[mid];
            auto &cut = state.targets.cut;
            coordinates(left, right, cut, cut.rhs, true);
            gemm(measure.rho, right.q, cut.rhs);
            double *out_obs = obs + 8 * slot;
            model.midpoint(measure.rho, out_obs, measure);
            if(fss_work) fss_work->measure(measure.rho,fss+slot*(3*(cfg->fss_lmax+1)+1));
            for (int k = 0; k < 8; ++k)
                need(std::isfinite(out_obs[k]), "nonfinite midpoint measurement");
            times[1] += since();
            if (measurements && prod >= first_meas && (prod - first_meas) % measure_every == 0) {
                size_t corr_slot = reduction ? 0 : size_t((prod - first_meas) / measure_every) * chains + chain;
                measurements->measure(state, corr_slot, corr);
                if (reduction)
                    reduction->add(state.weight);
                times[2] += since();
            }
        };
        if (reduction) {
            // Chains have independent RNGs and fields. Completing each chain
            // first lets the next chain reuse its exponent accumulator storage.
            for (int chain = 0; chain < chains; ++chain) {
                for (int sweep = 0; sweep < warmup + sweeps; ++sweep)
                    advance(sweep, chain);
                reduction->finish(chain, *output);
            }
        } else {
            for (int sweep = 0; sweep < warmup + sweeps; ++sweep)
                for (int chain = 0; chain < chains; ++chain)
                    advance(sweep, chain);
        }
#ifdef DQCP_AUDIT_NEW
        need(dq_allocation_count() == allocation_start,
             "native heap allocation inside dq_run_live sweep loop");
#endif
        for (int chain = 0; chain < chains; ++chain)
            std::copy_n(rngs[chain].s, 4, rng_states + size_t(chain) * 4);
    });
}

extern "C" const char *dq_run(const dq_tables *tbl, int length, int chains, int warmup, int sweeps,
                              int mala, int tune, double bw, int npairs, const int *pairs,
                              double *fields, const double *noise, const double *uniforms,
                              double *steps, uint8_t *accepts, double *history, double *weights,
                              double *obs, double *corr, double *times) {
    return run_impl(tbl, nullptr, length, chains, warmup, sweeps, mala, tune, bw, npairs, pairs,
                    fields, noise, uniforms, steps, accepts, history, weights, obs, corr, times);
}

extern "C" const char *dq_run_extended(const dq_tables *tbl,const dq_operator_plan *plan,
    int length,int chains,int warmup,int sweeps,int mala,int tune,double bw,int npairs,
    const int *pairs,double *fields,const double *noise,const double *uniforms,double *steps,
    uint8_t *accepts,double *history,double *weights,double *obs,double *corr,double *times,
    const dq_triple_plan *ope,int count,const int *triples,double *three,
    const dq_extended_config *cfg,double *fss) {
    return run_impl(tbl,plan,length,chains,warmup,sweeps,mala,tune,bw,npairs,pairs,fields,noise,
                    uniforms,steps,accepts,history,weights,obs,corr,times,{ope,count,triples,three},cfg,fss);
}
extern "C" const char *dq_run_live_extended(const dq_tables *tbl,const dq_operator_plan *plan,
    int length,int chains,int warmup,int sweeps,int mala,int tune,double bw,int every,int offset,
    int npairs,const int *pairs,double *fields,uint64_t *rng,double *steps,int64_t *accepts,
    double *weights,double *obs,double *corr,double *times,const dq_triple_plan *ope,int count,
    const int *triples,double *three,const dq_extended_config *cfg,double *fss) {
    return run_live_impl(tbl,plan,length,chains,warmup,sweeps,mala,tune,bw,every,offset,npairs,
                         pairs,fields,rng,steps,accepts,weights,obs,corr,times,
                         {ope,count,triples,three},nullptr,cfg,fss);
}
extern "C" const char *dq_layer_extended(const dq_tables *tbl,const dq_extended_config *cfg,
    const double *fields,void *output) {
    return guarded([&] {
        need(cfg && cfg->propagator==1,"expected Strang configuration");
        StrangWork work(tbl->n,tbl->bands,tbl->coupling,cfg); Mat out(2*tbl->n,2*tbl->n);
        work.apply(fields,out); store(out,output);
    });
}
extern "C" const char *dq_measure_fss(const dq_tables *tbl,const dq_extended_config *cfg,
    const void *rho,double *output) {
    return guarded([&] { need(cfg,"missing FSS configuration"); FssWork work(tbl->n,*cfg,bool(tbl->avg));
                        work.measure(load(2*tbl->n,2*tbl->n,rho),output); });
}

extern "C" const char *dq_run_plan(const dq_tables *tbl, const dq_operator_plan *plan, int length,
                                   int chains, int warmup, int sweeps, int mala, int tune, double bw,
                                   int npairs, const int *pairs, double *fields, const double *noise,
                                   const double *uniforms, double *steps, uint8_t *accepts,
                                   double *history, double *weights, double *obs, double *corr,
                                   double *times) {
    if (!plan)
        return "missing operator plan";
    return run_impl(tbl, plan, length, chains, warmup, sweeps, mala, tune, bw, npairs, pairs,
                    fields, noise, uniforms, steps, accepts, history, weights, obs, corr, times);
}

extern "C" const char *dq_run_live(const dq_tables *tbl, int length, int chains, int warmup,
                                   int sweeps, int mala, int tune, double bw, int every, int offset,
                                   int npairs, const int *pairs, double *fields, uint64_t *rng,
                                   double *steps, int64_t *accepts, double *weights, double *obs,
                                   double *corr, double *times) {
    return run_live_impl(tbl, nullptr, length, chains, warmup, sweeps, mala, tune, bw, every,
                         offset, npairs, pairs, fields, rng, steps, accepts, weights, obs, corr, times);
}

extern "C" const char *dq_run_live_plan(const dq_tables *tbl, const dq_operator_plan *plan,
                                        int length, int chains, int warmup, int sweeps, int mala,
                                        int tune, double bw, int every, int offset, int npairs,
                                        const int *pairs, double *fields, uint64_t *rng, double *steps,
                                        int64_t *accepts, double *weights, double *obs, double *corr,
                                        double *times) {
    if (!plan)
        return "missing operator plan";
    return run_live_impl(tbl, plan, length, chains, warmup, sweeps, mala, tune, bw, every,
                         offset, npairs, pairs, fields, rng, steps, accepts, weights, obs, corr, times);
}

extern "C" const char *dq_run_plan_ope(const dq_tables *tbl, const dq_operator_plan *plan,
                                      int length, int chains, int warmup, int sweeps, int mala,
                                      int tune, double bw, int npairs, const int *pairs,
                                      double *fields, const double *noise, const double *uniforms,
                                      double *steps, uint8_t *accepts, double *history,
                                      double *weights, double *obs, double *corr, double *times,
                                      const dq_triple_plan *ope, int count, const int *triples,
                                      double *three) {
    if (!tbl || !ope)
        return "missing OPE plan or model";
    return run_impl(tbl, plan, length, chains, warmup, sweeps, mala, tune, bw, npairs, pairs,
                    fields, noise, uniforms, steps, accepts, history, weights, obs, corr, times,
                    {ope, count, triples, three});
}
extern "C" const char *dq_run_live_plan_ope(const dq_tables *tbl, const dq_operator_plan *plan,
                                           int length, int chains, int warmup, int sweeps, int mala,
                                           int tune, double bw, int every, int offset, int npairs,
                                           const int *pairs, double *fields, uint64_t *rng,
                                           double *steps, int64_t *accepts, double *weights,
                                           double *obs, double *corr, double *times,
                                           const dq_triple_plan *ope, int count, const int *triples,
                                           double *three) {
    if (!tbl || !ope)
        return "missing OPE plan or model";
    return run_live_impl(tbl, plan, length, chains, warmup, sweeps, mala, tune, bw, every, offset,
                         npairs, pairs, fields, rng, steps, accepts, weights, obs, corr, times,
                         {ope, count, triples, three});
}

extern "C" const char *dq_run_live_plan_ope_accum(
    const dq_tables *tbl, const dq_operator_plan *plan, int length, int chains, int warmup,
    int sweeps, int mala, int tune, double bw, int every, int offset, int npairs, const int *pairs,
    double *fields, uint64_t *rng, double *steps, int64_t *accepts, double *weights, double *obs,
    double *times, const dq_triple_plan *ope, int count, const int *triples,
    double *w_m, int64_t *w_e, double *pair_m, int64_t *pair_e, double *pair_means,
    double *triple_m, int64_t *triple_e, double *triple_means) {
    if (!tbl || !ope || !fields || !rng || !steps || !accepts || !weights || !obs || !times)
        return "missing compact live input or output";
    const LiveReductionOutput out{w_m, w_e, {pair_m, pair_e, pair_means},
                                            {triple_m, triple_e, triple_means}};
    return run_live_impl(tbl, plan, length, chains, warmup, sweeps, mala, tune, bw, every, offset,
                         npairs, pairs, fields, rng, steps, accepts, weights, obs, nullptr, times,
                         {ope, count, triples, nullptr}, &out);
}
extern "C" const char *dq_run_live_extended_accum(
    const dq_tables *tbl,const dq_operator_plan *plan,int length,int chains,int warmup,int sweeps,
    int mala,int tune,double bw,int every,int offset,int npairs,const int *pairs,double *fields,
    uint64_t *rng,double *steps,int64_t *accepts,double *weights,double *obs,double *times,
    const dq_triple_plan *ope,int count,const int *triples,double *w_m,int64_t *w_e,double *pair_m,
    int64_t *pair_e,double *pair_means,double *triple_m,int64_t *triple_e,double *triple_means,
    const dq_extended_config *cfg,double *fss) {
    const LiveReductionOutput out{w_m,w_e,{pair_m,pair_e,pair_means},{triple_m,triple_e,triple_means}};
    return run_live_impl(tbl,plan,length,chains,warmup,sweeps,mala,tune,bw,every,offset,npairs,pairs,
        fields,rng,steps,accepts,weights,obs,nullptr,times,{ope,count,triples,nullptr},&out,cfg,fss);
}

extern "C" const char *dq_reduce_weighted_xf(int samples, int chains, int stride,
                                            const double *weights, const double *values,
                                            double *w_m, int64_t *w_e, double *wy_m,
                                            int64_t *wy_e, double *means) {
    return guarded([&] {
        need(samples >= 0 && chains > 0 && stride > 0, "invalid weighted reduction shape");
        need(w_m && w_e && bool(wy_m) == bool(wy_e) && means && (!samples || (weights && values)),
             "missing weighted reduction buffer");
        const size_t row = size_t(chains) * stride;
        need(row <= std::vector<double>().max_size() / size_t(std::max(samples, 1)),
             "weighted reduction exceeds addressable memory");
        // Each tile of accumulators stays hot across all samples. Allocate
        // the shorter last tile outside the audited region as well.
        const int tile_width = std::min(stride, 8192);
        xf::CertifiedBatch full(tile_width), tail(stride % tile_width);
#ifdef DQCP_AUDIT_NEW
        const size_t before = dq_allocation_count();
#endif
        for (int chain = 0; chain < chains; ++chain) {
            for (size_t col = 0; col < size_t(stride); col += tile_width) {
                auto &sum = size_t(stride) - col < size_t(tile_width) ? tail : full;
                const size_t output = size_t(chain) * stride + col;
                sum.reduce(samples, samples ? weights + chain : nullptr, chains,
                           samples ? values + output : nullptr, row, w_m[chain], w_e[chain],
                           wy_m ? wy_m + output : nullptr, wy_e ? wy_e + output : nullptr,
                           means + output);
            }
        }
#ifdef DQCP_AUDIT_NEW
        need(dq_allocation_count() == before, "native heap allocation inside weighted reduction");
#endif
    });
}

static void check_displaced_duality(const Mat *edge) {
    for (int spin = 0; spin < 2; ++spin) {
        const Mat &hole = edge[1 - spin], &greater = edge[2 + spin];
        for (int j = 0; j < hole.cols; ++j)
            for (int i = 0; i < hole.rows; ++i) {
                const Z ref = double(signj(i) * signj(j)) * std::conj(hole(j, i));
                const Z actual = greater(i, j);
                const double tolerance = 32 * eps * std::max(std::abs(ref.real()), std::abs(ref.imag()));
                need(std::abs(actual.real() - ref.real()) <= tolerance &&
                         std::abs(actual.imag() - ref.imag()) <= tolerance,
                     "spin-raising measurement violates G = J H^H J");
            }
    }
}
template <size_t Count>
static std::array<Mat, Count> load_greens(int dim, const void *packed) {
    auto src = static_cast<const Z *>(packed);
    std::array<Mat, Count> greens;
    for (Mat &mat : greens) {
        mat = load(dim, dim, src);
        finite(mat);
        src += size_t(dim) * dim;
    }
    return greens;
}
extern "C" const char *dq_measure_pair_plan(const dq_tables *tbl, const dq_operator_plan *plan,
                                            const void *packed, double *out) {
    return guarded([&] {
        need(tbl && tbl->n > 0 && tbl->n <= std::numeric_limits<int>::max()/2 &&
                 plan && packed && out, "invalid pair measurement input");
        const int dim = 2 * tbl->n;
        auto model = measurement_tables(*tbl);
        const TimeSlots slots(1);
        PlanEstimator estimator(model, slots, *plan);
        auto greens = load_greens<8>(dim, packed);
        if (estimator.requires_svd())
            check_displaced_duality(greens.data() + 4);
#ifdef DQCP_AUDIT_NEW
        const size_t allocation_start = dq_allocation_count();
#endif
        estimator.pair(0, 1, greens, out);
#ifdef DQCP_AUDIT_NEW
        need(dq_allocation_count() == allocation_start,
             "native heap allocation inside direct measurement");
#endif
    });
}

extern "C" const char *dq_measure_triple_plan(const dq_tables *tbl, const dq_triple_plan *plan,
                                              const void *packed, double *out) {
    return guarded([&] {
        need(tbl && tbl->n > 0 && tbl->n <= std::numeric_limits<int>::max()/2 &&
                 plan && packed && out, "invalid direct triple input");
        auto model = measurement_tables(*tbl);
        const TimeSlots slots(2);
        TripleEstimator estimator(model, slots, *plan);
        auto greens = load_greens<18>(2 * tbl->n, packed);
        for (int offset : {6, 10, 14})
            check_displaced_duality(greens.data() + offset);
#ifdef DQCP_AUDIT_NEW
        const size_t before = dq_allocation_count();
#endif
        estimator.triple(0, 1, 2, greens, out);
#ifdef DQCP_AUDIT_NEW
        need(dq_allocation_count() == before, "native heap allocation inside direct triple");
#endif
    });
}
