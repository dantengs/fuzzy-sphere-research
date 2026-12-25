#pragma once
#include "banded.hpp"
#include "expm.hpp"
#include "extended.hpp"
#include "quad_stabilization.hpp"
#include <optional>
namespace dq {
using Stack = std::vector<Cut>;
using Layers = std::vector<Mat>;
struct Lefts {
    Stack bare;
    std::vector<Stack> bridges;
};
inline Stack cut_stack(int n, int length) { return Stack(length + 1, Cut{Mat(2 * n, n)}); }
inline void backward(const Layers &layers, const Layers &rotations, Lefts &out, const Frame &seed,
                     Frame &bare, std::vector<Frame> &branches, FrameWork &work,
                     bool verify_j = true, QuadFrameWork *qfw = nullptr, QuadFrame *qbare = nullptr,
                     std::vector<QuadFrame> *qbranches = nullptr,
                     std::vector<uint8_t> *bridge_failed = nullptr, int valley = 0) {
    int length = int(layers.size()), mid = length / 2;
    bare = seed;
    out.bare[length] = bare;
    bool bare_failed = false, any_failed = false;
    if (bridge_failed)
        std::fill(bridge_failed->begin(), bridge_failed->end(), uint8_t(0));
    for (int time = length - 1; time >= 0; --time) {
        if (verify_j)
            check_layer(layers[time], work);
        if (time + 1 == mid)
            for (size_t idx = 0; idx < rotations.size(); ++idx) {
                if (qfw && bridge_failed) {
                    if (!bare_failed && branches[idx].try_rotate_from(bare, rotations[idx], work, 'C'))
                        out.bridges[idx][mid] = branches[idx];
                    else {
                        (*bridge_failed)[idx] = 1;
                        any_failed = true;
                    }
                } else {
                    branches[idx].rotate_from(bare, rotations[idx], work, 'C');
                    out.bridges[idx][mid] = branches[idx];
                }
            }
        if (qfw && qbare) {
            if (!bare_failed) {
                if (bare.try_advance(layers[time], work, 'C'))
                    out.bare[time] = bare;
                else {
                    bare_failed = true;
                    any_failed = true;
                }
            }
        } else {
            bare.advance(layers[time], work, 'C');
            out.bare[time] = bare;
        }
        if (time < mid)
            for (size_t idx = 0; idx < rotations.size(); ++idx) {
                if (qfw && bridge_failed) {
                    if ((*bridge_failed)[idx])
                        continue;
                    if (branches[idx].try_advance(layers[time], work, 'C'))
                        out.bridges[idx][time] = branches[idx];
                    else {
                        (*bridge_failed)[idx] = 1;
                        any_failed = true;
                    }
                } else {
                    branches[idx].advance(layers[time], work, 'C');
                    out.bridges[idx][time] = branches[idx];
                }
            }
    }
    if (any_failed) {
        need(qfw && qbare, "missing binary128 bare workspace");
        if (!rotations.empty())
            need(qbranches && bridge_failed &&
                     qbranches->size() == rotations.size() &&
                     bridge_failed->size() == rotations.size(),
                 "missing binary128 bridge workspace");
        qbare->init_trial(*qfw, valley);
        for (int time = length - 1; time >= mid; --time) {
            qbare->advance(layers[time], *qfw, 'C');
            if (bare_failed)
                qbare->export_cut(out.bare[time], seed.slack, work);
        }
        for (size_t idx = 0; idx < rotations.size(); ++idx) {
            if (!(*bridge_failed)[idx])
                continue;
            auto &qb = (*qbranches)[idx];
            qb.rotate_from(*qbare, rotations[idx], *qfw, 'C');
            qb.export_cut(out.bridges[idx][mid], seed.slack, work);
            for (int time = mid - 1; time >= 0; --time) {
                qb.advance(layers[time], *qfw, 'C');
                qb.export_cut(out.bridges[idx][time], seed.slack, work);
            }
        }
        if (bare_failed)
            for (int time = mid - 1; time >= 0; --time) {
                qbare->advance(layers[time], *qfw, 'C');
                qbare->export_cut(out.bare[time], seed.slack, work);
            }
    }
}
struct Term {
    const Cut *left, *right;
    double pref;
};
struct Target {
    double bare, total;
    std::vector<double> drift;
};
struct Component {
    Mat prop, ov;
    size_t prop_idx = 0;
    double logw = 0, minimum = 0, delta = 0;
    explicit Component(int n) : prop(2 * n, n), ov(n, n) {}
};
struct TargetWork {
    std::vector<Component> comps;
    JoinWork cut;
    Mat kernel;
    std::vector<Z> tr;
    TargetWork(const Channels &ch, size_t count)
        : comps(count, Component(ch.n)), cut(ch.n), kernel(2 * ch.n, 2 * ch.n), tr(ch.size()) {}
};
inline void target(const Channels &ch, const double *fields, const Mat &layer,
                   const std::vector<Term> &terms, bool mala, TargetWork &work, BandWork &bands,
                   Target &out) {
    double norm = frob(layer), bare = 0, largest = -INFINITY;
    auto &comps = work.comps;
    auto &cut = work.cut;
    for (size_t idx = 0; idx < terms.size(); ++idx) {
        auto &term = terms[idx];
        auto &comp = comps[idx];
        bool first = idx == 0;
        comp.prop_idx = (!first && term.right == terms.front().right) ? 0 : idx;
        if (comp.prop_idx == idx)
            gemm(comp.prop, layer, term.right->q);
        gemm(comp.ov, term.left->q, comps[comp.prop_idx].prop, 'C', 'N');
        cut.factor = comp.ov;
        spectrum_into(cut.factor, cut.sigma);
        auto &sigma = cut.sigma;
        double delta = overlap_error(ch.n, norm, term.left->rad, term.right->rad);
        need(std::isfinite(term.pref), "nonfinite bridge prefactor");
        if (first)
            need(sigma.back() > delta, "unresolved bare cut");
        else if (sigma.back() <= std::max(std::sqrt(eps) * norm, delta)) {
            double cof = 0;
            for (int idx = 0; idx < ch.n - 1; ++idx)
                cof += std::log(sigma[idx] + delta);
            double det = cof + std::log(sigma.back() + delta), offset = term.pref - bare;
            need(
                offset + 2. * det <= std::log(eps) &&
                    (!mala || offset + det + cof + std::log(2. * ch.n * norm * ch.generator_norm) <=
                                  0.5 * std::log(eps)),
                "near-node bridge contributes");
        }
        cut.factor = comp.ov;
        double logw = 2. * factor_solve(cut.factor) + term.pref;
        if (first) {
            bare = logw;
            need(std::isfinite(bare), "singular bare determinant");
        }
        largest = std::max(largest, logw);
        comp.logw = logw;
        comp.minimum = sigma.back();
        comp.delta = delta;
    }
    double sum = 0;
    for (const auto &comp : comps)
        sum += std::exp(comp.logw - largest);
    out.bare = bare;
    out.total = largest + std::log(sum);
    need(std::isfinite(out.total), "invalid total weight");
    if (mala) {
        std::fill(out.drift.begin(), out.drift.end(), 0.);
        for (size_t idx = 0; idx < comps.size(); ++idx) {
            auto &comp = comps[idx];
            double prob = std::exp(comp.logw - out.total);
            if (prob == 0)
                continue;
            need(comp.minimum > comp.delta, "unresolved active force");
            adjoint_into(cut.rhs, terms[idx].left->q);
            factor_solve(comp.ov, &cut.rhs);
            gemm(work.kernel, comps[comp.prop_idx].prop, cut.rhs);
            ch.traces(work.kernel, work.tr, bands);
            for (int idx = 0; idx < ch.size(); ++idx)
                out.drift[idx] += prob * (2. * work.tr[idx].real());
        }
        for (int idx = 0; idx < ch.size(); ++idx) {
            out.drift[idx] -= fields[idx];
            need(std::isfinite(out.drift[idx]), "nonfinite drift");
        }
    }
}
struct Rng256 {
    uint64_t s[4];
    bool has_spare = false;
    double spare = 0.;
    explicit Rng256(const uint64_t *seed) {
        uint64_t any = 0;
        for (int idx = 0; idx < 4; ++idx) {
            s[idx] = seed[idx];
            any |= s[idx];
        }
        need(any != 0, "all-zero PRNG state");
    }
    static uint64_t rotl(uint64_t val, int shift) noexcept {
        return (val << shift) | (val >> (64 - shift));
    }
    uint64_t next_u64() noexcept {
        uint64_t result = rotl(s[1] * 5, 7) * 9;
        uint64_t temp = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= temp;
        s[3] = rotl(s[3], 45);
        return result;
    }
    double uniform() noexcept { return double(next_u64() >> 11) * 0x1.0p-53; }
    double normal() noexcept {
        if (has_spare) {
            has_spare = false;
            return spare;
        }
        double u1 = 1. - uniform();
        double u2 = uniform();
        double rad = std::sqrt(std::max(0., -2. * std::log(u1)));
        double ang = 6.283185307179586476925286766559 * u2;
        spare = rad * std::sin(ang);
        has_spare = true;
        return rad * std::cos(ang);
    }
};
struct Chain {
    Channels ch;
    Layers rot, layers, upper;
    Stack right;
    Lefts left;
    FrameWork fw;
    Frame seed, frame;
    std::vector<Frame> branches;
    std::optional<QuadFrameWork> qfw;
    std::optional<QuadFrame> qbare, qbare_tmp;
    std::vector<QuadFrame> qbranches;
    std::vector<uint8_t> bridge_quad;
    bool bare_quad = false;
    TargetWork targets;
    BandWork bands;
    ExpmWork exp;
    Target current, next;
    std::vector<Term> terms;
    std::vector<double> proposal, forward, noise_buf;
    Mat argument, candidate;
    double bw, step, weight = 1;
    int length;
    bool mala;
    std::optional<StrangWork> strang;
    int field_count() const { return int(proposal.size()); }
    void build_layer(const double *fields, Mat &out) {
        if (strang) strang->apply(fields,out);
        else { ch.assemble(fields,argument,bands); exp.apply(argument,out); }
    }
    void evaluate_target(const double *fields,const Mat &layer,Target &out) {
        target(ch,fields,layer,terms,mala && !strang,targets,bands,out);
        // Prior-only Langevin drift; the full reverse proposal correction below
        // still gives exact MH for the determinant times Gaussian target.
        if(mala && strang) for(int i=0;i<field_count();++i) out.drift[i]=-fields[i];
    }
    Chain(Channels channels, Layers rotations, double bw, double step, bool mala, int length,
          const double *fields, int stride, const dq_extended_config *cfg=nullptr, double g=0)
        : ch(channels), rot(std::move(rotations)), upper(length, Mat(ch.n, ch.n)),
          right(cut_stack(ch.n, length)),
          left{cut_stack(ch.n, length),
               std::vector<Stack>(rot.size(), cut_stack(ch.n, length / 2))},
          fw(ch.n), seed(trial(ch.n), fw), frame(seed), branches(rot.size(), seed),
          bridge_quad(rot.size(), uint8_t(0)),
          targets(ch, rot.size() + 1), bands(ch.n, ch.count), exp(2 * ch.n),
          current{0, 0, std::vector<double>(ch.size())}, next(current), terms(rot.size() + 1),
          proposal(ch.size()), forward(ch.size()), noise_buf(ch.size()),
          argument(2 * ch.n, 2 * ch.n), candidate(2 * ch.n, 2 * ch.n), bw(bw), step(step),
          length(length), mala(mala) {
        need(std::isfinite(bw) && bw >= 0 && step > 0 && std::isfinite(2. * (step * step)) &&
                 0.5 * (step * step) >= std::numeric_limits<double>::min() && (mala || step <= 1),
             "invalid sampler parameters");
        if(cfg && cfg->propagator) {
            need(cfg->propagator==1 && cfg->stages>0 && cfg->stages<=7 && cfg->stage_channels,
                 "invalid propagator configuration");
            strang.emplace(ch.n,ch.bands,g,cfg);
            int nf=cfg->stages*ch.n*ch.n;
            proposal.resize(nf); forward.resize(nf); noise_buf.resize(nf);
            current.drift.resize(nf); next.drift.resize(nf);
        }
        layers.reserve(length);
        for (int time = 0; time < length; ++time) {
            layers.emplace_back(2 * ch.n, 2 * ch.n);
            build_layer(fields + size_t(time) * stride, layers.back());
        }
        qfw.emplace(ch.n);
        qbare.emplace(ch.n);
        qbare_tmp.emplace(ch.n);
        if (!rot.empty()) {
            qbranches.reserve(rot.size());
            for (size_t idx = 0; idx < rot.size(); ++idx)
                qbranches.emplace_back(ch.n);
        }
        backward(layers, rot, left, seed, frame, branches, fw, true, &*qfw, &*qbare_tmp,
                 rot.empty() ? nullptr : &qbranches, rot.empty() ? nullptr : &bridge_quad, 0);
    }
    void promote_forward_bare(int upto_inclusive) {
        need(qfw && qbare, "missing binary128 forward bare workspace");
        qbare->init_trial(*qfw, 0);
        for (int t = 0; t <= upto_inclusive; ++t) {
            qbare->advance(layers[t], *qfw, 'N');
            QuadFrame::export_upper(upper[t], *qfw);
            qbare->export_cut(right[t + 1], seed.slack, fw);
        }
        static_cast<Cut &>(frame) = right[upto_inclusive + 1];
        bare_quad = true;
    }
    void promote_forward_bridge(size_t idx, int upto_inclusive) {
        int mid = length / 2;
        need(qfw && qbare_tmp && idx < qbranches.size(), "missing binary128 forward bridge workspace");
        qbare_tmp->init_trial(*qfw, 0);
        for (int t = 0; t < mid; ++t)
            qbare_tmp->advance(layers[t], *qfw, 'N');
        auto &qb = qbranches[idx];
        qb.rotate_from(*qbare_tmp, rot[idx], *qfw, 'N');
        for (int t = mid; t <= upto_inclusive; ++t)
            qb.advance(layers[t], *qfw, 'N');
        qb.export_cut(branches[idx], seed.slack, fw);
        bridge_quad[idx] = 1;
    }
    template <class NoiseFn, class UnifFn, class AccFn>
    void sweep_impl(double *fields, int chains, NoiseFn &&get_noise, UnifFn &&get_uniform,
                    AccFn &&record_accept) {
        int mid = length / 2, stride = chains * field_count();
        frame = seed;
        right[0] = frame;
        bare_quad = false;
        std::fill(bridge_quad.begin(), bridge_quad.end(), uint8_t(0));
        double variance = step * step, half = .5 * variance;
        for (int time = 0; time < length; ++time) {
            const double *z = get_noise(time);
            double *old = fields + size_t(time) * stride;
            if (time == mid)
                for (size_t idx = 0; idx < rot.size(); ++idx) {
                    if (bare_quad || !branches[idx].try_rotate_from(frame, rot[idx], fw, 'N'))
                        promote_forward_bridge(idx, mid - 1);
                }
            terms[0] = {&left.bare[time + 1], &frame, 0};
            for (size_t idx = 0; idx < rot.size(); ++idx) {
                auto &env = left.bare[time + 1];
                const Cut &lb = time < mid ? left.bridges[idx][time + 1] : env;
                const Cut &rb = time < mid ? static_cast<const Cut &>(frame)
                                           : static_cast<const Cut &>(branches[idx]);
                double diff = time < mid ? lb.logvol - env.logvol : rb.logvol - frame.logvol;
                terms[idx + 1] = {&lb, &rb,
                                  2. * diff + (std::log(bw) - std::log(double(rot.size())))};
            }
            evaluate_target(old,layers[time],current);
            double memory = std::sqrt(std::max(0., 1. - variance));
            for (int idx = 0; idx < field_count(); ++idx) {
                forward[idx] = step * z[idx];
                proposal[idx] = (mala ? old[idx] + half * current.drift[idx] : memory * old[idx]) +
                                forward[idx];
            }
            build_layer(proposal.data(),candidate);
            evaluate_target(proposal.data(),candidate,next);
            double corr = 0;
            if (mala) {
                double prior = 0, ratio = 0;
                for (int idx = 0; idx < field_count(); ++idx) {
                    double rev = old[idx] - proposal[idx] - half * next.drift[idx];
                    prior += old[idx] * old[idx] - proposal[idx] * proposal[idx];
                    ratio += forward[idx] * forward[idx] - rev * rev;
                }
                corr = .5 * prior + ratio / (2. * variance);
            }
            double logratio = (next.total - current.total) + corr;
            need(!std::isnan(logratio) && logratio != INFINITY, "nonfinite acceptance ratio");
            double draw = get_uniform(time);
            need(draw >= 0 && draw < 1, "invalid replay uniform");
            bool accept = std::log(draw) < logratio;
            record_accept(time, accept);
            if (accept) {
                std::copy(proposal.begin(), proposal.end(), old);
                layers[time].data.swap(candidate.data);
            }
            if (time + 1 == length) {
                auto &kept = accept ? next : current;
                weight = std::exp((kept.bare - kept.total) + (bw > 1e100 ? std::log(bw) : 0.));
                need(std::isfinite(weight) && weight >= std::numeric_limits<double>::min(),
                     "weight underflow/overflow");
            }
            if (bare_quad) {
                qbare->advance(layers[time], *qfw, 'N');
                QuadFrame::export_upper(upper[time], *qfw);
                qbare->export_cut(right[time + 1], seed.slack, fw);
                static_cast<Cut &>(frame) = right[time + 1];
            } else if (frame.try_advance(layers[time], fw)) {
                upper[time] = fw.upper;
                right[time + 1] = frame;
            } else {
                promote_forward_bare(time);
            }
            if (time >= mid)
                for (size_t idx = 0; idx < branches.size(); ++idx) {
                    if (bridge_quad[idx]) {
                        qbranches[idx].advance(layers[time], *qfw, 'N');
                        qbranches[idx].export_cut(branches[idx], seed.slack, fw);
                    } else if (!branches[idx].try_advance(layers[time], fw)) {
                        promote_forward_bridge(idx, time);
                    }
                }
        }
        backward(layers, rot, left, seed, frame, branches, fw, true, &*qfw, &*qbare_tmp,
                 rot.empty() ? nullptr : &qbranches, rot.empty() ? nullptr : &bridge_quad, 0);
        auto logcut = [&](int time) {
            auto &cut = targets.cut;
            join(left.bare[time], right[time], cut);
            return right[time].logvol + left.bare[time].logvol + factor_solve(cut.ov);
        };
        double center = logcut(mid), end = logcut(length), start = logcut(0),
               tol = std::min(1e-2, 64. * eps * (ch.n * length + std::abs(center)));
        need(std::isfinite(center) && std::isfinite(start) && std::isfinite(end) &&
                 std::max(std::abs(center - end), std::abs(center - start)) <= tol,
             "cross-slice determinant inconsistency");
    }
    void sweep(double *fields, const double *noise, const double *uniform, int chains,
               uint8_t *accepted) {
        int stride = chains * field_count();
        sweep_impl(
            fields, chains, [&](int time) { return noise + size_t(time) * stride; },
            [&](int time) { return uniform[time * chains]; },
            [&](int time, bool accept) { accepted[time * chains] = accept; });
    }
    void sweep_live(double *fields, Rng256 &rng, int chains, int &sweep_accepts) {
        sweep_impl(
            fields, chains,
            [&](int) {
                for (int idx = 0; idx < field_count(); ++idx)
                    noise_buf[idx] = rng.normal();
                return noise_buf.data();
            },
            [&](int) { return rng.uniform(); },
            [&](int, bool accept) { sweep_accepts += int(accept); });
    }
};
}
