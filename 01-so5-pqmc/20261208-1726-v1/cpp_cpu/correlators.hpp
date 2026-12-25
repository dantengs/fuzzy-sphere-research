#pragma once
#include "measure.hpp"
#include "sampler.hpp"
namespace dq {
struct TimeSlots {
    std::vector<int> slot;
    using Edge = std::pair<int, int>;
    std::vector<Edge> triple_edges;
    static bool solve_order(const Edge &a, const Edge &b) {
        return a.second != b.second ? a.second < b.second : a.first > b.first;
    }
    int edge_index(int start, int end) const {
        const Edge edge(start, end);
        auto it = std::lower_bound(triple_edges.begin(), triple_edges.end(), edge, solve_order);
        return it != triple_edges.end() && *it == edge ? int(it - triple_edges.begin()) : -1;
    }
    int count = 0;
    explicit TimeSlots(int length) : slot(length + 1), count(length + 1) {
        for (int time = 0; time <= length; ++time)
            slot[time] = time;
    }
    TimeSlots(int length, const int *pairs, int npairs, const int *triples = nullptr,
              int ntriples = 0) : slot(length + 1, -1) {
        need(npairs >= 0 && ntriples >= 0 && (!npairs || pairs) && (!ntriples || triples),
             "invalid measurement geometry");
        auto add = [&](int t) {
            if (slot[t] < 0)
                slot[t] = count++;
        };
        for (int idx = 0; idx < npairs; ++idx) {
            int start = pairs[2 * idx], end = pairs[2 * idx + 1];
            need(start >= 0 && start <= end && end <= length, "invalid time pair");
            add(start);
            add(end);
        }
        for (int idx = 0; idx < ntriples; ++idx) {
            const int *t = triples + size_t(3) * idx;
            need(0 <= t[0] && t[0] <= t[1] && t[1] <= t[2] && t[2] <= length,
                 "invalid time triple");
            for (int time : {t[0], t[1], t[2]})
                add(time);
            triple_edges.emplace_back(t[0], t[1]);
            triple_edges.emplace_back(t[1], t[2]);
            triple_edges.emplace_back(t[0], t[2]);
        }
        std::sort(triple_edges.begin(), triple_edges.end(), solve_order);
        triple_edges.erase(std::unique(triple_edges.begin(), triple_edges.end()), triple_edges.end());
    }
};
struct PropagatorCache {
    TimeSlots times;
    Lefts left;
    Stack right;
    Layers upper;
    FrameWork fw;
    Frame seed, frame;
    QuadFrameWork qfw;
    QuadFrame qbare;
    Layers no_rotations;
    std::vector<Frame> no_branches;
    JoinWork join_work;
    Layers densities;
    std::vector<unsigned char> valid;
    int cached_end = -1, cached_start = -1;
    bool ready = false;
    Mat xu, xd;
    std::array<Mat, 8> greens_work;
    std::array<Mat, 18> triple_work;
    std::vector<std::array<Mat, 2>> edge_holes;
    bool edges_ready = false;
    PropagatorCache(int n, int length, const TimeSlots &slots)
        : times(slots), left{cut_stack(n, length), {}}, right(cut_stack(n, length)),
          upper(length, Mat(n, n)), fw(n), seed(trial(n, 1), fw), frame(seed), qfw(n), qbare(n),
          join_work(n),
          densities(slots.count, Mat(2 * n, 2 * n)), valid(slots.count), xu(n, 2 * n),
          xd(n, 2 * n) {
        greens_work.fill(Mat(2 * n, 2 * n));
        if (!slots.triple_edges.empty()) {
            triple_work.fill(Mat(2 * n, 2 * n));
            edge_holes.resize(slots.triple_edges.size(), {Mat(2*n, 2*n), Mat(2*n, 2*n)});
        }
    }
    explicit PropagatorCache(const Chain &chain)
        : PropagatorCache(chain.ch.n, chain.length, TimeSlots(chain.length)) {
        rebuild(chain);
    }
    void rebuild(const Chain &chain, bool verify_j = true) {
        need(chain.ch.n == seed.n && chain.layers.size() == upper.size(),
             "cache geometry mismatch");
        ready = false;
        backward(chain.layers, no_rotations, left, seed, frame, no_branches, fw, verify_j,
                 &qfw, &qbare, nullptr, nullptr, 1);
        frame = seed;
        right[0] = frame;
        bool bare_failed = false;
        for (int time = 0; time < chain.length; ++time) {
            if (frame.try_advance(chain.layers[time], fw)) {
                upper[time] = fw.upper;
                right[time + 1] = frame;
            } else {
                bare_failed = true;
                break;
            }
        }
        if (bare_failed) {
            qbare.init_trial(qfw, 1);
            for (int time = 0; time < chain.length; ++time) {
                qbare.advance(chain.layers[time], qfw, 'N');
                QuadFrame::export_upper(upper[time], qfw);
                qbare.export_cut(right[time + 1], seed.slack, fw);
            }
        }
        for (int cut = 0; cut <= chain.length; ++cut) {
            join(chain.left.bare[cut], chain.right[cut], join_work);
            join(left.bare[cut], right[cut], join_work);
        }
        cached_end = cached_start = -1;
        edges_ready = false;
        std::fill(valid.begin(), valid.end(), 0);
        ready = true;
    }
    const Mat &equal(const Chain &chain, int time) {
        need(ready && time >= 0 && time < int(times.slot.size()),
             "uncertified or invalid endpoint");
        int idx = times.slot[time];
        need(idx >= 0, "unregistered endpoint");
        if (!valid[idx]) {
            coordinates(chain.left.bare[time], chain.right[time], join_work, join_work.rhs, false);
            gemm(densities[idx], chain.right[time].q, join_work.rhs);
            finite(densities[idx]);
            valid[idx] = 1;
        }
        return densities[idx];
    }
    static void complement(Mat &dst, const Mat &src) {
        metric_into(dst, src, true);
        for (auto &val : dst.data)
            val = -val;
        for (int idx = 0; idx < dst.rows; ++idx)
            dst(idx, idx) += 1.;
    }
    void solve_holes(const Chain &chain, int start, int end, Mat &hu, Mat &hd) {
        if (start == end) {
            hu = equal(chain, start);
            complement(hd, hu);
        } else {
            if (end != cached_end || start > cached_start) {
                coordinates(chain.left.bare[end], chain.right[end], join_work, xu, false);
                coordinates(left.bare[end], right[end], join_work, xd, false);
                cached_end = cached_start = end;
            }
            for (int cut = cached_start - 1; cut >= start; --cut) {
                triangular_into(chain.upper[cut], xu);
                triangular_into(upper[cut], xd);
            }
            cached_start = start;
            gemm(hu, chain.right[start].q, xu);
            gemm(hd, right[start].q, xd);
            finite(hu);
            finite(hd);
        }
    }
    void prepare_triple_edges(const Chain &chain) {
        if (edges_ready)
            return;
        for (size_t i = 0; i < edge_holes.size(); ++i) {
            const auto &edge = times.triple_edges[i];
            solve_holes(chain, edge.first, edge.second, edge_holes[i][0], edge_holes[i][1]);
        }
        edges_ready = true;
    }
    void edge(const Chain &chain, int start, int end, Mat &hu, Mat &hd, Mat &gu, Mat &gd) {
        const int idx = edges_ready ? times.edge_index(start, end) : -1;
        if (idx < 0) {
            solve_holes(chain, start, end, hu, hd);
        } else {
            hu = edge_holes[idx][0];
            hd = edge_holes[idx][1];
        }
        metric_into(gu, hd, true);
        metric_into(gd, hu, true);
    }
    const std::array<Mat, 8> &greens(const Chain &chain, int start, int end) {
        need(start >= 0 && start <= end && end <= chain.length, "invalid time pair");
        auto &[u1, d1, u2, d2, hu, hd, gu, gd] = greens_work;
        u1 = equal(chain, start);
        u2 = equal(chain, end);
        complement(d1, u1);
        complement(d2, u2);
        edge(chain, start, end, hu, hd, gu, gd);
        return greens_work;
    }
    const std::array<Mat, 18> &greens_triple(const Chain &chain, int t1, int tm, int t2) {
        need(!edge_holes.empty() && 0 <= t1 && t1 <= tm && tm <= t2 && t2 <= chain.length,
             "invalid or unprepared triple");
        prepare_triple_edges(chain);
        int p = 0;
        for (int t : {t1, tm, t2}) {
            triple_work[p] = equal(chain, t);
            complement(triple_work[p + 1], triple_work[p]);
            p += 2;
        }
        for (const auto &e : {TimeSlots::Edge(t1, tm), TimeSlots::Edge(tm, t2),
                              TimeSlots::Edge(t1, t2)}) {
            edge(chain, e.first, e.second, triple_work[p], triple_work[p+1],
                 triple_work[p+2], triple_work[p+3]);
            p += 4;
        }
        return triple_work;
    }
};
struct Effective {
    Z vev = 0;
    Mat up, dn;
    explicit Effective(int dim) : up(dim, dim), dn(dim, dim) {}
};
struct CorrelatorEstimator {
    const Tables &tbl;
    const TimeSlots &times;
    std::vector<std::vector<Effective>> endpoints;
    std::vector<unsigned char> valid;
    Mat lhs, rhs, gt, lt, zu, zd, base_u, base_d, yg, yh, other, l0, m0, ll, second;
    CorrelatorEstimator(const Tables &model, const TimeSlots &slots)
        : tbl(model), times(slots),
          endpoints(slots.count, std::vector<Effective>(4, Effective(2 * tbl.n))),
          valid(slots.count), lhs(tbl.n * tbl.n, tbl.modes), rhs(tbl.n * tbl.n, tbl.modes),
          gt(tbl.modes, tbl.modes), lt(tbl.modes, tbl.modes), zu(2 * tbl.n, 2 * tbl.n), zd(zu),
          base_u(zu), base_d(zu), yg(zu), yh(zu), other(zu), l0(zu), m0(zu), ll(zu), second(zu) {}
    void reset() { std::fill(valid.begin(), valid.end(), 0); }
    const std::vector<Effective> &effective(int time, const Mat &up, const Mat &dn) {
        int idx = times.slot[time];
        need(idx >= 0, "unregistered endpoint");
        auto &ops = endpoints[idx];
        if (valid[idx])
            return ops;
        for (auto &op : ops) {
            op.vev = 0.;
            op.up.zero();
            op.dn.zero();
        }
        int n = tbl.n;
        for (int mode = 0; mode < tbl.modes; ++mode) {
            auto partner = tbl.partner + mode * n;
            auto coeff = tbl.pair + mode * n;
            int group = tbl.group[mode];
            for (int aa = 0; aa < n; ++aa)
                for (int bb = 0; bb < n; ++bb) {
                    int ar = partner[aa], br = partner[bb];
                    if (!coeff[aa] || !coeff[bb])
                        continue;
                    double wt = coeff[ar] * coeff[br];
                    for (int vr = 0; vr < 2; ++vr)
                        for (int vc = 0; vc < 2; ++vc) {
                            Z uc = wt * up(2 * ar + vr, 2 * br + vc),
                              dc = wt * dn(2 * ar + vr, 2 * br + vc),
                              value = uc * dn(2 * aa + 1 - vr, 2 * bb + 1 - vc);
                            auto inc = [&](Effective &op, double scale) {
                                op.vev += scale * value;
                                op.up(2 * bb + 1 - vc, 2 * aa + 1 - vr) += scale * uc;
                                op.dn(2 * bb + 1 - vc, 2 * aa + 1 - vr) += scale * dc;
                            };
                            inc(ops[group], 1.);
                            if (!group)
                                inc(ops[3], tbl.stress[mode]);
                        }
                }
        }
        valid[idx] = 1;
        return ops;
    }
    void bubble(Mat &out, const Mat &up, const Mat &dn) {
        int n = tbl.n, count = tbl.modes;
        out.zero();
        for (int vr = 0; vr < 2; ++vr)
            for (int vc = 0; vc < 2; ++vc) {
                for (int mode = 0; mode < count; ++mode) {
                    auto coeff = tbl.pair + mode * n;
                    auto idx = tbl.partner + mode * n;
                    for (int aa = 0; aa < n; ++aa)
                        for (int bb = 0; bb < n; ++bb) {
                            lhs(aa * n + bb, mode) =
                                coeff[aa] * dn(2 * idx[aa] + 1 - vr, 2 * bb + 1 - vc);
                            rhs(aa * n + bb, mode) = coeff[bb] * up(2 * aa + vr, 2 * idx[bb] + vc);
                        }
                }
                gemm(out, lhs, rhs, 'T', 'N', 1., 1.);
            }
    }
    void pair(int start, int end, const std::array<Mat, 8> &greens, double *out,
              unsigned families = 7) {
        const Mat &u1 = greens[0], &d1 = greens[1], &u2 = greens[2], &d2 = greens[3],
                  &hu = greens[4], &hd = greens[5], &gu = greens[6], &gd = greens[7];
        std::fill_n(out, 60, 0.);
        Z trace_u = 0, trace_d = 0;
        if (families & 3) {
            metric_into(zu, gu);
            metric_into(zd, gd);
            if (families & 2) {
                gemm(base_u, zu, hd);
                gemm(base_d, zd, hu);
                trace_u = trace(base_u);
                trace_d = trace(base_d);
            }
        }
        int n = tbl.n;
        for (int ell = 0; (families & 3) && ell < 3; ++ell) {
            if (ell == 2 && n < 3)
                continue;
            Z flip = 0, current = 0, tensor = 0;
            tbl.each(ell, [&](int diff, bool trans) {
                for (int spin = 0; spin < 2; ++spin) {
                    const Mat &zz = spin ? zd : zu;
                    const Mat &gg = spin ? gd : gu;
                    const Mat &hole = spin ? hu : hd;
                    tbl.band(yg, zz, ell, diff, !trans);
                    tbl.band(yh, hole, ell, diff, trans);
                    if (families & 1) flip += trace2(yg, yh);
                    if (ell && (families & 1)) {
                        tbl.band(other, gg, ell, diff, !trans);
                        current += trace2(other, yh);
                    }
                    if (ell < 2 && (families & 2)) {
                        const Mat &base = spin ? base_d : base_u;
                        Z tr = spin ? trace_d : trace_u;
                        if (!ell)
                            tensor += tr * tr - trace2(base, base);
                        else {
                            gemm(l0, yg, hole);
                            gemm(m0, zz, yh);
                            gemm(ll, yg, yh);
                            tensor += .5 * (trace(l0) * trace(m0) + trace(ll) * tr -
                                            trace2(ll, base) - trace2(l0, m0));
                        }
                    }
                }
            });
            out[ell] = flip.real() / tbl.divisor(ell);
            if (ell)
                out[2 + ell] = current.real() / tbl.divisor(ell);
            if (ell < 2)
                out[8 + ell] = tensor.real() / tbl.divisor(ell);
            if (!(families & 1)) continue;
            auto vec = tbl.harm + 3 * ell * n;
            Z o1 = 0, o2 = 0, conn = 0;
            for (int row = 0; row < 2 * n; ++row) {
                double wr = vec[row / 2] * (ell == 2 ? 1 : signj(row));
                int ds = ell == 2 ? 1 : -1;
                o1 += wr * (u1(row, row) + double(ds) * d1(row, row));
                o2 += wr * (u2(row, row) + double(ds) * d2(row, row));
                for (int col = 0; col < 2 * n; ++col)
                    conn += wr * vec[col / 2] * (ell == 2 ? 1 : signj(col)) *
                            (gu(row, col) * hu(col, row) + gd(row, col) * hd(col, row));
            }
            out[5 + ell] = (o1 * o2 + conn).real();
            out[25 + ell] = o2.real();
            out[45 + ell] = o1.real();
        }
        if (!(families & 4)) return;
        auto &ops1 = effective(start, u1, d1);
        auto &ops2 = effective(end, u2, d2);
        bubble(gt, gu, gd);
        bubble(lt, hu, hd);
        Z ladder[4][4]{};
        for (int row = 0; row < tbl.modes; ++row)
            for (int col = 0; col < tbl.modes; ++col) {
                Z val = gt(row, col) * lt(col, row);
                ladder[tbl.group[row]][tbl.group[col]] += val;
                if (!tbl.group[row] && !tbl.group[col])
                    ladder[3][3] += tbl.stress[row] * tbl.stress[col] * val;
            }
        for (int row = 0; row < 4; ++row) {
            auto &op2 = ops2[row];
            auto idx = row == 3 ? 19 : 10 + row;
            out[20 + idx] = op2.vev.real();
            out[40 + idx] = ops1[row].vev.real();
            gemm(l0, op2.up, gd);
            gemm(m0, op2.dn, gu);
            for (int col = 0; col < 4; ++col) {
                if ((row == 3) != (col == 3))
                    continue;
                auto &op1 = ops1[col];
                gemm(ll, op1.up, hd);
                gemm(second, op1.dn, hu);
                out[row == 3 ? 19 : 10 + 3 * row + col] =
                    (op2.vev * op1.vev + trace2(l0, ll) + trace2(m0, second) + ladder[row][col])
                        .real();
            }
        }
        for (int idx = 0; idx < 60; ++idx)
            need(std::isfinite(out[idx]), "nonfinite Wick measurement");
    }
};
}
