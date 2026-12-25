# C++17 CPU parity engine

## Opt-in four-channel Strang propagation and FSS observables

`Engine(..., propagator="strang4", fss_lmax=12)` and `run_chains_cpp`
accept the same options (`1 <= fss_lmax < N`). Defaults retain the joint
exponential and the original eight midpoint columns. The additional packed
`fss_samples` array has shape `[sweeps, chains, 3*(fss_lmax+1)+1]`: longitudinal,
transverse, and current spectra for `L=0..fss_lmax`, followed by the exact
`m5_pow4` Wick moment. Spectra use `1/N**2`; the fourth moment uses `1/N**4`.
In particular `N**2 * s_curr[L=1]` equals `current_J(tau=0)`.

Strang fields are stage-major, with `N**2` independent real fields for each
active factor in `(0,1,2,3,2,1,0)` order. Channels zero through two use half
steps; channel three uses a full step. Exactly zero couplings are omitted,
leaving two stages at `g=0`, five at `g=4`, and seven in the interior. The
product is `F0 @ F1 @ ...`, matching Python. All factor exponentials have
dimension `N`; channel three's opposite block is the adjoint of its unitary
block. Composite factors obey the existing `J` metric identity to roundoff.

The Strang `mala` option uses the Gaussian prior drift `-x`. It retains the
full determinant target, Gaussian prior, and reverse proposal correction in
Metropolis acceptance; it is valid MH but does not use a determinant force.
The joint-mode drift is unchanged. Replay, live sampling, operator plans,
raw OPE and compact OPE all support the extended options. All new matrix and
vector workspaces are allocated before audited sweep loops.

`dq_tables`, old entrypoint signatures, and old observable layouts are
unchanged. New symbols `dq_run_extended`, `dq_run_live_extended`, and
`dq_run_live_extended_accum` receive a separate `dq_extended_config` and a
separate FSS output buffer. `dq_layer_extended` and `dq_measure_fss` expose
deterministic validation paths, wrapped by `Engine.layer` and
`Engine.measure_fss`. Run `test_strang4_fss` against both normal and
`DQCP_AUDIT_NEW=1` builds for dense exponential, full determinant acceptance,
Wick moment, current normalization, and full `L=12` allocation checks.

## Operator measurements

`Engine(n, g, dt)` and `run_parallel(..., engine="cpp")` retain the legacy
measurement layout. Pass `higher_order=True` for the baseline plus the seven
convention-1 channels available at that sphere size. Pass `operators=...` to
supply a complete ordered plan. For example, this adds an octupole insertion
to the extended preset at N=6.

```python
from cpp_cpu.operators import SpinRaisingInserted, extended_high_rank_operators
from cpp_cpu.wrapper import Engine

ops = extended_high_rank_operators(6) + [SpinRaisingInserted("L3_t4", 4, 3, "tau_y")]
engine = Engine(6, g=1.0, dt=0.04, operators=ops)
run = engine.sample(8, 4, 2, 4, seed=123, tau_steps=[0, 2])
curve_by_chain = run["correlator_data"]["means_2pt"]["L3_t4"]
```

| Spec | Convention |
| --- | --- |
| `SpinFlip1Body(name, L, valley)` | Sum over both spin orientations. The optional magnetic average divides by $2L+1$. |
| `Diag1Body(name, L, valley, spin_sign)` | $M=0$ density insertion. Returns the two-point function and both endpoint means. |
| `OneBodyCustomMatrix(name, A_L, A_R=None, kind="diag")` | Dense orbital×valley matrices with $A_L^\dagger$ at the late end. Omitting $A_R$ uses $A_L$. Choose `flip` for the spin sum or `diag` for the signed density and both endpoint means. |
| `PairSingletBlock()`, `PairStress()` | Reference singlet block in the available V0, V2, V4 basis and the stress correlator, including endpoint means. |
| `SpinRaisingPure(name, rank)` | Spin average of $e_r(H^\dagger H)$, with $1/r!$ in each operator. |
| `SpinRaisingInserted(name, rank, L, valley)` | One spherical-harmonic insertion per end, with $1/(r-1)!$ in each operator. |
| `SpinRaisingCustomMatrix(name, rank, A_L, A_R)` | Dense independent $2N\times2N$ matrices, ordered by orbital then valley. The kernel adjoints the left matrix. |

An operator amplitude `scale` contributes its square to the two-point function.
The raising families include a spin average of one half. Thus the unscaled
rank-one pure correlator equals half of `phi_perp`, and rank two with amplitude
two gives the normalization of `tensor_T`. The standard preset selects the
original arithmetic for `tensor_T` and `dT` to preserve replay bit identity.
A freshly constructed pure or inserted spec uses the SVD evaluation by default.
The spatial families accept a complex valley matrix or `tz`, `id`, `tau_x`,
or `tau_y`. The projected harmonic bands cover $0\le L<N$.

For a complex cross-correlator, add two `SpinRaisingCustomMatrix` specs with
distinct names and `component="real"` and `component="imag"`. Both reuse the
same transformed insertion matrices. Each component passes through the existing
real-valued chain statistics. `measure_pair_cpp(n,g,dt,greens,operators=ops)`
also accepts unbatched or chain-batched matrices and returns the two-point, late
endpoint and early endpoint dictionaries. For an SVD plan it checks both
displaced identities $G_\uparrow=JH_\downarrow^\dagger J$ and
$G_\downarrow=JH_\uparrow^\dagger J$.

The plan ABI adds `dq_run_plan`, `dq_run_live_plan`, and `dq_measure_pair_plan`.
Each time pair has three rows of plan-dependent width. The ABI validates the
declared width of each channel. `CompiledPlan` supplies ordering, shapes and
native lifetimes. `unpack_plan` and `aggregate_plan` use that same layout.
Checkpoints and shards record a fingerprint covering geometry, ordering,
normalizations, topology, and matrix contents. Legacy runs continue to accept
their earlier metadata. To add a Wick topology, put one registered evaluator in
`cpp_cpu/plugins/*.cpp`, rebuild the library, and select it with `PluginOperator`.
The registration and workspace contract have a complete example in
[the plugin guide](OPERATOR_PLUGINS.md).

### Why the single-insertion formula works

Write the two singular-vector insertions as $B=V^\dagger A_L^\dagger J V$
and $C=U^\dagger J A_R U$. In the exterior-power basis indexed by
size-$r$ subsets $S$, the first derivative of $\wedge^r(I+xB)$ has diagonal
element $\sum_{i\in S} B_{ii}$. An off-diagonal element is nonzero only if
the subsets differ by one replaced index. The same permutation sign appears
twice in the product with the derivative for $C$. Writing
$D_i=\sigma_i^2$ and $D_S=\prod_{i\in S}D_i$, the mixed coefficient is

$$
\sum_{|S|=r} D_S\Big(\sum_{i\in S}B_{ii}\Big)\Big(\sum_{j\in S}C_{jj}\Big)
+\sum_{i\ne j}B_{ij}C_{ji}\sigma_i\sigma_j
\sum_{\substack{|T|=r-1\\i,j\notin T}}D_T .
$$

Expanding the first sum at equal and unequal indices gives the one-index
$e_{r-1}$ and two-index $e_{r-2}$ terms. At rank one the expression reduces
to $\mathrm{tr}(B\Sigma C\Sigma)$. The implementation factors the elementary
coefficients using positive prefix and suffix recurrences with binary-scaled
mantissas. Full-vector LAPACK workspaces are sized before the sweep, and a pair
shares each requested SVD and insertion transform. Signed and complex
insertions can have genuinely vanishing matrix elements.

The full SVD starts with LAPACK `zgesdd('A')`. If it fails to converge, or
the smallest singular value is at most `64*d*eps` times the largest nonzero
singular value, the kernel recomputes both vector bases and all singular values from
the original matrix with `zgesvd('A','A')`. This avoids the artificial tail
that divide-and-conquer can produce on graded matrices. Both workspaces are
queried at setup. The threshold selects a driver and preserves small nonzero
values. Accuracy for a dense matrix still depends on the precision of its
input entries and their reduction to bidiagonal form.

## Same-sweep three-point measurements

`standard_ope_specs(n)` selects the available pure, singlet, Ward and current
channels. `build_time_triples` returns chronological slice triples and their
two-point pairs, including the reflected endpoints needed for normalization.
The wrapper adds the pairs and the operators from `required_two_point_operators`
to the same measurement schedule.

For live production, pass `store_raw_ope=False` to `run_chains_cpp`. C++
accumulates each measured pair and triple into per-chain weighted sums and
returns `raw_triples=None`. Pair and triple storage is independent of sweep
count. The usual per-sweep weights and midpoint samples are still returned.
The default `True` retains the raw triples for replay or inspection. Both
paths supply the same `correlator_data` and `ope_data` to the Python jackknife.

```python
from cpp_cpu.ope import build_time_triples, standard_ope_specs, summarize_ope_correlators
from cpp_cpu.wrapper import Engine

triples, pairs = build_time_triples(12, [2], [2])
run = Engine(3, 1.0, 0.04).sample(12, 4, 2, 4, seed=19,
    ope_operators=standard_ope_specs(3), ope_triples=triples)
ward = summarize_ope_correlators(run["ope_data"])["channels"]["ward_Q"]["ward_ratio"]
print(ward["value"], ward["se"])
```

| Three-point spec | Operator convention, ordered late, middle, early |
| --- | --- |
| `TripleSpinRaisingPure(name, rank1, rankm)` | $T_{r_1+r_m}^\dagger T_{r_m} T_{r_1}$ with $T_r=(B^+)^r/r!$. The two spin orientations carry weight $1/2$ each. The legacy `tensor_T` operator is $2T_2$, so its two-point norm is four times the unit-scale $T_2$ norm. |
| `Triple1Body` | `flip_diag_flip` or `diag_diag_diag`. Custom terms supply $(A_2,A_m,A_1,w)$ and insert $(A_2^\dagger,A_m,A_1)$. For flip endpoints the conjugate orientation of the triple defaults to the middle spin sign. |
| `TripleSpinRaisingPairSinglet(name, rank, singlet)` | Equal-rank endpoints around the middle insertion. Indices 0, 1, 2, 3 select the contact pair, $V_2$, $V_4$ and stress, respectively. |
| `TriplePluginOperator(name, opcode)` | Selects a registered native contraction. Its author defines the component and normalization conventions. |

`CompiledTriplePlan` resolves mode weights and interns row-major `complex128`
matrices before calling C++. Its SHA-256 fingerprint includes $N$, the specs and
the resolved terms. The sweep reads these tables without Python callbacks.
`wigner_3j` and `clebsch_gordan` use exact factorial and rational arithmetic
before rounding the final coefficient. `harmonic_matrix(n,L,M)` uses projected
$Y_{LM}/Y_{00}$, with the identity at $L=0$. The scalar coupling includes
$(-1)^{M_2}\langle L_m M_m,L_1 M_1|L_2,-M_2\rangle/\sqrt{2L_2+1}$.
The two $1\otimes1\otimes0$ current presets apply another $1/\sqrt{3}$ to
give the arithmetic magnetic average. Built-in triple scales multiply the
three-point value once. [Python specifications](ope.py)

`aggregate_ope` keeps extended-range weighted sums per chain and anchor.
`dq_reduce_weighted_xf` reduces raw samples, and `dq_run_live_plan_ope_accum`
reduces them during the live run. Both export canonical binary64 mantissas
and integer exponents, including sums outside the binary64 exponent range.
The live reducer accumulates exact integer products. The batch reducer can
certify a compensated dot product's final rounding and replays ambiguous
or extreme columns using the same integer arithmetic. Singlet triples reuse
the middle effective operator and factor each pair mode into two matrix
products. A rank-one singlet needs only the single-index coefficients.
`summarize_ope_correlators` subtracts the product of the ensemble outer and
middle means from the raw triple, term by term for coupled modes. Pure raising
triples have zero disconnected contribution. Each jackknife replicate drops
the same chain from the triple, the subtraction and the normalizing pairs.
With $l=t_m-t_1$ and $r=t_2-t_m$, the ratio is
$C_{\rm conn}/\sqrt{C_{\rm late}(2r) C_{\rm early}(2l) A_m}$.
By default $A_m$ is the middle two-point norm at separation $2\min(l,r)$.
It can also be fitted or supplied. Custom matrix triples require an explicit
normalization mapping. The unit-scale Ward check uses the raw triple divided
by twice the spin-averaged outer pair. Its exact value is one.
[Analysis implementation](ope_analysis.py)

To time both operations on the profiled geometry, run
`OPENBLAS_NUM_THREADS=1 python -m cpp_cpu.benchmark_ope --n 12` from the
repository root. It reports median direct-call latency (including workspace
setup) on a physical configuration and median `joint.result` time on 200
dense synthetic sweeps, 64 chains, 58 pairs and 18 triples. The default
benchmark allocates approximately 1.14 GB of raw data.

For finite-projection ED at $N=2,\ldots,5$, pass triples in physical imaginary
time to `exact_ope_correlators`. Use `ground_state_matrix_elements` for
eigenspace matrix elements. [Fock-space reference](ed_ope.py)

## Running spectroscopy

From the repository root, rebuild the shared library and run the audit. The
smoke suite includes high-rank operators at N=6.

```bash
make -C cpp_cpu -B libdqcp_cpu.so
make -C cpp_cpu audit PYTHON=python3
python3 cluster/run_cpp_high_rank_spectrum.py --suite smoke --preset extended \
  --out-dir /scratch/$USER/dqcp-smoke --add-operator ins:L3_t4:4:3:tz
sbatch cluster/epyc9755_high_rank_cpp.sbatch --suite ed_verify --preset higher_order \
  --out-dir /scratch/$USER/dqcp-ed
```

For distributed runs, choose the total `--chains` and use the same full task
configuration for every shard. Give each submission a distinct zero-based
`--shard-index` and the same `--shard-count`. Use `--merge-shards` with that
count after all shards finish. Reuse the task arguments for
`--extract-summary` or `--reconcile-richardson` so the runner can verify the
inputs against the requested fingerprints. The summary retains the underlying
finite-projection diagnostics and labels the cross-mesh uncertainty bound.

## Linux 基线与单核基准

在 WSL 内运行；不依赖历史模拟输出。所有生成物都放在本目录。

~~~bash
set -e
cd /mnt/e/research/DQCP_PQMC/cpp_cpu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/home/researcher/.dqcp_bench_venv/bin/python
make -B libdqcp_cpu.so
make audit PYTHON="$PY"
"$PY" -B -m unittest -v test_cpp_parity
"$PY" -B benchmark_cpp_vs_py.py --suite smoke --repeat 1 --output benchmark_smoke_v2.json
"$PY" -B benchmark_cpp_vs_py.py --suite all --repeat 3 --output benchmark_results_v2.json
~~~

**版本与验收**：宿主已完成 v1 的 93/93 组回放基线；仓内原有的 libdqcp_cpu.so 和 benchmark_results.json 不代表 v2。先重新编译，再按上面的命令分别运行分配审计、精度回放和单核计时。开发沙箱未执行 WSL 或 v2 基准。--output 只接受本目录下的 JSON 文件名；省略时沿用原脚本行为（覆盖 benchmark_results.json）。

## 分工与数据布局

- Python 只为原生路径准备固定表、随机数、输出数组和逐链跨 sweep 的加权归约。切片候选、两套桥分支、完整 QR/证书、前后向传播、中点与全部 Wick 收缩在 C++ 内执行。没有 Python 物理内核回退。
- Engine(n,g,dt).sample(length,chains,warmup,sweeps,seed=...) 生成与参考引擎同序的随机流。Engine.run(initial_fields,noise,uniforms,...) 接受外部回放，分别按 [L,C,F]、[warmup+sweeps,L,C,F]、[warmup+sweeps,L,C] 排列；不会修改调用方输入。step 支持标量或逐链向量。auto_tune_step 默认关闭，与参考一致。
- 原生 C ABI 见 engine.h；复矩阵在 ABI 边界为 C 顺序、交错实虚 FP64，内部为列主序。调用者负责正确的缓冲区长度和类型。返回 NULL 表示成功，否则为线程局部错误字符串；错误后丢弃输出。dq_run 修改 fields 和 steps；没有裸指针跨调用保留。dq_target 的 parameters 每项为 [log_pref,left_radius,right_radius]，第一个分量为裸目标，pref=0。
- 原始观测：decisions 含预热，samples 和 weights 不含预热；raw_pairs 的维度是 [生产 sweep,chain,pair,3,20]。三块依次是二点、晚端一点、早端一点；unpack 还原有定义的通道和 singlet 矩阵维度。correlator_data 提供按 tau 的逐链加权均值、精确端点均值、权重尾数和指数。不是生产 checkpoint 文件格式。
- 两个 bridge 的旋转与带表、contact 四元组、球谐带和 Hahn 模来自本地参考代码的初始化器，不自行重定义角动量约定。全部层的 J 恒等式、两种自旋在每个 cut 的 join 都会检查，不限于被测端点。

## 测速口径与限制

- 优先加载当前 NumPy 环境中的 ILP64 库；可用 DQCP_BLAS 指定同一文件或标准 LP64 OpenBLAS。缺符号或无法设单线程直接报错。基准将进程绑定到一个允许的 CPU，并检查 /proc/self/maps 和 OpenBLAS 实际线程数。允许 SciPy wheel 另载 LP64 OpenBLAS；基准逐库核验线程数，记录库路径，C++ 默认复用 NumPy 的 ILP64 库。
- short 覆盖 7 个 N、1/4/8 链、两种方法和两种桥权。depth 采用 (5,130)、(8,164)、(12,200)，dt=.04、bw=.25、n_anchors=1，测试 1 个预热、2 个生产 sweep；这是生产投影深度的正确性/性能抽查，不是热化或统计收敛研究。all 包含两组。
- 双方使用相同预生成随机带。wall_seconds 包含各自的初始化、全部采样、等时/不等时测量、加权归约和输出构造，不含共同的随机带生成。speedup 是未启用 Python PhaseTimer 的墙钟中位数之比。分阶段 slice 口径包括左右环境与跨切面检验；pair 口径摊入 Green 栈与 Wick 核，不含跨 sweep 加权归约。分阶段数据不代替端到端墙钟。
- v2 按实际矩阵 1-范数选择 Padé 3/5/7/9/13，只有超过 theta13 才缩放平方；不是 SciPy 的幂范数估计选阶算法。复 GEMM 可直接共轭转置/累加；证书保留完整基、两个实际残差、前缀上界和逐 cut 的奇异值检查。
- 每链持有固定大小的传播、桥、场和指数工作区。测量工作区在串行链间复用；每个新配置重建 down-spin 传播栈并清空密度/有效算符的有效标志，只为请求的端点留缓存。同一 sweep 已通过 J 检验的层不重复检验；独立构造仍逐层检查。
- make audit 单独构建 libdqcp_cpu_audit.so：GNU ld 包装本引擎的普通 C++ new/new[]，在 dq_run 的完整 sweep 循环（含测量）前后比较线程内计数。发现分配即抛错；不统计 Python、OpenBLAS 内部 malloc 或异常路径。正式计时不启用审计，不把静态检查当作实测。
- 禁止使用 -ffast-math / -Ofast 修改证书。单算子测试含绝对阈值，轨迹强制精确接受掩码；跨深度观测同时记录绝对误差并使用显式绝对/相对容差。误差不通过不会产生该 case 的 speedup。
