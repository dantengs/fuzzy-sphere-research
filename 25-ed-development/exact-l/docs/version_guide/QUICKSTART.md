# 如何选择与复现一个版本

这是当前 v0.1.15 接口的说明模板，不会自动提交集群作业。历史版本的字段和能力需查其具体源码。

## 选取快照

1. 在总索引选择版本，并记录 tag/完整提交。历史分支名不能单独作为冻结身份。
2. 使用独立源码 checkout/快照，固定 Julia 与实际 FuzzifiED/Manifest。不要切换或清理正在计算的工作目录。
3. 核对 `src/version.jl`、完整源码摘要、模型定义及所加载物理库。
4. 固定 N、g、段基底、块、宇称和请求窗口，再确定新输出位置及单写入者锁。

以当前标签为例，可只读检查：

```powershell
git rev-parse refs/tags/Tcc_v0.1.15
git show Tcc_v0.1.15:Tcc_v0.0.1/src/version.jl
git show Tcc_v0.1.15:Tcc_v0.0.1/configs/example_N6.toml
```

当前对话核对的提交为 `6e2f75ef925f948d89c66496611316958bf7da47`。规范树哈希 `b68f728b8a3fe9e59aad2f5691d292e78517b69a9390f2e9df50d952b360ecb7` 对应那个完整 Tcc 源码目录；给目录加入文件后摘要可能改变。

## 配置模板

以下为独立 N6 示例。替换输出路径并固定环境后才能运行；线程数是示例，不能推断为任意机器最优值。

```toml
[run]
N = 6
g = 0.95
out = "/path/to/new/N6_run"

[basis]
segment_checkpoint = ""

[spectrum]
lmax = 2
nev = 12
exchange = true
tol = 1e-10
residency = "all"
concurrency = 1

[threads]
native = 8
action = 64
workers = 64
tile = 64
build_blas = 16
solver_blas = 16

[targets]
initial_nev = 12
max_nev = 256
guard = 1e-5
independent_check = true

[ope]
half = true
threshold = 0.25
```

空基底路径表示在新输出内创建本次基底。复用旧态时必须提供其准确保存基底，不能用空路径重建替代。较早版本可能没有部分字段或完整 OPE 锚点。

```bash
julia --startup-file=no --project=<固定环境> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml
julia --startup-file=no --project=<固定环境> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml targets kk ope summary
```

## 扩大窗口

v0.1.14 起，可以增大 `nev/parity_nev/block_nev/blocks` 并设 `spectrum.extend = true`。原始 source 向量应另做逐列字节 SHA 保留检查。不可同时更换 N、g、基底或其他核心物理条件并把操作当作原窗口扩展。

当前 v0.1.15 的通用 target/attempt 缓存身份检查有已知不足。真实高 N 扩窗应使用独立输出、明确导入已完成 source，避免导入未重新绑定新要求的 attempt/check 缓存，并增加外部 source/target 门禁。`--force` 不保证底层全部缓存自动失效。

Job3376 的专门配置仅适用于同一 N11、g、冻结基底和 720→739 态目标；不能把它作为任意 N 的提交模板。

## 按目标选版本

| 目标 | 首选阅读 |
|---|---|
| 追溯原始 N10 sparse/ARPACK 结果 | 三份 zw 归档 |
| 复现纠正 Casimir 的稳定源谱 | Zhou_v0.0.3-freeze |
| 复现已有严格 N11 KK/OPE | Zhou_N11_CPUOpt 的3270验收 profile |
| 使用统一配置、调优及高阶 φφ 塔 | Tcc v0.1.15，附完整门禁 |
| 研究段构建速度 | Tcc v0.0.1–v0.1.3及构建证据 |
| 研究PH、eigen!或symbolic项优化 | 对应实验分支，独立验收后再采用 |

[总索引](README.md) · [物理与验收](PHYSICS_AND_VALIDATION.md)
