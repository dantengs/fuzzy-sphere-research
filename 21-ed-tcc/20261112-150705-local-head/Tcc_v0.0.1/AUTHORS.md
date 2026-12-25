# Contributors

| Contributor | GitHub | Contribution |
|---|---|---|
| Repository owner | [dantengs](https://github.com/dantengs) | scientific direction, review and decisions, cluster production runs |
| Claude Code (Anthropic) | [claude](https://github.com/claude) | Tcc v0.0.1–v0.3.1: `src/`, `bin/`, `bench/`, `test/`, `tools/`, `configs/`, `docs/` (see the commit history) |
| Codex (OpenAI) | [chatgpt-codex-connector[bot]](https://github.com/apps/chatgpt-codex-connector) | the earlier Zhou v0.0.x production code (KK projection, OPE, coupling tuning, N11 CPU optimisation) from which Tcc was derived: verbatim copies in `kk/` and `ope/`, ported parts in `src/kkstage.jl`, `src/ope.jl`, `src/tuning.jl`, `src/ZhouGenerator.jl`, `src/so5_c2_density_phase.jl` |

Codex's work was committed under the owner's identity in the original repository (branches `codex/*`), so those commits do
not carry Codex's name; this file, and the commit that added it, record the credit.

中文：仓库所有者负责科学方向、审查与决策、集群生产计算；Claude Code 编写 Tcc v0.0.1–v0.3.1；Codex 编写了 Tcc 所依据的早期
Zhou v0.0.x 生产代码（`kk/`、`ope/` 为原样副本，`src/` 中的 KK、OPE、tuning 等由其移植）。Codex 的提交当时以仓库所有者的
身份提交，所以 git 历史中没有它的名字，本文件及添加它的提交记录这份署名。
