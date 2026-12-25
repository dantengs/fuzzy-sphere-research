# blind_pd_pipeline v0.5.0：正式冻结版本（2026-10-25）

正式的盲分析代码，即 v0.4.1 加 descendant_span_v1 选项 B。用户于 2026-10-25 决定采用。说明见 `docs/RELEASE_v0.5.0.md`。

- 正式入口：`<冻结 venv>\python.exe -X utf8 -B -m blindpd.formal config\blind_v7.json <新的空输出目录>`，cwd 为本目录。
- 代码清单为 `CODE_MANIFEST_v0.5.0.sha256`，冻结记录为 `FROZEN_CODE_v0.5.0.json`；冻结规则登记在 `FROZEN_RULES.sha256`。
- 代码和 config 均为只读。要改动必须另立新版本目录。
- 性质：冻结后的方法修订，不是严格独立的盲分析。