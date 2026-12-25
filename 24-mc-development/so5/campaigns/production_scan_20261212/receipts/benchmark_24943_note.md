# 第三节点独立库标杆

- 2026-12-12，集群独立快照 `/scratch/researcher/dqcp_pilot_quad_20261212.9Y2zLc/release`；快照清单 SHA-256 `104cb91d11e75237e821f850f28c684b85d9c2a6ffb2d7c57f007be324b8edce`。
- 核心 SHA-256 `bfc7c5f49397f8648b236089e660215ed09b44b549770131984440f8dbd330ec`；冻结 `libquadmath.so.0` SHA-256 `bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2`。
- benchmark 作业 24943，目标 `epyc7j13-256-0`，请求 1 CPU、4 GiB；提交后作业仍未启动时，仅对该标杆执行 `scontrol update JobId=24943 TimeLimit=00:20:00`，原时限 72 小时。未修改科学作业。更新后状态 PENDING，调度器预测 2026-12-12 18:36:24 开始，预测不是保证。
- 实际结果失败：audit 退出码 1。标杆中的 `frontend.run` 为 C++ 子进程创建极简环境，没有传递作业脚本设置的 `LD_LIBRARY_PATH`，子进程以退出码 127 报 `libquadmath.so.0` 无法加载。其他独立检查成功不能弥补该失败；此快照不得用于该节点的科学链。拟使用新快照为可执行文件设置相对于其自身的运行库路径，并重新进行完整标杆。
- 修复测试使用新快照 `/scratch/researcher/dqcp_pilot_rpath_20261212.EAYLCB/release`，冻结清单 SHA-256 `ace2612a7000e4da7662252f7fd17a228e8fcc7125171bb98f9560ae473f3a65`；在链接时固定 `$ORIGIN/../src/cluster` 的 RPATH，且将 libquadmath 实体纳入冻结清单，不修改源代码物理算法。核心二进制 SHA-256 因链接路径改变为 `3bf43e8dabdf6be24e5b345db7785379fa8a20e532b92ca087db87e061ead04c`。
- 已在目标节点用极简环境 `env -i` 的 `ldd` 确认指向该快照中的固定库；标杆作业 25235 请求 20 分钟，截至 2026-12-12 17:04 仍 PENDING (Resources)。极简环境加载验证不能代替完整标杆，禁止将其描述为通过或在验收前用于科学链。
