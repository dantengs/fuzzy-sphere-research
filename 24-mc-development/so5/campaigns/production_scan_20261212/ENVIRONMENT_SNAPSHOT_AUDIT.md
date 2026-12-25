# Pilot 复算环境快照核验

2026-12-12 · 此记录只涉及新建 NAS 副本，没有删除或修改已有源数据。

## 冻结核心与运行库

NAS 目录 `/archive/dqcp_pilot_runtime_20261212_3nsoqfnx` 保存原 pilot 的完整 release 及原 BLAS、其依赖的 libgfortran 和 libquadmath 三份运行库。413 个常规文件合计 44,505,491 字节，源端复制前后哈希一致，NAS 文件逐一读回验证，另由独立进程再次读取全部文件验证。

原 `freeze.sha256` 的摘要为 `6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280`，文件本身原样保留。其 BLAS 条目为工作盘绝对路径；归档清单另将它映射至 `runtime/libscipy_openblas64_-99b71e71.so`。迁移后的文件须按映射验证，不能直接把原冻结清单视作可无条件迁址的清单。

独立清单 SHA-256 为 `256a806d0e00be78795bfad29c76a5ec54b96191ddb1be90368aa56382d984f0`；原始清单和完成回执分别保存在本地 manifest (`nas_runtime_manifest_20261212.json`) 和 receipt (`nas_runtime_complete_20261212.json`)。

## Python 解释器、环境及节点依赖

NAS 目录 `/archive/dqcp_python_environment_20261212_gznsb7qw` 的 `python-environment.tar` 包含 venv 和 `/usr/lib64/python3.9` 标准库。清单共 14,922 项：13,728 个文件、1,189 个目录和 5 个符号链接；记录每个文件 SHA-256、链接目标，以及归档中的 804 个硬链接目标。原始环境复制前后逐文件哈希核对，tar 的每个文件与链接均读回验证。

两台实际 pilot 计算节点各有独立 `*-system-v2.tar`，每份包含 17 个解析后的系统依赖或解释器实体。节点清单记录 CPU、内核、glibc、实际分析模块导入时的加载路径、C++/BLAS/Python 的动态依赖，以及别名、真实路径、SHA-256 和 ELF build ID。三个归档和清单再次由独立进程读取并核验 SHA-256。

独立清单 SHA-256 为 `ecf318e1f649aa5b28d70583db6dfc43ba7fcbcb34ed9bc059449c1d7736ab91`；原始清单与完成回执保存在本地 manifest (`nas_python_environment_manifest_20261212.json`) 和 receipt (`nas_python_environment_complete_20261212.json`)。计算节点没有 `tar` 命令，首次系统依赖打包失败，遗留的 0 字节占位文件已在清单中记录；随后改用节点 Python 的 tarfile 打包、核验完成，未删除该占位或任何源文件。

## 使用边界

venv 含指向 `/usr/bin/python3` 的绝对符号链接和原路径 shebang。系统依赖集合来自本轮 C++/BLAS/Python 的 `ldd` 和代表性分析模块导入时的实际加载文件，不保证未来任意代码路径的全部依赖都已覆盖。归档的系统库不能直接替代目标系统环境；需要在隔离环境恢复并重新运行 benchmark 和实际链重放，才能建立对应环境的可复现证据。不同 CPU、系统库或运算路径不保证逐位一致。
