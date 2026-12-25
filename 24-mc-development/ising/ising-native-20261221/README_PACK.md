# 双分量模糊球 Ising 蒙特卡洛的 C++17 后端

本地工程交付，面向 Linux x86-64。先看性能及适用范围 (`PERFORMANCE_ZH.md`)或用浏览器打开离线计时图 (`Ising_speed.html`)。试算范围为 5 个轨道、5 个费米子、两个标量试探态和一个向量试探态。程序和数据分开存放，没有实验观测值、历史 MC 文件或参考能谱。

## 如何选择

| 需求 | 对应文件 |
|---|---|
| 保留 Python 命令、随机数接口和汇总约定 | candidate/ 下的 boundary.py 和 vector.py 默认加载 C++ 扩展 |
| 直接运行已备好的固定试算，不加载解释器 | linux/ising-standalone (`ising-standalone`) 与 linux/inputs/ 中对应的一个输入包 |
| 阅读、重编译和核查 | 完整源码 · 扩展说明 (`README.md`) · 独立版说明 (`README.md`) · 旧版测试 (`README.md`) |
| 与冻结基线核对 | 原始 Python 入口 · 原始测试 · 独立验证源码 · 版本 (`versions.txt`) |

## 文件完整性和部署

在 Linux 解压目录运行以下纯文件核验命令。请先将压缩包本身与单独提供的 SHA-256 值核对。包内散列可检查传输出错，不能证明文件来源。

```sh
sha256sum -c SHA256SUMS
(cd linux/inputs && sha256sum -c inputs.sha256)
test -x linux/ising-standalone
```

如果解压程序丢失权限位，经核验后可恢复执行位。计算使用项目认可的计算节点，遵守 盲法规定 (`AGENTS.md`) 和分阶段流程，标准输出、错误流及输出目录均须隔离。以下仅说明接口，不能替代独立核查和运行授权。每次使用新的私有输出路径，不自动重试，不覆盖已有数据。

### 默认扩展

扩展文件适用于 Linux x86-64 的 CPython 3.9。本次测试使用 3.9.25、NumPy 2.0.2 和 SciPy 1.13.1。默认加载失败就退出。仅显式设置 `ISING_MC_BACKEND=python` 才会选原循环。原单独的 series.py 算法保持不变。

在独立工作区从 `candidate/` 调用，`$SECTOR` 为 `boundary` 或 `vector`，`$OUT` 为尚不存在的绝对目录名，父目录已存在。

```sh
"$PYTHON" -B -E -s "$SECTOR.py" pilot "$OUT"
```

### 独立程序

`boundary.pack` 和 `vector.pack` 由锁定的准备器另行生成，分别保存模型、试探态、算符、已认证的提议率、归一化信息及抽样前的随机数状态。准备过程零抽样。两份输入均已通过无抽样解析器、与核验过的输入逐字节比较及传输校验。它们不包含试算结果。复制时仅将独立程序和当前入口的输入包放入隔离环境。令 `$PACK` 指向对应包的绝对路径。

```sh
./ising-standalone "$SECTOR" pilot "$PACK" "$OUT"
```

运行时使用系统的 libstdc++、libm、libcrypto.so.3 等库，详见 动态依赖清单 (`ising-standalone.ldd`)。无需解释器。只有构建和重新准备输入需要固定的 Python 与 NumPy 环境。兼容输出中的 Python 与 NumPy 字段描述输入准备环境。运行记录应区别标明独立的 C++ 程序。独立版只接受 `pilot`，重复使用同一包会重放同一序列。

### 重建和验证

从 `source/` 分别构建。设置 `PYTHON` 为锁定解释器的绝对路径，开发头文件须相匹配。两种构建需要的头文件和库见各自说明。

```sh
make -B -C native PYTHON="$PYTHON"
make -B -C native/standalone all check-pack probe PYTHON="$PYTHON"
```

验证程序只提供源代码。两类原生程序均使用 GCC 11.5.0，关闭 fast-math 和乘加融合。扩展及独立程序的构建命令、静态库与头文件散列、系统库散列在 provenance/ 中。带 portable 后缀的日志将机器专用目录替换为路径变量。头文件清单和构建清单按各自源码或依赖根目录记录，整包校验以根目录 SHA256SUMS 为准。

预编译验证和最终编译的三个 ELF 文件散列不同。逐字节核查发现，区别仅为非运行时符号字符串表中 crt1.o 的作业临时目录。两套摘要均保留，实际对照与交付均使用 binary.sha256 中的最终版本。NumPy 的 libnpyrandom.a、libnpymath.a 静态链接到独立程序，OpenSSL 使用系统动态库，相关声明见 licenses/。

扩展核验协议 (`PROTOCOL.md`)和独立版核验协议 (`PROTOCOL.md`)定义了前置检查、重放、计时和分组规则。仓库历史文档中提及的独立精确对角化和科学判定流程属于原课题，本软件包不执行这些流程，不替代原实验档案。
