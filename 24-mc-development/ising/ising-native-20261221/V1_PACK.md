# 模糊球 Ising C++17 计算后端

解压后先在包目录执行 `sha256sum -c SHA256SUMS`。文件是 Linux x86-64 版本。Windows 上可以阅读和编辑源代码，计算请遵循项目计算节点与盲测规定。

## 使用哪个目录

- `candidate/` 含可直接加载的 CPython 3.9 扩展和对应 Python 入口。默认选择 C++。构建及选择说明在 `source/native/README.md`。
- `source/` 为可重新构建的源代码，包含模型约定和测试。原生测量的传播逻辑在 `native/kernel.hpp`，C++ 循环及记录编码在 `native/module.cpp`。
- `reference/` 仅含冻结 Python 基线的三个文件。`tests/` 和 `suite1/native/` 分别为冻结的代数测试和独立验证所用快照。
- `performance/` 只含软件检查状态及四组计时，没有原始观测和物理估计。完整提交号在 `versions.txt`。

## 构建与调用

在具备与解释器匹配的开发头文件的 Linux 计算环境中，从 `source/` 执行

```sh
make -B -C native PYTHON=/path/to/python
```

原有命令参数顺序为 `python -B -E -s boundary.py STAGE ABSOLUTE_NEW_DIR` 和 `python -B -E -s vector.py STAGE ABSOLUTE_NEW_DIR`。缺少扩展时会明确报错。可通过环境变量 `ISING_MC_BACKEND=python` 显式选择旧实现。正式计算须另行使用项目的隔离及分阶段流程。本包本身不会自动运行、扩展或发布实验。

## 已验证范围

仅固定两分量 Ising 模型的 N = 5、h = 3.160、V₀ = 9.5、V₁ = 2.0、β = 0.5、Δτ = 0.025 试算。原始文件和汇总在三个试探态上逐字节一致。完整进程配对加速比中位数为标量 1.75 倍、向量 1.43 倍，测量循环为 15.24 倍和 17.51 倍。每个入口均运行四对相同输入。性能只适用于此次配置，未产生新的独立统计证据。
