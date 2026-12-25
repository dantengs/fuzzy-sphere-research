# Exact-L 后 SO(5) 分解：现有 solver 的 seed 陷阱

2026-09-21，只读源码审查；未启动计算，未改生产实现。

用户最新锁定的目标是：**在现有 exact-L 基础上分解 SO(5) 表示，得到较小基底，并在该基底内作用 H 和求谱。** 本次不继续罚项、滤波或其他替代路线的设计。

## 已核实的问题

`packages/FuzzySphereCore/src/solvers.jl` 的 `lowest_states` 将 `seed` 视为求谱提示，而不是指定不变子空间：

- 初始化时先追加 seed，随后无条件追加完整输入空间的随机方向（约第 155–163 行）。
- 迭代残差无法增加方向时，再次追加完整输入空间的随机方向（约第 218–224 行）。
- `method=:auto` 的小尺寸分支会直接装配整个传入算符并求谱，不以 seed 限定空间。

因此，即使传入纯 SO(5) singlet 的 seed，只要算符仍定义在原 compact 空间，当前 solver 也会重新引入其他 SO(5) 表示。不得把这种调用称为 SO(5) 子空间求谱。

## 对锁定路线的实现要求

SO(5) 分解必须先给出明确的约化基底/等距映射 B；传给 `lowest_states` 的算符尺寸应是约化维数，并实现 `v -> B† H B v`，或等价的直接约化作用。此时随机补充发生在小基底坐标中，不再泄漏到其他表示，现有 solver 可以保留。

可复用接口：

- `SO5DQCP.hamiltonian(s,V0;compact=true,isometry=U,parallel=true)`：现有 compact H 作用。
- `FuzzySphereCore.IsometryAction(operator,source,target=source)`：矩阵自由的等距映射前后收缩。
- `SO5DQCP.so5_casimir(s)`、`flavour_charge(source,target,F)`：分解构造与独立物理检查所需的现有算符接口。
- `lowest_states`：在真正约化坐标内求谱并检验 H 残差；seed 本身不承担 SO(5) 分解。

本报告没有证明小基底构造在 N8/N10 的资源可行性，也没有运行分解或求谱。上述接口复用不能替代对 B 的完整性、正交性、SO(5) 量子数及 H 不变性的验证。
