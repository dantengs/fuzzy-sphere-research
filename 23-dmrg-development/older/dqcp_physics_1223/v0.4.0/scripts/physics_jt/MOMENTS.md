# 以角动量矩估计截断成分

这一项是 N=6 的诊断。复用[第 44365 号作业的 12 个样本](../../results_cluster/physics_jt/project02)和滤波器，不进一步优化或挑选样本，不改变原始变分能量。大 N 既不做显式投影也不测混合估计。

固定 $L_z=L_0$，记 $D=L^2-L_0(L_0+1)$，最低非零值不小于 $d=2(L_0+1)$。P 投到目标角动量。归一态为 $\psi$，其错误权重为 $p=1-\|P\psi\|^2$。取 $\mu=\langle D\rangle$，$\nu=\langle D^2\rangle$。柯西不等式 $\mu^2=|\langle(1-P)\psi,D\psi\rangle|^2\le p\nu$ 与 $D\ge d(1-P)$ 给出

$$
q=\frac{\mu^2}{\nu}\le p\le u=\min(1,\mu/d).
$$

取 $x=(1-\mu D/\nu)\psi$，则 $Px=P\psi$，$\|x\|^2=\langle\psi,x\rangle=1-q$。若 $\nu=0$，在精确算术下必有 $p=0$，无需滤波。若 $u=1$，上述上界不足以保证分母非零，不使用下面的误差界。在线性组合 $\psi-aD\psi$ 中该 x 的错误角动量部分范数最小。

设 $r_O=\|(O-\langle O\rangle)\psi\|$，$E=\langle H\rangle$。构造单边混合估计

$$
E_m=\frac{\langle H\psi,x\rangle}{1-q}
=E-\frac{\mu}{\nu-\mu^2}\operatorname{Cov}(H,D),
\quad \operatorname{Cov}(H,D)=\frac{r_{H+D}^2-r_H^2-r_D^2}{2}.
$$

对于本项目的对易实算符和归一态，精确角动量投影能量为 $E_P=\langle H\psi,P\psi\rangle/(1-p)$。差向量 $x/(1-q)-P\psi/(1-p)$ 与 $\psi$ 正交，平方范数恰好是 $1/(1-p)-1/(1-q)$。因此

$$
|E_m-E_P|\le r_H\sqrt{\frac{p-q}{(1-p)(1-q)}}\le r_H\sqrt{\frac{u-q}{(1-u)(1-q)}}.
$$

在 N=6 同时检查 q、u 覆盖显式 p，直接混合测量与残差极化相等，两个混合误差界都覆盖与显式角动量投影的差。报告有符号差 $E_m-E_P$、原始 $E-E_P$、相对 ED 的偏差。混合估计没有变分上界性质。$r_{H+D}$ 需要一个额外算符作用，不能假定测量无成本。这里不作生产用时声明，不用此估计更新定标。
