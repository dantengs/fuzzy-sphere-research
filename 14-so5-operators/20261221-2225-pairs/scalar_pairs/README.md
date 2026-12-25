# 双标量固定场重放

在 `dqcp_standalone/scalar_pairs` 目录构建。输入和输出采用项目的 DQCP1 二进制格式，输出路径必须尚未存在。

```sh
make
build/scalar_pairs greens packed.bin result.bin
build/scalar_pairs greens trajectory.bin selected.bin 0
build/scalar_pairs field input.bin fixed.bin "$OPENBLAS" restored.bin
```

`greens` 读取 `greens[P,4,2n,2n]`，若有前置的轨迹维 `T` 则显式指定从零计的记录号。四块按晚端密度、早端密度、粒子线、空穴线排列。可附加 `pairs[P,2]` 保存早晚切片号。`field` 从原配置和单个 `fields[slices,width]` 重建同样的四块，不提议新场。C++ 直接调用 `dqcp::scalar_pairs::Basis(n).measure(greens.packed)`。

输出 `channels` 逐行给出种类与相对角动量 k，种类 0 表示 V，1 表示 D。先列偶 k 的 V，再列所有 k 的 D。`one[P,C]` 和 `late[P,C]` 是早晚端一阶矩，`two[P,C,C]` 按晚端行、早端列保留全部有序未连通复数矩。尚未加权或扣除均值乘积。固定粒子数为 2n 时，所有 D 之和为 2n(2n−1)。

## 两场核验记录

集群根目录为 `/nfs/work/researcher/so5_n5_match_20261221`。下列命令记录 v1 的构建和两场检查，依次对应作业 43258、43259、43260。计时和误差见 `evidence/`。仅复核证据时运行 `(cd evidence && sha256sum -c SHA256SUMS)`。

```sh
src=scalar_pairs/v1
lock=56c00230d23d57d1e484ea7bdf5433237fc3852b7275712fcfe41b9074c128d2
build=$(sbatch --parsable --constraint=xeon8488c --nodelist=xeon8488c-1536-0 "$src/run.sbatch" v1 "$lock" build)
for node in 0 1; do
    sbatch --constraint=epyc9755 --nodelist=example-node-384-$node --dependency=afterok:$build --kill-on-invalid-dep=yes "$src/run.sbatch" v1 "$lock" "$build"
done
```
