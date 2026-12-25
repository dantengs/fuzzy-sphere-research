# N10 新旧绝对低能谱比较：独立复核

**结论：通过。** 同一 ordinary O5 裸 Hamiltonian、同一耦合及 L=0、q1=q2=0、矢量宇称偶块，新求得的最低12态与旧粗/细缓存的前12个 L=0 态一致，简并重数保留。此结论不是完整619,436维扇区全谱验证，也不是通过三个相对能隙猜测一致。

## 1. 解析布局与身份

- 已逐行复核 `read_remote_labels.py` 与原 `o5_fitzpatrick_eigencache.jl` 写入器：magic 10字节、UInt64长度、TOML、基底记录、每态 `Int64 ell + 6 Float64` 标签共56字节，再接向量。六浮点依次为 energy、L²、C²、H残差、L²残差、C²残差。
- 本地使用真正 TOML 解析器复核 nf=6、Ne=Norb=10、no=60、lz2=0、q1=q2=0、parity=0、Ry=+1，且Weyl附加投影均为0。`u1_bits=3fc9374bc6a7ef9e`、`h1_bits=bfb9374bc6a7ef9e` 精确解码为0.197、−0.0985。
- 每态跨度379,609,688字节；粗48态和细64态反算首标签位置均为3,416,140,968。另按此00p基底的结构记录 `18+header_bytes+24*(basis_dimension+configuration_count)` 独立算得相同位置。所有标签数量、有限性以及全窗口最大H残差与头部diagnostics一致。
- 从JSON内原始header文本与全部标签重构二进制 `<q6d`，两份 extraction SHA256 均完全复现；header SHA和completion-marker SHA也完全复现。
- 以原Julia `TOML.print(...;sorted=true)` 重序列化 identity，摘要分别为 `402bbe980c6c34dc22904abf434d3859549fd3f955301d6f48ad4c587048810b` 与 `fc94cb2cf5e05d523eba4d6d8dd394ed5763778e9f7388cb7b64b423acc7565a`，与文件名和marker身份摘要一致。

## 2. 来源与完整性边界

- 粗缓存marker的data SHA `d0c6c52efcbfb52370eeb4f015ad8f95e8cc8633f307fb9e2436d69a48c3cfd4`、marker SHA `2a1ea6ec54d03a9cb133583cab619e7307c36aef8fa61dd369d4da2a461e13d1`、字节数及identity摘要全部匹配已有reviewed receipt。
- 细缓存位于已记录job1182的替换路径，marker记录data SHA `94e2ddb65f822cd08ace9bc504527f1ce72bab871c2fa44742e6924d48c09f87`；身份、路径、字节数及当前marker相互一致。此处没有额外的独立历史整文件SHA回执供交叉匹配，不能把路径匹配说成重新执行所有旧fine接受门。
- 两份旧头中的模型源码 SHA `5ef3ce0b24071fea2e83d72dd85a85b128e3e5f83b347b02b877ab89b71248b6` 与本地 `fitz_f7e1013.tar` 的 `dqcp_reproduction/o5_run/o5_vector_scan.jl` 成员逐字节一致；源码明确 `ObsNormRadSq=nm`、Ne=nm及原H符号，因此R²=10和模型映射有来源支撑。
- **运行时区别必须保留：粗缓存Julia1.10.12；细缓存Julia1.11.7；二者FuzzifiED1.3.0。** 不能把它们描述成同一个Julia1.11.7 cohort；这不妨碍同一数学模型的跨运行时能量比较。
- 只读取粗5016字节、细5912字节的头/标签；没有读取或重哈希21.6/27.7GB向量载荷，没有重算旧本征向量残差。下表是旧文件中保存的逐态残差，不是本轮重新作用H所得。

## 3. 保存的前12个 L=0 态残差

| 缓存 | L=0覆盖条目 | max H residual | max L² residual | max C² residual |
|---|---:|---:|---:|---:|
| coarse48 | 13 | 9.13077e-15 | 7.37988e-11 | 1.107e-10 |
| fine64 | 16 | 9.29345e-15 | 2.39606e-11 | 3.68248e-11 |

前12态的L²期望绝对值均小于2.2e−14；C²按旧标签为 `0,5,5,0,14,14,14,5,5,0,5,5`。这里只核对旧标签，不宣称已对新向量独立测量C²。

## 4. 逐排序全12态比较与简并边界

| 新求解配置 | 对coarse前12最大绝对差 | 对fine前12最大绝对差 |
|---|---:|---:|
| p16_ncv128 | 8.8817842e-15 | 7.77156117e-15 |
| p24_ncv192 | 9.54791801e-15 | 8.71525074e-15 |

未做去重，七个低能簇的重数为 `1,2,1,3,2,1,2`，合计12态。细缓存 `E0=0.45688438541357335`；第13个L=0能级为 `0.61629615983229`，与第12态间隔约 `0.007472413354689`，故这12态窗口没有在所覆盖低能简并簇内部截断。

旧粗48态中有13个L=0条目，旧细64态中有16个L=0条目；这些仍是有限低能窗口。新计算构造了619,436维固定L/Cartan/parity空间，但本次仅求得并核对最低12态。不能表述为“全模型完整谱一致”或“完整L0全谱已求出”。

## 5. 本轮复核输入哈希

- `E:/CodeXFiles/fuzzy sphere计算优化/analysis/n10_old_new_audit_20261004/remote_old_labels.json`
  SHA256 `48d22d6152cd2a75c3a2ab2261912f21065035281496b580b25ac9e1fdf2d595`
- `E:/CodeXFiles/fuzzy sphere计算优化/analysis/n10_old_new_audit_20261004/read_remote_labels.py`
  SHA256 `1c7035401f1b3d262a26ff13a7bf491ecdbec3f194f0e9eb4ea87f593c735034`
- `E:/CodeXFiles/fuzzy sphere计算优化/o5_v0.0.4/results/n10_acceptance.json`
  SHA256 `bf80380d56cf05a8698137259327e63d3d16ab5c93bf577a91bf48d870f7dc91`
- `E:/CodeXFiles/O5 vector model fuzzy sphere/.n10-resume-worktree/dqcp_reproduction/o5_run/fitzpatrick_n10_mergedcache_reviewed_receipt.json`
  SHA256 `c215ad6b6afdebcbb70f95f5ad8d4af876f95ee8c500a894625f69f23b1d18f0`
- `E:/CodeXFiles/O5 vector model fuzzy sphere/.n10-resume-worktree/dqcp_reproduction/o5_run/o5_fitzpatrick_eigencache.jl`
  SHA256 `fb88cd1ddb761f9a838ce6b9996ca64ea7d57d5761c61146c2b096c5f4bd287c`
- `E:/CodeXFiles/O5 vector model fuzzy sphere/migration/o5_legacy_20260914/artifacts/deployment_bundles/fitz_f7e1013.tar`
  SHA256 `6e80e8bb1e75fa32b92e22eefe0bcdeb6bdb544afc97322428779d4b67a46208`

没有远程I/O、没有运行ED或加载状态向量；唯一Julia操作是对本地小型TOML identity重序列化并计算摘要。未改比较脚本。
