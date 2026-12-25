# Fig.3 当前采用版（2026-10-24）

本包固定为用户选择的**无额外标注版本**：没有g*(N)圈标/说明，没有y=3水平线；保留原曲线、点形、配色、尺寸图例和STIX字体。

图3（原路径 `Fig03.png`）

## 文件

- `Fig03.pdf`：178×74 mm 矢量图，嵌入STIX字体。
- `Fig03.svg`：保留可编辑文字；接收端需要对应STIX字体。
- `Fig03.png`：400 dpi预览。
- `data/source_data_211_points.csv`：完整211个独立实算点，包括原始观测量、状态、残差与来源字段。
- `data/Fig03_panel_ab.csv`：a/b面板的211点原值和缩放值。
- `data/Fig03_panel_c.csv`：c面板48个有效指数值，即24个共同g×两种估计；每个值用N5–12八点。
- `data/FSS_all_windows.csv`：8种窗口共384个拟合，含参数和残差。
- `data/FSS_window_stability.csv`：新旧窗口的敏感性对照。
- `scripts/plot_fig3.py`：独立绘图脚本，直接读取本包数据；不依赖生产目录或Codex技能安装。
- `requirements.txt`：采用的绘图依赖版本。原绘图环境为Python3.14.6。
- `PROVENANCE.json`、`SHA256SUMS`：来源、验收和文件校验记录。

## 复现

在本包目录中运行：

```sh
python -m pip install -r requirements.txt
python scripts/plot_fig3.py
```

输出到`reproduced/`，不覆盖本包采用版文件；加`--zoom`可另画原有局部放大图。脚本不连接集群、不合并或改动生产数据。PDF时间戳等元数据可变化，复现验收比较图像像素和拟合数值。

## 图注

**图3｜序参量的有限尺寸行为。** (a) N_orb^(1/2)〈m_i²〉；(b) N_orb^(1/4)|〈phi|m_i|0〉|，其中m_i=Q_i/N_orb，展示N_orb=5–12的直接测量。(c) 固定V/U下，以N5–12作两参数等权对数幂律拟合，分别使用ln〈m_i²〉=a−Delta_eff lnN和lnA_phi=b−(Delta_eff/2)lnN。共同网格为0,.1,…,2及.885/.895/.905，共192点；a/b另保留19个非共同耦合的实际点。连线仅为视线引导。指数属于有限尺寸窗口估计，无统计误差棒；完整窗口敏感性另存。m²是单分量完整二阶矩，不以A_phi²替代，不把不同g*(N)混为同一固定g序列。

本图数据已经完整覆盖当前Fig.3用途，但不构成热力学极限已收敛的证明。STIX/SciencePlots外观为一般论文初稿，未宣称期刊最终格式认证。
