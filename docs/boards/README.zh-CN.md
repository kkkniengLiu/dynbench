[← DynBench](../../README.zh-CN.md)  ·  [评分方法](README.zh-CN.md#评分方法)  ·  [English](README.md) / **中文**  ·  [打开交互排行榜 ↗](https://kkkniengliu.github.io/dynbench/?lang=zh#coverage)

# DynBench · 蛋白质性质

**评分快照 · 2027-01-02 · 部分配置尚未覆盖全部蛋白**

四个榜单分别衡量生成结果在不同蛋白质性质上与有限时长参考模拟的一致程度。各榜独立排名，不设总排名。

[专项及部分队列结果](Results.zh-CN.md) · [CSV](data/rankings.csv)

2026 年 9 月的 [bioRxiv](https://doi.org/10.64898/2026.09.02.748111) 预印本研究如何区分系综一致性与动力学保真度。置乱 MD 帧按定义保留与顺序无关的系综性质，可作为检验时间顺序的对照。此后新增了 aSAM、STARLING 2 等模型评测以及独立接触保持预测。这些新增结果单列于本次更新中。

共 40 个常规配置。25 个在全部 118 个蛋白上完成 50 帧结构和系综评分，其中 8 个也进入两项时间榜。其余 3 个仅覆盖部分蛋白，12 个采用原生采样预算。专项评测各有独立的参考集。

| 层级 | 性质 | 科学问题 | 排序指标 ↓ | 合并 118 中估计值最低的配置 | 点估计 |
|:---|:---|:---|:---|:---|:---|
| [L1](L1.zh-CN.md) | 骨架构象 | 生成的骨架与参考模拟中的构象有多接近？ | 最近邻 Cα RMSD (Å) | ESMFlow + template distilled | 1.180 |
| [L2](L2.zh-CN.md) | 残基柔性 | 蛋白质的哪些部位会波动，幅度有多大？ | RMSF 平均绝对误差 (Å) | AlphaFlow + template base | 0.288 |
| [L3](L3.zh-CN.md) | 运动记忆 | 蛋白质内部运动的相关性衰减有多快？ | 自相关偏差 | BioEmu-2 | 0.11545 |
| [L4](L4.zh-CN.md) | 接触保持 | 在未来 2–20 ns 内，残基对能否始终保持当前的接触或非接触状态？ | 持续保持 ΔBrier | BioEmu-2 | 0.03847 |

PVB 和 UniSim 的训练清单与 ATLAS 有 57 个完全相同的链标识符，另有两条链的 PDB 编号相同。AlphaFlow 和 ESMFlow 的评测中，有一条 ATLAS 链与训练条目的序列完全相同。其他预训练数据也可能与评测集重叠。回顾队列的 36 个蛋白此前已做过分析。各配置的初始信息、输入要求和训练数据覆盖范围不同，所有排名仅作描述性比较。

## 配置覆盖情况

横线代表未纳入该组评测，0 代表暂无已核验的评分。缺失结果不计为生物学预测失败。只有蛋白质身份、采样时间点和观测预算都符合要求，才能计入覆盖范围。同一配置参与多项任务时，各任务分别计数。

| 模型配置 | ATLAS /82 | 回顾 /36 | 合计 /118 | 适用层级 | 备注 |
|:---|:---|:---|:---|:---|:---|
| MDGen | 82 | 36 | 118 | L1–L4 |  |
| ProAR | 82 | 36 | 118 | L1–L4 |  |
| BioEmu-2 | 82 | 36 | 118 | L1–L4 |  |
| PVB | 82 | 36 | 118 | L1–L4 | 训练集与 ATLAS 有重叠 |
| UniSim | 81 | 35 | 116 | L1–L4 | 训练集与 ATLAS 有重叠 |
| ConfRover · ordered | 73 | 36 | 109 | L1–L4 |  |
| PLaTITO-3M · LN64 | 82 | 36 | 118 | L1–L4 | LN64 变体 |
| LQ-Molecule · neural 1 ns | 82 | 36 | 118 | L1–L4 | 仅神经网络 |
| LQ-Molecule · neural 2 ns | 82 | 36 | 118 | L1–L4 | 仅神经网络 |
| BioKinema · sqrt 1 ns | 82 | 36 | 118 | L1–L4 | 输出间隔 1 ns |
| AlphaFlow 12L + template base | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| AlphaFlow 12L + template distilled | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| AlphaFlow base | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| AlphaFlow distilled | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| AlphaFlow + template base | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| AlphaFlow + template distilled | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| ESMFlow base | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| ESMFlow distilled | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| ESMFlow + template base | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| ESMFlow + template distilled | 82 | 36 | 118 | L1–L2 | ATLAS 归档样本 |
| IDPFold2 | 82 | 36 | 118 | L1–L2 | 与训练集有重叠 · 仅输入序列 |
| trFlow | 82 | 36 | 118 | L1–L2 | 使用 R1 输入 |
| aSAMc | 82 | 36 | 118 | L1–L2 | 使用 R1 输入 |
| aSAMt · 300 K | 82 | 36 | 118 | L1–L2 | 温度外推 · 使用 R1 输入 |
| OriDynamics | 82 | 36 | 118 | L1–L2 |  |
| ConfDiff-MD | 44 | 32 | 76 | L1–L2 | [子集结果](Results.zh-CN.md#partial) |
| DynaProt · M + J | 82 | 36 | 118 | L1–L2 | 高斯采样 |
| Boltz-2 · MD | 82 | 36 | 118 | L1–L2 | 系综 |
| BBFlow | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| EBA | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| SimpleFold | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| ConfRover · unordered | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| BioEmu · non-recursive | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| ProTDyn · dynamics | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| ProTDyn · thermo | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| Str2Str | 82 | — | — | L1 几何检查、L2 | 原生采样预算 |
| MarS-FM | 80 | — | — | L1 几何检查、L2 | 原生采样预算 |
| BioKinema · full | 80 | — | — | L1 几何检查、L2 | 原生采样预算 |
| BioKinema · intended MSA | 80 | — | — | L1 几何检查、L2 | 原生采样预算 |
| P2DFlow | 81 | — | — | L1 几何检查、L2 | 原生采样预算 |

## 原生采样预算

| 模型配置 | ATLAS | 采样帧数 | 相邻 Cα 间距异常率 | RMSF 平均绝对误差 (Å) | 接触分布 JSD |
|:---|:---|:---|:---|:---|:---|
| BBFlow | 82/82 | 250 | 0.000% | 0.506 | 0.001358 |
| EBA | 82/82 | 250 | 0.054% | 0.806 | 0.001272 |
| SimpleFold | 82/82 | 250 | 0.000% | 1.165 | 0.004203 |
| ConfRover · unordered | 82/82 | 250 | 9.401% | 1.178 | 0.001926 |
| BioEmu · non-recursive | 82/82 | 10–247 | 0.011% | 1.469 | 0.001891 |
| ProTDyn · dynamics | 82/82 | 10 或 30 | 5.940% | 12.250 | 0.015201 |
| ProTDyn · thermo | 82/82 | 250 | 6.660% | 12.877 | 0.013998 |
| Str2Str | 82/82 | 100 | 0.000% | 5.786 | 0.008233 |
| MarS-FM | 80/82 | 100 | 46.538% | 64.045 | 0.021444 |
| BioKinema · full | 80/82 | 101 | 0.008% | 0.762 | 0.002571 |
| BioKinema · intended MSA | 80/82 | 101 | 0.008% | 0.438 | 0.001588 |
| P2DFlow | 81/82 | 56 或 250 | 0.000% | 0.637 | 0.001287 |

## 独立专项

| 单列评测 | 模型 | 评测范围 |
| :--- | ---: | ---: |
| [无序蛋白尺寸](Results.zh-CN.md#idp) | STARLING 2 · IDPFold2 · IDPForge | 42 个实验 Rg |
| [距离图](Results.zh-CN.md#macdiff) | Mac-Diff 128 / 256 | 35/35 与 14/44 条链 |
| [轨迹迁移](Results.zh-CN.md#transfer) | ATMOS · TEMPO | 118 个蛋白 |
| [原生动力学](Results.zh-CN.md#mdcath) | ATMOS · TEMPO | 62 个 mdCATH 域 |
| [采样协议](Results.zh-CN.md#cli100) | DynaFold ES / FS · ProDy ANM | 118 个蛋白 |
| [未满队列](Results.zh-CN.md#partial) | ConfDiff-MD · UniSim · ConfRover | 118 个中分别有 76、116、109 个 |
| [原生预算](Results.zh-CN.md#native) | P2DFlow 等 12 个配置 | 80–82 个 ATLAS 蛋白 |

## 评分方法

四个榜单相互独立。即使 L1 或 L3 表现较差，模型仍可进入 L4。时序轨迹和无序构象集合的入榜条件各有不同。不适用的层级不计分、不排名。

每个入榜配置为每条链提供 50 帧 Cα 坐标。L3 和 L4 还要求在 0–98 ns 内每隔 2 ns 采样一次。配置名中的 1 ns 或 2 ns 表示输出间隔。时间榜统一按 2 ns 间隔取帧。对 AlphaFlow 和 ESMFlow 的 ATLAS 归档系综，按索引从 250 帧中等间隔选取 50 帧。同一模型的不同配置分别评测。原生采样预算和独立专项的结果单列。

独立的分子动力学（MD）模拟副本轮流用于筛选、拟合和评估。对每条链，三种轮换等权。L1–L3 报告各链评分的中位数。L4 先在每条链内对 40 个起点、三种轮换和四个预测时距的损失差取平均，再对各链取平均。两个 Cα 相距小于 8 Å 时记为接触。模型和 MD 使用相同的留出事件评估。ΔBrier 为正表示 MD 损失更低。

各榜单要求所选队列中的每条链都有完整记录。合并榜中 118 条链各计一次。以整条链为单位，在各队列内分别重采样 10,000 次，用百分位数法给出描述性 95% 区间。区间未作多重比较校正，不反映随机种子的影响，也不能据此判断名次差异是否显著。显示的点估计相同则并列。

相邻残基的 Cα 间距超出 3.0–4.5 Å 时记为异常。若两个残基在序列上的位置之差大于 2，且 Cα 间距小于 4 Å，则记为近碰。L1 衡量与参考构象的接近程度，始终停留在起始构象附近的刚性轨迹也可能得分较好。L2 和 L3 考查其他性质。只要终点状态与起点相同，中途离开再返回也符合终点条件。L4 按持续保持初始状态的预测表现排名，重返概率不单独排名。

PVB 和 UniSim 的训练清单与 ATLAS 有 57 个完全相同的链标识符，另有两条链的 PDB 编号相同。AlphaFlow 和 ESMFlow 的评测中，有一条 ATLAS 链与训练条目的序列完全相同。其他预训练数据也可能与评测集重叠。回顾队列的 36 个蛋白此前已做过分析。各配置的初始信息、输入要求和训练数据覆盖范围不同，所有排名仅作描述性比较。

DynaProt M + J 使用第一副本起始结构，采样 50 个高斯构象。ATLAS 有一条与训练序列完全相同。Boltz-2 MD 按系综评测。
