**中文** &nbsp; / &nbsp; [English](README.md)

<img src="docs/boards/art/cover.zh-CN.svg" width="100%" alt="DynBench · 蛋白质动力学能力榜。ATLAS 6L34 A 链的 50 帧参考构象。">

<a href="https://kkkniengliu.github.io/dynbench/models/zh.html"><img src="docs/boards/art/find-zh.svg" width="100%" alt="搜索模型或作者"></a>

[模型目录](https://kkkniengliu.github.io/dynbench/models/zh.html) 收录了 [2026 年 9 月预印本](https://doi.org/10.64898/2026.09.02.748111) 之后新增的评测。各模型页面提供得分、评测设置和 CSV 下载。

<details><summary>全部 32 个模型和 ProDy ANM 对照</summary>

[AlphaFlow](https://kkkniengliu.github.io/dynbench/models/alphaflow/zh.html) &nbsp; · &nbsp; [aSAM](https://kkkniengliu.github.io/dynbench/models/asam/zh.html) &nbsp; · &nbsp; [ATMOS](https://kkkniengliu.github.io/dynbench/models/atmos/zh.html) &nbsp; · &nbsp; [BBFlow](https://kkkniengliu.github.io/dynbench/models/bbflow/zh.html)

[BioEmu](https://kkkniengliu.github.io/dynbench/models/bioemu/zh.html) &nbsp; · &nbsp; [BioEmu-2](https://kkkniengliu.github.io/dynbench/models/bioemu2/zh.html) &nbsp; · &nbsp; [BioKinema](https://kkkniengliu.github.io/dynbench/models/biokinema/zh.html) &nbsp; · &nbsp; [Boltz-2 MD](https://kkkniengliu.github.io/dynbench/models/boltz2/zh.html)

[ConfDiff-MD](https://kkkniengliu.github.io/dynbench/models/confdiff/zh.html) &nbsp; · &nbsp; [ConfRover](https://kkkniengliu.github.io/dynbench/models/confrover/zh.html) &nbsp; · &nbsp; [DynaFold](https://kkkniengliu.github.io/dynbench/models/dynafold/zh.html) &nbsp; · &nbsp; [DynaProt](https://kkkniengliu.github.io/dynbench/models/dynaprot/zh.html)

[EBA](https://kkkniengliu.github.io/dynbench/models/eba/zh.html) &nbsp; · &nbsp; [ESMFlow](https://kkkniengliu.github.io/dynbench/models/esmflow/zh.html) &nbsp; · &nbsp; [IDPFold2](https://kkkniengliu.github.io/dynbench/models/idpfold2/zh.html) &nbsp; · &nbsp; [IDPForge](https://kkkniengliu.github.io/dynbench/models/idpforge/zh.html)

[LQ-Molecule](https://kkkniengliu.github.io/dynbench/models/lq-molecule/zh.html) &nbsp; · &nbsp; [Mac-Diff](https://kkkniengliu.github.io/dynbench/models/macdiff/zh.html) &nbsp; · &nbsp; [MarS-FM](https://kkkniengliu.github.io/dynbench/models/marsfm/zh.html) &nbsp; · &nbsp; [MDGen](https://kkkniengliu.github.io/dynbench/models/mdgen/zh.html)

[OriDynamics](https://kkkniengliu.github.io/dynbench/models/oridynamics/zh.html) &nbsp; · &nbsp; [P2DFlow](https://kkkniengliu.github.io/dynbench/models/p2dflow/zh.html) &nbsp; · &nbsp; [PLaTITO-3M](https://kkkniengliu.github.io/dynbench/models/platito/zh.html) &nbsp; · &nbsp; [ProAR](https://kkkniengliu.github.io/dynbench/models/proar/zh.html)

[ProDy ANM](https://kkkniengliu.github.io/dynbench/models/prody-anm/zh.html) &nbsp; · &nbsp; [ProTDyn](https://kkkniengliu.github.io/dynbench/models/protdyn/zh.html) &nbsp; · &nbsp; [PVB](https://kkkniengliu.github.io/dynbench/models/pvb/zh.html) &nbsp; · &nbsp; [SimpleFold](https://kkkniengliu.github.io/dynbench/models/simplefold/zh.html)

[STARLING 2](https://kkkniengliu.github.io/dynbench/models/starling2/zh.html) &nbsp; · &nbsp; [Str2Str](https://kkkniengliu.github.io/dynbench/models/str2str/zh.html) &nbsp; · &nbsp; [TEMPO](https://kkkniengliu.github.io/dynbench/models/tempo/zh.html) &nbsp; · &nbsp; [trFlow](https://kkkniengliu.github.io/dynbench/models/trflow/zh.html)

[UniSim](https://kkkniengliu.github.io/dynbench/models/unisim/zh.html)

</details>

**[打开交互排行榜 ↗](https://kkkniengliu.github.io/dynbench/?lang=zh)** &nbsp; · &nbsp; [运行示例](README.md#run-the-synthetic-example) · [评测自己的模型](docs/evaluate-your-model.md)

**[专项结果](docs/boards/Results.zh-CN.md)**

**合并 118 个蛋白** &nbsp; · &nbsp; ATLAS 82 + 回顾队列 36 &nbsp; · &nbsp; 2027-01-02

四项能力独立排名，每项的误差越低越好。下方列出点估计最低的三个配置。点选卡片可查看完整排名、分队列结果和 95% 区间。

<p align="center"><a href="docs/boards/L1.zh-CN.md"><img src="docs/boards/art/L1.zh-CN.svg" width="49%" alt="L1 骨架构象，最近邻 Cα RMSD (Å)。ESMFlow + template distilled 1.180，AlphaFlow 12L + template distilled 1.187，AlphaFlow + template distilled 1.247。"></a> <a href="docs/boards/L2.zh-CN.md"><img src="docs/boards/art/L2.zh-CN.svg" width="49%" alt="L2 残基柔性，RMSF 平均绝对误差 (Å)。AlphaFlow + template base 0.288，aSAMc 0.317，ESMFlow + template base 0.320。"></a></p>

<p align="center"><a href="docs/boards/L3.zh-CN.md"><img src="docs/boards/art/L3.zh-CN.svg" width="49%" alt="L3 运动记忆，自相关偏差。BioEmu-2 0.11545，ProAR 0.11886，MDGen 0.14925。"></a> <a href="docs/boards/L4.zh-CN.md"><img src="docs/boards/art/L4.zh-CN.svg" width="49%" alt="L4 接触保持，持续保持 ΔBrier。BioEmu-2 0.03847，BioKinema · sqrt 1 ns 0.05252，ProAR 0.05402。"></a></p>

[覆盖情况](docs/boards/README.zh-CN.md#配置覆盖情况) &nbsp; · &nbsp; [评分方法](docs/boards/README.zh-CN.md#评分方法) &nbsp; · &nbsp; [L1 骨架构象](docs/boards/L1.zh-CN.md) &nbsp; · &nbsp; [L2 残基柔性](docs/boards/L2.zh-CN.md) &nbsp; · &nbsp; [L3 运动记忆](docs/boards/L3.zh-CN.md) &nbsp; · &nbsp; [L4 接触保持](docs/boards/L4.zh-CN.md)

只有在所选队列每个蛋白上均提供 50 帧且评分完整的配置才能入榜。L3 和 L4 还要求轨迹具有时间顺序。L4 报告相对独立 MD 的 Brier 损失差，零表示两者损失相同。不同配置的输入信息及训练集重叠情况有所不同，排名仅供描述性比较。

## 主榜以外的评测

| 单列评测 | 模型 | 评测范围 |
| :--- | ---: | ---: |
| [无序蛋白尺寸](docs/boards/Results.zh-CN.md#idp) | STARLING 2 · IDPFold2 · IDPForge | 42 个实验 Rg |
| [距离图](docs/boards/Results.zh-CN.md#macdiff) | Mac-Diff 128 / 256 | 35/35 与 14/44 条链 |
| [轨迹迁移](docs/boards/Results.zh-CN.md#transfer) | ATMOS · TEMPO | 118 个蛋白 |
| [原生动力学](docs/boards/Results.zh-CN.md#mdcath) | ATMOS · TEMPO | 62 个 mdCATH 域 |
| [采样协议](docs/boards/Results.zh-CN.md#cli100) | DynaFold ES / FS · ProDy ANM | 118 个蛋白 |
| [未满队列](docs/boards/Results.zh-CN.md#partial) | ConfDiff-MD · UniSim · ConfRover | 118 个中分别有 76、116、109 个 |
| [原生预算](docs/boards/Results.zh-CN.md#native) | P2DFlow 等 12 个配置 | 80–82 个 ATLAS 蛋白 |

## 预印本与本次更新的区别

2026 年 9 月的 [bioRxiv](https://doi.org/10.64898/2026.09.02.748111) 预印本研究如何区分系综一致性与动力学保真度。置乱 MD 帧按定义保留与顺序无关的系综性质，可作为检验时间顺序的对照。此后新增了 aSAM、STARLING 2 等模型评测以及独立接触保持预测。这些新增结果单列于本次更新中。

共 40 个常规配置。25 个在全部 118 个蛋白上完成 50 帧结构和系综评分，其中 8 个也进入两项时间榜。其余 3 个仅覆盖部分蛋白，12 个采用原生采样预算。专项评测各有独立的参考集。
