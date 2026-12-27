**中文** &nbsp; / &nbsp; [English](README.md)

<img src="docs/boards/art/cover.zh-CN.svg" width="100%" alt="DynBench · 蛋白质动力学能力榜。ATLAS 6L34 A 链的 50 帧参考构象。">

**[打开交互排行榜 ↗](https://kkkniengliu.github.io/dynbench/?lang=zh)** &nbsp; · &nbsp; [运行示例](README.md#run-the-synthetic-example) · [评测自己的模型](docs/evaluate-your-model.md)

**合并 118 个蛋白** &nbsp; · &nbsp; ATLAS 82 + 回顾队列 36 &nbsp; · &nbsp; 2026-12-26

四项能力独立排名，每项的误差越低越好。下方列出点估计最低的三个配置。点选卡片可查看完整排名、分队列结果和 95% 区间。

<p align="center"><a href="docs/boards/L1.zh-CN.md"><img src="docs/boards/art/L1.zh-CN.svg" width="49%" alt="L1 骨架构象，最近邻 Cα RMSD (Å)。ESMFlow + template distilled 1.180，AlphaFlow 12L + template distilled 1.187，AlphaFlow + template distilled 1.247。"></a> <a href="docs/boards/L2.zh-CN.md"><img src="docs/boards/art/L2.zh-CN.svg" width="49%" alt="L2 残基柔性，RMSF 平均绝对误差 (Å)。AlphaFlow + template base 0.288，aSAMc 0.317，ESMFlow + template base 0.320。"></a></p>

<p align="center"><a href="docs/boards/L3.zh-CN.md"><img src="docs/boards/art/L3.zh-CN.svg" width="49%" alt="L3 运动记忆，自相关偏差。BioEmu-2 0.11545，ProAR 0.11886，MDGen 0.14925。"></a> <a href="docs/boards/L4.zh-CN.md"><img src="docs/boards/art/L4.zh-CN.svg" width="49%" alt="L4 接触保持，持续保持 ΔBrier。BioEmu-2 0.03847，BioKinema · sqrt 1 ns 0.05252，ProAR 0.05402。"></a></p>

[覆盖情况](docs/boards/README.zh-CN.md#配置覆盖情况) &nbsp; · &nbsp; [评分方法](docs/boards/README.zh-CN.md#评分方法) &nbsp; · &nbsp; [L1 骨架构象](docs/boards/L1.zh-CN.md) &nbsp; · &nbsp; [L2 残基柔性](docs/boards/L2.zh-CN.md) &nbsp; · &nbsp; [L3 运动记忆](docs/boards/L3.zh-CN.md) &nbsp; · &nbsp; [L4 接触保持](docs/boards/L4.zh-CN.md)

只有在所选队列每个蛋白上均提供 50 帧且评分完整的配置才能入榜。L3 和 L4 还要求轨迹具有时间顺序。L4 报告相对独立 MD 的 Brier 损失差，零表示两者损失相同。 不同配置的输入信息及训练集重叠情况有所不同，排名仅供描述性比较。

本版榜单取自 2026-12-26 的扩展评测，纳入 38 个配置的覆盖情况。三个队列视图分别排序，名次差异不代表统计显著性。
