# dynbench 公式核对(对照 cluster 真实 oracle 源码)

2026-06-18 核对 dynbench 重建公式 vs 项目真实实现(`tools/single_protein_oracle.py`、
`tools/ptm_oracle_preflight.py`、`tools/compute_anm_modes.py`、`src/p1/metrics.py`)。

| 公式 / 量 | dynbench (重建) | 真实源码 | 结论 | 处理 |
|---|---|---|---|---|
| ANM Hessian | `build_anm_hessian` 同式 `-γ r r^T/|r|²`,对角 = -Σ off | compute_anm_modes.py 同式 | ✅ 一致 | — |
| 模式白化 | `q = sqrt(λ)·a`,`a = modes·d` | `q = sqrt_eigvals * (Uᵀd)` | ✅ 一致 | — |
| ANM cutoff | 12 Å | **15 Å** | ⚠ 默认不符 | ✅ 改成 15.0 |
| 投影前 **Kabsch 对齐到 x_ref** | **缺** | `kabsch_align(frame, x_ref)` 后取位移 | ❌ 漏 | ✅ 已加(`anm_dynamics_distance`/`reference_dir_predict_r2`/`anchor_id_forward` 都对齐) |
| 丢刚体模 | 阈值 `w>1e-8` | 精确丢前 6 | ≈ 等价(PSD 6 零模) | 保留 |
| 模式符号规范化 | 无 | 最大分量取正 | 跨蛋白才需要;**本基准 gen/ref 同基,符号无关** | 不需(已注释) |
| **anchor/id 比** | `anm_disp_w1`(lag-τ 位移幅度**分布** W1) | **predictive**:`anchor=ct+decode(q_pred)−decode(q_t)`,`median(kabsch_rmsd(anchor,ctp)/kabsch_rmsd(ct,ctp))` | ⚠ **不同对象** | `anm_disp_w1` = 无条件生成器的**分布替身**;`anchor_id_forward()`(v5,2026-06-18 **修正为忠实复刻**)= mode-internal delta 加到当前真帧、Kabsch-RMSD 比未来真帧,与 `anchored_rmsd` 同式。**唯一差异**:`q_pred` = 模型时间对齐的未来帧投影(OU oracle 用闭式 `q_t·exp(-ατ)`)。仅适用前向/条件 rollout 模型 |
| OU oracle | AR(1) 生成式 `s=μ+a(s-μ)+noise`(`a=lag-1 ρ`) | predictive `q·exp(-α τ)`,α 由 per-τ-bin ρ 衰减拟合 | ≈ 同 OU(`a≈exp(-α)`),用途不同(生成天花板 vs 前向预测) | 保留(基准里 OU 作生成天花板合理) |
| **dir_budget** | `dir_predict_r2`:回归 Δq~q 的 **R²** | **`dir_budget = mean − bayes`**(π-weighted 风险比框架,`src/p1/metrics.py`) | ❌ **撞名但算法不同** | ✅ 改名 `dir_predict_r2_*` 避免误用;canonical 定义见下,建议后续移植 |
| stoch_k gap | 未实现 | `experiments/stage1_eval_stoch_k.py`(Koopman 类专用) | — | 不入 model-agnostic 核心 |

## 重要:canonical 风险比"锚梯"(src/p1/metrics.py)= 你三锚点协议的严谨原版

`baseline_bundle` 已经是一套比 dynbench 现有 closure 更原则化的可学性梯子,应作为 transition-operator 对象的 **canonical C 类核心**移植:
- 风险 `R(q̂,k)=Σ_i π_i‖q̂_i−μ_i(k)‖² + E_V(k)`;`ratio_X=sqrt(R_X/R_id)`。
- 锚:`id`(=1)、`mean`(π-加权全局均值=无 per-state 信息)、`bayes=sqrt(E_V/R_id)`(不可约噪声底)、`OU_oracle`(test 自身最优 OU=leaked 天花板)、`OU_transfer`(train 中位 c̄=模型须打赢的可迁移基线)、`linear_*`。
- 预算:`nlin_budget=OU_oracle−bayes`、**`dir_budget=mean−bayes`**;成功量 `fc_ou=(OU_oracle−ratio_model)/nlin_budget`;负控门 `no_harm`(≤id+tol)、`no_direction_hallucination`(≥mean−tol)。
- **映射到 dynbench 三锚点**:trivial↔`mean`、leaked↔`OU_oracle`/`bayes`、shared↔`OU_transfer`。dynbench 的 closure 是同构的轻量重写。
- **代价**:其输入 `μ_i(k), π, λ` 需上游 MSM(微态聚类 + 转移算子)缓存。移植 = 写一个"轨迹→MSM cache(q/mu_k/qn2_k/pi/lam)"的 adapter,然后直接调 `src/p1/metrics.py`。

## 结论
- **核心几何/白化/ANM 公式一致**;已修两处真实出入(Kabsch 对齐、cutoff 15)。
- **两处命名/对象需厘清**:`dir_predict_r2`(R² 代理)≠ canonical `dir_budget=mean−bayes`;`anm_disp_w1`(分布)≠ canonical 前向 `anchor/id`(v5 已把 `anchor_id_forward` 修正为忠实 anchored-decode 复刻)。
- **建议**:把 `src/p1/metrics.py` 的风险比锚梯作为 transition-operator 的 canonical 指标移植进 dynbench(写 MSM-cache adapter),让"重建版"与"论文版"完全一致。

## 研究叙事范围(2026-06-18 审查后收窄)
benchmark 的结论必须**带条件限定**,不要外推成"整个领域/任何方法都学不到动力学":
- ✅ 可说:"在 **{此数据集 / 此 trajectory length / 此表示空间 / 此锚点}** 下,目标 X 判为 MODEL-LIMITED(模型菜)或 DATA-LIMITED(数据无信号)。"
- ❌ 不可说:"可迁移动力学被证伪 / MD-AI 死路。" 这是把 kinetics-framing 的负结果过度外推(见 memory `project_no_wt_pairing_data` 的 meta-insight:equilibrium-distribution framing 从未失败)。
- 这与 HKF 线经验一致:benchmark 的价值是**画可学性地图**(哪些任务族×表示×数据落 DATA-LIMITED),而非宣判领域。
