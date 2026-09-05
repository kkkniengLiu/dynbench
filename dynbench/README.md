# dynbench — 动力学可学性 Benchmark(论文 A)

把“判断生成式 MD 模型是否提供了动力学证据”的校准方法做成 **model-agnostic** 的评测基准。

## 核心:三/四锚点可学性协议

对每个指标,不只报 model,而是和三个锚点比(都对 reference 的 eval split 算,误差越低越好):

| 锚点 | 含义 |
|---|---|
| `trivial` | **类相关**:A 类(系综)=静态平均结构;B 类(动力学)=时间打乱(保留平衡分布、摧毁动力学)|
| `model` | 被测模型输出 |
| `operational reference` | **类相关**：A 类使用 i.i.d. 平衡 resample；多数 B 类使用 cross-replicate per-mode OU；转移与 MFPT 指标使用独立 MD replicate。它是操作参照，不是理论上限。|
| `floor`(噪声底) | **pooled**:每个 fit replicate 单独 vs eval、取中位数(`protocol._floor`);单 replicate 无 seam。真 replicate 按定义即落此 → 永不 MODEL-FAILS |

由间距判**失败模式**(`protocol.verdict_for_metric`,`closure=(trivial−X)/(trivial−floor)`):
- `SATURATED` — trivial 已贴噪声底,指标无区分力(刚性蛋白的系综、或 1ns 内无可复现慢动力学)
- `DATA-LIMITED` — 操作参照不能充分拉开 trivial 与 replicate floor，说明当前数据、长度、表示或时间合同下证据不足。
- `MODEL-OK / MODEL-LIMITED / MODEL-FAILS` — 有信号可学,模型分别为 抓住 / 部分 / ≈trivial

## 指标(`metrics.py`)

- **L1 frame-level foil**(最容易过、最易高估模型):`nn_rmsd`(model 帧到参考集的最近 CA-RMSD 中位数,对齐到参考均结构后算)。低 ≠ 学到动力学——与 L3 的对比就是 foil(同模型 L1 MODEL-OK 而 L3 DATA-LIMITED)。trivial=静态(平衡学习器即可过)。
- **A 类系综保真**(order-independent):`pdist_w1`、`rmsf_mae`、`rmsf_corr`、`contact_jsd`、`rg_w1`、`slowmode_var_w1`、`fes_jsd`(top-2 慢模式自由能面/状态占比 JSD;静态塌成单点=最差)
- **B 类动力学保真**(需有序轨迹,shared TICA basis、PCA fallback):
  - *learnability-type* (operational reference = cross-replicate OU): `timescale_logcorr`/`timescale_logw1`、`tacf_w1`、`vamp2_reldiff`; **HKF 专用 ANM**: `anm_disp_w1`、`dir_predict_r2_absdiff`。
  - *match-type 转移统计*(R1 要求;ceiling=真 replicate,非 OU——OU 单基态装不下多态转移矩阵):`transition_matrix_l1`(共享微态 MSM 转移矩阵 π-加权行 L1)、`mfpt_logw1`(2-macrostate MFPT 的 log 差)。微态 = 参考慢模式上 k-means、模型共享同一状态空间。
- 扩展点:新观测量加进 `metrics.py` 的 ensemble/dynamics/anm 三个 distance 函数 + `METRIC_CLASS`,自动进协议。

## 输入契约(每个蛋白一个 `.npz`)

```
model_ca : (T, L, 3)       模型生成的 CA 轨迹/系综
ref_ca   : (T_ref, L, 3)   参考 MD 的 CA 轨迹
rep_0, rep_1, ...          (可选) 参考 replicate;>=2 个时用最后一个作 eval split(优于时间切半)
```
**对齐契约**:残基数 L 与索引顺序必须与参考一致(否则 `compute_all_metrics` fail-fast 报错,不会静默变 NA)。**刚体对齐不需 adapter 处理** —— B 类动力学与 ANM 指标在内部都对参考平均结构做 Kabsch 对齐(去全局平动/转动,避免污染 kinetics);A 类系综指标本就 order/对齐不变。

## L4 仿真有效性 / 稳定性(`validity.py`)

L4 不能只靠相对校准框架（静态结构 clash 接近真 MD 时，match 可能判 SATURATED 而放过大量 clash）。故采用**双输出**：
- `match_verdict` — 相对校准结果，运行在 `rmsf_spread` 上。
- `validity_status`(**硬护栏,可覆盖 match**):`VALID` / `INVALID_GEOMETRY` / `TOO_COLD` / `TOO_HOT_OR_DIVERGED` / `NA_BY_DESIGN`。clash/bond/drift/rama 即使 match=SATURATED,只要 raw 超绝对阈或参考包络就 FAIL。

指标(CA 可导:`clash_frac`/`ca_bad_bond`/`rmsf_spread`/`drift_ratio`;backbone `[N,CA,C,O]` 需要:`rama_outlier`,缺则 NA_BY_DESIGN)。报告结构:`{status, match_verdict, metrics:{name:{model_raw,ref_min,ref_max,dev,guardrail}}, skipped}`。`evaluate_protein` 加可选 `model_backbone`/`replicates_backbone`/`ordered`,缺省 CA-only,不影响 L1–L3。

## 泛化 split(`splits.py`,4 级 holdout)

不做随意 frame split。四级(难度递增),输出 frozen JSON manifest(可复现 + 隐藏测试):
- `trajectory_split` — 同蛋白、留出 MD replicate(within-protein 复现底)
- `protein_split` — 整蛋白未见(ATLAS `atlas_test.csv` = 82 unseen)
- `sequence_identity_split` — test 与任何 train 蛋白 < 同一性阈(吃 mmseqs2/CD-HIT cluster map;无工具时回退 k-mer Jaccard 代理,整 cluster 同侧 = 零同源泄漏)
- `ptm_type_split` — leave-one-PTM-type-out(phospho-S/T/Y、acetyl…,用 PTM LMDB 类型标签)

`assert_no_leakage` 守 train/test 不交;`freeze_split`/`load_split` 固化。

每个模型(AlphaFlow/BioEmu/MDGen/ConfRover/ProteinFlux/...)只需写个 thin adapter 把样本导成这个格式 → 同一标尺可比。**benchmark 不碰模型内部。** `--strict` 时任一指标报错即非零退出(CI 用)。

## Baseline ladder(`baselines.py`,R3)

内置、model-agnostic、本地可跑的基线阶梯(只用参考数据,无需外部模型/GPU):`classical_md`(留出真 replicate=强上锚)、`msm_generative`(参考上 TICA 微态 MSM 采样轨迹=经典动力学模型)、`tica_ou`(per-mode OU/Koopman)、`iid_equilibrium`(i.i.d. 重采样=平衡边际、无动力学)。`score_baselines(replicates)` 出阶梯。**关键示范**:`iid_equilibrium` 过 L2(系综)却 fail L3(动力学)= 论文主论点"像不像 vs 是不是同一过程"的活证据。

外部生成模型(AlphaFlow/BioEmu/MDGen/VAE/GNN/CG-MLFF)走 run.py 的 `.npz` 契约(`model_ca`/`ref_ca`/`rep_*`),薄 adapter 导出样本即可、跑在集群 GPU,benchmark 核心不碰模型内部。

## 接真实模型(`adapters.py`)+ 运行(集群)

turnkey 流程(model-agnostic,benchmark 不碰模型内部):
```python
from dynbench.adapters import atlas_reference, write_submission
reps, reps_bb = atlas_reference("data_external/atlas_mdgen_1ns/data.h5", key, ca_index=1)
model_ca = MyModel.generate(key)          # (T,L,3) CA,残基序与参考一致
write_submission(f"subs/{key}.npz", model_ca, reps, replicates_bb=reps_bb)
```
`write_submission` 残基数/形状不符即 fail-fast(不静默 NA)。包一个具体模型(AlphaFlow/BioEmu/MDGen/VAE/GNN)见 `adapters.MODEL_ADAPTER_TEMPLATE`。然后:
```bash
python -m dynbench.run --input_dir subs --out report.json --n_modes 10
```
输出 per-metric summary + **LAYER SCORECARD**(L1/L2/L3/L4 pass 率 + `L2-L3 gap`)。多模型 report 用 `leaderboard.build_leaderboard` 合并排名。

**第一张真实 leaderboard(CPU,无需 GPU)= `bench_atlas.py`**:baseline ladder 全从参考 MD 算,所以在真实 ATLAS 上一条命令即出论文图 1:
```bash
python -m dynbench.bench_atlas --h5 data_external/atlas_mdgen_1ns/data.h5 \
    --keys 16pk_A,1ail_A,1b2s_E,1bgf_A,1bkp_A --n_modes 10 --out_dir bench_out
# 或 --keys_file atlas_test.csv
```
→ `bench_out/leaderboard.json`(classical_md 应居 L3 首,iid_equilibrium 的 L2-L3 gap 最大)。外部 SOTA 模型随后经 adapter 加入。

## Leaderboard + 隐藏测试(`leaderboard.py`,R4)

- `build_leaderboard({model: [per_protein_results]})` → 每模型按 LAYER(L1/L2/L3/L4)的 pass 率 + **`L2-L3 gap`**(系综 vs 动力学,"像不像 vs 是不是同一过程"轴)。`format_leaderboard` 出排名表(按 L3 动力学排序)。示范:`iid_equilibrium` gap≈0.95(系综满分、动力学零),`classical_md` gap≈0.04。
- `freeze_official_split(keys, out, ...)` → 把 trajectory/protein/sequence-identity/PTM-type 四级捆成**一个内容哈希 manifest**(无时间戳、可复现、每子级查泄漏)= 隐藏测试脚手架:公开 key 列表、扣留 test eval 轨迹、提交在此评分。

## Verdict 置信 + 稳健底(polish)

- **`bootstrap.bootstrap_protein`**:block-bootstrap eval 轨迹 + model(连续块保短时相关),重跑协议 → 每指标 **modal verdict + stability(复现频率)+ model_closure CI**。单点 verdict 噪声大(短轨迹真 replicate 都会散),用稳定度报告而非裸标签;低稳定度 = 该处需更多采样/更长 MD。
- **quantile floor**(`protocol._floor`):fit replicate <4 用 max(ATLAS K≤3,行为不变);≥4(mdCATH K=5)用 90 分位,单个 outlier replicate 不会把蛋白误判 SATURATED。

## 现状 / 待办

- 协议、A/B/ANM 指标、类相关参照与 pooled floor 齐全。本地自校验：`python -m dynbench.validate`、`python -m dynbench.cond_shift --selftest` 和 `pytest tests/test_dynbench.py`。
- 集群已校准(ATLAS 12 蛋白 `selftest_cluster --repeats 8`):判决逐蛋白稳定;A 类无伪 DATA-LIMITED;真 replicate 退成 MODEL-OK/SATURATED 二分。
- 待加:更多模型 adapter;移植 `src/p1/metrics.py` 风险比锚梯(MSM-cache adapter)作 transition-operator canonical C 类;mdCATH(K=5)接入做稳健 B 类正控;bootstrap CI;TICA-lag 扫描。
