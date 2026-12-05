# 工作日志（2026-11-22 起）

[← 返回日志索引](README_zh.md) · [English index](README.md)

> 本页由内部工作日志 `进度与任务记录.md` 自动生成，按原文保留（只追加、不改写旧条目）。
> 公开前做了两处处理：删去了只给协调者执行的命令清单和各轮"未测风险"清单；服务器绝对路径替换为 `<项目目录>`、`<环境目录>` 等占位符。
> 文中"协调者"指在集群上实际执行与验证的会话（Codex），"第 N 轮"指一次 Claude 设计/编码会话。

---

## 会话记录

### 2026-11-22 · 第 1 轮（Claude）：起步准备

- 产物：`docs/00–05`、`configs/`、`code/nmfbench` v0.1、`tests/test_core.py`、`examples/toy_end_to_end.py`、README。
- 当时没有运行任何代码（无 shell）。

### 2026-11-22 · 协调者（Codex）验证

见 `验证记录.md`：
- 系统默认 Python 缺少 SciPy；
- 在既有环境 `nmf_py` 中，v0.1 的 12 项测试全部通过；
- 玩具示例成功运行（仅合成数据）。

### 2026-11-23 · 第 2 轮（Claude）：匹配修正、模拟器追溯、cNMF 适配

**本轮仍然没有运行任何代码**（只有文件工具，没有 shell），新增和修改的代码与测试都**未执行**。尝试只读既有项目归档目录时未获授权，没有再尝试其他途径。

完成的工作：
1. **匹配规则**（`matching.py`）：
   - 默认规则改为"先最大化合格配对数、再最大化相似度和"，旧规则保留为审计选项；
   - 新增子集匹配，分裂/合并可限定行列范围；
   - 处理 NaN、空矩阵、重复基因。
   - 说明见 `docs/06`。
2. **真值评估**（`metrics_truth.py`）：
   - 估计程序和真值程序都改为互斥分类，各类计数之和等于分母（断言）；
   - 新增 competed、nonpresent_truth 两类；
   - 按细胞 ID 对齐，缺失细胞与 NaN 使用度单独计数；
   - 分母为 0 时返回 NaN；
   - 合并成员索引修正为原索引。
3. **稳定性**（`stability.py`）：改用新规则；处理 K=0；返回分母。
4. **模拟器**（`simulate.py`，生成器版本 A-0.2）：
   - 每个随机部件用独立命名流（公共随机数）；
   - 严格校验配置，未知键报错，prevalence 长度必须等于 n_activity；
   - 记录配置 hash 和分母；
   - 新增 `save_simulation`/`load_simulation`：用 sha256 校验，拒绝覆盖。
   - **注意**：相同 seed 下，A-0.2 与 v0.1 生成的数据不同。
5. **实验追溯**（新增 `experiment.py`）：
   - 确定性种子派生（SHA-256），按 replicate 或 cell 两种范围；
   - 单因子 / 全因子设计展开，支持下标语法（`activity_prevalence[1]`）；
   - K 方案（oracle / grid / fixed）；
   - 计划文件 plan.tsv，即失败率的分母；
   - 代码指纹、环境信息、JSONL 运行日志、按计划分母汇总状态。
6. **cNMF 适配**（`cnmf_adapter.py`）：修正缺口 G1–G11，说明见 `docs/07`。
7. **方法注册**（新增 `adapters/registry.py`）：sklearn ×3、cNMF；R 方法调用时明确报"未实现"。
8. **新增脚本**（`code/scripts/`）：
   - `make_sim_plan.py`：由规格生成计划；
   - `run_sim_plan.py`：生成或复用数据集 → 拟合 → 合同 → 指标 → 日志，拒绝覆盖已完成任务，阈值必须标明是冻结值还是占位；
   - `audit_match_rules.py`：论文结果 R1 的数据来源。
9. **配置**：
   - 新增 `configs/sim_smoke_plan.json`、`configs/sim_smoke_cnmf_plan.json`；
   - 按新校验规则修正了 `sim_E1_core.yaml`（下标语法）和 `sim_E3_negative_controls.yaml`（`activity_prevalence: []`）。
10. **测试**：
    - 新增 `test_matching_v02.py`（14 项）、`test_simulate_v02.py`（11 项）、`test_cnmf_adapter.py`（4 项，用仿冒 cnmf 模块）、`test_pipeline_sim.py`（1 项，缺 sklearn 时跳过）；
    - `run_all_tests.py` 改为自动发现测试并支持 SKIP。
    - `test_core.py` 未修改：按人工推演，它在 v0.2 下应仍能通过，但未经运行确认。
11. **文档**：新增 `docs/06`、`docs/07`、`论文提纲.md`、`关键未决问题.md` 和本文件；README 做了相应更新。

### 2026-11-23 · 协调者（Codex）第二轮验证（摘自 `验证记录.md`，原文以该文件为准）

- 测试：42 项全部通过。
- 48 个 sklearn 模拟任务：36 个 ok，12 个 not_converged（阈值为占位值）。
- 匹配规则审计：480 行（run × τ）中有 10 行两种规则的配对数不同，没有新规则少于旧规则的情况。
- 真实 cNMF 1.7.1：把 Numba 和 matplotlib 缓存改到工作区后，模拟冒烟成功。
- PBMC 工程子集（4 供体、400 细胞、K5、seed11）：sklearn KL、Fro 和 cNMF 的接口均返回 ok。
- R 两个环境的版本已记录。
- **以上都是接口与流水线的验证，不是方法性能结果。**

### 2026-11-23 · 第 3 轮（Claude）：R 方法适配

**本轮代码同样未运行**（没有 shell），R 脚本也没有做语法检查。

完成的工作：
1. **R 方法的完整实现**：Python 侧 `adapters/r_adapter.py`，R 侧 `adapters/r_worker.R`，覆盖 NMF_nsNMF、NMF_brunet、RcppML（优先），以及 CoGAPS、log1pNMF、LIGER_iNMF。说明见 `docs/08_R适配审计.md`。
   - **进程与运行**：每次拟合是一个独立的 Rscript 进程，并有资源测量和超时控制；iNMF 每个起点一个进程。
   - **输入与内存**：输入保持稀疏；稠密化在 Python 和 R 两处做上限检查。
   - **结果与校验**：结果以二进制写出，并有结构化 JSON；维度与 ID 都做校验。
   - **记录**：包版本、加载路径、`.libPaths`、告警和调用栈都会记录。
   - **路径与覆盖**：不硬编码任何路径；输出不覆盖。
2. **合同**：新增 `FACTOR_MODELS`（`linear_WH` / `linear_WSH_absorbed` / `inmf_shared_W` / `log1p_link`）、`canonicalize_run`、`require_linear`、`refit_common_space_run`，并在 `validate` 中检查 factor_model。
3. **`run_one`**：保留 timeout、oom、invalid_output 等真实状态，并记录失败阶段（`failure_stage`）与诊断字段。
4. **注册表**：R 方法接入，参数为冒烟规模的占位值，轨道 C 的历史参数单列在 `R_HISTORY` 中，没有默认采用。
5. **`run_sim_plan.py`**：
   - R 方法使用独立的 `r_work/<task>`；
   - 每条结果记录 factor_model 和 comparable_object；
   - Numba/matplotlib 缓存默认放在输出目录下（把协调者的修复固化下来）。
6. **新增 `scripts/run_h5ad_method.py`**：在 h5ad 上运行任一方法并输出合同，用于 PBMC 接口测试；不计算指标，不做方法比较。
7. **测试**：
   - 新增 `test_r_adapter.py`（13 项，不需要 R，使用仿冒 worker）；
   - 新增 `test_r_live.py`（8 项，真实 R，需设置 `NMFBENCH_RUN_R_LIVE=1`，否则 SKIP）；
   - `test_pipeline_sim.py` 中的失败方法改为 `NOT_A_METHOD`，因为 RcppML 已经接入。
8. **其他**：`r_adapter_template.R` 标记为已被取代（保留，不删除）；`audit_match_rules.py` 的输出增加 factor_model 列。

### 2026-11-23 · 协调者第三轮工作（据用户转述与 `验证记录.md`；原文以验证记录为准）

1. 测试：55 项常规测试通过（8 项 R live 测试在常规运行中跳过）；另在既有 R 环境与 overlay 下单独运行这 8 项真实模拟小样本测试，全部通过。
2. 发现并修正 R 适配器的 CP10k 分母错误：原先用筛选基因后的总数，现改为全部输入基因的每细胞总数。已补回归测试，R 适配器的 14 项测试全部通过。修正前的 R 拟合只用于接口测试。
3. PBMC 400 细胞上，六种 R 方法的真实接口试验（计算节点）：
   - nsNMF、brunet 在低迭代上限下为 not_converged；
   - RcppML 收敛；
   - CoGAPS、log1pNMF、iNMF 的收敛状态未知。
   - **这是工程试点，不是方法比较。**
4. 独立实现了模拟范式 B（`outputs/nmf_research_notes/simulation_alt`），只通过了基础不变量测试。
5. 初步实现 Hallmark ORA：sklearn 用 500 个 HVG 时，只有 20/50 个基因集达到预定的最小大小；cNMF 的 W 宇宙较大，为 50/50。因此不能用"显著基因集数量"给方法排名。
6. 历史 CM 的尺度与匹配审计结果：`outputs/nmf_research_notes/composition_audit/结果_v1`（已排除自配对）。
7. PBMC 36 项 R 多种子试验按预先冻结的计划在共享 scratch 运行，**禁止修改其代码快照和结果**。本轮没有触碰。

### 2026-11-23 · 第 4 轮（Claude）：E3 负对照与分层阈值冻结

**本轮代码同样未运行**（没有 shell）。本轮没有读取任何泛癌个体数据，也没有读取或改动 PBMC 多种子试验。

完成的工作：
1. **`nmfbench/nullcal.py`**：
   - 稀疏的组内基因置换；
   - null 统计量：对校准真值的最大余弦，以及同一数据集上重跑之间的最大余弦；
   - 次序统计量分位数、聚类自助法区间、Clopper–Pearson 区间、有限置换的 Monte Carlo p 值；
   - 严格的分层键；
   - 单层校准：分母、完成率、样本量、数据集数的拒绝规则，以及验证折检查；
   - 冻结文件的写入（不可覆盖）与精确查询（不回退）。
2. **`nmfbench/generators.py`**：范式 A/B 统一注册。B 只读引用、不写字节码、记录并可固定源文件 sha256；运行时检查真值语义；明确标注观测模型的错配。
3. **`experiment.py`**：
   - 实验展开支持指定生成器，数据集条目增加 `generator`、`K_true`、`scenario_hash`，范式 A 的 hash 不变；
   - `write_plan` 支持自定义列，并记录 plan.tsv 的 sha256。
4. **`simulate.save_simulation`**：支持 extra manifest 字段，并且不允许覆盖核心字段。
5. **三个新脚本** `make_null_plan.py` → `run_null_plan.py` → `freeze_thresholds.py`。`run_sim_plan.py` 改为：
   - 支持分层冻结文件，没有阈值的任务记为 `not_run_no_threshold`；
   - 检查 null 种子与评估种子不相交；
   - 拒绝 role=null 的评估数据；
   - 记录冻结文件的 sha256 与观测模型；
   - 支持范式 B 的数据集。
6. **配置**：`e3_demo_eval_spec.json`、`e3_demo_null_spec.json`、`e3_demo_eval_spec_B.json`（演示）；`e3_null_spec_template.json`（正式模板，含样本量算术）。
7. **测试**：`test_nullcal.py`（16 项）、`test_generators.py`（5 项，范式 B 源文件不存在时 SKIP）、`test_null_pipeline.py`（1 项，需要 sklearn）。
8. **文档**：新增 `docs/09`；`docs/03`、`docs/06` 加了指向说明。

### 2026-11-23 → 11-30 · 协调者：E3 演示运行（据 `验证记录.md`）

- 第三轮完整测试为 80 passed、0 failed、8 skipped（跳过的是默认不运行的真实 R 测试）。
- E3 演示在计算节点运行（作业 31149863）：A、B 两个范式各 36 个 null 拟合、9 个评估拟合，全部 ok；null 与评估的种子不重叠。q=0.9 的小样本演示，B 的验证折出现超阈警告。**仅为演示。**
- PBMC 的 R/Python 多种子试点使用冻结的代码快照（指纹 3111b3311209da0d）。**本项目不改动它们。**

### 2026-11-30 · 第 4b 轮（Claude）：E3 demo/formal 隔离与可审计检查

**开始前的检查**：第 4 轮之后中断的会话（11-23 16:23）在 `outputs/claude_nmf_initial` 中没有留下任何代码修改。所有 `.py` 文件的修改时间都不晚于 11-23 12:22；此后只有 `验证记录.md`（协调者）和 `待决策清单_20261130.md` 被改动。所以没有需要保留或回退的半成品。

**执行限制**：本会话可以使用 shell，但 Python 的执行（运行测试、`py_compile`、`python -c`）都需要审批，会话又是非交互的，因此**本轮没有运行任何测试**。只用 `jq` 校验了改动过的 JSON 配置；Python 代码只经过人工逐行推演，推演中发现并修正了 3 处问题（见下）。

完成的工作：
1. **新增 `nmfbench/e3audit.py`**：
   - 用途标签（demo | formal）；
   - 正式下限 `FORMAL_MINIMUMS`（暂定值）；
   - 计划阶段的样本量可行性检查；
   - 冻结阶段的全局审计（分层键完整并可精确重算；记录与计划一致；null 角色；实例唯一；校准折与验证折不相交；计数内容不重复；评估计划一致；null 与评估的种子、数据集 ID、config_hash 不相交）；
   - 评估阶段的用途判定与实例独立性检查。
2. **独立性的表述更正**：phase4b 任务说明要求 scenario_hash 也不相交，这在 exact 分层下会让评估查不到阈值。本轮**没有照做**，改为区分"场景身份（必须共享）"与"生成实例身份（必须不相交）"，并用专门的测试锁定这一点（docs/09 §11.4）。
3. **`nullcal.py` 升到 v0.5**：
   - 按生成实例（source_dataset_id）聚类；
   - 新增拒绝规则：`tau_is_sample_maximum`（⌈qn⌉=n）、`min_completed_runs`、`min_validation_datasets`；
   - 各结局分开计数；
   - 分层键拒绝含 `| = 制表符 换行` 的字段；
   - 新增 `null_row_key`，供计划和冻结两处共用。
4. **`make_null_plan.py`**：
   - null 规格必须声明 purpose；
   - 运行正式下限与可行性检查，正式计划不通过时不写计划；
   - manifest 记录 purpose、计划阶段检查结果和 null 实例身份。
5. **`freeze_thresholds.py`**：
   - 新增 `--eval-plan` 参数（formal 必须提供）；
   - 运行全局审计；formal 未通过时只写 `.REFUSED.json/.md`，退出码 2；
   - 冻结文件带 purpose、审计记录和实例身份；
   - 报告改写：demo 报告有醒目标题；不声称任何错误率得到控制；写明 Monte Carlo 误差、多程序问题和各项假设；列出 ⌈qn⌉/n 与各结局计数。
6. **`run_sim_plan.py`**：
   - demo、未标注或旧式阈值默认拒绝；
   - 加 `--allow-demo-thresholds` 后，产出整体标为 demo，并写入 `DEMO_RESULTS_NOT_FOR_INFERENCE.txt`；
   - formal 冻结文件须带通过的审计记录；拒绝 `.REFUSED.json`；
   - 实例独立性检查；
   - 拒绝在同一个输出目录里混合不同用途或不同阈值文件的结果。
7. **配置**：
   - `e3_demo_null_spec.json` 加上 `purpose: demo`；
   - `e3_null_spec_template.json` 加上 `purpose: formal` 和 `min_validation_datasets: 5`，并更正样本量算术（K≈7 时 30 个数据集**不够**，至少需要 32 个）。
8. **测试**：
   - 新增 `test_e3audit.py`（19 项，每条拒绝规则至少一项，另有"共享场景不被误判"的测试）；
   - 改写 `test_null_pipeline.py`（2 项：正式计划在计划阶段被拒绝；demo 全流程含拒绝/放行）。
9. **文档**：
   - `docs/09` §11（含人工调用命令：demo 与 formal 各一套）；
   - 新增 `docs/10_E3演示阈值迁移说明.md`（已有演示文件不改写）；
   - 新增 `决策暂定建议_20261130.md`（Q13 的建议与清单不同，附理由）。

人工推演中修正的问题：
- 正式计划的校准数据集检查原来只与规格中的 `min_datasets` 比较，演示设置能通过；改为与 max(设置, 正式下限) 比较。
- `_parse_key` 遇到不含 `=` 的片段会在解包时抛错；改为先检查形状。
- 样本量模板的算术漏乘了完成率下限。

### 2026-12-01 · 第 4b 轮复核（Claude）：重复下达的 phase4b 任务

**开始前的检查（更正任务说明中的前提）**：任务说明认为第 4 轮中断后 `outputs/` 下没有 `.py` 被修改。实际上，第 4b 轮已于 11-30 完成并正常结束：
- 会话日志 `work/claude_goal_phase5_stream.jsonl` 以 `success` 结束（68 轮）；
- `work/claude_quota_watch_phase5_status.json` 的状态为 `task_finished`；
- 上一条目列出的文件（`e3audit.py`、`test_e3audit.py`、`docs/10` 等）都已存在，内容完整，没有发现写到一半的文件。

因此**没有回退，也没有重做**，只在其上做增补。`验证记录.md` 中还没有第 4b 轮的运行结果，所以 4b 的全部代码仍处于"已编写、未运行"状态。

**执行限制**：本会话只有文件读写和检索工具，没有 shell，**没有运行任何代码或测试**。

复核后补上的缺口（详见 `docs/09` §12）：
1. `e3audit.manifest_checks`：
   - `purpose_matches_spec`：manifest 顶层的 purpose 不受 spec_hash 保护，原先只改 manifest 就能把 demo 计划升级为 formal；
   - `settings_match_spec`：同理，适用于 calibration_settings。
2. `e3audit.duplicate_record_check`：`null_stats.jsonl` 中有重复任务记录时，formal 拒绝。原先静默取最后一条，"重跑到成功为止"会让预定分母失真。
3. `e3audit.eval_coverage_check` 和 `freeze_thresholds.eval_task_keys`：逐个评估任务精确计算分层键，没有对应 null 层的任务在 formal 下是 error。
4. `e3audit.strata_frozen_check`：逐层校准之后，只要有一层被拒绝，formal 就整体拒绝；`.REFUSED.md` 列出各层的理由。原先个别层被拒绝时，仍会写出 formal 文件。
5. `FORMAL_MINIMUMS` 新增 `min_completed_runs_min=20`、`min_validation_datasets_min=5`（暂定值）。原先这两个层内下限默认为 0，在 formal 下也可以不检查。`e3_null_spec_template.json` 补上了对应的键。
6. `run_sim_plan.py`：使用 formal 冻结文件时，评估计划的 spec_hash 必须等于冻结文件的 eval_spec_hash，且能由规格重算，否则拒绝；demo 下只警告。
7. `freeze_thresholds.py`：拒绝逻辑合并为 `refuse()`；跳过 `null_stats.jsonl` 中的空行。

未改动：
- truth metrics 的并列 AP 与 top-N 处理、R 适配器的文库分母及其回归测试；
- PBMC 多种子试点的冻结快照（3111b3311209da0d）及其结果；
- 已有的演示冻结文件；
- `outputs/claude_nmf_initial` 以外的任何文件。

新增测试（未运行）：
- `test_e3audit.py` +8 项，共 27 项：
  - `test_formal_minimums_require_layer_floors`
  - `test_manifest_purpose_upgrade_refused`
  - `test_manifest_settings_tamper_refused`
  - `test_duplicate_task_records_refused`
  - `test_eval_coverage_formal_error_demo_warning`
  - `test_any_refused_stratum_blocks_formal_freeze`
  - `test_q_n_relation_at_formal_q`
  - `test_eval_plan_must_match_frozen_eval_spec`
- 原有的 `test_formal_minimums_reject_demo_settings` 中"正式设置通过"一例补上了两个层内下限。
- 新增 `test_freeze_refusal.py`（2 项，脚本级，不需要 sklearn）：
  - `test_formal_freeze_refused_writes_only_refusal_files`
  - `test_manifest_only_purpose_upgrade_refused_by_script`

### 2026-12-02 · 逐方法走查（Claude，本会话实际运行）

- 位置：`outputs/method_walkthrough_20261202/`。主文档为 `逐方法走查记录_20261202.md`，候选方法调研为 `候选NMF方法调研_20261202.md`。
- 在 1 个模拟数据集上依次运行了注册表中的 10 个方法（K=5，seed 11），另外试跑了候选方法 fastTopics（`nmf_r43` 中已有 0.7.38）。11 个运行都返回 ok 或 not_converged，合同问题为空。**这是走查，不是 benchmark，不能用于排名。**
- **重要发现（影响已有指标）**：`metrics_truth` 的基因层指标（gene_AUPRC、top-N）按原始载荷排序，被共享基础谱主导，真值 W 自己的 AUPRC 只有 0.13–0.35。τ=0.7 的原始余弦匹配会把漏掉的程序判为已匹配。新口径（特异性分数）目前只在走查脚本中实现，**没有改动本目录的代码**，是否采用待用户决定。
- 未修改本目录的任何代码或配置，也未安装软件。

### 2026-12-02 · CanSig 借鉴评估（Claude）

- 阅读 CanSig 正式版（Barkmann et al., *Cancer Res* 2026；PMC 全文）并对照本项目记录，写出 `docs/11_借鉴CanSig的评测设计.md`（设计草案）。
- 结论：CanSig 的真实数据任务层可以大部分借用，包括文献真值重发现、外部数据集重发现、跨方法/跨数据集一致性、样本效率、稀疏化与 k/k+1/k+2 展示；它的阶段一 scIB 整合评分不适用于 NMF；临床关联必须修正后才能用。
- CanSig 的签名打分指标能同时缓解走查的发现 1（基础谱）和发现 4（可比对象不一致），但需要特异性 top-N、按程序类别分层和零分布校准。
- 建议的第一步（不需要重新拟合）：用该指标重新给 12-02 走查的 11 个运行打分。
- 没有运行代码，也没有改动代码或配置。

### 2026-12-02 · 项目总体规划（Claude）

- 写出 `docs/12_项目总体规划_研究问题与真值体系.md`（草案）。
- 主要建议：
  - 把项目目标从"给方法排名"改为三个研究问题：恢复的决定因素（流程 vs 算法）、无真值诊断的可靠性、真实数据验证；
  - 真值分五级（G1 模拟、G2 半合成、G3 自然实验如 Kang IFN、G4 文献参照、G5 无真值）；
  - 主指标改用无阈值的连续指标，E3 降级为辅助指标的校准；
  - 先做最小可行版本（4–5 个方法 + 1 个基线，在模拟核心网格上）。
- 待用户确认研究问题和主指标。没有运行代码，也没有改动代码或配置。

### 2026-12-03 · 详细设计 v1（Claude）

- 根据用户 12-02 的决定（恶性细胞为主；临床层用模拟生存真值 + 随机签名零分布；以 NMF 数学原理为主体，与整合 + 聚类路线的比较只占小部分；状态只评状态型程序，活动程序用连续指标），写出 `docs/13_详细设计_恶性细胞NMF原理benchmark.md`。
- 主要内容：
  - 八条原理轴；控制原理实验（E-P）与真实实现实验（E-I）；
  - 恶性细胞生成器 C（拷贝数片段，六类程序）；
  - 三层指标与临床模拟场景；
  - 数据清单；粗估约 1300 CPU 小时；
  - 11 条可证伪假设；P0–P8 任务。
- 没有运行代码，也没有改动代码或配置。sci-Plex 和等位基因数据的可获取性尚未核实。

### 2026-12-03 · 外部评审回应（Claude）

- 阅读 GPT 对 docs/11、13 的评审，写出 `docs/14_外部评审回应与设计修订.md`。
- 核实结果：
  - CanSig 的 `eval.py` 确实是贪心一对一匹配，并把负相关截断为 0。docs/11、13 中"同一签名可被多个真值选中"的说法有误，已在 docs/14 更正；
  - CSI-GEP、acNMF、sciRED、PRISM-GEP 都经 PubMed 核实存在，不再使用"首个 NMF 家族 benchmark"的说法。
- 修订：
  - 定位改为 assumption-aware / 可识别性；
  - 签名提取方式本身作为一个研究问题；
  - W、H、签名打分三者并列；
  - 补上冗余类别；
  - 患者等权；
  - 患者数 × 细胞数二维网格；
  - 情境依赖程序加入生成器；
  - 零分布主分析改用 per_run_max 或按 K 分层。
- 保留的不同意见：扰动数据优先选恶性细胞；模拟临床层保留在主线中，真实 TCGA 推后（待用户决定）。
- 没有运行分析，也没有改动代码。

### 2026-12-03 · 项目总计划 v2（Claude）

- 写出 `docs/15_项目总计划_v2.md`，合并并取代 docs/11–14 的设计部分。
- 主要内容：
  - 七个研究问题与可证伪假设；
  - 真值分级 G1a/b/c–G5；生成器 C 有五个 F 版本；
  - 九条原理轴；两条实验轨道（成对消融 B1–B9，以及软件面板）；
  - 三种评分口径与六类失败模式；
  - 二维样本网格；临床传导模拟；R-L/R-T/R-X/R-P；
  - 约 1500 CPU 小时；P0–P9 约 22 周；八张图。
- 下一步是 P0（评价基础）。待用户决定的事项列在 §14。没有运行分析，也没有改动代码。

### 2026-12-03 · 真实数据运行规划 + 环境损坏发现（Claude）

- 规划：`outputs/real_data_plan_20261203/真实数据运行规划.md`。新增 GeneNMF（按样本 NMF + 元程序，合同新类型 `metaprogram_consensus`）与 fastTopics；真实数据分 PBMC Kang18（R1）、泛癌 analysis-ready v1（R2，P-mal 与 P-tme 两类对象，S/M/L 层）、规模（R3）。
- **阻塞**：共享环境 `scrna_r_full`（位于 scratch 存储）在 2026-12-03 09:05 前后有 547/573 个 R 包丢失 `DESCRIPTION`，所有 R 方法都无法加载；`scrna_r_covarnet(2)`、`scanpy`、`scvi` 也受损；`nmf_py` 目前仍正常。原因疑似 scratch 清理（未经证实）。**没有做任何修复**，等待用户决定。
- GeneNMF 源码已下载到 `work/genenmf_src/`；SnowballC、lsa 已装入隔离库 `work/r_libs_genenmf/`。GeneNMF 本身因基础库损坏无法安装。

### 2026-12-03（下午）· 按用户决定推进（Claude）

- 用户决定：
  - 环境不建在 scratch；
  - 泛癌 TME 区室选成纤维，纳入补充来源；
  - GeneNMF 两种口径都报告，每个样本至少 200 个细胞；
  - 纳入 scHPF 和 Spectra。
  - 指标是否改为特异性空间：仍未决定。
- **成纤维数据**：
  - tme_v1/run_v2 已经包含补充来源（70 个来源），直接使用 `marker_label == fibroblast`，共 179,569 个细胞，其中 ≥200 个成纤维细胞的单位有 232 个。
  - 标签导出到 `<项目目录>/labels/`。
  - 原始计数子集导出到 `.../nmf_benchmark/data/fibroblast_tme_v1_counts.h5ad`：179,569 × 99,067，非零元素 3.9 亿，非整数值为 0，sha256 1d99abe9…。
  - 第一次运行在读取基因名时因 numpy StringDType 报错，已修正。
- **环境**：
  - 另一会话正在把全部环境重建到 `envs/conda_labshare/`，用户要求复用现有环境。
  - 本会话在 `envs/persistent/` 的重复构建先误用了 scratch 缓存（`conda 配置文件`），重试时又超出 项目存储配额，已取消，半成品删除。
  - 新方法改为迁移完成后补装进现有环境或叠加库，见规划 §6a。
- 规划已更新：`outputs/real_data_plan_20261203/真实数据运行规划.md` §6a。

### 2026-12-04 · 探索性实验方案（Claude）

- 写出 `docs/16_探索性实验_CanSig数据全方法运行.md`。
- 核实：
  - CanSig 的配置和预处理（恶性细胞 → QC → 只保留 G1 期 → 删除 G1 细胞 ≤50 的样本 → 4000 个按批次选取的 HVG）；
  - 真值签名文件不在仓库中；
  - Zenodo 14755682 只有一个 20.65 GB 的 tar.gz，内容未核实。
- 用户要求代码易读、便于人工核对：已写入 §6（每个方法一个独立脚本、参数附来源、每次运行输出说明.md、玩具测试）。
- 待用户确认：数据存放位置（/vast），以及是否先下载 Zenodo 压缩包。

### 2026-12-04 · 真实数据工程预实验：12 种方法 × T/NK（Claude）

- 在 4 个肿瘤样本（4 个来源、4 个癌种）的 T/NK 细胞上，用统一接口运行 12 种 NMF 方法、2 个 K 值，计划 154 个任务全部完成、无一出错；每个任务单核、内存 < 1 GB，集群上约 6 分钟跑完。
- 发现正式运行前要修正的三件事：统一各方法的基因空间；核查三种方法的随机种子是否真正改变初始化；brunet/nsNMF 增加迭代或标注未收敛。
- **这是工程预实验，不是 benchmark 结果。** 输出在 `outputs/pilot_tnk_1h_20261204/`；公开页面见 GitHub 仓库 `pilots/2026-12-04_TNK_engineering_pilot_zh.md`。

### 2026-12-04 · NMF 环境与新方法接入基本完成（Claude）

- **结论：NMF 相关的环境问题基本处理完成**，所有方法都可以在同一个镜像中运行。其他分析环境的修复转为下一步（见本条末尾）。
- **环境**：
  - 把 `nmf_py` 合并进 R 镜像 `scrna_r_full.sif`。同一个镜像内现在包括：
    - `nmf_py`（Python，含 cNMF）；
    - `scrna_r_full`（R 4.3.3）；
    - 叠加库 `nmf_r43`、`genenmf`、`genenmf_0.4.0`。
  - R 方法从 nmf_py 直接调用同一镜像内的 Rscript，不再嵌套启动 apptainer。
  - 旧镜像移到 `_superseded_20261204/`，没有删除。
- **新方法**（都固定版本，与 PyPI/CRAN 的 sha256 一致；没有改动已有的包）：

  | 方法 | 版本 | 位置 | 说明 |
  |---|---|---|---|
  | scHPF | GitHub simslab/scHPF @ df4cb468（0.5.0） | nmf_py | |
  | Spectra | scSpectra 0.2.1 | nmf_py | 另补 opt-einsum 3.4.0、pyvis 0.1.9、jsonpickle 4.1.4 |
  | GeneNMF | 0.9.2 + lsa 0.73.4 | `rlib/genenmf` | 按规划 §6a |
  | GeneNMF | 0.4.0 | `rlib/genenmf_0.4.0` | 只用于与 CanSig 对照 |

  - 两个 GeneNMF 库只与基础库搭配（RcppML 0.3.7.1），不能与 `nmf_r43`（RcppML 1.0.0）叠加，worker 会检查。
  - nmf_py 前后对比：pip 只多这 5 个包，conda 层逐项相同；R 只多 3 个包。
- **`nmfbench` 接入**（三个方法的模型对象各不相同，需要分开标注）：
  - **GeneNMF**（R 适配器）：
    - 合同新增 `factor_model = metaprogram_consensus`：W 为元程序权重；GeneNMF 没有原生 H，H 用逐细胞 NNLS 回拟合得到，在 manifest 中标注，不计重构误差。
    - 每个样本至少 200 个细胞，不足的样本整组排除并计入分母。
    - nMP 支持两种口径：nMP = K，或按 silhouette 自选。
    - 合同中 K 记录实际得到的元程序数，请求值另记为 `K_requested`。
  - **scHPF**：
    - 只接受整数计数；导出 W = E[β]、H = E[θ]ᵀ（线性）。
    - scHPF 本身不报告为什么停止，适配器按 scHPF 自己的规则从 loss 历史重新判断停止原因。
  - **Spectra**（半监督，单列轨道）：
    - 先验必须由调用方给出，并预先冻结；基因范围固定为输入的基因列表（不并入先验中的其他基因）。
    - 导出内部参数构成的线性 WH。
    - 训练循环与库自带的完全一致，有测试验证。
  - R 库路径可以按方法单独指定（`NMFBENCH_R_LIBS_<方法>`）。
- **测试**：在新镜像内运行全部测试（含真实 R）：**141 passed, 0 failed, 0 skipped**。
  - 包括原有 10 项 R live 测试（T10 的 R 适配现已实测通过）、GeneNMF 两种口径、scHPF 与 Spectra。
  - 新增 17 项测试，其中一项先用真实 R 解析 `r_worker.R`：本轮曾因 `r_worker.R` 的一个语法错误让所有 R 方法同时失败，验证时发现并已修正。
- **已知限制与偏差**：
  - Spectra 0.2.1 导入时需要 `pkg_resources`，而 nmf_py 的 setuptools 84 已不再提供。`nmfbench` 只在导入时临时提供一个替身，没有改动环境；在 nmfbench 之外直接 `import Spectra` 仍会失败。
  - GeneNMF 0.4.0 在 CanSig 原容器中搭配的是 Seurat 4.3.0，这里是 Seurat 5.3.1。
- **另起的 CanSig 试点**（GBM，Neftel SmartSeq2；只用一个数据集，评分是样本内的，属于探索性结果）：
  - 3CA 数据无法下载，改用 GEO 数据加 CanSig 的元数据重建；CanSig 的评分能复现到误差 ≤0.025 以内。
  - 观察：
    - CanSig 分数随 K 增大一直上升，不惩罚程序被拆分；
    - 输入尺度比损失函数影响更大；
    - 保留周期细胞时，按尺度归一的方法会先分出一个细胞周期因子。
- **下一步：处理其他环境问题**，包括：
  - `scrna_r_covarnet` / `scrna_r_covarnet2` 镜像；
  - `blisa_r43`；
  - `envs/py_magic_venv` 链接；
  - 改写 3 个用 `micromamba activate` 的历史脚本；
  - scratch 上旧环境与构建中间文件的清理（由用户决定）。
- **路径变化**：`envs/conda` 已从 scratch 改指向 `envs/conda_images/`（一组薄包装脚本），旧脚本的 `envs/conda/<env>/bin/python|Rscript` 写法仍可用。

  详细记录在 `<项目目录>/envs/migration_20261203/README.md`。

### 2026-12-05 · CanSig 数据上的 NMF 探索性实验完成（Claude）

- 范围：CanSig 的 10 个单细胞数据集（GBM 5、LUAD 3、cSCC 1、BRCA 1；RMS 因 Zenodo 中没有真值签名未做）。表达数据从 CanSig 原文指定的 3CA 网站下载（仓库脚本中的 Dropbox 旧链接已失效），按 CanSig 的代码预处理，规模与原文一致。
- 方法：11 种 NMF + sklearn_fro_long + cNMF_n100 + GeneNMF 0.4.0（CanSig 口径）；扩展变量：K = 2–12、10 个种子、跨种子共识、cNMF 20/100 次分解与 density 0.5/0.1、签名提取方式（特异性 / 原始载荷）。
- 规模：3,038 次运行 + 128 个跨种子共识 + 30 次 GeneNMF，约 530 CPU 小时。
- 对齐：bulk 得分与 CanSig 保存值完全一致；单细胞得分中位差 0.003–0.015（3CA 数据有更新）；GeneNMF 在 Kim、Ji 上完全复现。
- 主要发现：
  - 平均得分 BBKNN 0.63、scVI 0.60、scalop 0.60，之后是 LIGER 0.59、加基因缩放的 Frobenius NMF 0.58；
  - 基因加权和多样本结构是关键因素；签名提取方式与基因加权有交互；
  - CanSig 得分随 K 单调上升，最高点在 K = 7–12，而稳定性指标倾向 K = 3–5；
  - KL/泊松类方法和 LIGER 对种子敏感，单次运行得分可相差 0.3；
  - 迭代预算和 cNMF 的 density 阈值影响很小。
- 事故：运行期间修改了运行器脚本，导致 50 个任务报错（结果已写出，补做检查后全部通过）；26 个 brunet/nsNMF 任务因内存不足，用 24 GB 重跑。
- 结果发布在 GitHub `log/2026-12-05_cansig_nmf_pilot/`。

---

## 任务表
状态：✅ 已完成并经协调者验证；🟡 已编写、未验证；⬜ 未开始；⛔ 被阻塞（括号内为依赖）。

| ID | 任务 | 优先级 | 状态 | 依赖 / 备注 |
|---|---|---|---|---|
| T01 | 合同、规范化、基础匹配 v0.1 | P0 | ✅（v0.1） | 验证记录.md |
| T02 | 匹配规则修正 + 互斥分类 + 边界处理 | P0 | ✅ | 第二轮 42 项测试通过 |
| T03 | 模拟器 A-0.2（随机流、校验、hash、保存/读取） | P0 | ✅ | 同上 |
| T04 | 实验展开、计划、日志、分母 | P0 | ✅ | 同上；48 任务冒烟 |
| T05 | 模拟流水线脚本 | P0 | ✅（第 2 轮版本） | 第 3 轮又有小改动（R 工作目录、comparable_object、缓存目录），**未重测** |
| T06 | cNMF 适配 v0.2 | P0 | ✅ 接口层 | 真实 cNMF 1.7.1 模拟与 PBMC 子集均 ok；各次分解的收敛状态仍未采集；docs/07 §3 的 API 键名（nmf_genes_list、k_selection_stats）实测情况未在验证记录中写明 |
| T07 | R1 匹配规则审计（模拟数据） | P1 | ✅ 冒烟规模 | 480 行中 10 行不同；只是口径演示，不是效应估计 |
| T08 | E3 负对照流水线（置换数据进计划、τ 校准并冻结） | P1 | 🟡 | 第 4 轮实现；协调者已运行 demo（q=0.9）。第 4b 轮加入 demo/formal 隔离与审计，12-01 复核又补了 6 条拒绝规则，**均未运行** |
| T08f | 正式下限与样本量规则由用户确认（Q12–Q17） | P1 | ⛔（用户决定） | 暂定值见 决策暂定建议_20261130.md |
| T08g | 按程序类别（身份/活动）分层的阈值，以支持 perm_celltype null | P2 | ⬜ | Q13 |
| T08h | 评估 run 的方法基因宇宙大小是否在校准范围内 | P2 | ⬜ | docs/09 §11.7 |
| T08b | τ_p 规则，以及 τ_r/δ 的 null 校准 | P1 | ⬜ | docs/09 §10 |
| T08c | 零程序、仅细胞类型、纯批次负对照接入计划生成器，作诊断报告 | P2 | ⬜ | |
| T08d | PBMC 稳定性 null（调参供体内按供体置换，只校准 τ_stab） | P1 | ⬜ | 不碰评估供体，也不碰多种子试验 |
| T08e | 正式 E3 运行（模板 q=0.99，约 30 个校准数据集/层） | P1 | ⛔（先确认 docs/09 §10 中的设置，并做计算预算） | |
| T09 | 复合匹配诊断（docs/06 L1） | P2 | ⬜ | M3 |
| T10 | R 方法适配（nsNMF、brunet、RcppML、CoGAPS、log1pNMF、iNMF） | P1 | 🟡 | 第 3 轮已编写，未运行；需要 test_r_adapter 与 test_r_live 实测，并核对 docs/08 §4 |
| T10b | R 输入改为二进制稀疏格式（规模实验前） | P2 | ⬜ | docs/08 §5 |
| T10c | iNMF 组变换与 rliger 的逐元素比对；是否接入完整 rliger | P1 | ⛔（Q3） | |
| T11 | 统一共识包装器（E8） | P2 | ⬜ | |
| T12 | 资源测量器自检 + 把 run_measured 接入流水线 | P2 | ⬜ | Q6 |
| T13 | 模拟范式 B | P1 | 🟡 | 协调者已独立实现（simulation_alt，基础不变量测试通过）；第 4 轮通过 generators.GenB 接入，未运行；没有批次/混杂谱，E4 不能用 |
| T14 | T2 掺入（PBMC） | P1 | ⬜ | PBMC 数据已由协调者获取（Kang18，见 outputs/nmf_research_notes/pbmc/）；QC 与供体划分尚未冻结 |
| T15 | 富集分析模块 | P2 | 🟡（协调者） | 协调者在 nmf_research_notes/enrichment 初步实现 Hallmark ORA。发现基因宇宙差异会导致可检验的基因集数不同（20/50 对 50/50），所以不能按显著集数量排名。尚未接入本包 |
| T16 | 投影一致性、来源 AUC | P2 | ⬜ | |
| T17 | 泛癌：患者划分文件与调参/评估流程 | P3 | ⛔（Q1） | |
| T18 | 轨道 C 补充证据 S1–S3（历史 W/H 用新匹配重算） | P1 | 🟡（协调者） | 协调者已在 nmf_research_notes/composition_audit/结果_v1 完成尺度与匹配审计（已排除自配对）；本轮没有复核其内容 |
| T19 | 组成型模拟（S4） | P2 | ⛔（M6） | |
| T20 | 统计汇总（混合模型、自助法） | P2 | ⬜ | |
| T21 | 论文方法章节随实现更新 | 持续 | 🟡 | 论文提纲.md |
