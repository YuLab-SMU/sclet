# 开发计划：先修设计缺陷，再验证，最后发 1.2.0（2026-11-26 起，11-27 修订）

> 基线：`devel` @ `51f21df`（2026-11-17），版本 1.1.0.001，`v1.1.0` 已打 tag，
> R-CMD-check 四个平台全绿，工作区干净。
> 本文件是 [`ai-product-roadmap.md`](ai-product-roadmap.md) P0–P6 之后的下一份计划。
> 积压条目编号沿用 [`notes/backlog-ai-layer.md`](../notes/backlog-ai-layer.md)（B*）。
>
> **11-27 修订**：在原来的 A（收尾）→ B（验证）→ C（发布）之前，加了一个**阶段 R：设计修复**。
> 来源是 11-27 的三路只读设计审查（core/API、AI 层、工程），每条都用 `load_all`
> 实际跑过，复现脚本放在 [`review-probes-2026-11-27/`](review-probes-2026-11-27/)。
> 下文编号：`C-n` 来自 core 审查，`AI-n` 来自 AI 层审查，`E-n` 来自工程审查。
> 其中 E-N1、AI-N1（probe6）和 C-4（`core/sclet_rev6.R`）由 lead 独立再跑过一遍，确认属实。

## 0. 一句话

路线图 P0–P6 已经落地，但审查发现了几处**会静默给出错误结果或绕过安全边界**的设计缺陷：

- 在新机器上，所有 Python 后端第一次调用都会失败；
- 跑过 UMAP 之后再做 Harmony 整合，实际用的是 2 维的 UMAP，而不是 PCA；
- design 确认的 gate 可以被绕过；
- `get_malignancy()` 返回的是 warning 文本，不是结果。

这些必须在发版前修好，而且要在跑分**之前**修：执行时补上 prerequisite 复查之后，离线跑分的结果本身会变，先跑分就白跑了。

顺序因此改为：**R（修设计，约 1.5–2 周）→ A（收尾）→ B（验证）→ C（发布）**。
本计划期间**暂停新增领域 action**。

## 1. 起点事实（实测）

| 事实 | 怎么测的 |
|---|---|
| registry 有 54 个 action | `length(AIDefaultExecutionRegistry(scuttle::mockSCE(), include = "all"))` |
| benchmark 覆盖表有 51 行，缺 3 个 `run_sample_*` | `check_registry_coverage()` 非零退出（第 4 次漂移） |
| 覆盖表检查脚本独立运行报 `could not find function "load_sclet"` | 实测 |
| `SCLET_ENV_ROOT` 指向空目录时，`sclet_basilisk_run(sclet_scvi_env, ...)` 报 `sclet_env_setup_failed`，而且不会自动建环境 | lead 实测 |
| `confirm_design(condition = "Cell_Cycle") → run_integration(batch = "Treatment")` 能通过验证并执行完成，但 Treatment 从未被确认为 batch | lead 跑 `ai/probe6.R` |
| 同时有 PCA 和 UMAP 时，`DefaultReduction()` 返回 `UMAP` | lead 跑 `core/sclet_rev6.R` |
| `library(sclet)` 加载约 9.1 s，载入 129 个 namespace；Imports 有 27 个（之前说的 38 不对），Suggests 59 个 | 工程审查 |
| 117 个测试文件，1058 个 `test_that`；285 处 `skip_if_not_installed`，其中 ≥108 处检查的是硬 Imports 的包，永远不会触发 | 工程审查 |
| NEWS.md 有 96 KB；还开着的积压条目：B16、B18、B19、B20/B21、B26、B31 | 读文件 |

## 2. 阶段 R：设计修复（发版前必须做）

每条都写了位置、症状、修法、工作量和验收标准。**每个修复都要配一条用真实运行钉住的测试**，不许测试里手工构造期望的形状（C-2 的旧测试就是这样把 bug 当成了预期行为）。

### R0 正确性和安全边界（阻塞发版，约 4 天）

**R0.1 Python 环境第一次用就失败，而且建完从不 import 验证（E-N1 + E-N2）**
- 位置：`R/zzz.R:47-73` 的 `.onLoad` shim 用 `sclet_env_path(envname)`（`create = FALSE`）替换了 basilisk 的 `obtainEnvironmentPath`。basilisk 原本会在第一次使用时加锁建环境，这一步被吞掉了。改任何一个 pin，路径的 hash 都会变，所以每次改 pin 之后也会失败。
- 顺带的问题：
  - 没有锁，两个进程会同时建同一个环境；
  - 只用 `dir.exists()` 判断“建好了”，建到一半被中断也会被当成建好；
  - 报错建议去设 `BASILISK_EXTERNAL_DIR`、去读 NEWS，从来不提 `sclet_env_path(create = TRUE)`；
  - 环境名单在 `zzz.R:18-28` 和 `basilisk.R:191-201` 各维护一份（都是 8 个，AGENTS.md 写的是 7 个）；
  - `sclet_gpu_env` 里的 cell2location 0.1.5 因为 pyro 冲突根本 import 不了。
- 修法：
  1. 在 `sclet_basilisk_run` 里直接把 `sclet_env_path(env@envname, create = TRUE)` 当作路径传给 `basiliskStart`（basilisk 1.26 接受路径字符串）；
  2. 建环境时加文件锁，成功后才写完成标记；
  3. 每个环境声明一份要 import 的模块清单，建完后用 `sclet_env_run` 的干净环境做一次 `python -c "import …"`，通过了才写标记；
  4. 导出 `sclet_env_check()`；
  5. **删掉 shim**，`unlockBinding` 的 NOTE 也随之消失；
  6. 环境名单只留一份；
  7. 修好或去掉 gpu env 里的 cell2location。
- 工作量：约 1 天。
- 验收：
  - 新开一个空的 `SCLET_ENV_ROOT`，第一次调用能自动建成并跑通（至少测一个小环境）；
  - 并发两个进程不会互相破坏；
  - 建到一半 kill 掉，下次会重建；
  - 故意写一个 import 不了的 pin，`sclet_env_check()` 能报出来；
  - 改 `DESCRIPTION` 版本号，环境路径不变（`test-env-path-version-free.R` 照旧通过）。
- 改之前先读 [`python-notes.md`](python-notes.md)。**不要动 pins。**

**R0.2 AI 执行时不复查 prerequisite，design gate 可以绕过（AI-N1 + F2）**
- 位置：
  - `ExecuteAIPlan`（`ai-execution.R:1855-2166`）完全不调用 prerequisites；
  - `planned$design_confirmed` 只是一个布尔值（`ai-planning.R:438-440`），确认任意角色、任意列都能让 gate 通过；
  - `ai-planning.R:1236` 在没有 object 的情况下，只要有 `context_fingerprint` 就签发 token。
- 复现：
  - `ai/probe6.R`（绕过 design gate）；
  - `ai/probe8.R`：用 `object = NULL` 验证，签发 token，再拿到真实对象上执行，结果是 completed。
- 修法：
  1. 执行每一步之前，用 live object 和已解析的参数重跑 `sclet_ai_call_prerequisites(..., planned = NULL)`，不通过就拒绝；
  2. design 承诺改成带 role→column 的对应关系，两个 gate（`ai-registry-integration.R:83`、`ai-registry-enrichment-communication-milo.R:553`）共用一个 helper；
  3. 删掉 `|| !is.null(plan$context_fingerprint)`。
- 工作量：约 1 天，包括修测试。
- 验收：probe6 和 probe8 都变成拒绝；现有 `confirm_design → run_milo / run_integration` 这类合法链路照旧能通过。
- 注意：这一条会改变 B-1 离线跑分的结果，所以 B-1 必须排在它后面。

**R0.3 同一个 active reduction 既用于画图又用于计算（C-1）**
- 位置：`RunUMAP`（`dimred.R:388`）和 `RunDiffusionMap`（`:486`）会把自己设成 active reduction，之后 `FindNeighbors`（`clustering.R:18`）、Harmony（`integration.R:78`）、scenic、geneset、workflow 的默认值都会取到它。没有设置 state 时，`DefaultReduction` 也优先选 UMAP（`dimred.R:50`）。
- 复现：PCA(10) → UMAP 之后：
  - Harmony 静默输出 2 列的结果；
  - `FindNeighbors(dims = 1:10)` 报 subscript out of bounds；
  - `FindNeighbors(dims = 1:2)` 静默在 UMAP 上建图。
- 修法：把“展示用的 embedding”和“计算用的空间”分成两个槽位；或者至少让计算类函数默认只取 PCA 或整合后的空间，永远不取 UMAP、tSNE、DM。**这会改变默认行为**，在 NEWS 里写明。
- 工作量：0.5–1 天。
- 验收：上面三种情况都改用 PCA，或者给出明确的报错。

**R0.4 `get_malignancy` / `has_malignancy` 读错（C-2）**
- 位置：`malignancy.R:734` 把结果 list 本身写进了 legacy 槽位，但 `analysis-accessors.R:590-601` 按“以 id 为键的 list”去读。
- 症状：
  - `get_malignancy(out)` 返回 warnings 文本；
  - `get_malignancy(out, id = "malignant")` 返回 NULL；
  - 走 `CallMalignantCells` 那种 state record 时，`has_malignancy` 返回 FALSE。
- 修法：改成通过 `sclet_get_analysis_by_type(type = "malignancy")` 读取。`test-annotation-bucket-separation.R:78` 改成用真实运行的结果来测。
- 工作量：1–2 小时。

**R0.5 `sclet_copilot()` 把用户的问题丢掉了（AI-N2）**
- 位置：`copilot.R:43-57` 是一份独立实现，最后发给模型的内容里根本没有 question（`ai/probe7.R`）。
- 修法：改成转发给 `AskAI(sce, question, ...)$answer`，并标为 deprecated。
- 工作量：15 分钟。

**R0.6 读错字段路径时，NA 被当成 measured 证据写进去（AI-N4）**
- 位置：`sclet_ai_mainline_number()` 默认返回 NA（`ai-registry-mainlines.R:101`），`RecordAIEvidence` 也接受 NA（`ai/probe4.R`）。
- 修法：
  - 证据值里出现非有限数时，除非事先声明为 optional，否则拒绝；
  - 加一个严格读取函数，字段不存在就报错。
- 工作量：半天。
- 验收：probe4 里那个拼错的字段名会报错，并且报错里写出字段名。

### R1 新的 Milo sample-level API 在发版前定型（尚未发布，现在改名不用付代价；约 1 天）

**R1.1 依赖只存在于 legacy 槽位里的字段（C-3）**
- 症状：
  - `SampleEmbeddingStability` 从 milo record 顶层读 `design_df`、`formula`、`contrasts_model`（`sampleEmbeddingStability.R:151-161`）。前两个在 state record 里其实放在 `artifacts` 下，`contrasts_model` 根本没存（`runMilo.R:271-284`）。没有 legacy 槽位时，结果是 `tested = FALSE`、`n_significant = NA`，没有任何警告。
  - `SampleTrajectoryAssociation` 读的是 `trajectory$embedding_id`（`:159`），但实际字段在 `inputs$embedding_id`，所以会静默退回到当前 active 的 embedding。
- 修法：
  - 改成读字段实际所在的位置；
  - 把 `contrasts_model` 存进 record；
  - 给了 contrast 却没法检验时，直接报错；
  - 4 个新函数不再写 legacy 槽位。

**R1.2 对齐方式和来源记录（C-5）**
- 问题：
  - `adjust` 按行的位置对齐，不看行名（`sampleEmbedding.R:124-141`）。行顺序打乱后结果完全不同（|cor(PC1)| = 0.861），而 association 函数是按名字对齐的，同一功能前后不一致；
  - record 里只写了 `source = "milo"`，没有写 milo id；
  - stability 函数没有检查传进来的 milo 对象和 active record 是不是同一个。
- 修法：
  - 按行名对齐；
  - record 里存 `milo_id`；
  - 检查两者一致。

**R1.3 命名约定（C-6）**
- 问题：
  - 两个会写 record 的函数没有 `Run` 前缀；
  - 新函数的第一个参数叫 `object`，而 `RunMilo` 叫 `sce`；
  - `id` 表示输入的 record，`name` 表示输出的 record。
- 定一个约定：**输出用 `name`，输入用 `<type>_id`**（`milo_id`、`embedding_id`、`trajectory_id`）。按这个约定把函数改名为 `RunSampleEmbeddingStability` / `RunSampleTrajectoryAssociation`（加不加前缀在 R1 开工时最后确认），同时改 AI registry 和 skill。
- 这个约定写进 AGENTS.md，作为之后新增函数的规则（见 D1）。

**R1.4 `confirm_design` 承诺的 record id 和实际写入的不一致（AI-N3 的局部修复）**
- 症状：`confirm_design(individual = "donor")` 承诺的 id 是 `design;=`，实际写入的是 `design;subject=donor`，原因是两边的角色词汇不一样。
- 修法：统一角色词汇。

R1 合计约 1 天。验收：每一条都有用真实 `RunMilo` 结果做的测试，并且在去掉 legacy 槽位的对象上也能通过。

### R2 小型正确性修复（约 1.5 天）

| 编号 | 问题 | 修法 | 工作量 |
|---|---|---|---|
| R2.1（C-4） | `RenameIdents` 无视 active identity，改完还把 active 重置回 `colLabels`；`colLabels` 为空时，即使设了 identity 也报“run FindClusters() first” | 改 `Idents()` 实际用的那一列，并保留 active identity；`ActiveIdent` / `DefaultReduction` 改用 state.R 里的内部 getter，不再自己重新实现一遍 | 1–2 h |
| R2.2（C-8，core 3.1 残留） | `get_annotation` / `get_mapping` 对拼错的 id 也会构造出一个 SingleR record；`has_cellrank` / `has_spatial` / `has_perturbation` 没有 `id` 参数；`extract_analysis_element` 遇到拼错的 element 返回 NULL，同名字段按各部分的查找顺序决定取哪个 | 修 id 回退；补上 `id` 参数（只增不删）；element 不存在或有歧义时报错 | 1–2 h |
| R2.3（E-N3） | `RunDoubletFinder` 不能设 seed，也不记录 seed：换 seed 后 score 最多差 0.324，而这个分数会作为证据被引用 | 加 `seed = 1L`，用 `sclet_with_seed` 包起来，并写进 params（`RunGRN`、cell2location 留到发版后） | 1 h |
| R2.4（AI-N6） | `ExecuteAIPlan(validation = NULL, confirmation = <token>)` 的报错说“没有 object”，诊断是错的 | 改成专门的报错：“请传入 `validation=`” | 1 h |
| R2.5（AI-N5） | 隐私层拒绝时不说是哪个字段、哪条规则；`n_donors` 这类计数也被拒 | 报错里写出字段名和规则；`^n_` 开头的计数先归为聚合值；`note` 按单词边界匹配 | 半天 |
| R2.6（F8） | 执行失败的那一轮仍然可能 `verification_passed = TRUE` | 执行状态不是 completed 时设置 `continue_blocked`（`ai-functions.R:723-730`） | 1–2 h |
| R2.7（core 3.3） | `RunCCI(keep_object = )` 对 CellPhoneDB / NicheNet 静默不起作用 | 要么传下去，要么用了不支持的方法时报错 | 30 min |
| R2.8（api #1） | `RunStandardPipeline` 只在文档里写了 deprecated | 加上运行时的 `.Deprecated()` 提示 | 15 min |

### R3 防止复发的守卫（约 1 天；原 A1 并入这里）

- **R3.1**（原 A1，AI-F1）：
  - benchmark 覆盖表补 3 行，更新表头的数字；
  - 让 `registry_snapshot_check.R` 能独立运行（自己 source `R/harness.R`）；
  - 正向、反向各测一次。
- **R3.2**（AI-N8）：两个测试里写死的 `54L` 换成反向完整性检查：每个 planner 能看到的 action，必须出现在 goal map 或某个 skill 里。现在 goal map 只覆盖了 18/54，有 18 个 action 不出现在任何 skill 里。这一条要先补齐 skill，再加检查。
- **R3.3**（E-N5）：3 个对源码文本做断言的测试改成测行为。8 个 recorder 改成循环断言 `evidence_id_conflict`；`test-env-path-version-free.R:91` 和 `test-ai-simple-entry.R:31` 也一起改。
- **R3.4**（AI-F3 的缺口）：`sclet_ai_registry_fingerprint` 把 `prerequisites`、`output_schema`、`allowed_state_types` 也算进去；不再接受“没有 fingerprint”的旧形式 validation。
- **R3.5**：F4（object fingerprint 是 31 位加法校验和，打乱细胞顺序或 counts 后 fingerprint 不变）和 F8 写进 `backlog-ai-layer.md`。F4 的处理方案在发版后再定（见第 6 节）。

### R 阶段的整体验收

- `devtools::test()` 全绿，然后跑一次 `make check`（0 error / 0 warning）；
- `ai/` 和 `core/` 两个目录下的 probe 全部重跑，原来的“静默错误”现在都变成正确结果或明确的报错；
- **重新测一次** `devtools::test()` 的耗时，更新 AGENTS.md 里“~8 min / 87 files”的说法（现在已经 117 个文件）。

## 3. 阶段 A：收尾（在 R 之后，约 1–2 天，零模型调用）

### A1 NEWS 改写成面向用户的 1.2.0 版本（扩大范围，吸收 E-N4）
- 把 1.1.0.001 一节改写为 **1.2.0：New / Changed / Deprecated / Fixed** 四类短条目，包括：
  - sample-level 链路（按 R1 之后的新名字写）；
  - 对外数据统一出口；
  - fingerprint 修复；
  - R 阶段的全部行为变化，**尤其是 R0.3 的默认值变化和 R1.3 的改名**。
- 原来叙事性的长文移到 `.dev/`。
- 环境修复步骤写进一个 Rd 或书里的页面，R0.1 的报错信息指向那里，不再指向 NEWS。
- 验收：每条都对应一个 commit 或一个测试。

### A2 书里加一节 sample-level（原 A3）
- 依赖 R1 完成（用新的名字和参数）。
- 放在 Milo 那一章，用真实的多样本数据，chunk 默认执行。注意 heading id 不能撞。
- 在 `bookdown/` 下用 `SCLET_BOOKDOWN_EVAL=true R_BOOKDOWN_RENDER=1` 渲染到 `_book_full/`。
- 另外，检查书里其他章节有没有用到 R0.3 / R2.1 改了行为的地方。

### A3 外层检查（原 A4）
- `make rd`，确认输出里没有 `Deleting '<name>.Rd'`；
- `make check`，0 error / 0 warning，NOTE 不比 `51f21df` 多（R0.1 应该能去掉 `unlockBinding` 那条 NOTE）。

## 4. 阶段 B：验证（约 1–2 周）

### B-1 离线执行全覆盖（零调用；必须在 R0.2 之后）
- 在 `offline_execution_sweep.R`（`eedda69`）的基础上，覆盖所有标 `none` / `none (driver-only)` 的行，以及 3 个 sample-level action。**判定看执行后的对象。**
- 已经离线跑过的 7 个也要**在 R0.2 之后重跑**：执行时开始复查 prerequisite 以后，它们的结果可能变。
- 不尝试的仍然在脚本头写明原因：scenic、in_silico_perturbation、phenotype_association、regvelo、两个 reference-mapping action。
- 顺带关掉 B31（4 个 `summarize_*` / `compare_*`；`compare` 必须基于 ≥2 条真实记录）。
- **新增一项**：在全新的 `SCLET_ENV_ROOT` 下，至少把一个 Python 后端的 action 端到端跑通，验证 R0.1 在真实使用中有效。
- 验收：
  - 覆盖表里除了明确说明不尝试的，不再有 `none`；
  - 每行备注写明脚本名和结果文件名；
  - 证据值里出现 NA 时，先怀疑读错了字段路径（R0.6 之后应该直接报错）。

### B-2 计费抽样跑分（B26 的缩小版）
- 只测离线跑不出来的部分：模型选 action、写参数、多轮之间衔接。
- 预检按 AGENTS.md 的三条来；`ExecuteAIPlan()` 必须显式传 `validation =`（R2.4 之后传错会直接报错）。
- 结果在覆盖表里记为 `run (billed)`，和 `run (offline driver)` 分开。零 action 的 completed 一律标为可疑。

### B-3 决定 B18（D3：阶段递进）
二选一：
1. 实现“两轮 diff”判据（上一轮由 `ai_execution` 和 `ai_report` **两条**记录组成）；
2. 明确声明 D3 只是技能层的要求。

不允许既不实现也不声明。

### B-4 B19：至少一份人工参照计划
- pbmc3k，目标为 `"cluster the cells and find markers"`。人工写一份参照计划，和 agent 的计划按 D1–D4 逐条并列对比，结论写进一份 notes 文档。

### B-5 B20/B21：动作有了，理由没跟上
- 先改技能，要求 `run_decontx` 这类动作在 rationale 里交代原因；然后按 M13-c 的设置复测。

### 不在本阶段做
- B16（在全量细胞上跑 scVI）。

## 5. 阶段 C：发布与方向

### C1 发 1.2.0
- 步骤：`DESCRIPTION` 改成 1.2.0 → `make check` → CI 四个平台全绿 → 打 `v1.2.0` tag → 渲染书并推到 gh-pages。
- 改版本号不会触发 Python 环境重建（路径只跟环境 spec 有关）。R0.1 如果改了 pins，环境才会重建；那种情况必须先过 `sclet_env_check()`。

### C2 下一条主线（需要维护者决定）

| 选项 | 内容 | 前提 |
|---|---|---|
| 冻结功能，对外发表（**推荐**） | Bioconductor 投稿或写方法学论文，用阶段 B 的跑分做证据 | B 阶段验收 |
| 外部 agent 驱动 | 加强 sclet-driver 和 Rho 插件路径，补齐导出函数的示例 | 无 |
| 继续扩领域 | 更多空间、多模态 action | 必须先完成 6.1（`produces()`），否则每加一个 action 要改 10–21 处 |

## 6. 发版之后的重构（已记录，不在 1.2.0 做）

| 编号 | 内容 | 为什么不放进 1.2.0 | 工作量 |
|---|---|---|---|
| 6.1（AI-N3） | 给 `AIAction` 加 `produces(params)` 字段，把 `ai-planning.R` 里写死的 31 个 action 名的 switch 和散在 6 处的产出描述都收进 descriptor；用户自己构造的 `AIAction` 也能参与链式执行 | 改动面大，R0.2 和 R1.4 已经修好了眼下的症状 | 2–3 天 |
| 6.2（AI-N7） | 拆分巨型函数：`ValidateAIPlan` 559 行、`ExecuteAIPlan` 315 行、`RunAIAnalysis` 310 行；把 domain 的 recorder 从 `ai-execution.R` 移出去 | 纯结构调整，等 6.1 定了再拆 | 2 天 |
| 6.3（C-7） | 导出 `ListRecords()` / `ActiveRecord()` / `ActiveRecord<-` / `GetRecord(type, id, element)`，以后新增分析类型不必再写 45 行的 get/has 对 | 只增不删，不急 | 1 天 |
| 6.4（core 2.2–2.8） | 全包参数命名统一（`object`/`sce`、`name`/`id`、5 种 assay 写法、6 种 group 写法、`RunVelocity` 的重复参数），走一个 deprecation 周期 | 破坏性变更，范围约 50 个函数，需要别名和一个过渡版本 | 3–5 天 |
| 6.5（C-3 的全面版） | 对已经有 state record 的类型，退役 `sclet_legacy_analysis` 的合并逻辑 | 1–2 天，牵涉所有 getter | 1–2 天 |
| 6.6（F4） | object fingerprint 改为基于数据的 hash（或者明确记录它只描述状态） | 先定语义，再改 | 半天–1 天 |
| 6.7（F5/F6） | 隐私扫描器要能看到 object，才能识别由聚类派生出来的标注列 | 需要设计 | 1 天 |
| 6.8（E-N5/N6） | 删除 ≥108 处永远不会触发的 skip guard；CI 加 skip 计数报告；给 `RunMilo`、`refit_milo`、`FindMarkers_pseudobulk`、`RunPhenotypeAssociation`、`RunSlingshot` 补测试 | 不影响发版 | 1.5 天 |
| 6.9（E-N7/N8） | fanyi 和 tinytable 移到 Suggests；内部 `sclet_ai_*` Rd 的去留（`@noRd` 或改 AGENTS.md 的规定） | 收益小 | 1 h |
| 6.10 | 拆成 core 包和 AI 包：**以后再说**。core → AI 只有 3 处引用，但 AI → core 用到了 27 个未导出的内部函数。等 6.3 让 AI 层只依赖导出的 accessor 之后，拆分就是机械工作 | 现在拆等于把还在变的内部 API 固定下来 | — |

## 7. 已决定事项（2026-11-27，维护者：按建议）

- **D1 命名约定**：输出 record 用 `name`，输入 record 用 `<type>_id`（`milo_id`、`embedding_id`、`trajectory_id`）；
  会写 record 的函数一律加 `Run` 前缀；sample-level 新函数的第一个参数用 `sce`（与 `RunMilo` 和 28 个 `Run*` 一致）。
  sample-level 的全部导出（`RunSampleEmbedding` 等）都在 `v1.1.0` 之后才出现，直接改名，不留别名。
  `SampleEmbeddingStability` → `RunSampleEmbeddingStability`，`SampleTrajectoryAssociation` → `RunSampleTrajectoryAssociation`。
  之后 6.4 的全包统一也按这个约定。
- **D2 R0.3**：只改计算类函数的默认值（永不默认取 UMAP/tSNE/DM），不拆槽位；拆槽位放 6.x。
- **D3 gpu env**：`sclet_gpu_env` 里的 `cell2location=0.1.5` 去掉。代码里只有 `sclet_cell2location_env` 在跑 cell2location（`R/spatial.R:282`），
  gpu env 里那条从未被用到，而且 import 不了。去掉会改变 gpu env 的 spec hash（路径变化，需要重建一次）；NEWS 里写明。
- **D4 主线**：冻结功能，对外发表。

## 8. 进度跟踪

阶段 R 的代码、测试和生成文档在同一个 commit 里落地（各项互相依赖：例如证据值必须有限的规则逼着 sample-level
的 recorder 声明 `optional`，所以拆开提交的中间状态都过不了测试）。commit 号见该行。

| 编号 | 状态 | commit / 结果文件 |
|---|---|---|
| R0.1 Python 环境懒构建 + import 验收 | **完成** | aadee04；`test-env-lazy-build.R`、`test-env-check.R`；空根目录首次使用、并发、kill -9 三个真实运行见下 |
| R0.2 执行时复查 prerequisite / design gate | **完成** | aadee04；`test-ai-execution-gates.R`；probe6、probe8 均已变成拒绝 |
| R0.3 计算空间默认值（D2） | **完成** | aadee04；`test-compute-reduction.R` |
| R0.4 get_malignancy | **完成** | aadee04；`test-malignancy.R`、`test-malignancy-cnv.R` 用真实运行 |
| R0.5 sclet_copilot | **完成** | aadee04；`test-ai-copilot-forward.R` |
| R0.6 NA 证据 | **完成** | aadee04；`test-ai-evidence-finite.R` |
| R1 Milo sample-level 定型（D1） | **完成** | aadee04；`test-sample-level-records.R`（真实 RunMilo） |
| R2.1–R2.8 | **完成** | aadee04；`test-run-defaults.R`、`test-accessor-elements.R` 等 |
| R3.1 覆盖表 + 检查脚本 | **完成** | `sclet-benchmark-ai` 12bbbe8（正反方向各测一次） |
| R3.2 goal map / skill 反向完整性检查 | **完成** | 7c64f9b；`test-ai-skills.R` 的 guard；两处 `54L` 已换掉；18 个 action 写进了技能 |
| R3.3 源码文本断言改成测行为 | **大部分完成** | 7c64f9b：recorder 的 8 条 + `test-ai-simple-entry.R`；**残余**：`test-ai-planned-state-records.R:23` 还在 deparse handler（要改成行为测试就得跑每个 handler，含 Python 的，留待 6.x） |
| R3.4 registry fingerprint | **完成** | aadee04 |
| R3.5 backlog 登记 F4/F5/F6/F8 | **完成** | aadee04 |
| 全量 `devtools::test()` | 128 文件 / 1169 块：只有 decontX 的 6 个失败，已修并复测通过 | `/tmp/full-test.log` |
| **新增 B39** 三个验证通过却跑不动的门 | **完成** | d39dcd4（`test-ai-gate-gaps.R`）；离线跑分发现 |
| **新增 B40** decontX 门控 | **完成** | aadee04 + 本节 §9.1 |
| A1 NEWS 1.2.0 | **完成** | 7c64f9b；`.dev/news-1.2.0-verify.R` 125 项检查全过 |
| A2 书（sample-level 一节） | **完成**：整本渲染（`_book_full/`，33 页）无报错块，新一节及四个子节锚点都在 | bookdown 286c179 |
| A3 make check | **完成**：最终发版候选 `777e53e`（含在线验证后的三个修复）0 errors / 0 warnings / 0 notes，30 分 7 秒；`news-1.2.0-verify.R` 125/125 | `/tmp/make-check4.log` |
| B-1 离线全覆盖（含 B31） | **完成**（含一个真实环境从空目录建成：celloracle）：25/54 个 action 为 `run (offline driver)`，全部在干净树 `d1f55cf` 上 ok；不尝试的 7 项和原因在脚本头 | benchmark 5470178、9bd6318 |
| B-2 计费抽样 | **完成（缩小版）**：`scletAI()` 端到端 18 次（4 组树状态）、B-4 的 9 份计划、B-5 的 18 次规划。发现并修了：默认目录跑不通文档示例（B45）、非法模型响应抛出异常。多轮衔接的抽样**未做** | `results/scletai_smoke.jsonl`；包 `f273059`、`4c360a1`；backlog B45 |
| B-3 B18 决定 | **完成：只作为技能层要求，不进统计**（可逆） | d1f55cf（backlog） |
| B-4 B19 参照计划 | **完成**（在线 9 份计划 + 离线执行；n 小，见报告的局限）。发现并修了两个“验证通过却在错误数据上跑完”的形状 | `notes/b4-agent-vs-reference.md`；包 `0b5c944`；基准仓库 `results/b4_plans/` |
| B-5 B20/B21 | **完成**（在线 18 次规划）：B21 成立（第二批 6/6 有理由，0 次沉默）；采纳率两批 5/6 与 2/6，不作验收数；修了仪器的 400 字符截断 | 基准 `4302ee0`；包 `de2d0b6`（backlog） |
| C1 1.2.0 | **完成（2026-11-27，维护者的条件“在线结果进来之后再打 tag 并推送一次”已满足）**：tag `v1.2.0` = `78f18c4`，与通过 `make check`（0/0/0）的 `777e53e` 相比包文件零差异；已推送 `devel`、`v1.2.0`、基准仓库 `master`（`859f245`）、书源码 `docs`（`87d89a2`）、站点 `gh-pages`（`1be34be`）。远端 ref 逐一核对与本地一致 | tag `v1.2.0` |
| C2 方向 | D4 已定：冻结功能、对外发表 | |

## 9. 实施中的发现与偏离（2026-11-27）

### 9.1 decontX：门控查的包和实际调用的包不是同一个（新发现，已修）
全量测试跑出 6 个失败，全在 `test-ai-decontx.R` / `test-ai-stop-conditions.R`，在 `51f21df` 的干净 worktree 上
一模一样（不是这次改动引起的）。原因：2026-11-26 开发机上的 celda 升到 1.30.0，其 `celda::decontX()` 变成
转发到独立的 `decontX` 包的空壳，而 `run_decontx` 的门控只查了 `celda`，所以报“可以运行”，到真正调用才失败。
10 月的离线跑分当时是成功的，说明旧结果在升级之后已经不能直接信。
- 修法：`sclet_decontx_available()`（`decontX` 包在，或 celda < 1.30）；4 处原来只查 `celda` 的地方都改用它；
  `decontX` 加进 Suggests；两个测试文件的 skip 守卫也改用它。
- 装了 `decontX` 之后：`test-ai-decontx.R` 8/8、`test-ai-stop-conditions.R` 9/9、`test-ai-data-support.R` 13/13。
- B-1 要重跑 `run_decontx`（和其他 6 个已离线跑过的 action）。

### 9.2 与计划不同的地方
- **门控失败的呈现方式**（R0.2）：执行时的 prerequisite 复查失败，记为一个 `status = "failed"` 的步骤
  （`error_class = "sclet_ai_prerequisite_not_met"`，带 `gate` 名），不是抛错。抛错会丢掉前面已执行步骤的账本记录。
- **`continue_blocked`**（R2.6）仍是原因字符串（非 NULL 即阻塞），没有改成 `TRUE`：`print` 方法和 sclet-driver skill 都按字符串读。
  布尔值放在 `report$execution_ok`。
- **R0.3**：显示用 embedding（UMAP/tSNE/DM）的 record 会沿着 `inputs$reduction` 找回它的来源空间，
  所以 PCA → Harmony → UMAP 之后默认取的是 HARMONY，不是 PCA。`RunDiffusionMap` 现在会写 `reduction` record（id `dm`）。
  速度、cellrank 的画图默认值改成优先显示 embedding，否则新的 PCA 默认会把图画在 PC1/PC2 上。
- **R1.3**：`run_sample_*` 三个 action 名没有改，只改了 R 函数名和参数名。
- **Milo 一致性检查**：`RunSampleEmbeddingStability` 会拒绝不属于所选 Milo record 的 `milo` 对象
  （`sclet_sample_milo_mismatch`）；没有 Milo record 的对象跳过检查。

### 9.3 这一轮没做、需要接着做的
1. **R3.2**：`goal map` 只覆盖 18/54 个 action，18 个 action 不在任何 skill 里；反向完整性检查要先补齐再加。
2. **R3.3 残余**：8 个 recorder 的源码文本断言和 `test-ai-simple-entry.R:31`。
3. **环境 pin 的验证（B41，已部分关闭）**：对八个环境的 spec 用 `uv pip install --dry-run` 逐个解析，发现
   `sclet_regvelo_env`（`pytorch` 是 PyPI 占位项目）和 `sclet_celloracle_env`（`celloracle` 要求 `pandas<=1.5.3`）
   两个 spec 根本无法解析，都已修。celloracle 在空的 `SCLET_ENV_ROOT` 下**真实建成**（8 分钟，import 验收通过，
   `sclet_basilisk_run` 里 `import celloracle` = 0.20.0），过程中又暴露三层故障（pip 一次装完所以无法排序、
   velocyto 缺 `-lmvec`、pip 的 wheel 缓存不认编译参数），都记在 `.dev/python-notes.md`。
   **regvelo / scenic / cellphonedb 只证明了“能解析”，没有真实构建。**
4. **`sclet_gpu_available()` / `sclet_gpu_status()`** 仍用 `dir.exists()`；gpu env 的路径因 D3 变了，重建之前它们会报“没有 GPU 环境”。
5. **NEWS 要写的条目**：`sclet_env_check()`、懒构建/标记/锁、shim 删除（`unlockBinding` NOTE 消失）、gpu env 重建一次
   （旧目录 `sclet_gpu_env-9786b9df1405` 可手动删除）、计算空间默认值变化、sample-level 改名、`RunDoubletFinder(seed = 1L)`、
   `sclet_copilot()` 弃用、证据值必须有限（`optional =`）、`n_*` 计数可通过隐私层、`element =` 严格化、
   `RunStandardPipeline` 的运行时提示、`verification_passed` 被执行失败否决、registry fingerprint 变化使旧 validation 失效。

## 10. 书只在本地构建和发布（2026-11-27，维护者决定）

CI 渲染太久，而且 CI 上没有 Python 环境和缓存数据，只能构建一本缩水的书；只有本地能跑完整的。因此：
- 删除 `.github/workflows/bookdown.yaml`。它只能手动触发，但部署用 `force_orphan: true`，一次误触发就会用缩水的书替换 gh-pages 的全部历史。
  需要时可以从 git 历史恢复。`update-data-*.yaml`（刷新 `ci-update-data` 分支上的缓存数据）没有动：本地的 `make data` 已经取代了它们，
  是否也删掉由你决定。
- `bookdown/Makefile` 新增 `data`（重建缓存对象）和 `publish`（把 `_book_full/` 复制进 `docs/` 并在那里提交，**不推送**）。
  `bookdown/publish-book.R` 在渲染早于任一 `.Rmd`、渲染里有 `## Error`、`docs/` 不在 `gh-pages` 分支时都会拒绝，
  并整体替换已发布的树，所以改名的章节不会留下孤儿页面。五种情形（成功、重复、渲染过期、有错误块、分支不对）在一次性沙盒里测过。
- 修了一个真实的书的缺陷：三章里有 `# An explicit id: ...`（写给维护者的注释，却在代码块之外），pandoc 把它们变成了带编号的一级章节，
  已发布的网站上就有标题为 "An explicit id: the auto-generated visualization collides with the" 的页面。改成 HTML 注释。
- `data-raw/build-bookdown-data.R` 的脚本清单里有一个不存在的 `pbmc-3k-sce.R`，第一个脚本就会失败；已去掉，并让它在缺文件时给出明确报错。
- 书里十几处把“CI / GitHub Actions”写成渲染环境的句子（读者可见的 7 处、注释 6 处）都改成了实际情况。

**首次完整的本地发布流程（同日实测）**
- `make gitbook` 7 分 24 秒（缓存已热；之前估的 25 分钟是冷缓存），29 页，没有 `## Error`，没有 "Duplicate identifier"。
- `make publish` 把它提交成 gh-pages 检出里的 `3f49803`（`docs/` 比 `origin/gh-pages` 领先 1 个提交，**没有推送**）。
  发布树里已经没有那三个垃圾页面；`render_book` 不会清理旧输出，所以渲染前先删了 `_book_full/`
  （`publish-book.R` 不依赖这一点，因为它整体替换已发布的树）。
- 顺手修了 `record-render.R`：它把**书的**最新提交写成 "sclet commit"，并把库路径写成 `/home/wang`。
  现在分别写包仓库的提交（和工作区是否有未提交修改）与书的提交。
- 渲染前重新安装了包：之前装的那份比源码旧（缺环境 pin 修复），书应该跑将要发布的那份。
- **仍待你决定**：`git -C bookdown/docs push origin gh-pages`；以及 `update-data-*.yaml` 是否也删除。
- `data-ingress-interoperability.Rmd` 里的 `# Recommended usage` 和 `# Developer design notes` 是书里的独立章节
  （同一个文件里三个一级标题）。我没有动，因为不确定是不是有意的。

## 11. 在线验证的结果（2026-11-27，缩小版）

用户选了“最小集”。共约 50 次短 `deepseek-chat` 调用（B-5 18 次规划，B-4 9 份计划，`scletAI` 端到端 18 次，外加几次诊断重跑）。
**在线验证比离线跑分多找到的东西，全部是离线跑不出来的**：
- 一个标志性示例（README 的 `scletAI("cluster the cells and find markers")`）在默认目录下根本跑不通（B45）；
- 模型会把 `dims` 写成范围的两个端点（图建在 PC 1 和 PC 30 上），并把停止条件写成成功判据的极性（B-4）；
- 一个模型响应的 schema 错误会直接抛出 `scletAI()`（B45）。
四个修复各有一条用真实运行钉住的测试，其中三条做了负对照（关掉修复后测试失败）。
**没有做的**：`scletAI()` 多轮衔接的抽样；`scletai_smoke.R` 把验证错误写进记录；B43/B44（见 backlog，决定不做）。

## 12. 发布与收尾（2026-11-27）

- 推送前核对：四个仓库对远端都是 `behind 0`，没有分叉。
- 推送时发现并补上两处遗漏（都是“我推上去的东西引用了远端没有的文件”）：
  `results/scletai_smoke.jsonl` 的 14 条记录当时只在本地（覆盖表已指向它）；`m13c_data_support_adoption.R` 要 `source`
  的 `R/fixtures_covid_pbmc.R` 和 `R/extract-covid-sample.py` 从未提交过，克隆下来跑不了 B20/B21。只提交了这三个，
  别的未跟踪文件（`classify-reliability*.R`、`results/m12a-batch-5947e4b.jsonl`）和三个已修改但不是我改的 `realdata_kang_*`
  文件都没动。
- **没有做、需要如实说明的**：
  - `regvelo` / `scenic` / `cellphonedb` 三个环境只证明了“能解析”，没有真实构建（backlog B41）；
  - `scletAI()` 多轮衔接的在线抽样没做；
  - B43（结果型成功判据）、B44（停止条件极性，修后仍 1/6）决定不做；
  - `update-data-*.yaml` 四个工作流没有删；
  - `test-ai-planned-state-records.R` 仍靠读函数源码断言；
  - `data-ingress-interoperability.Rmd` 里三个一级标题是否有意，没有动。
- 这个文件的这次修改在 tag 之后，所以 `devel` 比 `v1.2.0` 多这一个文档提交；tag 指向的树没有变。

## 13. 2026-11-28：1.2.2（前 5 项遗留）

1. **七个从未执行的 action 全部真实执行**（1.2.2 发布前）：
   `map_reference_knn`（pbmc3k→pbmc4k 真实双数据集，粗粒度一致率 0.96）、`map_reference_symphony`（0.97，并修好了全 NA 置信度）、
   `summarize_fate_drivers`（真实缓存 CellRank 记录 + 当日新鲜真实运行）、`run_scenic`（真实 pbmc3k 子集，26 regulon，192 s）、
   `run_regvelo`（真实胰腺子集 + CellOracle base GRN 先验，1 epoch 预算，如实标注为管线验证）、
   `run_in_silico_perturbation`（真实胰腺 3,696 细胞，Pdx1 敲除，四处包缺陷修完后跑通）、
   `run_phenotype_association`（**尝试后仍被上游阻塞**：scPAS 0.2.0 与 SeuratObject 5 不兼容；新状态值
   `blocked (upstream, attempted)`）。另有 `run_cci` 的 CellPhoneDB 支路首次真实执行（136 互作）。
   首次执行共暴露 **8 个包缺陷**，全部修复并有真实运行钉住的测试。
2. **四个环境真实建成**并 `sclet_env_check()` 验收（见 backlog）。
3. **多轮在线抽样完成**：6 链 × 3 轮，见 backlog 与本轮报告。
4. **问答入口整合完成**：`?sclet-ai-entry-points`、`@family`、`AuditAnalysisChain()` 弃用、`AIInvestigate()` 按问题选诊断。
5. **F4/F5/F6 修复完成**（数据指纹、派生标注 withheld、隐私层看对象）。
6. 发布门槛 `make release-check` 在这台断网机器上会遇到两类环境性告警（CRAN 索引不可达、时钟无法校验）；
   门槛现在显式列出并忽略它们，其余任何 warning/note 仍然失败。

