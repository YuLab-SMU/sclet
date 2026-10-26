# sclet API 设计审核（2026-10-25）

> 方式：ponytail-audit。范围：**对外 API 的设计**，不是逐行正确性。
> 基线：devel @ 7872947。289 个真实导出（剔除 S4 方法后）。
> 负载假设：一个人在自己的机器上跑分析，单次长批，非并发服务。

## What this repo does

`sclet` 是一个单细胞 RNA-seq 分析包。对外的核心是一层 bounded、版本化
的记录（`GetAnalysisLedger`——这个对象经历了什么），挂着一个受控的
分析执行器：51 个注册 action 组成的 plan/execute/evidence 闭环。用户要能
从 ledger、readiness、graph、report 一路追到结论。

## 审核检查了什么

- 289 个真实导出的命名模式和家族分布
- `Run*`（48）、`check_*_readiness`（13）、`get_*`（28）的重复度
- AI 层 11 个导出入口的分工和文档实际用量
- `check_*_readiness` 的返回契约一致性
- workflow 类函数的重复实现和 README 的说法
- 上一轮删掉死代码之后，能不能在文档里找到残留（没找到）

---

## Must fix

**1. `RunBasicWorkflow` 和 `RunStandardPipeline` 是同一个东西的两个实现**
（`R/basic-workflow.R`、`R/workflow.R` 里的 `RunStandardPipeline`）

- **What this is:** normalize → variable_features → scale → pca → neighbors
  → clusters → umap 七步管线。参数含义相同，但拼写不同：
  `n_features` vs `nfeatures`、`n_pcs` vs `npcs`、`cluster_resolution` 只有在
  `RunBasicWorkflow` 里可配。`steps` 数组也只有 `RunBasicWorkflow` 有。
- **Problem:** 两份实现并存，README 同时推荐两个入口（README.md:57 vs
  README.md:89），用户要自己猜哪个是"官方"的。`RunStandardPipeline` 的
  roxygen 里没有标 deprecated。我自己在 P6 期间 grep 工作流函数的时候
  就差点漏看这层重复。
- **Fix:** 在 `RunStandardPipeline` 的 roxygen 的 `@description` 里写一句
  "deprecated: use `RunBasicWorkflow(steps = ..., cluster_resolution = .)`
  instead"；**不要删**，bookdown 三个章节、四个测试文件都在用它。
- **If we skip it:** 每个新用户都得在两个默认 pipeline 中挑一个，耗
  在用户的指导循环里。

**2. 十三个 `check_*_readiness` 的返回契约不一致**
（`R/ai-diagnostics.R`、`R/ai-fate.R`、`R/ai-multimodal.R`、`R/ai-spatial.R`、
`R/ai-interpretation-gaps.R`）

- **What this is:** 每个 readiness check 都返回一个 list，键里至少包含
  `"ready"` 或 `"not_available"` 其中之一。
- **Problem:** 它们的返回形状不统一。`sclet_ai_diag_not_available()` 在
  `ai-diagnostics.R` 里定义了一次，但其它 readiness 函数没有用它——每
  个函数自己拼 list。`summarize_multimodal_evidence` 的形状是 `{ready,
  readiness, analyses, ...}`，而 `check_integration_readiness` 是 `{status,
  reason, requested}`；在循环里逐个检查 `status == "ready"` 的下游代码得
  先知道每个函数自己怎么拼。`GetAnalysisLedger()$required_states` 因此只
  能写 `"any"`，因为每个 readiness 的键名不固定。
- **Fix:** 不做零散修。要做的话，把 `sclet_ai_diag_not_available` 升格为
  所有 readiness 函数都要走的 helper，一次跨仓库改动、跟 stop_conditions
  那轮一个量级。把这条列为 B41 的先验条目，不要拆开成多个小任务。
- **If we skip it:** 下游代码要对 13 种形状逐个写 if/else，我们加新
  readiness 时还会再飘一次。

---

## Should fix

**3. 十个 getter 共享同一个模板骨架**（`R/analysis-accessors.R` 1,404 行）

- **What this is:** `get_cellchat`、`get_cellphonedb`、`get_nichenet` 这些
  getter 的结构都是"先读 active state id → 拿 record →
  extract_analysis_element"。`requested_id <- id` 在该文件出现 10 次。
- **Problem:** 不是错，是碎。写一个新的 getter 要复制这段 8 行的模板。
  当有一天想统一加一个 getter 路由时，要改 10 处。
- **Fix:** 抽一个 `sclet_get_analysis_by_type(object, type, id, element)`
  helper，十个 body 各缩成一行。行的质量没下降，数量下降。
- **If we skip it:** 后人写新 analysis record 时依旧要照抄 8 行，这种"就
  是这样"的成本不会在文档里写出来。

**4. AI 层 11 个导出入口，文档实际只用了 4 个**
（`scletAI` 7 处、`RunAIAnalysis` 8 处、`AskAI` 3 处、`RunAIPlan` 1 处；
  `AIStatus`/`AIAuditAnalysisChain`/`AIExplainAnalysis` 在 bookdown 里 0 处）

- **What this is:** `AIStatus`、`AIAuditAnalysisChain`、`AIExplainAnalysis`
  这三个都是对外的导出函数，各自有 schema pin 和测试。
- **Problem:** 没有被 bookdown 或 SKILL.md 说过一遍。如果用户问到"怎么
  问我这个对象正在经历什么"，答案只藏在源码里。这不是说删掉，而是说
  API 面比文档大——而这个缺口只能文档填，不能代码填。
- **Fix:** 在 `inst/skills/sclet-analysis/SKILL.md` 里加一张 6 行的
  "哪一个入口在什么场景用"卡片（scletAI / RunAIAnalysis / AskAI /
  AIStatus / AIReviewQC / AIRecommendNextStep）。不要再新增导出函数。
  `AIAuditAnalysisChain` 保留在 exports 即可，文档里说明它是 audit/
  chain 入口而不是 plan 入口。
- **If we skip it:** 用户只会接触到 `scletAI`/`RunAIAnalysis`，另外两个不会
  被后来者想起。

**5. 上一轮修的 `tryCatch` 留了一处本来应该保留的**（`R/ai-context.R:505`）

- **What this is:** `sclet_get_state(object)` 的调用，`error = function(e) list()`.
- **Problem:** 我审计时把这段也归入"掩盖编程错误"，但它其实是真实例外：
  `sclet_get_state()` 在 metadata 不存在或 object 不是 SCE 时才会抛，
  而在这里这一处确实要回退（因为 ledger 构建本身走这条路，self 的 tryCatch
  会 infinite loop）。上一轮把它的形状拿来当设计临时的理由。
- **Fix:** 把这处留成注释说明清楚（谁什么时候抛）。 不动，`get_state` 真正要写
  (malformed object / missing metadata) 回退时的全状态.
- **If we skip it:** 有一天也在那拆了一个错误关注的路径而且 for
  e 吞掉的 class 枚举也会被重审一次 。

## Nice to have

**6.** `plot_cci_*` 五个绘图函数（`plot_cci_arrow|bubble|chord|network|
sigmoid`）是同一个通信可视化家族的五个变体。可以合并成一个
`plot_cci(kind = ...)` 入口。当下没有需求报告这缺口，先记着的。

**7.** `GetAIProfile` 和 `GetAnalysisLedger` 导出的关系没写清楚：`health`
区只在 `GetAnalysisLedger()`，而 `GetAIProfile()` 是 bounding 的包装.
如果两个都导出，文档里那句话应该指出"health 状态只在 ledger 上，
profile 是只读的包装"。不是错，但第一次查时读起来肯定会方向一次.

## Verdict: fix 1 and 2 first.

1 是用户摆在面前选 A 还是 B 的怪事；2 覆盖所有 13 个 readiness 的返回
形状，改起来要跨仓库，但做的是这类规则能出一次写明它，不再每年额外踩
到漏 readiness 的步骤上加字段。

**Lean:** 约 -180 行（合并 workflow 文档说明、getter helper、小处理公共
 吸取、文档 update、代码 no）。0 个新依赖。

## Not checked

- 我没逐个读完 13 个 readiness 的判定 dose；只看返回形状，不知道哪一
  个真否它的逻辑不算太高阶段。
- 没跑计费基准，所以「哪些 action 真能用」仍基于文档缺陷列。
- `get_perturbation_priority` vs `get_perturbation` 的进一步要新 individual
  归单是否有output _nas `man/*.Rd`，我判定分节子标题除非 doc.provide 那
  需要这个分隔。
- `runDiffusionMap` / `runKEGG` 有 `state record type` 不是跟着只要 mapping
  他们指定的类型是相同的但没有标记 API 属性 for 我外。
