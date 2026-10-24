# 还缺什么：2026-10-24 缺口复核（当日部分收口，见各条「已修」标注）

> 范围：`devel` @ `3e03720`，包 1.1.0。每一条都标了**证据位置**和**我有没有实测**。
> 已关闭的 audit 条目不再列（F1–F12 里 F1/F2/F3/F4/F5/F8 复核查过代码，确已修）。

## 0. 一句话

代码层的硬缺口（安全性、账本、证据链、action 覆盖）基本收口了；**真正没补的是
"外部能否验证它"这一层**——覆盖表停在 10-19 的 32 个 action，registry 已到 **46**
（初稿写 40 也错了：record-only 里程碑 `2c7cdfd` 又加了 6 个）。

## 1. P0：benchmark 层与 registry 脱钩

### G1 覆盖表停在 32，registry 是 46 · `claim` · **2026-10-24 已修**

`sclet-benchmark-ai/docs/action-coverage.md` 曾停在 32（2026-10-19）；registry 实际
46。规则 "A fix without a pinned test is a claim" 在跨仓库处失效——`sclet` 的
`make check` 看不到另一个仓库的表。这已是第三次漂移（17→29、32→46）。

- **已修**：`sclet-benchmark-ai` 新增 `R/actions/registry_snapshot_check.R`，
  直接从活的 registry 核对**表本身**（不是核对一份快照 —— 中途写过一版 CSV
  快照，随即删掉：第二份真相就是第二个会忘记刷新的东西）。表里缺行或多行
  都非零退出，正向 exit 0 / 反向 exit 1 均实测。覆盖表补齐 14 行，新 action
  如实标 `none` / `unit-pinned`。
- 回访触发：sclet registry 变更时——快照与表行必须同一 commit 刷新。

### G2 六个新 action 只在 mock 下测过 · ~~claim~~ · **复核后撤回**

初稿说 gene-set scoring 缺真实测试——错。`test-ai-registry-mainlines.R:288`
已有真实 UCell handler 测试（`skip_if_not_installed("UCell")`，本机已装会真跑；
`RunGeneSetScoring` UCell/AUCell 在 mockSCE 上我也实测直接成功）。我当时只 grep
到 mock 部分。撤回。残余：AUCell/GSVA 变体未测（可接受，同一 handler 收口）。

### G3 46 个 action 的一次真实执行跑分没有 · `product` · **未做（需计费在线调用）**

M12 只测到 `ValidateAIPlan()`；M13-c 之后的 trace graph 与 12 个新 action
一次真实执行都没有。`.dev/spec-ai-execution-benchmark.md` 里"benchmark 必须查
对象、不查报告"的教训对它们还没兑现。覆盖表 14 个新行已如实标 `none`。

## 2. P1：安全/隐私层

### G4 AI 工具循环返回的是原始记录，没过隐私层 · `claim` · **2026-10-24 已修**

audit F7。`sclet_ai_call()` 只清洗初始 context（`R/ai-adapter.R:440` 是全包唯一
调用点），工具 handler 的返回值原样交给模型。**越界探针实测确认了泄漏**：在
clustering 记录的 `summary` 里种 `barcode = "SENTINEL_BARCODE_42"` /
`patient_id = "SENTINEL_PATIENT_9"`，旧 handler 经 `get_ledger(detail="full")`
原样返回（`$analyses$clustering::fixture$summary$barcode`）。

- **已修**：`sclet_ai_tool()`（`R/ai-tools.R`）统一给每个 handler 包
  `sclet_ai_wrap_tool_handler()`——保持原签名（`aisdk::tool()` 从 execute 的
  formals 推断参数 schema，`function(...)` 包装会让空 schema 的工具报
  "z_object requires at least one property"，实测踩到）、结果过
  `sclet_ai_sanitize_context()`；`sclet.ai.enforce_privacy = FALSE` 保留原始
  逃生口。顺带把 `active` / `n_commands` / `last_command`（软件溯源，与已放行的
  `method`/`software` 同类）加进隐私允许清单，否则 `get_status` 被清洗成空壳。
- pin：`test-ai-integration.R` 新增"tool results go through the privacy scanner"
  （哨兵不出现 + 合法数值存活 + 逃生口返回原始）。
- 回访触发：接第二个 provider 或新增工具时——包装在 `sclet_ai_tool()` 层，
  新工具自动被覆盖。

## 3. P2：发布层（未做，需用户决定）

### G5 scletAI() 没有实测 · ~~report~~ · **2026-10-24 已修（在线验收）**

`sclet-benchmark-ai/R/actions/scletai_smoke.R`，pbmc3k + 真实 provider，4 次采样
同一 goal：**2 次端到端 completed**（6/6 steps、success criteria 5/5 met、
报告自检通过，56.9–74.1 s），**2 次 invalid_plan 被入口正确短路**（0 执行，
verification 如实 FALSE）——执行路径与拒绝路径都有物证。验收脚本的两条断言
bug（执行记录在 `led$analyses` 不在 `led$state_records`；`detail="summary"`
会裁掉 `params$steps`，应断言 `summary$n_actions`）已修，历史误报记录按 repo
规矩保留并 re-graded。台账 B25。

### G6 1.1.0 没有 tag · `noise`

`git tag` 为空。CI 已回退到 `3e03720`（`570af6d` 四平台全绿），打 tag 安全，
但 tag 是发布动作，留给用户决定。

## 4. 已确认不需要再做的（防止后人重审一遍）

- audit F2（无对象令牌）、F3（registry fingerprint）、F5（对比列泄漏聚类）、
  F8（失败轮不阻下一轮）：代码里都在（`R/ai-execution.R:1719,1734`、
  `R/ai-context.R:925-948`、`R/ai-functions.R:726`）。
- `RunGeneSetScoring` / `RunPhenotypeAssociation` 的"无测试"：前者本就有真实
  UCell 测试（G2 撤回）；后者是环境事实（scPAS 未安装），测试注释已如实说明。
