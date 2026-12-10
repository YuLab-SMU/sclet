# 命名债：规范词汇与弃用周期（2026-12-10 起）

来源：AGENTS.md 决策 D1（2026-11-27）、`api-design-audit-2026-10-25.md` §2.2–2.5、
`audit-core.md` §2.2–2.5，以及 2026-12-10 的全量清点（381 个导出对象）。

## 1. 目标词汇（一个概念一个拼法）

| 概念 | 规范拼法 | 现状与取舍 |
|---|---|---|
| 首个参数 | 新写的结果型 `Run*` 用 `sce`；读取器/绘图沿用 `object` | D1 只约束新的写记录函数。`Run*` 里 `sce` 32 : `object` 19，全局 `object` 230 : `sce` 52 —— 两个population，不矛盾。 |
| assay | `assay` | 导出函数里 `assay` 23、`layer` 20、`assay.type` 5、`assay_name` 5、`assay_use` 4。`layer` 仅在确为不同槽位时保留。 |
| 分组列 | `group_by` | `group` 13、`group.by` 10 是别名；点号拼法与 snake_case 必须二选一，选已有导出的 `group_by`。 |
| 记录 | 输出 `name`，输入 `<type>_id` | `RunEnrichment(id)` 是**输入** detest 记录，不是输出；getters 的裸 `id` 是 D1 要还的债，不是保留的理由。 |
| 特征/PC 数 | `n_features` / `n_pcs` | 与受支持的 `RunBasicWorkflow()` 一致。 |

## 2. 机制（已落地）

`R/deprecation.R`：`sclet_resolve_arg_alias()` 在原地桥接——规范参数保留原位置（位置调用不变），
旧拼法作为 `...` 之后（或末尾）的具名专用参数，命中时每次会话每个「函数::旧名」只告警一次，
两个拼法同时出现直接报错。测试用 `sclet_reset_arg_deprecation()` 重置会话状态。
不新增裸别名函数（会与 381 个导出及 Seurat/ggplot2 撞名），不引入 `lifecycle` 依赖。

## 3. 第一批（已落地，2026-12-10）

| 函数 | 桥接 | 状态 |
|---|---|---|
| `RunStandardPipeline()` | `nfeatures`→`n_features`, `npcs`→`n_pcs` | 已落地，测试 `test-argument-aliases.R` |
| `RunDiffusionMap()` | `n_components`→`n_pcs`；记录同时保留旧字段 | 已落地；AI registry 的公开参数仍为 `n_components`，handler 内桥接 |
| `AggregateExpression()` | `assay.type`→`assay` | 已落地 |
| `RunCellChat()` | `assay_name`→`assay`, `group`→`group_by` | 已落地；记录字段保持旧键以兼容读者 |
| `RunSingleR()` | `assay.type`→`assay` | 已落地；命令日志保留旧键 |

不动：`RunVelocity()` 的 `subset.row`（与仲裁逻辑纠缠）、`RunSpatialDeconvolution()` 的
`sce_spatial`（牵涉 SVP 的 `sample_id` 契约）、13 个 `check_*_readiness()`（返回形状问题）、
`get_graph()`/`has_graph()`（已是 `name`）、所有 `sclet_*` 内部函数。

## 3.5 第二批（已落地，2026-12-10 晚）

- `FindVariableFeatures(nfeatures)` → `n_features`、`RunPCA(ncomponents)` →
  `n_pcs`：70 个文件里的调用与 roxygen 示例已批量迁移，AI registry 的
  action schema 保持旧键、handler 内桥接；两条记录字段都保留旧键并新增规范键。
- `get_detest()` / `get_enrichment()` / `get_cellchat()` / `get_milo()` 及对应
  `has_*()`：新增 `detest_id` / `enrichment_id` / `cellchat_id` / `milo_id`
  作为规范选择器，裸 `id` 告警一次；15 个文件的调用已迁移。
- 测试：`test-argument-aliases.R` 覆盖两个高频参数与 typed getter；
  `test-run-defaults.R` 覆盖 `RunBasicWorkflow` 的显式提示。

## 4. 后续批次（建议顺序）

1. **高频计数**：`FindVariableFeatures(nfeatures)`, `RunPCA(ncomponents)`,
   `RunDiffusionMap` 之外的 `n_components`。151 处测试调用要同步改成规范拼法，
   且先更新 roxygen 示例（check 的 0 warning 闸门会读它们）。
2. **CCI 其余**：`RunCellPhoneDB()`, `RunNicheNet()` 的 `assay_name`/`group`，与第一批同构。
3. **getters 的 `id`**：`get_enrichment()`, `get_cellchat()`, `get_milo()` 等。先确认
   `GetDesignAudit(object, id)` 这类**输入**选择器不被误改 —— `id` 的方向与 getters 相反。
4. **首个参数**：只对新增函数强制 `sce`；现有函数的位置调用本身不受影响，具名 `object =`
   的迁移应逐个做，且每个都要跑 codoc/Rd 检查。

## 5. 必须守住的坑

- 旧名作为正式参数时须在 `...` 之后，且用 `missing()` 区分「未给」与「给了默认值」。
- `...` 不能被别名吃掉；每个规范参数都显式转发（第一批里 `RunStandardPipeline()` 内部
  仍用 `FindVariableFeatures(nfeatures=)` / `RunPCA(ncomponents=)`，直到这两个函数也桥接）。
- 记录字段和 AI registry 的 schema 是外部契约，函数参数改名不等于记录改名；保留旧键或双写。
- roxygen 块绑到下一个对象：helper 放上面，`make rd` 后确认没有 `Deleting '*.Rd'`。
- 每个新正式参数都要 `@param`，否则 `make check` 的 codoc 检查失败；
  `devtools::test()` 不跑 codoc，不能替代 check。
