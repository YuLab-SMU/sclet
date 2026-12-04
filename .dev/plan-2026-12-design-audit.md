# 设计审计：把"能不能这样比"变成引擎的能力

来源：2026-12-04 的两篇实验（伪重复、批次与条件）。
两篇文章的结论都是"agent 自己发现了"，但**两个 agent 各自漏了对方抓住的那一点**——这说明
靠一次生成的判断力不稳定，而这类判断是**可以枚举、可以计算、可以记录**的。

本文件把这两次的具体问题抽象成一类能力，逐项给 API、记录、检查和测试。

## 1. 两次实验真正暴露的缺口

| 缺口 | 表现 | 现在的兜底 |
|---|---|---|
| **没有默认的重复单位** | `RunDEtest(group=)` 是细胞级；要知道按供体就必须显式传 `covariates` | 技能文档里一句话（agent 可能不读） |
| **没有可识别性判定** | 引擎从不回答"这个对比只在 batch2 内可识别" | 无 |
| **检查是事后、单因素** | 只查了混杂（`contrast_without_confounding`），没有重复单位、没有嵌套、没有组成 | 一条 warn |
| **归一化敏感性不可见** | CPM 在强上调下整体稀释，1,836 个"下调"不能按字面读 | agent 自己做 TMM 对照才看见 |
| **多份结果没有主次** | naive / paired / 敏感性 三张表并存，报告不标哪一张是答案 | 报告列出所有 `detest` 记录 |

关键判断：**这些都不是"特殊情况补丁"**。任何"条件 × 个体"的研究都会撞上它们：伪重复、
混杂、不可识别、组成变化、归一化。补丁式做法（再写一条 `if (column == "batch")`）会在下一个
数据集上失效；能力式做法是先算出一个**设计审计**对象，让所有下游动作引用它。

## 2. 五个能力（按依赖顺序）

### 2.1 `AuditDesign()`：把"这个对比可不可识别"算出来

```r
audit <- AuditDesign(sce, group = "condition", levels = c("stim", "ctrl"))
audit$verdict      # "identifiable" | "identifiable_within" | "not_identifiable"
audit$within       # 在哪个列的水平内可识别（例如 "batch2"），无则 NA
audit$unit         # 推荐的分析单位（列名），例如 "donor"；细胞级则 "cell"
audit$n_units      # 该单位在对比两组里的个数，例如 c(ctrl = 8, stim = 8)
audit$confounders  # data.frame(column, level, share, minority_share)
audit$notes        # 人可读的原因
```

算法（都基于列联表，不依赖数据规模）：

1. **重复单位候选**：列 c 若"每个水平内含多个细胞"且"水平内 group 有变化"，就是重复单位候选；
   取满足条件、水平数最少的那一列（`donor` 优先于 `cell`）。
2. **可识别性**：若存在一列 c 使 group 在 c 的每个水平内**不变**，则对比不能跨 c 的水平解释；
   报告 `identifiable_within = <水平>`，并要求在该水平内做配对。
3. **混杂**：某水平占 ≥2% 细胞且 minority group <2%（第 4 篇已实现的规则），列进 `confounders`。
4. **外部混杂**：若某候选单位（batch）嵌套在另一列（donor）里，标注"batch 效应与供体集合不可分"。

记录：`design_audit` 状态记录，含 `verdict/within/unit/n_units/confounders`，
`fingerprint` 绑定；`RunDEtest()` 之后引用它的 `audit_id`。

**这是能力而不是特例**：它只读 `colData` 的列联表，不关心列叫什么名字。

### 2.2 `RunDEtest()` 消费审计：默认就是对的

```r
# 现在：不给 covariates 就是细胞级
# 之后：给了 group，若审计发现重复单位，默认按单位聚合，并把决定记下来
sce <- RunDEtest(sce, group = "condition", ident.1 = "stim", ident.2 = "ctrl")
#> unit = "donor" (8 paired), pseudobulk + limma ~ condition + donor
#> audit_id = design_audit_...
```

规则：

- 有重复单位且未显式给 `unit = "cell"` → 自动 pseudobulk，`params$unit` 写明；
- 显式 `unit = "cell"` → 允许，但 `params$pseudoreplication = TRUE`，报告里降级为 `hypothesis`；
- 审计 verdict 为 `not_identifiable` → 拒绝执行并给出可执行的替代（在哪个水平内比）。

**这条最值钱**：它把第 4、5 篇里"agent 恰好想到了"变成"不想也会被带对"。

### 2.3 `CheckNormalization(record)`：归一化敏感性

在 pseudobulk 矩阵上重算同一对比的 TMM+voom 版本，比较：

```r
check <- CheckNormalization(sce, detest_id = "paired")
check$spearman        # logFC 秩相关
check$flip_share      # 显著性翻转比例
check$composition     # TRUE 表示上调基因少而集中、其余整体下移（CPM 稀释特征）
```

判据是**可计算的**：上调基因占总 counts 的份额变化 + 全基因 logFC 中位数离 0 的距离。
命中时报告写："下调不能按字面读；换 TMM 后保留 x/y"。

### 2.4 `CheckComposition(record)`：表达变化还是组成变化

pseudobulk 汇总把细胞组成和细胞内表达混在一起。对每个组的细胞类型比例做差异检验，
若某类型的比例变化方向与该类型 marker 的平均 logFC 同向且量级相当，标注
"top genes 的差异可能来自组成"。需要细胞类型列（`cell_type_reference` 一类）——没有就 `NA`。

### 2.5 主次记账：哪一张是答案

`detest` 记录加 `role = "primary" | "sensitivity" | "naive"`：

```r
# RenderAIReport 里
Primary: paired pseudobulk (8 donors, audit says identifiable within batch2)
Sensitivity: TMM+voom (1,973 genes, 850 up kept)
Rejected: naive per-cell (pseudoreplication; 15 MT genes are absent from batch2)
```

没有 `primary` 标记时报告拒绝渲染"结论"，只列分析。

## 3. 它们如何连成一条链

```
AuditDesign -> verdict: identifiable_within batch2, unit donor
            -> RunIntegration(batch=) 被拒（batch 与 condition 不可分）
            -> RunDEtest 默认 pseudobulk，引用 audit_id
            -> CheckNormalization / CheckComposition 挂在同一条 record 上
            -> RenderAIReport 只把 primary 当结论
```

每一环都把结论写进账本，下一环读上一环的记录——这就是"三方叠加"里**账本**那一层在做的事：

## 4. 明确不做的事

- **不发明重复**：审计说 8 对，结论就只能到 8 对；它不会为 p 值好看而聚合。
- **不替用户选分组**：还是那句"设计列是用户的设定"。
- **不自动排除个体**：它标注不可识别，是否仍要报告由人决定（记录里写明）。

## 5. 测试（每条都要能失败）

| 测试 | 用 | 断言 |
|---|---|---|
| 配对数据自动伪重复 | mockSCE + `donor`/`condition` | `RunDEtest(group=)` 后 `params$unit == "donor"`，`n_units == c(8,8)` |
| 混杂与不可识别 | 同 Kang 结构（batch1 只 ctrl） | `verdict == "identifiable_within"`，`within == "batch2"` |
| CPM 稀释 | 一个基因占 30% counts 上调 | `CheckNormalization()$composition == TRUE` |
| 组成 vs 表达 | 两群比例反转 | `CheckComposition()` 报 composition |
| 没有 primary | 两条 detest 无 role | 报告拒绝渲染结论 |
| 审计绑定 | 改 colData 后旧 audit | `RunDEtest` 拒绝过期 audit |

## 6. 落地顺序

1. **`AuditDesign()` + `RunDEtest` 默认单位**（2.1、2.2）——直接消灭伪重复这一类；
2. **主次记账**（2.5）——成本最低，报告立刻变清楚；
3. **`CheckNormalization()`**（2.3）——纯计算，能复现第 4 篇的发现；
4. **`CheckComposition()`**（2.4）——依赖细胞类型列，最后做。

前两项做完，第 4、5 篇文章里的两个漏点都会从"agent 的判断"变成"引擎的输出"。
