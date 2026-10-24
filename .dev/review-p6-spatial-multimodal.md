# P6 规划审核（2026-10-24）

> 审核对象：`.dev/spec-p6-spatial-multimodal.md`（规划稿）
> 方式：仓库惯例的 fact-check + design review 双审。两个子代理均**失败无产出**
> （`/tmp/p6-review/` 为空），故本轮审核由主代理自己完成并逐条实测。
> 所有「实测」标注都是本机跑出来的，命令与输出在 §0。

## 0. 实测记录（审核的证据基础）

在 `/tmp` 用合成 `SpatialExperiment`（200–240 spot，40 基因，`logcounts`）
验证 SVP 1.x 的行为：

| # | 试验 | 结果 |
|---|---|---|
| E1 | `runGLOBALBV(sp, features1=基因, features2=基因, weight.method="knn")` | **FAIL** `'i' and 'j' must be positive` |
| E2 | 同上但 `weight.method="voronoi"` | **OK**，返回 `Lee/pvalue/padj`，Lee 2×2 |
| E3 | `weight.method="knn", k=5` | **FAIL**，同 E1 |
| E4 | 单独调 `.obtain.weight(coords, weight.method="knn")` | **FAIL**，同 E1（根因在 SVP 内部，不在调用方） |
| E5 | `.build.knn.adj` 的签名 | `knn.k.use = 600` **硬编码默认**；`findKNN(k=600)` 在 n < 600 的 fixture 上越界 |
| E6 | 把 colData 数值列提升成独立 wrapper `SpatialExperiment` 的 `logcounts`，再喂 SVP | **OK**（voronoi；Lee 有值） |
| E7 | 在原 `SpatialExperiment` 上 `assay(x,"deconv") <- promoted` | **FAIL** —— SpatialExperiment 强制所有 assay 同 nrow，不能加 assay |
| E8 | 多样本：wrapper 保留 `sample_id` 列 | **OK**，返回按样本的 `SimpleList`（names `s1,s2`） |
| E9 | 多样本：wrapper 不带 `sample_id` | **OK 但静默退化为单样本 `list`** |
| E10 | `runLISA` 方法体 | 同样 `x <- x[features, , drop=FALSE]`（assay 行索引） |
| E11 | 不带 `logcounts` 的 SpE 直接喂 SVP | **FAIL** `'logcounts' not in names(assays(...))` |

## 1. 事实核查（F1–F10，对规划 §1 的逐条判定）

| # | 规划声明 | 判定 | 证据 |
|---|---|---|---|
| F1 | colocalization 断言 colData 却喂给按 assay 行索引的 callee | **TRUE** | `R/spatial.R:222` 断言 colData；`runGLOBALBV` SCE 方法 `x <- assay(data); x <- x[features,]`（E1/E10 同源） |
| F2 | niche 同病（`runLISA` 也按 assay 行索引） | **TRUE** | E10 |
| F3 | `sclet_cell2location_env` 未构建 | **TRUE** | `~/.cache/R/sclet/envs` 只有 cellrank/gpu/scvi 三个 |
| F4 | deconv 无 `device` 参数，GPU env 不含 cell2location | **TRUE** | `R/spatial.R:26` 签名无 device；`R/basilisk.R:29` 包清单一 |
| F5 | `run_spatial_deconvolution` 已注册且 driver-only，测试是 mock | **TRUE** | `R/ai-registry-spatial-actions.R`；`test-ai-registry-record-only-actions.R` 的 `ro_deconv_stub` |
| F6 | 六个 read-only action 全为 gated refusal 设计 | **TRUE** | `R/ai-registry-spatial-multimodal.R`；覆盖表对应行 `gated (measured)` |
| F7 | `R/multimodal.R` 只有登记，无分析算法 | **TRUE** | 全文仅 `register_multimodal_adt/atac`、`has_multimodal_*`、`RunMultimodalWorkflow` |
| F8 | STexampleData 已装，TENxVisiumData/spatialLIBD 未装 | **TRUE** | `installed.packages()` |
| F9 | 覆盖表 46 行 + snapshot guard 存在 | **TRUE** | `R/actions/registry_snapshot_check.R` 现存并实测 exit 0/1 |
| F10 | NEWS 有「callee 的 feature contract 是下一个改动」的承诺 | **TRUE** | NEWS.md 1.1.0 节 spatial 段 |

**规划 §1 的勘定全部成立。** 但规划**漏了三条实测才暴露的事实**（见 §2 D1）。

## 2. 设计评审（D1–D8）

### D1 M1 修法：可行，但缺两条硬约束 · **有保留（须补）**

E6 证明「独立 wrapper SCE」可行（E7 证明**不能**在原对象上加 assay，
规划写的「以行身份挂进一个内部 SCE」方向对，但必须明说是**独立对象**）。

漏掉的两条，都实测过：

1. **必须保留 `sample_id` 列**（E8/E9）。丢掉它，多切片对象会静默退化为单样本
   结果——这是「结果看起来对但是错的」那一类，比报错更糟。
2. **wrapper 必须带 `logcounts`，且必须带坐标**（E11 + `.check_coords` 要求
   `int_colData$spatialCoords` 或有 reducedDim）。规划的「带原 spatialCoords」
   对了一半，漏了 assay 名字必须是 `logcounts`（SVP 默认 `assay.type` 在
   GLOBALBV 里是 1，但报错信息显示它会查 `logcounts`；实测只有 `logcounts`
   时才通）。

### D2 SVP 的 knn 默认值是硬 bug，规划必须为它设防 · **阻塞（新增条目）**

E5：`.build.knn.adj` 把 `knn.k.use = 600` 写死。任何 spot 数 < 600 的对象用
`weight.method="knn"` 都会 `'i' and 'j' must be positive`——**与 feature 无关，
与我的修法无关**。规划完全没提，意味着 M1 的验收若用小 fixture（我原计划
`Visium_mouseCoronal` 下采样 500 spot）**必然假失败**，且会被误判成「修法不对」。

最小改法：
- M1 的 action/函数**默认 `weight.method = "voronoi"`**（E2 实测可用），
  并在文档里写明 knn 的 600 下限；
- 或在 callee 里当 `n < 600 && weight.method=="knn"` 时报一个**具名错误**
  （`spatial_too_few_spots_for_knn`），而不是让 SVP 抛不透明消息。

### D3 claim level：规划没写 · **有保留（须补）**

SVP 的 Lee 是**置换统计量**（`permutation=100` 默认）。按
`spec-ai-action-coverage-mainlines.md §4.6` 的判据（cell2location 类模型估计
→ `associated`；模拟→`associated` 且带 `simulated=TRUE`），colocalization/niche
的证据应为 **`associated`**，且节点里带 `permutation`/`weight_method`/`n_spots`，
不带 Lee 矩阵本身（保持数值/逻辑域）。

### D4 M2「同源假参考」：验收粒径够，但必须加回访触发条件 · **有保留**

用同一 Visium 切片切两半当 reference，能证明的是「driver plan → 校验 →
执行 → record → evidence → 渲染」这条链通，**不能**说「反卷积结果可信」。
规划写了「仅验链路」是对的，但缺一条**回访触发条件**：当出现真实配对数据
（spatial + 匹配 scRNA-seq）时必须复验，否则「仅验链路」会随报告流传成
「反卷积已验证」。按台账规矩，没有回访触发条件的条目是愿望。

### D5 M3 的 gate 列表不全 · **有保留（须补）**

规划列了「SVP 包缺失、spatial 记录或 features 缺失」。按 D1/D2 的实测还需：

- `spatial_coords_missing`（无 `spatialCoords` 且无 reducedDim，SVP 会 opaque 失败）；
- `logcounts_assay_missing`（E11）；
- `spots_below_knn_floor`（D2，若用户显式 knn）；
- `features_not_numeric`（colData 列非数值型时提升无意义）；
- 多样本未指定 `sample_id` 时**不报错但要记录**（E8/E9：退化为单样本是合法行为，
  但 evidence 要能看出「这次是分样本还是合并」）。

### D6 M4 多模态：收窄是对的，但「登记」要给 planner 明确的非分析语义 · **通过（附一条）**

roadmap §7 决策规则 6：「不做它是否阻塞闭环」——多模态当前没有分析函数，
所以「登记 + readiness」不阻塞任何既有闭环，M4 存在是合理的（它把
`check_multimodal_readiness` 从「从未执行」推进到「执行过」）。
但 register action 若 planner-visible，模型可能把「已登记 ADT」说成
「已分析 ADT」。最小改法：action description 第一句就写「registers the
presence of a modality; it does not analyse it」，并在 skill 里同一句话。

### D7 P5 七件套缺项 · **有保留（须补）**

逐项对照：

| 七件套 | M1 | M2 | M3 | M4 |
|---|---|---|---|---|
| readiness diagnostics | 既有（不动） | — | — | ✅ 首跑即验收 |
| action adapter | — | ✅ | ✅ | ✅ |
| prereq + design confirmation | — | ✅ 既有 gate | ✅ D5 | ✅ |
| **success criteria** | ❌ | ❌ **缺** | ❌ | ❌ |
| evidence summary | — | ✅ | ✅ | ✅ |
| **interpretation 接入** | ❌ | ❌ **缺** | ❌ | ❌ |
| 失败/不确定性测试 | ✅ | ✅ | ✅ | ✅ |

两项真空缺：**success criteria**（deconv 执行成功的判据是什么？规划没写——
应由 plan 声明，例如 `ev:spatial_deconv_*` 存在 + `n_common_genes >= K`）和
**interpretation 接入**（`RenderAIReport()` 对 `spatial`/`multimodal` 记录类型
目前怎么渲染？规划假设它能直接用，没有核查）。

### D8 顺序：覆盖表拆到最后单独一阶段违反仓库规矩 · **阻塞**

`AGENTS.md`「Standing workflow」第一条：**Records and coverage update in the
same commit**。规划把覆盖表更新放在 M5（最后一个里程碑），意味着 M2/M3 的
真实运行落地时覆盖表还停在 `gated`——这正是这条规矩当初要防的
「under-reporting a coverage table invites re-running done work」。

最小改法：把覆盖表更新**并入 M2 / M3 / M4 各自的验收**，M5 只保留
台账与 spec 收尾。

## 3. 总评

**不能按现状进入实现**，先改四处：

1. **D8（阻塞，改文档）**：覆盖表随每个里程碑同 commit，M5 只做收尾。
2. **D2（阻塞，改设计）**：SVP knn 的 600 硬下限要么默认 voronoi、要么具名拒绝。
   不改则会得到「修法看起来失败」的假信号。
3. **D1（须补）**：wrapper 必须保留 `sample_id` + 带 `logcounts` + 带坐标。
4. **D7（须补）**：给 M2/M3 补 success criteria；先核查 `RenderAIReport()` 对
   spatial 记录的现有渲染，再决定是否要加分支。

D3/D4/D5/D6 是一次性补齐的文字与 gate 条目，不阻塞开工。

改完以上四条，规划可以进 M1。
