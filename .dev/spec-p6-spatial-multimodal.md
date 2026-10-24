# Spec: P6 空间与多模态受控扩展（规划稿，2026-10-24）

> 状态：**rev 2，审核后修订，待批**（见 `.dev/review-p6-spatial-multimodal.md`）。
> rev 1 经 fact-check（10 条声明全部成立）与 design review（8 条，4 条须改，
> 其中 2 条阻塞）后修订。修订点汇总见文末 §8。
> 基线：`devel` @ `dd582e0`（v1.1.0 tag @ `160ccfa`），46 个 action，
> roadmap `.dev/ai-product-roadmap.md` §5 P5。velocity/fate 已闭环（M11），
> 按既定顺序本轮轮到 **空间**，多模态随后但范围收窄（见 M4）。

## 0. 一句话

空间主线已有一个能用的入口（cell2location 反卷积，gate 写全、action 已注册），
但两个纯 R 分析函数被自己的参数校验挡死，永远无法成功；多模态目前只有
「登记 altExp 存在」这一层，没有分析函数。本轮把空间修通到「真实执行过一遍」，
多模态只做「登记 + readiness 第一次真实执行」，**不发明新的分析算法**。

## 1. 现状勘定（全部实测过，见逐条注）

### 1.1 空间

| 函数 | 性质 | 现况 |
|---|---|---|
| `RunSpatialDeconvolution`（cell2location/basilisk） | 核心分析 | 契约清晰；env `sclet_cell2location_env` **未建**（~/.cache/R/sclet/envs 下只有 cellrank/gpu/scvi）；**没有 `device` 参数**（GPU 化只兑现了 `RunIntegration`，`spec-gpu-backends.md` 里给 spatial 的承诺未兑现） |
| `RunSpatialColocalization`（`SVP::runGLOBALBV`） | 核心分析 | **broken contract（确认，rev2 已实测）**：函数先断言 `features %in% colnames(colData)`（R/spatial.R:222），再把它喂给 `runGLOBALBV(features1=)`，而 `runGLOBALBV` 的 SCE 方法用 `x[features, , drop=FALSE]` 索引 **assay 行**（实测 SVP 方法体第 11-13 行）。colData 列（反卷积比例，第一使用场景）100% 失败；是 NEWS 里预定要修的"callee contract 是下一个改动" |
| `RunSpatialNiche`（`SVP::runLISA`） | 核心分析 | 同病：`runLISA` 体也是 `x[features, , drop=FALSE]` |
| `RunSpatialWorkflow`（组合） | 调度 | 形状正常；会把上面两个 broken 步骤串进来，当前不可用 |
| `run_spatial_deconvolution`（action） | AI 层 | 已注册（driver-only）；callee **mock 单测** |
| 三件套 `check/summarize/compare_spatial_*` | AI 层 | 全是 `gated (measured)` 的**设计性拒绝**，被执行路径从未跑过（audit §7 明说） |

### 1.2 多模态

| 函数 | 性质 | 现况 |
|---|---|---|
| `register_multimodal_adt/atac`、`RunMultimodalWorkflow` | 登记 | 工作正常，但只把 "altExp 存在" 入账，**没有分析函数**（无 WNN/totalVI/MOFA） |
| 三件套 `check/summarize/compare_multimodal_*` | AI 层 | 同空间：全部 gated refusal，执行路径未跑 |

### 1.3 数据（决定 fixture 怎么造）

- 本机**没有任何空间数据**（Visium/MERFISH/SlideSeq 全缺）。`STexampleData` 已装，里面有现成 `Visium_mouseCoronal` / `Visium_humanDLPFC` / `SlideSeqV2_mouseHPC` 等（ExperimentHub 拉取，第一次要下载）。
- `TENxVisiumData` / `spatialLIBD` 未装——**不为了 fixture 装新包**，STexampleData 够了。
- 多模态数据（CITE-seq）也没有——合成 fixture（主 SCE + altExp ADT counts）。

### 1.5 SVP 行为的实测勘定（rev 2 新增，审核时跑出来）

这些事实 rev 1 没有，而它们直接改变 M1 的设计。全部在 `/tmp` 用合成
200–240 spot 的 `SpatialExperiment` 实测：

- **`weight.method = "knn"` 在 spot 数 < 600 时必然是坏的**：SVP 的
  `.build.knn.adj` 把 `knn.k.use = 600` 写死在默认值里，`findKNN(k=600)`
  在不足 600 个 spot 时抛 `'i' and 'j' must be positive`。**与 feature
  怎么给无关**，单测 `weight` 构造就能复现。`k = 5` 显式传入也救不了。
- **`weight.method = "voronoi"` 正常**：同一对象全链跑通，返回
  `Lee / pvalue / padj`。
- **不能在原 `SpatialExperiment` 上加 assay**：它强制所有 assay 同 nrow，
  `assay(x, "deconv") <- ...` 直接报 `all assays must have the same nrow and ncol`。
  必须构造**独立的** wrapper 对象。
- **wrapper 必须是 `logcounts`**：不带 `logcounts` 的 SpE 喂 SVP 报
  `'logcounts' not in names(assays(...))`。
- **wrapper 必须带坐标**：`.check_coords` 要 `int_colData$spatialCoords`
  或有 UMAP/TSNE reducedDim。
- **`sample_id` 决定会不会静默合并**：wrapper 保留 `sample_id` → 按样本返回
  `SimpleList`；不带 → **静默**返回单样本 `list`。这是「结果看着对但是错的」。

### 1.6 两个 Python 环境的真实状态（rev 3 新增）

M2 的过程本身勘出一组事实，rev 1/2 都没写：

- **`sclet_cell2location_env` 的旧 pin 永远无法解析**：cell2location 0.1.5 的
  元数据要求 `scvi-tools>=1.3.0`，而 pin 是 1.2.2；scvi-tools 1.3+ 又要
  `anndata>=0.11`，而 pin 是 0.10.7。pip 直接 `ResolutionImpossible`。所以这个
  环境**从来就建不起来**，不是「还没建」。
- **解析通过 ≠ 可用**：按 `uv pip compile` 解出的组合建成后，
  `import cell2location` 仍失败于 `No module named 'lamindb'`——lamindb 不在
  cell2location 的 requires_dist 里，是 scvi-tools 的间接依赖。环境「构建成功但
  不能用」是最坏的失败形状，因为看起来像成功。
- **`sclet_gpu_env` 里有 cell2location 但导入不了**：死在
  `cannot import name 'deep_getattr' from 'pyro.infer.autoguide.utils'`。

### 1.4 路线图与不沉的既有判断

- P5 要求每个新领域「七件套」：readiness / action / prerequisite+design confirmation / success criteria / evidence summary / interpretation 接入 / 失败+替代解释测试。
- 路线图 §7 决策规则 6 条用于所有新 action。
- 「先函数，后 action」是已验证的教训：`RunMilo` 那个 `no metadata method for class list` 的错正是因为 action 在服务"从没被执行过的函数"。
- audit F7（工具循环隐私）2026-10-24 已修，工具结果是出境面：任何新 evidence 值只允许数值/逻辑，比例列名/坐标不进 evidence。

## 2. 本轮目标（与 P5「七件套」的对齐方式）

空间与多模态的 AI 面从「全部 gated refusal」推进到**「真实执行过一遍并留证据」**。
刻意一句：本轮不解决「空间分析做对了没有」，只解决「这条链路真实跑通过、
证据链完整、失败显性化」。

## 3. 里程碑分解（有依赖，按序）

### M1 修空间 callee 的 feature contract（阻塞源头）

> "the callee's feature contract is the next change, with the action after it" — NEWS

**问题**：`RunSpatialColocalization`/`RunSpatialNiche` 的 features 只能取 colData
列，SVP 却只读 assay 行。修 callee，不用 wrapper 绕（wrapper 只能被 dishonest
测试走到，spec-ai-action-coverage 已写明这样做是反模式）。

**设计（rev 2，实测校正后）**：

- features 语义分两路，都在 callee 内部处理：
  - features ∈ rownames(sce)（基因）→ SVP 直通，这是 SVP 设计的原生路径；
  - features ∈ colData＋数值型（典型：反卷积比例列）→ 提升为**独立 wrapper
    SpatialExperiment**（不是往原对象加 assay —— 实测做不到），以行名喂 SVP。
- `features = NULL` 的既有 fallback（从 deconv 记录取比例列）进第二路。
- 不引入新类（不发明 `SVPExperiment`，那是 SVP 自己的封装层）。

**wrapper 的三条硬约束（rev 2 新增，缺任一条就静默出错）**：

1. **assay 必须叫 `logcounts`** —— SVP 找不到会报
   `'logcounts' not in names(assays(...))`；
2. **必须带坐标** —— `spatialCoords(sce)` 原样复制（`.check_coords` 要求
   `int_colData$spatialCoords`）；
3. **必须保留 `sample_id` 列** —— 丢掉它，多切片对象会**静默**退化成单样本
   结果（实测：带 → `SimpleList` 按样本；不带 → 单 `list`）。这是
   「看起来对但是错的」，比报错更危险。

**`weight.method` 的默认值与 knn 下限（rev 2 新增）**：callee 默认
`weight.method = "voronoi"`（SVP 的 knn 默认 `knn.k.use = 600` 在 spot 数
不足 600 时必挂，且是 SVP 内部硬编码，调用方改不了）。用户显式要 knn 且
`ncol < 600` 时，报具名错误 `spots_below_knn_floor` 并说明下限，不要让它
抛 SVP 的不透明消息。

**接受**（rev 2 校正：下采样必须 ≥ 600 spot 或强制 voronoi）：
- 真实 SpE（STexampleData `Visium_mouseCoronal`）上：
  `RunSpatialColocalization(features = 基因)`（voronoi 或 ≥600 spot + knn）与
  `features = NULL`（先塞 deconv 记录）都跑通；Lee 矩阵形状非空。
- **多样本验收**：带 `sample_id` 的多切片对象返回按样本分开的结果
  （`SimpleList` 长度 = 样本数），且 evidence 记录里能看出这次是分样本还是合并。
- gene 路径不回归（SVP 官方例语义）。
- **knn 下限验收**：`ncol < 600` + `weight.method="knn"` 报
  `spots_below_knn_floor`（具名，不是 SVP 的 `'i' and 'j' must be positive`）。
- pin 测试在 `test-spatial.R`（若缺则新建），断言：两路成功、wrapper 三条硬约束
  各自被断言（改名 assay → 失败、去坐标 → 具名错误、去 `sample_id` → 结果
  不再按样本分）、错 features 名报错仍在。

### M2 cell2location env 构建 + deconv 真实执行

- 构建 `sclet_cell2location_env`（一次约 10–30 min）。
- fixture：STexampleData `Visium_mouseCoronal` 下采样（取 ~500 spot） + 合成参考
  （pbmc3k 不行——异种组织零 common genes；用同一 Visium 的一部分细胞按簇聚成
  参考，「同一数据的两切」**只验链路不验生物学**，报告里照写）。
- `run_spatial_deconvolution` 走 driver path：手写 plan →
  `ValidateAIPlan()` → `ExecuteAIPlan()` → 用对象核查 evidence 节点
  （`ev:spatial_deconv_*` 的 n_common_genes/n_columns/n_cells）与 spatial 记录。
- **GPU 化明确推迟，但理由更正（rev 3）**：rev 2 写的「GPU env 里没有
  cell2location」是**错的**——`R/basilisk.R:47` 的 `sclet_gpu_env` 清单里就有
  `cell2location=0.1.5`，磁盘上的 GPU venv 也真装了它（事实核查 2026-10-24 实测，
  见 `.dev/review-p6-spatial-multimodal.md` §4）。真正的理由是它**导入不了**：
  `import cell2location` 在 GPU env 里死在
  `ImportError: cannot import name 'deep_getattr' from 'pyro.infer.autoguide.utils'`
  ——pyro 版本与 scvi-tools 1.5.1 不匹配。所以 GPU 化要修 pyro 组合，是独立里程碑
  （`spec-gpu-backends.md` §8 的 Q2），与本轮无关。CPU 上小数据跑 50 epochs
  在接受范围内。

**success criteria**（rev 2 新增，plan 自己声明，执行时由引擎逐条判定）：
- `ev:spatial_deconv_*` 节点存在；
- `n_common_genes >= 200`（低于这个数反卷积没有意义，宁可失败）；
- `n_columns >= 2`（至少两种细胞类型）。

**接受**：
- env 构建成功 + driver-plan 闭环跑通一次，且上面三条 criteria 全部 `met`；
- report 渲染写出「参考是同源数据伪造的，仅验链路」；
- 覆盖表对应行从 `gated (measured)` → `run`，**与本次运行同 commit**（rev 2）。

**回访触发条件（rev 2 新增，审核要求）**：一旦出现**真实配对数据**
（spatial + 匹配的 scRNA-seq 参考），必须重跑并另记一条；在此之前任何引用
这条记录的地方都必须同时引用「合成参考，仅验链路」。没有这条回访条件的
「仅验链路」会随报告流传成「反卷积已验证」。

### M3 两个新空间 action（在 M1 修完后）

- 注册 `run_spatial_colocalization` / `run_spatial_niche`（`planner_visible = FALSE`，
  driver-only；理由：features 是用户拥有的建模选择，planner 不可发明）；
- 形状与既有 driver-only action 一致（gated / record / evidence /
  `estimated_cost = "medium"`）；
- gate（rev 2 补全，来自实测）：
  - `optional_package_missing: SVP`
  - `spatial_coords_missing`（无 `spatialCoords` 也无 reducedDim）
  - `logcounts_assay_missing`
  - `features_not_numeric`（colData 列非数值时提升无意义）
  - `spots_below_knn_floor`（显式 knn 且 spot < 600）
  - features 名字既不在 rownames 也不在 colData → 具名拒绝并列出两处可用候选
  - **多样本未指定 `sample_id` 不报错**（退化合法），但 evidence 必须记录
    `n_samples_inferred`
- **claim level = `associated`**（rev 2 新增）：SVP 的 Lee 是置换统计量
  （默认 `permutation = 100`），不是测量值。evidence 节点带
  `permutation` / `weight_method` / `n_spots` / `n_features`，**不带 Lee 矩阵本身**
  （维持数值/逻辑域）。
- **success criteria**（rev 2 新增，P5 七件套缺项）：plan 声明
  `ev:spatial_coloc_*` 存在 + `n_spots >= <fixture 下限>`。

**接受**：
- 按 A3（spec-ai-action-coverage 同款判据）：fixture 缺输入→gate 具名拒绝；
  正常 fixture→真实运行留下 record + 一条数值 evidence 节点；
- 覆盖表对应行 → `run`。

### M4 多模态：只做登记闭环 + readiness 第一次真实执行

**明确不发明 WNN/totalVI/MOFA**——multimodal 目前没有分析函数，AI 层再厚也是
空中楼阁。那是下一个里程碑要解决的「先函数」问题，不是本轮该含混带过的。

- 合成 CITE-seq fixture（主 SCE + `altExp("ADT")` counts）；
- `run_multimodal_registration`（调 `RunMultimodalWorkflow`）：登记幂等、
  低风险，可以 **planner-visible**（无用户拥有输入）；
  **description 第一句必须是「registers the presence of a modality; it does not
  analyse it」**，skill 里同一句话（rev 2，防「登记=分析」的误读）；
- `check_multimodal_readiness` 在带 ADT 的对象上**第一次真实执行**（此前只跑过
  拒绝）；`summarize_multimodal_evidence` 同样。

**success criteria**（rev 2 新增）：`n_features > 0` 且 record 的
`summary$modality` 与请求一致。

**接受**：
- register action 闭环 + record + evidence（数值：n_features/n_cells）；
- readiness 在接受 fixture 上真正执行一次（通过 ExecuteAIPlan），
  结果记录进 benchmark jsonl；
- `RunMultimodalWorkflow`（组合）不动——它的行为已正确。

### M5 收尾（rev 2：覆盖表已移出本阶段）

- **覆盖表不在这里更新**（rev 2，审核 D8）：每个里程碑的真实运行落地时，
  覆盖表对应行**与运行记录同 commit** 更新——这是 `AGENTS.md`
  「Records and coverage update in the same commit」的硬要求，
  拖到最后会重现「表格 under-report，别人重跑已完成的工作」。
- summarization / comparison 三类 action 如实标 `none`（compare 类要 ≥2 条同类
  记录才有意义，本轮不强凑）；
- `notes/backlog-ai-layer.md` 记本轮发现（尤其 SVP 的 knn 硬下限——这是 SVP 的
  坑，不是本包的，要留给人后人）；
- spec/review 文档状态收口。

## 4. Non-goals（写清不做的，防被遗忘成愿望）

1. **不发明任何 multimodal 分析算法**（WNN/totalVI/MOFA 等）。
2. **不做 `RunSpatialDeconvolution` 的 GPU 化**（rev 3：GPU env *里有* c2l，
   但它 import 失败于 pyro 版本冲突，属于独立里程碑；rev 2 的理由写错了）。
3. **不强升 `compare_*` 六个 read-only 行**：单条记录下 compare 没有意义；等同类
   记录 ≥2 条再排期。
4. **不引入新 R 包到 Imports/Suggests**（SVP/SpatialExperiment/STexampleData
   都是现状）；fixture 拉取自 ExperimentHub 第一次要下载，写进说明。
5. **不动 `RunMultimodalWorkflow`**、不动六个 read-only action 的 gate 语义
   （除 S4 的两次真实执行验收）。
6. **不做空间可视化函数**（spatialCoords 已在，绘图不在「七件套」验收面）。

## 5. 验收标准（总）

- **A1** `RunSpatialColocalization`/`RunSpatialNiche` 在真实 SpE 上跑通
  （gene 直通 + deconv columns 提升两路都过）。
- **A2** `run_spatial_deconvolution` driver-plan 一次真实执行（合成参考，
  「仅验链路」写进报告）。
- **A3** M3 两个新 action 完成 registry/gate/record/evidence/driver-plan 闭环。
- **A4** multimodal register action 闭环；readiness 首次真实执行。
- **A5**（rev 2）覆盖表相应行 → `run`，且**与该次运行同 commit**；
  其余孩子如实 `none`；台账记录 SVP 的 knn 600 下限与修法结论。
- **A6** `make check` 0 errors / 0 warnings / 1 note（现状基线）。
- **A7** 无新增包依赖；无破坏性 API 改动（`features = NULL` 旧行为要保留
  ——此前 `features=NULL` 的报错消息会改，但要保证旧调用在 deconv 记录存在时
  的行为不回归）。
- **A8**（rev 2 新增）wrapper 三条硬约束各有 pin：assay 名改掉 → 失败、
  去坐标 → 具名错误、去 `sample_id` → 结果不再按样本分。
- **A9**（rev 2 新增）`weight.method = "knn"` 且 spot < 600 时报
  `spots_below_knn_floor`，不让 SVP 的不透明消息漏到用户面前。

## 6. 风险与既有判断

| 风险 | 缓解 |
|---|---|
| SVP 方法体随版本变化，「assay 行」假设下次升级再破 | M1 修法用 minimal wrapper SCE，不读 SVP 内部 API；pin 测试断言 Lee 矩阵形状 |
| cell2location env 构建失败/太慢 | 小数据下采样；env build 一旦成功路径有缓存；失败如实报 |
| 造假参考让反卷积「看起来工作」 | 报告层级明确写「合成参考，仅验链路，不代表生物学正确」；不引用为真实结论 |
| Multimodal 「登记」给用户造成「已经分析了」的误读 | skill 层注释 + 覆盖表里 register action 的说明强调「登记 ≠ 分析」 |
| 六个 read-only action 在真数据上首跑 | 不动 gate 语义；只真跑 handler |
| **SVP 的 knn 600 下限**（rev 2） | 默认 voronoi + 具名 gate；小 fixture 不测 knn |
| **wrapper 丢 `sample_id` 静默合并**（rev 2） | 三条硬约束各自 pin；evidence 记 n_samples |
| 报告层对 spatial 只有通用渲染（rev 2 核查） | `RenderAIReport()` 的 `reportable` 已含 spatial/multimodal，按 summary/params/inputs 通用渲染；本轮**不加专属分支**，只在报告里保证「合成参考」这句话出现 |

## 7. 里程碑顺序与代价预估

```
M1 (callee 修法，纯 R，~1-2 h 代码+测试)
  ↓
M3 (两个 action 注册，~1 h) + M2 build env（并行的 10-30 min）
  ↓
M2 (deconv 闭环，含模型跑)
  ↓
M4 (multimodal，~1 h)
  ↓
M5 (覆盖表/台账收口，半小时)
```

**不是这项工作的**：任何真实生物学数据对比、多模态分析算法、GPU 化。

## 8. rev 2 修订说明

审核文档 `.dev/review-p6-spatial-multimodal.md`。fact-check 的 10 条声明
**全部成立**（§1 的勘定没有夸大也没有遗漏），以下是改了什么：

### 阻塞项（必须改才能开工）

1. **D8 覆盖表随里程碑同 commit**：M5 从「覆盖表 + 台账收口」改成「只做收尾」，
   覆盖表更新并入 M2/M3/M4 各自的验收。依据 `AGENTS.md` Standing workflow 第一条。
2. **D2 SVP knn 的 600 硬下限**：新增 §1.5 实测勘定、M1 默认 `weight.method="voronoi"`、
   显式 knn 时的 `spots_below_knn_floor` 具名 gate、验收 A9。
   不改会得到「修法看起来失败」的假信号——我原本计划的 500 spot 下采样 fixture
   **恰好落在这个坑里**。

### 须补项

3. **D1 wrapper 三条硬约束**：assay 必须叫 `logcounts`、必须带坐标、必须保留
   `sample_id`。前两条会让调用直接失败（好），第三条会让多切片**静默**退化成单样本
   （坏）。新增 A8 三条 pin。
4. **D3 claim level**：colocalization/niche 的 evidence 定为 `associated`
   （SVP 的 Lee 是置换统计量，不是测量值），并记录 `permutation`/`weight_method`。
5. **D4 「同源假参考」的回访触发条件**：没有它，「仅验链路」会随报告流传成
   「反卷积已验证」。
6. **D5 gate 列表补全**：5 条新增 gate，来自实测。
7. **D6**：register action 的 description 与 skill 都要写明「登记 ≠ 分析」。
8. **D7 七件套缺项**：M2/M3/M4 各自补 success criteria；
   interpretation 接入经核查**已由 `RenderAIReport()` 的通用渲染覆盖**
   （`reportable` 里已有 `spatial` / `multimodal`），本轮不加专属分支。

### 未改的部分

- §1 的事实勘定、§2 的目标、§4 的 non-goals、§7 的顺序基本不动
  （除 M5 的职责缩窄）。
- M4 的「不发明分析算法」立场经审核确认成立（roadmap §7 规则 6）。
