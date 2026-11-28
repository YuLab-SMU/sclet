# AI 层小问题台账（2026-10-19 起）

> 用途：**记录，不追着修**。开工先读 `.dev/ai-product-roadmap.md` 定里程碑，
> 再看这里有没有与该里程碑相关、且已经阻塞结论的条目。其余一律往后放。
>
> 分级只按一个问题回答：**它会不会污染我们即将说出口的结论？**
>
> - `claim` —— 会。当场修，并配 pin 测试（"a fix without a pinned test is a claim"）。
> - `report` —— 不污染数据，但会让报告/账本说出不实或不完整的话。攒到报告层开工时一起修。
> - `noise` —— 只影响阅读体验或开发效率。顺手修，不专门开一轮。
>
> 每条都要有「回访触发条件」。没有触发条件的条目不是台账，是愿望。

## 已修（2026-10-19 真实数据跑出来的六个，均为 `claim` 级）

PBMC 10k（11,769 × 33,538）外部 agent 跑分轮计划时发现，细节见 `NEWS.md` 当日条目
和 `tests/testthat/test-ai-realdata-provenance-regressions.R`：

1. marker 证据节点记录写死的阈值（0.05 / 0.1）而非本次运行的阈值 → 现已读参数。
2. `set_dimred()` / `RunUMAP()` 把 `.dimred` 永久留在对象上（11,769×30 副本）→ 现已不留。
3. `run_enrichment` 缺 `db` 时静默用 GO → 现在 `db_missing` / `db_invalid` 拒绝。
4. 账本不暴露 HVG 选择、执行记录不含每步参数与耗时 → 现在有 `features` 与 `params$steps`。
5. KEGG 空结果（`n_enriched = 0`、`result` 为 NULL）仍报 `completed` → 现在 `enrichment_no_result` 失败。
6. louvain 聚类无种子、不可复现（同一计划 13 群 vs 12 群）→ 现在 `seed` 参数并记录。

## 已修（2026-10-20 M3：报告层）

7. **B1 冲突误报**：`analysis_story$conflicts` 从第二轮起必然报 `ai_execution`。现在追加式日志类型
   （`ai_execution` / `ai_evidence` / `ai_design_confirmation`）不计入冲突；计算型状态（detest、
   clustering、rare_cells…）仍然报告。pin：`test-ai-report-layer.R` 第 1 条。
8. **B2/B3 marker 证据的假字段**：删掉 `top_up_ranks`（构造上恒为 1:10）、`top_up_fractions`
   （恒为 10 个 NA）、两个无消费者的不透明整数编码，以及 `n_significant`（表已被调用方阈值
   预过滤，再数一遍等于复述过滤；实测 12,559/12,572）。`n_top_up` 改成真实计数。
   pin：`test-ai-report-layer.R` 第 2 条。
9. **B4 detest 记录缺参数**：`RunDEtest()` 现在把 `min.pct` / `logfc.threshold`（以及条件路径的
   `min_cells`）写进 detest 记录的 `params`，单独读 `get_detest()` 就能复跑。pin：同文件第 3 条。
10. **B14 报告渲染层**：新增导出 `RenderAIReport()`（`R/ai-report.R`）。从账本渲染 Markdown，
    并**自检**：引用必须可解析、每条记录等级必须等于引擎重算值，不一致就打印在「复验」区而不是
    抹平。不调用模型、不含原始值。M2 报告现在可以由它从账本重现（`m2-verification-kang.md` V12/V13）。
11. **B10 只读步骤的痕迹**：`check_qc` 这类只读动作仍不写分析记录（只读契约要求不 mutate），
    但执行记录的 `params$steps` 有它的一行，`RenderAIReport()` 的「执行溯源」区会列出来。
    所以「计划里跑过 QC」现在可查。pin：`test-ai-report-layer.R` 第 5 条。
12. **结果自带的 warnings 曾丢失**：`RecordAIResult()` 的 artifacts 里没有 `warnings`，报告渲染
    时看不到运行提出的告诫（M2 的 3 条 warning 只活在内存里）。现在随结果入账。
    pin：`test-ai-report-layer.R`（warnings 出现在渲染结果里）+ M2 复验 V13。

13. **派生 marker 表上的富集丢了 parent（claim 级）**：KEGG 富集跑在 bitr 转换后的派生 detest 记录上，
    那条记录自己没有证据节点，`sclet_ai_enrichment_parent_nodes()` 只按直接 source 查 → KEGG 节点
    没有 parents → `check_claim_ceiling()` 把「markers + GO + KEGG」算成**两条独立证据线**，
    而它们本是同一份 marker 表的两种注释。现在会跟一层 `inputs$parent_detest`。
    真实数据复验：M1 全量证据的 `n_independent_groups` 从 2 变回 1。
    pin：`test-ai-report-layer.R` 第 6 组；M1 复验 V10。

14. **M4 单一报告来源**：`notes/m1-report-pbmc10k.md`、`notes/m2-report-kang.md` 改为
    `RenderAIReport()` 输出；渲染器新增「Recorded analyses」（含路线比较表）与
    「Limitations stated in the findings」两区。手写叙述中无法从账本重建的部分：
    scVI 子集尝试（另一个对象）→ 归 B16，报告不再提；其余全部由记录渲染。

15. **M5 annotation 闭环**：PBMC 10k 的 13 个群完成参考注释（MonacoImmuneData / label.main，
    9.5 s）；参考不是引擎猜的，而是走**澄清通道**记录成 `user_decision` 后由下一轮计划读取
    （`ResolveAIClarifications` 全链路实测）。markers + annotation 触发 2 条独立证据线，
    上限仍 `associated`（最弱节点）。顺带修掉 annotation 证据节点里同类假字段：
    `top_label_ranks`（构造上恒为 1:k）与两个不透明整数编码。
    报告：`notes/pbmc10k-annotation-report.md`（`RenderAIReport()` 输出）+ 复验 9/9。

16. **M6 milo 闭环（差异丰度）**：Kang 上 25 个样本单元（donor × condition）、3,414 个邻域，
    stim vs ctrl 有 1,821 个 FDR<0.05；**置换标签对照 0/3,414（中位 p 0.76）**，所以信号不是
    标签顺序造成的。设计 `~ 0 + condition + batch`（未配对）作为限制写进报告。
    顺带修掉两个“从没被执行过所以没人发现”的缺陷：
    - `run_milo` 的错写形式（技能与错误信息都教 `"stim - ctrl"`）被原样送进
      `miloR::testNhoods()`，而它按设计矩阵系数名解析 → `object 'stim' not found`。
      现在 `RunMilo()` 在知道设计的地方把 level 对比翻译成系数名（`conditionstim - conditionctrl`），
      记录里同时保留调用方写法与模型写法；pin：`test-ai-report-layer.R`。
    - action handler 假设 `RunMilo()` 返回 SCE，实际返回 `list(sce=, milo=, da_results=)` →
      每次执行都在最贵的那一步之后死于 `no metadata method for class list`。
      覆盖率表里 `run_milo` 一直是 `none`，这正是它没被发现的原因。

17. **M7 doublet / rare 闭环（并回答了 M5 留下的问题）**：PBMC 10k 上 scDblFinder 判出
    863/11,769 双细胞（7.33%，467 s）。两个具体结论：
    - **cluster 12 是双细胞群（291/296，98.3%）**，它在 M5 里被 Monaco 标成 Monocytes——
      这是对先前组成行的**修正**，M7 报告里明说，M5 的记录不改（记录是历史）。
    - **cluster 9 的 doublet 是 0/719**，所以 M5 里"过渡态或双细胞"的假设排除了双细胞那一半。
    - 稀有群：2,350 个密度极大值解散后 **0 个群体**，按设计不注册证据节点，报告把它写成
      hypothesis 而不是结论。
    报告 `notes/pbmc10k-doublet-report.md`，复验 8/8（含"零稀有群 ⇒ 无证据节点"这条规则）。

18. **M8 cci 闭环（引擎由用户选定）**：CellChat 在 12 个发送群 / 13 个接收群之间推断出 733 对
    显著互作（113 s），引擎经澄清通道记录为 `user_decision`（第二次使用该通道）。
    报告写明两件事：① 本机只装了 CellChat，所以这个“用户选择”也受环境限制；
    ② **cluster 12（M7 里 98.3% 双细胞）参与了互作推断**，涉及它的互作含污染。
    证据节点不含配体/受体/通路名称（`method_code` 是有意的匿名编码，不是死字段——已核对注释）。
    报告 `notes/pbmc10k-cci-report.md`，复验 9/9。
    复验脚本自己也踩过一个坑：用 `IL` 做泄漏检查会命中 `probabILity`，改成词边界后才有意义。

19. **M9 轨迹链 + inspect_ledger**：`inspect_ledger` 已执行（最后一个 `none` 动作清掉）。
    真实数据上 slingshot 得到 1 条 lineage（起点 cluster_1 = Pachytene，5 群 300 细胞）。
    **velocity 在真实数据上被数据挡住**：velociraptor 需要 `counts` assay，而本仓库所有
    velocity 导出（hermann sperm、regvelo smoke）只有 spliced/unspliced/logcounts →
    计划层现在直接拒绝（`counts_assay_missing`），不再等到 Python 里崩。
    速度 + fate 在**合成 fixture** 上跑通（scvelo deterministic + CellRank 43 s），但 fate
    **退化为单一终态**（1 个 terminal state、吸收概率全 1）——链路通不等于结果有意义，
    报告如实标注。附带成本：cellrank 的 basilisk env 按包版本号存路径，1.0.1 → 1.0.2
    升版后要重建（一次 ~10 分钟）。

20. **收尾这一轮修的四个 report 级问题**：
    - CCI 证据的 `n_significant_pairs` 在 CellChat 上恒等于行数（表已被引擎按 p<0.05 过滤，
      实测 733/733、max p = 0.04）。新增 `p_value_max`，让读者能分辨“表已过滤”与“真的都显著”，
      字段语义因此成立。
    - 审计对未知证据 id 以前只把等级降成 `hypothesis`，而 `RecordAIResult()` 会直接拒绝——
      只审计不写入的调用方看到的是“安静降级”。现在 entry 带 `unresolved_evidence_refs` 标志，
      原因可见；pin 在 `test-ai-report-layer.R`。
    - B13/B15 写进 `GetAnalysisLedger()` 文档与 `sclet-driver` 技能。
    - B11 写进 `sclet-claims` 技能：结构事实属于出处/方法，不属于 findings（无引用的 finding
      必然降为 hypothesis）。

21. **M10 CNV / malignant 闭环（并复现了用户反馈的两个结构效应）**：GSE144735 KUL3（1,400 细胞，
    300 参考），inferCNV HMM on 跑 **61.8 min**；两份四态调用（纯双线 / 加免疫竞争签名）。
    CRC 上的数字与 GSE150290 的报告**同构**：
    - 签名阈值取了全池中位数（-0.00893），签名阳性 **700/1400 = 恰好一半**——这是定义，不是生物学；
    - CNV 阈值 0.183（参考 P99+3×MAD），CNV+ 只有 **7/1400**；
    - 加 identity 竞争后 `malignant` 从 **4 → 0**（降级前 supported 4 保留在
      `<name>_call_pre_demote`），`identity_conflict = 1`。
    顺带修了三件事：CNV 证据节点记录 `parameter_hmm`/`parameter_cutoff`/`parameter_n_genes`；
    malignant 节点记录 `signature_cut_*`/`cnv_reference_threshold`/`n_cnv_positive`/
    `n_pre_demote_supported`；`RecordAIEvidence(replace = TRUE)` 允许在**不重跑分析**的前提下
    重记派生节点（inferCNV 一小时一次，旧节点无法更新是缺陷）。
    报告 `notes/crc-malignant-report.md`，复验 10/10；对 Issue #26 的核查见
    `notes/malignant-gse150290-analysis-2026-10-20.md`。

22. **M11 真实数据的 速度-轨迹-命运 链（补上最后一个数据缺口）**：用 scvelo 的 pancreas 数据
    （Bastidas-Ponce 2019，3,696 细胞，带 counts/spliced/unspliced）——真实数据，不是 fixture。
    ``run_velocity`` deterministic 45 s；slingshot 从 Ngn3 low EP 出发得 **5 条 lineage**；
    CellRank 9 min 得 **3 个终态**。
    顺带发现并修掉一个 report 级缺陷：证据里的 ``terminal_state_fractions`` 是**终态细胞之间**
    的占比（90/3,696，按 1/k 构造，实测 0.333/0.333/0.333），读起来却像"每个命运去多少细胞"。
    现在节点同时记录 ``n_terminal_state_cells``、``destination_fractions``（全细胞吸收概率
    argmax，实测 **0.107/0.599/0.294**）与 ``fate_dimension_mean_absorption``，
    pin 在 ``test-ai-fate.R``。
    报告 ``notes/pancreas-velocity-fate-report.md``，复验 10/10。

23. **重跑后证据节点静默保留旧数字（2026-10-21 自查发现，未在台账里）**：
    节点 id 从分析名派生（`ev:doublet_doublet_finder`），所以同一动作跑两次会撞同一个 id；
    `RecordAIEvidence()` 拒绝重复，而**七个 recorder 全都**用
    `tryCatch(error = function(e) object)` 把它吞掉。实测：colData 里 0 个 doublet，
    节点仍写 150；scDblFinder 是随机的，真的第二次跑会得到不同数字（fixture 上 4 → 2）。
    这是"引用了过时数字"的缺陷——比没有节点更糟，因为它可引用、会渲染、看起来像本次结果。
    修法是一处共享函数 `sclet_ai_record_evidence_for_run()`，把三种诚实的结局分清：
    - 数字相同 → no-op（幂等，不报错）；
    - 数字不同且未要求 replace → **报 `evidence_id_conflict`**，说明两次运行不一致；
    - `replace = TRUE` → 刷新节点。
    7 个 recorder（doublet / cnv / milo / velocity / trajectory / fate / enrichment /
    communication / routes / malignant）全部改走这条路径，并在 `test-ai-evidence-rerun.R`
    里逐函数断言"必须路由到它"，所以以后新增 recorder 漏掉会被测出来。
    顺带修掉一个**把 bug 当预期固定下来的测试**：`test-ai-interpretation-gaps.R` 原来断言
    "第二次真实运行必须降级为 no-op"，现已改成断言拒绝 + replace 刷新。

24. **匿名群编码没有"怎么反解"的说明（2026-10-21 自查发现）**：证据节点里的组名一律是
    `cluster_N`，由 `paste0("cluster_", seq_along(unique(<column values>)))` 生成——**位置**映射，
    不是稳定 id。M11 报告因此只能写"终态编码没有映射回 alpha/beta"。
    复查后确认**编码本身没错**（pancreas 上 `cluster_7` 确实 = `Ngn3 low EP`，正是计划要的起点），
    缺的是读法。已写进 `sclet-provenance` 技能：用记录自己的 `inputs$group`（或 fate 的
    `cluster_key`）取 `levels(factor(as.character(object[[col]])))[N]` 反解；
    并写明两条戒律——**编码不可跨对象沿用**（子集/重定级会改变映射）、**编码不是细胞类型**
    （反解后要说明是反解来的，因为节点本身只带编码）。pin 在 `test-ai-evidence-rerun.R`。
25. **`n_reductions_written = 0` 不是缺陷（复查后排除）**：M9 时曾怀疑 velocity 少了
    embedding。复查：scvelo 只返回 `X_pca`，`VelocityPlot()` 在运行时用
    `velociraptor::embedVelocity(emb, vel_res)` 现算，且速度状态里保留了 `results`。
    字段取名 `n_reductions_written` 是准确的，不改。

26. **代码审计（2026-10-21）：按 `tryCatch(error = function(e) ...)` 的形状扫全包**，
    227 处 tryCatch、225 个 error handler。分类后找到**三类新缺陷、全修**：
    - **marker 证据节点同样是 stale（B23 的第二个实例）**：`ev:findallmarkers` 是**固定 id**，
      用不同阈值重跑 `run_de_test` 会撞同一 id。实测：第二次（更严格）run 的记录里有 0 行，
      节点仍写 `n_rows = 2, min_pct = 0.01`。已路由到 `sclet_ai_record_evidence_for_run()`
      并加 `replace_evidence` 参数（默认关，两种运行不一致要可见）。
    - **澄清 transcript 谎报**：`ResolveAIClarifications()` 把记录失败吞掉、
      仍写 `recorded = TRUE`。用 mock 强制失败实测：transcript 说 recorded，账本 0 个节点。
      现在 `recorded` 报告**结果**不是**意图**，并附 `record_error`（实测两种路径都正确）。
    - **成功判据误报原因**：`sclet_ai_assess_success_criteria()` 在账本读失败时返回 `list()`，
      于是"证据节点不存在"，把**读取失败**说成**分析没跑**。现在区分
      `could not read the evidence ledger (...)` 与 `no evidence node found for ...`。
    其余 30 处"未加 guard"的 tryCatch 逐处核过：都是记录不存在时的合理回退
    （`%||% ""` / `!length()` / `is.null()` 在后文），不改。
    全部 pin 在 `test-ai-evidence-rerun.R`（写到 38 个断言）。

## 未修

### B1 `analysis_story$conflicts` 从第二轮起必然报警 · `report`（2026-10-20 关闭：M3）
`"multiple ai_execution records exist; only the active one (if any) is in active_states"`
对任何多轮分析都成立——`ai_execution` 本来就是追加式日志。总在响的冲突标志会让读者
学会忽略冲突字段。建议：把 `ai_execution`（以及 `ai_evidence`）排除在"冲突"之外，
或改写成 `history` 语义。
- 证据：`/tmp/sclet-agentrun/31-deep.R` 在 r2 上打印 1 条 conflict。
- 回访触发：报告层开始渲染 conflicts 时。

### B2 marker 证据里几个字段名不副实 · `report`（2026-10-20 关闭：M3）
`top_up_ranks` 恒为 `1:10`（不是名次），`top_up_fractions` 恒为 10 个 `NA`，
`annotation_method_code` / `annotation_scope_code` 是不透明整数。都是"承诺了但没测量"的形状。
- 回访触发：证据要进入报告正文时。

### B3 `n_significant` 几乎等于 `n_rows` · `report`（2026-10-20 关闭：M3）
`FindAllMarkers` 的返回表已经是按 `p_val_adj` 过滤过的，所以再按 0.05 数一遍
几乎必然全中（实测 12,559 / 12,572）。这个数字读起来像"99.9% 显著"，实际是
"表已经过滤过"。建议改名（`n_rows_reported`）或直接删掉。
- 回访触发：同上。

### B4 detest 记录的 `params` 仍为空 · `report`（2026-10-20 关闭：M3）
阈值现在能在两处看到（证据节点 `values`、执行记录 `params$steps`），但 detest 记录本身
没有，单独读 `get_detest()` 的人看不到阈值。`RunDEtest()` 加可选参数即可，但会动公开 API。
- 回访触发：有人只凭 `get_detest()` 复跑时。

### B5 没有 symbol→ENTREZID 的 action，KEGG 在计划层面不可达 · `product`（2026-10-20 关闭：KEGG+SYMBOL 现在验证期就拒绝，并给出两条出路）
今天跑 KEGG 必须在校验层之外先 `bitr`，再把转换后的表注册成一个派生的 detest 记录，
计划才跑得通。这既是缺口也是真实用户会踩的坑。可选：加一个 `convert_gene_ids` action，
或在 `run_enrichment` 的 KEGG 分支里做转换并记录。
- 回访触发：下一次出现 KEGG/Reactome 之类的目标。

### B6 账本没有构建身份 · `dev`（2026-10-20 关闭：账本带 `sclet_version` 与安装时间）
版本号长期停在 1.0.2，同一版本号下 `~/Rlib` 可能是几天前的构建。今天实际踩到：
先跑了两天前的 build，靠 schema 差异才发现。建议 `dataset` 或顶层带
`sclet_version` + 构建时的 git sha。
- 回访触发：下一次"这不是已经修了吗"的时刻。

### B7 `sclet-analysis` 的表格断行 · `noise`（2026-10-20 关闭：补回表头与空行）
`inst/skills/sclet-analysis/SKILL.md` 99–102 行：四行表格行落在两段正文之后，
渲染不成表格。
- 回访触发：下次改这个文件时顺手修。

### B8 旧对象上的 `.dimred` 没有迁移 · `noise`（won't fix：旧对象重跑即可，不写迁移代码）
新代码不再产生 `.dimred`，但旧 `saveRDS` 的对象里还留着。载入旧 fixture 时可能看到
`reducedDimNames` 多一项。
- 回访触发：复用到 2026-10-19 之前保存的对象时。

### B9 载入期噪声 · `noise`（won't fix：来自 SeuratObject/alabaster 的 S4 类重名，不在本包控制内）
`library(sclet)` 之后首次用到 enrichment 会打印 `Loading required namespace: enrichit`，
以及 `Found more than one class "package_version"`（SeuratObject vs alabaster.base）。
不影响结果，但污染脚本日志，也让人以为是错误。
- 回访触发：做批量运行时。

### B10 `check_qc` 不留分析记录 · `report`（2026-10-20 关闭：M3 渲染器的「Executed steps」）
只读动作返回一个值，账本里没有对应记录；今天补的执行记录 `params$steps` 是它唯一的痕迹。
"计划里跑过 QC"这件事在账本里无法独立查到。
- 回访触发：报告需要写"做过哪些检查"时。

### B11 `observed` 表达不了"对象结构事实" · `report`（2026-10-20 关闭：写进 skill，不改阶梯）
写报告时发现：一条不带 `evidence_refs` 的结构事实（"对象有 11,769 个细胞"）会被审计
降级为 `hypothesis`——`observed` 要求"事实在对象上"，但审计只认可解析的证据 id，而
"对象形状"没有对应证据节点。M1 的做法是把这类事实放进报告的「方法与参数」正文，不当作
finding。若要让结构事实以 `observed` 入账，需要一条对象状态证据节点，或允许 `observed`
绑定状态记录 id。
- 证据：`/tmp/sclet-agentrun/100-claim-probe.R`，`observed` + 无引用 → `derived=hypothesis`，
  `rule=no_prose_reference`。
- M3 后：报告层不再需要它——结构事实进「执行溯源 / 方法与参数」区（描述性，不评级），
  只有带证据的结论才进 findings。真正的 `observed` 入账仍需设计（对象状态证据节点）。
- 回访触发：有人确实需要把"对象有 N 个细胞"作为 observed finding 入账时。

### B12 审计与写入对"未知证据 id"行为不一致 · `report`（2026-10-20 关闭：审计新增 `unresolved_evidence_refs` 标志）
`sclet_ai_audit_result_claims()` 把未知 id 静默降级为 `hypothesis`（理由写
`unknown or incomplete evidence id(s)`），而 `RecordAIResult()` 在同一情形直接拒绝。
只调审计的调用方会以为"等级被校正"，实际是引用写错了。
- 证据：`100-claim-probe.R`（写错 `..._kegg_entrez` → 降为 hypothesis）；
  `102-record-probe.R`（同形状经 `RecordAIResult` → `REFUSED: evidence ref not valid`）。
- 回访触发：下一次有人只用审计 API 做校验时。

### B13 账本默认丢 artifacts，读回自己的结果会静默为空 · `noise`（2026-10-20 关闭：写进 GetAnalysisLedger 文档 + driver skill）
`RenderAIReport()` 内部固定 `include_artifacts = TRUE`；任何读回自己写的 AI 结果的代码都必须显式传。
`GetAnalysisLedger(detail = "full")` 默认 `include_artifacts = FALSE`，所以刚记入的
AI 报告的 `artifacts$findings` 读回来是 `NULL`，`length(...)` 为 0 且不报错（M1 生成脚本
第一次就打印了 `recorded findings: 0`）。建议：要么文档写明，要么在 detail = "full" 下
默认带上 artifacts 的元数据。
- 回访触发：任何"读回来怎么是空的"时刻。

### B14 没有报告渲染层 · `product`（2026-10-20 关闭：`RenderAIReport()`）
report contract（`.dev/ai-product-roadmap.md` §3.3）里的 Analysis Report 目前只以
`sclet_ai_result` 记录存在，包内没有把它渲染成可读产物的函数；M1 的 markdown 由驱动脚本
手工拼装。若报告要作为产品出口，需要 `RenderAIReport()` 之类的一层（输入 = 记录 id +
对象，输出 = markdown/html），否则每个驱动者都会各写一份渲染器。
- 回访触发：M2 收尾前决定。

### B15 两个证据访问器形状不一致 · `noise`（2026-10-20 关闭：写进 driver skill）
`sclet_ai_evidence_get_all()` 返回裸节点（`$values` 在顶层），账本的
`state_records$ai_evidence[[id]]` 包在 `$summary` 里。取错会静默得到 `NULL`——M2 生成脚本
因此写出过一条空数字的 finding，被复验拦下。建议：给裸节点补一个 `$summary` 别名，或在
`sclet_ai_evidence_get_all()` 文档里写明形状。
- 证据：`/tmp/sclet-agentrun/220-m2-report.R` 的修复注释；NEWS 当日条目末段。
- M3 后：`RenderAIReport()` 与复验脚本统一用账本形式（`state_records$ai_evidence[[id]]$summary$values`），
  并在 `sclet_ai_evidence_get_all()` 的注释里写明它返回的是**summary 扁平化**后的节点。
- 回访触发：下次有人取证据节点的 values 时（大概率还会踩）。

### B16 scVI 全量对象补跑（43,095 细胞） · `product`
M2 的 scVI 只在 9,000 细胞子集上跑（2,878s 含首次 env 构建）。env 已建好，全量对象随时可跑
（CPU 上数小时量级）。跑完把 scVI 行并入 `notes/m2-report-kang.md` 的路线表，并重跑
`compare_integration_routes`（会得到 4 条路线的新证据节点）。
- 证据：`/tmp/sclet-agentrun/211-m2-scvi.R`（子集脚本，改 keep 的每组上限即可全量）。
- 命令：在 `m2-final.rds` 上 `RunIntegration(method = "scVI", batch = "batch", name = "scvi")`
  再 `sclet_ai_record_route_metrics()`；env 已按 1.0.2 建好（M9 顺带重建了 cellrank env）。
- 回访触发：需要一个覆盖全部 43,095 细胞的第三条路线时。

### B17 对比 level 没有在上下文里表示 · `claim`（2026-10-21 关闭：`contrast_levels`）
M12-a 的 12 次同树采样里唯一的失败，也是 `plan_knowledge` 桶第一条真实记录：

```
contrast_invalid: ident.1/ident.2 must be levels of 'condition': ctrl, stim
```

根因不是校验：规划提示词把 group 型参数一律指向 `capabilities$identity_levels$codes`
（**聚类身份**），而 `run_de_test(group = "condition")` 要的是 colData 列的 levels，
这个集合在上下文里**没有表示**。指令因此指向了唯一读不到答案的地方。
- 修：`capabilities$contrast_levels`（新，≤12 level 给具体值，超过只报数量并置
  `levels_available=FALSE`，让「隐藏了」与「没有」可区分）；两处提示词改成分情况；
  `contrast_invalid` 报错加 `(you wrote: X)` 与 `fix:`；`sclet-analysis` 技能写清来源，
  并给出症状「报错里的 X 你在上下文没见过 = 你编的」。
- pin：`test-ai-plan-error-guidance.R`（41）、`test-ai-skills.R`（68）。
- 证据：`notes/m12-reliability-record.md` 第 14 条失败；`results/m12a-batch-5947e4b.jsonl`。
- 回访触发：下一次出现「报错说对了、但模型手里没有那个信息」的形状时——同类问题不止这一处。

## 维护约定

- 新增条目只写三件事：现象 + 证据位置 + 回访触发条件。
- 修掉的条目移到「已修」并写明 pin 测试文件与断言，不删原文。
- 一次里程碑收尾时过一遍台账，只做与下个里程碑相关的条目。

## M12 → M13 移交（2026-10-21）

M12 的验收物有两处没做完，**性质不同，处置也不同**。都写在这里，不等同遗忘。

### B18 D3（阶段递进）没有机读实现 · `product`
M12-b 的四维判据里，D1/D2/D4 都有能从账本读出的实现，**只有 D3 没有**。它的定义是
「本轮计划是否回应了上轮的 warnings/limitations 并据此改变」，而这需要**两轮计划
同时在场**才能计算；`analysis_story$data_support` 处理的是单轮上下文。
- 现状：`sclet-analysis` 技能写成了模型可读的判据，`report$continue_blocked` 提供了
  「上轮没过自检就别开下一轮」的门槛，但**「这轮因为上轮说了什么而改变了什么」不是可算的数**。
- 证据：`notes/m12-plan-quality-report.md` §6.1；`.dev/spec-m12-*` §13.2 偏差一。
- 回访触发：M13 开题时决定——或者实现「两轮 diff」判据，或者明确 D3 只作为技能层要求，
  不进统计。**不许既不实现也不声明。**

### B19 M12-b 的「人工标高计划 vs agent 计划」双栏没做 · `product`
§4.4 原定的第二份验收物：同一数据、同一目标，人工写的参照计划与 agent 计划并列，
按四维逐条判定并说明 agent 哪里多做了什么/漏了什么/选错了什么。它需要**一次在线调用**，
被归到 M12-a，而 M12-a 只完成了成功率、区间与失败形状分类。
- 现状：没有参照计划，所以**「计划变好了」这个主张目前只有间接证据**
  （`data_support` 让 D2/D4 从不可算变成可算；六个对象上逐条核对无一条建议已做过的事）。
- 证据：`notes/m12-plan-quality-report.md` §7。
- 回访触发：M13 规划时决定是补做，还是接受「六题 + 题库」作为计划质量的验收口径。

### 一条非缺陷的澄清
`data_support$supports` 从不「批准」任何动作。它报告，`ValidateAIPlan()` 与 action
prerequisites 仍是权威。`supported = TRUE` 不意味着动作能跑——曾担心这会造成第二套 gate，
复查后确认：每个 `reason` 都复用既有 gate 名，并有 pin 断言与 action prerequisites 一致。
**这条要留给后人，不要再审一遍。**

## M13 产出与移交（2026-10-21）

### B20 `unexplored` 的建议大多没有进入推理 · `claim`（2026-10-21 修复，见文末）
M13-c 实测：实验组 6 次里 2 次规划了 `run_decontx`（对照组 0/6），
但**未采纳的 4 次，rationale 里一次都没提到 ambient**。
所以它们不是 spec §5.2 里「读到了但有理由地拒绝」（那不算缺陷），
而是**建议在上下文里、却没进入推理**。
- 这与 M12 修的 topic 选择问题同类：信息有了，但没被捡起来。
- 可能方向：把高优先级建议提到提示词显眼处；或要求 rationale 逐条回应 `unexplored`
  （更强，但要防模型为洗白而编理由）。
- 证据：`notes/m13-data-support-adoption.md` §4；
  `sclet-benchmark-ai/results/m13c_data_support_adoption.jsonl`。
- 回访触发：下一轮动提示词时，先解决这条，否则 `data_support` 的收益到不了产品。

### B21 采纳了动作却没有理由 · `report`（未修）
M13-c 的 t6：规划了 `run_decontx`，但 rationale 里没有任何关于 ambient 的说明。
动作对了，理由缺失。按可靠性定义（失败必须显性）的反向要求——
**做对了也要能说出来为什么**，否则读者无法判断这是判断还是巧合。
- 建议：`run_decontx` 这类「改变后续解读前提」的动作，要求 rationale 有交代。
- 证据：同上 §4 的表格。


### B20 修复（2026-10-21 晚，同日）
根因（读完整条 prompt 确认）：**规划提示词没有一行提到 `data_support` 或 `unexplored`**。
数据进了 context，指令从未跟上——所以建议像谣言而不是清单。

修法两层：
1. **响应要求**（`sclet_ai_unexplored_prompt_line()`，两条 prompt 都注入）：每条建议
   必须被规划、或在 rationale 里**点名**拒绝。不用「可以考虑」这种弱形式——
   那正是会被静默忽略的建议。拒绝是合法的（unexplored 是数据推断，goal 是用户意图），
   但必须说出口。
2. **可判定**（D3 新判据）：plan 快照携带当时的 `unexplored_suggestions`，
   `round_progression` 新增 `n_unexplored_planned / declined / unmentioned` +
   `unmentioned_suggestions`。点名判定用「rationale 含动作名去 `run_` 前缀的子串」——
   这一段不可洗白：拒绝 `run_decontx` 而不写 "decont" 是不可能的。

在线验证（修复前后各 6 次，同 fixture 同 goal）：
- adoption 2/6 → **3/6**；
- **采纳的 3 次全部解释了理由**（修复前 2 次采纳里 1 次不说理由 = B21 的一半）；
- **沉默忽略从 4 次降到 2 次**（t1/t2/t4 → t1/t2/t4 中 t4 变为提及……实测 t1/t2/t4 中
  t4 仍沉默）。

诚实说明：**adoption 没有显著变化**（p 仍不显著，样本太小），
但「未提及」从 4/6 降到 2/6，且采纳质量（说明理由）从 1/2 升到 3/3。
指令起作用的部分是**质量**而非**数量**——这与「建议是否该被采纳取决于 goal」的
设计一致：不该强求采纳率 100%。

- pin：`test-ai-skills.R`（76，新增 prompt 两条）、`test-ai-round-progression.R`（72，新增判据 5 组）。
- 遗留：t1/t2 仍沉默。下一步要么在报告层把 `unmentioned_suggestions` 打印出来
  （让读者看见这次忽略），要么在 `RenderAIReport()` 的自检区加一条。
  在此之前 B20 状态改为「已修（判定层），提示层遗留」。

### B20 报告层补完（2026-10-21 深夜，同日）
提示层要求 + 判定层计数之后，读者仍然看不见沉默——所以最后一步：
`RenderAIReport()` 的 Verification 区新增「Data suggestions」行，**从账本渲染**：
`n suggested / n executed / n not mentioned`，未提及的逐个点名，并写明
"read the analysis with that in mind"。快照随执行记录持久化
（`ai_execution.params$unexplored_suggestions`），否则执行完成后
「规划前它是不是 unexplored」不可回答。
- 顺带修掉一个**指纹自引用缺陷**：`sclet_ai_plan_fingerprint()` 把 `$validation`
  哈希进去，而 validation 又携带指纹——同一 plan 在挂上 validation 前后哈希出
  两个值，`ExecuteAIPlan()` 用 `sclet_ai_stale_plan` 拒绝一个刚刚通过校验的计划
  （端到端脚本实测）。修法：哈希时剔除 `$validation`，plan 的身份是它的
  task/actions/params/metadata。
- pin：`test-ai-round-progression.R`（79，新增报告区 2 组 + 指纹稳定性 1 组）。
- B20 状态：**已修（提示层 + 判定层 + 报告层）**。遗留只有一点：
  报告打印沉默，但不阻断——是否升级为阻断属产品判断，未定。
### M13-c 的样本量不足以定论（不是缺陷，是事实）
0/6 vs 2/6，Fisher p = 0.455。方向一致但**无法与偶然区分**。
要下结论需要更多次或更强的设计。**不要把这组数字引用成「提升了 33%」。**
- 证据：`notes/m13-data-support-adoption.md` §3。

## 可靠性复测（2026-10-22 晚，冻结树 706b6e6）

M12-a 的 12 次采样之后又落了 26 个提交，其中至少 3 个直接改规划路径
（`90191d7` 计划对着实际执行的 registry、`b96c09f` 不再把聚类发布成对比列、
`2cd70ea` 确认令牌绑定到代码）。所以旧数字不再代表当前树，重测。

**方法上的两个修正（都是这次踩出来的）：**

1. **用安装包而不是 `load_all`**。第一次重跑仍用源码树，用户在 17:33 提交
   `706b6e6`，正好落进采样窗口 → 12 次 trial 又跨了 4 个 commit，整批作废。
   改用 `git worktree` 检出固定 commit + `R CMD INSTALL`，之后 HEAD 怎么动都不影响
   被测对象。**这是唯一可靠的冻结方式**，`git status --porcelain` 干净不代表 HEAD 没动。
2. **监控要查 HEAD，不只查工作区**。我前两次都只看了 `git status`，所以没发现污染。

**结果**：

| 批次 | trial | 完成 | 比率 | Wilson 95% |
|---|---|---|---|---|
| M12-a（`5947e4b`） | 12 | 11 | 91.7% | [64.6%, 98.5%] |
| **本次（`706b6e6`，安装包）** | 12 | **12** | **100%** | [75.8%, 100%] |
| 两批合并 | 24 | 23 | 95.8% | [79.8%, 99.3%] |

耗时 mean 622 s（384–773 s）。唯一失败仍出现在 M12-a 那批（`execute_failed`）。

**怎么读**：区间下沿 79.8%，可以负责任地说**「同一 goal 在当前树上至少八成能一次跑完」**。
但不能区分 7 成与 9 成——那需要 n ≥ 62。**12/12 不是「零失败」的证明**，
它只把下沿从 64.6% 推到 75.8%。

**下一步（未做）**：要收窄到能区分 7/9，需再跑约 40 次 ≈ 7 小时机时 + 约 120 次计费调用。
是否值得，取决于这个数字要用来做什么。

## 缺口复核（2026-10-24）

见 `.dev/gap-review-2026-10-24.md`。三条里两条当场修掉：

### B22 AI 工具结果绕过隐私层（audit F7） · `claim` · **已修**
`sclet_ai_call()` 只清洗初始 context，工具 handler 的返回值原样进模型。
越界探针确认泄漏真实存在（`summary$barcode` / `summary$patient_id` 经
`get_ledger(detail = "full")` 原样返回）。
- 修：`sclet_ai_tool()` 统一包 `sclet_ai_wrap_tool_handler()`，保留 handler
  原签名（`aisdk::tool()` 从 formals 推 schema，`function(...)` 会让空 schema
  工具报 `z_object requires at least one property`，实测踩到）。
  `sclet.ai.enforce_privacy = FALSE` 保留逃生口。
- 允许清单加 `active` / `n_commands` / `last_command`（命令史溯源，与已放行的
  `method`/`software` 同类），否则 `get_status` 被清成空壳。
- pin：`test-ai-integration.R`（哨兵 + 合法数值存活 + 逃生口）。

### B23 覆盖表与 registry 脱钩（audit F1 第三次复发） · `claim` · **已修**
`sclet-benchmark-ai/docs/action-coverage.md` 停在 32，registry 已 46。
- 修：新增 `R/actions/registry_snapshot_check.R`，**直接核对表本身**（不是核对
  一份快照 —— 中途写过 CSV 快照随即删掉，第二份真相是第二个会忘刷新的东西）。
  缺行/多行都非零退出，正向 0 / 反向 1 均实测。表补 14 行，新 action 如实标
  `none` / `unit-pinned`。
- 回访触发：registry 变更时必须同 commit 改表。

### B24 46 个 action 的真实执行跑分 · `product` · **未做**
需在线计费调用（约 120 次、7 小时机时量级）。覆盖表已把 14 个新 action
如实标 `none`，不假装测过。

### 复核后撤回两条初判
- 「gene-set scoring 只在 mock 下测过」：错。`test-ai-registry-mainlines.R:288`
  已有真实 UCell handler 测试（`skip_if_not_installed`，本机装了会真跑）。
- 「registry 是 40」：错，是 46（record-only 里程碑 `2c7cdfd` 又加 6 个）。
  两次都是只 grep 局部就下结论，记录下来提醒：**数 registry 要用
  `AIDefaultExecutionRegistry(sce, include = "all")` 现算，不要 grep 源码**。

### B25 `scletAI()` 入口的第一笔在线实测 · `claim` · **2026-10-24 已修（验收）**
`scletAI()` 此前只有 `\dontrun{}` 示例。`sclet-benchmark-ai/R/actions/scletai_smoke.R`
在 pbmc3k 上跑同一 goal 4 次（`"cluster the cells and find markers"`，约 4 次
provider 调用/次）：
- **2 次 completed**：6/6 steps、`success_assessment` 5/5 criteria met、报告自检
  `verification_passed = TRUE`，74.1 s / 56.9 s；
- **2 次 invalid_plan**：入口正确短路，0 步执行、verification 如实 FALSE——
  **拒绝路径跟执行路径一样属于验收范围**，两次都是 7-action plan（含目录外
  action，与 M12 已知可靠性分布一致）。
- 验收脚本自己两条断言 bug（`led$state_records` vs `led$analyses` 的路径、
  `detail="summary"` 会裁掉 `params$steps`）修复后留下 ok=false 的历史记录，
  按 repo 规矩**不删、re-grade**：纠正后的断言在 invalid 样本（判 false 对）
  与 mock 的 completed 分支（`summary$n_actions` 比对通过）上都有物证。
- pin：`results/scletai_smoke.jsonl` 4 条 + `R/actions/scletai_smoke.R` 头部注释。

### B26 46 个 action 的真实执行跑分 · `product` · **仍未做（明说不做本轮）**
需要 ~120 次计费调用、约 7 小时机时（前节测算）。本轮只做了最小入口验收
（B25）。覆盖表 14 个新 action 已如实标 `none`，**不要把 scletAI smoke 引用成
"registry 全量已验"**——它验的是入口与 5 个默认组的闭环，不是 46 个 action。

## P6 空间与多模态（2026-10-24 执行）

规划 `.dev/spec-p6-spatial-multimodal.md`（rev 3）、审核 `.dev/review-p6-spatial-multimodal.md`。

### B27 两个空间 callee 的 feature contract 本就不可调和 · `claim` · **已修**
`RunSpatialColocalization`/`RunSpatialNiche` 断言 features ∈ colData，而 SVP 的
`runGLOBALBV`/`runLISA` 都是 `x[features, , drop = FALSE]` 索引 **assay 行** ——
colData 列（反卷积比例，第一使用场景）100% 失败。
- 修：`sclet_spatial_svp_input()` 两路——基因走 SVP 原生；数值 colData 列提升为
  **独立** wrapper SpatialExperiment。三条硬约束（都是静默失败，实测得出）：
  assay 必须叫 `logcounts`；必须带坐标；**必须保留 `sample_id`**（丢了多切片对象
  静默退化成单样本）。
- pin：`test-spatial.R`（9 组，含三条硬约束各自的反向断言）。

### B28 niche 的 `feature=` 单数写法从未生效 · `claim` · **已修**
`runLISA` 形参是 `features`（复数）。旧代码传 `feature = feat`，无匹配形参 →
落进 `...` 被忽略 → **每次做的都是全 feature LISA**，而不是用户点名的那一个。
不报错、返回完整结果，所以活了下来。
- 修：传 `features = features`（一次调用测一组），结果一并存进记录供核对。
- pin：`test-spatial.R` 的 "niche tests the feature the caller named"。

### B29 SVP 的 kNN 硬下限 600 · `report` · **已修（具名 gate）**
`.build.knn.adj` 里 `knn.k.use = 600` 写死，spot < 600 时 `findKNN` 抛
`'i' and 'j' must be positive`。是 SVP 的坑，不是本包的，且传 `k` 救不了。
- 修：默认 `weight.method = "voronoi"`；显式 knn 且 spot 不足时报具名
  `spots_below_knn_floor` 并说明下限。
- 回访触发：**SVP 修掉这个默认值后可以放宽**；判断方法是看它的 `.build.knn.adj`
  是否还硬编码 600。

### B30 cell2location 环境【从来就建不起来】· `claim` · **已修（四层故障）**
1. 旧 pin 永远无法解析：cell2location 0.1.5 要求 `scvi-tools>=1.3.0`（pin 是 1.2.2），
   而 scvi-tools 1.3+ 要 `anndata>=0.11`（pin 是 0.10.7）→ `ResolutionImpossible`。
2. 能解析的组合建成了但**导入即死**：`No module named 'lamindb'`（scvi-tools 1.3.1
   在 `_custom_dataloders.py` 模块级 import，而 lamindb 不在 cell2location 的
   requires_dist 里）。
3. 补 lamindb 后：`No module named 'tiledbsoma'`（同文件 TileDBDataModule）。
4. 补 tiledbsoma 后：`cannot import name 'deep_getattr'`——**pyro 1.9.2 删了这个
   函数，而 cell2location 还在 import，必须钉 pyro 1.9.1**。
- 可用组合（已验证 import 成功）：py3.10 / scanpy 1.11.4 / anndata 0.11.4 /
  numpy 1.26.4 / pandas 2.2.2 / scvi-tools 1.3.1 / cell2location 0.1.5 /
  lamindb 2.12.1 / tiledbsoma 2.3.0 / **pyro-ppl 1.9.1**。
- 教训：**「构建成功」不等于「能用」**。四层故障全部只在 import 时暴露，而
  `sclet_env_path(create=TRUE)` 只报构建成功。以后新增 Python env，
  验收标准必须是**真的 import 一次**。
- 顺带更正：`sclet_gpu_env` 的清单里**本来就有** cell2location（`R/basilisk.R:47`），
  磁盘上也装了它，但它 import 死在同一个 pyro 冲突上。spec rev2 曾写「GPU env 里
  没有 c2l」——错的，rev3 已改。

### B31 六个 read-only action 首跑 · `claim` · **部分完成**
`check_multimodal_readiness` 现在能在**同一轮 plan 里**真实执行（register →
readiness），此前它只可能是拒绝：没有任何东西会创建它要读的记录。
- 修：新增 `run_multimodal_registration`（登记 ≠ 分析，description 第一句写明），
  并让 readiness 的 gate 读 `planned$state_records`——验证先于执行，不读计划就
  必然拒绝，与 M12 的 identity gate 是同一类缺陷。
- pin：`test-ai-spatial-actions-p6.R` 的两步链。
- **未做**：`summarize_*` / `compare_*` 四个仍未真实执行（compare 需要 ≥2 条
  同类记录才有意义；单条不许强凑，见 spec non-goals 3）。

### B32 三处「读错字段路径」的静默错误 · `claim` · **已修**
写 action handler 时连续踩了三次同一个形状：读 `record$n_features` 而字段在
`record$summary$n_features`；读 `record$artifacts$features_promoted`；
multimodal 的 `n_features` 在 `artifacts` 而非 `summary`。三次都得到
**NA 或 0 而不是报错**。
- 修：逐处改正并注释字段位置。
- pin：`test-ai-spatial-actions-p6.R` 断言 `n_features == 2` / `== 5L`、
  `features_promoted` is TRUE——这些断言在读错路径时会红。
- 教训：evidence 节点里出现 `NA` 或 `0` 时，先怀疑**读错了位置**，
  而不是数据没有。

### B33 code review 查出的五个自查缺陷 · `claim` · **已修**
P6 交付前做了一次 code review，五个缺陷全是本轮自己引入的：
1. **证据数字与来源不符**：多模态注册把所有模态的 feature 数**求和**写进一个
   source 指向第一条记录的节点（ADT 5 + ATAC 7 → 节点说 12，来源记录只有 5）。
   现改为**每个模态一条节点**，各自命名与 source；不设汇总节点——跨模态的总和
   不属于任何单条记录，没有诚实的来源可引。
2. **一条永远跑不通的分支**：普通 SCE + `spatial` reduction 被包装后交给 SVP，
   但 `.check_coords` 只认 `reduction.used` 里点名的 reduction，而本调用从不传它。
   删掉该分支，同时删掉坐标 helper 里喂养它的 `reducedDim` 回退。
3. **混合特征集报空消息**：一基因 + 一 colData 列时 `unknown` 为空，消息变成
   `...:  .` 且 `sprintf` 报 unused arguments。现在明说各有几个。
4. **gate 放行三类不可能的特征集**：混合来源 / 不存在的名字 / 非数值列全部拖到
   handler 才失败，白花一轮规划。现在 validation 阶段就具名拒绝。
5. **`weight_method` 只有 SVP 的拼写能到**：下划线写法落进 `...`，在 SVP 里
   无匹配形参而被丢弃——不报错，voronoi 照跑。现提升为正式形参，两种拼写都
   进 resolver，非法值拒绝。
顺带：空 features 提前拒绝；niche 不再把 LISA 表存进记录。

**教训**：`for` 循环里调 `sclet_ai_record_mainline_evidence()` **必须接返回值**
（它返回更新后的对象）；不接则一条节点都没写入，而步骤会以
`missing output state(s) for ai_evidence: any` 失败——这个失败信息指的是
「证据没写入」而不是「循环写错了」，我第一次就是为此多花了一轮。

### B34 kNN 路径从未工作过，而我的「已验证」是假绿 · `claim` · **已修**
`weight.method = "knn"` 在**任何** spot 数下都失败（200/650/700/800 实测，
`k=10` 与默认 600 一样失败），报 `'i' and 'j' must be positive`。
- 错误消息指向邻居数，所以我第一次诊断成「SVP 的 `knn.k.use=600` 硬下限」，
  并据此加了 `spots_below_knn_floor` 守卫 —— **守卫本身没错，但不是根因**。
- 真正原因：SVP 的 `.build.knn.adj()` 用 `rownames(coords)` 给邻居矩阵命名，
  而 `spatialCoords()` 返回的矩阵**没有 rownames**。所以任何尺寸都失败。
- 修：`sclet_spatial_coords()` 用 `colnames(sce)` 补上 rownames（一行）。
- pin：`test-spatial.R` 断言 knn 在 650 spot 上跑出**有限**的 Lee 矩阵，
  不只是「没报错」。

**我的测量错误（值得单独记）**：上一轮我说「knn 在 800 spot 上验证通过」是错的
——那次跑的时候 `weight_method` 还没被正确传到 SVP，实际跑的是 voronoi，
所以看到 green。**一个没被证明生效的参数，它的成功结果不能当作证据**。
这与仓库已有的「断言产物、不要断言打印的消息」是同一类教训，我又犯了一次。

### B35 两个导出分析在 AI 层不可达 · `claim` · **已修（2026-10-25）**
扫「每个 `Run*` 函数有没有 action」时找到三个，其中一个是误判：
- **`RunGRN` 是别名**：`method="SCENIC"` 时直接转发给 `RunSCENIC`，已被
  `run_scenic` 覆盖。**不能再给它一个 action**，否则同一对象会被算两遍。
- **`RunDiffusionMap`** 返回 SCE、写 `DM` reduction，但 dimred 组只有 PCA/UMAP。
  已接入 `run_diffusion_map`（driver-only：用不用扩散映射是用户的建模选择）。
  **无 evidence 节点**——callee 只写 command 日志、不写 state 记录，没有可引用的
  东西。这一点写进了 output_schema 的 note，不假装有证据。
- **`RunKEGG`** 下载 ~370 条通路 → ENTREZ 转 SYMBOL → 委托 `RunGeneSetScoring`。
  已接入 `run_kegg_scoring`（geneset 组；driver-only，物种代码无法从对象推断）。

接入时踩的两个坑（都属于「失败信息指错方向」）：
1. **`RunKEGG` 返回 `list(sce=, markers=)` 不是 SCE** —— 与当初 `run_milo`
   的 `no metadata method for class list` 完全同形。handler 显式解 `$sce`，
   pin 断言 round 完成且对象是真 SCE。
2. **evidence 字段不能叫 `n_pathways`** —— 隐私层的 deny 名单含子串 `path`
   （本地文件路径），所以 `n_pathways` / `pathway_count` 一律被当成私有值拒绝，
   报 `evidence$values contains unbounded or private values`——既不说哪个字段，
   也不说为什么。改成 `n_sets`。
- 顺带实测：**`RunKEGG` 在基因数少于最大通路（1589）的对象上必然失败**，
  因为 UCell 的 `maxRank` 不能超过矩阵行数。action 通过 `...` 传 `maxRank=5000`
  （callee 没有这个形参），这是让它在 2000 基因对象上可用的唯一办法。

### B36 审计后清理（2026-10-25）：spec 从未执行 + 六处死回退 + 防御性 tryCatch
本轮不是功能扩展，是清理 audit 报告里的结构性欠账：
1. **`stop_conditions` 真正执行了**（此前只被验证、被记录，但执行引擎从不评估）。
   触发即 `status = "stopped_by_condition"`，后续 step 不执行。第一版实现又沉默失效
   三次：`normalize` 的默认 `exists` 不在 `compare_criterion` 里、reason 拼接器在
   exists 分支引用了未定义的 `observed`、把「引用的 step 没跑」误当「条件为真」。
   pin 在 `test-ai-stop-conditions.R`。
2. **六处 `requireNamespace("digest")` 全删**（digest 是 Imports 硬依赖）。
   其中两处（`cci_`、`milo_`）在无 digest 时**直接用原始 payload 当 id**——
   `cci_0.1,0.2,0.3`，隐私层声称只出编码，这里漏原值。虽永远不会运行到，但只留下
   假安全。`sclet_ai_dependency_hash` 里的自制哈希（charToRaw 再截断）随它宿主函数
   一起删。
3. **`AIAction()` 里 `requires_confirmation` 从 `returns` 推导**（mutates_object 本就
   这样：NULL 时按 `identical(returns, "sce")`）。51 个动作三个字段 0 例外.sync，
   删掉约 100 行样板。现在写错一个字段的矛盾状态（如「会改对象但不要确认」）
   根本不可能存在。
4. **14 处硬编码 type 的 `tryCatch(..., error = function(e) list())` 删**——
   `sclet_get_state_records()` 只在 type 参数非法时报错（那是 CHOICE 层的静态
   字符串，拼错就是编程错）。留着意味着「type 拼错 = 安静当没有记录」。
   保留 3 处真的 fallback（type 是变量）。
5. **五个死函数删除**：`sclet_ai_data_support_gate_for` /
   `sclet_ai_dependency_hash` / `sclet_ai_design_confirmation_roles` /
   `sclet_ai_multimodal_kinds` / `sclet_ai_tool_description`。严格 grep（含动态
   引用）零调用点。
6. **`sclet_ai_planned_state_records` 加不变量测试**——cross-type 特例
   （run_fate_analysis 记 trajectory/cellfate）没法自动推导，索性不重写为开关表，
   而加一条 `test-ai-planned-state-records.R`：凡是 handler 写 state 的 action
   在计划侧都有承诺，加 action 忘了同步会自动红。

教训：spec 写了没人检验 = 不存在 spec；fallback 写了没人跑 = 虚假的安全感；
字段能推导 = 每个手写字段都是出错的机会。审计真正值钱的产出是删掉的东西。

### B37 stop_conditions 的二次检查（2026-10-25 下午）：三个漏接的消费方
上一轮把 `stop_conditions` 做成真的执行了，但「执行」只是第一步——它必须一路传到
读者手里才算完。这一轮查出**三个漏接**：
1. **ledger 丢字段**：`sclet_ai_record_execution()` 用白名单重建 `params$steps`，
   没带 `stopped_by_condition` / `stopped_reason`。结果 ledger 里
   `summary$status = "stopped_by_condition"` 但**触发的那一步看起来是普通的
   `completed`**，读者无法知道为什么没有下一步。已补两个字段。
2. **报告不呈现**：`sclet_ai_report_steps()` 只渲染 status 列。停止的步骤显示
   `completed`（它确实是），表就此少一行而无任何说明。现在表下加一段
   `**Stopped by condition.** The round ended after step s1; later steps did not run.`
   + 具体原因。
3. **reason 文本误导**：`field = "reduction"` 触发时 reason 说 `"it completed"`——
   对任何 step 都成立，等于没说。现在分三种：有 field 说 field、无 field 说
   「产出了输出」、比较器条件说 `(observed X, check Y)`。
- pin：`test-ai-stop-conditions.R` 新增 3 组（ledger 字段、两种 reason 文本、
  criteria 与 stop 共存 + 报告渲染）。

**顺带的性能修正**：`sclet_ai_evaluate_stop_conditions()` 此前**每步都读一次
evidence ledger**（内部走 `GetAnalysisLedger()`），而多数 plan 只有 action_output
条件。改成只有存在 evidence 源条件时才读。

**这轮的教训**：一个字段「被写进结果对象」≠「被记录」≠「被渲染」≠「被读懂」。
四个环节各自有白名单/表头/措辞要改，漏一个读者就断在半路。上一轮我只做到第一环。

### B38 getter 合并的验证方法与一次无效对比（2026-10-26）
上一轮 review 说「五个 getter 未验证」。这轮补齐，并踩了一个方法论坑：

**错误做法**：`git stash` → 跑旧代码 → `git stash pop`。工作区干净时
`git stash` **不创建新 stash**，于是 `git stash pop` 弹出了别人遗留的
`stash@{0}`（`b1f5fd1`，一个旧里程碑），把工作区搞成 8 个冲突文件。
**而且两次跑的都是新代码**——那次对比完全无效。

**正确做法**：`git worktree add /tmp/sclet-old <旧commit>`，然后在两个
路径下各跑一次 `devtools::load_all(<path>)`。AGENTS.md 里其实记过
「用 worktree 冻结版本」这条（M12 可靠性复测那次），我没照做。

**结果**：五个 getter（velocity / scenic / cellchat / cellphonedb /
nichenet）× 15 个用例（无 id / 正确 id / typo id / element 提取）
**新旧逐行相同**。已固化成 pin（`test-state-refactor.R`）。

**顺带确认的事实**：`get_cellchat()` 无 id 时返回的 method 是 `"cellchat"`
（legacy analysis 的 method），不是 `"CellChat"`；只有显式给 id 才接受
state record。这不是 bug，是既有语义——但如果有人以为「无 id 拿 active
record」，会读错。pin 里写明了。

## 发版前审计登记（2026-11-27，计划 `.dev/plan-2026-11-validate-and-release-1.2.0.md` R3.5）

三条。F8 已修（2026-11-27）；**F4、F5/F6 于 2026-11-28 修复**（下面各条保留原始发现，再写修复与"仍不保证什么"）。

### F4 object fingerprint 不含数据，且只是 31 位加法校验和 · `claim`（2026-11-28 关闭）
原状：`GetAnalysisLedger(x)$fingerprint` 是对账本投影（去掉 `artifacts`、向量 `values`、`dataset$data`）
`serialize()` 之后做加权求和再 `%% 2147483647`——31 位，加法型，投影里没有表达矩阵。
2026-11-27 复测（`mockSCE(ncells = 40, ngenes = 30)`）：原对象、**打乱细胞顺序的副本**、**打乱 counts 列的副本**
三者 fingerprint 相同（`sclet-ai-0e527294`）；一个在对象 A 上 validate 的计划能在同状态的对象 B 上执行。

**修复**（`R/ai-context.R`）：
- `sclet_ai_fingerprint()` 改为 `digest::digest(xxhash64)`，格式 `sclet-ai-<16 hex>`（原 8 hex）。哈希前去掉
  序列化的 14 字节头——v2 头里带写入者的 R 版本，原实现同一状态在 R 4.4/4.5 下指纹不同。
  `digest` 已在 Imports，无 DESCRIPTION 改动。
- 新增 `sclet_ai_object_identity()`：dimnames 摘要（colnames + rownames）+ 主 assay（有 `counts` 用 `counts`，
  否则第一个）的**抽样、位置敏感**摘要。`dgCMatrix`：dim、`length(@x)`、`@x`/`@i` 各等距抽样至多
  200,000 个、`@p`（细胞数不超预算时全取）；稠密矩阵：等距抽样；其他类（DelayedArray / HDF5 / 其他稀疏类）
  **不读矩阵**，`data_digest = "unavailable: <class>"`，只靠 dim + dimnames。预算可用
  `options(sclet.ai.fingerprint_budget)` 调。
- 指纹 = hash(账本状态投影, 数据身份)。仍然**视图不变**（`include_artifacts`/`include_data` 不影响），
  写一条 record 仍然改变指纹（设计如此：上一轮计划随之被拒）。组成部分以 `ledger$fingerprint_basis`
  暴露（隐私层按 `fingerprint` 归为聚合字段，不被脱敏）。

**保证什么 / 不保证什么**：
- 保证（pin 过）：细胞顺序被打乱、counts 被打乱、细胞/基因被改名、抽样位置上改一个 count、换成同形状的另一份数据——
  指纹都会变；同一对象的拷贝、重复调用指纹相同；`ValidateAIPlan()` 在 B 上拒绝 A 的计划，
  `ExecuteAIPlan()` 拿 A 的 validation 在 B 上报 `sclet_ai_stale_plan`。
- **不保证**：这是**身份校验，不是防篡改封印**。巨大矩阵里**未被抽样的位置**上的单个改动不保证被发现
  （40M 非零的矩阵每个向量只看 0.5%；测试里用小预算钉住了这条限制）。磁盘/延迟矩阵不读数据。
  `colData` 的取值、降维坐标只有账本已经记录的那部分进指纹（设计列取值另有 `ai_design_confirmation` 的 value key）。
  账本里 `analysis_story$data_support` 的几个数据派生统计量碰巧也会随数据变，但不能依赖它。
- **兼容性**：旧版（8 hex）指纹永不匹配——升级前签发的 validation/plan 一律被当作过期拒绝，需重新 validate。
  `ConfirmAIDesignSemantics()` 记录里的 `object_fingerprint`（设计指纹）也走同一个哈希，**旧对象上的设计确认
  会失效，需重新确认**一次。`sclet_ai_profile_fingerprint()`（`R/ai-profile.R`）仍是旧 31 位校验和，未动。
- 测得开销（本机，`GetAnalysisLedger()`，R_LIBS_USER=~/Rlib）：mockSCE 300×400：104→117 ms（最小值；中位数 114→120）；
  稀疏 30000 基因 × 43000 细胞（38.7M 非零，`Matrix::rsparsematrix` 合成）：384→445–463 ms，
  其中数据身份本身约 **55–60 ms**（dimnames 约 17 ms，矩阵抽样摘要约 34 ms），低于 100 ms 目标。
  全量 `sum(@x)` 再多约 36 ms，没加。不缓存。
- pin：`tests/testthat/test-ai-object-fingerprint.R`（格式；拷贝相同；置换细胞/打乱 counts/改名/改抽样位置的单个
  count 都不同；小预算下未抽样位置不被发现的文档化限制；基础字段；延迟矩阵（1e5×1e5 的 `ConstantArray`）不被物化；
  视图不变 + 写 record 仍变；**端到端：A 上 validate 的计划在同状态但 counts 不同的 B 上被拒**；旧格式指纹被拒）。
  `test-ai-fingerprint-view-invariance.R` 未改，仍过。负对照：用 `assignInNamespace` 把
  `sclet_ai_object_identity` 换成空实现后，端到端等 8 个用例失败。
- 回访触发：要把指纹当作**防篡改**用时（需要全量/分块摘要，代价是读完整个矩阵）；或有 HDF5 后端用户需要
  数据级绑定（需要读文件头/校验和，而不是物化矩阵）。

### F5/F6 残留：由聚类派生的更粗标注仍会进入 `contrast_levels` · `claim`（2026-11-28 关闭）
原状：`sclet_ai_build_contrast_levels()` 只按**划分相同**排除聚类本身及其改名副本；**更粗**的派生标注
（把群 1、2 合并命名成 `cell_type`）照常列出 levels，进入脱敏后的载荷，且
`run_de_test(group = "cell_type")` 能通过验证。根因另一半：`sclet_ai_payload_scan()` 开头是
`invisible(object)`，`sclet_ai_tool()` 与 `sclet_ai_call()` 都传 `object = NULL`，扫描器只能按字段名和值形状判断，
看不到"这个字符串是什么"。

**修复 F5**（`R/ai-context.R`）：
- 排除"**被活动 identity 决定**"的列（每个 identity level 只落在该列的一个 level 里，即聚类的任意粗化，含相同划分）
  ——`sclet_ai_determined_by()`；两个护栏：单个 identity level 不决定任何东西；每细胞一个 level 的 identity 不会"决定"所有列。
- 排除 sclet 自己**记录为分析输出**的列：按 provenance 读 record 的 `artifacts` 里声明输出列的字段
  （`labels_col`/`pruned_labels_col`/`label_col`/`score_col`/`confidence_col`/`terminal_state_col`/
  `fate_probability_cols`/`pseudotime_col`/`columns`/`colData`）及 legacy analysis 的 `label_col`——
  `sclet_ai_analysis_output_columns()`；record 的 `inputs`（`sample_col`/`condition_col`…）从不读。
- **用户确认的设计列例外**：`ConfirmAIDesignSemantics()` 且确认仍有效（列取值没被改过）的列永远不被扣留——
  显式指定优先；这同时解决了"`condition` 恰好被聚类完全分开"的误伤。
- `contrast_levels$withheld`（列名字符向量，**保持原形**以兼容旧用例）+ 新增
  `withheld_detail`（`list(column, reason)` 的无名列表，reason 为 `"determined_by_active_identity"` / `"analysis_output"`）
  + 更新的 `guidance`（不是 `note`）：对被扣留列做 contrast 需先由用户确认为设计列。`levels` 仍是字符向量，
  `identity_levels` 仍匿名。

**修复 F6**：
- `sclet_ai_payload_scan()` 真正使用 object：`sclet_ai_result_labels(object)` = 活动 identity 的 levels ∪ 被扣留列的 levels，
  **减去**其余所有 colData 列（设计列，含已确认的）的 levels（集合差，设计 level 与标签同名时保持可见）；
  空串/NA 不算标签；**不设最小长度**（设最小长度会恰好放过单字母群名），**只做整串精确匹配**（无子串、不折叠大小写）。
  载荷里任何叶子字符串等于其一，就换成占位符 `[REDACTED_RESULT_LABEL]`（向量保形），脱敏信息写
  路径 + 规则 `result_label` + 个数，**不回显标签**；不需要用户 consent。
- 接线：`GetAIAgentPayload()` 传 object；`sclet_ai_call(..., object = NULL)` 新增可选参数，缺省取
  `attr(tools, "sclet_object")`（`sclet_ai_tool_registry(object)` 给返回的列表盖上 object，所以所有
  `tools = sclet_ai_tool_registry(object)` 的调用点不用改）；工具包装器经 `sclet_ai_bind_tool_object()` 拿到 object。
  没有 object（NULL）时行为与之前完全一致。读取标签出错时不阻断，在 policy `warnings` 里写明"筛查不可用"。
- pin：`tests/testthat/test-ai-derived-labels.R`（F5：更粗派生列被扣留且 levels 不在脱敏载荷里；真设计列仍列出；
  被聚类完全决定的设计列当且仅当确认才列出，改值后确认失效；真实 `RunKNNPredict` 写出的列按 provenance 扣留；
  record 的 inputs 不算输出；`determined_by` 的关系与护栏）与
  `tests/testthat/test-ai-privacy-result-labels.R`（F6：记录摘要里的哨兵标签在有 object 时被脱敏、无 object 时不变；
  设计 level 保留且集合差生效；`values`/`findings` 叶子；子串不脱敏；工具结果路径；`sclet_ai_call` 显式/经 registry；
  `GetAIAgentPayload`；已确认设计列即使是活动 identity 也可见；读取失败不阻断）。
  负对照（`assignInNamespace`）：关掉 `sclet_ai_result_labels` → F6 的 6 个用例（18 条断言）失败；
  换回旧的相同划分规则并关掉 provenance → F5 的 5 个用例（23 条断言）失败。
- **仍不保证**：(1) 验证层没改——`run_de_test(group = <被扣留列>)` 仍会通过验证（规划者看不到 levels，但猜得到就能过），
  而且 `contrast_invalid: ... must be levels of '<col>': <levels>` 错误信息（`R/ai-registry-annotation.R`）本身
  会把该列 levels 写进验证错误，若这些错误回到修复提示里就是一条泄露路径；(2) 标签只在**整串相等**时被拦，
  句子里夹带的标签（"cluster T_CELL_SECRET is..."）不在此规则内；(3) 扣留是"被 identity 决定"的启发式，
  按样本聚类使聚类与样本一一对应时，真实的 `Sample` 列会被误扣——用 `ConfirmAIDesignSemantics()` 确认即可恢复；
  (4) 自由文本字段（用户目标、报告）本来就不经此规则。
- 回访触发：验证层要拒绝"对被扣留列做 contrast"时；或有用户报告设计列被误扣。

### F8 残留：失败的那一轮仍可能 `verification_passed = TRUE` · `claim`（2026-11-27 关闭：R2.6）
`RunAIAnalysis()` 的 `verification_passed` / `continue_blocked` 只来自**报告**自检
（`rendered$status`），与执行是否干净无关；一个 step 失败、`completed_with_errors`、或「`completed` 但
零个 action 执行」的一轮，只要报告能渲染并通过引用自检，就返回 `verification_passed = TRUE`。
- 修复：新增 `sclet_ai_execution_problem()`（`R/ai-functions.R`）。执行 status 不是 `completed`、任一
  step 不是 `completed`、或没有任何 step 执行，都会让 `report$verification_passed = FALSE`，并设
  `report$execution_ok = FALSE` / `report$execution_problem`；`continue_blocked`（仍是 reason 字符串，
  非 NULL 即阻塞）写明 "execution did not complete cleanly: …"。`verification_status` 仍是**报告**自检的
  状态，不改义。`verify_before_continue = FALSE` 只关闭 `continue_blocked`，不改 `verification_passed`。
- pin：`tests/testthat/test-ai-verification-execution.R`（真实 schema key 的 mock execution：
  failed / completed_with_errors / stopped_by_condition / 零 step / 一个 step 非 completed；
  经 `RunAIAnalysis()` 的端到端；真实 handler 报错的一轮）。
- 回访触发：`stop_conditions` 触发（`stopped_by_condition`）现在**也**阻塞下一轮——它是设计上的提前
  结束，若有调用方认为这应当放行，在这里改。

## 1.2.0 前的验证与定论（2026-11-27）

### B18 D3（阶段递进）· `product` · **定论：只作为技能层要求，不进统计**
D3 的定义是“本轮计划是否回应了上轮的 warnings/limitations 并据此改变”，要同时拿到两轮的计划和报告才算得出来
（上一轮是 `ai_execution` 与 `ai_report` **两条**记录，见 AGENTS.md）。引擎的架构是“一个 plan 就是一轮，开下一轮是调用方的事”，
所以这个判据只能放在两轮之外的评审层，而不是 `ValidateAIPlan()` 里的门。决定：
- **不实现**两轮 diff 判据。理由：D4（冻结功能、对外发表）之后，没有新的使用者会读这个数；而一个不被任何门或报告读取的统计量，
  是又一个会静默过期的第二份真相。
- **声明**：D3 是 `sclet-analysis` 技能里写给模型的要求（回应上一轮的 warnings），`report$continue_blocked` 是唯一的机读门槛
  （现在也覆盖执行失败，见 R2.6）。验收口径里不再出现“D3 达标率”。
- 可逆：如果以后要把计划质量写成论文里的数，再实现两轮 diff；入口是 `notes/m12-plan-quality-report.md` §6.1。

### B19 / B20 / B21 / B26 · **被阻塞：需要在线调用（计费）**
这四项都要真实的模型调用。`R/harness.R::require_online_opt_in()` 要求 `DEEPSEEK_API_KEY` 与
`SCLET_RUN_ONLINE_TESTS=true`；此环境两者都没有设置，所以没有开始。不是遗忘，也不是跳过：
- B19：pbmc3k “cluster the cells and find markers” 的人工参照计划 vs agent 计划（一次在线调用 + 一份人工计划）。
- B20/B21：`run_decontx` 的 rationale 要回应 ambient（先改技能，再按 M13-c 设置复测，约 12 次调用）。
- B26：计费抽样跑分（只抽离线跑不出来的部分：选 action、写参数、多轮衔接）。
- 回访触发：维护者设置 key 并确认计费之后。离线部分（B-1，25/54）已完成，见 `sclet-benchmark-ai/docs/action-coverage.md`。

### B39 三个“验证通过、步骤却跑不动”的门 · `claim` · **已修（d39dcd4）**
离线执行跑分发现，各自的症状都是 plan 验证通过、步骤以不透明的错误失败：`run_milo`（PCA 不足 d1/d2/d3，默认 30）、
`run_integration(fastMNN)`（没有可供选基因的 scran/scrapper 统计）、`summarize_multimodal_evidence`（不承认同一 plan 里的登记）。
另有 `run_multimodal_registration` 在两个开关都为 FALSE 时仍承诺 id `multimodal_`（`paste0` 对 `character(0)`）。
pin：`tests/testthat/test-ai-gate-gaps.R`（断言 gate 名与执行后的对象）。
**模式**：门写得比 handler 弱，是这一层反复出现的缺陷形状；以后新增 action，门要对着 handler 实际读的东西写。

### B40 `celda::decontX` 变成转发壳，门控却只查 celda · `claim` · **已修**
见 AGENTS.md “Optional-package gates must test what runs”。`sclet_decontx_available()`；`decontX` 进 Suggests。
**连带结论**：开发库升级之后，旧的离线跑分结果不能直接信，要重跑（B-1 已在新引擎上重跑 9 个旧条目）。

### B41 两个从没建成过的环境，pin 本身就无法解析 · `claim` · **已修（2026-11-27）；其余环境只验证到“能解析”**
`sclet_regvelo_env` 钉的 `pytorch=2.5.1` 被 basilisk 改成 `pytorch==2.5.1` 交给 pip，而 PyPI 上的 `pytorch` 是占位项目
（只有 0.1.2 和 1.0.2）；`sclet_celloracle_env` 钉 `pandas=2.2.2`，但 `celloracle==0.20.0` 要求 `pandas<=1.5.3`。
两个环境本机都没建过，所以没有人为这些 pin 付过代价。
- 修：regvelo 改钉 `torch=2.5.1`；celloracle 改 `pandas=1.5.3`，并把 celloracle 挪到 `post_install`
  （无 build isolation、`--no-cache-dir`、Linux 上加 `LDFLAGS=-Wl,--no-as-needed -lmvec -lm`），原因与三层故障见
  `.dev/python-notes.md`“Check that a spec resolves…”。
- **验证的程度（不要说得比它多）**：
  - 八个环境的 spec 都用 `uv pip install --dry-run` 解析过；除上面两个，其余六个本来就能解析。
  - **celloracle 从空目录真实建成**（`sclet_env_path(create = TRUE)`，8 分钟）：import 验收通过、写了标记，
    并在 `sclet_basilisk_run` 的 worker 里 `import celloracle` 得到 0.20.0。这也是 B-1 里“全新 `SCLET_ENV_ROOT` 真实环境”那一项。
  - **regvelo 只证明了能解析，没有真实构建**（torch 2.5.1 默认带 CUDA 依赖，约 3 GB）；`scenic`、`cellphonedb` 同样只到“能解析”。
    它们的 import 清单仍是对着 spec 推出来的，没有对着真实构建核对。
- pin：`tests/testthat/test-env-pins-installable.R`（不含 conda-only 名字；regvelo 要的是 `torch==2.5.1`）、
  `test-env-post-install.R`（pip 的参数、LDFLAGS 带空格不被拆开、失败带出 pip 输出、post-install 在 base 之后、
  fingerprint 含 post_install 且其余环境不变）。
- 回访触发：发版前在干净机器上真实建 regvelo / scenic / cellphonedb 各一次，用 `sclet_env_check()` 验收。

### B42 `RunSampleTrajectoryAssociation` 对带名字的 `covariates` 过严 · `noise`
某些样本的 pseudotime 是 NA 时，一个覆盖全部 embedding 样本的命名向量/data.frame 会被拒（“one value per sample (21)”）；
用 colData 的列名则没问题（书里就是这样用的）。是否把命名输入裁到可用样本，等有真实使用再定。

### B20 / B21 在 1.2.0 引擎上重测（2026-11-27，在线，12+6 次规划，未执行）
同 fixture（GSE158055 样本 38，8,129 细胞）、同 goal（不提 ambient）、`deepseek:deepseek-chat`，sclet `d0da08c`（干净树）。
**没有改技能或提示词**：B20 的“逐条响应 unexplored”要求早已在 `sclet_ai_unexplored_prompt_line()`，这次只回答它现在还成不成立。
- **采纳（`run_decontx` 进入计划）**：对照 0/6（上一次也是 0/6，基线稳定）；treatment 第一批 5/6，第二批 2/6，合计 **7/12**；
  treatment 对 control 的单侧 Fisher p = 0.025（n 很小，只能说方向明确）。**两批之间差 5/6 对 2/6，同代码同数据**——
  单批 6 次的采纳率不可信，这个数字本身就是发现：不要引用任何一个单批的百分比。
- **理由（B21）**：第二批用**完整** rationale 判定（引擎自己的规则：动作名去 `run_` 前缀的子串）：6/6 说明了决定——
  2 次规划并说明理由，4 次**拒绝并点名**（例：“run_decontx is declined for this round …”），**0 次没有理由的规划，0 次沉默忽略**。
  这支持 B21 的修复成立，且拒绝是被允许的：unexplored 是对数据的陈述，goal 是用户的意图。
- **一个仪器缺陷（已修）**：`m13c_data_support_adoption.R` 把 `plan_rationale` 截成前 400 字符记录，第一批据此把 2 次标成“沉默”，
  但完整 rationale 有 700–2,500 字符，一个落在截断之后的提及会被读成沉默。现在 `rationale_names_suggestion`、`rationale_chars`、
  `rationale_full` 都按全文记。**第一批的“沉默”判定因此作废**（按 repo 规矩：记录不删，重新评级；那 2 条记录仍在
  `results/m13c_data_support_adoption.jsonl` 的 19–30 行，没有全文，无法重判）。
- 结论：B20（建议进入推理）和 B21（做了/不做都说得出理由）在这个 fixture 上成立；采纳率本身随机性大，不作为验收数。

### B19 人工参照计划 vs agent 计划 · `product` · **完成（2026-11-27）**
报告：`notes/b4-agent-vs-reference.md`；仪器与数据：`sclet-benchmark-ai/R/actions/b4_agent_vs_reference.R`、`results/b4_plans/`。
一份人工参照 + 9 份模型计划（修复前 3、修复后 6），全部离线执行并按**对象**判定。
- **发现并修复两个“验证通过、执行完成、结果却错”的形状**（`0b5c944`，`test-ai-plan-shape-traps.R`）：
  `find_neighbors(dims = [1, 30])` 实际在 PC 1 和 PC 30 上建图（3 份里 2 份）；`stop_conditions` 写成了成功判据的极性，
  在成功的那一步触发（3 份里 2 份）。修复前 0/3 完全正确，修复后 5/6。
- **局限（不要说得比它多）**：n 是 3 和 6；参照是我读过前几份计划之后写的，参数一致不是独立证据；pbmc3k 的 `unexplored`
  为空，D4 在这里是空判。

### B43 没有任何计划能写“检验结果”的成功判据 · `product` · **未修（决定：不做）**
步骤输出只带 `state`/`reduction`/`active_graph`/`n_cells` 等，`find_clusters` 不报簇数，`run_de_test` 不报行数，
所以人工参照也只能写“记录存在”。想要“至少 2 个簇”得让相应 action 的输出带 `n_clusters`。
- 不做的理由：D4（冻结功能、对外发表）；而且这是新增输出字段，会同时改 `output_schema`、registry fingerprint 与文档。
- 回访触发：要把“计划能否验证结果”写进论文，或有用户要求“少于 2 个簇就停”。

### B44 停止条件写反极性，提示修复后仍有 1/6 · `claim` · **部分修复**
提示和技能现在写明“条件为真时触发，没有取反，写失败而不是成功”（`0b5c944`）。修复后 6 份计划里 1 份仍写了
`exists detest_id`（最后一步），所有步骤都执行完、标记表也在，但整轮被记为 `stopped_by_condition`，并因此阻断下一轮
（R2.6：`stopped_by_condition` 阻塞继续）。
- 可选的引擎侧补救（未做，因为是语义变更）：最后一步触发的停止条件，若所有步骤都已完成，记为 `completed` 并在报告里注明。
- 回访触发：下一次有真实计划因此被误阻断；或引擎加 `not_exists` / `not_equals` 之类的取反检查时一并重做。

### B45 `scletAI()` 的文档示例在默认目录下跑不通 · `claim` · **已修（f273059，4c360a1）**
README、`?scletAI`、快速上手一章都用 "cluster the cells and find markers"；默认 `include` 只有聚类主干，而 `run_de_test`
在 `annotation` 组，计划因 "action is not registered: run_de_test" 被拒。2026-10-21 让规划与执行看同一份目录，
把一个令人困惑的报错变成了干净的拒绝，却没有让这个标志性示例真的能跑。
- 在线实测（`results/scletai_smoke.jsonl`，同 goal、同数据、`deepseek:deepseek-chat`，每组都在干净树上）：
  10-24 `160ccfa`：2/4 跑完（当时的验收脚本有两条断言 bug，那 2 条被判 ok=false，已在记录里重新评级）；
  11-27 默认只含主干：1/4 跑完，另外 2 次 `invalid_plan`，1 次在第 1 步被停止条件误停；
  加 `annotation` 后：2/4，其中 1 次是模型响应的 `claim_level` 非法，**异常直接抛出了 `scletAI()`**；
  再加“非法响应转成验证错误”：**5/6 跑完**，唯一一次未完成是写反极性的停止条件（B44）。
  先后在不同代码上各 4–6 次，**不要把任何一个比例当成率**；方向是明确的，数字不是。
- 同时修了：规划指令的示例动作原来就是 `run_de_test`（对一个没有它的目录等于在指路给错误的东西）；
  注入的技能描述整套动作集（`run_de_test` 在 180 kB 提示里出现 52 次），模型会顺着技能走进一个没有该动作的目录，
  所以指令现在明说“只有 `context$available_actions` 里的键才可用”。
- 记录里没有保留 `invalid_plan` 的原因（验证错误），这次靠重跑才看到；`scletai_smoke.R` 应当把
  `result$validation$errors` 写进记录——**未做**。
- pin：`test-ai-run-analysis-registry.R`（默认目录能验证文档示例的计划、窄目录拒绝并点名要加的组、指令文本经共享包装捕获）、
  `test-ai-plan-shape-traps.R`（非法响应的修复与拒绝、provider 失败仍是错误；关掉 catch 后这两条失败）。

## 1.2.0 验收与 1.2.1 修复（2026-11-27/28）

- **验收**（远端干净克隆 `v1.2.0`，装到临时库）：8 项全部通过，含安装版上全量测试 0 失败、`R CMD check` OK、
  审查复现脚本全部复跑通过、站点已更新。**远端 CI 四格全红**，原因都不在包：rjags 5-5（11-21 发布，要 JAGS 5）
  与一个我写的测试在 macOS 上比较了 `/var` 与 `/private/var`。决定：sclet 只在 GitHub 发布，CI 改为仅手动触发，
  发布门槛是本地 `make release-check`。
- **B46 继续环节断开** · `claim` · **已修（5f691d4）**：两次 `RunAIAnalysis()` 互相看不见；修复后每轮写
  `ai_report_<plan_id>`，下一轮规划器收到 `analysis_story$previous_round`，被阻断的轮次默认拒绝继续（`force = TRUE` 覆盖）。
  pin：`test-ai-continue-loop.R`（含负对照）。
- **B47 澄清问题按子串匹配** · `claim` · **已修**：`logcounts_assay_missing` 被当成缺 counts；改为按 gate 名精确匹配，
  并按步骤查出真正被挡的 action。pin：`test-ai-clarification-gates.R`。
- **B48 加载 GSVA 会改全局选项** · `claim` · **已修（3b18054）**：GSVA 的 `.onLoad` 设
  `Matrix.warnDeprecatedCoerce = 2`，同一会话里之后的扩散图（destiny）报错。由 `make release-check` 抓到。
  **仪器教训**：`skip_if_not_installed()` 本身会加载命名空间；`test_that` 会吞掉警告，所以“警告升级成错误”这类问题
  只能断言选项本身，不能指望在 testthat 里复现那个错误。
- 其余（报告新增章节、8 个 action 的 gate 名、`as.Seurat` 往返、伪bulk 的 sizeFactor、AUCell/GSVA 测试、
  `element=` 错误分类）见 NEWS 1.2.1。
- **仍未做**：7 个 action 从未执行（多为缺 Python 环境或外部包）；regvelo/scenic/cellphonedb 环境未真实构建；
  多轮在线抽样；F4/F5/F6；6 个问答入口重叠；B43/B44。

## 2026-11-28：七项“从未执行”的 action 与 AI 层三处缺陷

### 环境：四个 Python 环境真实建成（B41 关闭）
`sclet_celloracle_env`(1.7G)、`sclet_cellphonedb_env`(772M)、`sclet_regvelo_env`(6.2G)、`sclet_scenic_env`(1.0G)，
全部 `sclet_env_check()` exists/built_marker/importable = TRUE。scpAS 也从 GitHub 装上了（本地打了两个补丁才编过：
Rcpp 生成的 `Rf_error(CHAR(...))` 触发的 `-Werror=format-security`，以及 `GetAssayData(slot=)` 在 SeuratObject 5 下失效）。
**教训**：`skip_if_not_installed()` 会加载命名空间；GSVA 的 `.onLoad` 会改 `Matrix.warnDeprecatedCoerce`，任何加载它的测试都可能影响同会话后面的测试。

### 首次真实执行暴露的包缺陷（都已修，各配真实运行钉住的测试）
- **D1 `summarize_fate_drivers` 拒绝一切真实记录**：gate 读 `record$artifacts$lineage_drivers`，`RunCellRank` 把表写在 record 顶层
  （`artifacts` 里只有 `has_lineage_drivers`）。测试夹具手搓了 gate 读的形状，所以测试一直绿。改为共享读取器。
- **D2 `RunSymphonyMapping` 写出全 NA 的置信度**：读 `symphony_predicted_confidence`，symphony 写 `_prob`。同时它把 query 裁到参考的基因
  （pbmc4k 33,694→30,205）后返回——映射不该改特征空间。
- **D3 `RunPhenotypeAssociation` 对任何输入都失败**：scPAS 默认 `assay="RNA"`，而 `as.Seurat()` 命名为 `originalexp`。修好后仍被
  scPAS 0.2.0 自身挡住（`imputation_KNN` 读一个 scPAS 从不构建的图；`GetAssayData(slot=)` 已废）。现在翻译成 classed 错误。
- **D4–D7 `RunInSilicoPerturbation` 四处**：celloracle 0.20.0 的 `import_anndata_as_raw_count` 没有 `ndims` 且必须给 `embedding_name`；
  `r_to_py()` 丢 dimnames 导致 var_names 是 "0","1",…（1,094 个 TF 一个都对不上）；扰动条件写成字面量 key `"tgt"`；
  位移读 `adata.obsm["delta_X"]` 而实际在 `oracle.delta_embedding`。修完真实跑通（3,696 细胞，Pdx1 敲除）。
- **D8 `run_cci` 在 counts-only 对象上跑完才被拒**：handler 的 `NormalizeData()` 注册 `preprocess` 状态，而 `run_cci` 的
  `allowed_state_types` 不含它。已补。

### AI 层三项（F4/F5/F6，已修）
见上文各条的 2026-11-28 段落：指纹改为 xxhash64 + 数据身份（抽样、位置敏感，超大矩阵未采样位置不保证）；派生标注与输出标注列
不再作为设计水平下发，未确认的设计列会点名 withheld；隐私层拿到 object，按结果标签做值级脱敏。

### 问答入口整合（非破坏）
`?sclet-ai-entry-points` 决策表；六个问答函数加 `@family`；`AuditAnalysisChain()` 弃用（每会话提示一次）；
`AIInvestigate()` 按问题选 14 个 readiness 检查之一，报告 `diagnostics_run`，无匹配时跑默认电池。

### 多轮在线抽样（Continue 环节，首次有真实模型证据）
6 条链 × 3 轮，`deepseek:deepseek-chat`，pbmc3k。**凡是前一轮写出了轮次记录的、后续轮次 6/6 都看到了上一轮**
（progression 不再是 first_round；唯一例外是前一轮 `invalid_plan`，没有记录可比，符合预期）；
3 次被阻断的轮次正确拒绝了下一轮（`sclet_ai_continue_blocked`）；重复步骤 0。
平均警告 answered 0.5 / carried 3 / ignored 3 —— 计划会提到上一轮的警告，但多数是“带过”而非“处理掉”，这是下一步的改进点。
记录：`sclet-benchmark-ai/results/multiround_chain.jsonl`，脚本 `R/actions/multiround_chain.R`。
