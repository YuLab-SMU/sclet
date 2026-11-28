# sclet 公众号系列规划：让外部 AI 真正干活

> 2026-11-28 起草。主张一句话：**不是让 AI 聊单细胞，而是让 AI 在 sclet 的约束下把分析做完、并留下能被查的证据。**
> 面向的场景全部从"用户的分析问题"出发，主角是外部 agent（Claude Code / Codex / Cursor 等），不是包里的 `scletAI()`。

## 0. 为什么这个系列现在能写

- **外部调用这条路已经完整**：`inst/skills/` 四个技能（`sclet-driver` 382 行、`sclet-analysis`、`sclet-provenance`、`sclet-claims`），
  `AISkills()` 列出、`ReadAISkill()` 取出；`ValidateAIPlan()` / `ExecuteAIPlan()` 纯 R，**不需要 aisdk、不需要 provider key**。
- **引擎替 AI 兜底**：动作名必须来自对象相关的注册表；参数 schema、前置条件、依赖、`${step.output.field}` 引用都在验证期拒绝；
  计划被指纹绑定（改了就不能执行）；空计划被拒；每一步进账本；证据节点带 claim level；报告自检会指出引用问题。
- **31 个 action 有离线执行记录**（`sclet-benchmark-ai/docs/action-coverage.md`），每个都写了脚本、结果文件、判定依据。
- **真实数据本机都有**：pbmc3k、pbmc10k、Kang IFNB、CRC GSE144735、GSE158055（ambient）、Visium 小鼠冠状、inferCNV 示例。

**唯一的空白，也是系列的第一件功课**：还没有一次"真实外部模型自己读技能、自己写计划、被引擎验证/拒绝"的公开记录。
现有的 31 条都是人手写的 driver 计划（验证了 handler 和门，不验证模型）。系列若要把"AI 干活"写实，必须补这一类运行。

## 1. 读者与收获

| 读者 | 现在怎么做 | 读完想要什么 |
|---|---|---|
| 会用 R 但不想记 API 的生信人 | 查文档、抄代码、拼流程 | 把问题丢给 agent，agent 替它查注册表、拼流程、自己修验证错误 |
| 已经在用 Claude Code / Codex 的人 | 让 agent 直接写 R 代码，结果不可复现 | 一套"agent 只能做允许的事、并留下证据"的接口 |
| 对 AI 做科研有戒心的人 | 认为 AI 只会编 | 看到 AI **被拒绝**的例子，以及拒绝之后怎么改对 |

## 2. 贯穿全系列的一条主线：每篇都落到"证据"上

任何一篇都不以"AI 说分析成功了"结尾，而是：

1. **对象上有什么**（state record / assay / colData 列，可复算）；
2. **账本里记了什么**（`GetAnalysisLedger()` 的 analysis 记录、参数、状态）；
3. **证据节点与 claim level**（`observed` / `measured` / `associated` / `consistent_with` / `hypothesis`）；
4. **报告的自检结果**（`RenderAIReport()` 的 verification 段）。

这条主线就是包的卖点：AI 的自由度被限制在"提出计划"这一步，执行、记录、评级由引擎负责。

## 3. 系列结构（1 篇总纲 + 7 篇场景 + 1 篇边界）

每篇固定弧线：**用户的问题（大白话）→ 外部 AI 做了什么（可复制的命令/计划）→ 哪些地方必须由用户拍板 → 产物（对象/账本/报告）→ 如果绕开 sclet 会怎样 → 复现方式**。

| # | 标题（工作稿） | 用户场景 | 演示的动作序列 | 依赖的数据 | 现有材料 | 需要新跑 |
|---|---|---|---|---|---|---|
| 0 | **别让 AI 直接写单细胞代码了：给它一套能验证的动词** | 概念篇：为什么"AI + 分析包"要有契约 | 用一次被拒绝的计划开场，再展示同一计划改对后执行 | mockSCE | `sclet-driver` 技能、`ai-driver` 章 | 1 次失败+1 次成功（外部模型） |
| 1 | **从 10x 矩阵到能写进论文的注释：一个下午的对话** | 拿到 pbmc10k，想聚类+注释+marker | `normalize_data → find_variable_features → scale_data → run_pca → find_neighbors → find_clusters → run_annotation → run_de_test` | pbmc10k | 书 `ai-quickstart`、`pbmc10k-annotation-report.md` | 是 |
| 2 | **"先别整合，先告诉我该不该整合"** | 多样本数据，不确定有没有批次效应 | `check_integration_readiness → confirm_design → run_integration(fastMNN/Harmony/scVI) → compare_integration_routes` | Kang IFNB | 书 `integration-batch-correction`、M2 报告 | 是（含一次 design 未确认被拒） |
| 3 | **AI 帮你判断"这批细胞干不干净"** | 担心 ambient RNA / 双细胞 | `check_qc → run_doublet_detection → run_decontx → run_de_test` | GSE158055（ambient） | M13 ambient 报告、B20/B21 记录 | 是 |
| 4 | **轨迹和速度：让 AI 先自证能不能做** | 想讲分化故事，但不确定数据够不够 | `check_trajectory_readiness → check_velocity_readiness → run_trajectory → run_velocity → run_fate_analysis` | 胰腺 endocrinogenesis | 书 `cell-fate-dynamics`、速度夹具 | 是（含"数据不够，门先拒"） |
| 5 | **空间转录组：从"这块区域像什么"到可引用的证据** | Visium 切片，想看去卷积与共定位 | `check_spatial_readiness → run_spatial_deconvolution → run_spatial_colocalization → summarize_spatial_evidence` | Visium DLPFC/小鼠 | 书 `spatial-context-niche`、`svp.Rmd` | 是 |
| 6 | **谁是恶性细胞：AI 给出的是"关联"，不是"诊断"** | 肿瘤样本，想分恶性/非恶性 | `run_cnv_inference → call_malignant_cells → classify_malignant_epithelium` | CRC GSE144735 | M10 报告、`test-ai-malignant-actions` | 是 |
| 7 | **换一个 agent、换一台机器，接着上一轮做** | 跨进程/跨模型续跑 | 读 `ai_execution`+`ai_report` 两条记录 → 新一轮计划 → 用 `force=` 的边界 | pbmc3k | `test-ai-continue-loop`、多轮在线记录 | 是 |
| 8 | **AI 被拒绝的七种方式（以及为什么这是好事）** | 边界篇：把拒绝当卖点 | 依次展示：未注册动作、参数形状错、前置条件不满足、依赖未声明、空计划、计划过期、design 未确认 | mockSCE + 真实对象 | 引擎本身的错误文本 | 只需截取真实报错 |

**为什么把"被拒绝"放最后一篇**：前面每篇都已经埋了一次拒绝（第 1 篇的注释门、第 2 篇的 design、第 4 篇的 readiness），
最后一篇把它们收拢成方法论，读者不会觉得是补丁。

## 3.5 过程中的提升项（写文章顺带把包补强）

写这个系列等于让外部 AI 真的照着技能干一遍。下面每一条都是**已经实测确认**的摩擦点，
不是猜测；按"哪一篇先需要"排序。每完成一项：配一条真实运行钉住的测试、进 NEWS，
并在对应文章里保留"改之前/改之后"的对照——这本身就是系列的可信度来源。

| # | 状态 | 问题（实测证据） | 提升 | 解锁哪篇 | 工作量 |
|---|---|---|---|---|
| **done** | A1 | **计划没有 JSON 读写**。外部 agent 必须在 `Rscript -e` 里手写嵌套 R list（`new_sclet_ai_plan(actions = list(list(...)))`）；模型写 JSON 远比在 shell 里写 R 字面量可靠。可用导出函数只有 `AIPlanAnalysis`/`ValidateAIPlan`/`ExecuteAIPlan`/`RunAIPlan`/`new_sclet_ai_plan`，没有 `ReadAIPlan`。 | `ReadAIPlan(path_or_json)` / `WriteAIPlan(plan, path)`：JSON → `sclet_ai_plan` → 直接验证；往返不丢字段（`${step.output.field}` 字符串原样保留）。 | 0、1（每篇都用） | 1 天 |
| **done** | A2 | **未知动作名不提示正确拼写**。实测 `normlize_data` 只得到 "action is not registered: normlize_data; must be an exact registry key"，既不提示 `normalize_data`，也不列可用名；agent 白跑一轮。参数类型错的报错已经够好（会写 received "high"）。 | 未知动作给最近邻建议（编辑距离）+ 当前对象可用的动作名（截断）；其余错误文本不动。 | 8（也是每篇第一次失败） | 2–4 小时 |
| **done** | A3 | **技能没有"一键交给 agent"**。只有 `AISkills()` 列名、`ReadAISkill()` 取全文；读者不知道放到 Claude Code / Cursor 的哪个目录。 | `WriteAISkills(dir)`：把四个技能写成 `<dir>/<skill>/SKILL.md`，打印三种 agent 的目标路径；加一页 `?sclet-ai-agent-kit` 说明"三步接上"。 | 0（开篇门槛） | 2 小时 |
| **done** | A4 | **续跑要自己翻两条记录**。`GetAIAgentPayload(what=)` 只有 `ledger`/`report`/`profile`；上一轮是 `ai_execution` + `ai_report` 两条（AGENTS.md 的规则），外部 agent 得自己找。 | `what = "previous_round"`（上一轮状态、警告、未响应的 unexplored、执行 id，隐私边界同 ledger）；`what = "registry"`（当前对象可跑的动作 + schema 摘要）。 | 7（所有"第二轮"） | 半天 |
| A5 | **没有可复现的演示材料**。包里没有 demo；真实数据在 `~/data`（GSE158055 就 7.7 GB），读者拿不到。 | 独立 `sclet-demo` 仓库：每场景一目录（获取脚本 / 抽样对象 / agent 提示词 / 成品计划 / 期望产物）；包里只放 `inst/demo/README` 指过去。 | 1–6 | 2–3 天（随系列长） |
| A6 | **几个场景太重，写文章等不起**。inferCNV 真实跑 66 分钟；cell2location 需要参考；RegVelo 本机只能 1 epoch。 | demo 仓库给预计算的小对象（记录是真的、数据抽样），文章写明产物来自哪次运行；跑不动的如实写。 | 4、5、6 | 1 天 |
| A7 | **报告太长，截图放不下**。`RenderAIReport()` 是完整 Markdown。 | 只截"自检段 + 证据表"；`GetAIAgentPayload(what="report", detail="summary")` 已够用，不加新 API。 | 全部 | 写作约定 |

**边界**：A1–A4 是"外部 agent 好用"的核心，在 W0 做完；A5/A6 是演示资产，随系列推进；A7 不新增 API。

## 4. 写之前必须先做的四件事（否则文章会写虚）

1. **真实外部 agent 的两次驱动**（最重要）
   - 用 Claude Code（或 Codex）在干净目录里，只给它 `AISkills()` 的输出和一句目标，让它自己写计划、自己读错误、自己改对；
   - 保留完整终端记录：好的那次和坏的那次（至少一次被 `ValidateAIPlan` 拒绝后修复）；
   - 记录模型版本、耗时、它读了几遍技能、第一次犯的错是什么——这些细节就是文章的可信度。
2. **一个可复现的 demo kit**：`demo/` 下每个场景一个目录，含数据获取脚本（或子集）、agent 用到的提示词、最终计划 JSON、期望产物摘要。
   不要放整包 7.7 GB 的原始数据，只放可下载脚本 + 抽样对象。
3. **技能交付方式写清楚**：`Rscript -e 'sclet::AISkills()'` 列出，`ReadAISkill("sclet-driver")` 取全文，
   或直接指向 `system.file("skills", package="sclet")`。给出 Claude Code / Codex / Cursor 三种放技能的路径。
4. **截图与隐私规范**：不出现真实患者/样本路径与文件名；终端截图前先 `options(width=)` 固定宽度；账本截图只截结构不截个体值。

## 5. 节奏与体量

- **先写第 0 篇立概念**，再按 1→8 顺序；每篇独立可读，但第 1 篇之后会复用到同一个对象，形成"追踪一个数据集"的连载感。
- **体量**：每篇 1500–2500 字，3–5 个代码块，1 张图（流程图或账本结构）或 1 段终端输出；不贴长报告原文，只贴自检段落。
- **节奏**：每周一篇，8 周；第 0 篇和第 1 篇之间留一周做真实驱动与素材。
- **配套**：每篇结尾一个固定区块「这一篇的产物」——给出可下载的 ledger 摘要 JSON + 复现命令，读者能自己跑。

## 6. 每篇的写作模板（固定小标题）

```
1. 我要解决的问题（一两句大白话，不出现函数名）
2. 我把这句话交给了 agent（贴提示词与它的第一版计划）
3. 引擎说了什么（验证通过/拒绝，贴原文错误）
4. agent 怎么改的（改前改后两行 diff）
5. 跑完之后对象上多了什么（state record / 列 / assay）
6. 账本和证据怎么说（claim level 一行）
7. 哪些必须由你拍板（design 角色、参考数据集、root、contrast）
8. 如果让 AI 直接写 R 代码会怎样（对照段落，一段即可）
9. 复现：数据 + 命令 + 产物
```

## 7. 风险与边界（写作纪律）

- **不承诺生物学结论**：只写"证据支持到什么级别"，这与包的 claim ceiling 一致；恶性细胞、轨迹终点这类内容必须写明"关联/一致，不是诊断"。
- **模型版本必须写明**：外部 agent 换版本行为会变，文章里写清"用的是什么模型、哪一天"。
- **不隐瞒失败**：被拒绝、改错、跑不动（如 RegVelo 只跑 1 epoch、scPAS 上游不兼容）都写进去；这比全是成功更有说服力。
- **隐私**：演示数据只用公开数据集或抽样对象；不展示 `GetAnalysisLedger(include_data=TRUE)` 的逐细胞内容。
- **不夸大"零配置"**：需要 `library(sclet)`、需要 agent 会跑 `Rscript`、需要把技能喂给它。这三句要在第 0 篇说清。

## 8. 验收标准（写完自查）

每篇必须同时具备：

- [ ] 一个**真实外部 AI**（不是人手写）产出的计划，及其验证/执行记录；
- [ ] 至少一次**拒绝**，并展示拒绝后的修正；
- [ ] 一个**可复现产物**（ledger 摘要或报告），读者能照着跑；
- [ ] 一句**用户必须拍板**的事（否则文章在教人盲信 AI）；
- [ ] 一个"绕开 sclet 会怎样"的对照段落。

## 9. 需要你决定的三件事

1. **主推哪个外部 agent**：Claude Code / Codex / Cursor？我建议主推 Claude Code（技能文件天然适配），Codex 作为"换一个 agent 也能接着做"的例子（第 7 篇）。
2. **demo kit 放哪**：`sclet` 仓库的 `inst/demo/`（随包分发，但会增大包体），还是单独一个 `sclet-demo` 仓库（我倾向这个，公众号里给仓库地址）。
3. **第 0 篇的立场**：要不要直接把"AI 直接写代码"当靶子打（更有点击，但也会得罪一部分读者），还是温和地讲"为什么要契约"。我倾向后者，把火力放在第 8 篇。

## 10. 时间表（8 周）

| 周 | 产出 |
|---|---|
| W0 | A1–A4 四项提升 + 真实驱动两次（成功/被拒）+ demo kit 骨架 |
| W1 | 第 0 篇（概念） |
| W2 | 第 1 篇（pbmc10k 注释） |
| W3 | 第 2 篇（整合该不该做） |
| W4 | 第 3 篇（ambient/双细胞） |
| W5 | 第 4 篇（轨迹与速度） |
| W6 | 第 5 篇（空间） |
| W7 | 第 6 篇（恶性细胞）+ 第 7 篇（跨进程续跑） |
| W8 | 第 8 篇（七种拒绝）+ 合集索引 |
