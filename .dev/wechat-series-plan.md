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

## 3. 系列结构（v2，2026-12：MCP 路径 + 账本 + Python 生态）

**v1 的结构已作废**：它按注册动作讲，而注册动作已降级为配方（见 `.dev/plan-2026-12-open-code-mcp.md`）。
v2 按"读者拿走什么"分五组，共 13 篇：

| 组 | # | 标题（工作稿） | 读者拿走什么 | 对照 / 证据 | 数据 | 真实运行 |
|---|---|---|---|---|---|---|
| **一 工具** | 1 | 让 AI 用上 sclet：同一份数据，接和不接 | 三步接上（装包、技能+项目说明、MCP 服务） | MCP vs 纯 Seurat | pbmc3k | ✅ 已写 |
| | 2 | **账本：一次分析到底留下了什么** | 每一步的代码、参数、对象差异都能查；为什么值得 | 同一个对象的账本 vs 一份脚本 | pbmc3k（复用第 1 篇 run 2） | ✅ 不用新跑 |
| | 3 | **一个 R 包，七个 Python 环境** | 不装 conda、不离开 R；环境按 spec 指纹落盘，建完必须 import 成功才算数 | `sclet_env_check()` 输出 + 三个跑通的 Python 动作 | 七个环境 | ✅ 7/8 已建、import 通过 |
| **二 陷阱** | 4 | **按细胞算差异表达，p 值会骗你** | 多样本必须按供体聚合；伪重复的 p 值有多离谱 | MCP vs 纯 Seurat，Kang IFNB，看真/假阳性 | Kang IFNB（本机有） | 需新跑 |
| | 5 | **先别整合：批次和条件不是一回事** | 该不该整合、往哪整合；把 `condition` 当批次会怎样 | MCP vs 纯 Seurat，看整合前后分组 | Kang IFNB | 需新跑 |
| | 6 | **干不干净：删掉的细胞要留痕** | QC 阈值必须声明；ambient/双细胞不能"处理了但说不出阈值" | `check_analysis` 的 `cells_removed_without_parameters` | GSE158055（本机有） | 需新跑 |
| **三 三方叠加** | 7 | **SCENIC：R 里跑 Python，账本记下是谁跑的** | R 预处理、pySCENIC 出 26 个 regulon、账本记 params 与条数 | 真实 pbmc3k 子集 600 细胞，192 s | ✅ scenic |
| | 8 | **CellOracle：一个基因的扰动，一条跨语言的链** | R 聚类 → Python 扰动 → R 读回，一个会话里跨两种语言 | 真实胰腺 3,696 细胞，Pdx1 敲除 | ✅ perturbation |
| | 9 | **命运与速度：Python 算、R 判、账本记** | CellRank / RegVelo；数据不够时先拒 | 胰腺；RegVelo 1 epoch 如实标注 | ✅ fate / regvelo |
| | 10 | **细胞通讯：两个引擎，一个结论要几条证据** | CellChat（R）vs CellPhoneDB（Python）；同源依赖不算两条独立证据 | 真实 pbmc3k，CellPhoneDB 136 互作 | ✅ cci |
| **四 难判断** | 11 | **空间：去卷积的结论取决于你选谁做参考** | spot 级 ≠ 单细胞结论；参考数据集是用户的选择 | Visium 小鼠/人脑 | 部分 | 需新跑（cell2location 环境已建） |
| | 12 | **恶性细胞：AI 给的是关联，不是诊断** | CNV 推断与恶性判定的边界 | CRC GSE144735 | 有执行记录 | 需重跑取图/数 |
| **五 边界** | 13 | AI 被拒绝的几种方式 | 把拒绝当卖点：删细胞没阈值、没参考就标类型、伪重复、参数没写 | `check_analysis` 与引擎报错原文 | mockSCE + 真实对象 | 截取真实输出 |

**第三组为什么叫"三方叠加"**：卖点不是"R 里能跑 Python"（那只是移植），而是 **R + Python + 账本** 三层叠起来，再让 AI 在上面干活。

- **R**：对象、状态记录、统计与作图，用户本来就在的地方；
- **Python**：SCENIC / CellOracle / CellRank / RegVelo / CellPhoneDB / cell2location，只存在于 Python 生态的方法；
- **账本**：跨语言那一步也留痕——哪个动作、哪些参数、多少细胞进多少出、拿到几个 regulon；
- **AI**：对着一个**常驻 R 会话**（`ServeMCP()`）工作，所以不用装 conda、不用写 Python、不用在两种语言之间翻译。它调 `run_scenic` 和调 `normalize_data` 是一回事。

每篇回答同一个问题：**没有这三层，这一步会多难。**

| 篇 | AI 在这篇里做什么 | 要贴的账本证据 |
|---|---|---|
| 7 SCENIC | 判断用哪个 TF 列表/数据库，跑完读 AUC，回 R 做 marker 对照 | scenic 状态记录：params、n_regulons、耗时；证据节点 claim level |
| 8 CellOracle | 自己选目标基因（如 Pdx1）、跑扰动、解释 shift 方向与强度 | perturbation 记录 + 证据节点（associated） |
| 9 CellRank / RegVelo | 先查数据够不够，不够就停在"做不了"并说明缺什么 | 命运记录 + 1 epoch 的如实标注（预算写进 params） |
| 10 CellPhoneDB | 选引擎、跑、说明"两个引擎同源，不能当两条独立证据" | communication 记录 + 依赖分组 |

### 3.5.1 计划质量本身也要测：看得见的方法，才规划得出来

MCP 暴露给 agent 的不只是"能执行什么"，还有**它知道有哪些方法**。这会影响它提出的方案本身，
而不只是执行得好不好。可测的差别有四种：

| 差别 | 怎么看出来 |
|---|---|
| **方案完整性** | 用户问"这批细胞的转录因子调控网络是什么"，有动作清单的 agent 会规划 SCENIC；没有的那个可能答"可以做，但需要另装 pySCENIC"，或者写一段自己的 Python |
| **方法对不对路** | 问"细胞间通讯"，有清单的会挑 CellChat / CellPhoneDB 并说明二者同源；没有的可能随便挑一个单基因对 |
| **该问的有没有问** | 注释缺参考、扰动缺目标基因时，会不会停下来问用户，还是自己编一个 |
| **有没有编工具** | 计划里出现的函数名、包名是否真实存在；没有清单时更容易编 |

**测量协议（每个 Python 篇都用同一套）**

1. 同一句话、同一份数据、同一个模型，两个全新 agent：一个接 MCP（能 `list_actions`），一个不接。
2. 只比**方案**，不执行：各自写下打算怎么做（用什么方法、什么顺序、哪些参数要用户定）。
3. 记四件事：① 是否用上了这类问题真正需要的方法；② 语言与依赖怎么处理（R 内调用 / 自己写 Python / 放弃）；
   ③ 有没有把该由用户定的东西替用户定了；④ 有没有出现不存在的函数或包。
4. 结论写进对应那一篇的开头——**先给方案对照，再给执行结果**。

这个测量很便宜：不执行就不用等 Python，两个 agent 各写一段方案，十分钟出结果。
所以第 7 篇（SCENIC）开头就先做它，第 8–10 篇各引一次同类观察。

**做这一组之前必须先补一个缺口**：Python 动作的账本只写了 `method = "pySCENIC"` 和参数，**没写是哪个环境、什么版本**。环境按 spec 指纹落盘（目录名带 hash），但记录里没有。这一组的卖点恰恰是"跨语言也可追溯"，所以要先补：动作记录里写入环境名、spec 指纹、Python 版本与关键包版本（`sclet_env_provenance()` 之类）。否则读者问"你怎么知道用的是 pySCENIC 0.12.1"，我们答不上来。

**排序的理由**：第 1–3 篇决定读者要不要继续看（接上、可查、能跑 Python）；第 4–6 篇是**唯一能证明 sclet 比纯 AI 更好的地方**；第 7–10 篇是 Python 生态的展示；第 11–12 篇承认边界；最后收口。

**每篇的硬要求**

1. 至少一次**真实运行**，不接受"应该可以"。
2. 至少一个**对照或一次拒绝**：对照 = 同一任务纯 AI 也做一遍（第 1、4、5、6 篇必做）；拒绝 = 引擎或事后检查的原文（第 6、11、13 篇必做）。
3. 至少一个**可复现产物**：账本摘要、marker 表、报告片段。
4. Python 篇必须写清**环境怎么来的**（spec 指纹、懒构建、import 验证），以及跑不动时的报错原文。
5. 陷阱篇必须给**能量化的对错**（p 值、真/假阳性、整合前后一致性），不能只说"看起来更好"。

**为什么 Python 生态值得单独成组**：它不写 AI 也成立（人也可以这么用），但正好回答"为什么要在 R 里做"——七个环境、按 spec 指纹落盘、`sclet_env_check()` 验收、跑不通时的报错。写上 AI 就是"AI 不用装环境、也不用写 Python"。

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

## 10. 时间表（v2，按组发，每组 2–3 周）

| 批次 | 产出 | 前置 |
|---|---|---|
| 第 1 批 | 第 1 篇（已写）+ 第 2 篇账本（复用 run 2）+ 第 3 篇七个环境 | 无，材料都在 |
| 第 2 批 | 第 4–6 篇陷阱组：先跑 Kang IFNB 的伪重复与整合两次对照，再跑 GSE158055 的 QC 对照 | 两个对照实验，各 1–2 天 |
| 第 3 批 | 第 7–10 篇 Python 组：scenic / celloracle / fate+regvelo / cci | 环境已建，重跑一次取图与数 |
| 第 4 批 | 第 11–12 篇空间与恶性细胞 | 需要 cell2location 与 inferCNV 的真实重跑 |
| 第 5 批 | 第 13 篇边界 | 汇总前面各篇的拒绝原文 |
