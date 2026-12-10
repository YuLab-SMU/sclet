# 三条路：书与公众号系列的新开头（2026-12-10）

来源： maintainer 的观察——按 mainline 列表开头，读者仍不知道「这个包怎么用」；
按「人写函数 / 包内问 AI / 外部 agent 接 MCP」三扇门开头，入口立刻清楚。

已经拍板的四个决定：

1. 公众号新增一篇**不计入 14 篇**的卷首「00 三条路」，14 条主张与专属证据全部保留。
2. 系列仍然以「外部 AI 干活、留下的证据可查」为主线；三条路只是地图。
3. 书新增独立章 `bookdown/three-doors.Rmd`，作为 Part I 第一章，再接 `state-aware.Rmd`。
4. 本次落地：规划文档 + 书的开篇章 + 系列卷首与 `INDEX.md`；14 篇正文都不动。

## 1. 共同的开头（书和公众号共用一页纸）

| 你想做什么 | 走哪条路 | 最小动作 | 你得到什么 |
|---|---|---|---|
| 自己算，要可复算、可调试 | 人写函数 | `Read10X() → RunBasicWorkflow() → Status() → get_detest()` | SCE 对象上的状态记录和账本 |
| 一句话描述目标，先审计划再执行 | 包内问 AI | `scletAI(sce, "...")`（只读提问用 `AskAI()`） | plan → validation → execution → report |
| 已有 IDE/agent，要它替我干活 | 外部 agent / MCP | `WriteAISkills()` + `WriteAIAgentInstructions()` + `ServeMCP()` | agent 在常驻 R 会话里调工具，写下去的都进账本 |

**三条路共享同一块地基**：`SingleCellExperiment` 是对象，状态合同记录"现在用的是什么"，
账本记录"做过什么、用什么参数"，`check_*_readiness()` 和 claim level 决定"能说多强"。
所以换门不等于换分析——同一份 PBMC 在三扇门下都得到 9 群，差别在记录的可查程度。

## 2. 书

- 新增 `bookdown/three-doors.Rmd`：一章只讲一个主张——"三扇门，一个对象，一本账"。
  三段代码：第一条可离线运行（`mockSCE` + `RunBasicWorkflow`）；后两条标 `eval=FALSE`
  （需要 aisdk/provider 或外部 agent），但给出完整命令。
- `bookdown/_bookdown.yml`：把该章放在 `part-01-foundations.Rmd` 之后、`state-aware.Rmd` 之前。
- `bookdown/index.Rmd`：Preface 保留；"Mainline Map"前移一条"Three doors"指引；
  "How This Book Is Organized"和"Reading Paths"说明新章是入口。
- 章内不重复讲状态合同的细节，只给指针到 `state-aware.Rmd`，避免两处讲同一件事。

## 3. 公众号系列

- 新增 `sclet-demo/articles/00-three-doors.md`：卷首，短，Obsidian 兼容 Markdown。
  内容=上面那张表 + 三扇门各一段最小代码 + "三条路共享什么" + "本系列为什么从外部 agent 讲起"。
  明确两条纪律：不在卷首承诺生物学结论；`AskAI()` 只读、`scletAI()` 才执行。
- `sclet-demo/articles/INDEX.md`：开头加"先读卷首"，并给 14 篇每篇标一扇门（人 / 包内 AI / 外部 agent）；
  14 篇的标题、主张、专属证据、编号一概不动；"发布顺序"改为 00 → 01→14。
- 已知遗留（本次不改正文，下一轮修）：`01-ai-runs-pbmc3k.md:57` 仍写 `install.packages("sclet")`；
  包是 GitHub-only，需改成 `remotes::install_github("YuLab-SMU/sclet")`，并补 `aisdk.mcp` 前置。

## 4. 读者测试（写完做）

用无上下文的 sub-agent 只看卷首/新章，问三个问题：
"我有 pbmc3k 目录，第一步复制哪段？"、"我只想问个问题不想执行，用哪个？"、
"我有 Claude Code，三步怎么接？"——答不上来的地方就是开头还没写清。

**结果（2026-12-10）**：第一轮发现四个真缺口——书的首个代码块是 mockSCE 而非 10X、
参数 50/5 与 2000/30 无说明、`confirm="yes"` 与"执行前先问"自相矛盾、书表漏了
`WriteAIAgentInstructions()`。已补：书和卷首都先给 `Read10X()` 代码（eval=FALSE）
再给可离线运行的 mockSCE 版，明确参数含义；`confirm="no"` 看计划 / `"yes"` 视为已批准；
MCP 三步在两处都用①②③写全；"9 群"标注来源为第 01 篇。
第二轮复测只剩卷首没解释 `confirm`，也已补上。书已重渲染：exit 0、无 `## Error`、
新章 4 个 chunk（1 执行 / 3 条件或关闭）。

## 5. 验收

- 书重渲染：新章出现在 Part I 第一章，无 `## Error`，无重复 heading id。
- `INDEX.md` 仍列出 14 篇且证据列不变；00 明确标注不计入。
- 卷首中的命令与包内实际函数一致（函数名、参数、安装方式）。

## 6. 结构重排（2026-12-10 同日追加）

体检结论：加开头不够，书里有两处摆放是错的——书自己两处说 "AI in One Call"
应该是新读者最先读的，它却埋在 Part IV；`judgment-claim-levels` 解读的正是 AI
报告，却在报告产生之前出现。两章重排即可，锚点不变、链接不腐：

- `ai-quickstart.Rmd` 从 Part IV 移到 Part I，紧跟 `three-doors.Rmd`；
- `judgment-claim-levels.Rmd` 从 Part III 移到 Part IV 末尾，作为五章 AI 部分的收口；
- 同步改 `index.Rmd` / 三个 part 引言 / `ai-evidence-governance.Rmd:39` 的
  "下一章" / `judgment-claim-levels.Rmd:3`，并把 quickstart 里 "this part" 改为
  "later AI-assisted part"。

公众号系列**不重编号、不拆并不改主张**：14 篇的编号与文件承担"下一篇"的承接；
在 INDEX 里加"阅读轨道"，让三条门各有顺序——门三把 08 放在 06 前（06 引用了
"前面写通讯那一篇"），把 11 放在 12/13 后（11 引用了 ceiling 与 primary 规则）。
顺手修掉 04 里合并编号后残留的"第 4/5 篇两臂"，改为"本篇伪重复/整合对照两臂"。
