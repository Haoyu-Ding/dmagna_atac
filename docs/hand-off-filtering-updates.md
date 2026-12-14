# ATAC-seq 过滤与诊断统计：实施交接

交接日期：2026-12-13。

项目目录：`/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline`。

## 实施状态（2026-12-13 更新）

已完成下文授权的第 1–5 项代码修改：

- `bin/filter_paired_alignments.py` 允许 soft clipping，默认每端 aligned query length ≥50、NM ≤6；CLI 使用 `--min-aligned-length`、`--max-nm`，保留 `--max-mismatches` 别名。
- `main.nf` 显式 stage 仓库过滤脚本并作为文件输入追踪，调用新参数；pipeline 参数为 `--min_aligned_length` 和 `--max_nm`。新增 overlap、逐步表、record 统计、诊断频数/汇总和灰度 PNG/PDF，均声明为输出并发布到 `filtered_bam/`。
- `main.nf`、`nextflow.config`、`nextflow_schema.json` 的 BigWig 默认 bin size 同步为 1，仍使用 CPM。共享该参数的 deepTools matrix 也使用此值。
- `README.md` 已说明过滤定义、分母、输出、逐步归因顺序及容器脚本接线；步骤表 `criterion` 列记录实际 NM/长度/insert size 阈值及线粒体 contig。
- 非 primary 记录单独按 alignment records 统计；只有 non-primary 的 query-name groups 不进入 pair 总数。初始 pair 数实际为含 primary 的 query-name groups，首步淘汰不完整或有歧义的组。

本地验证：在 `/private/tmp/atac-filter-py312` 临时环境使用 Python 3.12、pysam 0.22.1 和 matplotlib 3.11.2；新增 8 项测试（包含真实 BAM CLI 集成），项目全部 19 项 unittest 通过。覆盖 clipping、49/50 bp、NM 6/7 及回调 4、缺失 NM/CIGAR、插入/缺失/双端 clipping/hard clips、重叠与逐步计数守恒、孤立 primary、额外 secondary/supplementary、duplicates 诊断、空 BAM 和无 mapped primary 的绘图。已目视检查合成小样本的灰度图，`git diff --check` 和 schema JSON 解析通过。

验证命令：

```bash
MPLCONFIGDIR=/private/tmp/atac-matplotlib /private/tmp/atac-filter-py312/bin/python -m unittest discover -s tests -v
git diff --check
```

本机无 Nextflow、独立 samtools 或 Apptainer 命令，尚未执行完整 Nextflow/容器/集群验证；真实 BAM 集成通过 pysam 完成。未重建 SIF，未提交集群作业、git commit 或分支。原有 peak comparison 和其他未提交工作保留。

以下第 1–7 节保留交接时的范围、原始现状和验收要求；其中“尚未实施”等措辞描述的是本次实施前的状态。

## 1. 用户已经确认的范围

用户原话：

> 1，2，3，4，5要做，7的话我用steven的fixed gff就行，然后6和8不做；汇总一下写一份交接文档，我交给下一个对话继续

本轮只写交接文档，尚未实施下面的 pipeline 修改，也没有提交或运行集群任务。下一个对话应在此基础上实施已确认的 1–5 项，不需要重新询问是否要做这些项目。

| 原清单编号 | 项目 | 用户决定 |
| --- | --- | --- |
| 1 | 允许 soft clipping，要求每个 mate 的 aligned length ≥50 bp | 做 |
| 2 | 将 NM 阈值参数化，本次采用最大 6，可调回 4 | 做 |
| 3 | 新增过滤前 soft clipping、长度及 NM 诊断统计 | 做 |
| 4 | 新增逐步过滤损失表，同时保留可重叠的失败原因统计 | 做 |
| 5 | BigWig bin size 改为 1 bp，保留 CPM normalization | 做 |
| 6 | 完善 trimming 前后 FastQC/MultiQC 输出及接头核查 | **本任务不做** |
| 7 | 处理 IGV 的 GFF 显示问题 | 用户直接使用 Steven 的 fixed GFF；**不安排代码修改** |
| 8 | 更新运行入口、新旧结果对比汇总、试跑后扩展其他样本 | **本任务不做** |

第 8 项不做，意味着不要顺带重写 Slurm 启动脚本、设计新运行目录/恢复策略、追加跨运行对比汇总或自动扩展到所有样本。第 3、4 项本身要求的诊断结果和逐步表仍然必须产出。下一轮应先完成并验证实现，不因之前讨论过“重跑”就自行提交大规模集群任务。

## 2. 要实施的具体行为

### 2.1 Soft clipping 与最小 aligned length（原第 1 项）

- 取消“任一 mate 的 CIGAR 含 `S` 就删除整对”的规则。
- 新规则：R1 和 R2 的 **aligned query length 都必须 ≥50 bp**；任一端不足，整对删除。
- 将最小 aligned length 暴露为 pipeline 参数，默认值为 50。参数名可按现有命名风格确定。
- 采用之前分布图的口径：`M + I + = + X`；不计 `S`、`H`、`D`、`N`。这包含插入碱基，不等于纯匹配碱基数或参考基因组上的跨度。
- 50 bp 是每端各自的阈值，不是两端合计，也不是 FASTQ 原始长度阈值。
- 允许 soft clipping 不要求实际改写 read 序列或 CIGAR；不要另加一次剪切。
- 继续整对保留/整对删除，不产生只保留一个 mate 的结果。

### 2.2 NM 编辑距离阈值（原第 2 项）

- 现有规则是任一 mate 缺失 `NM` 或 `NM >4` 就删除整对。
- 将阈值接到 pipeline 参数，本次默认 **最大 NM 为 6**，即 `NM=6` 可以通过，`NM=7` 不能通过；保留设置为 4 的能力。
- `NM` 是编辑距离，包含碱基错配和插入/缺失，输出及文档应明确这一点，不把它直接标成纯 substitutions。
- 缺失 NM 继续按现有保守规则处理，但诊断统计中单列，避免混进“NM 超阈值”的解释。逐步表也应能辨认缺失和超阈值。
- 不同时更改 MAPQ、多重比对判定、线粒体、FR 方向、跨染色体、QC fail、duplicate 或 2 kb insert size 等其他保留规则。

### 2.3 过滤前诊断（原第 3 项）

统计对象是 **pair filtering 前的 mapped primary reads**：排除 unmapped、secondary 和 supplementary；duplicates 包含在内。R1、R2 作为单条 reads 计数。不要只统计完整 pairs，否则可能漏掉本应进入诊断的 primary reads。

应输出可复查的计数表，并将分布图接入 pipeline；沿用简洁的黑白/灰度风格。至少覆盖：

1. 总 mapped primary read 数，以及存在 soft clipping（CIGAR 含 `S`）的 reads 数量和比例。
2. 单条 read 的 soft-clipped bases 分布，两端的 `S` 相加；0 bp 也计入。
3. read length（不含 hard clips）与 aligned query length 分布。定义与上一节一致，便于解释 clipping 后还剩多少长度。
4. NM 编辑距离的精确频数分布，及 **`>2`、`>3`、`>4`、`>5`、`>6`** 的 reads 数量与比例；注意是严格大于。
5. 缺失 NM 的数量和比例；缺失/异常 CIGAR 如出现，也要明确计数和处理方式。

所有百分比明确写出分母。对 NM 同时给出总 mapped primary reads、NM 可用数和 NM 缺失数；若另报“占 NM 可用 reads 的比例”，应独立标注，不混用分母。空输入或没有 mapped primary reads 时，不能除零或让绘图崩溃。

优先在现有过滤阶段收集统计，避免为每个指标重复扫描大 BAM。实际实现可复用已有长度统计逻辑，但不应将样本名写死为 control/fish 两个名字。

### 2.4 逐步过滤损失（原第 4 项）

保留现有可重叠失败原因报告，并新增一张按固定顺序计算的逐步表：

| 字段 | 含义 |
| --- | --- |
| step/order | 本步名称与顺序 |
| input_pairs | 进入本步的 read pairs 数 |
| removed_pairs | 本步新删除的 pairs 数 |
| remaining_pairs | 本步后剩余 pairs 数 |
| removed_pct_of_input | 本步删除数 / 本步输入数 |
| retained_pct_of_initial | 本步剩余数 / 初始 pair 统计数 |

- 逐步表中，同一 pair 只归到首次失败的步骤，因此各步新增删除数可求和。
- 原有 overlapping counts 仍统计所有失败原因，**不能相加**；新旧两类表要明确区分。
- 过滤顺序会影响各步归因，必须随结果记录。优先沿用现有条件的判断顺序，避免为展示而改写 duplicate marking 或其他处理顺序。具体顺序是实施细节，尚未在聊天中逐项确定。
- 已应用的步骤即使删除 0 pairs，也应显示。没有可用 blacklist 文件，不启用黑名单过滤，并标为“未应用”，不要把未执行描述成“删除 0”。本任务不新增黑名单资源准备工作。
- non-primary 的移除按 **alignment records** 另表/另区展示；它不是 pairs，不能混入 pair 损失加总。有额外 secondary/supplementary records 本身不意味着删除该 pair 的 primary mates。
- 对缺失或有歧义的 primary mate，保留现有整组淘汰行为，并在逐步统计开头明确交代。
- “一端失败导致整对丢弃”是整对过滤策略，不再额外重复算作独立损失。
- 最终需满足：每一步 `input_pairs = removed_pairs + remaining_pairs`；上一步剩余等于下一步输入；初始数等于总删除数加最终保留数。

本次软剪切不再是独立删除原因，因此旧指标布局可兼容，但不能让 `pairs_failed_soft_clipped` 暗示新规则仍按任何 `S` 删除。soft clipping 的存在应在诊断里记录，实际过滤失败应标为 aligned length 不足。

### 2.5 BigWig（原第 5 项）

- 将 `bigwig_bin_size` 默认值从 10 改为 **1**，仍可配置。
- 保留 `bamCoverage --normalizeUsing CPM`，不加 smoothing，不改成未归一化 coverage。
- 同步参数默认值、schema 和相关说明，检查 `main.nf` 中所有共享这个参数的位置，避免同一参数说明互相矛盾。
- Steven 说的 “just lower peak size”，结合其后关于窗口/bin size 的问题，主要是在讨论轨道信号峰高偏低。这里的行动是提高 coverage 分辨率，**不表示已确认需要改 MACS 峰宽、峰调用阈值或其他 peak 参数**，也不保证 1 bp 会提高所有位置的峰高。

## 3. 当前代码入口及必须注意的接线

以下是交接时读取到的现状，后续实施前以实际文件为准：

| 文件 | 当前状态 / 相关职责 |
| --- | --- |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/bin/filter_paired_alignments.py` | `_pair_failures` 汇总可重叠失败原因；`filter_bam` 按 query name 分组并整对输出；NM 默认 4，任何 soft clipping 都淘汰；尚无逐步损失或诊断分布输出。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/main.nf` | `FILTER_BAM` 在约第 167 行；硬编码 `--max-mismatches 4 --max-insert-size 2000`。`BAM_COVERAGE` 在约第 223 行，已有 CPM 和可配置 bin size。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/nextflow.config` | `bigwig_bin_size = 10`；待加入本次过滤参数。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/nextflow_schema.json` | BigWig 默认仍为 10；需要补入过滤参数的类型、范围和说明。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/bin/plot_read_lengths.py` | 已有未跟踪的独立脚本：按 mapped primary reads 统计长度和 soft clipping，包含 duplicates；目前 CLI 固定接收 control/fish 两个 BAM，尚未接入 pipeline。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/tests/test_plot_read_lengths.py` | 已有长度口径、非 primary 排除及 clipping 分组测试，可参考/复用。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/containers/dmagna-atac.def` | 构建时把过滤脚本复制进 `/opt/dmagna-atac/bin/`。 |
| `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline/README.md` | 已有未提交修改，若补充本次行为说明，保留其原有修改。 |

**不能只改本地 Python 文件就认为 pipeline 已采用新逻辑。** 当前 `FILTER_BAM` 调用的是容器内的 `/opt/dmagna-atac/bin/filter_paired_alignments.py`；现有 SIF 不会自动获得仓库中的新版本。实施时应解决脚本接线，例如把仓库脚本作为 Nextflow 文件输入显式 stage 到任务中并调用它，使修改能被任务使用和追踪。若选择重建容器，应如实说明构建状态，不声称现有 SIF 已更新。这个必要接线属于 1–4 项的实现，不代表授权重写 Slurm 运行入口。

现有 `FILTER_BAM` 的大致顺序为：

`collate → fixmate → sort → markdup（仅标记）→ collate → Python 整对过滤 → sort/index/flagstat`

`samtools markdup` 当前没有 `-r`，名为 `.deduplicated.bam` 的中间文件仍包含标记为 duplicate 的记录。不要因文件名误以为 duplicates 在诊断之前就被物理删除。

新增统计应声明为 Nextflow 输出并发布，不只留在临时 work 目录里。建议将每样本的 overlapping metrics、逐步表、诊断频数表和分布图放在现有过滤/QC 输出体系中；文件名可按项目风格确定。无需为此修改 FastQC/MultiQC 流程或创建第 8 项的跨运行汇总功能。

## 4. 验收重点

下一轮需要实际验证行为，而不只是确认 CLI 能运行：

- 有 `S` 但两端 aligned length 均满足阈值的 pair，不应仅因 clipping 被删除。
- 49/50 bp 边界正确；任一端失败时整对不输出；151 bp 的原始长度不能掩盖 aligned length 不足。
- NM=6/7 边界正确；调回 4 时边界也正确；缺失 NM 单独计数。
- CIGAR 含插入、缺失、双端 soft clipping、hard clipping 时，长度定义和已有图保持一致。
- 单 pair 同时触发多个原因时，overlap 表可多次计入，逐步表只计一次；所有守恒关系成立。
- non-primary records 不混入 pair 单位；完整 primary pair 附带 secondary/supplementary 时，仍按 primary 的过滤结果处理。
- 诊断分母、duplicates 的包含方式和单 reads / pairs 单位一致；空输入可处理。
- pipeline 真正调用修改后的脚本；新增输出接入发布；1 bp BigWig 继续使用 CPM。

现有项目使用 Python `unittest`。根据实现补充必要的过滤行为测试及小型 BAM 集成验证；不需要为本次任务创建另一套大型测试框架。若本机缺少 pysam/Nextflow/Apptainer，要准确区分已完成的本地验证与尚未完成的容器/集群验证。

## 5. 背景数字与讨论的边界

以下是旧规则的历史结果，用来解释修改动机，不是本次新阈值已经跑出的结果：

| 样本 | raw reads（R1+R2） | 原始 pairs | 最终保留 pairs | 最终保留率（相对 raw） |
| --- | ---: | ---: | ---: | ---: |
| control_r4 | 250,269,898 | 125,134,949 | 4,328,972 | 3.46% |
| fish_r4 | 196,437,602 | 98,218,801 | 2,048,031 | 2.09% |

旧 overlap 表中 control/fish 的 `pairs_failed_soft_clipped` 分别为 71,139,397 / 40,797,733；`pairs_failed_duplicate` 分别为 62,298,643 / 40,100,653。它们彼此重叠，不能据此断言放松某一项就能恢复同样多 pairs，也不能把全部损失都归因于 duplicates。

Steven 已同意尝试 50 bp per mate，并表示最大 6 个 mismatches 看起来合理；代码实际对应 NM，应明确口径。Siva 要求逐步损失统计，并建议检查不同 NM 阈值、soft clipping 及 aligned length。50 和 6 都是已同意实施的试验设置，不是已经通过结果验证的最终最优阈值。

## 6. Fixed GFF、环境与已有工作

- 用户将直接使用 Steven 提供的 fixed GFF，本任务不生成、修复或自动替换 GFF，也不顺带改 TSS 注释。此前聊天提到的服务器目录是 `/vsc/home/t1_data_2023_03/LAB_HaoyuD/reference/`，具体文件名及修正内容尚未核实，不要猜测。
- 用户明确要求集群依赖使用 `module load`，不要提出在集群新建 conda 环境。保留现有 Nextflow/Apptainer 使用方式。
- 本地工作区不是集群计算节点。本任务尚未建立可用于执行 VSC 作业的连接，不要声称已申请节点、已重跑或已获得新结果。
- 不提交 git commit、不新建分支，除非用户另行要求。
- 工作区已有其他修改和未跟踪文件，尤其是 peak comparison 相关的 `bin/compare_peak_settings.py`、`tests/test_compare_peak_settings.py`、`docs/peak-setting-comparison.md` 和 `docs/hand-off-peak-postprocessing.md`，以及 README、已有图片、`output/`、`tmp/` 等。保留这些工作，不把另一份 peak 后处理交接的任务混进本次过滤修改。

## 7. 可直接给下一对话的说明

请先阅读本文件，在现有 ATAC pipeline 中实施用户已确认的 1–5 项：允许 soft clipping 并要求每端 aligned query length ≥50 bp；将 NM 编辑距离阈值参数化且本次默认 6；加入过滤前 mapped primary reads 的 clipping/长度/NM 诊断表及分布图；加入守恒、单位清楚的逐步过滤表并保留 overlap 表；将 CPM BigWig 默认 bin size 改为 1 bp。解决容器内过滤脚本与仓库修改的接线问题，补充必要验证及行为说明。第 6、8 项不做；fixed GFF 由用户直接使用，不安排相关代码修改。保留现有未提交工作，不擅自提交集群作业或扩展到其他任务。
