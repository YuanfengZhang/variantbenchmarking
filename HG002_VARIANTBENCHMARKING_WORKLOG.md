# HG002 nf-core/variantbenchmarking 工作记录

## 1. 工作概要

本记录归纳在当前 `nf-core/variantbenchmarking` 仓库中，为 HG002 DeepVariant 小变异和 Manta 结构变异评价所做的流程源码修改、输入准备、运行故障修复、结果核验及交付边界。

- 仓库：当前 `variantbenchmarking` 工作目录
- 工作分支：`local`
- 基线提交：`0db592629fb47380418706a6c73d581360abc91e`
- 工作状态：修改保留在工作树，未 commit/push
- 正式运行输出：`output/HG002_GIABv5q_20261022/`
- 本地保留文档：固定输入、运行环境及逐步复现方式见 `resources/hg002_benchmarking/README.md`；正式准确率和科学解释见 `resources/hg002_benchmarking/RESULTS.md`。两文件已被 Git 忽略，不随代码分发。

目标不只是让流程结束，而是确保：(1) 显式本地参考可用于完全离线分析；(2) 汇总 TP/FP/FN 符合工具定义；(3) truth/query 预处理和不同 SV 工具的评分口径可解释；(4) 运行可恢复，成功、失败重试与未评价区域均可审计。

## 2. 分析输入及固定口径

### 2.1 输入

| 用途              | 输入                                                                                |
| ----------------- | ----------------------------------------------------------------------------------- |
| 参考 FASTA        | `${BENCHMARK_FASTA}`                                                                |
| 参考 FAI          | 上述 FASTA 加 `.fai`                                                                |
| 小变异 truth      | `GIAB_TRUTH_DIR/HG002_GRCh38_v5.0q_smvar.vcf.gz`                                    |
| 小变异 BED        | 同目录 `HG002_GRCh38_v5.0q_smvar.benchmark.bed`                                     |
| SV truth          | 同目录 `HG002_GRCh38_v5.0q_stvar.vcf.gz`                                            |
| SV BED            | 同目录 `HG002_GRCh38_v5.0q_stvar.benchmark.bed`                                     |
| DeepVariant query | `SMALL_QUERY_VCF`                                                                   |
| Manta query       | 同一 Sarek 输出根目录下 `variant_calling/manta/HG002/HG002.manta.diploid_sv.vcf.gz` |

公共 VCF、BED、FASTA、索引均只读。没有修改 Sarek 工作树，也没有用本次流程覆盖公共 truth/reference 文件。

### 2.2 评价口径

- Small truth 和 DeepVariant 原始样本名为 `HG002`；Manta 样本名为 `HG002_HG002`。配置样本表选择样本，并在流程内统一报告标签。
- `truth_id=GIABv5q`，避免汇总器按点号拆解文件名时误认 caller。
- Small 主分析 `small_pass` 使用 DeepVariant PASS/`.`；`small_all` 保留全部 query FILTER 作为补充。两模式都继续要求 ALT GT，故“ALL FILTER”不代表把无变异 GT 的条目当作变异。
- Hap.py 使用 `--engine=vcfeval --gender male`，不 squash ploidy；独立 RTG 使用 `Threshold=None`。
- SV 最小长度设为 50 bp，truth/query 阈值同时应用。Truvari、Wittyer、SVanalyzer、BND 分别按工具能处理的输入子集运行，不强把其不同单位拼成单一总分。
- `sv_bnd` 的报告单位为 breakend，不是完整 SV 事件。
- GIAB v5.0q 是 draft assembly-based benchmark；报告将工具支持范围、复杂区域和输入子集限制一并列出。

## 3. 流程源码改动

### 3.1 显式本地参考及离线 profile

**原问题：**主入口直接从 `genome` preset 派生 FASTA/FAI/dictionary，显式本地参数有被覆盖的可能；online iGenomes 和机构配置也会使本地任务隐式依赖网络。

**改动：**

- `main.nf`：改为显式 `params.fasta`、`params.fai`、`params.dictionary` 优先；仅未提供时才调用 `getGenomeAttribute()`。
- `nextflow.config`、`conf/local.config`：新增 `local` profile；设置 `igenomes_ignore=true`、`igenomes_base=null`、`custom_config_base=null`，阻断 iGenomes 校验/下载和在线机构配置。
- `nextflow_schema.json`、`docs/usage.md`：补本地 FASTA/FAI 说明，修正把参考参数错误描述成 BWA index 的文案。
- `subworkflows/local/utils_nfcore_variantbenchmarking_pipeline/main.nf`：缺少本地 FASTA/FAI 且没有有效 genome 参考时明确失败，不自动下载一套替代参考。
- `workflows/variantbenchmarking.nf`：将用户提供的 dictionary 传给非 liftover 分支；liftover 分支继续使用同一显式参考路径。
- `subworkflows/local/prepare_references/main.nf`：只在 small/snv/indel 的 RTG vcfeval 确实需要时构建 SDF；BND-only 不额外构建 SDF。

本次 `genome=GRCh38` 只供现有 canonical contig 过滤逻辑使用，不充当参考下载来源。实际评价始终使用上表的用户指定 FASTA。运行 profile 为 `local,docker`，Nextflow `NXF_OFFLINE=true`，每个容器 task 使用 `--network none`，镜像预先缓存。

### 3.2 修正 hap.py 指标列与 TP 文件标签

**原问题：**合并器曾将 `TRUTH.TOTAL` 作为 truth TP，并错误放置 truth/query TP；输出的 TP VCF tag 也曾互换，导致数字虽可生成但列的科学含义不对。

**改动：**

- `bin/merge_reports.py`：`TRUTH.TP → TP_base`、`QUERY.TP → TP_comp`；truth/query total 分别保留，不再借用 total 填 TP。
- Hap.py 0.3.15 compact summary 实际不含 `QUERY.TP`。兼容路径用 `QUERY.TOTAL - QUERY.FP - QUERY.UNK` 推导，并由原始 extended CSV 的 `QUERY.TP` 独立核验。
- `subworkflows/local/happy_benchmark/main.nf`：truth TP VCF 标记 `TP_base`，query TP VCF 标记 `TP_comp`。
- 同一汇总器的 SVanalyzer 解析：DTP 用作 truth TP，新增 PTP 解析为 query TP；不再把 DTP 复制到两个 TP 列。
- Truvari refined variant summary 通过独立的 `truvari_refine` 标签汇总；不把原始 tagged TP/FP/FN 伪称 refined 结果。

### 3.3 规范化/拆分后先排序、再建立索引

**原问题：**bcftools `norm` 左对齐会使记录坐标回退；`split_multiallelic`/`normalize` 后直接生成 TBI，会触发真实的 `Unsorted positions` 错误。

**改动：**

- `subworkflows/local/prepare_vcfs_truth/main.nf` 和 `prepare_vcfs_test/main.nf`：truth/query 两侧的 SPLIT 与 NORM 输出后分别调用 `BCFTOOLS_SORT`，再用排序输出和索引进入后续流程。
- `conf/modules.config`：为两种排序 task 配置 BGZF/TBI；拆分与规范化阶段不再在排序前写索引。
- 合成 fixture 精确复现“2000 后跟 1”坐标回退，确认旧链会失败；修复后 2 SNP、1 INDEL 的记录守恒、顺序和索引均通过，并完成真实分层 小区域测试。
- 未修改上游 `BCFTOOLS_NORM` 模块接口，也未通过丢弃问题记录或更改 REF 绕开排序错误。

### 3.4 Truvari 阈值、refine 与结果发布

**原问题：**阈值原先硬编码为 0；完整 benchdir 在发布整理过程中被移动，不能可靠地在同一 task 内继续 refine；refined variant、region 结果不能和原始 bench 混为一谈。

**改动：**

- `nextflow.config`、`nextflow_schema.json`：新增 `truvari_sizemin`、`truvari_sizefilt`、`truvari_refine` 参数。
- `resources/hg002_benchmarking/hg002.config`：本次设 baseline 与 query 的最小长度均为 50 bp；采用 `--pick ac --passonly --refdist 2000 --chunksize 5000 --dup-to-ins --max-resolve 1000000 --no-decompose`。`--pick ac` 不等于 GT-exact TP，GT concordance 独立报告。
- `modules/nf-core/truvari/bench/main.nf`：bench 输出保留为完整 `.benchdir`；按开关在同一个 task 执行 `truvari refine --threads ${task.cpus} ... --use-original-vcfs`；原始输出、refined variant summary、refined region summary 分开发布。
- `subworkflows/local/sv_benchmark/main.nf`、`bin/merge_reports.py`、`subworkflows/local/report_benchmark_statistics/main.nf`：refined variant summary 独立汇总，并复用适用的 datavzrd 模板。Region summary 保持独立的区间分类单位，不套 variant 分母公式。

### 3.5 BND 接线、一次分解与工具参数

- `workflows/variantbenchmarking.nf`：`bndeval` 纳入 truth 必需方法验证，并真正调度 `RTGTOOLS_BNDEVAL`；兼容 structural 分支既有 `rtgtools` 名称。
- `subworkflows/local/sv_vcf_conversion/main.nf`：删除 query conversion 路径中提前重复的 `svdecompose`；统一由 truth/test 预处理各执行一次。
- BND-only 不产生 vcfeval SDF。结果按 breakend 输出，不将多断点分解后的数值称为事件数。
- Wittyer 配置修正为实际容器支持的 `--em gm --mm ac`；使用空 included-filter 列表。Event 与 Base 作为不同统计单位单列。
- 对多个严格解析器不接受的闭包/通道变量名做无语义改变的重命名，如 `ch_bed`、`ch_liftover`、`entry`，避免流程 compile/channel 接线问题。

### 3.6 Hap.py 分层与内部 RTG 内存

- `modules/nf-core/happy/happy/main.nf`：官方分层 TSV 内含嵌套相对 BED 路径；在容器 task 内从实际 staged BED 所在目录解析路径并生成 task-local TSV，不写宿主机不可见的绝对路径。
- Hap.py 镜像内 RTG 3.12.1 会按宿主机约 1 TiB 内存探测，未自动遵从 128 GiB 容器限制。成功 task 现显式导出 `RTG_MEM=task.memory×75%`；本次 heap 为 98,304 MiB，容器上限为 131,072 MiB。
- 曾有 hap.py 内部子进程返回 137。之后的配置已约束 heap；没有取得该次 cgroup OOM event，因此记录为失败与内存设置证据，不断言已证明内核 OOM 根因。

### 3.7 参数 schema 与报告

- 在 schema 增加 Truvari 参数校验，并更新本地参考帮助文本。
- 保留适用的 MultiQC、datavzrd、图表、trace、timeline、execution report、DAG、软件版本和 BCO provenance。
- `truvari_refine` 使用现有 Truvari datavzrd 模板，但表格仍有独立 tool ID，不与原始 bench 的语义混淆。

## 4. HG002 本地分析配置和派生输入

新增目录 `resources/hg002_benchmarking/`，把本次服务器输入、模式参数、资源准备、runner、原始数据审计和结果报告放在流程专用区域，不把这些样本绝对路径写入通用 pipeline 默认值。

### 4.1 七种正式模式

| 模式            | 方法                   | 评价定位                                                |
| --------------- | ---------------------- | ------------------------------------------------------- |
| `small_pass`    | hap.py + RTG vcfeval   | DeepVariant PASS/`.` 主分析；189 项官方分层             |
| `small_all`     | hap.py + RTG vcfeval   | DeepVariant 全 FILTER 补充分析；189 项分层              |
| `sv_bench`      | Truvari bench          | 已知长度、工具兼容非 BND 子集；保留局部小变异上下文     |
| `sv_refine`     | Truvari bench + refine | 序列完整或可由指定参考可靠解析的子集；原始/refined 分开 |
| `sv_wittyer`    | Wittyer                | 结构比较辅助；Event、Base 分开                          |
| `sv_svanalyzer` | SVanalyzer             | 至少 50 bp、序列可解析子集                              |
| `sv_bnd`        | RTG bndeval            | BND/breakend 补充评价，不当作事件级结果                 |

### 4.2 输入审计与数据安全

- `prepare_inputs.py` 对输入和 FASTA 计算 SHA256、逐条完整检查 REF（忽略 soft-masking 大小写），验证排序和 BED 边界，并生成派生 VCF、manifest 和覆盖表；既有签名变化时拒绝复用旧产物。
- 参考比较确认指定 FASTA 与 Sarek 调用参考的 **24 条 canonical 序列**完全相同；未把该结论扩展到非 canonical contig。
- 四份原始 VCF REF 检查计数：small truth 5,945,525、SV truth 6,268,852、DeepVariant 6,100,088、Manta 8,506。两份 truth 各有 1 条 REF 不兼容记录，落在相应 BED 及 ±5 kb 上下文外；仅从派生副本排除。两个 query 全部 REF 通过。
- BED：small 28,797 区间、2,739,407,815 bp；SV 9,658 区间、2,756,244,708 bp。
- Manta 8,506 条记录中，452 条 INS 缺可靠精确长度/完整序列；不将 LEFT/RIGHT 片段相加或用 END−POS 伪造插入长度。超过 1 Mb 的 symbolic allele 不展开成巨型序列。
- 官方 GRCh38 v3.6 stratification 归档经官方 MD5 和 SHA256 校验，189 项；解包器检查路径安全，不执行下载内容。
- `derived/manta.coverage.tsv` 等文件记录输入过滤、长度、BED、类型和工具适用资格。资格计数不是工具最后的评分分母。

## 5. 运行恢复与审计机制

### 5.1 Runner

`scripts/hg002_benchmarking/run_benchmark.sh`：

- 固定 Nextflow 26.04.6、离线环境、本地 tmp 和该模式的 work/outdir。
- 每模式使用 `flock`、独立日志、run name 和 work 路径，防止同模式意外重复运行。
- Nextflow 26.04.6 对自定义 run name 的恢复行为不能满足本项目预期。runner 先从 `.nextflow/history` 将指定 run name 解析为 session UUID，再以明确 UUID 执行 `-resume`；裸 `-resume`/`last` 仅指该模式。
- workflow 结束后再次读取对应 run 的 history；必须是 `OK` 才返回成功，失败时不让后续模式假成功地继续。
- runner 的名称解析、恢复选择、非零退出和 history 状态由隔离测试验证。

### 5.2 结果、排序、运行和报告审计

新增脚本包括：

- `audit_results.py`：独立解析 hap.py、RTG、Truvari、Wittyer、SVanalyzer 原始结果，对账汇总计数/指标/分母；检查 history、trace、实际命令和 heap、189 项分层、BND 接线及复杂区域警告。
- `audit_preprocessing.py`：逐记录验证 SPLIT/NORM 排序前后记录数与顺序无关 SHA256 守恒，输出排序及 TBI 随机访问；比较 PASS/ALL 经 GT 筛选后的 query 有序记录流。
- `audit_reference.py`、`audit_small_filters.py`、`summarize_coverage.py`、`prepare_stratifications.py`：输入/参考/过滤/覆盖和官方分层的准备检查。
- `check_reports.py`：检查 MultiQC/datavzrd HTML、本地资源、PNG、execution report/timeline/trace/DAG 和 BCO JSON；不请求外部资源，也不宣称浏览器端交互通过。
- `collect_provenance.py`：保存实际容器不可变 ID、RepoDigests（若存在）、实际软件元数据、history/session/run name、命令签名、文件 SHA256 和已跟踪修改补丁。

审计保留 trace 中每次尝试。small 两模式各有 2 次 `VCF_TO_CSV` 退出 137，之后 Nextflow 自动重试成功。通过 Nextflow retry 日志、同一 process、同一 `.command.sh` SHA256、相同 staged 输入路径及最终 `.exitcode=0` 逐个确认；报告将失败尝试作为 recovered failure 单独列出，不声称所有尝试都零失败，也不因同名 task 就认定成功重试。

## 6. 过程中发现的关键问题及修复

1. **本地 FASTA 被在线 preset/校验路径牵连**：显式参数优先级、离线 profile 与缺失参考错误处理修复；真实本地参考模式和无 genome preset 的合成 fixture 均验证。
2. **hap.py TP 与 total 混用、truth/query 标签相反**：改解析映射和 VCF 标签，用小型回归 fixture 与真实工具输出独立核验。
3. **规范化改变坐标顺序，直接索引失败**：truth/query 的拆分和规范化后加独立排序；合成复现旧错误，真实 小区域测试 确认执行链。
4. **Truvari 阈值及 refine 发布不完整**：引入两侧 50 bp 阈值、同 task refine、完整 benchdir 和分离的 variant/region summary。
5. **BND 流程未真正走 bndeval、query 重复 svdecompose**：补调度与参数验证，将转换各收敛为一次，不为 BND 单独构造 SDF。
6. **嵌套 GIAB strata 路径容器内不可直接解析**：在 hap.py task 里解析 staged BED 并生成本地 TSV；正式分析观察到全部 189 项。
7. **RTG heap 自动识别使用宿主机内存**：heap 限制到 task memory 的 75%，避免报告/工具默认行为超出容器预算。
8. **恢复名称可能选错 workflow session**：runner 将名称明确映射 UUID，并要求 history `OK`；避免按全局 last 恢复。
9. **重试 task 被误认为整体失败或反过来被掩盖**：审计增加失败/成功尝试的内容匹配和 retry 证据，不丢弃失败记录。
10. **工具外层 shell 的 `set -e` 未阻止命令链继续**：复现了工具顶层 shell 中失败命令之后仍可能执行后续命令。README 复现流程改由显式 `bash` 脚本运行，重要审计还通过 Python `subprocess.run(check=True)` 逐步 fail-fast。

## 7. 最终结果概要

详细分母、region summary、各 SV 原始指标和限制见 `resources/hg002_benchmarking/RESULTS.md`。下表中 P/R/F1 为百分数。

### 7.1 Small

| 方法/单位        |   TP_base |   TP_comp |      FP |      FN | Precision |  Recall |      F1 |
| ---------------- | --------: | --------: | ------: | ------: | --------: | ------: | ------: |
| hap.py SNP       | 3,548,192 | 3,530,310 |  13,132 | 111,513 |   99.6294 | 96.9530 | 98.2730 |
| hap.py INDEL     |   833,334 |   829,569 |  85,702 | 115,759 |   90.6364 | 87.8032 | 89.1973 |
| 独立 RTG vcfeval | 4,347,180 | 4,347,610 | 144,635 | 261,645 |     96.78 |   94.32 |   95.54 |

`small_pass` 与 `small_all` 指标完全相同。两模式 query 在 ALT GT 过滤后均为 4,804,236 条记录，顺序敏感记录流 SHA256 相同；因此这种一致性由输入核验支持，而不只是表中四舍五入数值相同。hap.py INDEL 另有 1 条 UNK，不进入评分 query TP+FP 分母。

独立 RTG 每个模式均警告 **104 个 Evaluation too complex 区域不会纳入结果**。复杂区域清单分别保存在 `derived/results_audit.all.json` 的两个 small execution 条目中。RTG 成功退出不代表这些区域已评分。

### 7.2 Structural variants

| 方法/统计单位                               | TP_base | TP_comp |        FP |        FN | Precision |  Recall |      F1 |
| ------------------------------------------- | ------: | ------: | --------: | --------: | --------: | ------: | ------: |
| Truvari bench（主结构子集）                 |   5,213 |   4,971 |       476 |    22,932 |   91.2612 | 18.5219 | 30.7941 |
| Truvari 原始 bench（refine 输入子集）       |   5,211 |   4,980 |       479 |    22,934 |   91.2255 | 18.5148 | 30.7822 |
| Truvari refined variant（同一 refine 子集） |   5,311 |   5,022 |       437 |    22,834 |   91.9949 | 18.8701 | 31.3166 |
| Wittyer Event                               |   2,426 |   2,150 |     3,215 |    25,733 |   40.0746 |  8.6154 | 14.1819 |
| Wittyer Base                                | 922,445 | 922,445 | 3,535,300 | 4,571,585 |   20.6931 | 16.7900 | 18.5383 |
| SVanalyzer 序列子集                         |   5,528 |   5,148 |       332 |    22,653 |   93.9400 | 19.6200 | 32.4551 |
| RTG bndeval（breakend）                     |  10,609 |  10,098 |     1,675 |    45,743 |   85.7700 | 18.8300 | 30.8800 |

Truvari refine 的 region summary 是区间分类结果，不与上表 variant 分母混算。Wittyer Base 是碱基单位；bndeval 是 breakend 单位；SVanalyzer 是可解析序列子集。这些行不是同分母方法排名。Giab truth、BED 与 Manta 可用记录覆盖数和排除细目见 `RESULTS.md` 及 `derived/manta.coverage.tsv`。

## 8. 最终验证与已知边界

- 七种正式模式的当前 run 均在 Nextflow history 中为 `OK`。
- 原始工具输出与流程汇总共 **17 行**独立对账；计数身份和指标公式检查通过。
- 两 small 模式各自的 truth/query × SPLIT/NORM 四项排序均通过记录守恒、有序输出和 TBI 可读检查；PASS/ALL 的 GT 过滤后 query 记录流完全相同。
- 官方 strata：每个正式 small 模式均观察到 **189/189** 个预期 subset。
- 共 **39 项**本地 unittest 通过：10 项汇总/输入边界、9 项 runner、4 项预处理排序、4 项 heap、6 项 retry、2 项复杂区域警告解析、4 项真实 Nextflow preview。真实排序失败已由合成 fixture 重现并回归。
- 七模式静态报告检查通过：**99 张 PNG** 完整性/尺寸、MultiQC 与 datavzrd 共 20 个 HTML 页面及本地资源、execution report/timeline/trace/DAG 和 BCO JSON。
- 最终 provenance：**16 个容器镜像**、**115 个文件校验和**；记录 334 个最终成功/缓存 task 和 4 个已恢复失败尝试。已跟踪文件差异保存在 `derived/local.changes.patch`；新增文件单独留在工作树并记录 SHA256。
- 完整的上游 nf-test 套件没有运行，不宣称全套 nf-test 通过。
- Chrome 150/140 及系统 Chrome 启动失败，观察到 SIGTRAP，根因未确认；未关闭 sandbox，也未取得浏览器截图。静态 HTML 检查和 PNG 检查不替代浏览器视觉/交互验收。
- RTG 复杂区域、GIAB v5.0q draft 状态、Manta 未知精确长度 INS、工具输入子集及统计单位都会限制结果解释。不得将可解析子集指标包装成全 Manta 性能。
- 未 commit/push；公共输入、Sarek 工作树和有效 Nextflow work/cache 均保留。

## 9. 关键文件索引

### 流程源码

- 本地参考、配置、schema：`main.nf`、`nextflow.config`、`nextflow_schema.json`、`conf/local.config`、`docs/usage.md`
- 全局方法分派、BND 与 reference：`workflows/variantbenchmarking.nf`、`subworkflows/local/prepare_references/main.nf`
- hap.py 汇总与运行：`bin/merge_reports.py`、`subworkflows/local/happy_benchmark/main.nf`、`modules/nf-core/happy/happy/main.nf`
- truth/query 预处理与排序：`subworkflows/local/prepare_vcfs_truth/main.nf`、`subworkflows/local/prepare_vcfs_test/main.nf`、`conf/modules.config`
- SV：`modules/nf-core/truvari/bench/main.nf`、`subworkflows/local/sv_benchmark/main.nf`、`subworkflows/local/sv_vcf_conversion/main.nf`、`subworkflows/local/wittyer_benchmark/main.nf`、`subworkflows/local/report_benchmark_statistics/main.nf`

### 本次分析资源、审计和报告

- 样本表、参数：`resources/hg002_benchmarking/*.csv`、`*.params.yaml`、`hg002.config`
- 输入准备与覆盖：`scripts/hg002_benchmarking/prepare_inputs.py`、`summarize_coverage.py`、`audit_reference.py`、`audit_small_filters.py`
- runner：`scripts/hg002_benchmarking/run_benchmark.sh`
- 审计：`audit_results.py`、`audit_preprocessing.py`、`check_reports.py`、`collect_provenance.py`
- 面向用户的复现与结果：`resources/hg002_benchmarking/README.md`、`resources/hg002_benchmarking/RESULTS.md`
- 自动回归：`tests/local/`

正式审计文件：

- `resources/hg002_benchmarking/derived/results_audit.all.json`
- `resources/hg002_benchmarking/derived/preprocessing_audit.all.json`
- `resources/hg002_benchmarking/derived/report_checks.json`
- `resources/hg002_benchmarking/derived/software_and_run_manifest.json`
- `resources/hg002_benchmarking/derived/local.changes.patch`

## 10. 现代 hap.py 集成（2026-10-28 历史阶段，当时尚未验收完成）

本节至后续阶段按时间保留实验记录；历史候选标签、构建说明和恢复策略不是当前使用指令。当前 HAPPY/PREPY 使用指定 GHCR 版本 tag，旧构建材料仅本地保留并忽略分发。

分支 `integrate/modern-happy`。独立配置 `conf/modern_happy.config` 同时覆盖 PREPY/HAPPY，使用本机镜像标签 `quay.io/local/variantbenchmarking-happy:ae19c9734723`，已核实完整 ID 为 `sha256:ae19c9734723d6f8ef3710efae6a5d08b983900e3a54b8e089e0e88e78eb1e55`。禁止拉取、容器禁网；默认配置不变。模块新增版本覆盖，默认仍为 0.3.15。

- 原有本地回归退出0；新增配置测试2/2通过。
- 小区间完整流程通过：63成功、20缓存、0失败。产物 本地私有证据（不分发），日志 本地私有证据（不分发）。
- 小区间与旧 summary 的 SNP/INDEL × ALL/PASS 四行六项计数精确一致，证据 本地私有证据（不分发）；这不等于全部分层/ROC或全量科学等价。
- 首次裸镜像ID被Nextflow补成quay.io引用；随后重复network参数导致容器启动125。两次失败均保留，未执行hap.py计算；修复后才取得上述通过结果。
- 全量small_pass失败：session `65207151-1a6e-4258-a5bf-adc17663b819`，36任务成功、1失败。日志 本地私有证据（不分发）；任务目录 本地私有证据（不分发）。未获得全量结果，不宣称189分层或下游报告通过。
- 原生preprocess拒绝合法长度的AD：`chr7:69233581` 有 `ALT=CTTT,CTTT`、`GT=2/1`、`AD=0,8,13`，去重后的内部variation仅一个，缓冲容量2，读取原始AD长度3而失败。两记录复现保存于 本地私有证据（不分发）；只把第二个ALT改为CTT，保留AD及header，原生命令成功。没有修改正式输入。
- 候选补丁 本地历史 AD 容量补丁（不分发） 按原始 `line->n_allele` 保证容量，保留getAD越界检查；尚未应用、编译或验收。不得把候选当成已修复镜像。

后续：在合法源码构建上下文应用候选，增加重复ALT真实读取器回归、内存安全检查，生成独立派生镜像及身份清单；重新跑小区间，再以明确session恢复全量，完成计数/指标/分层/重复记录和报告审计。不删除或截断AD绕过错误，不修改golden。

### 10.1 AD 修复验证与重建（2026-10-28）

用户授权验证修复、重建镜像并继续。未修改保留 hap.py 工作树；在基镜像内部应用单行补丁，完整增量构建/安装，test_haplotypes 报告无错误。首次编译因 `n_allele` 类型与 std::max 不匹配失败，显式 int 转换后重建成功，失败日志保留。

- 新本地镜像：`quay.io/local/variantbenchmarking-happy:ad-capacity-v1`。
- 完整ID：`sha256:5ea814ff6563d1b374824c6602fd3e90d68bb954af9bac62c3a749c088ebab3a`；inspect保存于 本地私有证据（不分发）。
- 独立合成回归 本地历史重复 ALT 合成验证脚本（不分发，非当前测试入口）：原镜像明确容量错误退出1，修复镜像退出0；原始chr7真实两记录也通过同参数preprocess。
- 构建配方及修复脚本仅保留本地历史材料，不随当前交付分发；补丁已加入必要int转换；原始镜像不覆盖。
- `conf/modern_happy.config` 已指向修复镜像，版本标识 `development+ad-capacity-v1`；配置回归2/2通过，diff检查通过。
- 自动继续脚本 本地私有证据（不分发）：先运行修复版小区间及旧基线六计数对账，通过后恢复全量session `65207151-1a6e-4258-a5bf-adc17663b819`。本条仅记录启动，未宣称这些端到端步骤完成。独立的小区域修复输出与全量修复输出均保留历史路径，不作为当前命令入口。

### 10.2 修复版端到端与资源恢复

修复版小区间成功，自动六计数对账通过，随后自动恢复全量。全量越过原AD错误，在RTG vcfeval阶段退出1，诊断为 `There was not enough memory available for the task`。当时24线程、容器128GiB、RTG_MEM=98304M；没有取得cgroup OOM证据，不将其描述为内核kill。

原失败任务 本地私有证据（不分发）；日志 本地私有证据（不分发）。2026-10-28继续以8线程、容器256GiB、预期RTG heap192GiB恢复，评分参数/正式输入不变。资源配置 本地私有证据（不分发），日志 本地私有证据（不分发），输出 本地私有证据（不分发）。该轮已启动，尚未验收。

### 10.3 RTG 启动器实际堆契约修复

上一轮资源恢复仍失败。核实实际命令后发现：简单进程selector未覆盖既有正则资源配置，RTG_MEM仍为98304M；更关键的是基镜像RTG启动器固定 `-Xmx4g`，忽略RTG_MEM。因此之前192GiB仅是预期，未实际生效。

派生镜像 `quay.io/local/variantbenchmarking-happy:ad-capacity-rtgmem-v2` 将启动器改为 `-Xmx"${RTG_MEM:-4g}"`。以RTG_MEM=256M执行bash -x，确认真实java参数为-Xmx256M，RTG version报告可用堆0.2GB。历史构建配方和完整进程名资源配置仅保留本地，不随当前交付分发。

已再次恢复全量，日志 本地私有证据（不分发），输出 本地私有证据（不分发）。本条不宣称全量完成；需进一步核对实际task的线程、容器内存及heap。

### 10.4 全量完成与科学差异（2026-10-28）

RTG_MEM 修复版全量评分已完成；首次报告转换因 6GiB OOM 的两个 `VCF_TO_CSV (happy)` 以32GiB恢复成功。最终日志 本地私有证据（不分发）：`completed=1 failed=0 cached=83`，最终输出 本地私有证据（不分发）。

新旧 extended 均4224行，Type/Filter/Subset/Status分组完全一致；逐记录关键字段多重集（Type/Filter/Subset/Status/QQ）差异为0。差异集中在数值字段：新旧 `Subset.Level` 表示分别为 `0` 与 `0.000000`；全量各分层计数/指标存在少量变化。主summary（新）INDEL TP_base/TP_comp=833332/829567、FN=115737、UNK=3；旧为833334/829569、FN=115759、UNK=1。SNP TP不变，FN新111467、旧111513。指标变化约1e-5。该差异尚未完成逐记录数学归因，不能宣称全量科学等价；但不是样本/分层/状态丢失，也不是报告链失败。

最终 pipeline 运行成功、修复镜像实际执行、报告转换成功；科学验收状态：**运行通过，数值差异待归因**。不修改golden、不用容差掩盖。

### 10.5 逐记录归因与置信区间截断修复（2026-10-29）

补充10.4：报告转换只取得137/Killed证据，不据此认定已证实内核OOM；extended分组/键一致不代表数值或科学等价。

归因目录 本地私有证据（不分发）。新旧评分均5,501,896记录；70位点、138记录不同。
独立全字段复核（含QUAL、ID、相位）证明，仅Regions/BD/QQ变化，变异匹配及其余字段完全一致。
46 SNP FN、22 INDEL FN、2 INDEL TP变UNK；68条伴随halfcall的truth N/query nocall分类亦变UNK。
`extended-reconciliation.json`验证4224行、94080计数单元，4744改变单元全部由这些记录解释，mismatches=0。
比率公式16896单元无错误；旧缺值改填0属于报告策略改变，不能称仅格式差。

未将旧结果当真值：检查原truth/query、reference、原BED和truth调整BED。
chr13:27287553 TA>T与chr19:30384092 C>CTCTT的truth/query一致，默认调整策略下应TP；
chr16约113kb长缺失产生扩展区间，包含66个变化变异。70位点全部在默认truth扩展BED内。
固定完整扩展BED，新旧quantify均恢复旧分类；故v2的UNK不是合理纠错。

根因：male内部预处理重写VCF，header字典序与记录自然顺序不同。
迁移引入BCF_SR_ALLOW_NO_IDX，触发HTSlib多文件流式顺序检查；gvcf2bed遇Sequences out of order提前停止，未检查errnum仍返回0。
真实内部BED只保留chr1–9；最小两染色体fixture精确复现。v2科学验收失败，不接受指标略升。

v3删除不必要的ALLOW_NO_IDX设置，保留默认单reader模式，并增加读取错误检查。
历史流式读取修复配方和脚本仅保留本地，不随当前交付分发；未修改保留源码工作树。
镜像 `quay.io/local/variantbenchmarking-happy:conf-stream-v3`，ID `sha256:2d5722d8b51e92c0f7e111d09ea2e4b4f3719710df179b8dc76a5f06374aea9b`。
原生97测试通过；普通/已索引VCF顺序回归通过，畸形输入拒绝；AD重复ALT回归通过。

已启动v3完整Nextflow恢复：本地私有证据（不分发），独立输出本地私有证据（不分发）。
复用既有session与未改变任务缓存，不覆盖v2证据。真实内部truth的v3完整BED另行严格比对旧读取器。
本条只记录启动，不宣称全量科学验收完成。严格原BED模式与默认扩展模式的政策差异保留说明，不擅自改参数。

v3真实内部truth读取验证已完成：`internal-full/adjusted.v3.bed`共4498389行，与`adjusted.old-reader.bed`的cmp退出0。
日志`attribution/internal-v3.log`。本地回归41/41通过，日志本地私有证据（不分发）；git diff --check通过。

### 10.6 v3全量运行与报告审计（2026-10-29）

Nextflow run `kickass_murdock`，session `65207151-1a6e-4258-a5bf-adc17663b819`，history=OK，耗时33m22s。
最终36 COMPLETED、48 CACHED、0 FAILED；完整trace 84行均退出0。PREPY/HAPPY均为新执行，实际launcher使用conf-stream-v3，镜像inspect完整ID核验通过。
HAPPY实际容器262144MiB、RTG heap196608MiB；未检测到RTG复杂区域未完整评估警告。
审计`attribution/v3/run-audit.json`：原始summary、extended主行与下游汇总一致，评分分母及所有汇总比率数学自洽；189预期分层全部存在。
`metric-audit.json`：summary16、extended16896个比率公式通过；旧数值与新版差异均符合六位小数舍入，1356个旧缺值改填0单独记录。全部Subset大小/Level数值一致，仅表示格式变化。
全量VCF多重集比较仍在执行，本节尚不宣称最终逐记录等价。

### 10.7 最终逐记录与科学验收（2026-10-29）

全量比较已完成：旧版与v3各5501896条记录，按位点分组并用Counter保留重复，包含QUAL、ID、相位、INFO、全部样本字段；差异0位点、0记录。
证据：`attribution/v3/counts.json`、空的`record-differences.jsonl`、`compare.log`。
后续计数审计首次因派生脚本路径误拼为v3/v3失败；未涉及评分计算，修正后重跑通过。
`extended-reconciliation.json`：4224行，94080计数单元，改变0，残差0。
70个既有变化位点随完整置信区间恢复，全部分类与基线一致；此结论结合原truth/query/reference及默认调整BED独立核查，不以旧版为唯一真值。

本次父流程集成验收：运行、记录、计数、分层及下游汇总通过。
报告差异全部解释：比率输出精度提高；1356个旧缺值填0（保留为语义变化）；Subset区间大小/Level数值相同、文本格式不同。
结论适用于此次HG002数据、vcfeval/male及默认adjust-conf-regions策略；不声称旧版全对，不代表严格原BED策略或旧hap.py迁移计划全部完成。
保留v2失败证据和全部调查原始材料，未修改公共输入、golden；未提交、推送或发布镜像。

## 2026-11-03：GHCR hap.py Docker 集成验收

- Docker profile 自动加载 `conf/modern_happy.config`，同时为 HAPPY_PREPY/HAPPY_HAPPY 设置 `ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha` 和版本标识；取消旧本地标签与 `--pull=never`。其他运行方式默认容器不变。
- 本地镜像 ID：`sha256:264846dd08b307836a43a7e54ebb30760f3c6a30fab9d5238087ca8dcba679a6`；源码 revision：`fc91477a503ec2693c0e7501e353af2adc751cbe`。
- 命令入口：本地私有证据（不分发）；明确使用 `-profile docker`、本地参考配置、HG002 配置和发布镜像覆盖；独立 work/outdir，无 resume。
- 首次启动在计算前因默认 S3 igenomes_base 触发缺失 nf-amazon 插件；补载 `conf/local.config` 后通过，不涉及镜像故障。
- 端到端：83 completed、0 failed、0 cached；包含预处理、hap.py vcfeval、独立 RTG、下游报告及 MultiQC。
- 两个 hap.py 任务的 `.command.run` 均使用目标 GHCR 镜像，退出码均为 0；软件版本表和实际 runinfo 为 v0.3.16-alpha，runinfo Python 为 3.14.10。
- summary 四行 ALL/PASS 的 Type、Filter、TRUTH.TOTAL/TP/FN、QUERY.TOTAL/FP/UNK 与既有 小区域测试 基线逐项一致。SNP：truth 399、TP 396、FN 3、query 396、FP 0；INDEL：truth 91、TP 78、FN 13、query 97、FP 19；UNK 均为 0。
- 全部本地回归 41/41 通过；`git diff --check` 通过。
- 证据：本地私有证据（不分发）、`output/pipeline_info/execution_trace_2026-11-03_11-51-45.txt`、`output/small/HG002/benchmarks/happy/`。此次为小区间验收，未重跑全基因组。

## 2026-11-03：更新上游 master 并整合集成分支

- 两个独立仓库已移至 `../hap.py`、`../hap.py_github`，保留各自 Git 历史和工作区，不纳入本仓库提交。
- 集成分支 `integrate/modern-happy` 提交 `667e4d6`；master 更新至上游 `de4e439` 后合入完整集成历史。
- 按上游新结构解决冲突：保留 SMALL_BENCHMARK、HTSLIB 模块接口、stratified_reports 和新增 Aardvark 支持；移植本地计数、规范化后排序、参考优先级、Truvari refine、bndeval 和可选 prepy。
- 恢复 prepy 模块环境与元数据；Docker profile 的 GHCR 覆盖保留。上游 high_conf 的 -f/-R 语义保持不变。
- nf-schema 2.7.3 在显式 null 与非 null schema 默认值不同时调用 maybeMask(null)，因 Path/CharSequence 重载歧义崩溃。固定已验证的 2.7.2；参数校验不跳过。源码诊断及失败日志保存于 本地私有证据（不分发）。
- 首轮兼容性修正后全部既有本地回归 41/41 通过；另新增 3 项合并契约回归并通过，覆盖 prepy、truth/query TP 通道、high_conf 与 RTG_MEM/分层准备。
- Docker 真实 small 和 Truvari SV 小区域测试 采用独立工作目录执行，结果随后记录。

### 合并后实际运行发现与修正

- 完整本地回归 44/44 通过；Truvari SV 小区域测试 33 completed、0 failed、0 cached。
- Small 第一轮：hap.py 评分成功；绘图镜像拉取瞬时 EOF（随后本地镜像已到位），新增 HAPPY_REPORT 因本地禁网无法读取 CDN D3 而失败。仅在 本地私有证据（不分发） 为报告任务配置代理联网，不将本机网络地址纳入提交，不跳过报告生成。
- 计数审计发现 upstream high_conf 将 regions_bed 从输入 tuple 移至 falsepositive_bed 后，可选 prepy 丢失原有 BED 裁剪，多出 4 INDEL/12 SNP UNK，TP/FP/FN 和 Precision/Recall 不变。恢复 prepy 对显式 params.regions_bed 的回退，同时保留上游评分的 high_conf 语义；回归覆盖该路径。
- 补齐恢复 prepy 的 modules.json 登记。后续复用缓存验证修正后完整链路及基线一致性。

### 最终 master 验收（72d1d8d）

- 修复后完整 small 链路成功：37 completed、0 failed、49 cached；共 86 项任务，包含 HAPPY_REPORT、绘图及 MultiQC，未跳过报告。运行入口 本地私有证据（不分发），日志 `run-prepy-fixed.log`。
- 全部本地回归重新执行：44/44 通过，日志 本地私有证据（不分发）。
- 最终 summary 四行 ALL/PASS 与合并前 GHCR 集成基线逐行比较，全部 CSV 字段一致，而非仅比较 TP/FP/FN。INDEL：truth 91、TP 78、FN 13、query 97、FP 19；SNP：truth 399、TP 396、FN 3、query 396、FP 0；UNK 均为 0。
- 最终 HAPPY_PREPY 任务 `0c/a0215c` 恢复实际 `-R` BED 参数；HAPPY_HAPPY 任务 `d0/a6d8a7`。两者实际容器均为 `ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha`；软件版本表同步记录该版本。
- 输出包含 `small/summary/reports/happy/happy_report.html`、`small/multiqc/multiqc_report.html`。Truvari SV 小区域测试：33 completed、0 failed、0 cached；TP-base 13、TP-comp 12、FP 1、FN 52。
- 验收范围为 HG002 small 和 SV 小区间、44 项本地回归；未重跑全基因组、未执行完整 nf-core lint。报告联网例外仅保留在本地 `.work`，未纳入公共配置。
- `origin/master` 与 `integrate/modern-happy` 均为 master 祖先；完整集成历史保留。仅本地提交，未推送。旧归档、迁移材料及 `.work` 未跟踪内容保持原样。

## 交付脱敏与缓存清理边界（2026-11-04）

上述记录为历史运行事实。当前公开 YAML/CSV 已改为可移植模板；实际输入配置、运行证据、输出、镜像与迁移材料留在被 Git 忽略的本地目录。运行入口通过 `HG002_PARAMS_DIR` 选择私有参数，通过 `PATH` 或 `NEXTFLOW_CMD` 选择 Nextflow。只清理已结束运行的可再生缓存，不清除正式数据或发布结果；被删除 task cache 对应的历史运行不能再依赖该缓存恢复。Git ignore 不清除已跟踪内容或旧提交中的路径，本轮不改写历史、不提交、不推送。

脱敏后最终本地回归 80/80 通过（83.029 秒，无失败或跳过）；包含 5 项 provenance/模板回归，覆盖相对 CSV、相对/仓库外私有参数及 16 份模板输出根。16 套私有参数保全核验及 3 次代表性真实 preview 通过，未提交分析任务。九个既有快照校验不变。首次准备与保留输入复用已分开，旧 manifest 和签名保护未改。本轮不重跑完整上游 suite，不把历史 87/87 或 536 文件指纹结果当作当前源码的重新全量验收。

缓存清理完成：864 个精确白名单目录均确认删除，原分配块占用 166458232832 bytes（约 155.03 GiB；不是共享文件系统净空闲空间变化的保证）。原始保全基线核验 432173 个普通文件、8235 个符号链接未变，新增失效链接 0；迁移材料中原有 85 个失效链接原样保留。重要输入、有效输出、镜像、迁移材料和私有证据保留并忽略；不扩大删除其内部非白名单目录，不改写 Git 历史。

## 13. 正式脚本与小区域命名迁移（2026-11-04）

- 正式脚本移至 `scripts/hg002_benchmarking/`；资源目录不留旧脚本入口或命名 alias。四个生成器为 `make_small_region_inputs.py`、`make_small_region_sv_inputs.py`、`make_small_region_stratified_inputs.py`、`make_small_region_reordering_fixture.py`。
- 42 个小区域输入文件迁入 `resources/hg002_benchmarking/small_region/`（32 个 basename 改名、10 个仅父路径移动）；VCF/TBI 成对移动、不重建。`reordering_fixture/`、`stratification_fixture/` 内部名称保留，SV 共用 `small_region_sv.bed`。
- 九模式使用 README 中唯一 `small_region_*` 命名；18 份公开/私有 YAML、9 套输出外层目录、52 个日志/run_name/lock 名称同步迁移。输出内原始文件与日志内容、run_name 值、UUID、history 旧条目、审计 JSON/manifest 保持历史字节；内嵌旧路径仅描述当时运行。
- 迁前 16 个模式锁均未持有，无本项目活跃 Nextflow 分析；迁移无目标冲突。迁移检查点 2,208 个文件 SHA256 保全；QA 后非 history 的 2,207 个文件 SHA256 仍一致，history 原 159,731 字节前缀不变、仅追加本轮 QA 记录，不把整个 history 写为 QA 后全字节不变。32 份 YAML 的非路径科学字段和 21 份 CSV 的非路径列一致。16 套私有配置预检缺失列表均为空，但不等于本轮分析运行通过。
- 用户最新边界为保留本地资源并 ignore 不分发；11 个原已跟踪构建文件仅取消 Git 跟踪，实体及 SHA256 不变，旧构建材料与 GIAB 两个资源范围零物理删除。历史分层 manifest SHA256 保持 `1ac02aa09b6dfddc8cd92e31e3b75d642fc7b28ae5a422abb31c562750759ab7`；它不是安装状态。缺输入即失败，不下载、不清参数或自动降级；新资源使用新目标和新清单。
- 当前 HAPPY/PREPY 为 `ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha`（tag pin，非 digest）；HG002 不再覆盖为旧组合容器，其他工具不改。
- 本轮没有提交重新评分任务，没有恢复已删除 task cache，没有改写历史 87/87、80/80。下节记录最终统一验收；证据与路径映射保留在新的本地私有迁移目录，不覆盖旧 manifest。

- 本轮真实分层参数负例 2/2 符合预期：只保留 `stratification_bed`、只保留 `stratification_tsv` 分别真实启动 Nextflow 初始化，均退出 1 并命中 `Please specify --stratification_bed and --stratification_tsv together`，0 个分析 task。此项只验证参数成对约束的失败边界，不代表完整评分或缺失分层文件场景已重新验收；最终完整本地回归采用下节的重跑结果。

### 13.1 本轮最终统一验收

- 最终完整 `tests/local` 实测 **112/112** 通过，91.225 秒，`OK`、退出 0；失败/错误/跳过均 0。标准库独立 runner 回归 **17/17** 通过。仓库外工作目录配合相对 `HG002_PARAMS_DIR` 的 helper 约定已修复，并纳入最终重跑。
- 真实离线 preview **3/3**：`small_pass`、`small_region_small`、`small_region_sv_bench`；原 FASTA/FAI 不变，iGenomes 禁用，0 个分析 task。
- Docker 配置真实解析 **4/4**：`docker`、`test,docker`、`local,docker`、`local,test,docker`；HAPPY/PREPY 均为指定 GHCR 版本 tag，0 个分析 task。单侧分层参数真实负例 **2/2** 按预期拒绝，0 个分析 task。
- 本轮 **79** 份快照不变，**617** 个交付文件检查通过。没有重跑完整上游 nf-test 下载 suite，也没有重新产生本工作记录中的科学结果；历史 87/87 与 80/80 继续保留其原阶段含义。
- 源码、配置和数据已冻结，最终补充仅修改验收文档；本轮未 commit/push。
