# mutation2peptide 后续工作计划

本路线图用于持续向“多转录本、单倍型感知的突变蛋白与新生抗原肽段重建引擎”靠拢。开发原则是一次只实现一个功能，每一项独立验证，不提前混入后续功能。

目标流程：

```text
normalize
  ↓
phase（WhatsHap）
  ↓
phase-evidence（原始 reads 证据）
  ↓
resolve-phase（形成最终相位决策）
  ↓
annotate
  ↓
build（按相位决策重建）
```

RNA 后续作为可选输入，以三条相互解耦的职责接入流程：

- 相位证据（接入 `phase-evidence → resolve-phase`）；
- 位点等位基因表达与肽段窗口序列实证核验（作为 `build` 输出字段、置信度与 `sequence_audit.jsonl` 告警，不默认过滤）；
- 异常剪接位点的局部 RNA 组装重建（覆盖中断即截断、不以参考序列补洞）。

## 路线图

| 顺序 | 状态 | 单次功能 | 主要改动 | 完成标准 |
|---|---|---|---|---|
| 0 | 已完成 | 固定当前基线 | 单独整理并提交尚未提交的 `phase-evidence`、CLI、README 和测试 | 不改 `build`；45 个现有测试继续通过 |
| 1 | 已完成 | 新增 DNA 相位决策文件 | 新增 `resolve-phase`，读取 phased VCF 和 `phase_evidence.tsv`，输出 `phase_decisions.tsv` | 每对变异得到 `CIS/TRANS/UNKNOWN/CONFLICT`、证据来源、理由和稳定 ID；不修改 VCF |
| 2 | 已完成 | 让 `build` 使用相位决策 | `build` 增加可选 `--phase-decisions`；候选记录关联 decision ID | 有决策文件时按有效关系分组；未提供时保持当前输出和行为不变 |
| 3 | 已完成 | 两变异未知相位枚举 | 对同一转录本中两个 unresolved heterozygous 变异，同时生成 cis 和 trans 可能序列 | 两套候选都标记 `AMBIGUOUS`，不能伪装成已确定相位 |
| 4 | 已完成 | 多变异有限枚举 | 增加 `max_unknown_variants`、`max_haplotype_combinations`，合并相同蛋白结果 | 组合确定、可复现；超过上限输出 `COMBINATORIAL_LIMIT` |
| 5 | 已完成 | 序列操作级溯源 | 新增 `sequence_audit.jsonl` | 能追踪 `phase decision → transcript → cDNA edit → protein → peptide` |
| 6 | 已完成 | 肽段聚合视图 | 保留现有逐来源 `peptides.tsv`，新增 `unique_peptides.tsv` 和 `peptide_sources.jsonl` | 相同肽序列聚合，但不丢失转录本、单倍型和变异来源 |
| 7 | 计划中 | RNA 位点与 fragment 证据 | 增加 RNA BAM 输入和 splice-aware CIGAR 处理，同时输出逐变异 RNA 等位基因证据（`alt/ref/other/no_call` fragment 计数与覆盖度）和成对跨外显子 RNA 相位证据 | 同时提供单点 RNA 表达实证与跨外显子成对桥接证据；暂时不影响 DNA 相位和 `build` |
| 8 | 计划中 | RNA 转录本兼容性与异常剪接信号 | 每个 RNA fragment 记录兼容的已知 GTF 转录本和 junction，并显式保留携带 somatic ALT 但与所有已知转录本不兼容的事件（novel junction、intron retention、exon skipping） | 同一 read 的相位证据只应用于兼容 isoform；同时输出逐变异异常剪接统计，不静默丢弃不兼容 reads |
| 9 | 计划中 | DNA＋RNA 联合相位决策 | 扩展 `resolve-phase`，分别保留 DNA/RNA 计数，不简单合并 read 数 | 输出 `DNA_ONLY/RNA_ONLY/CONCORDANT/CONFLICT`；冲突时保留不确定候选 |
| 10a | 计划中 | 多层级 RNA 表达支持 | 在 `build` 输出中接入第 7 步的位点级 `alt/ref` RNA 计数、外部 transcript TPM / junction support，以及第 8 步的异常剪接信号 | 仅增加输出字段、置信度标记和告警，不默认过滤候选；无 RNA 输入时行为不变 |
| 10b | 计划中 | 肽段窗口 RNA 序列实证 | 用 RNA BAM 核验 `build` 生成的 MT 肽段窗口：统计完整匹配预测 MT 局部 cDNA 的 RNA fragment 数，并识别携带 somatic ALT 但侧翼序列或剪接与预测不一致的窗口 | 在输出表与 `sequence_audit.jsonl` 中区分 RNA 实证匹配与 `rna_sequence_discordant` 告警，仍不默认过滤或静默覆盖参考重建结果 |
| 11a | 计划中 | 外部组装新 isoform 接入 | 支持用户提供的外部组装转录本 GTF（如 StringTie/IsoQuant/FLAIR），接入现有单倍型与完整蛋白重建流程 | 复用 `build` 的 WT/MT 完整蛋白重建、切肽与溯源规则，并与 GENCODE 已知转录本清晰区分来源 |
| 11b | 计划中 | 局部 RNA 组装异常剪接重建 | 针对典型剪接位点破坏被拒绝或高异常剪接/序列不一致的体细胞位点，做局部 RNA reads 组装并借用上游已知外显子阅读框翻译 | 严格遵守“覆盖中断即截断、不以参考序列补洞”原则；结果显式标记 `rna_local_assembly`，与完整单倍型重建结果隔离溯源 |
| 12 | 计划中 | CNV、LOH、纯度和亚克隆 | 增加肿瘤背景字段与警告，不直接强制二倍体结论 | 单独建模，避免混入第一版相位算法 |
| 13 | 计划中 | MHC 预测适配器 | 增加 mhctools/NetMHCpan/外部 TSV 接口 | 与序列重建输出解耦，核心工具无预测器也能运行 |

## 第 1 项固定冲突规则

当 VCF 相位与直接 fragment 证据冲突时，`resolve-phase` 输出 `CONFLICT`。它不自动覆盖 VCF、不修改 GT/PS、不写回 VCF，也不直接丢弃候选。

第 0 项最终由提交 `c46eed7` 完成；加入新增测试后的实际验证结果为 49 passed、3 skipped。

## RNA 接入固定原则

- RNA 始终为可选输入，无 RNA 时 DNA 单倍型主流程结果与行为不变；
- 默认不做表达或序列支持度硬过滤，先输出证据计数、置信度与告警，由下游决定过滤策略；
- 常规编码区变异仍以 DNA+RNA 联合相位决策和完整 WT/MT 单倍型重建为主链，局部 RNA 组装（`11b`）仅作为异常剪接与不一致窗口的独立补充通道。
