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

RNA 后续作为第二类证据接入 `phase-evidence → resolve-phase`。

## 路线图

| 顺序 | 状态 | 单次功能 | 主要改动 | 完成标准 |
|---|---|---|---|---|
| 0 | 已完成 | 固定当前基线 | 单独整理并提交尚未提交的 `phase-evidence`、CLI、README 和测试 | 不改 `build`；45 个现有测试继续通过 |
| 1 | 已完成 | 新增 DNA 相位决策文件 | 新增 `resolve-phase`，读取 phased VCF 和 `phase_evidence.tsv`，输出 `phase_decisions.tsv` | 每对变异得到 `CIS/TRANS/UNKNOWN/CONFLICT`、证据来源、理由和稳定 ID；不修改 VCF |
| 2 | 已完成 | 让 `build` 使用相位决策 | `build` 增加可选 `--phase-decisions`；候选记录关联 decision ID | 有决策文件时按有效关系分组；未提供时保持当前输出和行为不变 |
| 3 | 计划中 | 两变异未知相位枚举 | 对同一转录本中两个 unresolved heterozygous 变异，同时生成 cis 和 trans 可能序列 | 两套候选都标记 `AMBIGUOUS`，不能伪装成已确定相位 |
| 4 | 计划中 | 多变异有限枚举 | 增加 `max_unknown_variants`、`max_haplotype_combinations`，合并相同蛋白结果 | 组合确定、可复现；超过上限输出 `COMBINATORIAL_LIMIT` |
| 5 | 计划中 | 序列操作级溯源 | 新增 `sequence_audit.jsonl` | 能追踪 `phase decision → transcript → cDNA edit → protein → peptide` |
| 6 | 计划中 | 肽段聚合视图 | 保留现有逐来源 `peptides.tsv`，新增 `unique_peptides.tsv` 和 `peptide_sources.jsonl` | 相同肽序列聚合，但不丢失转录本、单倍型和变异来源 |
| 7 | 计划中 | RNA fragment 相位证据 | 增加 RNA BAM 输入和 splice-aware CIGAR 处理，单独输出 RNA evidence | 支持跨外显子 reads；暂时不影响 DNA 相位和 `build` |
| 8 | 计划中 | RNA 转录本兼容性 | 每个 RNA fragment 记录兼容转录本和 junction | 同一 read 的相位证据只应用于兼容 isoform |
| 9 | 计划中 | DNA＋RNA 联合相位决策 | 扩展 `resolve-phase`，分别保留 DNA/RNA 计数，不简单合并 read 数 | 输出 `DNA_ONLY/RNA_ONLY/CONCORDANT/CONFLICT`；冲突时保留不确定候选 |
| 10 | 计划中 | 转录本表达支持 | 接收 transcript TPM 和 junction support | 先只增加输出字段和置信度，不默认过滤候选 |
| 11 | 计划中 | 肿瘤特异性新 isoform | 支持异常剪接或外部组装转录本 | 这是独立大功能，应在已知 GTF 转录本稳定后再做 |
| 12 | 计划中 | CNV、LOH、纯度和亚克隆 | 增加肿瘤背景字段与警告，不直接强制二倍体结论 | 单独建模，避免混入第一版相位算法 |
| 13 | 计划中 | MHC 预测适配器 | 增加 mhctools/NetMHCpan/外部 TSV 接口 | 与序列重建输出解耦，核心工具无预测器也能运行 |

## 第 1 项固定冲突规则

当 VCF 相位与直接 fragment 证据冲突时，`resolve-phase` 输出 `CONFLICT`。它不自动覆盖 VCF、不修改 GT/PS、不写回 VCF，也不直接丢弃候选。

第 0 项最终由提交 `c46eed7` 完成；加入新增测试后的实际验证结果为 49 passed、3 skipped。
