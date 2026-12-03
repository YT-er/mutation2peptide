# mutation2peptide

[English](README.md) | 简体中文

`mutation2peptide` 将单个患者的 somatic、germline 小变异与转录本、read-backed phasing 信息结合，重建个体化 WT/MT 蛋白，并生成覆盖体细胞改变区域的突变肽。首版提供五个可独立复跑的阶段：`validate`、`normalize`、`phase`、`annotate` 和 `build`，以及独立的 `phase-evidence` 相位证据审计命令和 `resolve-phase` 相位决策命令。分阶段开发计划见 [ROADMAP.md](ROADMAP.md)。

项目只负责变异到蛋白/肽段的重建和溯源，不执行变异检测、RNA 分析、HLA 分型或 MHC 结合预测。内部坐标统一为 0-based 半开区间，VCF/GTF 边界按各自规范转换。

## 固定参考与支持范围

- 基因组：GRCh38.p14
- 注释：GENCODE v50
- VEP 工具与 offline cache：Ensembl 116，二者版本必须一致
- 染色体：chr1–22、chrX、chrY；输入自动兼容 `1` 与 `chr1` 两种命名
- 小变异：去除 REF/ALT 公共前后缀后，事件长度必须小于 50 bp
- 变异类型：SNV、MNV、insertion、deletion、delins
- 蛋白后果：missense、in-frame indel、frameshift、stop-gain、stop-loss 及顺式组合
- 转录本：全部 CDS 完整的 `protein_coding` 转录本；MANE、canonical、APPRIS 仅用于标注和排序

不处理线粒体、patch、ALT、decoy 或未定位序列。

## 安装

需要 Python 3.12：

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

开发和测试环境：

```bash
python -m pip install -e '.[dev]'
python -m ruff check src tests
python -m pytest
```

还需要用户自行安装并加入 `PATH`：

- `bcftools`
- `whatshap`
- Ensembl VEP 116

参考 FASTA、FAI、GENCODE GTF 和 VEP cache 均由用户显式提供；程序不会下载资源或安装外部命令。

## 输入约束

- 一个单样本 somatic VCF 和一个单样本 germline VCF
- 两个 VCF 都必须声明并提供 `FORMAT/GT`
- 只处理精确的 `FILTER=PASS`；`.` 或其他 FILTER 均拒绝
- 一个已排序且已索引的肿瘤 BAM/CRAM，用于 WhatsHap 相位分析和独立的相位证据审计
- somatic VCF 样本名必须存在于 BAM/CRAM 的 `RG/SM`
- FASTA 必须有 `.fai`；CRAM 解码使用同一 FASTA
- 不接受多样本 VCF

## 五阶段用法

以下路径仅为示例。每个阶段都显式指定输入和输出，不覆盖原始文件。

### 1. validate

验证 VCF、GT、BAM/CRAM 与索引、FASTA/FAI、GRCh38 主染色体长度、GENCODE v50、VEP/cache 116 及外部命令：

```bash
mutation2peptide validate \
  --somatic-vcf somatic.vcf.gz \
  --germline-vcf germline.vcf.gz \
  --alignment tumor.bam \
  --reference-fasta GRCh38.p14.fa \
  --gtf gencode.v50.annotation.gtf.gz \
  --vep-cache /path/to/vep-cache \
  --output validation.json
```

存在错误时仍写出 JSON 报告，但命令返回非零。

### 2. normalize

`bcftools norm` 用于 REF 校验、左对齐和多等位拆分：

```bash
mutation2peptide normalize \
  --somatic-vcf somatic.vcf.gz \
  --germline-vcf germline.vcf.gz \
  --reference-fasta GRCh38.p14.fa \
  --somatic-output somatic.normalized.vcf.gz \
  --germline-output germline.normalized.vcf.gz \
  --rejected-output normalize.rejected.tsv
```

实际参数为 `bcftools norm -f ... -c e -m -any`，不使用 `-a`，因此不会主动拆散 MNV/delins。完全重复记录合并并保留全部原始 ID；同一 allele 同时标为 somatic 和 germline 时两边均以 `classification_conflict` 拒绝；不兼容的重叠记录（如纯合或同单倍型顺式重叠）予以拒绝，可共存的杂合反式或多等位重叠记录予以保留并在 `build` 阶段排除不可行的顺式组合。输出 VCF 自动 bgzip 压缩并建立 `.tbi`。

### 3. phase

合并规范化 VCF，并用 WhatsHap 对异质位点重新做 read-backed phasing：

```bash
mutation2peptide phase \
  --somatic-vcf somatic.normalized.vcf.gz \
  --germline-vcf germline.normalized.vcf.gz \
  --alignment tumor.bam \
  --reference-fasta GRCh38.p14.fa \
  --output-vcf patient.phased.vcf.gz \
  --rejected-output phase.rejected.tsv
```

WhatsHap 的 GT/PS 优先。WhatsHap 未定相时，只在同一个来源 VCF 内恢复原有 phase block；两个输入文件中同名 PS 不会直接关联。统一 VCF 使用 somatic 样本作为逻辑样本，并保留来源、原始 ID/allele、输入 GT/PS 和相位来源。

### 4. annotate

使用 VEP 116 offline cache 注释全部转录本，不使用 `--pick`：

```bash
mutation2peptide annotate \
  --input-vcf patient.phased.vcf.gz \
  --reference-fasta GRCh38.p14.fa \
  --vep-cache /path/to/vep-cache \
  --output-vcf patient.annotated.vcf.gz
```

命令启用版本化转录本 ID、symbol、MANE、canonical、APPRIS、TSL 和 reference check。VEP 决定逐转录本 consequence 和标签；联合序列始终由 FASTA 与 GTF 在 `build` 阶段内部重建。

### 5. build

`--peptide-lengths` 必填且没有默认值；可选传入 `resolve-phase` 生成的 `--phase-decisions`，并通过 `--max-unknown-variants`（默认 `4`）和 `--max-haplotype-combinations`（默认 `16`）限制局部窗口内的未知相位有限枚举：

```bash
mutation2peptide build \
  --annotated-vcf patient.annotated.vcf.gz \
  --reference-fasta GRCh38.p14.fa \
  --gtf gencode.v50.annotation.gtf.gz \
  --peptide-lengths 8,9,10,11 \
  --phase-decisions phase_decisions.tsv \
  --max-unknown-variants 4 \
  --max-haplotype-combinations 16 \
  --output-dir results
```

未提供 `--phase-decisions` 时，保持原有的仅基于 VCF `GT/PS` 的重建行为和输出。提供 `--phase-decisions` 时，`build` 会校验样本名、`vcf_relation`、决策规则以及 `annotate` 写入 header 的 `M2P_PHASED_VCF_SHA256`（若存在），按有效相位关系重建跨 block 或未定相单倍型，并在 `candidates.jsonl` 与 `peptides.tsv` 中保留 `phase_decision_ids` 溯源；遇到 `CONFLICT` 时拆分冲突变异并标记 `phase_conflict` 与 `phase_incomplete`。

需要查看外部命令时，将全局选项放在子命令前，例如 `mutation2peptide --verbose normalize ...`。

## 独立相位证据审计

`phase-evidence` 从 `phase` 生成的统一 VCF 和肿瘤 BAM/CRAM 中提取 fragment 级 read-backed 证据。它只生成审计报告，不修改 GT/PS、不写回 VCF、不替代 WhatsHap，也不改变后续 `annotate` 或 `build` 的行为。

```bash
mutation2peptide phase-evidence \
  --phased-vcf patient.phased.vcf.gz \
  --alignment tumor.bam \
  --reference-fasta GRCh38.p14.fa \
  --output-dir phase_evidence \
  --min-mapq 20 \
  --min-base-quality 20 \
  --min-informative-fragments 3 \
  --min-dominant-fraction 0.8
```

只分析异质、双等位、长度小于 50 bp 的 SNV、MNV、insertion、deletion 和 delins。变异对必须被同一个 read 或 proper mate fragment 共同覆盖，并且至少包含一个 somatic，因此输出 somatic–somatic 和 somatic–germline 证据，不输出 germline–germline 组合；没有桥接 fragment 的变异对不输出零证据行。proper、同染色体的 primary mates 合并为一个 fragment；improper pair、跨染色体 mate 和缺失 mate 不用于跨 read 桥接。

默认要求 MAPQ ≥20、参与 allele 判型的碱基 BQ ≥20，并排除 unmapped、secondary、supplementary、QC-fail 和 duplicate reads。可用 `--include-duplicates` 显式纳入 duplicate。indel 局部窗口中存在其他邻近变异时，只有局部序列仍能唯一区分 REF 与 ALT haplotype 才进行判型；不能唯一归属的 allele 记为 `OTHER`。覆盖不完整、缺少 indel 两侧锚点或质量不足时记为 `NO_CALL`。

相位投票规则：

- `ALT/ALT` 支持 cis。
- 对 somatic–somatic 变异对，`REF/ALT` 和 `ALT/REF` 支持 trans；对 somatic–germline 变异对，仅携带体细胞 ALT 的 `somatic=ALT / germline=REF` 支持 trans，而 `somatic=REF / germline=ALT`（可能来自正常细胞或未突变克隆）仅报告、不参与投票。
- `REF/REF` 仅报告，不参与投票。
- 至少需要 3 个有效投票（informative）fragments，且优势方向比例必须达到 80%；否则分别标记为 `insufficient` 或 `conflicting`。
- 同时根据 VCF 的 phased GT/PS 计算 `vcf_relation`，并输出 `concordant`、`discordant` 或 `not_assessable`。

固定输出：

- `phase_evidence.tsv`：逐变异对汇总 fragment 计数、cis/trans 支持、证据判定、VCF 判定、一致性、样本、phased VCF SHA-256 及本次判定阈值。
- `fragments.jsonl`：保留原始 query name、RG、segment 坐标/CIGAR、逐位点判型及其参与的变异对；纯 `NO_CALL` fragment 不写入明细。
- `run.json`：输入、样本、软件版本、参数、过滤原因、判型计数和输出清单。

没有可评估的变异对属于成功运行，会生成带表头的空 TSV、空 JSONL 和统计文件。肿瘤内存在亚克隆、污染或混合克隆时，同一变异对可能同时出现 cis 和 trans 样信号；该报告是 read-level 证据汇总，不能单独证明克隆结构。

## 独立 DNA 相位决策

`resolve-phase` 合并 phased VCF 状态与 `phase_evidence.tsv` 中经过阈值判定的证据，为证据文件中已有的每个变异对输出一条决策：

```bash
mutation2peptide resolve-phase \
  --phased-vcf patient.phased.vcf.gz \
  --phase-evidence phase_evidence/phase_evidence.tsv \
  --output phase_decisions.tsv
```

命令会核对样本和 phased VCF 的精确 SHA-256，重新计算 VCF 关系，并要求证据 TSV 中的 pair ID、变异、来源、GT、PS、phase source、VCF relation 和 concordance 与输入 VCF 一致；同时重新核算 fragment 汇总值及基于阈值的 DNA 关系，避免旧证据或内部不一致的证据被静默应用。没有 bridging fragment 的变异对不会被额外枚举。

固定决策规则：

- VCF 与 DNA 都有明确且同向的关系时，输出 `CIS` 或 `TRANS`。
- VCF 与 DNA 都有明确但相反的关系时，输出 `CONFLICT`。
- VCF 关系未知、DNA 关系明确时，按 DNA 输出 `CIS` 或 `TRANS`。
- DNA 证据为 `insufficient` 时，回退到明确的 VCF 关系；VCF 也未知时输出 `UNKNOWN`。
- DNA 证据为 `conflicting` 时始终输出 `CONFLICT`。

`phase_decisions.tsv` 包含与输入绑定的稳定 `decision_id`、原始 `pair_id`、样本、phased VCF SHA-256、两个变异及其来源、最终决策、决定性证据来源、稳定理由代码、VCF 关系和 DNA 关系。只有表头的 evidence TSV 属于成功的零变异对运行。`resolve-phase` 不修改 VCF、不写 GT/PS；可通过 `build --phase-decisions` 将其接入单倍型重建。

## 相位、WT 和翻译规则

- 相同 PS 且 ALT 位于相同 allele order 的变异视为顺式；相反 allele order 视为反式。
- 不同或缺失 PS 的关系为未知，不跨 block 组合。
- 纯合 ALT 应用于所有对应候选单倍型。
- 未定相 somatic 独立生成候选；仅组合纯合及明确顺式变异。`build` 按每个体细胞变异的局部肽段影响窗口（对移码和 stop-loss 延伸至新终止密码子，并纳入上游截短/移码变异）划分簇并评估相位完整度：当同一簇内存在多个未知相位组件且在 `--max-unknown-variants`（默认 `4`）和 `--max-haplotype-combinations`（默认 `16`）上限内时，`build` 会确定性地枚举可能单倍型组合、标记为 `AMBIGUOUS`（附带 `phase_ambiguous` 警告），并合并相同蛋白结果且保留 `merged_haplotypes` 溯源（`merged_equivalent_haplotypes` 警告）；超过任一上限的簇不展开组合，标记为 `COMBINATORIAL_LIMIT`。
- WT 保留候选单倍型上的 germline 变异并移除全部 somatic；MT 在 WT 背景上加入该候选的 somatic 组合。
- 变异按 cDNA 坐标一次性应用，支持相邻变异、indel 偏移及 reading frame 恢复。
- frameshift 和 stop-loss 翻译到首个新终止密码子，必要时进入 3′UTR；转录本末端仍无终止密码子时标记 `no_terminal_stop`。
- 典型剪接供体/受体位点破坏（`splice_donor_variant`、`splice_acceptor_variant`）与 `start_lost` 对体细胞或纯合胚系变异按转录本拒绝，而 `splice_region_variant`、`splice_polypyrimidine_tract_variant` 等非典型剪接注释保留并附带警告；杂合胚系剪接破坏或外显子边界投影失败仅记录拒绝并跳过该胚系变异（附带警告），不连坐丢弃有效体细胞候选。跨 exon/intron 边界的复杂体细胞记录按转录本/位点拒绝。
- 只输出覆盖 somatic 改变区域或新连接点的 MT 肽，并过滤与配对 WT 肽完全相同的序列。WT 使用局部坐标锚点提取同长度窗口；纯新生区域没有可靠锚点时 WT 留空。
- 相同肽序列的不同转录本、变异集合、单倍型或位置来源在 `peptides.tsv` 中保持独立，同时在 `unique_peptides.tsv` 和 `peptide_sources.jsonl` 中按 `mt_peptide` 聚合。

## build 输出

- `peptides.tsv`：逐来源 MT/WT 肽、位置、基因/转录本、组成变异、phase set/相位来源、合并单倍型、`in_same_wt_protein` 同蛋白重复标注、后果和警告
- `peptides.fasta`：每个来源独立保存 MT，以及存在时的 WT
- `unique_peptides.tsv`：按唯一 `mt_peptide` 聚合的视图，汇总来源/候选/转录本计数和完整溯源集合
- `peptide_sources.jsonl`：按唯一 `mt_peptide` 聚合的无损逐来源记录集合
- `proteins.fasta`：每个候选的完整 WT/MT 蛋白
- `candidates.jsonl`：精简结构化候选溯源（含转录本摘要与游程编码的 `mt_to_wt_segments`）
- `sequence_audit.jsonl`：序列操作级溯源，记录 `phase decision → transcript → cDNA edit → protein → peptide`
- `run.json`：输入 SHA-256、参考版本、工具版本、参数、统计、逐变异 outcome 和输出清单
- `rejected.tsv`：build 阶段逐记录/转录本拒绝原因

前序阶段的拒绝表由对应命令单独保存。单条坏记录拒绝后继续；文件格式错误、参考不匹配或外部命令失败立即终止并返回非零。没有候选肽属于成功运行，统计为 0 且返回 0。所有最终文件先写临时文件，再原子重命名。

## 当前不支持

- 多样本 VCF
- CNV、LOH、肿瘤纯度和亚克隆拷贝数
- RNA 表达、RNA 相位及异常剪接重建
- start-loss 的替代起始位点
- 结构变异、融合及事件长度大于或等于 50 bp 的变异
- 线粒体、patch、ALT、decoy
- chrX/chrY 的性别、PAR 和倍性校验
- HLA 分型、MHC 结合、抗原加工和免疫原性预测

## 项目结构

```text
src/mutation2peptide/   Python 包、五阶段 CLI、相位证据审计与相位决策
tests/unit/             坐标、序列、相位和肽段单元测试
tests/integration/      合成数据 build 与可选外部工具测试
tests/fixtures/         最小合成 FASTA、GENCODE GTF 和 annotated VCF
.github/workflows/      Python 3.12 CI
```

测试中的 BAM/BAI 由合成 read 在临时目录生成。默认测试模拟外部流程边界；检测到 `bcftools`、WhatsHap 或 VEP 时会额外执行版本命令集成测试。

## 许可证

本项目采用 [BSD 3-Clause 许可证](LICENSE)。

## 官方参考

- [NCBI GRCh38.p14](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)
- [GENCODE Human Release 50](https://www.gencodegenes.org/human/release_50.html)
- [Ensembl Variant Effect Predictor](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [VEP cache](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html)
- [bcftools norm](https://samtools.github.io/bcftools/bcftools#norm)
- [WhatsHap documentation](https://whatshap.readthedocs.io/en/latest/)
- [VCF v4.5 specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
