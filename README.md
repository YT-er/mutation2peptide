# mutation2peptide

English | [简体中文](README.zh-CN.md)

`mutation2peptide` combines somatic and germline small variants from a single
patient with transcript models and read-backed phasing information to reconstruct
personalized wild-type (WT) and mutant (MT) proteins and generate mutant peptides
that cover somatic changes. The initial release provides five independently
rerunnable stages—`validate`, `normalize`, `phase`, `annotate`, and `build`—plus a
standalone `phase-evidence` audit command and a standalone `resolve-phase`
decision command. See [ROADMAP.md](ROADMAP.md) for the staged development plan.

The project is limited to variant-to-protein/peptide reconstruction and provenance.
It does not perform variant calling, RNA analysis, HLA typing, or MHC binding
prediction. Internal coordinates use 0-based, half-open intervals; VCF and GTF
boundaries are converted according to their respective specifications.

## Pinned Reference Data and Supported Scope

- Genome: GRCh38.p14
- Annotation: GENCODE v50
- VEP executable and offline cache: Ensembl 116; their versions must match
- Chromosomes: chr1–22, chrX, and chrY; both `1` and `chr1` input naming styles are
  accepted
- Small variants: after trimming common REF/ALT prefixes and suffixes, the event
  length must be less than 50 bp
- Variant types: SNV, MNV, insertion, deletion, and delins
- Protein consequences: missense, in-frame indel, frameshift, stop-gain, stop-loss,
  and their in-cis combinations
- Transcripts: all `protein_coding` transcripts with a complete CDS; MANE,
  canonical, and APPRIS are annotation and sorting attributes only

Mitochondrial, patch, ALT, decoy, and unlocalized sequences are not processed.

## Installation

Python 3.12 is required:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

For development and testing:

```bash
python -m pip install -e '.[dev]'
python -m ruff check src tests
python -m pytest
```

The following tools must also be installed by the user and available on `PATH`:

- `bcftools`
- `whatshap`
- Ensembl VEP 116

The reference FASTA, FAI, GENCODE GTF, and VEP cache must be supplied explicitly.
The program does not download resources or install external commands.

## Input Requirements

- One single-sample somatic VCF and one single-sample germline VCF
- Both VCFs must declare and provide `FORMAT/GT`
- Only an exact `FILTER=PASS` is accepted; `.` and every other FILTER value are
  rejected
- One sorted and indexed tumor BAM/CRAM for WhatsHap phasing and the standalone
  phase-evidence audit
- The somatic VCF sample name must occur in the BAM/CRAM `RG/SM` fields
- The FASTA must have a `.fai`; CRAM decoding uses that same FASTA
- Multi-sample VCFs are not accepted

## Five-Stage Workflow

The paths below are examples. Every stage takes explicit input and output paths and
does not overwrite the original files.

### 1. `validate`

Validate the VCFs, genotypes, BAM/CRAM and index, FASTA/FAI, GRCh38 primary
chromosome lengths, GENCODE v50, VEP/cache 116, and external commands:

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

If errors are found, the JSON report is still written, but the command exits
nonzero.

### 2. `normalize`

Use `bcftools norm` for REF validation, left alignment, and multiallelic splitting:

```bash
mutation2peptide normalize \
  --somatic-vcf somatic.vcf.gz \
  --germline-vcf germline.vcf.gz \
  --reference-fasta GRCh38.p14.fa \
  --somatic-output somatic.normalized.vcf.gz \
  --germline-output germline.normalized.vcf.gz \
  --rejected-output normalize.rejected.tsv
```

The exact command uses `bcftools norm -f ... -c e -m -any`. It does not use `-a`,
so MNVs and delins are not proactively decomposed. Exact duplicate records are
merged while retaining every original ID. If the same allele is classified as both
somatic and germline, it is rejected from both outputs as
`classification_conflict`; incompatible overlapping records (such as homozygous
or same-haplotype cis overlaps) are rejected, while compatible heterozygous trans
or multiallelic overlaps are retained.
Output VCFs are bgzip-compressed and receive `.tbi` indexes automatically.

### 3. `phase`

Merge the normalized VCFs and rerun read-backed phasing on heterozygous sites with
WhatsHap:

```bash
mutation2peptide phase \
  --somatic-vcf somatic.normalized.vcf.gz \
  --germline-vcf germline.normalized.vcf.gz \
  --alignment tumor.bam \
  --reference-fasta GRCh38.p14.fa \
  --output-vcf patient.phased.vcf.gz \
  --rejected-output phase.rejected.tsv
```

WhatsHap GT/PS takes precedence. When WhatsHap leaves a site unphased, an original
phase block is restored only within the same source VCF; matching PS values from
the two input files are not linked directly. The unified VCF uses the somatic
sample as its logical sample and retains the source, original ID/allele, input
GT/PS, and phasing source.

### 4. `annotate`

Annotate all transcripts with the VEP 116 offline cache, without `--pick`:

```bash
mutation2peptide annotate \
  --input-vcf patient.phased.vcf.gz \
  --reference-fasta GRCh38.p14.fa \
  --vep-cache /path/to/vep-cache \
  --output-vcf patient.annotated.vcf.gz
```

The command enables versioned transcript IDs, symbol, MANE, canonical, APPRIS,
TSL, and reference checking. VEP determines per-transcript consequences and
labels; combined sequences are always reconstructed internally from the FASTA and
GTF during `build`.

### 5. `build`

`--peptide-lengths` is required and has no default; `--phase-decisions` from
`resolve-phase` may be supplied optionally, and `--max-unknown-variants` (default
`4`) / `--max-haplotype-combinations` (default `16`) bound unknown-phase haplotype
enumeration within each local peptide window:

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

When `--phase-decisions` is omitted, `build` preserves the VCF-only `GT/PS`
reconstruction behavior and outputs. When `--phase-decisions` is provided,
`build` validates the sample, `vcf_relation`, decision rules, and
`M2P_PHASED_VCF_SHA256` from the annotated VCF header (when present), groups
variants by effective phase relations across blocks or unphased sites, and
records `phase_decision_ids` provenance in `candidates.jsonl` and `peptides.tsv`;
`CONFLICT` decisions split conflicting alleles and add `phase_conflict` and
`phase_incomplete` warnings without silently dropping candidates.

To inspect external commands, place the global option before the subcommand, for
example: `mutation2peptide --verbose normalize ...`.

## Standalone Phase-Evidence Audit

`phase-evidence` extracts fragment-level, read-backed evidence from the unified VCF
created by `phase` and a tumor BAM/CRAM. It only produces an audit report: it does
not modify GT/PS, write back to the VCF, replace WhatsHap, or change the behavior of
downstream `annotate` or `build` stages.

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

Only heterozygous, biallelic SNVs, MNVs, insertions, deletions, and delins shorter
than 50 bp are analyzed. A variant pair must be jointly covered by the same read or
proper mate fragment and must contain at least one somatic variant. The output
therefore contains somatic–somatic and somatic–germline evidence, but not
germline–germline pairs; pairs without a bridging fragment do not produce
zero-evidence rows. Proper, same-chromosome primary mates are merged into one
fragment. Improper pairs, cross-chromosome mates, and missing mates are not used
for cross-read bridging.

By default, MAPQ must be at least 20 and bases used for allele assignment must have
BQ of at least 20. Unmapped, secondary, supplementary, QC-fail, and duplicate
reads are excluded. Use `--include-duplicates` to include duplicates explicitly.
When other nearby variants occur in an indel's local window, an allele is assigned
only if the local sequence still uniquely distinguishes the REF and ALT
haplotypes; an allele that cannot be assigned uniquely is recorded as `OTHER`.
Incomplete coverage, missing anchors on either side of an indel, and insufficient
quality are recorded as `NO_CALL`.

Phasing votes follow these rules:

- `ALT/ALT` supports cis.
- For somatic–somatic pairs, both `REF/ALT` and `ALT/REF` support trans; for somatic–germline pairs, only somatic-ALT/germline-REF fragments support trans, while somatic-REF/germline-ALT fragments (which can originate from normal cells or unmutated clones) are reported without voting.
- `REF/REF` is reported but does not vote.
- At least three voting informative fragments are required, and the
  dominant-relation fraction must reach 80%; otherwise the evidence is labeled
  `insufficient` or `conflicting`, respectively.
- `vcf_relation` is also derived from phased GT/PS in the VCF, and the comparison
  is reported as `concordant`, `discordant`, or `not_assessable`.

Fixed outputs:

- `phase_evidence.tsv`: per-variant-pair fragment counts, cis/trans support,
  evidence call, VCF call, concordance, sample, phased-VCF SHA-256, and the
  decision thresholds used
- `fragments.jsonl`: original query name, RG, segment coordinates/CIGAR,
  per-site allele assignments, and associated variant pairs; fragments containing
  only `NO_CALL` assignments are omitted
- `run.json`: inputs, sample, software versions, parameters, filtering reasons,
  allele-assignment counts, and output inventory

A run with no evaluable variant pairs is successful and produces a header-only
TSV, an empty JSONL file, and the statistics file. Subclones, contamination, or
mixed clones within a tumor can produce both cis-like and trans-like signals for
the same pair. This report summarizes read-level evidence and cannot establish
clonal structure on its own.

## Standalone DNA Phase Resolution

`resolve-phase` combines the phased VCF state with the thresholded calls in
`phase_evidence.tsv` and writes one decision for every pair present in that
evidence file:

```bash
mutation2peptide resolve-phase \
  --phased-vcf patient.phased.vcf.gz \
  --phase-evidence phase_evidence/phase_evidence.tsv \
  --output phase_decisions.tsv
```

The command verifies the sample and exact phased-VCF SHA-256, recalculates the VCF
relation, and requires the pair ID, variants, origins, GT, PS, phase sources, VCF
relation, and concordance in the evidence TSV to match the supplied VCF. It also
recalculates fragment summary arithmetic and the thresholded DNA relation. This
prevents stale or internally inconsistent evidence from being applied silently.
It does not enumerate pairs with no bridging fragment.

Decisions follow these fixed rules:

- Concordant resolved VCF and DNA relations produce `CIS` or `TRANS`.
- Opposite resolved VCF and DNA relations produce `CONFLICT`.
- A resolved DNA relation with an unknown VCF relation produces `CIS` or `TRANS`
  from DNA.
- `insufficient` DNA evidence falls back to a resolved VCF relation; if the VCF
  relation is also unknown, the result is `UNKNOWN`.
- `conflicting` DNA evidence always produces `CONFLICT`.

`phase_decisions.tsv` contains a stable input-bound `decision_id`, the source
`pair_id`, sample, phased-VCF SHA-256, both variants and origins, the final
decision, decisive evidence source, stable reason code, VCF relation, and DNA
relation. A header-only evidence TSV is a successful zero-pair run.
`resolve-phase` does not modify the VCF or write GT/PS; pass its output to
`build --phase-decisions` to use those decisions during reconstruction.

## Phasing, WT, and Translation Rules

- Variants with the same PS and ALT in the same allele order are in cis; variants
  with opposite allele orders are in trans.
- A relationship with different or missing PS values is unknown, and variants are
  not combined across blocks.
- A homozygous ALT is applied to every corresponding candidate haplotype.
- An unphased somatic variant produces its own candidate and is combined only with
  homozygous or explicitly in-cis variants. `build` scopes phasing completeness
  and haplotype enumeration to each somatic variant's local peptide-affecting
  window (extending through readthrough for frameshift/stop-loss and coupling
  upstream truncating/frameshift variants): when a local cluster has multiple
  unresolved phase components within `--max-unknown-variants` (default `4`) and
  `--max-haplotype-combinations` (default `16`), `build` deterministically
  enumerates candidate diploid haplotypes, labels them `AMBIGUOUS` (with
  `phase_ambiguous` warnings), and merges equivalent enumerated protein results
  with `merged_haplotypes` provenance (`merged_equivalent_haplotypes` warning);
  clusters exceeding either limit fall back without exponential expansion and are
  labeled `COMBINATORIAL_LIMIT`.
- WT retains germline variants on the candidate haplotype and removes all somatic
  variants. MT adds the candidate's somatic combination to that WT background.
- Variants are applied together in cDNA coordinates, supporting adjacent variants,
  indel offsets, and reading-frame restoration.
- Frameshifts and stop-loss variants are translated to the first new stop codon,
  entering the 3′ UTR when necessary. If the transcript still has no terminal stop,
  it is labeled `no_terminal_stop`.
- Essential splice-site disruptions (`splice_donor_variant`,
  `splice_acceptor_variant`) and `start_lost` reject the transcript when somatic
  or homozygous germline, whereas non-canonical annotations such as
  `splice_region_variant` and `splice_polypyrimidine_tract_variant` are retained
  with warnings; heterozygous germline splice disruptions or exon-boundary
  projection failures are logged as rejections and excluded with warnings rather
  than dropping valid somatic candidates. Complex records spanning exon/intron
  boundaries are rejected per transcript/site.
- Only MT peptides covering a somatic change or a newly created sequence junction
  are emitted, and windows identical to their paired WT peptide are excluded. A
  same-length WT window is extracted with local coordinate anchors; WT is empty
  when a purely novel region has no reliable anchor.
- Identical peptide sequences from distinct transcripts, variant sets, haplotypes,
  or positions remain separate in `peptides.tsv` and are aggregated across sources
  in `unique_peptides.tsv` and `peptide_sources.jsonl`.

## `build` Outputs

- `peptides.tsv`: per-source MT/WT peptides, positions, gene/transcript, constituent
  variants, phase set/source, merged haplotypes, `in_same_wt_protein` repeat flag,
  consequences, and warnings
- `peptides.fasta`: separate MT records for every provenance, plus WT where
  available
- `unique_peptides.tsv`: unique `mt_peptide` aggregation with source/candidate/
  transcript counts and aggregated provenance
- `peptide_sources.jsonl`: full lossless source records grouped per unique
  `mt_peptide`
- `proteins.fasta`: complete WT/MT proteins for every candidate
- `candidates.jsonl`: compact structured provenance for every candidate (including
  transcript summary and run-length encoded `mt_to_wt_segments`)
- `sequence_audit.jsonl`: sequence-operation-level provenance tracing
  `phase decision -> transcript -> cDNA edit -> protein -> peptide`
- `run.json`: input SHA-256 values, reference versions, tool versions, parameters,
  statistics, per-variant outcomes, and output inventory
- `rejected.tsv`: per-record/per-transcript rejection reasons from `build`

Earlier stages save their own rejection tables. A bad individual record is
rejected and processing continues; malformed files, reference mismatches, and
external-command failures terminate immediately with a nonzero exit status. A run
with zero candidate peptides is successful, reports a count of zero, and returns
0. Every final file is written to a temporary file and then renamed atomically.

## Currently Unsupported

- Multi-sample VCFs
- CNV, LOH, tumor purity, and subclonal copy number
- RNA expression, RNA phasing, and aberrant-splicing reconstruction
- Alternative start sites for start-loss variants
- Structural variants, fusions, and variants with event length greater than or
  equal to 50 bp
- Mitochondrial, patch, ALT, and decoy sequences
- Sex, PAR, and ploidy validation for chrX/chrY
- HLA typing, MHC binding, antigen processing, and immunogenicity prediction

## Project Layout

```text
src/mutation2peptide/   Python package, five-stage CLI, audit, and phase decisions
tests/unit/             Unit tests for coordinates, sequence, phasing, and peptides
tests/integration/      Synthetic build tests and optional external-tool tests
tests/fixtures/         Minimal synthetic FASTA, GENCODE GTF, and annotated VCF
.github/workflows/      Python 3.12 CI
```

Test BAM/BAI files are generated from synthetic reads in temporary directories.
The default test suite simulates external workflow boundaries; when `bcftools`,
WhatsHap, or VEP is detected, additional command/version integration tests run.

## License

This project is licensed under the [BSD 3-Clause License](LICENSE).

## Official References

- [NCBI GRCh38.p14](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)
- [GENCODE Human Release 50](https://www.gencodegenes.org/human/release_50.html)
- [Ensembl Variant Effect Predictor](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [VEP cache](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html)
- [bcftools norm](https://samtools.github.io/bcftools/bcftools#norm)
- [WhatsHap documentation](https://whatshap.readthedocs.io/en/latest/)
- [VCF v4.5 specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
