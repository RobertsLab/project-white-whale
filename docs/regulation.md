# Methylation and expression: `whale build-regulation`

Goal 2 asks what DNA methylation does to gene expression (PLAN.md §7.2). This
page covers analysis 1, **level**, and a first test of the **transcriptional
opportunity** hypothesis, which touches analyses 2 (variability) and 3
(isoforms). `whale build-regulation` builds it from the studies merged to
`main`, and the page is published at `atlas/regulation.html`. Analyses 4–5
(co-change, plasticity) are not built yet.

## Which studies

A study is analysed when all of these hold:

- it is merged, and its gene tables are SNP-masked
  ([gene-level methylation](gene_methylation.md));
- its RNA-seq is quantified on the same assembly
  (`data/studies/<ID>/rnaseq/`, [RNA-seq](rnaseq.md));
- its registration declares how the two are paired, in `paired_rnaseq.match`.

A study with RNA-seq but no `match` is listed on the page with the reason.

### Declaring the pairing

No deposit here records which RNA-seq library came from which methylation
pool, so libraries are matched **by group**, never animal to animal. Each
entry selects the libraries whose sample-sheet columns equal the values given.
The `methylation` side reads `samplesheet.tsv`, and the `rnaseq` side reads
`rnaseq/samplesheet.tsv`:

```yaml
paired_rnaseq:
  relationship: same_animals
  bioproject: "PRJNA407831"
  match:
    - label: "before heat (0 h)"
      methylation: {temperature: "C"}
      rnaseq: {temp: "35_0"}
    - label: "35 C, 6 h"
      methylation: {temperature: "H"}
      rnaseq: {temp: "35_6"}
  match_note: "Why these groups, and what is left out."
  replicates_within: [isolate]   # optional: RNA-seq columns that split a group into true replicates
```

`replicates_within` matters only for expression noise (below). WANG2020 pools
two origins in each group, and the origins differ in expression. Without
`replicates_within` that difference would count as noise.

Match only what the deposits support. WANG2020 pools both origins on each side.
Its RNA-seq names the populations BYQ and LT, but nothing deposited says which
is intertidal and which subtidal. Libraries that failed QC are dropped on both
sides. RNA-seq libraries no group selects, such as WANG2020's 24 h time point,
are counted on the page and left out.

## What is computed

Methylation and expression are first worked out per group, then the analyses
below run on them:

- **A group's methylation:** each gene's summed methylated and total calls over
  the group's passing libraries, as %. A gene counts only where the median
  library has at least 5 covered CpGs.
- **A group's expression:** the mean of log2(TPM + 1) over the group's passing
  RNA-seq libraries.
- **All matched groups:** the same, over every matched library together.

**Gene-body methylation against expression**, for each group, all groups
together, and every methylation sample on its own (against its group's
expression):

- **Bins:** genes are binned by 10 percentage points of methylation. Each bin
  reports the genes in it, median and interquartile range of expression, and
  the share with TPM ≥ 1.
- **Correlation:** Spearman's rho over all genes.
- **Shape test** (two lines; Simonsohn 2018, *Adv Methods Pract Psychol Sci*
  1:538):
  - The breakpoint is the centre of the bin with the highest median
    expression, among bins of at least 100 genes.
  - Separate least-squares lines are fitted below and above it.
  - The relation is called **bell-shaped** when the slope is significantly
    positive below and significantly negative above (p < 0.05). Otherwise it
    is called rising, falling or flat.
  - With thousands of genes on each side, the slopes' z statistics use the
    normal distribution.
  - The breakpoint is chosen from the same data the lines are fitted to,
    which makes the test somewhat lenient. The per-sample results show how
    stable the shape is.

**Promoter methylation against expression, by promoter CpG o/e.**

- **CpG o/e:** each promoter (−1 kb/+200 bp of the TSS, features/promoters.bed)
  has a CpG observed/expected ratio: CpG × length / (C × G), over non-N bases.
  It is a column of the committed gene table,
  `data/reference/gene_info/<ASSEMBLY>.tsv.gz`, written by
  `whale build-gene-info` from the bundle's FASTA.
- **Strata:** genes are split into tertiles of promoter CpG o/e. For each
  tertile the page shows the binned medians, Spearman's rho and the share of
  promoters methylated at ≥ 10%.
- **Overlap with the gene body:** the promoter window overlaps the first 200 bp
  of the gene. In oyster, where methylation sits mainly in gene bodies, that
  overlap is part of what the promoter values show.

## Transcriptional opportunity

**Hypothesis:** lower gene-body methylation leaves a gene open to more
transcriptional possibilities. Two measures test it. Each is set against
gene-body methylation with the gene's expression level held constant.

- **Isoform diversity.** In each library, take each gene's isoform shares from
  the transcript-level Salmon TPMs. The measure is their normalized Shannon
  entropy, H / ln(k) for a gene with k annotated isoforms: 0 when one isoform
  carries everything, 1 when all isoforms are equal.
  - Only genes with k ≥ 2 and gene TPM ≥ 1 in that library count.
  - A group's value is the mean over its libraries, needing at least half of
    them.
  - Transcripts map to genes through the committed
    `data/reference/gene_info/<ASSEMBLY>.tx2gene.tsv.gz`, written by
    `whale build-gene-info`.
- **Expression noise.** Within each replicate cell (a matched group split by
  `replicates_within`, at least 3 libraries), compute log2 CV² of TPM across
  the libraries. Subtract the median log2 CV² of genes with similar mean
  expression (50 quantile strata of mean TPM).
  - Above 0, the gene varies more between replicates than genes expressed as
    highly.
  - Only genes with mean TPM ≥ 1 count.
  - A group's value is the mean over its cells.

**The test:**
- **Partial Spearman ρ** between gene-body methylation and the measure, on
  ranks, with expression regressed out of both (for isoforms, the log number
  of isoforms too). Fisher's z gives the p-value.
- **Verdict:** "supported" means a significantly negative partial ρ (p < 0.05),
  "opposite" a significantly positive one. Otherwise there is no association.
- **Reported alongside:** the plain ρ, ρ within expression tertiles, the
  measure binned by methylation, and every methylation sample on its own.

The transcript matrix is not committed. `whale build-regulation` downloads
`transcript_tpm.tsv.gz` from the data host, using the URL in
`rnaseq/rnaseq_manifest.tsv`. It checks the file's SHA-256 and caches it
(default `~/.cache/whale/regulation`, or `--cache`). With `--offline`, or when
the download or checksum fails, the isoform measure is shown as unavailable,
with the reason, and the rest is built as usual.

**WANG2020** (heat groups 0 h and 35 C 6 h, noise measured within origin):

- **Expression noise: supported.** Partial ρ is −0.33 over 21,168 genes.
  - Each group: −0.25 and −0.34.
  - Every one of the 12 samples: −0.25 to −0.35.
  - Within each expression tertile: −0.14, −0.42 and −0.43.
  - Unmethylated genes (< 10%) sit 0.4 log2 units above typical noise.
    Genes methylated at 70–80% sit 0.8 below.
- **Isoform diversity: no association at equal expression.** Partial ρ is
  0.004 over 8,424 multi-isoform genes. The plain ρ (+0.11) comes from
  expression: more highly expressed genes show more of their isoforms.

**Caveats:**
- The noise here is variation between replicate libraries, which are animals
  or pools. It is not cell-to-cell noise.
- Isoform entropy is limited by the annotation (RefSeq isoforms) and by
  short-read quantification of overlapping transcripts.

## Outputs (`site/atlas/data/`, built in CI, not committed)

| File | What |
|---|---|
| `regulation.json` | everything the page shows: per study, its groups, bins, shape tests, promoter strata and per-sample results |
| `tables/regulation.<STUDY_ID>.tsv.gz` | one row per gene: promoter CpG o/e and tertile, the number of annotated isoforms, then gene-body and promoter methylation, expression, isoform entropy and adjusted noise for each group and for all groups |

```bash
whale build-gene-info        # once per assembly: gene table with promoter composition, and tx2gene
whale build-regulation       # writes site/atlas/data/regulation.json (fetches transcript matrices)
```

## Caveats shown with the results

- **Not independent replication.** Same-animal RNA-seq links methylation to
  expression in those animals. It is not an independent study of either.
- **Matched by group, and only as far as the deposits support.** Pooled
  libraries (WANG2020 pools five oysters per library) average individual
  variation.
- **Associations, not causes.** A bell shape describes how the two co-vary
  across genes. It does not say that methylation sets expression.
- **Kept apart by chemistry tier.** Results are reported per study and never
  pooled across chemistry tiers (§7.2 item 6). A pooled estimate across
  studies waits until at least three paired studies are analysed.
