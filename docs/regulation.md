# Methylation and expression: `whale build-regulation`

Goal 2 asks what DNA methylation does to gene expression (PLAN.md §7.2). This
page covers analysis 1, **level**; a first test of the **transcriptional
opportunity** hypothesis, which touches analyses 2 (variability) and 3
(isoforms); and analyses 4, **co-change**, and 5, **plasticity**, which need the
study's differential expression (`whale rnaseq-differential`, below).
`whale build-regulation` builds it from the studies merged to `main`, and the
page is published at `atlas/regulation.html`.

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

**Comparison sets.** By default every group is compared with the first group of
the list. A study with several strata, such as FALLET2022 (two families, two
generations, larvae and juveniles), gives each group a `set`. Each group is then
compared with the first group of its own set, and each set gets its own DESeq2
model, so larvae and juveniles do not share one dispersion trend. Contrast names
are prefixed with the set (`juveniles_F1.isolation_sourceExposed`), and
plasticity uses the set's reference group as the baseline. For co-change, give
the study a DSS model fitted `within` the same factors (see
[differential.md](differential.md)). A set's contrast is then joined to the job
whose stratum holds the set's methylation groups (for example
`exposure.Juvenile.F1` for `dev_stage=Juvenile,generation=F1`), the most
specific one if several do. Without such a job, the study-wide main effect is
used.

```yaml
  match:
    - {label: "F1 juveniles, UV", set: "juveniles F1", methylation: {...}, rnaseq: {...}}
    - {label: "F1 juveniles, exposed", set: "juveniles F1", methylation: {...}, rnaseq: {...}}
```

**Pools sequenced more than once.** RNA-seq libraries that share a BioSample are
one sample: one pool sequenced as two libraries, as for FALLET2022's larvae.
DESeq2 sums their counts, and expression noise averages their TPM before
comparing samples, so a technical repeat never counts as a replicate. Studies
flagged `shared_biosample` keep every library apart.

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

**FALLET2022** (four exposed-vs-UV sets, 35 methylation samples, noise
measured within family):

- **Level:** gene-body methylation and expression form a bell over 31,847
  genes, peaking near 45% (ρ 0.39). Each of the 8 groups and each of the 35
  samples is bell-shaped on its own. The peak is at 55% in larvae and 45–65% in
  juveniles.
- **Expression noise: supported.** Partial ρ is −0.40 over 21,109 genes.
  - Juvenile groups: −0.33 to −0.35.
  - Larval groups: −0.21 to +0.06. Each larval library is a pool of
    10,000–20,000 larvae, which averages away most of the differences between
    animals.
  - Within each expression tertile: −0.16, −0.49 and −0.47.
- **Isoform diversity: a weak negative association.** Partial ρ is −0.054 over
  8,344 genes (p < 10⁻⁶). It is significant only because so many genes go
  in. Each group's ρ is between −0.02 and +0.01, and the high-expression
  tertile goes the other way (+0.03).

**Caveats:**
- The noise here is variation between replicate libraries, which are animals
  or pools. It is not cell-to-cell noise.
- Isoform entropy is limited by the annotation (RefSeq isoforms) and by
  short-read quantification of overlapping transcripts.

## Change under treatment: co-change and plasticity

Both analyses compare the matched groups, so they need a differential test on
each side:

- **Methylation:** the study's DSS results (`whale differential`,
  [docs/differential.md](differential.md)), from the additive model's test of
  the contrast's coefficient.
- **Expression:** `whale rnaseq-differential --study <ID>` runs DESeq2 1.50.2
  (pinned container `quay.io/biocontainers/bioconductor-deseq2:1.50.2--r45ha27e39d_0`,
  through Docker or Apptainer; script `workflows/differential/deseq2.R`) on the
  study's committed Salmon gene counts.
  - **Design:** the passing RNA-seq samples of the matched groups, every
    group against the first group of its comparison set (the reference), one
    model per set, with the `replicates_within` columns as covariates when
    they vary within a group. WANG2020 has one set, `~ isolate + group` over
    24 libraries.
  - **Counts:** Salmon's estimated reads, rounded, with each sample's average
    transcript length as the offset (as tximport does); libraries of one
    BioSample are summed first. Genes need ≥ 10 reads in ≥ 3 samples of the set.
  - **Test:** Wald test, Benjamini-Hochberg with DESeq2's independent
    filtering, significant at FDR < 0.05. `log2fc_shrunk` is lfcShrink with the
    normal prior.
  - **Naming:** the contrast takes the name DSS gives the same coefficient
    (factor id + level, e.g. `temperatureH`), found from the one design factor
    in which the two groups' `methylation` selectors differ. That is how the
    two sides are joined. A contrast with no such factor gets plasticity only.
  - **Output** (committed): `data/studies/<ID>/rnaseq/differential/` holds
    `design.tsv`, `contrasts.tsv`, `<contrast>.tsv.gz` (gene_id, base_mean,
    log2fc, lfc_se, stat, p, fdr, log2fc_shrunk), `run_info.tsv` and
    `summary.yaml`.

**Co-change (analysis 4).** Over genes tested on both sides:

- **2 × 2 table:** differentially methylated genes (DMGs, DSS FDR < 0.05)
  against differentially expressed genes (DEGs, DESeq2 FDR < 0.05). It reports
  the overlap, the overlap expected by chance, the odds ratio with its 95%
  interval (0.5 added to every cell when one is zero), and Fisher's exact
  p-value. "Enriched" means significantly more overlap than chance.
- **No odds ratio** when either set is empty, or when no gene is in both and
  fewer than one is expected. There the 0.5 added to each cell, not the data,
  sets the odds ratio: FALLET2022's F1 juveniles (0 of 13 against 0.02
  expected) would get 19 with an interval of 1.1–330 and p = 1. The page shows
  "–", and Fisher's p and the verdict are still reported.
- **Directions** of the genes in both sets: hyper + up, hyper + down, hypo + up,
  hypo + down.
- **Rank ρ** of the two Wald statistics over every gene, with no significance
  cut on either side.
- **Across studies:** a DerSimonian-Laird random-effects odds ratio with I², per
  region, once at least 3 studies have a co-change table with an odds ratio
  (each study's first such contrast).

**Plasticity (analysis 5).** Do genes with less gene-body methylation at
baseline change expression more?

- **Measure:** |log2FC| of the contrast, for genes with DESeq2 base mean ≥ 20.
- **Test:** partial Spearman ρ against the reference group's gene-body
  methylation, with the reference group's expression held constant, as in the
  opportunity tests. "Supported" means a significantly negative partial ρ.
- **Checks reported alongside:**
  - the same test with the gene's replicate noise also held constant: a
    noisier gene shows a larger fold change by chance alone, and less
    methylated genes are noisier;
  - the same test on the shrunken |log2FC|;
  - the share of genes called differentially expressed in each methylation bin.
- **Why unshrunken:** the normal prior shrinks large true changes hard. For
  WANG2020's heat-shock genes it turns HSP68's log2FC of 8 into 0.5. So the main
  test uses the unshrunken fold change on genes with enough reads.

**WANG2020** (35 C 6 h against before heat, `temperatureH`):

- **Expression:** 488 of 23,421 genes differ (320 up, 168 down). The strongest
  are heat-shock genes: HSP68 copies at log2FC ≈ 8, and BAG3.
- **Co-change: none.** None of the 38 differentially methylated genes (gene
  body) is differentially expressed, against 0.8 expected by chance (p = 1;
  too few expected for an odds ratio). Promoters: 0 of 30, against 0.6
  expected. The two statistics barely rank together over all genes (ρ 0.017
  for gene bodies, 0.008 for promoters). With only 53 genes changing
  methylation in 6 h, the test has little power.
- **Plasticity: supported.** Partial ρ is −0.23 over 18,658 genes.
  - With replicate noise also held constant: −0.17.
  - Shrunken |log2FC|: −0.10.
  - Within each expression tertile: −0.15, −0.24 and −0.27.
  - Median |log2FC| falls from 0.14 in unmethylated genes to 0.06–0.07 at
    50–80% methylation.
  - 2.7% of unmethylated genes are called differentially expressed, against
    about 1% at 50–70%.

**Caveats:**
- Methylation was measured once per animal pool at each time point, so
  "baseline" methylation is that of the 0 h pools. It is not the same animals
  measured before and after heat.
- A 6 h heat shock is short for methylation to change. The co-change result
  says the response is not driven by methylation changes at this time scale.
  It does not rule out a role of baseline methylation, which is what
  plasticity tests.

**FALLET2022** (larvae raised for their first 10 days in seawater that had
flowed past pathogen-free donor oysters, against UV-treated seawater. There are
four sets, one per stage × generation, and each is joined to the DSS `exposure`
job of the same stratum. In F2, treatment is confounded with lineage; see the
registry's limitations.):

| Set | DEGs (FDR < 0.05) | Gene-body DMGs | Both (expected) | Odds ratio (95% CI), p | Plasticity partial ρ |
|---|---|---|---|---|---|
| F1 larvae, Fa.32 (3 vs 3) | 5,369 of 20,274 | 0 | 0 (0) | none (no DMGs) | −0.18 |
| F2 larvae, Fa.11 (3 vs 3) | 5,202 of 19,988 | 49 | 9 (12.8) | 0.64 (0.31–1.32), 0.26 | −0.23 |
| F1 juveniles (6 vs 6) | 46 of 23,889 | 13 | 0 (0.02) | none (0.02 expected), 1.0 | −0.29 |
| F2 juveniles (6 vs 6) | 545 of 25,714 | 114 | 6 (2.4) | 2.6 (1.1–5.9), 0.035 | −0.26 |

- **Co-change: enriched only in F2 juveniles.** There, 6 of 114 changed gene bodies are
  differentially expressed, against 2.4 expected. Four of the six lose
  methylation and lose expression. Promoters show no enrichment in any set.
  Over all genes, the two Wald statistics barely rank together (ρ ≤ 0.02).
- **Plasticity: supported in all four sets.**
  - With replicate noise also held constant: −0.17 to −0.25.
  - Shrunken |log2FC|: −0.13 to −0.19.
  - Each set holds within each expression tertile, most weakly in the low
    tertile (−0.06 to −0.17).
- **The larval sets change a quarter of all genes.** Each is one family, three
  pools per treatment and one exposure system per treatment. The contrast
  carries any tank or system effect, as well as the exposure, so their DEG
  counts are an upper bound on the exposure's effect.
- **Libraries:** each day-10 larval pool was sequenced as two libraries. In
  F2, one library of every pool maps at 31–45% and the other at 66–69%. They
  are summed per pool, so every pool, UV or exposed, gets one of each.

## Outputs (`site/atlas/data/`, built in CI, not committed)

| File | What |
|---|---|
| `regulation.json` | everything the page shows: per study, its groups, bins, shape tests, promoter strata, per-sample results, and co-change and plasticity per contrast; the pooled co-change across studies |
| `tables/regulation.<STUDY_ID>.tsv.gz` | one row per gene: promoter CpG o/e and tertile, the number of annotated isoforms, then gene-body and promoter methylation, expression, isoform entropy and adjusted noise for each group and for all groups; per contrast, log2FC and its FDR, and the methylation difference and FDR in gene body and promoter |

```bash
whale build-gene-info                       # once per assembly: gene table with promoter composition, and tx2gene
whale rnaseq-differential --study <ID>      # once per study: DESeq2 between the matched groups (committed)
whale build-regulation                      # writes site/atlas/data/regulation.json (fetches transcript matrices)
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
