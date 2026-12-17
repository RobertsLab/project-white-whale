# White Whale

**Public DNA methylation of the Pacific oyster (*Crassostrea / Magallana gigas*),
reprocessed from raw reads on one reference, so studies can be compared.**

Two goals:

1. **Characterize DNA methylation across the genome, across studies**: what is
   shared and what varies by tissue, life stage, population, ploidy and
   treatment.
2. **Determine the role of DNA methylation in regulating gene expression**,
   using every study with paired RNA-seq.

The design, analyses and phases are in [PLAN.md](PLAN.md). The structure
follows [AREE](https://github.com/sr320/AREE), narrowed to one species and one
assay family.

> **Status: processing the backlog (Phase 4).** The registry, the claim
> system, the compute profiles (desktop, raven, klone), the methylation
> workflow, the reference bundle, the C/T SNP mask and gene-level tables are in
> place. Studies are being run across machines; the first,
> ROBERTS2022_PH_PLOIDY_WGBS, is merged with a gene-level analysis in
> [`analysis/ROBERTS2022_PH_PLOIDY_WGBS/`](analysis/ROBERTS2022_PH_PLOIDY_WGBS/README.md).
> Eight studies are merged and pooled; the cross-study views (Phase 5) are the
> [methylation landscape](https://robertslab.github.io/project-white-whale/atlas/landscape.html),
> [cross-study concordance](https://robertslab.github.io/project-white-whale/atlas/concordance.html)
> and [gene methylation classes](https://robertslab.github.io/project-white-whale/atlas/genes.html)
> ([docs/atlas.md](docs/atlas.md)), rebuilt whenever a study merges.
> Per-study progress is on the [dashboard](https://robertslab.github.io/project-white-whale/).
> See [PLAN.md §9](PLAN.md#9-phases).

## Dashboard

Progress and findings are published at
<https://robertslab.github.io/project-white-whale/>, rebuilt by
`.github/workflows/pages.yml` on every push to `main` and every three hours
from the backlog, the registered studies, the claims on study branches and the
gannet mirror. Nothing on it is typed in: when a study's run finishes, the
workflow records its stage and commits its QC and methylation summary
(`whale record-run`), and each summary becomes that study's finding. To view
it locally:

```bash
whale build-dashboard && python3 -m http.server --directory site 8765
```

## Install

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
whale --help
```

Requires Python ≥ 3.10. Running the workflow also needs Nextflow ≥ 24.10 and
Docker or Apptainer.

## How studies get processed

Every public study is one entry in [`registry/backlog.tsv`](registry/backlog.tsv).
A machine **checks a study out** by claiming it: `whale start-study` creates a
branch and worktree for the study and pushes the branch. The push is the claim,
so two machines cannot take the same study (a race under two different branch
names is caught right after the push and by CI). Progress is recorded on the branch
and every machine can see it.

```bash
whale backlog                       # what is free, claimed (where, how far) or registered
whale start-study --accession PRJNA682817 --study-id ROBERTS2022_PH_PLOIDY_WGBS --profile raven
cd ../white-whale-ROBERTS2022_PH_PLOIDY_WGBS
whale fetch-samplesheet --bioproject PRJNA682817 --condition-attribute ploidy --condition-attribute water_pH
# ...fill the study YAML...
whale fetch-fastq --mark-staged      # from the gannet mirror (else ENA), MD5-verified; stage -> fastq_staged
nextflow run workflows/methylation -c config/ROBERTS2022_PH_PLOIDY_WGBS.config -profile raven
#   or both at once (desktop, raven): whale fetch-fastq --launch
#   on success the run records itself: QC gate, summaries and methylomes committed or uploaded,
#   stage -> summarized, PR marked ready where `gh` is installed, finding on the dashboard (`whale record-run`)
whale claims                        # every claimed study, its machine and stage
```

The study's PR changes only that study's files, so study PRs merge in any order.
Details: [running studies on several machines](docs/running_studies_on_several_machines.md),
[compute profiles (desktop, raven, klone)](docs/compute_profiles.md),
[adding a study](docs/adding_a_study.md),
[the reference bundle](docs/reference_bundle.md),
[gene-level methylation](docs/gene_methylation.md),
[the C/T SNP mask](docs/snp_mask.md),
[mirroring FASTQ to gannet](docs/fastq_mirror.md),
[the atlas: pooled tables, landscape and concordance](docs/atlas.md),
[re-derived differential methylation](docs/differential.md),
[methylation and expression (Goal 2)](docs/regulation.md),
[asking Claude about the results (`whale mcp`)](docs/mcp.md).

## Commands

| Command | Purpose |
|---|---|
| `whale backlog` | The backlog with each study's state: free, registered, or claimed (machine and stage) |
| `whale start-study --accession <PRJ…> --study-id <ID> --profile <desktop\|raven\|klone> [--part <P>]` | Check a study (or one part of a registered study) out to this machine |
| `whale set-status --stage <stage> [--note …] [--run-name …]` | Record progress on the current study branch; commits and pushes |
| `whale claims` | Every claimed study, from the pushed branches |
| `whale release-study --branch <b> --reason …` | Give a claim up so another machine can take it |
| `whale fetch-samplesheet --bioproject <PRJ…> --condition-attribute <a> […] [--show-attributes]` | Sample sheet, FASTQ manifest (ENA MD5s) and provenance from the deposited metadata; downloads nothing |
| `whale fetch-reference [--rnaseq] [--plan] [--check]` | Fetch, MD5-verify and derive the reference bundle (genome, GTF, chrom.sizes, feature BEDs) |
| `whale fetch-fastq [--dry-run] [--jobs N] [--run R] [--mark-staged \| --launch]` | Stage a study's FASTQ: from the gannet mirror where it has the files, ENA otherwise; resumable, MD5-verified, recorded in `fastq_staged.tsv`. `--launch` then starts the study's `nextflow run` (desktop, raven) |
| `whale mirror-fastq [--accession <PRJ…>] [--plan] [--jobs N] [--max-gb G]` | Prefetch backlog FASTQ to gannet: NCBI `.sra` converted on raven (ENA as fallback), verified and resumable |
| `whale build-dashboard [--no-claims] [--no-mirror]` | Write `site/data.json` for the progress dashboard (`site/index.html`, published to GitHub Pages) |
| `whale build-atlas [--out DIR]` | Pool the merged, SNP-masked studies' gene tables and write the atlas pages' data (`site/atlas/data/`): pooled tables, landscape, concordance |
| `whale fetch-rnaseq-samplesheet --study <ID> --condition-attribute <a> [--show-attributes]` | RNA-seq sample sheet and FASTQ manifest for a study's `paired_rnaseq.bioproject`, in `data/studies/<ID>/rnaseq/` ([docs/rnaseq.md](docs/rnaseq.md)) |
| `whale record-run --results <dir>` | Record a finished methylation run on its study branch: QC gate, summaries, methylomes uploaded, stage (the workflow runs it itself) |
| `whale record-enrichment --results <dir>` | The same for a MeDIP / MBD run (`workflows/enrichment`; [docs/enrichment.md](docs/enrichment.md)) |
| `whale record-mask <mask_dir>` | Upload a C/T SNP mask to the data host and register it in `data/reference/snp_masks.yaml` ([docs/snp_mask.md](docs/snp_mask.md)) |
| `whale replicate` | Test each study's published claims (`claims.yaml`) against its re-derived results ([docs/replication.md](docs/replication.md)) |
| `whale validate-curation` | Validate the curated sample tables (`data/studies/*/sample_curation.tsv`; [docs/sample_curation.md](docs/sample_curation.md)) |
| `whale build-gene-info` | Write `data/reference/gene_info/<ACCESSION>.tsv.gz` (GeneID, symbol, description) from the GTF |
| `whale autopilot tick --dry-run` | Print the next transition of every study, with a digest ([docs/autopilot.md](docs/autopilot.md)) |
| `whale record-rnaseq --results <dir>` | Record a finished `workflows/rnaseq` run: commit gene matrices and QC, upload the rest (the workflow runs it itself) |
| `whale differential [--study <ID> … \| --all] [--plan] [--engine docker\|apptainer\|local]` | Re-derive differential methylation per gene with one shared DSS model (PLAN.md §6.3); writes `data/studies/<ID>/differential/` |
| `whale mcp [--repo DIR]` | Read-only MCP server over the summarized results, for Claude Code and Claude Desktop (`pip install -e ".[mcp]"`; [docs/mcp.md](docs/mcp.md)) |
| `whale validate-study [files] [--strict]` | Validate study YAMLs against the schema and vocabularies |
| `whale validate-status [files]` | Validate `status.yaml` files |
| `whale build-registry` | Rebuild `registry/study_registry.csv` (not committed) |
| `whale check-study-scope --branch <b>` | Fail if a study branch touches files it does not own (run by CI) |
| `whale profiles` | The compute profiles |

## Layout

```
registry/        backlog.tsv, studies/<STUDY_ID>.yaml, controlled_vocabularies/
schemas/         study and status JSON schemas
workflows/       methylation/, rnaseq/ (paired expression, Goal 2), enrichment/ (MeDIP / MBD),
                 snp_mask/ (Nextflow DSL2);
                 differential/dss.R (shared DSS model, `whale differential`)
modules/         Nextflow processes
config/          base.config (profiles) and one config per study
data/            reference/ (assembly registry), studies/<STUDY_ID>/ (small committed outputs);
                 raw/, methylomes/ and reference bundles are per-machine symlinks
src/whale/       the `whale` CLI
analysis/        per-study analyses (analysis/<STUDY_ID>/)
tests/           pytest suite and workflow fixtures
docs/            how-tos
```

## The previous White Whale

Until October 2026 this repository was a catalogue of public *C. gigas*
RNA-seq and methylation datasets with a downloader. That catalogue is the seed
of `registry/backlog.tsv`; the earlier files are in the git history (commit
`c7c64dd`).

## License

MIT. See [LICENSE](LICENSE).
