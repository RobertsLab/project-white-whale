"""The `whale` command line."""
from __future__ import annotations

import subprocess
import sys
from http.client import HTTPException
from pathlib import Path

import click
import yaml

from whale import __version__
from whale.claims import (
    ClaimError,
    list_claims,
    parse_branch,
    registered_on,
    release_study,
    remote_study_branches,
    set_status,
    start_study,
)
from whale.paths import find_repo
from whale.registry import build_index, load_backlog, load_studies, study_files
from whale.scope import check_scope
from whale.validate import validate_status, validate_study_file
from whale.vocab import load_vocab


def _repo() -> Path:
    try:
        return find_repo()
    except FileNotFoundError as exc:
        raise click.ClickException(str(exc)) from None


def _table(rows: list[dict], columns: list[str]) -> str:
    if not rows:
        return "(none)"
    widths = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in columns}
    lines = ["  ".join(c.ljust(widths[c]) for c in columns),
             "  ".join("-" * widths[c] for c in columns)]
    lines += ["  ".join(str(r.get(c, "")).ljust(widths[c]) for c in columns) for r in rows]
    return "\n".join(lines)


@click.group()
@click.version_option(__version__, prog_name="whale")
def main():
    """White Whale: public DNA methylation of the Pacific oyster, reprocessed on one footing."""


# --- registry ----------------------------------------------------------------

@main.command("validate-study")
@click.argument("files", nargs=-1, type=click.Path(exists=True, dir_okay=False))
@click.option("--strict", is_flag=True, help="Treat warnings (fields not yet filled in) as errors.")
def validate_study_cmd(files, strict):
    """Validate study YAMLs (default: every file in registry/studies/)."""
    repo = _repo()
    paths = [Path(f) for f in files] or study_files(repo)
    failed = False
    for path in paths:
        res = validate_study_file(path, repo)
        bad = res.errors or (strict and res.warnings)
        click.echo(f"{'FAIL' if bad else 'ok  '}  {path}")
        for e in res.errors:
            click.echo(click.style(f"      error: {e}", fg="red"))
        for w in res.warnings:
            click.echo(click.style(f"      warning: {w}", fg="yellow"))
        failed |= bool(bad)
    if not paths:
        click.echo("No study YAMLs in registry/studies/ yet.")
    sys.exit(1 if failed else 0)


@main.command("validate-status")
@click.argument("files", nargs=-1, type=click.Path(exists=True, dir_okay=False))
def validate_status_cmd(files):
    """Validate status.yaml files (default: every one under data/studies/)."""
    repo = _repo()
    paths = [Path(f) for f in files] or sorted((repo / "data" / "studies").rglob("status.yaml"))
    failed = False
    for path in paths:
        try:
            errors = validate_status(yaml.safe_load(path.read_text()) or {}, repo)
        except yaml.YAMLError as exc:
            errors = [f"could not parse YAML: {exc}"]
        click.echo(f"{'FAIL' if errors else 'ok  '}  {path}")
        for e in errors:
            click.echo(click.style(f"      error: {e}", fg="red"))
        failed |= bool(errors)
    sys.exit(1 if failed else 0)


@main.command("validate-curation")
@click.argument("study_ids", nargs=-1)
def validate_curation_cmd(study_ids):
    """Validate curated sample tables (default: every data/studies/*/sample_curation.tsv)."""
    from whale.curation import FILENAME, validate_curation
    from whale.results import read_tsv

    repo = _repo()
    studies = repo / "data" / "studies"
    paths = [studies / s / FILENAME for s in study_ids] or sorted(studies.glob(f"*/{FILENAME}"))
    failed = False
    for path in paths:
        sheet = path.parent / "samplesheet.tsv"
        ids = [r["sample_id"] for r in read_tsv(sheet)] if sheet.exists() else []
        errors = validate_curation(path, ids, repo) if sheet.exists() else [f"{sheet} is missing"]
        click.echo(f"{'FAIL' if errors else 'ok  '}  {path}")
        for e in errors:
            click.echo(click.style(f"      error: {e}", fg="red"))
        failed |= bool(errors)
    if not paths:
        click.echo("No curated sample tables yet.")
    sys.exit(1 if failed else 0)


@main.command("build-registry")
@click.option("--out", type=click.Path(dir_okay=False), default=None)
def build_registry_cmd(out):
    """Rebuild registry/study_registry.csv (not committed) from every study YAML."""
    repo = _repo()
    path = build_index(repo, Path(out) if out else None)
    click.echo(f"Wrote {path} ({len(load_studies(repo))} studies)")


@main.command("backlog")
@click.option("--no-fetch", is_flag=True, help="Use the remote branches as last fetched.")
@click.option("--remote", default="origin", show_default=True)
def backlog_cmd(no_fetch, remote):
    """The study backlog, with what is registered, claimed (where, at what stage) or free."""
    repo = _repo()
    registered = load_studies(repo)
    registered_accs = {(s.get("accessions") or {}).get("bioproject"): sid for sid, s in registered.items()}
    try:
        claims = list_claims(repo, remote=remote, fetch=not no_fetch)
    except ClaimError as exc:
        click.echo(click.style(f"Could not read claims from {remote}: {exc}", fg="yellow"), err=True)
        claims = []
    by_acc: dict[str, list[dict]] = {}
    for c in claims:
        by_acc.setdefault(c["accession"], []).append(c)

    rows = []
    for b in load_backlog(repo):
        acc = b["accession"]
        held = by_acc.get(acc, [])
        if held:
            state = "; ".join(f"{c['stage']} on {c['machine']}" + (f" ({c['part']})" if c["part"] else "")
                              for c in held)
        elif acc in registered_accs:
            state = f"registered as {registered_accs[acc]}"
        else:
            state = "free"
        rows.append({"accession": acc, "study": b["suggested_study_id"], "chem": b["chemistry"],
                     "runs": b["runs"], "GB": b["fastq_gb"], "rnaseq": b["paired_rnaseq"],
                     "profile": b["suggested_profile"], "state": state})
    click.echo(_table(rows, ["accession", "study", "chem", "runs", "GB", "rnaseq", "profile", "state"]))


@main.command("fetch-samplesheet")
@click.option("--bioproject", required=True, help="BioProject accession, e.g. PRJNA682817.")
@click.option("--study", "study_id", default=None,
              help="study_id the sheet is for (default: the study of the current study branch).")
@click.option("--show-attributes", is_flag=True,
              help="Only list the deposited sample attributes and run labels, to choose --condition-attribute.")
@click.option("--condition-attribute", "condition_attributes", multiple=True,
              help="Sample attribute defining an experimental group (repeatable; combined in order into "
                   "`condition`). May name a --label-pattern group, a --design-table column, or sample_title.")
@click.option("--attribute", "extra_attributes", multiple=True,
              help="Additional sample attribute to carry into the sheet (repeatable).")
@click.option("--label-field", default=None,
              help="Run-report field holding per-library design labels (e.g. library_name, experiment_title).")
@click.option("--label-pattern", default=None,
              help="Regex with named groups applied to --label-field; each group becomes an attribute.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="Keep runs with this ENA library_strategy (repeatable). Default: the methylation "
                   "strategies (Bisulfite-Seq, MeDIP-Seq, MBD-Seq, MRE-Seq).")
@click.option("--design-table", default=None, type=click.Path(exists=True, dir_okay=False),
              help="TSV of design attributes for projects whose BioSamples lack the design; committed with the study.")
@click.option("--design-join", default=None, help="Deposited sample attribute matching the design table's column of that name.")
@click.option("--design-source", default=None, help="Where the design table came from; recorded in provenance.")
@click.option("--out", "out_dir", default=None, type=click.Path(),
              help="Output directory (default: data/studies/<study_id>/).")
def fetch_samplesheet_cmd(bioproject, study_id, show_attributes, condition_attributes, extra_attributes,
                          label_field, label_pattern, library_strategies, design_table, design_join,
                          design_source, out_dir):
    """Build a study's sample sheet and FASTQ manifest from its deposited ENA metadata.

    Downloads no sequence data. Writes samplesheet.tsv, fastq_manifest.tsv (ENA's
    MD5s) and ena_provenance.json into data/studies/<study_id>/.
    """
    from whale.claims import ClaimError as _CE
    from whale.claims import current_branch
    from whale.ena import ENAError, build_samplesheet, sample_attribute_summary

    repo = _repo()
    try:
        if show_attributes:
            for k, vals in sample_attribute_summary(bioproject, list(library_strategies) or None).items():
                shown = ", ".join(v or "''" for v in vals[:8]) + (f", … ({len(vals)} values)" if len(vals) > 8 else "")
                click.echo(f"{k:28} {shown}")
            return
        if not condition_attributes:
            raise click.UsageError("--condition-attribute is required (use --show-attributes to see the choices).")
        if study_id is None:
            try:
                parsed = parse_branch(current_branch(repo))
            except _CE:
                parsed = None
            if parsed is None:
                raise click.UsageError("not on a study branch; pass --study.")
            if parsed[0] != bioproject:
                raise click.UsageError(f"this branch is for {parsed[0]}, not {bioproject}; pass --study to override.")
            study_id = parsed[1]
        report = build_samplesheet(
            bioproject, study_id=study_id,
            out_dir=Path(out_dir) if out_dir else repo / "data" / "studies" / study_id,
            condition_attributes=list(condition_attributes), extra_attributes=list(extra_attributes),
            label_field=label_field, label_pattern=label_pattern,
            library_strategies=list(library_strategies) or None,
            design_table=Path(design_table) if design_table else None,
            design_join=design_join, design_source=design_source, repo=repo)
    except ENAError as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException) as exc:
        raise click.ClickException(f"could not read from ENA (retried): {exc}") from None

    click.echo(f"{report['bioproject']} -> {study_id}: {report['n_runs']} runs, "
               f"{report['n_libraries']} libraries, {report['n_biosamples']} BioSamples")
    click.echo(f"  kept       : {', '.join(report['library_strategies_kept'])}")
    click.echo(f"  layouts    : {', '.join(report['library_layouts'])}")
    click.echo(f"  platforms  : {', '.join(report['instrument_models'])}")
    click.echo(f"  download   : {report['total_fastq_bytes'] / 1e9:.1f} GB of FASTQ")
    click.echo("  groups (libraries / runs):")
    for group, n in report["group_sizes_libraries"].items():
        click.echo(f"    {group:32} {n} / {report['group_sizes_runs'][group]}")
    if report.get("runs_not_kept"):
        click.echo(click.style(f"\nNot kept: {report['runs_not_kept']}. If these are RNA-seq of the same "
                               "animals, record them under paired_rnaseq in the study YAML.", fg="yellow"))
    if report.get("libraries_with_several_runs"):
        click.echo(click.style(f"\n{len(report['libraries_with_several_runs'])} libraries were sequenced in "
                               "several runs. The workflow processes each run separately for now.", fg="yellow"))
    if report.get("biosamples_with_several_libraries"):
        click.echo(click.style(f"\n{len(report['biosamples_with_several_libraries'])} BioSample(s) carry more "
                               "than one library: check whether the design is in a run-level field "
                               "(--label-field) and add the shared_biosample quality flag.", fg="yellow"))
    if report["min_group_libraries"] < 3:
        click.echo(click.style(f"\nSmallest group has {report['min_group_libraries']} libraries: "
                               "consider the low_replication quality flag.", fg="yellow"))
    click.echo(f"\nWrote {', '.join(report['outputs'])} and {report['provenance_file']}")
    click.echo(f"Fill in the study YAML: samples.n_runs={report['n_runs']}, "
               f"samples.n_libraries={report['n_libraries']}, "
               f"data_availability.fastq_size_gb={report['total_fastq_bytes'] / 1e9:.1f}")


@main.command("fetch-reference")
@click.option("--assembly", default=None,
              help="Assembly id or accession from data/reference/genome_assemblies.yaml (default: the default one).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Bundle directory (default: $WHALE_REFERENCE/<ACCESSION>, else data/reference/<ACCESSION>).")
@click.option("--rnaseq", is_flag=True, help="Also fetch the transcript FASTA and build tx2gene.tsv (Goal 2).")
@click.option("--plan", "plan_only", is_flag=True, help="Show what would be fetched, with NCBI MD5s; download nothing.")
@click.option("--check", "check_only", is_flag=True, help="Verify an existing bundle against its provenance.")
def fetch_reference_cmd(assembly, dest, rnaseq, plan_only, check_only):
    """Fetch, MD5-verify and derive the reference bundle (genome, GTF, chrom.sizes, feature BEDs)."""
    from whale.reference import (
        ReferenceError,
        check_bundle,
        default_bundle_dir,
        fetch_bundle,
        plan_bundle,
        resolve_assembly,
    )

    repo = _repo()
    try:
        record = resolve_assembly(repo, assembly)
        target = Path(dest) if dest else default_bundle_dir(repo, record["ncbi_assembly_accession"])
        if check_only:
            problems = check_bundle(target)
            for p in problems:
                click.echo(click.style(f"problem: {p}", fg="red"))
            if problems:
                sys.exit(1)
            click.echo(f"ok: {target} matches its provenance")
            return
        if plan_only:
            plan = plan_bundle(repo, assembly, rnaseq=rnaseq)
            click.echo(f"{record['assembly_id']} ({record['ncbi_assembly_accession']}) -> {target}")
            for f in plan["files"]:
                click.echo(f"  {f['local']:12} {f['ncbi_md5']}  {f['url']}")
            return
        prov = fetch_bundle(repo, assembly, dest=target, rnaseq=rnaseq, log=click.echo)
    except ReferenceError as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException) as exc:
        raise click.ClickException(f"could not read from NCBI (retried): {exc}") from None

    click.echo(f"\n{prov['assembly_id']}: {prov['sequences']} sequences, {prov['genome_length'] / 1e6:.1f} Mb")
    for name, n in prov["feature_counts"].items():
        click.echo(f"  {name:11} {n:>9,}")
    if not prov["annotation_release_matches_registry"]:
        click.echo(click.style(
            f"\nThe GTF says {prov['gtf_header'].get('annotation-source')!r}, not the registered "
            f"{prov['registered_annotation_release']!r}. Update genome_assemblies.yaml before using this bundle.",
            fg="red"))
        sys.exit(1)
    click.echo(f"\nWrote {target}/reference_provenance.json")


@main.command("build-gene-info")
@click.option("--assembly", default=None, help="Default: the default assembly in genome_assemblies.yaml.")
@click.option("--gtf", default=None, type=click.Path(exists=True, dir_okay=False),
              help="Default: genomic.gtf in the assembly's reference bundle.")
@click.option("--no-composition", is_flag=True,
              help="Skip the promoter CpG count, GC and CpG o/e columns (they need genomic.fna and features/promoters.bed).")
def build_gene_info_cmd(assembly, gtf, no_composition):
    """Write data/reference/gene_info/<ACCESSION>.tsv.gz (GeneID, symbol, description, and promoter
    composition when the bundle's FASTA is present) and <ACCESSION>.tx2gene.tsv.gz from the GTF;
    commit both."""
    from whale.reference import (
        ReferenceError,
        add_composition,
        build_gene_info,
        build_tx2gene,
        default_bundle_dir,
        gene_info_path,
        promoter_composition,
        resolve_assembly,
        tx2gene_path,
        write_gene_info,
        write_tx2gene,
    )

    repo = _repo()
    try:
        acc = resolve_assembly(repo, assembly)["ncbi_assembly_accession"]
    except ReferenceError as exc:
        raise click.ClickException(str(exc)) from None
    src = Path(gtf) if gtf else default_bundle_dir(repo, acc) / "genomic.gtf"
    if not src.exists():
        raise click.ClickException(f"{src} not found; run `whale fetch-reference` or pass --gtf.")
    rows = build_gene_info(src)
    bundle = src.parent
    fasta, promoters = bundle / "genomic.fna", bundle / "features" / "promoters.bed"
    note = ""
    if not no_composition:
        if fasta.exists() and promoters.exists():
            comp = promoter_composition(fasta, promoters)
            rows = add_composition(rows, comp)
            note = f"; promoter composition for {len(comp):,}"
        else:
            click.echo(f"No {fasta.name} or features/promoters.bed beside {src}: promoter composition left out "
                       "(the regulation analysis needs it).", err=True)
    out = gene_info_path(repo, acc)
    write_gene_info(rows, out)
    click.echo(f"Wrote {out}: {len(rows):,} genes{note}")
    pairs = build_tx2gene(src)
    t2g = tx2gene_path(repo, acc)
    write_tx2gene(pairs, t2g)
    click.echo(f"Wrote {t2g}: {len(pairs):,} transcripts")


@main.command("fetch-fastq")
@click.option("--study", "study_id", default=None, help="Default: the study of the current study branch.")
@click.option("--manifest", default=None, type=click.Path(exists=True, dir_okay=False),
              help="Default: data/studies/<study>/fastq_manifest.tsv.")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Default: $WHALE_RAW/<study>, else data/raw/<study>.")
@click.option("--run", "runs", multiple=True, help="Only this run accession (repeatable).")
@click.option("--jobs", default=2, show_default=True, help="Files downloaded at once.")
@click.option("--dry-run", is_flag=True, help="Report what is staged and what is left; download nothing.")
@click.option("--ignore-space", is_flag=True, help="Start even if free space looks too small.")
@click.option("--mark-staged", is_flag=True,
              help="When every file is verified, set the study's stage to fastq_staged (commits and pushes).")
@click.option("--launch", is_flag=True,
              help="Implies --mark-staged; then start the study's `nextflow run` for its claimed profile "
                   "in the foreground (desktop and raven only).")
@click.option("--source", type=click.Choice(["auto", "mirror", "ena"]), default="auto", show_default=True,
              help="auto: the gannet mirror where it has a file, ENA otherwise; mirror: refuse unless every "
                   "file is mirrored; ena: ENA only.")
@click.option("--accession", default=None,
              help="BioProject whose mirror to use (default: the study branch's, else ena_provenance.json's).")
@click.option("--mirror-url", default=None,
              help="Mirror folder URL (default: data_host.yaml url_base + /raw/<ACCESSION>).")
def fetch_fastq_cmd(study_id, manifest, dest, runs, jobs, dry_run, ignore_space, mark_staged, launch,
                    source, accession, mirror_url):
    """Download a study's FASTQ from its manifest, resuming and MD5-verifying every file.

    Files already on the gannet mirror are copied from there (checked against the
    mirror ledger's MD5); the rest, and any mirror copy that fails, come from ENA.
    """
    import json
    import os
    import shutil

    from whale.claims import ClaimError as _CE
    from whale.claims import current_branch, nextflow_command
    from whale.fastq import (
        FastqError,
        apply_mirror,
        fetch_all,
        load_ledger,
        plan,
        read_manifest,
        record_staged,
    )
    from whale.mirror import LEDGER_NAME, load_data_host

    repo = _repo()
    try:
        parsed = parse_branch(current_branch(repo))
    except _CE:
        parsed = None
    if study_id is None:
        if parsed is None:
            raise click.UsageError("not on a study branch; pass --study.")
        study_id = parsed[1]
    study_dir = repo / "data" / "studies" / study_id
    manifest_path = Path(manifest) if manifest else study_dir / "fastq_manifest.tsv"
    if not manifest_path.exists():
        raise click.ClickException(f"{manifest_path} is missing; run whale fetch-samplesheet first.")
    raw = os.environ.get("WHALE_RAW")
    target = Path(dest) if dest else (Path(raw) if raw else repo / "data" / "raw") / study_id

    # Check everything --launch needs before a download that can take hours.
    if launch:
        mark_staged = True
        if runs:
            raise click.UsageError("--launch needs every file staged; drop --run.")
        if parsed is None or parsed[1] != study_id:
            raise click.UsageError("--launch runs from the study's own worktree; cd there first.")
        if target.name != study_id:
            raise click.UsageError(f"--launch needs the FASTQ in a folder named {study_id}; "
                                   "the pipeline reads $WHALE_RAW/<STUDY_ID>.")
        from whale.paths import status_path
        sp = status_path(repo, study_id, parsed[2])
        if not sp.exists():
            raise click.ClickException(f"{sp.relative_to(repo)} is missing on this branch.")
        profile = yaml.safe_load(sp.read_text()).get("profile")
        if profile == "klone":
            raise click.UsageError("klone runs need an sbatch head job (docs/compute_profiles.md); "
                                   "stage with --mark-staged and submit the run from there.")
        from whale.claims import config_chemistry_problem
        problem = config_chemistry_problem(repo, study_id, parsed[2], require=True)
        if problem:
            raise click.ClickException(problem)
        if not shutil.which("nextflow"):
            raise click.ClickException("nextflow is not on PATH.")

    try:
        files = read_manifest(manifest_path, list(runs) or None)
    except FastqError as exc:
        raise click.ClickException(str(exc)) from None

    if source != "ena":
        if accession is None and parsed is not None and parsed[1] == study_id:
            accession = parsed[0]
        prov = manifest_path.parent / "ena_provenance.json"
        if accession is None and prov.exists():
            accession = json.loads(prov.read_text()).get("bioproject")
        if mirror_url is None and accession:
            try:
                base = load_data_host(repo).get("url_base")
            except FileNotFoundError:
                base = None
            mirror_url = f"{base.rstrip('/')}/raw/{accession}" if base else None
        if mirror_url is None:
            if source == "mirror":
                raise click.ClickException("no mirror to use: pass --accession or --mirror-url.")
            click.echo("No mirror location known (no accession); using ENA.")
        else:
            try:
                ledger = load_ledger(f"{mirror_url}/{LEDGER_NAME}")
            except (OSError, ValueError) as exc:
                if source == "mirror":
                    raise click.ClickException(f"could not read the mirror ledger: {exc}") from None
                click.echo(click.style(f"Could not read the mirror ledger ({exc}); using ENA.", fg="yellow"))
                ledger = None
            files, counts = apply_mirror(files, ledger, mirror_url)
            click.echo(f"Mirror {mirror_url}: {counts['mirror']} file(s) from the mirror, "
                       f"{counts['not_mirrored']} not mirrored, {counts['stale']} stale (ENA has changed them)")
            if source == "mirror" and counts["mirror"] < len(files):
                raise click.ClickException(f"{len(files) - counts['mirror']} file(s) are not usable from the "
                                           "mirror; use --source auto to take them from ENA.")

    p = plan(files, target)
    gb = 1e9
    click.echo(f"{study_id}: {p['files']} files, {p['total_bytes'] / gb:.1f} GB -> {target}")
    click.echo(f"  verified already : {p['staged']}")
    click.echo(f"  to download      : {len(p['todo'])} ({p['remaining_bytes'] / gb:.1f} GB left)")
    click.echo(f"  free space       : {p['free_bytes'] / gb:.1f} GB")
    short = p["remaining_bytes"] * 1.02 > p["free_bytes"]
    if short:
        click.echo(click.style("  Not enough free space for what is left.", fg="red"))
    if dry_run:
        if launch:
            click.echo(f"Would then launch: {' '.join(nextflow_command(study_id, profile, parsed[2], repo=repo))}")
        return
    if short and not ignore_space:
        raise click.ClickException("not enough free space; free some or pass --ignore-space.")

    try:
        result = fetch_all(files, target, jobs=jobs, log=click.echo)
    except FastqError as exc:
        raise click.ClickException(str(exc)) from None
    # Beside the manifest, so a --manifest outside the repo never writes into it.
    record = manifest_path.parent / "fastq_staged.tsv"
    record_staged(files, target, record)
    click.echo(f"\n{result['downloaded']} downloaded, {result['skipped']} already verified, "
               f"{len(result['failed'])} failed. Recorded in {record}.")
    if result["failed"]:
        click.echo(click.style("Re-run the same command to resume the failed files.", fg="yellow"))
        sys.exit(1)
    if mark_staged:
        try:
            total = sum(f.bytes for f in files)
            # Commit the verification record with the stage change.
            if record.resolve().is_relative_to(repo.resolve()):
                add = subprocess.run(["git", "add", str(record.resolve().relative_to(repo.resolve()))],
                                     cwd=repo, capture_output=True, text=True)
                if add.returncode != 0:
                    raise ClaimError(f"git add {record.name} failed: {add.stderr.strip()}")
            new = set_status("fastq_staged", repo=repo, note=f"{len(files)} files, {total / gb:.1f} GB, MD5 verified")
        except ClaimError as exc:
            raise click.ClickException(f"downloads verified, but the stage was not set: {exc}") from None
        click.echo(f"Stage: {new['stage']} on {new['machine']}")
    if launch:
        cmd = nextflow_command(study_id, new["profile"], parsed[2], repo=repo)
        # The pipeline finds the FASTQ under $WHALE_RAW, so point it at where they went.
        env = {**os.environ, "WHALE_RAW": str(target.resolve().parent)}
        click.echo(f"Launching: {' '.join(cmd)}")
        sys.exit(subprocess.run(cmd, cwd=repo, env=env).returncode)


@main.command("mirror-fastq")
@click.option("--accession", "accessions", multiple=True,
              help="BioProject to mirror (repeatable; default: every backlog entry, in backlog order).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Mirror into this local directory instead of the data host's upload_target.")
@click.option("--staging", default=None, type=click.Path(file_okay=False),
              help="Where files are downloaded and checked before upload "
                   "(default: $WHALE_MIRROR_STAGING, else $WHALE_RAW/.mirror-staging).")
@click.option("--source", type=click.Choice(["ncbi", "ena"]), default="ncbi", show_default=True,
              help="ncbi: .sra from NCBI's S3 bucket converted with fasterq-dump, ENA as fallback per run; "
                   "ena: ENA's FASTQ only.")
@click.option("--jobs", default=4, show_default=True, help="Runs fetched at once.")
@click.option("--threads", default=4, show_default=True, help="fasterq-dump / pigz threads per run (ncbi).")
@click.option("--tmp", default=None, type=click.Path(file_okay=False),
              help="fasterq-dump scratch, ideally fast local disk (default: <staging>/tmp).")
@click.option("--limit-rate", "rate_mb", default=None, type=float, help="Total download rate cap, MB/s.")
@click.option("--max-gb", default=None, type=float,
              help="Stop starting new files once this much has been queued in this run.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="For unregistered projects: mirror runs with this ENA library_strategy (repeatable; "
                   "default the methylation strategies). Registered studies use their fastq_manifest.tsv.")
@click.option("--no-verify-remote", is_flag=True, help="Skip re-computing each MD5 on the data host.")
@click.option("--plan", "plan_only", is_flag=True, help="Show what is mirrored and what is left; download nothing.")
def mirror_fastq_cmd(accessions, dest, staging, source, jobs, threads, tmp, rate_mb, max_gb,
                     library_strategies, no_verify_remote, plan_only):
    """Prefetch backlog FASTQ to the data host (gannet), verified and resumable.

    By default each run is taken from NCBI as .sra (MD5-checked), converted with
    fasterq-dump and checked against ENA's read and base counts; ENA's FASTQ
    (MD5-checked) is the fallback. Safe to rerun, e.g. nightly from cron on
    raven: files already mirrored are skipped, partial downloads resume, and a
    second copy started while one is running exits at once.
    """
    from whale.mirror import (
        LocalStore,
        MirrorError,
        SSHStore,
        backlog_accessions,
        default_staging,
        load_data_host,
        mirror,
        plan_mirror,
    )

    repo = _repo()
    accs = list(accessions) or backlog_accessions(repo)
    try:
        store = LocalStore(Path(dest)) if dest else SSHStore(load_data_host(repo)["upload_target"])
        if plan_only:
            plans = plan_mirror(repo, accs, store, library_strategies=list(library_strategies) or None)
        else:
            res = mirror(repo, accs, store, staging=Path(staging) if staging else default_staging(repo),
                         jobs=jobs, rate_mb=rate_mb, max_gb=max_gb, verify_remote=not no_verify_remote,
                         source=source, threads=threads, tmp=Path(tmp) if tmp else None,
                         library_strategies=list(library_strategies) or None, log=click.echo)
            if res["locked"]:
                click.echo("Another mirror-fastq is running with this staging directory; nothing to do.")
                return
            plans = res["plans"]
    except MirrorError as exc:
        raise click.ClickException(str(exc)) from None

    just_done = set() if plan_only else set(res["mirrored"])
    rows = []
    for p in plans:
        todo = [f for f in p["todo"] if f"{p['accession']}/{f['file']}" not in just_done]
        if p.get("error"):
            rows.append({"accession": p["accession"], "files": "", "GB": "", "mirrored": "", "left GB": "",
                         "state": f"error: {p['error'][:60]}"})
            continue
        total = sum(int(f["bytes"] or 0) for f in p["files"]) / 1e9
        left = sum(int(f["bytes"] or 0) for f in todo) / 1e9
        done = len(p["files"]) - len(todo)
        rows.append({"accession": p["accession"], "files": len(p["files"]), "GB": f"{total:.1f}",
                     "mirrored": done, "left GB": f"{left:.1f}",
                     "state": "complete" if p["files"] and not todo else ("no files" if not p["files"] else "")})
    if plan_only:
        click.echo(f"Mirror at {store.label}\n")
    else:
        click.echo(f"\nMirrored {len(res['mirrored'])} file(s), {res['bytes'] / 1e9:.1f} GB this run "
                   f"({res['sources']['ncbi_sra']} converted from NCBI, {res['sources']['ena']} from ENA).\n")
    click.echo(_table(rows, ["accession", "files", "GB", "mirrored", "left GB", "state"]))
    for p in plans:
        for n in p.get("notes", []):
            click.echo(click.style(f"  {p['accession']}: {n}", fg="yellow"))
    if not plan_only and res["failed"]:
        click.echo(click.style(f"\n{len(res['failed'])} failed:", fg="red"))
        for what, why in res["failed"]:
            click.echo(click.style(f"  {what}: {why}", fg="red"))
        sys.exit(1)


@main.command("build-dashboard")
@click.option("--out", default=None, type=click.Path(dir_okay=False), help="Default: site/data.json.")
@click.option("--no-claims", is_flag=True, help="Do not read claims from the remote's study branches.")
@click.option("--no-mirror", is_flag=True, help="Do not read the gannet mirror ledgers.")
@click.option("--remote", default="origin", show_default=True)
def build_dashboard_cmd(out, no_claims, no_mirror, remote):
    """Write site/data.json for the GitHub Pages dashboard (site/index.html)."""

    from whale.dashboard import build, open_claims, summaries_on_branches, write
    from whale.fastq import load_ledger
    from whale.mirror import LEDGER_NAME, load_data_host

    repo = _repo()
    claims = None
    if not no_claims:
        try:
            claims = open_claims(repo, list_claims(repo, remote=remote), remote)
        except ClaimError as exc:
            click.echo(click.style(f"claims unavailable: {exc}", fg="yellow"), err=True)

    mirrors = None
    if not no_mirror:
        try:
            base = load_data_host(repo).get("url_base")
        except FileNotFoundError:
            base = None
        if base:
            mirrors = {}
            for b in load_backlog(repo):
                url = f"{base.rstrip('/')}/raw/{b['accession']}/{LEDGER_NAME}"
                try:
                    mirrors[b["accession"]] = load_ledger(url)
                except (OSError, ValueError) as exc:
                    click.echo(click.style(f"mirror ledger unreadable for {b['accession']}: {exc}", fg="yellow"), err=True)
                    mirrors[b["accession"]] = None

    repo_url = _repo_url(repo, remote)
    data = build(repo, claims=claims, mirrors=mirrors, repo_url=repo_url,
                 branch_summaries=summaries_on_branches(repo, claims, remote), remote=remote)
    path = write(data, Path(out) if out else repo / "site" / "data.json")
    t = data["totals"]
    click.echo(f"Wrote {path}: {t['backlog']} studies, {t['registered']} registered, {t['in_progress']} in progress, "
               f"{t['done']} done; {t['mirrored_gb']} GB mirrored; {len(data['findings'])} finding(s)")


def _repo_url(repo: Path, remote: str) -> str:
    """The GitHub URL of the repository: from Actions' environment, else the remote."""
    import os
    import re

    if os.environ.get("GITHUB_REPOSITORY"):
        return f"{os.environ.get('GITHUB_SERVER_URL', 'https://github.com')}/{os.environ['GITHUB_REPOSITORY']}"
    origin = subprocess.run(["git", "remote", "get-url", remote], cwd=repo, capture_output=True, text=True).stdout.strip()
    m = re.search(r"github\.com[:/](.+?)(\.git)?$", origin)
    return f"https://github.com/{m.group(1)}" if m else "https://github.com/RobertsLab/project-white-whale"


@main.command("build-atlas")
@click.option("--out", default=None, type=click.Path(file_okay=False), help="Default: site/atlas/data.")
@click.option("--remote", default="origin", show_default=True)
def build_atlas_cmd(out, remote):
    """Pool the merged studies' gene tables and write the atlas pages' data (site/atlas/)."""
    from whale.atlas import AtlasError, build, summary_text, write

    repo = _repo()
    try:
        data, pooled = build(repo, repo_url=_repo_url(repo, remote))
    except AtlasError as exc:
        raise click.ClickException(str(exc)) from exc
    path = write(data, pooled, Path(out) if out else repo / "site" / "atlas" / "data")
    click.echo(f"Wrote {path}: {summary_text(data)}")


@main.command("build-regulation")
@click.option("--out", default=None, type=click.Path(file_okay=False), help="Default: site/atlas/data.")
@click.option("--remote", default="origin", show_default=True)
@click.option("--cache", default=None, type=click.Path(file_okay=False),
              help="Where fetched transcript matrices are kept. Default: ~/.cache/whale/regulation.")
@click.option("--offline", is_flag=True, help="Fetch nothing; the isoform measure is then left out.")
def build_regulation_cmd(out, remote, cache, offline):
    """Relate gene methylation to expression in the merged studies with paired RNA-seq (PLAN.md §7.2,
    analysis 1, and the transcriptional-opportunity tests) and write the page's data
    (site/atlas/regulation.html)."""
    from whale.regulation import RegulationError, build, summary_text, write

    repo = _repo()
    cache_dir = None if offline else (Path(cache) if cache else Path.home() / ".cache" / "whale" / "regulation")
    try:
        data, tables = build(repo, repo_url=_repo_url(repo, remote), cache_dir=cache_dir)
    except RegulationError as exc:
        raise click.ClickException(str(exc)) from exc
    path = write(data, tables, Path(out) if out else repo / "site" / "atlas" / "data")
    click.echo(f"Wrote {path}: {summary_text(data)}")


@main.command("differential")
@click.option("--study", "study_ids", multiple=True,
              help="Study ID (repeatable). Default: the study of the current study branch.")
@click.option("--all", "all_studies", is_flag=True, help="Every study with gene tables on this checkout.")
@click.option("--engine", type=click.Choice(["docker", "apptainer", "local"]), default="docker", show_default=True,
              help="How to run dss.R: the pinned DSS container through Docker or Apptainer, or Rscript on PATH.")
@click.option("--plan", "plan_only", is_flag=True, help="Show the models and jobs; fit nothing.")
def differential_cmd(study_ids, all_studies, engine, plan_only):
    """Re-derive differential methylation per gene with one shared DSS model (PLAN.md §6.3).

    Writes data/studies/<ID>/differential/: the plan, one table per job and region,
    tests.tsv, significant.tsv and summary.yaml."""
    from whale.differential import (
        DifferentialError,
        out_dir,
        plan,
        run,
        write_inputs,
        write_summary,
    )

    repo = _repo()
    if all_studies:
        study_ids = sorted(p.parent.name for p in (repo / "data" / "studies").glob("*/genes"))
    elif not study_ids:
        branch = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=repo,
                                capture_output=True, text=True).stdout.strip()
        parsed = parse_branch(branch)
        if not parsed:
            raise click.ClickException("not on a study branch: pass --study or --all")
        study_ids = [parsed[1]]
    failed = []
    for sid in study_ids:
        try:
            p = plan(repo, sid)
        except DifferentialError as exc:
            click.echo(click.style(f"{sid}: {exc}", fg="yellow"))
            failed.append(sid)
            continue
        click.echo(click.style(sid, bold=True) + f": {len(p['units'])} units, {len(p['jobs'])} jobs")
        for j in p["jobs"]:
            where = f" [{j['stratum']}]" if j["stratum"] else ""
            click.echo(f"  {j['job_id']}: {j['formula']}{where}, {len(j['units'])} units; tests {', '.join(j['tests'])}")
        for reason in p["skipped"]:
            click.echo(f"  skipped: {reason}")
        if plan_only or not p["jobs"]:
            continue
        dest = out_dir(repo, sid)
        write_inputs(p, dest)
        try:
            run(repo, sid, engine)
        except DifferentialError as exc:
            click.echo(click.style(str(exc), fg="red"))
            failed.append(sid)
            continue
        s = write_summary(p, dest)
        for j in s["jobs"]:
            for region, r in ((j.get("all_units") or {}).get("regions") or {}).items():
                hits = ", ".join(f"{c} {t['fdr_lt_0.05']}" for c, t in r["tests"].items())
                click.echo(f"  {j['job_id']} {region}: {r['genes_tested']} genes; FDR < 0.05: {hits}")
            if j.get("note"):
                click.echo(f"  {j['job_id']}: {j['note']}")
        click.echo(f"  wrote {dest.relative_to(repo)}/")
    if failed:
        raise click.ClickException("failed: " + ", ".join(failed))


@main.command("rnaseq-differential")
@click.option("--study", "study_ids", multiple=True, required=True, help="Study ID (repeatable).")
@click.option("--engine", type=click.Choice(["docker", "apptainer", "local"]), default="docker", show_default=True,
              help="How to run deseq2.R: the pinned DESeq2 container through Docker or Apptainer, or Rscript on PATH.")
@click.option("--plan", "plan_only", is_flag=True, help="Show the design and contrasts; fit nothing.")
def rnaseq_differential_cmd(study_ids, engine, plan_only):
    """Differential expression between the paired RNA-seq groups of a study, with DESeq2 (PLAN.md §7.2,
    items 4-5). Every group in paired_rnaseq.match is tested against the first group of its
    comparison set (`set`; all groups form one set when none is given), one DESeq2 model per set.

    Writes data/studies/<ID>/rnaseq/differential/: design.tsv, contrasts.tsv, one table per contrast,
    run_info.tsv and summary.yaml."""
    from whale.rnaseq_differential import (
        RnaseqDifferentialError,
        out_dir,
        plan,
        run,
        write_inputs,
        write_summary,
    )

    repo = _repo()
    failed = []
    for sid in study_ids:
        try:
            p = plan(repo, sid)
        except RnaseqDifferentialError as exc:
            click.echo(click.style(f"{sid}: {exc}", fg="yellow"))
            failed.append(sid)
            continue
        click.echo(click.style(sid, bold=True)
                   + f": {p['libraries']} libraries in {len(p['design'])} samples, {p['formula']}")
        for c in p["contrasts"]:
            meth = f" (methylation: {c['methylation_coef']})" if c["methylation_coef"] else " (no methylation coefficient)"
            form = f" [{c['formula']}]" if p["formula"] == "per set" else ""
            click.echo(f"  {c['contrast_id']}: {c['label']} vs {c['reference_label']}{meth}{form}")
        if plan_only:
            continue
        dest = out_dir(repo, sid)
        write_inputs(p, dest)
        try:
            run(repo, sid, engine)
        except RnaseqDifferentialError as exc:
            click.echo(click.style(str(exc), fg="red"))
            failed.append(sid)
            continue
        s = write_summary(p, dest)
        for c in s["contrasts"]:
            click.echo(f"  {c['contrast_id']}: {c['genes_tested']} genes tested; FDR < 0.05: {c['fdr_lt_0.05']} "
                       f"({c['up']} up, {c['down']} down)")
        click.echo(f"  wrote {dest.relative_to(repo)}/")
    if failed:
        raise click.ClickException("failed: " + ", ".join(failed))


# --- claims ------------------------------------------------------------------

@main.command("start-study")
@click.option("--accession", required=True, help="BioProject accession, e.g. PRJNA682817.")
@click.option("--study-id", required=True, help="e.g. ROBERTS2022_PH_PLOIDY_WGBS (see registry/backlog.tsv).")
@click.option("--profile", required=True, help="Where it will run: desktop, raven or klone.")
@click.option("--part", default=None, help="Claim one part of a registered study, e.g. gill or 1of4.")
@click.option("--dir", "worktree_dir", default=None, type=click.Path(),
              help="Where to create the worktree (default: ../white-whale-<STUDY_ID>[-<PART>]).")
@click.option("--machine", default=None, help="Machine name recorded in the claim (default: host name).")
@click.option("--registered-by", default=None, help="Default: git user.name.")
@click.option("--base", default="main", show_default=True)
@click.option("--remote", default="origin", show_default=True)
@click.option("--no-push", is_flag=True, help="Create the branch and stubs locally only; nothing is claimed.")
@click.option("--no-pr", is_flag=True, help="Push the claim but do not open a draft PR.")
def start_study_cmd(accession, study_id, profile, part, worktree_dir, machine, registered_by,
                    base, remote, no_push, no_pr):
    """Check a study out to this machine: its own branch and worktree, claimed by pushing."""
    repo = _repo()
    try:
        res = start_study(accession, study_id, repo=repo, profile=profile, part=part,
                          worktree_dir=worktree_dir, registered_by=registered_by, machine=machine,
                          base=base, remote=remote, push=not no_push, open_pr=not no_pr)
    except ClaimError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"Branch   : {res['branch']}")
    click.echo(f"Worktree : {res['worktree']}")
    for f in res["files"]:
        click.echo(f"  wrote  {f}")
    for link in res["linked"]:
        click.echo(f"  linked {link}")
    if res["pushed"]:
        click.echo(click.style("Claimed: branch pushed.", fg="green"))
        if res["pr_url"]:
            click.echo(f"Draft PR : {res['pr_url']}")
    else:
        click.echo(click.style("NOT claimed: --no-push given; other machines cannot see this study.",
                               fg="yellow"))
    if res["rivals"]:
        raise click.ClickException(
            "another machine claimed the same study at the same moment: " + ", ".join(res["rivals"])
            + ". Download nothing yet: agree which claim to keep and run "
            "`whale release-study --branch <the other>`.")
    click.echo(f"\nNext: cd {res['worktree']} and follow docs/adding_a_study.md.")


@main.command("set-status")
@click.option("--stage", required=True, help="A pipeline_stage.yaml term, e.g. fastq_staged.")
@click.option("--note", default=None)
@click.option("--run-name", "nextflow_run", default=None, help="Nextflow run name to record.")
@click.option("--profile", default=None, help="Record a move to another profile.")
@click.option("--machine", default=None, help="Default: host name.")
@click.option("--force", is_flag=True, help="Allow moving back a stage or reopening an excluded study.")
@click.option("--no-commit", is_flag=True)
@click.option("--no-push", is_flag=True)
@click.option("--remote", default="origin", show_default=True)
def set_status_cmd(stage, note, nextflow_run, profile, machine, force, no_commit, no_push, remote):
    """Record the stage the study on this branch has reached (commits and pushes by default)."""
    repo = _repo()
    try:
        new = set_status(stage, repo=repo, note=note, nextflow_run=nextflow_run, profile=profile,
                         machine=machine, force=force, commit=not no_commit,
                         push=not (no_push or no_commit), remote=remote)
    except ClaimError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"{new['study_id']}{' part ' + new['part'] if new.get('part') else ''}: "
               f"{new['stage']} on {new['machine']} [{new['profile']}]")


@main.command("record-run")
@click.option("--results", required=True, type=click.Path(exists=True, file_okay=False),
              help="The run's output folder: <WHALE_METHYLOMES>/<STUDY_ID>[/parts/<PART>].")
@click.option("--run-name", default=None, help="Nextflow run name (default: from run_manifest.json).")
@click.option("--no-upload", is_flag=True, help="Do not copy the methylomes to the data host.")
@click.option("--upload-target", default=None,
              help="user@host:/path or a local folder (default: data/data_host.yaml upload_target).")
@click.option("--no-commit", is_flag=True)
@click.option("--no-push", is_flag=True)
@click.option("--remote", default="origin", show_default=True)
def record_run_cmd(results, run_name, no_upload, upload_target, no_commit, no_push, remote):
    """Record a finished run on this study branch: summaries, methylomes, stage. The workflow runs this itself."""
    from whale.results import RecordError, record_run

    repo = _repo()
    try:
        res = record_run(repo, results, run_name=run_name, upload=not no_upload, upload_target=upload_target,
                         commit=not no_commit, push=not (no_push or no_commit), remote=remote)
    except (ClaimError, RecordError) as exc:
        raise click.ClickException(str(exc)) from None
    label = res["study_id"] + (f" part {res['part']}" if res["part"] else "")
    click.echo(f"{label}: {res['passed']} of {res['libraries']} libraries pass the QC gate")
    click.echo(f"{label}: stage {res['stage']}" + (f" (recorded {', '.join(res['added'])})" if res["added"] else ""))
    if res["upload_error"]:
        click.echo(click.style(f"methylomes not on the data host: {res['upload_error']}", fg="yellow"), err=True)
        click.echo("The study stays below summarized; run `whale record-run` again once the host is reachable.",
                   err=True)
    if res["pushed"]:
        click.echo(f"Pushed {res['branch']}" + ("; PR marked ready for review" if res["pr_ready"] else ""))


@main.command("record-mask")
@click.option("--dir", "mask_dir", required=True, type=click.Path(exists=True, file_okay=False),
              help="The snp_mask run's output folder (cpg_mask.bed.gz, snps.tsv.gz, mask_manifest.json).")
@click.option("--no-upload", is_flag=True, help="Register only; do not copy the files to the data host.")
@click.option("--upload-target", default=None,
              help="user@host:/path or a local folder (default: data/data_host.yaml upload_target).")
def record_mask_cmd(mask_dir, no_upload, upload_target):
    """Upload a C/T SNP mask to the data host and register it in data/reference/snp_masks.yaml."""
    from whale.results import RecordError
    from whale.snp_mask import record_mask

    repo = _repo()
    try:
        res = record_mask(repo, mask_dir, upload=not no_upload, upload_target=upload_target)
    except RecordError as exc:
        raise click.ClickException(str(exc)) from None
    e, c = res["entry"], res["entry"]["counts"]
    click.echo(f"{e['mask_id']}: {c['snps']:,} SNPs from {e['libraries']} libraries of {', '.join(e['studies'])}; "
               f"{c['cpgs_masked']:,} of {c['cpgs']:,} CpGs masked ({100 * c['cpgs_masked_frac']:.2f}%)")
    click.echo(("Uploaded and registered" if res["uploaded"] else "Registered (not uploaded)")
               + f" in {res['registry']}; commit it in a pull request.")


@main.command("claims")
@click.option("--no-fetch", is_flag=True)
@click.option("--remote", default="origin", show_default=True)
def claims_cmd(no_fetch, remote):
    """Every study checked out to a machine, with its stage, read from the pushed branches."""
    repo = _repo()
    try:
        rows = list_claims(repo, remote=remote, fetch=not no_fetch)
    except ClaimError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(_table(rows, ["study_id", "part", "accession", "stage", "profile", "machine",
                             "claimed_by", "claimed_on", "updated"]))


@main.command("release-study")
@click.option("--branch", required=True, help="study/<ACCESSION>/<STUDY_ID>[.part-<PART>]")
@click.option("--reason", required=True, help="Why; posted on the PR when it is closed.")
@click.option("--remote", default="origin", show_default=True)
@click.option("--yes", is_flag=True, help="Do not ask for confirmation.")
def release_study_cmd(branch, reason, remote, yes):
    """Give a claim up so another machine can take it: close the PR, delete the remote branch."""
    repo = _repo()
    if not yes:
        click.confirm(f"Delete {remote}/{branch} and close its PR? Local worktree is kept.", abort=True)
    try:
        release_study(branch, repo=repo, remote=remote, reason=reason)
    except ClaimError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"Released {branch}. The local worktree and branch are untouched; remove them with\n"
               f"  git worktree list   # find it\n  git worktree remove <path> && git branch -D {branch}")


@main.command("check-study-scope")
@click.option("--branch", required=True)
@click.option("--base", default="origin/main", show_default=True)
def check_study_scope_cmd(branch, base):
    """Fail if a study branch changes files its study does not own (run by CI on study PRs)."""
    repo = _repo()
    parsed = parse_branch(branch)
    if parsed is None:
        click.echo(f"{branch} is not a study branch; nothing to check.")
        return
    _, study_id, part = parsed
    changed = subprocess.run(["git", "diff", "--name-only", f"{base}...HEAD"], cwd=repo,
                             capture_output=True, text=True, check=True).stdout.split()
    yaml_rel = f"registry/studies/{study_id}.yaml"
    source = base if part else "HEAD"
    proc = subprocess.run(["git", "show", f"{source}:{yaml_rel}"], cwd=repo, capture_output=True, text=True)
    study = yaml.safe_load(proc.stdout) if proc.returncode == 0 else None
    try:
        registered = registered_on(base, repo)
    except ClaimError:
        registered = {}
    remote = base.split("/", 1)[0] if "/" in base else "origin"
    try:
        claimed = remote_study_branches(remote, repo)
    except ClaimError as exc:
        click.echo(click.style(f"warning: could not list study branches on {remote}, so rival "
                               f"claims were not checked: {exc}", fg="yellow"))
        claimed = None
    errors, warnings = check_scope(branch, changed, study, registered, claimed)
    for w in warnings:
        click.echo(click.style(f"warning: {w}", fg="yellow"))
    for e in errors:
        click.echo(click.style(f"error: {e}", fg="red"))
    if errors:
        sys.exit(1)
    click.echo(f"ok: {len(changed)} changed file(s), all owned by {study_id}{' part ' + part if part else ''}.")


@main.command("profiles")
def profiles_cmd():
    """The compute profiles a study can be claimed on."""
    repo = _repo()
    rows = [{"profile": k, "executor": v["executor"], "label": v["label"], "suited for": v["suited_for"]}
            for k, v in load_vocab(repo, "compute_profile").items()]
    click.echo(_table(rows, ["profile", "executor", "label", "suited for"]))


@main.command("record-enrichment")
@click.option("--results", required=True, type=click.Path(exists=True, file_okay=False),
              help="The enrichment run's output folder: <WHALE_METHYLOMES>/<STUDY_ID>[/parts/<PART>].")
@click.option("--run-name", default=None, help="Nextflow run name (default: from run_manifest.json).")
@click.option("--no-upload", is_flag=True, help="Do not copy the per-sample tables to the data host.")
@click.option("--upload-target", default=None,
              help="user@host:/path or a local folder (default: data/data_host.yaml upload_target).")
@click.option("--no-commit", is_flag=True)
@click.option("--no-push", is_flag=True)
@click.option("--remote", default="origin", show_default=True)
def record_enrichment_cmd(results, run_name, no_upload, upload_target, no_commit, no_push, remote):
    """Record a finished MeDIP/MBD run (workflows/enrichment) on this study branch. The workflow runs this itself."""
    from whale.enrichment import record_enrichment_run
    from whale.results import RecordError

    repo = _repo()
    try:
        res = record_enrichment_run(repo, results, run_name=run_name, upload=not no_upload,
                                    upload_target=upload_target, commit=not no_commit,
                                    push=not (no_push or no_commit), remote=remote)
    except (ClaimError, RecordError) as exc:
        raise click.ClickException(str(exc)) from None
    label = res["study_id"] + (f" part {res['part']}" if res["part"] else "")
    click.echo(f"{label} (enrichment tier): {res['passed']} of {res['libraries']} libraries pass the QC gate")
    click.echo(f"{label}: stage {res['stage']}" + (f" (recorded {', '.join(res['added'])})" if res["added"] else ""))
    if res["upload_error"]:
        click.echo(click.style(f"tables not on the data host: {res['upload_error']}", fg="yellow"), err=True)
        click.echo("The study stays below summarized; run `whale record-enrichment` again once the host is reachable.",
                   err=True)
    if res["pushed"]:
        click.echo(f"Pushed {res['branch']}" + ("; PR marked ready for review" if res["pr_ready"] else ""))


@main.command("replicate")
@click.argument("study_ids", nargs=-1)
def replicate_cmd(study_ids):
    """Test each study's published claims against its re-derived results (data/studies/<ID>/claims.yaml).

    Writes replication.md and replication.json beside the claims; default: every study with claims."""
    from whale.replication import ReplicationError, studies_with_claims, write

    repo = _repo()
    ids = list(study_ids) or studies_with_claims(repo)
    if not ids:
        click.echo("No study has a claims.yaml yet.")
    failed = False
    for sid in ids:
        try:
            rep = write(repo, sid)
        except ReplicationError as exc:
            click.echo(click.style(f"FAIL  {sid}: {exc}", fg="red"))
            failed = True
            continue
        counts = ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in rep["counts"].items() if v)
        click.echo(f"ok    {sid}: {len(rep['claims'])} claims ({counts})")
    sys.exit(1 if failed else 0)


@main.command("mcp")
@click.option("--repo", "repo_path", default=None, type=click.Path(file_okay=False, exists=True),
              help="Repository to serve. Default: the checkout around the current directory, or $WHALE_REPO.")
def mcp_cmd(repo_path):
    """Serve the summarized results to MCP clients over stdio (read-only; docs/mcp.md)."""
    from whale.query.server import run

    run(Path(repo_path).resolve() if repo_path else _repo())


# --- autopilot (docs/autopilot.md) --------------------------------------------

@main.group("autopilot")
def autopilot_group():
    """The scheduled controller that moves each study one step per tick (step A: dry run only)."""


@autopilot_group.command("tick")
@click.option("--dry-run", is_flag=True, help="Required in step A: report what would happen, change nothing.")
@click.option("--no-fetch", is_flag=True, help="Use main and the study branches as last fetched.")
@click.option("--remote", default="origin", show_default=True)
@click.option("--digest", "digest_path", default=None, type=click.Path(dir_okay=False),
              help="Also write the Markdown digest to this file.")
@click.option("--markdown", "as_markdown", is_flag=True, help="Print the Markdown digest instead of one line per study.")
@click.option("--machine", "here", default=None, help="Act as this machine (default: host name).")
def autopilot_tick_cmd(dry_run, no_fetch, remote, digest_path, as_markdown, here):
    """Decide the next transition of every study and print it, with a digest."""
    from whale.autopilot.digest import lines, markdown
    from whale.autopilot.tick import AutopilotError, tick

    repo = _repo()
    try:
        res = tick(repo, dry_run=dry_run, remote=remote, do_fetch=not no_fetch, here=here)
    except AutopilotError as exc:
        raise click.UsageError(str(exc)) from None
    md = markdown(res)
    if digest_path:
        Path(digest_path).write_text(md + "\n")
    if res.paused is not None:
        click.echo(f"Paused (AUTOPILOT_PAUSED): {res.paused}")
        return
    for w in res.warnings:
        click.echo(click.style(f"warning: {w}", fg="yellow"), err=True)
    if as_markdown:
        click.echo(md)
        return
    for line in lines(res):
        click.echo(line)
    click.echo("")
    click.echo(md)


# --- RNA-seq (Goal 2): workflows/rnaseq, docs/rnaseq.md ---------------------

@main.command("fetch-rnaseq-samplesheet")
@click.option("--study", "study_id", required=True, help="The methylation study whose paired RNA-seq this is.")
@click.option("--bioproject", default=None, help="Default: the study YAML's paired_rnaseq.bioproject.")
@click.option("--show-attributes", is_flag=True,
              help="Only list the RNA-seq runs' deposited sample attributes, to choose --condition-attribute.")
@click.option("--condition-attribute", "condition_attributes", multiple=True,
              help="Sample attribute defining an experimental group (repeatable), as for fetch-samplesheet.")
@click.option("--attribute", "extra_attributes", multiple=True, help="Additional sample attribute to carry (repeatable).")
@click.option("--label-field", default=None, help="Run-report field holding per-library design labels.")
@click.option("--label-pattern", default=None, help="Regex with named groups applied to --label-field.")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="Keep runs with this ENA library_strategy (repeatable). Default: RNA-Seq.")
def fetch_rnaseq_samplesheet_cmd(study_id, bioproject, show_attributes, condition_attributes, extra_attributes,
                                 label_field, label_pattern, library_strategies):
    """Build a study's RNA-seq sample sheet and FASTQ manifest in data/studies/<study>/rnaseq/.

    Reads the RNA-seq BioProject from the study YAML (paired_rnaseq) and ENA's
    metadata; downloads no sequence data. Stage the FASTQ with
    `whale fetch-fastq --manifest data/studies/<study>/rnaseq/fastq_manifest.tsv
    --dest $WHALE_RAW/<study>/rnaseq --accession <RNA-seq BioProject>`.
    """
    from whale.ena import ENAError, sample_attribute_summary
    from whale.results import RecordError
    from whale.rnaseq import (
        RNASEQ_STRATEGIES,
        fetch_rnaseq_samplesheet,
        load_study,
        paired_bioproject,
    )

    repo = _repo()
    strategies = list(library_strategies) or RNASEQ_STRATEGIES
    try:
        if show_attributes:
            project = bioproject or paired_bioproject(load_study(repo, study_id))[0]
            for k, vals in sample_attribute_summary(project, strategies).items():
                shown = ", ".join(v or "''" for v in vals[:8]) + (f", … ({len(vals)} values)" if len(vals) > 8 else "")
                click.echo(f"{k:28} {shown}")
            return
        if not condition_attributes:
            raise click.UsageError("--condition-attribute is required (use --show-attributes to see the choices).")
        report = fetch_rnaseq_samplesheet(
            repo, study_id, condition_attributes=list(condition_attributes), bioproject=bioproject,
            library_strategies=strategies, extra_attributes=list(extra_attributes),
            label_field=label_field, label_pattern=label_pattern)
    except (ENAError, RecordError) as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException) as exc:
        raise click.ClickException(f"could not read from ENA (retried): {exc}") from None
    click.echo(f"{report['bioproject']} -> {study_id} RNA-seq ({report['relationship']}): {report['n_runs']} runs, "
               f"{report['n_libraries']} libraries, {report['total_fastq_bytes'] / 1e9:.1f} GB of FASTQ")
    click.echo(f"  layouts    : {', '.join(report['library_layouts'])}")
    for group, n in report["group_sizes_libraries"].items():
        click.echo(f"    {group:32} {n} / {report['group_sizes_runs'][group]}")
    if report.get("libraries_with_several_runs"):
        click.echo(click.style(f"\n{len(report['libraries_with_several_runs'])} libraries were sequenced in several "
                               "runs; the workflow quantifies each run separately.", fg="yellow"))
    if report["relationship"] != "same_animals":
        click.echo(click.style(f"\npaired_rnaseq.relationship is {report['relationship']!r}: these libraries "
                               "cannot be paired one to one with the methylomes.", fg="yellow"))
    click.echo(f"\nWrote {', '.join(report['outputs'])} and {report['provenance_file']}")


@main.command("record-rnaseq")
@click.option("--results", required=True, type=click.Path(exists=True, file_okay=False),
              help="The run's output folder: <WHALE_METHYLOMES>/<STUDY_ID>/rnaseq.")
@click.option("--run-name", default=None, help="Nextflow run name (default: from run_manifest.json).")
@click.option("--no-upload", is_flag=True, help="Do not copy the per-library files to the data host.")
@click.option("--upload-target", default=None,
              help="user@host:/path or a local folder (default: data/data_host.yaml upload_target).")
@click.option("--no-commit", is_flag=True)
@click.option("--no-push", is_flag=True)
@click.option("--remote", default="origin", show_default=True)
def record_rnaseq_cmd(results, run_name, no_upload, upload_target, no_commit, no_push, remote):
    """Record a finished RNA-seq run: commit gene matrices and QC, upload the rest. The workflow runs this itself."""
    from whale.results import RecordError
    from whale.rnaseq import record_rnaseq

    repo = _repo()
    try:
        res = record_rnaseq(repo, results, run_name=run_name, upload=not no_upload, upload_target=upload_target,
                            commit=not no_commit, push=not (no_push or no_commit), remote=remote)
    except (ClaimError, RecordError) as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"{res['study_id']} RNA-seq: {res['passed']} of {res['libraries']} libraries pass the QC gate; "
               f"{res['files']} files listed in rnaseq_manifest.tsv")
    if res["mixed_strandedness"]:
        click.echo(click.style("Libraries differ in strandedness; see qc_summary.tsv.", fg="yellow"))
    if res["upload_error"]:
        click.echo(click.style(f"not on the data host: {res['upload_error']}; run `whale record-rnaseq` again "
                               "once the host is reachable.", fg="yellow"), err=True)
    if res["pushed"]:
        click.echo(f"Pushed {res['branch']}")


if __name__ == "__main__":
    main()
