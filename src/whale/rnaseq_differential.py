"""Differential expression for a study's paired RNA-seq (PLAN.md §7.2, items 4-5):
`whale rnaseq-differential`.

The contrasts come from the study's declared pairing, so that each one has a methylation
counterpart: `paired_rnaseq.match` lists groups, and every group is tested against the first group
of its comparison set. Groups without a `set` all belong to one set, so the first group is then the
reference for all of them; a study with several strata (families, generations, stages) gives each
stratum its own `set`, and each set is fitted as its own DESeq2 model so that strata with very
different dispersion (larvae and juveniles, say) do not share one dispersion trend. A group's
methylation selector must differ from its reference's in exactly one design factor; the contrast is
then named as DSS names that coefficient (factor id + level, e.g. temperatureH), prefixed with the
set when there are several, which is how co-change finds the matching methylation test in
data/studies/<ID>/differential/. A contrast with no such factor is still fitted, with
`methylation_coef` left empty.

Inputs, all committed:

* registry/studies/<ID>.yaml                  paired_rnaseq.match, replicates_within, factors
* data/studies/<ID>/rnaseq/samplesheet.tsv, qc_summary.tsv
* data/studies/<ID>/rnaseq/gene_counts.tsv.gz, gene_length.tsv.gz

Libraries of one BioSample are one sample (a pool sequenced as two libraries, for example): their
counts are summed and their transcript lengths averaged before the fit, unless the study is flagged
`shared_biosample`. The design of a set is its samples, with the `replicates_within` columns as
covariates where they vary within a group (each needs at least two levels), so `~ isolate + group`
for WANG2020. `run` fits it with workflows/differential/deseq2.R in the pinned DESeq2 container;
`write_summary` turns the result into summary.yaml. Everything lands in
data/studies/<ID>/rnaseq/differential/ and is committed.
"""
from __future__ import annotations

import csv
import gzip
import re
import subprocess
from datetime import date
from pathlib import Path

import yaml

from whale.registry import load_studies
from whale.results import _factor_column

DESEQ2_IMAGE = "quay.io/biocontainers/bioconductor-deseq2:1.50.2--r45ha27e39d_0"
SCRIPT = "workflows/differential/deseq2.R"
FDR = 0.05


class RnaseqDifferentialError(Exception):
    pass


def _tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def out_dir(repo: Path, study_id: str) -> Path:
    return Path(repo) / "data" / "studies" / study_id / "rnaseq" / "differential"


def _select(sheet: list[dict], where: dict, keep: set[str]) -> list[str]:
    return [r["sample_id"] for r in sheet
            if r["sample_id"] in keep and all(str(r.get(k, "")) == str(v) for k, v in where.items())]


def methylation_coef(study: dict, wgbs_sheet: list[dict], ref: dict, other: dict) -> str | None:
    """The DSS coefficient (factor id + level) that separates two methylation selectors, or None
    when they differ in anything other than exactly one registered factor."""
    if set(ref) != set(other):
        return None
    differ = [k for k in ref if str(ref[k]) != str(other[k])]
    if len(differ) != 1:
        return None
    col = differ[0]
    columns = list(wgbs_sheet[0]) if wgbs_sheet else []
    for f in study.get("factors") or []:
        if _factor_column(f, columns, wgbs_sheet) == col and str(other[col]) in {str(v) for v in f.get("levels") or []}:
            return f"{f['factor_id']}{other[col]}"
    return None


def sets(match: list[dict]) -> dict[str, list[int]]:
    """Comparison set -> indexes into paired_rnaseq.match, in order; the first index is the reference."""
    out: dict[str, list[int]] = {}
    for k, m in enumerate(match):
        out.setdefault(str(m.get("set") or ""), []).append(k)
    return out


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def units(sheet: list[dict], libs: list[str], shared_biosample: bool) -> dict[str, list[str]]:
    """Sample (BioSample accession, or the library when there is none or BioSamples are shared) ->
    its libraries, in sheet order."""
    acc = {r["sample_id"]: r.get("sample_accession") or r["sample_id"] for r in sheet}
    out: dict[str, list[str]] = {}
    for lib in libs:
        out.setdefault(lib if shared_biosample else acc.get(lib, lib), []).append(lib)
    return out


def plan(repo: Path, study_id: str) -> dict:
    """{"study_id", "formula", "covariates", "libraries", "design" [{library (the sample), libraries, set,
    group, <covariate>...}], "contrasts" [{contrast_id, set, group, reference_group, label,
    reference_label, methylation_coef, formula, samples, libraries}]}."""
    repo = Path(repo)
    study = load_studies(repo).get(study_id)
    if study is None:
        raise RnaseqDifferentialError(f"registry/studies/{study_id}.yaml is missing")
    pr = study.get("paired_rnaseq") or {}
    match = pr.get("match") or []
    by_set = sets(match)
    for name, ks in by_set.items():
        if len(ks) < 2:
            where = f"set {name!r}" if name else "paired_rnaseq.match"
            raise RnaseqDifferentialError(f"{study_id}: {where} needs at least two groups to contrast")
    d = repo / "data" / "studies" / study_id
    rna = d / "rnaseq"
    for name in ("samplesheet.tsv", "qc_summary.tsv", "gene_counts.tsv.gz", "gene_length.tsv.gz"):
        if not (rna / name).exists():
            raise RnaseqDifferentialError(f"{(rna / name).relative_to(repo)} is missing: record the RNA-seq run first")
    sheet = _tsv(rna / "samplesheet.tsv")
    ok = {r["sample_id"] for r in _tsv(rna / "qc_summary.tsv") if str(r.get("qc_pass", "")).lower() == "true"}
    with gzip.open(rna / "gene_counts.tsv.gz", "rt") as fh:
        in_table = set(fh.readline().rstrip("\n").split("\t")[1:])
    wgbs_sheet = _tsv(d / "samplesheet.tsv") if (d / "samplesheet.tsv").exists() else []
    shared = "shared_biosample" in (study.get("quality_flags") or [])
    row = {r["sample_id"]: r for r in sheet}
    several = len(by_set) > 1

    design, contrasts, covariates, seen = [], [], [], set()
    for name, ks in by_set.items():
        rows, n_libs = [], {}
        for k in ks:
            m = match[k]
            libs = [x for x in _select(sheet, m["rnaseq"], ok & in_table) if x not in seen]
            u = units(sheet, libs, shared)
            if len(u) < 2:
                raise RnaseqDifferentialError(f"{study_id}: group {m.get('label') or k} has {len(u)} passing RNA-seq "
                                              "samples; a contrast needs at least two per group")
            seen.update(libs)
            n_libs[k] = len(libs)
            for unit, ulibs in u.items():
                rows.append({"library": unit, "libraries": ",".join(ulibs), "set": name, "group": f"g{k}"})
        set_cov = []
        for c in pr.get("replicates_within") or []:
            def value(x, c=c):
                vals = {str(row[lib].get(c, "")) for lib in x["libraries"].split(",")}
                return vals.pop() if len(vals) == 1 else "|".join(sorted(vals))
            values = {value(x) for x in rows}
            varies_within = any(len({value(x) for x in rows if x["group"] == g}) >= 2
                                for g in {x["group"] for x in rows})
            if len(values) >= 2 and varies_within:    # a covariate that only restates the group is left out
                set_cov.append(c)
                for x in rows:
                    x[c] = value(x)
        formula = "~ " + " + ".join([*set_cov, "group"])
        covariates += [c for c in set_cov if c not in covariates]
        design += rows
        ref = ks[0]
        for k in ks[1:]:
            m = match[k]
            coef = methylation_coef(study, wgbs_sheet, match[ref]["methylation"], m["methylation"])
            cid = coef or f"group{k}"
            if several and name:
                cid = f"{_slug(name)}.{cid}"
            contrasts.append({"contrast_id": cid, "set": name, "group": f"g{k}", "reference_group": f"g{ref}",
                              "label": m.get("label") or f"group {k}",
                              "reference_label": match[ref].get("label") or f"group {ref}",
                              "methylation_coef": coef or "", "formula": formula,
                              "samples": sum(1 for x in rows if x["group"] == f"g{k}"), "libraries": n_libs[k]})
    ids = [c["contrast_id"] for c in contrasts]
    if len(set(ids)) != len(ids):
        raise RnaseqDifferentialError(f"{study_id}: contrast ids repeat ({', '.join(sorted({i for i in ids if ids.count(i) > 1}))}); "
                                      "give each paired_rnaseq.match set its own name")
    formulas = {c["formula"] for c in contrasts}
    return {"study_id": study_id, "study": study,
            "formula": formulas.pop() if len(formulas) == 1 else "per set",
            "covariates": covariates, "libraries": len(seen), "design": design, "contrasts": contrasts}


def write_inputs(p: dict, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    cols = ["library", "libraries", "set", *p["covariates"], "group"]
    with open(dest / "design.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore",
                           restval="")
        w.writeheader()
        w.writerows(p["design"])
    with open(dest / "contrasts.tsv", "w", newline="") as fh:
        cols = ["contrast_id", "set", "group", "reference_group", "label", "reference_label", "methylation_coef",
                "formula"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(p["contrasts"])


def command(repo: Path, study_id: str, engine: str) -> list[str]:
    rel = f"data/studies/{study_id}/rnaseq/differential"
    args = ["Rscript", SCRIPT, study_id, rel]
    if engine == "docker":
        return ["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{Path(repo).resolve()}:/repo",
                "-w", "/repo", DESEQ2_IMAGE, *args]
    if engine == "apptainer":
        return ["apptainer", "exec", "--bind", f"{Path(repo).resolve()}:/repo", "--pwd", "/repo",
                f"docker://{DESEQ2_IMAGE}", *args]
    if engine == "local":
        return args
    raise RnaseqDifferentialError(f"unknown engine {engine!r}: docker, apptainer or local")


def run(repo: Path, study_id: str, engine: str = "docker") -> None:
    res = subprocess.run(command(repo, study_id, engine), cwd=repo)
    if res.returncode != 0:
        raise RnaseqDifferentialError(f"deseq2.R failed for {study_id} (exit {res.returncode})")


def read_results(path: Path) -> dict[str, dict]:
    """gene_id -> {base_mean, log2fc, lfc_se, stat, p, fdr, log2fc_shrunk} (floats; None if blank)."""
    out = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["gene_id"]] = {k: (float(v) if v not in ("", "NA") else None) for k, v in r.items() if k != "gene_id"}
    return out


def write_summary(p: dict, dest: Path, *, today: str | None = None) -> dict:
    info = {r["key"]: r["value"] for r in _tsv(dest / "run_info.tsv")} if (dest / "run_info.tsv").exists() else {}
    contrasts = []
    for c in p["contrasts"]:
        res = read_results(dest / f"{c['contrast_id']}.tsv.gz")
        sig = [r for r in res.values() if r["fdr"] is not None and r["fdr"] < FDR]
        contrasts.append({
            "contrast_id": c["contrast_id"], **({"set": c["set"]} if c["set"] else {}),
            "label": c["label"], "reference": c["reference_label"],
            "methylation_coef": c["methylation_coef"] or None,
            "genes_fitted": len(res), "genes_tested": sum(1 for r in res.values() if r["fdr"] is not None),
            "fdr_lt_0.05": len(sig), "up": sum(1 for r in sig if r["log2fc"] > 0),
            "down": sum(1 for r in sig if r["log2fc"] < 0),
            "and_abs_log2fc_ge_1": sum(1 for r in sig if abs(r["log2fc"]) >= 1),
            **({"formula": c["formula"]} if p["formula"] == "per set" else {})})
    groups = {}
    for x in p["design"]:
        groups[x["group"]] = groups.get(x["group"], 0) + 1
    out = {
        "study_id": p["study_id"],
        "generated_on": today or date.today().isoformat(),
        "method": {"test": "DESeq2 negative binomial GLM, Wald test per contrast",
                   "deseq2_version": info.get("deseq2_version"), "container": DESEQ2_IMAGE,
                   "counts": "Salmon gene counts rounded, with each sample's average transcript length as offset; "
                             "libraries of one BioSample summed into one sample",
                   "models": "one DESeq2 model per comparison set" if p["formula"] == "per set" else "one DESeq2 model",
                   "filter": f"genes with >= 10 reads in >= {info.get('min_count_libs', 3)} samples of the set",
                   "fdr": "Benjamini-Hochberg with DESeq2's independent filtering; significant at < 0.05",
                   "shrinkage": "lfcShrink(type = 'normal') for log2fc_shrunk"},
        "formula": p["formula"],
        "libraries": p.get("libraries", len(p["design"])),
        "samples": len(p["design"]),
        "groups": groups,
        "contrasts": contrasts,
    }
    (dest / "summary.yaml").write_text(
        "# Written by `whale rnaseq-differential` (src/whale/rnaseq_differential.py, workflows/differential/deseq2.R).\n"
        + yaml.safe_dump(out, sort_keys=False))
    return out
