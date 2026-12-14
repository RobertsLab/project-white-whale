"""Methylation and expression in the same animals (PLAN.md §7.2, Goal 2): `whale build-regulation`.

This module does analysis 1 of §7.2, **level**. It covers every merged study that has RNA-seq
quantified and a declared pairing:

* gene-body methylation against expression, pooled by group and per sample. Expression is
  binned by methylation, and a two-lines test asks whether the relation is bell-shaped (rising,
  then falling) or monotonic;
* promoter methylation against expression, split by the promoter's CpG observed/expected.

Inputs, all committed on main:

* registry/studies/<ID>.yaml       `paired_rnaseq.match`: which methylation libraries go with
                                   which RNA-seq libraries (sample-sheet column = value, per group)
* data/studies/<ID>/study_summary.yaml, samplesheet.tsv, qc_summary.tsv
                                   assembly, SNP mask and the libraries that passed QC
* data/studies/<ID>/genes/{gene_body,promoter}.{meth,calls,cpgs}.tsv.gz
* data/studies/<ID>/rnaseq/{gene_tpm.tsv.gz,samplesheet.tsv,qc_summary.tsv}
* data/reference/gene_info/<ASSEMBLY>.tsv.gz   promoter CpG o/e (`whale build-gene-info`)

The pairing is declared per group, never inferred. Libraries are matched by condition, not
animal to animal, because no deposit here records which RNA-seq library came from which
methylation pool. A group's methylation is its passing libraries' summed calls (a gene counts
only where the median library has at least GENE_MIN_CPGS covered CpGs). Its expression is the
mean of log2(TPM + 1) over its passing RNA-seq libraries.

Shape test (Simonsohn 2018, "Two lines"): the breakpoint is the centre of the methylation bin
with the highest median expression, among bins holding at least MIN_BIN_GENES genes. Separate
OLS lines are fitted to the genes below and above it. "bell" needs a significantly positive
slope below and a significantly negative one above; otherwise the relation is called
increasing, decreasing or flat. With thousands of genes per side, the slopes' z statistics use
the normal distribution.

Outputs (`write`): regulation.json for site/atlas/regulation.html, and one gene table per study
under tables/. Like the atlas, both are built in the Pages workflow and are not committed.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import yaml

from whale.dashboard import GENE_MIN_CPGS, _git, summaries_on_main
from whale.reference import gene_info_path, read_gene_info
from whale.registry import load_studies

CLASSES = ("gene_body", "promoter")
BIN = 10                    # % methylation per bin
MIN_BIN_GENES = 100         # a bin can hold the breakpoint only with this many genes
EXPRESSED = 1.0             # log2(TPM + 1) >= 1, i.e. TPM >= 1
OE_STRATA = ("low", "mid", "high")
ALPHA = 0.05


class RegulationError(RuntimeError):
    pass


# --------------------------------------------------------------------------- reading

def _tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _matrix(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    """(genes, columns, values) of a genes x libraries table; blank cells are NaN."""
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        cols = next(r)[1:]
        genes, vals = [], []
        for row in r:
            genes.append(row[0])
            vals.append([float(x) if x != "" else np.nan for x in row[1:]])
    return genes, cols, np.array(vals, dtype=float).reshape(len(genes), len(cols))


def _passing(qc_path: Path) -> set[str]:
    if not qc_path.exists():
        return set()
    return {r["sample_id"] for r in _tsv(qc_path) if str(r.get("qc_pass", "")).lower() == "true"}


def _select(sheet: list[dict], where: dict, keep: set[str]) -> list[str]:
    """Sample ids whose sheet row has every column = value in `where`, among `keep`."""
    return [r["sample_id"] for r in sheet
            if r["sample_id"] in keep and all(str(r.get(k, "")) == str(v) for k, v in where.items())]


def candidates(repo: Path) -> tuple[list[dict], list[dict]]:
    """(studies to analyse, studies left out with the reason). A study qualifies when it is merged
    with masked gene tables, its RNA-seq is recorded, and its registration declares the pairing."""
    repo = Path(repo)
    regs = load_studies(repo)
    ok, out = [], []
    for entry in summaries_on_main(repo):
        summ = entry["summary"]
        sid = summ.get("study_id")
        if not sid or summ.get("part"):
            continue                                   # parts are analysed with their whole study
        d = repo / "data" / "studies" / sid
        rnaseq = d / "rnaseq" / "rnaseq_summary.yaml"
        if not rnaseq.exists():
            continue                                   # no RNA-seq: not a Goal 2 study yet
        reg = regs.get(sid, {})
        match = (reg.get("paired_rnaseq") or {}).get("match")
        if not summ.get("snp_mask"):
            out.append({"study_id": sid, "reason": "gene tables not SNP-masked"})
        elif not match:
            out.append({"study_id": sid, "reason": "no paired_rnaseq.match in its registration"})
        else:
            rs = yaml.safe_load(rnaseq.read_text()) or {}
            if rs.get("genome_assembly") != summ.get("genome_assembly"):
                out.append({"study_id": sid, "reason": "RNA-seq on another assembly"})
            else:
                ok.append({"study_id": sid, "summary": summ, "registration": reg, "rnaseq": rs})
    return ok, out


# --------------------------------------------------------------------------- statistics

def _rank(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x, kind="mergesort")
    _, start, counts = np.unique(x[order], return_index=True, return_counts=True)
    ranks = np.empty(len(x), dtype=float)
    ranks[order] = np.repeat(start + (counts - 1) / 2.0, counts)
    return ranks


def spearman(a: np.ndarray, b: np.ndarray) -> float | None:
    ok = ~np.isnan(a) & ~np.isnan(b)
    if ok.sum() < 3:
        return None
    ra, rb = _rank(a[ok]), _rank(b[ok])
    if ra.std() == 0 or rb.std() == 0:
        return None
    return float(np.corrcoef(ra, rb)[0, 1])


def _p_two_sided(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def ols(x: np.ndarray, y: np.ndarray) -> dict | None:
    """Slope of y on x (expression per methylation point), its standard error, z and p."""
    n = len(x)
    if n < 3 or np.ptp(x) == 0:
        return None
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    b = float(((x - xm) * (y - ym)).sum() / sxx)
    resid = y - (ym + b * (x - xm))
    se = float(math.sqrt((resid ** 2).sum() / (n - 2) / sxx))
    z = b / se if se > 0 else math.inf
    return {"n": int(n), "slope": b, "se": se, "z": z, "p": _p_two_sided(z) if math.isfinite(z) else 0.0}


def bins(meth: np.ndarray, expr: np.ndarray, width: int = BIN) -> list[dict]:
    """Per methylation bin: genes, median and quartiles of expression, fraction expressed."""
    out = []
    for lo in range(0, 100, width):
        hi = lo + width
        s = (meth >= lo) & ((meth < hi) if hi < 100 else (meth <= hi))
        e = expr[s]
        row = {"lo": lo, "hi": hi, "genes": int(s.sum())}
        if len(e):
            q1, med, q3 = np.percentile(e, [25, 50, 75])
            row.update(median=round(float(med), 3), q1=round(float(q1), 3), q3=round(float(q3), 3),
                       expressed=round(float((e >= EXPRESSED).mean()), 3))
        out.append(row)
    return out


def two_lines(meth: np.ndarray, expr: np.ndarray, binned: list[dict]) -> dict:
    """Bell-shaped or monotonic, by separate lines either side of the peak bin."""
    full = [b for b in binned if b["genes"] >= MIN_BIN_GENES and "median" in b]
    if len(full) < 2:
        return {"shape": "too few genes", "breakpoint": None}
    peak = max(full, key=lambda b: b["median"])
    bp = (peak["lo"] + peak["hi"]) / 2.0
    left, right = ols(meth[meth < bp], expr[meth < bp]), ols(meth[meth >= bp], expr[meth >= bp])

    def sig(fit, sign):
        return fit is not None and fit["p"] < ALPHA and np.sign(fit["slope"]) == sign

    if sig(left, 1) and sig(right, -1):
        shape = "bell"
    elif sig(left, 1) or sig(right, 1):
        shape = "increasing"
    elif sig(left, -1) or sig(right, -1):
        shape = "decreasing"
    else:
        shape = "flat"

    def clean(fit):
        if fit is None:
            return None
        return {"n": fit["n"], "slope": round(fit["slope"], 5), "se": round(fit["se"], 5),
                "z": round(fit["z"], 2) if math.isfinite(fit["z"]) else None, "p": float(f"{fit['p']:.3g}")}

    return {"shape": shape, "breakpoint": bp, "left": clean(left), "right": clean(right)}


def oe_strata(oe: np.ndarray) -> tuple[np.ndarray, list[float]]:
    """Tertile of promoter CpG o/e per gene (0, 1, 2; -1 where unknown), and the two cut points."""
    known = ~np.isnan(oe)
    cuts = [float(np.percentile(oe[known], 100 / 3)), float(np.percentile(oe[known], 200 / 3))] if known.any() else []
    s = np.full(len(oe), -1, dtype=int)
    if cuts:
        s[known] = np.digitize(oe[known], cuts)
    return s, [round(c, 3) for c in cuts]


# --------------------------------------------------------------------------- one study

def _pct(meth, calls, cpgs, cols) -> np.ndarray:
    """% methylated calls over the columns, summed; NaN where the median column has too few CpGs."""
    m, c = meth[:, cols].sum(1), calls[:, cols].sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pct = 100.0 * m / c
    pct[(np.median(cpgs[:, cols], axis=1) < GENE_MIN_CPGS) | (c == 0)] = np.nan
    return pct


def _units(sheet: list[dict], libs: list[str], shared_biosample: bool) -> dict[str, list[str]]:
    """Libraries of one BioSample are one sample, unless the study shares a BioSample across samples."""
    acc = {r["sample_id"]: r.get("sample_accession") or r["sample_id"] for r in sheet}
    out: dict[str, list[str]] = {}
    for lib in libs:
        out.setdefault(lib if shared_biosample else acc.get(lib, lib), []).append(lib)
    return out


def analyse(repo: Path, cand: dict, info: dict[str, dict]) -> tuple[dict, list[dict]]:
    """(the study's results, its per-gene rows)."""
    repo = Path(repo)
    sid = cand["study_id"]
    reg = cand["registration"]
    d = repo / "data" / "studies" / sid
    wgbs_sheet = _tsv(d / "samplesheet.tsv")
    rna_sheet = _tsv(d / "rnaseq" / "samplesheet.tsv")
    wgbs_ok, rna_ok = _passing(d / "qc_summary.tsv"), _passing(d / "rnaseq" / "qc_summary.tsv")
    shared = "shared_biosample" in (reg.get("quality_flags") or [])

    tabs = {}
    for c in CLASSES:
        genes, libs, meth = _matrix(d / "genes" / f"{c}.meth.tsv.gz")
        g2, l2, calls = _matrix(d / "genes" / f"{c}.calls.tsv.gz")
        g3, l3, cpgs = _matrix(d / "genes" / f"{c}.cpgs.tsv.gz")
        if not (genes == g2 == g3 and libs == l2 == l3):
            raise RegulationError(f"{sid}: {c} tables disagree on genes or libraries")
        tabs[c] = (genes, libs, meth, calls, cpgs)
    genes, libs = tabs["gene_body"][0], tabs["gene_body"][1]
    if tabs["promoter"][0] != genes:
        raise RegulationError(f"{sid}: gene-body and promoter tables list different genes")
    rgenes, rlibs, tpm = _matrix(d / "rnaseq" / "gene_tpm.tsv.gz")
    ridx = {g: i for i, g in enumerate(rgenes)}
    rows_in_rna = np.array([ridx.get(g, -1) for g in genes])
    logtpm = np.log2(tpm + 1.0)
    oe = np.array([float(info.get(g, {}).get("promoter_cpg_oe") or "nan") for g in genes])
    strata, cuts = oe_strata(oe)

    def expression(cols: list[int]) -> np.ndarray:
        e = logtpm[:, cols].mean(1) if cols else np.full(len(rgenes), np.nan)
        out = np.full(len(genes), np.nan)
        out[rows_in_rna >= 0] = e[rows_in_rna[rows_in_rna >= 0]]
        return out

    def level(meth_pct: np.ndarray, expr: np.ndarray) -> dict:
        ok = ~np.isnan(meth_pct) & ~np.isnan(expr)
        b = bins(meth_pct[ok], expr[ok])
        rho = spearman(meth_pct[ok], expr[ok])
        return {"genes": int(ok.sum()), "rho": None if rho is None else round(rho, 3),
                "bins": b, "shape": two_lines(meth_pct[ok], expr[ok], b)}

    def promoter(meth_pct: np.ndarray, expr: np.ndarray) -> list[dict]:
        out = []
        for k, name in enumerate(OE_STRATA):
            ok = ~np.isnan(meth_pct) & ~np.isnan(expr) & (strata == k)
            rho = spearman(meth_pct[ok], expr[ok])
            out.append({"stratum": name, "genes": int(ok.sum()), "rho": None if rho is None else round(rho, 3),
                        "methylated": round(float((meth_pct[ok] >= BIN).mean()), 3) if ok.any() else None,
                        "bins": bins(meth_pct[ok], expr[ok])})
        return out

    lib_col = {lib: j for j, lib in enumerate(libs)}
    rna_col = {lib: j for j, lib in enumerate(rlibs)}
    groups, per_sample, used_rna = [], [], set()
    gene_cols: dict[str, np.ndarray] = {}
    for m in reg["paired_rnaseq"]["match"]:
        label = m.get("label") or " / ".join(f"{v}" for v in m["methylation"].values())
        wl = [x for x in _select(wgbs_sheet, m["methylation"], wgbs_ok) if x in lib_col]
        rl = [x for x in _select(rna_sheet, m["rnaseq"], rna_ok) if x in rna_col]
        if not wl or not rl:
            groups.append({"label": label, "methylation": m["methylation"], "rnaseq": m["rnaseq"],
                           "methylation_libraries": len(wl), "rnaseq_libraries": len(rl),
                           "skipped": "no passing libraries on one side"})
            continue
        used_rna.update(rl)
        cols, rcols = [lib_col[x] for x in wl], [rna_col[x] for x in rl]
        expr = expression(rcols)
        body = _pct(*tabs["gene_body"][2:], cols)
        prom = _pct(*tabs["promoter"][2:], cols)
        gene_cols[f"{label}.gene_body"], gene_cols[f"{label}.promoter"], gene_cols[f"{label}.expr"] = body, prom, expr
        units = _units(wgbs_sheet, wl, shared)
        groups.append({"label": label, "methylation": m["methylation"], "rnaseq": m["rnaseq"],
                       "methylation_libraries": len(wl), "samples": len(units), "rnaseq_libraries": len(rl),
                       "gene_body": level(body, expr), "promoter": promoter(prom, expr)})
        for unit, ulibs in units.items():
            ub = _pct(*tabs["gene_body"][2:], [lib_col[x] for x in ulibs])
            lv = level(ub, expr)
            per_sample.append({"sample": unit, "libraries": ulibs, "group": label, "genes": lv["genes"],
                               "rho": lv["rho"], "shape": lv["shape"]["shape"],
                               "breakpoint": lv["shape"]["breakpoint"],
                               "left_slope": (lv["shape"].get("left") or {}).get("slope"),
                               "right_slope": (lv["shape"].get("right") or {}).get("slope")})

    done = [g for g in groups if "gene_body" in g]
    pooled = None
    if done:
        all_w = [lib_col[x] for g in reg["paired_rnaseq"]["match"]
                 for x in _select(wgbs_sheet, g["methylation"], wgbs_ok) if x in lib_col]
        expr_all = expression([rna_col[x] for x in sorted(used_rna)])
        body_all = _pct(*tabs["gene_body"][2:], sorted(set(all_w)))
        prom_all = _pct(*tabs["promoter"][2:], sorted(set(all_w)))
        pooled = {"label": "all matched groups", "gene_body": level(body_all, expr_all),
                  "promoter": promoter(prom_all, expr_all)}
        gene_cols["all.gene_body"], gene_cols["all.promoter"], gene_cols["all.expr"] = body_all, prom_all, expr_all

    unmatched = sorted(set(rlibs) & rna_ok - used_rna)
    result = {
        "study_id": sid,
        "chemistry": cand["summary"].get("chemistry"),
        "genome_assembly": cand["summary"].get("genome_assembly"),
        "snp_mask": (cand["summary"].get("snp_mask") or {}).get("mask_id"),
        "methylation_run": cand["summary"].get("nextflow_run"),
        "rnaseq_run": cand["rnaseq"].get("nextflow_run"),
        "relationship": reg["paired_rnaseq"].get("relationship"),
        "pairing_note": reg["paired_rnaseq"].get("match_note") or "",
        "oe_cuts": cuts,
        "groups": groups,
        "pooled": pooled,
        "samples": per_sample,
        "rnaseq_unmatched": len(unmatched),
    }
    rows = []
    keys = list(gene_cols)
    for i, g in enumerate(genes):
        row = {"gene_id": g, "symbol": info.get(g, {}).get("symbol", ""),
               "promoter_cpg_oe": "" if np.isnan(oe[i]) else oe[i],
               "oe_stratum": OE_STRATA[strata[i]] if strata[i] >= 0 else ""}
        for k in keys:
            v = gene_cols[k][i]
            row[k] = "" if np.isnan(v) else round(float(v), 3)
        rows.append(row)
    return result, rows


# --------------------------------------------------------------------------- build and write

def headline(studies: list[dict]) -> list[str]:
    out = []
    for s in studies:
        p = s.get("pooled")
        if not p:
            continue
        gb = p["gene_body"]
        sh = gb["shape"]
        line = (f"{s['study_id']}: gene-body methylation vs expression over {gb['genes']:,} genes, "
                f"Spearman rho {gb['rho']}; shape {sh['shape']}")
        if sh.get("breakpoint") is not None:
            line += f", peak near {sh['breakpoint']:.0f}% methylation"
        n = len(s["samples"])
        bell = sum(1 for x in s["samples"] if x["shape"] == "bell")
        line += f"; {bell} of {n} samples bell-shaped on their own"
        out.append(line)
    return out


def build(repo: Path, *, repo_url: str = "", now: str | None = None) -> tuple[dict, dict[str, list[dict]]]:
    """(regulation.json data, per-study gene rows)."""
    repo = Path(repo)
    cands, excluded = candidates(repo)
    studies, tables = [], {}
    for cand in cands:
        info_path = gene_info_path(repo, cand["summary"].get("genome_assembly") or "")
        info = read_gene_info(info_path) if info_path.exists() else {}
        if not any("promoter_cpg_oe" in r for r in list(info.values())[:1]):
            excluded.append({"study_id": cand["study_id"],
                             "reason": "gene_info has no promoter composition; run `whale build-gene-info`"})
            continue
        result, rows = analyse(repo, cand, info)
        studies.append(result)
        tables[cand["study_id"]] = rows
    data = {
        "generated_at": now or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": _git(repo, "rev-parse", "--short", "HEAD"),
        "repo_url": repo_url,
        "genome_assembly": studies[0]["genome_assembly"] if studies else None,
        "min_cpgs": GENE_MIN_CPGS, "bin": BIN, "min_bin_genes": MIN_BIN_GENES, "expressed_log2": EXPRESSED,
        "studies": studies,
        "excluded": excluded,
        "tables": [f"tables/regulation.{sid}.tsv.gz" for sid in tables],
    }
    data["headline"] = headline(studies)
    return data, tables


def write(data: dict, tables: dict[str, list[dict]], out_dir: Path) -> Path:
    """regulation.json and tables/regulation.<STUDY_ID>.tsv.gz under out_dir (site/atlas/data)."""
    out_dir = Path(out_dir)
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    for sid, rows in tables.items():
        cols = list(rows[0]) if rows else ["gene_id"]
        with open(out_dir / "tables" / f"regulation.{sid}.tsv.gz", "wb") as raw, \
                gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8", newline="\n")
            w = csv.DictWriter(text, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
            text.flush()
            text.detach()
    path = out_dir / "regulation.json"
    path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    return path


def summary_text(data: dict) -> str:
    lines = [f"{len(data['studies'])} paired stud{'y' if len(data['studies']) == 1 else 'ies'}"]
    lines += [f"  excluded {e['study_id']}: {e['reason']}" for e in data["excluded"]]
    lines += [f"  {h}" for h in data["headline"]]
    return "\n".join(lines)
