"""Methylation and expression in the same animals (PLAN.md §7.2, Goal 2): `whale build-regulation`.

This module does analyses 1 (**level**), 4 (**co-change**) and 5 (**plasticity**) of §7.2, and
the transcriptional-opportunity tests. It covers every merged study that has RNA-seq quantified
and a declared pairing:

* gene-body methylation against expression, pooled by group and per sample. Expression is
  binned by methylation, and a two-lines test asks whether the relation is bell-shaped (rising,
  then falling) or monotonic;
* promoter methylation against expression, split by the promoter's CpG observed/expected;
* the **transcriptional opportunity** hypothesis: that less methylated genes have more room for
  alternative transcription. Two measures, each tested against gene-body methylation with the
  gene's expression level held constant:
    - isoform diversity: the normalized Shannon entropy of a gene's isoform shares in each
      library (multi-isoform genes with TPM >= 1), from the transcript-level Salmon matrix;
    - expression noise: the gene's squared coefficient of variation across replicate RNA-seq
      libraries, taken relative to genes of similar mean expression (log2 CV^2 minus the median
      of its expression stratum), within each cell of `paired_rnaseq.replicates_within`;
* **change under treatment**, for each contrast of the study's DESeq2 results
  (`whale rnaseq-differential`, data/studies/<ID>/rnaseq/differential/):
    - co-change: the overlap of differentially methylated genes (DSS, data/studies/<ID>/differential/,
      the test of the same coefficient) and differentially expressed genes, with Fisher's exact
      test, the directions, and the rank correlation of the two Wald statistics; pooled across
      studies by random effects once MIN_POOL_STUDIES have one;
    - plasticity: |log2FC| against the reference group's gene-body methylation at equal
      expression, with replicate noise also held constant as a check.

Inputs, all committed on main:

* registry/studies/<ID>.yaml       `paired_rnaseq.match`: which methylation libraries go with
                                   which RNA-seq libraries (sample-sheet column = value, per group)
* data/studies/<ID>/study_summary.yaml, samplesheet.tsv, qc_summary.tsv
                                   assembly, SNP mask and the libraries that passed QC
* data/studies/<ID>/genes/{gene_body,promoter}.{meth,calls,cpgs}.tsv.gz
* data/studies/<ID>/rnaseq/{gene_tpm.tsv.gz,samplesheet.tsv,qc_summary.tsv}
* data/reference/gene_info/<ASSEMBLY>.tsv.gz   promoter CpG o/e (`whale build-gene-info`)
* data/reference/gene_info/<ASSEMBLY>.tx2gene.tsv.gz   transcript -> gene (`whale build-gene-info`)

and one input that is not committed: the study's transcript_tpm.tsv.gz, fetched from the data
host by the URL and SHA-256 in rnaseq/rnaseq_manifest.tsv and cached (`fetch_transcripts`).
Without it the isoform measure is reported as unavailable, with the reason.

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
import shutil
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import yaml

from whale.checksums import sha256_file
from whale.dashboard import GENE_MIN_CPGS, _git, summaries_on_main
from whale.reference import gene_info_path, read_gene_info, read_tx2gene, tx2gene_path
from whale.registry import load_studies
from whale.results import _factor_column
from whale.rnaseq_differential import units as rna_units

CLASSES = ("gene_body", "promoter")
BIN = 10                    # % methylation per bin
MIN_BIN_GENES = 100         # a bin can hold the breakpoint only with this many genes
EXPRESSED = 1.0             # log2(TPM + 1) >= 1, i.e. TPM >= 1
OE_STRATA = ("low", "mid", "high")
ALPHA = 0.05
MIN_REPLICATES = 3          # libraries a replicate cell needs before its noise is used
NOISE_MIN_TPM = 1.0         # mean TPM a gene needs in a cell to have a noise value
NOISE_STRATA = 50           # expression strata the CV^2 trend is removed within
ISOFORM_MIN_TPM = 1.0       # gene TPM a library needs before its isoform shares count
EXPR_STRATA = ("low", "mid", "high")
TRANSCRIPTS = "transcript_tpm.tsv.gz"
PLASTIC_MIN_MEAN = 20.0     # DESeq2 base mean a gene needs before its |log2FC| counts as plasticity
MIN_POOL_STUDIES = 3        # studies a pooled co-change odds ratio needs
DIRECTIONS = ("hyper_up", "hyper_down", "hypo_up", "hypo_down")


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


def partial_spearman(x: np.ndarray, y: np.ndarray, covs: list[np.ndarray]) -> tuple[float | None, int]:
    """Spearman correlation of x and y with the covariates' ranks regressed out of both, and n."""
    ok = ~np.isnan(x) & ~np.isnan(y)
    for c in covs:
        ok &= ~np.isnan(c)
    n = int(ok.sum())
    if n < len(covs) + 4:
        return None, n
    design = np.column_stack([np.ones(n)] + [_rank(c[ok]) for c in covs])

    def resid(v):
        r = _rank(v[ok])
        beta, *_ = np.linalg.lstsq(design, r, rcond=None)
        return r - design @ beta

    rx, ry = resid(x), resid(y)
    if rx.std() == 0 or ry.std() == 0:
        return None, n
    return float(np.corrcoef(rx, ry)[0, 1]), n


def fisher_p(r: float | None, n: int, ncov: int = 0) -> float | None:
    """Two-sided p of a (partial) correlation by Fisher's z."""
    if r is None or n - 3 - ncov <= 0:
        return None
    if abs(r) >= 1:
        return 0.0
    return _p_two_sided(math.atanh(r) * math.sqrt(n - 3 - ncov))


def isoform_entropy(tx_tpm: np.ndarray, gene_of_tx: np.ndarray, n_genes: int) -> tuple[np.ndarray, np.ndarray]:
    """(genes x libraries normalized Shannon entropy of isoform shares, isoforms per gene).

    gene_of_tx gives each transcript row's gene index (-1: not a gene of the table). Entropy is
    H / ln(k) for a gene of k >= 2 isoforms: 0 when one isoform carries everything, 1 when all
    share equally. NaN for single-isoform genes and where the gene's TPM is under ISOFORM_MIN_TPM.
    """
    keep = gene_of_tx >= 0
    g, t = gene_of_tx[keep], tx_tpm[keep]
    k = np.bincount(g, minlength=n_genes)
    total = np.zeros((n_genes, t.shape[1]))
    np.add.at(total, g, t)
    with np.errstate(invalid="ignore", divide="ignore"):
        share = t / total[g]
        plogp = np.where(share > 0, share * np.log(share), 0.0)
    h = np.zeros((n_genes, t.shape[1]))
    np.add.at(h, g, plogp)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = -h / np.log(k)[:, None]
    out[(k < 2)] = np.nan
    out[total < ISOFORM_MIN_TPM] = np.nan
    return np.clip(out, 0.0, 1.0), k


def adjusted_noise(tpm: np.ndarray) -> np.ndarray:
    """Per gene, log2 CV^2 across the columns (replicate libraries) minus the median log2 CV^2 of
    genes of similar mean (NOISE_STRATA quantile strata of log mean TPM). Positive: noisier than
    genes expressed as highly. NaN under NOISE_MIN_TPM mean or with no variation."""
    out = np.full(tpm.shape[0], np.nan)
    if tpm.shape[1] < MIN_REPLICATES:
        return out
    mean, var = tpm.mean(1), tpm.var(1, ddof=1)
    ok = (mean >= NOISE_MIN_TPM) & (var > 0)
    if ok.sum() < NOISE_STRATA:
        return out
    cv2 = np.log2(var[ok] / mean[ok] ** 2)
    lm = np.log2(mean[ok])
    edges = np.quantile(lm, np.linspace(0, 1, NOISE_STRATA + 1)[1:-1])
    stratum = np.digitize(lm, edges)
    med = np.array([np.median(cv2[stratum == i]) if (stratum == i).any() else 0.0 for i in range(NOISE_STRATA)])
    out[ok] = cv2 - med[stratum]
    return out


def _nanmean_rows(m: np.ndarray, min_frac: float = 0.5) -> np.ndarray:
    """Row means ignoring NaN, NaN where fewer than min_frac of the columns have a value."""
    if m.shape[1] == 0:
        return np.full(m.shape[0], np.nan)
    have = (~np.isnan(m)).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.nansum(m, 1) / have
    mean[have < max(1, math.ceil(min_frac * m.shape[1]))] = np.nan
    return mean


def binned(meth: np.ndarray, y: np.ndarray, width: int = BIN) -> list[dict]:
    """Per methylation bin: genes, median and quartiles of y."""
    out = []
    for lo in range(0, 100, width):
        hi = lo + width
        s = (meth >= lo) & ((meth < hi) if hi < 100 else (meth <= hi))
        row = {"lo": lo, "hi": hi, "genes": int(s.sum())}
        if s.any():
            q1, med, q3 = np.percentile(y[s], [25, 50, 75])
            row.update(median=round(float(med), 4), q1=round(float(q1), 4), q3=round(float(q3), 4))
        out.append(row)
    return out


def opportunity_test(meth: np.ndarray, y: np.ndarray, expr: np.ndarray, extra: list[np.ndarray] = ()) -> dict:
    """Does y (isoform diversity or noise) fall as gene-body methylation rises, at equal expression?

    Reports the plain Spearman rho, the partial rho with expression (and any extra covariates)
    held constant, its p, the rho inside each expression tertile, and y binned by methylation.
    "supported": partial rho significantly negative (less methylation, more opportunity).
    """
    covs = [expr, *extra]
    ok = ~np.isnan(meth) & ~np.isnan(y) & ~np.isnan(expr)
    for c in extra:
        ok &= ~np.isnan(c)
    if ok.sum() < 30:
        return {"genes": int(ok.sum()), "verdict": "too few genes"}
    rho = spearman(meth[ok], y[ok])
    prho, n = partial_spearman(meth[ok], y[ok], [c[ok] for c in covs])
    p = fisher_p(prho, n, len(covs))
    cuts = np.percentile(expr[ok], [100 / 3, 200 / 3])
    tert = np.digitize(expr[ok], cuts)
    within = []
    for i, name in enumerate(EXPR_STRATA):
        s = tert == i
        r = spearman(meth[ok][s], y[ok][s])
        within.append({"stratum": name, "genes": int(s.sum()), "rho": None if r is None else round(r, 3)})
    if prho is not None and p is not None and p < ALPHA:
        verdict = "supported" if prho < 0 else "opposite"
    else:
        verdict = "no association"
    return {"genes": int(ok.sum()), "rho": None if rho is None else round(rho, 3),
            "partial_rho": None if prho is None else round(prho, 3),
            "p": None if p is None else float(f"{p:.3g}"), "verdict": verdict,
            "by_expression": within, "bins": binned(meth[ok], y[ok])}


# --------------------------------------------------------------------------- change under a contrast

def fisher_exact(a: int, b: int, c: int, d: int) -> float:
    """Two-sided p of Fisher's exact test on [[a, b], [c, d]]: the summed probability of every
    table with the same margins that is no more likely than the observed one."""
    r1, c1, n = a + b, a + c, a + b + c + d

    def logp(x: int) -> float:
        return (math.lgamma(r1 + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1)
                + math.lgamma(n - r1 + 1) - math.lgamma(c1 - x + 1) - math.lgamma(n - r1 - c1 + x + 1)
                - math.lgamma(n + 1) + math.lgamma(c1 + 1) + math.lgamma(n - c1 + 1))

    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    obs = logp(a)
    p = sum(math.exp(lp) for lp in (logp(x) for x in range(lo, hi + 1)) if lp <= obs + 1e-7)
    return min(1.0, p)


def odds_ratio(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    """(log odds ratio, its standard error), with 0.5 added to every cell when any is zero."""
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    return math.log(a * d / (b * c)), math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)


def random_effects(log_ors: list[float], ses: list[float]) -> dict:
    """DerSimonian-Laird pooled odds ratio over studies, with its 95% interval, p, tau^2 and I^2."""
    y, v = np.array(log_ors), np.array(ses) ** 2
    w = 1 / v
    fixed = (w * y).sum() / w.sum()
    q = float((w * (y - fixed) ** 2).sum())
    df = len(y) - 1
    tau2 = max(0.0, (q - df) / (w.sum() - (w ** 2).sum() / w.sum())) if df > 0 else 0.0
    wr = 1 / (v + tau2)
    est = float((wr * y).sum() / wr.sum())
    se = float(math.sqrt(1 / wr.sum()))
    return {"studies": len(y), "odds_ratio": round(math.exp(est), 3),
            "ci": [round(math.exp(est - 1.96 * se), 3), round(math.exp(est + 1.96 * se), 3)],
            "p": float(f"{_p_two_sided(est / se):.3g}"), "tau2": round(tau2, 4),
            "i2": round(max(0.0, (q - df) / q), 3) if q > 0 and df > 0 else 0.0}


def cochange(meth_diff: np.ndarray, meth_fdr: np.ndarray, meth_stat: np.ndarray,
             lfc: np.ndarray, rna_fdr: np.ndarray, rna_stat: np.ndarray) -> dict:
    """Are differentially methylated genes (DMGs) also differentially expressed (DEGs), and in
    which direction? Genes tested on both sides only. Also the rank correlation of the two Wald
    statistics over every such gene, which does not depend on either significance cut."""
    ok = ~np.isnan(meth_fdr) & ~np.isnan(rna_fdr) & ~np.isnan(meth_diff) & ~np.isnan(lfc)
    if ok.sum() < 30:
        return {"genes": int(ok.sum()), "verdict": "too few genes"}
    dm, de = meth_fdr[ok] < ALPHA, rna_fdr[ok] < ALPHA
    a, b = int((dm & de).sum()), int((dm & ~de).sum())
    c, d = int((~dm & de).sum()), int((~dm & ~de).sum())
    log_or, se = odds_ratio(a, b, c, d)
    p = fisher_exact(a, b, c, d)
    both = dm & de
    hyper, up = meth_diff[ok] > 0, lfc[ok] > 0
    directions = {"hyper_up": int((both & hyper & up).sum()), "hyper_down": int((both & hyper & ~up).sum()),
                  "hypo_up": int((both & ~hyper & up).sum()), "hypo_down": int((both & ~hyper & ~up).sum())}
    rho = spearman(meth_stat[ok], rna_stat[ok])
    verdict = ("enriched" if log_or > 0 else "depleted") if p < ALPHA else "no enrichment"
    expected = float(dm.sum() * de.sum() / ok.sum())
    # With no overlap and under one gene expected, the 0.5 added to every cell sets the odds
    # ratio (e.g. 19, 95% CI 1.1-330, for 0 of 13 against 0.02 expected): report none.
    estimable = a + b > 0 and a + c > 0 and not (a == 0 and expected < 1)
    est = {"odds_ratio": round(math.exp(log_or), 3), "log_or": round(log_or, 4), "log_or_se": round(se, 4),
           "ci": [round(math.exp(log_or - 1.96 * se), 3), round(math.exp(log_or + 1.96 * se), 3)]} \
        if estimable else {"odds_ratio": None, "log_or": None, "log_or_se": None, "ci": None,
                           "odds_ratio_note": "no overlap and under 1 expected: too little to estimate"}
    return {"genes": int(ok.sum()), "dm": int(dm.sum()), "de": int(de.sum()), "table": [[a, b], [c, d]],
            "expected_both": round(expected, 2), **est,
            "p": float(f"{p:.3g}"), "verdict": verdict, "directions": directions,
            "rank_rho": None if rho is None else round(rho, 3),
            "rank_p": None if rho is None else float(f"{fisher_p(rho, int(ok.sum())):.3g}")}


def _stratum(text: str | None) -> dict[str, str]:
    """A DSS job's stratum ("dev_stage=Larvae,generation=F1") as {factor id: level}."""
    return dict(x.split("=", 1) for x in (text or "").split(",") if "=" in x)


def _dss_tables(d: Path, coef: str, where: dict | None = None,
                factor_col: dict[str, str] | None = None) -> tuple[str | None, str, str]:
    """(the DSS job whose table tests coef, its stratum, "" or why there is none). A stratified job
    is used when its stratum holds the contrast's methylation groups: every factor level of the
    stratum equals the value `where` (the reference group's methylation selector) gives that
    factor's sample-sheet column; the most specific such job wins. Otherwise additive, unstratified
    jobs are preferred, so the coefficient is a main effect."""
    s = d / "differential" / "summary.yaml"
    if not s.exists():
        return None, "", "no differential methylation (run `whale differential`)"
    jobs = (yaml.safe_load(s.read_text()) or {}).get("jobs") or []
    tests = [j for j in jobs
             if coef in (((j.get("all_units") or {}).get("regions") or {}).get("gene_body") or {}).get("tests", {})]
    where, factor_col = where or {}, factor_col or {}

    def holds(j: dict) -> bool:
        st = _stratum(j.get("stratum"))
        return bool(st) and all(str(where.get(factor_col.get(f, f), "")) == lv for f, lv in st.items())

    strat = sorted((j for j in tests if holds(j)), key=lambda j: -len(_stratum(j.get("stratum"))))
    if strat:
        return strat[0]["job_id"], strat[0]["stratum"], ""
    fits = [j for j in tests if not j.get("stratum")]
    if not fits:
        return None, "", f"no differential-methylation job tests {coef}"
    job = next((j for j in fits if j.get("model") == "main"), fits[0])["job_id"]
    return job, "", ""


def _gene_columns(path: Path, genes: list[str], cols: list[str]) -> dict[str, np.ndarray]:
    """Columns of a gene_id-keyed .tsv.gz as float arrays aligned on genes (NaN where missing)."""
    idx = {g: i for i, g in enumerate(genes)}
    out = {c: np.full(len(genes), np.nan) for c in cols}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            i = idx.get(r["gene_id"])
            if i is None:
                continue
            for c in cols:
                v = r.get(c, "")
                if v not in ("", "NA", None):
                    out[c][i] = float(v)
    return out


def plasticity_test(meth: np.ndarray, base_mean: np.ndarray, lfc: np.ndarray, shrunk: np.ndarray,
                    expr: np.ndarray, noise: np.ndarray | None = None, de: np.ndarray | None = None) -> dict:
    """Do less methylated genes change expression more under the contrast? |log2FC| against baseline
    gene-body methylation with baseline expression held constant, over genes with DESeq2 base mean
    >= PLASTIC_MIN_MEAN. Checks: the same test on lfcShrink's |log2FC|; the test with the gene's
    expression noise between replicates also held constant (a noisier gene shows a larger |log2FC|
    by chance alone); and the share of genes called differentially expressed per methylation bin."""
    keep = ~np.isnan(base_mean) & (base_mean >= PLASTIC_MIN_MEAN)
    y = np.where(keep, np.abs(lfc), np.nan)
    out = opportunity_test(meth, y, expr)
    ys = np.where(keep, np.abs(shrunk), np.nan)
    r, n = partial_spearman(meth, ys, [expr])
    p = fisher_p(r, n, 1)
    out["shrunk"] = {"genes": n, "partial_rho": None if r is None else round(r, 3),
                     "p": None if p is None else float(f"{p:.3g}")}
    if noise is not None:
        r, n = partial_spearman(meth, y, [expr, noise])
        p = fisher_p(r, n, 2)
        out["with_noise"] = {"genes": n, "partial_rho": None if r is None else round(r, 3),
                             "p": None if p is None else float(f"{p:.3g}")}
    if de is not None:
        ok = ~np.isnan(meth) & ~np.isnan(de)
        m, sig = meth[ok], de[ok] < ALPHA
        out["de_share"] = []
        for lo in range(0, 100, BIN):
            hi = lo + BIN
            s = (m >= lo) & ((m < hi) if hi < 100 else (m <= hi))
            out["de_share"].append({"lo": lo, "hi": hi, "genes": int(s.sum()),
                                    "share": round(float(sig[s].mean()), 4) if s.any() else None})
    return out


# --------------------------------------------------------------------------- transcripts

def fetch_transcripts(repo: Path, study_id: str, cache_dir: Path | None) -> tuple[Path | None, str]:
    """(path to the study's transcript_tpm.tsv.gz, "" or why it is unavailable).

    The matrix is not committed: rnaseq_manifest.tsv gives its data-host URL and SHA-256. A cached
    copy with the right checksum is used as is; otherwise it is downloaded and checked."""
    d = Path(repo) / "data" / "studies" / study_id / "rnaseq"
    manifest = d / "rnaseq_manifest.tsv"
    if not manifest.exists():
        return None, "no rnaseq_manifest.tsv"
    row = next((r for r in _tsv(manifest) if r.get("sample_id") == "_study" and r.get("file") == TRANSCRIPTS), None)
    if row is None:
        return None, f"{TRANSCRIPTS} is not in rnaseq_manifest.tsv"
    if cache_dir is None:
        return None, "transcript matrix not fetched (offline)"
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{study_id}.{TRANSCRIPTS}"
    if dest.exists() and sha256_file(dest) == row["sha256"]:
        return dest, ""
    try:
        with tempfile.NamedTemporaryFile(dir=cache_dir, delete=False) as tmp, \
                urllib.request.urlopen(row["url"], timeout=120) as res:
            shutil.copyfileobj(res, tmp)
        tmp_path = Path(tmp.name)
    except OSError as e:
        return None, f"could not fetch {TRANSCRIPTS}: {e}"
    if sha256_file(tmp_path) != row["sha256"]:
        tmp_path.unlink(missing_ok=True)
        return None, f"{TRANSCRIPTS} from the data host does not match its SHA-256"
    tmp_path.replace(dest)
    return dest, ""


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


def _cells(sheet: list[dict], libs: list[str], within: list[str]) -> list[list[str]]:
    """The libraries split by the values of the `within` columns (one cell when none are given)."""
    row = {r["sample_id"]: r for r in sheet}
    out: dict[tuple, list[str]] = {}
    for lib in libs:
        out.setdefault(tuple(str(row.get(lib, {}).get(c, "")) for c in within), []).append(lib)
    return list(out.values())


def changes(d: Path, genes: list[str], baselines: dict[str, dict[str, np.ndarray]], match: list[dict],
            gene_cols: dict[str, np.ndarray], factor_col: dict[str, str] | None = None) -> dict:
    """Co-change (§7.2 item 4) and plasticity (item 5) for every contrast of the study's RNA-seq
    differential (`whale rnaseq-differential`), against the DSS test of the same coefficient.
    `baselines` holds each comparison set's reference group (set "" when match has no sets);
    factor_col maps factor ids to methylation sample-sheet columns, to find the DSS stratum that
    holds a set. Adds the per-gene values to gene_cols."""
    s = d / "rnaseq" / "differential" / "summary.yaml"
    if not s.exists():
        return {"reason": "no differential expression (run `whale rnaseq-differential`)", "contrasts": []}
    if not baselines:
        return {"reason": "the reference group has no passing libraries", "contrasts": []}
    refs: dict[str, dict] = {}
    for m in match:
        refs.setdefault(str(m.get("set") or ""), m.get("methylation") or {})
    out = []
    for c in (yaml.safe_load(s.read_text()) or {}).get("contrasts") or []:
        cid = c["contrast_id"]
        baseline = baselines.get(str(c.get("set") or ""))
        if baseline is None:
            out.append({"contrast_id": cid, "set": c.get("set"), "label": c.get("label"),
                        "reference": c.get("reference"), "methylation_coef": c.get("methylation_coef"),
                        "skipped": "the reference group of its set has no passing libraries on one side"})
            continue
        rna = _gene_columns(d / "rnaseq" / "differential" / f"{cid}.tsv.gz", genes,
                            ["base_mean", "log2fc", "stat", "fdr", "log2fc_shrunk"])
        entry = {"contrast_id": cid, **({"set": c["set"]} if c.get("set") else {}),
                 "label": c.get("label"), "reference": c.get("reference"),
                 "methylation_coef": c.get("methylation_coef"),
                 "rnaseq": {k: c.get(k) for k in ("genes_tested", "fdr_lt_0.05", "up", "down")},
                 "plasticity": plasticity_test(baseline["body"], rna["base_mean"], rna["log2fc"],
                                               rna["log2fc_shrunk"], baseline["expr"], baseline.get("noise"),
                                               rna["fdr"]),
                 "cochange": None, "cochange_reason": ""}
        gene_cols[f"{cid}.log2fc"], gene_cols[f"{cid}.expr_fdr"] = rna["log2fc"], rna["fdr"]
        coef = c.get("methylation_coef")
        job, stratum, why = (_dss_tables(d, coef, refs.get(str(c.get("set") or "")), factor_col) if coef
                             else (None, "", "no methylation coefficient matches this contrast"))
        if job is None:
            entry["cochange_reason"] = why
        else:
            entry["methylation_job"] = job
            if stratum:
                entry["methylation_stratum"] = stratum
            entry["cochange"] = {}
            for region in CLASSES:
                path = d / "differential" / f"{job}.{region}.tsv.gz"
                if not path.exists():
                    continue
                m = _gene_columns(path, genes, [f"diff_{coef}", f"stat_{coef}", f"fdr_{coef}"])
                entry["cochange"][region] = cochange(m[f"diff_{coef}"], m[f"fdr_{coef}"], m[f"stat_{coef}"],
                                                     rna["log2fc"], rna["fdr"], rna["stat"])
                gene_cols[f"{cid}.{region}_diff"], gene_cols[f"{cid}.{region}_fdr"] = m[f"diff_{coef}"], m[f"fdr_{coef}"]
        out.append(entry)
    return {"reason": "", "reference": match[0].get("label"), "contrasts": out}


def pooled_cochange(studies: list[dict]) -> dict:
    """Random-effects odds ratio of DMG-DEG overlap across studies, per region, once at least
    MIN_POOL_STUDIES studies have a co-change table with an odds ratio (one contrast per study:
    its first such)."""
    out = {}
    for region in CLASSES:
        rows = []
        for s in studies:
            for c in (s.get("change") or {}).get("contrasts") or []:
                t = (c.get("cochange") or {}).get(region)
                if t and t.get("log_or") is not None:
                    rows.append((s["study_id"], c["contrast_id"], t["log_or"], t["log_or_se"]))
                    break
        if len(rows) >= MIN_POOL_STUDIES:
            out[region] = {**random_effects([r[2] for r in rows], [r[3] for r in rows]),
                           "from": [f"{r[0]} {r[1]}" for r in rows]}
        else:
            out[region] = {"studies": len(rows), "reason": f"needs at least {MIN_POOL_STUDIES} studies"}
    return out


def analyse(repo: Path, cand: dict, info: dict[str, dict], *, transcripts: Path | None = None,
            transcripts_reason: str = "", tx2gene: dict[str, str] | None = None) -> tuple[dict, list[dict]]:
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

    def on_genes(v: np.ndarray) -> np.ndarray:
        out = np.full(len(genes), np.nan)
        out[rows_in_rna >= 0] = v[rows_in_rna[rows_in_rna >= 0]]
        return out

    def expression(cols: list[int]) -> np.ndarray:
        return on_genes(logtpm[:, cols].mean(1) if cols else np.full(len(rgenes), np.nan))

    # transcriptional opportunity: isoform diversity per library, noise per replicate cell
    within = list(reg["paired_rnaseq"].get("replicates_within") or [])
    iso, n_iso, tx_col, iso_reason = None, np.zeros(len(genes)), {}, transcripts_reason
    if transcripts is not None and not tx2gene:
        iso_reason = "no tx2gene table for this assembly; run `whale build-gene-info`"
    elif transcripts is not None:
        txs, tlibs, txtpm = _matrix(transcripts)
        gidx = {g: i for i, g in enumerate(genes)}
        gene_of_tx = np.array([gidx.get(tx2gene.get(t, ""), -1) for t in txs])
        iso, n_iso = isoform_entropy(np.nan_to_num(txtpm), gene_of_tx, len(genes))
        tx_col = {lib: j for j, lib in enumerate(tlibs)}
    log_k = np.where(n_iso >= 2, np.log(np.maximum(n_iso, 1)), np.nan)

    def isoforms(libs_: list[str]) -> np.ndarray | None:
        cols = [tx_col[x] for x in libs_ if x in tx_col]
        return _nanmean_rows(iso[:, cols]) if iso is not None and cols else None

    def noise_cells(libs_: list[str]) -> list[np.ndarray]:
        """Noise between the samples of each replicate cell; a sample's libraries (one pool sequenced
        twice, say) are averaged first, so that technical repeats do not count as replicates."""
        out = []
        for cell in _cells(rna_sheet, libs_, within):
            samples = rna_units(rna_sheet, cell, shared).values()
            if len(samples) >= MIN_REPLICATES:
                m = np.column_stack([tpm[:, [rna_col[x] for x in ls]].mean(1) for ls in samples])
                out.append(on_genes(adjusted_noise(m)))
        return out

    def noise(cells: list[np.ndarray]) -> np.ndarray | None:
        return _nanmean_rows(np.column_stack(cells)) if cells else None

    def opportunity(body: np.ndarray, expr: np.ndarray, iso_v, noise_v) -> dict:
        return {"isoforms": opportunity_test(body, iso_v, expr, [log_k]) if iso_v is not None else None,
                "noise": opportunity_test(body, noise_v, expr) if noise_v is not None else None}

    def partial(x, y, expr, extra=()):
        if y is None:
            return None
        r, _ = partial_spearman(x, y, [expr, *extra])
        return None if r is None else round(r, 3)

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
    groups, per_sample, used_rna, all_cells = [], [], set(), []
    gene_cols: dict[str, np.ndarray] = {}
    baselines: dict[str, dict[str, np.ndarray]] = {}
    first_of_set: dict[str, int] = {}
    for k, m in enumerate(reg["paired_rnaseq"]["match"]):
        first_of_set.setdefault(str(m.get("set") or ""), k)
    for k, m in enumerate(reg["paired_rnaseq"]["match"]):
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
        iso_g, cells = isoforms(rl), noise_cells(rl)
        all_cells += cells
        noise_g = noise(cells)
        set_ = str(m.get("set") or "")
        if first_of_set[set_] == k:                    # the first matched group of each set is its reference
            baselines[set_] = {"body": body, "expr": expr, "noise": noise_g}
        if iso_g is not None:
            gene_cols[f"{label}.isoform_entropy"] = iso_g
        if noise_g is not None:
            gene_cols[f"{label}.noise"] = noise_g
        units = _units(wgbs_sheet, wl, shared)
        groups.append({"label": label, **({"set": set_} if set_ else {}),
                       "methylation": m["methylation"], "rnaseq": m["rnaseq"],
                       "methylation_libraries": len(wl), "samples": len(units), "rnaseq_libraries": len(rl),
                       "rnaseq_samples": len(rna_units(rna_sheet, rl, shared)),
                       "noise_cells": [len(rna_units(rna_sheet, c, shared)) for c in _cells(rna_sheet, rl, within)],
                       "gene_body": level(body, expr), "promoter": promoter(prom, expr),
                       "opportunity": opportunity(body, expr, iso_g, noise_g)})
        for unit, ulibs in units.items():
            ub = _pct(*tabs["gene_body"][2:], [lib_col[x] for x in ulibs])
            lv = level(ub, expr)
            per_sample.append({"sample": unit, "libraries": ulibs, "group": label, "genes": lv["genes"],
                               "rho": lv["rho"], "shape": lv["shape"]["shape"],
                               "breakpoint": lv["shape"]["breakpoint"],
                               "left_slope": (lv["shape"].get("left") or {}).get("slope"),
                               "right_slope": (lv["shape"].get("right") or {}).get("slope"),
                               "isoform_partial_rho": partial(ub, iso_g, expr, [log_k]),
                               "noise_partial_rho": partial(ub, noise_g, expr)})

    done = [g for g in groups if "gene_body" in g]
    pooled = None
    if done:
        all_w = [lib_col[x] for g in reg["paired_rnaseq"]["match"]
                 for x in _select(wgbs_sheet, g["methylation"], wgbs_ok) if x in lib_col]
        expr_all = expression([rna_col[x] for x in sorted(used_rna)])
        body_all = _pct(*tabs["gene_body"][2:], sorted(set(all_w)))
        prom_all = _pct(*tabs["promoter"][2:], sorted(set(all_w)))
        iso_all, noise_all = isoforms(sorted(used_rna)), noise(all_cells)
        pooled = {"label": "all matched groups", "gene_body": level(body_all, expr_all),
                  "promoter": promoter(prom_all, expr_all),
                  "opportunity": opportunity(body_all, expr_all, iso_all, noise_all)}
        gene_cols["all.gene_body"], gene_cols["all.promoter"], gene_cols["all.expr"] = body_all, prom_all, expr_all
        if iso_all is not None:
            gene_cols["all.isoform_entropy"] = iso_all
        if noise_all is not None:
            gene_cols["all.noise"] = noise_all

    columns = list(wgbs_sheet[0]) if wgbs_sheet else []
    factor_col = {f["factor_id"]: col for f in reg.get("factors") or []
                  if (col := _factor_column(f, columns, wgbs_sheet))}
    change = changes(d, genes, baselines, reg["paired_rnaseq"]["match"], gene_cols, factor_col)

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
        "opportunity": {
            "isoforms": "" if iso is not None else (iso_reason or "transcript matrix unavailable"),
            "multi_isoform_genes": int((n_iso >= 2).sum()),
            "replicates_within": within,
            "noise": "" if all_cells else f"no replicate cell with at least {MIN_REPLICATES} RNA-seq libraries",
        },
        "change": change,
    }
    rows = []
    keys = list(gene_cols)
    for i, g in enumerate(genes):
        row = {"gene_id": g, "symbol": info.get(g, {}).get("symbol", ""),
               "promoter_cpg_oe": "" if np.isnan(oe[i]) else oe[i],
               "oe_stratum": OE_STRATA[strata[i]] if strata[i] >= 0 else "",
               "isoforms": int(n_iso[i]) if iso is not None else ""}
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
        for key, what in (("isoforms", "isoform diversity"), ("noise", "expression noise")):
            t = (p.get("opportunity") or {}).get(key)
            if t and t.get("partial_rho") is not None:
                out.append(f"{s['study_id']}: {what} vs gene-body methylation at equal expression, "
                           f"partial rho {t['partial_rho']} over {t['genes']:,} genes ({t['verdict']})")
        for c in (s.get("change") or {}).get("contrasts") or []:
            gb = (c.get("cochange") or {}).get("gene_body")
            if gb and "odds_ratio" in gb:
                out.append(f"{s['study_id']} {c['contrast_id']}: {gb['table'][0][0]} of {gb['dm']} differentially "
                           f"methylated genes are differentially expressed ("
                           + (f"odds ratio {gb['odds_ratio']}" if gb["odds_ratio"] is not None
                              else f"{gb['expected_both']} expected, no odds ratio")
                           + f", p {gb['p']}; {gb['verdict']})")
            pl = c.get("plasticity")
            if pl and pl.get("partial_rho") is not None:
                out.append(f"{s['study_id']} {c['contrast_id']}: |log2FC| vs baseline gene-body methylation at equal "
                           f"expression, partial rho {pl['partial_rho']} over {pl['genes']:,} genes ({pl['verdict']})")
    return out


def build(repo: Path, *, repo_url: str = "", now: str | None = None,
          cache_dir: Path | None = None) -> tuple[dict, dict[str, list[dict]]]:
    """(regulation.json data, per-study gene rows). cache_dir holds fetched transcript matrices;
    None skips fetching, and the isoform measure is then reported as unavailable."""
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
        asm = cand["summary"].get("genome_assembly") or ""
        t2g_path = tx2gene_path(repo, asm)
        tx2gene = read_tx2gene(t2g_path) if t2g_path.exists() else None
        tx, why = fetch_transcripts(repo, cand["study_id"], cache_dir)
        result, rows = analyse(repo, cand, info, transcripts=tx, transcripts_reason=why, tx2gene=tx2gene)
        studies.append(result)
        tables[cand["study_id"]] = rows
    data = {
        "generated_at": now or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": _git(repo, "rev-parse", "--short", "HEAD"),
        "repo_url": repo_url,
        "genome_assembly": studies[0]["genome_assembly"] if studies else None,
        "min_cpgs": GENE_MIN_CPGS, "bin": BIN, "min_bin_genes": MIN_BIN_GENES, "expressed_log2": EXPRESSED,
        "min_replicates": MIN_REPLICATES, "noise_min_tpm": NOISE_MIN_TPM, "isoform_min_tpm": ISOFORM_MIN_TPM,
        "plastic_min_mean": PLASTIC_MIN_MEAN, "min_pool_studies": MIN_POOL_STUDIES,
        "studies": studies,
        "cochange_pooled": pooled_cochange(studies),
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
