"""Tests for `whale build-regulation` (src/whale/regulation.py) and promoter composition. No network access."""
from __future__ import annotations

import copy
import gzip
import json
import shutil

import numpy as np
import pytest
import yaml
from click.testing import CliRunner

from whale.cli import main
from whale.reference import (
    add_composition,
    composition,
    gene_info_path,
    promoter_composition,
    write_gene_info,
)
from whale.regulation import bins, build, oe_strata, ols, two_lines, write

MASK = {"mask_id": "GCF_X.snpmask.v1", "sha256": "0" * 64, "cpgs_masked": 1}


# --------------------------------------------------------------------------- composition

def test_composition_counts_cpg_gc_and_oe():
    c = composition("ACGTNNCGGC")                 # non-N: ACGTCGGC, 8 bases; C=3, G=3, CpG=2
    assert c == {"promoter_cpgs": 2, "promoter_gc": 0.75, "promoter_cpg_oe": round(2 * 8 / 9, 4)}
    assert composition("AAAA")["promoter_cpg_oe"] is None and composition("")["promoter_gc"] is None


def test_promoter_composition_reads_bed_against_fasta(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">c1 desc\nAAAACG\ncgTT\n>c2\nGGGG\n")
    bed = tmp_path / "promoters.bed"
    bed.write_text("c1\t2\t8\tg1\t.\t+\nc2\t0\t4\tg2\t.\t-\n")
    comp = promoter_composition(fa, bed)
    assert comp["g1"]["promoter_cpgs"] == 2          # AACGCG, case folded
    assert comp["g2"]["promoter_cpg_oe"] is None     # no C
    rows = add_composition([{"gene_id": "g1"}, {"gene_id": "g3"}], comp)
    assert rows[1]["promoter_cpg_oe"] == "" and rows[0]["promoter_gc"] == comp["g1"]["promoter_gc"]


def test_gene_info_writes_composition_columns_only_when_present(tmp_path):
    base = {"gene_id": "g1", "symbol": "s", "description": "", "biotype": "protein_coding",
            "chrom": "c", "start": 0, "end": 9, "strand": "+"}
    out = tmp_path / "a.tsv.gz"
    def header():
        with gzip.open(out, "rt") as fh:
            return fh.readline().rstrip("\n").split("\t")

    write_gene_info([base], out)
    assert header()[-1] == "strand"
    write_gene_info(add_composition([base], {"g1": composition("CGCG")}), out)
    assert header()[-3:] == ["promoter_cpgs", "promoter_gc", "promoter_cpg_oe"]


# --------------------------------------------------------------------------- statistics

def test_bins_summarise_expression_per_methylation_bin():
    meth = np.array([0, 5, 15, 95, 100.0])
    expr = np.array([0, 2, 4, 1, 3.0])
    b = bins(meth, expr)
    assert [x["genes"] for x in b] == [2, 1, 0, 0, 0, 0, 0, 0, 0, 2]   # 100% falls in the last bin
    assert b[0]["median"] == 1.0 and b[0]["expressed"] == 0.5
    assert "median" not in b[2]


def test_ols_slope_and_se():
    x = np.arange(10.0)
    fit = ols(x, 2 * x + 1)
    assert fit["slope"] == pytest.approx(2) and fit["se"] == pytest.approx(0)
    assert ols(np.ones(5), np.arange(5.0)) is None


def _curve(f, n=4000, seed=1):
    rng = np.random.default_rng(seed)
    meth = rng.uniform(0, 100, n)
    return meth, f(meth) + rng.normal(0, 0.3, n)


def test_two_lines_finds_a_bell():
    meth, expr = _curve(lambda m: -((m - 60) / 30) ** 2)
    sh = two_lines(meth, expr, bins(meth, expr))
    assert sh["shape"] == "bell" and 50 <= sh["breakpoint"] <= 70
    assert sh["left"]["slope"] > 0 and sh["right"]["slope"] < 0


def test_two_lines_calls_a_rising_curve_increasing():
    meth, expr = _curve(lambda m: m / 20)
    assert two_lines(meth, expr, bins(meth, expr))["shape"] == "increasing"


def test_two_lines_needs_full_bins():
    meth, expr = np.array([1.0, 2, 3]), np.array([1.0, 2, 3])
    assert two_lines(meth, expr, bins(meth, expr))["shape"] == "too few genes"


def test_oe_strata_are_tertiles():
    s, cuts = oe_strata(np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, np.nan]))
    assert s.tolist() == [0, 0, 1, 1, 2, 2, -1] and len(cuts) == 2


# --------------------------------------------------------------------------- whole build

GENES = [f"g{i}" for i in range(1500)]   # >= MIN_BIN_GENES per 10% bin


def _gz(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)


def _tsv(path, rows):
    cols = list(rows[0])
    path.write_text("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in rows))


@pytest.fixture
def repo(tmp_path, repo_root, filled_study):
    """One study on main with gene tables, RNA-seq and a declared pairing; expression a bell of methylation."""
    for rel in ("registry", "schemas"):
        shutil.copytree(repo_root / rel, tmp_path / rel)
    for path in (tmp_path / "registry" / "studies").glob("[!_]*.yaml"):
        path.unlink()
    sid = "P2020_X_WGBS"
    s = copy.deepcopy(filled_study)
    s["study_id"], s["accessions"]["bioproject"] = sid, "PRJNA1"
    s["quality_flags"] = ["shared_biosample"]
    s["paired_rnaseq"] = {"relationship": "same_animals", "bioproject": "PRJNA2", "notes": None,
                          "match": [{"label": "ctrl", "methylation": {"trt": "C"}, "rnaseq": {"temp": "0"}},
                                    {"label": "heat", "methylation": {"trt": "H"}, "rnaseq": {"temp": "6"}}],
                          "match_note": "by treatment"}
    (tmp_path / "registry" / "studies" / f"{sid}.yaml").write_text(yaml.safe_dump(s))
    d = tmp_path / "data" / "studies" / sid
    d.mkdir(parents=True)
    (d / "study_summary.yaml").write_text(yaml.safe_dump({
        "study_id": sid, "part": None, "genome_assembly": "GCF_X", "chemistry": "wgbs",
        "snp_mask": MASK, "nextflow_run": "run_m"}))
    libs = ["M1", "M2", "M3", "M4", "M5"]
    _tsv(d / "samplesheet.tsv", [{"sample_id": lib, "sample_accession": "SHARED", "trt": t}
                                 for lib, t in zip(libs, "CCHHH", strict=True)])
    (d / "qc_summary.tsv").write_text("sample_id\tqc_pass\n" + "".join(
        f"{lib}\t{'false' if lib == 'M5' else 'true'}\n" for lib in libs))
    pct = np.linspace(0, 99, len(GENES))
    meth = np.rint(np.outer(pct, np.ones(len(libs)))).astype(int)
    _gz(d / "genes" / "gene_body.meth.tsv.gz", [["gene_id", *libs], *[[g, *r] for g, r in zip(GENES, meth, strict=True)]])
    _gz(d / "genes" / "promoter.meth.tsv.gz", [["gene_id", *libs], *[[g, *(r // 4)] for g, r in zip(GENES, meth, strict=True)]])
    for cls in ("gene_body", "promoter"):
        _gz(d / "genes" / f"{cls}.calls.tsv.gz", [["gene_id", *libs], *[[g, *[100] * 5] for g in GENES]])
        _gz(d / "genes" / f"{cls}.cpgs.tsv.gz", [["gene_id", *libs], *[[g, *[9] * 5] for g in GENES]])
    r = d / "rnaseq"
    r.mkdir()
    (r / "rnaseq_summary.yaml").write_text(yaml.safe_dump({"genome_assembly": "GCF_X", "nextflow_run": "run_r"}))
    rlibs = ["R1", "R2", "R3", "R4", "R5"]
    _tsv(r / "samplesheet.tsv", [{"sample_id": x, "temp": t} for x, t in zip(rlibs, ["0", "0", "6", "6", "24"], strict=True)])
    (r / "qc_summary.tsv").write_text("sample_id\tqc_pass\n" + "".join(f"{x}\ttrue\n" for x in rlibs))
    tpm = 2 ** (8 - ((pct - 60) / 25) ** 2) - 1
    _gz(r / "gene_tpm.tsv.gz", [["gene_id", *rlibs], *[[g, *[round(t, 3)] * 5] for g, t in zip(GENES, tpm, strict=True)]])
    info = [{"gene_id": g, "symbol": g.upper(), "description": "", "biotype": "protein_coding", "chrom": "c",
             "start": 0, "end": 9, "strand": "+"} for g in GENES]
    comp = {g: {"promoter_cpgs": 5, "promoter_gc": 0.4, "promoter_cpg_oe": 0.3 + i / 1500} for i, g in enumerate(GENES)}
    write_gene_info(add_composition(info, comp), gene_info_path(tmp_path, "GCF_X"))
    return tmp_path


def test_build_matches_groups_and_finds_the_bell(repo):
    data, tables = build(repo, now="2026-12-13T00:00:00Z")
    assert data["excluded"] == []
    s = data["studies"][0]
    ctrl, heat = s["groups"]
    assert (ctrl["methylation_libraries"], ctrl["rnaseq_libraries"]) == (2, 2)
    assert heat["methylation_libraries"] == 2                     # M5 failed QC
    assert s["rnaseq_unmatched"] == 1                             # R5, the 24 h library
    assert s["pooled"]["gene_body"]["shape"]["shape"] == "bell"
    assert [x["stratum"] for x in s["pooled"]["promoter"]] == ["low", "mid", "high"]
    assert len(s["samples"]) == 4 and {x["group"] for x in s["samples"]} == {"ctrl", "heat"}
    assert s["pairing_note"] == "by treatment"
    row = tables["P2020_X_WGBS"][0]
    assert row["symbol"] == "G0" and "ctrl.gene_body" in row and "all.expr" in row


def test_study_without_match_or_composition_is_left_out(repo):
    path = repo / "registry" / "studies" / "P2020_X_WGBS.yaml"
    s = yaml.safe_load(path.read_text())
    del s["paired_rnaseq"]["match"]
    path.write_text(yaml.safe_dump(s))
    data, _ = build(repo)
    assert data["studies"] == []
    assert data["excluded"] == [{"study_id": "P2020_X_WGBS", "reason": "no paired_rnaseq.match in its registration"}]


def test_gene_info_without_composition_is_reported(repo):
    write_gene_info([{"gene_id": "g0", "symbol": "", "description": "", "biotype": "", "chrom": "c",
                      "start": 0, "end": 1, "strand": "+"}], gene_info_path(repo, "GCF_X"))
    data, _ = build(repo)
    assert "build-gene-info" in data["excluded"][0]["reason"]


def test_write_and_cli(repo, monkeypatch):
    data, tables = build(repo)
    out = write(data, tables, repo / "out")
    assert json.loads(out.read_text())["tables"] == ["tables/regulation.P2020_X_WGBS.tsv.gz"]
    assert (repo / "out" / "tables" / "regulation.P2020_X_WGBS.tsv.gz").exists()
    monkeypatch.chdir(repo)
    res = CliRunner().invoke(main, ["build-regulation", "--out", str(repo / "site_out")])
    assert res.exit_code == 0, res.output
    assert "bell" in res.output and (repo / "site_out" / "regulation.json").exists()
