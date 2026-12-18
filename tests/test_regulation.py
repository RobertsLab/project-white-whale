"""Tests for `whale build-regulation` (src/whale/regulation.py) and promoter composition. No network
access: the transcript matrix is "fetched" from a file:// URL."""
from __future__ import annotations

import copy
import gzip
import json
import shutil

import numpy as np
import pytest
import yaml
from click.testing import CliRunner

from whale.checksums import sha256_file
from whale.cli import main
from whale.reference import (
    add_composition,
    composition,
    gene_info_path,
    promoter_composition,
    tx2gene_path,
    write_gene_info,
    write_tx2gene,
)
from whale.regulation import (
    _cells,
    _dss_tables,
    adjusted_noise,
    bins,
    build,
    cochange,
    fisher_exact,
    isoform_entropy,
    oe_strata,
    ols,
    opportunity_test,
    partial_spearman,
    plasticity_test,
    pooled_cochange,
    random_effects,
    two_lines,
    write,
)
from whale.rnaseq_differential import RnaseqDifferentialError, plan, write_inputs, write_summary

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


def test_isoform_entropy_is_zero_for_one_dominant_isoform_and_one_for_equal_shares():
    # gene 0: two isoforms, all in one (lib A) / equal (lib B); gene 1: one isoform; gene 2: too low
    tx = np.array([[10.0, 5], [0, 5], [7, 7], [0.2, 0.2], [0.3, 0.3]])
    h, k = isoform_entropy(tx, np.array([0, 0, 1, 2, 2]), 3)
    assert k.tolist() == [2, 1, 2]
    assert h[0].tolist() == pytest.approx([0.0, 1.0])
    assert np.isnan(h[1]).all() and np.isnan(h[2]).all()


def test_adjusted_noise_is_relative_to_genes_of_similar_mean():
    rng = np.random.default_rng(3)
    mean = np.exp(rng.uniform(1, 6, 3000))
    sd = np.where(np.arange(3000) % 2 == 0, 0.6, 0.15)      # even genes noisier at every mean
    tpm = mean[:, None] * np.exp(rng.normal(0, 1, (3000, 8)) * sd[:, None])
    z = adjusted_noise(tpm)
    assert np.nanmedian(z[::2]) > 0 > np.nanmedian(z[1::2])
    assert np.isnan(adjusted_noise(tpm[:, :2])).all()        # fewer than MIN_REPLICATES libraries


def test_partial_spearman_removes_a_shared_driver():
    rng = np.random.default_rng(4)
    driver = rng.normal(size=5000)
    x, y = driver + rng.normal(0, 0.5, 5000), driver + rng.normal(0, 0.5, 5000)
    r, n = partial_spearman(x, y, [driver])
    assert n == 5000 and abs(r) < 0.05


def test_opportunity_test_supports_less_methylation_more_noise():
    rng = np.random.default_rng(5)
    meth = rng.uniform(0, 100, 4000)
    expr = rng.uniform(0, 8, 4000)
    t = opportunity_test(meth, -meth / 50 + rng.normal(0, 0.5, 4000), expr)
    assert t["verdict"] == "supported" and t["partial_rho"] < -0.5
    assert [b["stratum"] for b in t["by_expression"]] == ["low", "mid", "high"]
    assert opportunity_test(meth, rng.normal(size=4000), expr)["verdict"] == "no association"
    assert opportunity_test(meth[:10], meth[:10], expr[:10])["verdict"] == "too few genes"


def test_cells_split_libraries_by_replicate_columns():
    sheet = [{"sample_id": "a", "isolate": "X"}, {"sample_id": "b", "isolate": "Y"}, {"sample_id": "c", "isolate": "X"}]
    assert _cells(sheet, ["a", "b", "c"], ["isolate"]) == [["a", "c"], ["b"]]
    assert _cells(sheet, ["a", "b", "c"], []) == [["a", "b", "c"]]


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
    rlibs = [f"R{i}" for i in range(1, 10)]
    temps = ["0"] * 4 + ["6"] * 4 + ["24"]
    _tsv(r / "samplesheet.tsv", [{"sample_id": x, "temp": t} for x, t in zip(rlibs, temps, strict=True)])
    (r / "qc_summary.tsv").write_text("sample_id\tqc_pass\n" + "".join(f"{x}\ttrue\n" for x in rlibs))
    base = 2 ** (8 - ((pct - 60) / 25) ** 2) + 1
    rng = np.random.default_rng(7)
    sd = 0.8 - 0.7 * pct / 100                           # less methylated genes vary more between libraries
    tpm = base[:, None] * np.exp(rng.normal(0, 1, (len(GENES), len(rlibs))) * sd[:, None])
    _gz(r / "gene_tpm.tsv.gz", [["gene_id", *rlibs], *[[g, *np.round(t, 3)] for g, t in zip(GENES, tpm, strict=True)]])
    # two isoforms on every even gene, sharing at random: no relation to methylation
    txs, t2g, txrows = [], [], []
    for i, g in enumerate(GENES):
        shares = [1.0] if i % 2 else [rng.uniform(0.1, 0.9)]
        shares = shares if i % 2 else [shares[0], 1 - shares[0]]
        for j, f in enumerate(shares):
            txs.append(f"{g}.t{j}")
            t2g.append((f"{g}.t{j}", g))
            txrows.append([f"{g}.t{j}", *np.round(tpm[i] * f, 4)])
    write_tx2gene(t2g, tx2gene_path(tmp_path, "GCF_X"))
    host = tmp_path / "host"
    _gz(host / "transcript_tpm.tsv.gz", [["transcript_id", *rlibs], *txrows])
    (r / "rnaseq_manifest.tsv").write_text(
        "sample_id\tfile\tbytes\tsha256\turl\n"
        f"_study\ttranscript_tpm.tsv.gz\t1\t{sha256_file(host / 'transcript_tpm.tsv.gz')}\t"
        f"{(host / 'transcript_tpm.tsv.gz').as_uri()}\n")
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
    assert (ctrl["methylation_libraries"], ctrl["rnaseq_libraries"]) == (2, 4)
    assert heat["methylation_libraries"] == 2                     # M5 failed QC
    assert s["rnaseq_unmatched"] == 1                             # R9, the 24 h library
    assert s["pooled"]["gene_body"]["shape"]["shape"] == "bell"
    assert [x["stratum"] for x in s["pooled"]["promoter"]] == ["low", "mid", "high"]
    assert len(s["samples"]) == 4 and {x["group"] for x in s["samples"]} == {"ctrl", "heat"}
    assert s["pairing_note"] == "by treatment"
    row = tables["P2020_X_WGBS"][0]
    assert row["symbol"] == "G0" and "ctrl.gene_body" in row and "all.expr" in row


def test_opportunity_noise_found_and_isoforms_unavailable_offline(repo):
    data, tables = build(repo)                                    # no cache_dir: nothing fetched
    s = data["studies"][0]
    assert "offline" in s["opportunity"]["isoforms"] and s["opportunity"]["noise"] == ""
    op = s["pooled"]["opportunity"]
    assert op["isoforms"] is None
    assert op["noise"]["verdict"] == "supported" and op["noise"]["partial_rho"] < 0
    assert all(g["opportunity"]["noise"]["verdict"] == "supported" for g in s["groups"])
    assert all(x["noise_partial_rho"] < 0 for x in s["samples"])
    assert "all.noise" in tables["P2020_X_WGBS"][0] and "all.isoform_entropy" not in tables["P2020_X_WGBS"][0]


def test_opportunity_isoforms_from_the_fetched_matrix(repo, tmp_path):
    cache = tmp_path / "cache"
    data, tables = build(repo, cache_dir=cache)
    s = data["studies"][0]
    assert s["opportunity"]["isoforms"] == "" and s["opportunity"]["multi_isoform_genes"] == 750
    iso = s["pooled"]["opportunity"]["isoforms"]
    assert iso["genes"] == 750 and iso["verdict"] == "no association"   # shares drawn at random
    assert (cache / "P2020_X_WGBS.transcript_tpm.tsv.gz").exists()
    assert tables["P2020_X_WGBS"][0]["isoforms"] == 2 and tables["P2020_X_WGBS"][1]["isoforms"] == 1
    build(repo, cache_dir=cache)                                   # cached copy reused


def test_transcripts_failing_their_checksum_are_not_used(repo, tmp_path):
    (repo / "host" / "transcript_tpm.tsv.gz").write_bytes(b"tampered")
    data, _ = build(repo, cache_dir=tmp_path / "cache")
    assert "SHA-256" in data["studies"][0]["opportunity"]["isoforms"]


def test_replicates_within_splits_noise_cells(repo):
    path = repo / "registry" / "studies" / "P2020_X_WGBS.yaml"
    s = yaml.safe_load(path.read_text())
    s["paired_rnaseq"]["replicates_within"] = ["temp"]
    path.write_text(yaml.safe_dump(s))
    data, _ = build(repo)
    assert [g["noise_cells"] for g in data["studies"][0]["groups"]] == [[4], [4]]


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
    res = CliRunner().invoke(main, ["build-regulation", "--out", str(repo / "site_out"),
                                    "--cache", str(repo / "cache")])
    assert res.exit_code == 0, res.output
    assert "bell" in res.output and (repo / "site_out" / "regulation.json").exists()


# --------------------------------------------------------------------------- change under a contrast

def test_fisher_exact_matches_r():
    # fisher.test(matrix(c(1, 11, 9, 3), 2)) in R: p = 0.002759
    assert fisher_exact(1, 9, 11, 3) == pytest.approx(0.002759, abs=1e-6)
    assert fisher_exact(0, 38, 481, 22668) == pytest.approx(1.0)


def test_random_effects_pools_identical_studies_without_heterogeneity():
    r = random_effects([0.5, 0.5, 0.5], [0.2, 0.3, 0.25])
    assert r["studies"] == 3 and r["i2"] == 0.0 and r["odds_ratio"] == pytest.approx(np.exp(0.5), abs=1e-3)
    het = random_effects([-1.0, 0.0, 1.5], [0.1, 0.1, 0.1])
    assert het["i2"] > 0.9 and het["tau2"] > 0


def test_cochange_finds_enrichment_and_directions():
    n = 2000
    rng = np.random.default_rng(3)
    mdiff, lfc = rng.normal(0, 1, n), rng.normal(0, 1, n)
    mfdr, rfdr = np.full(n, 0.9), np.full(n, 0.9)
    mfdr[:40], rfdr[:30] = 0.01, 0.01                  # 30 of 40 DMGs are DEGs
    rfdr[100:130] = 0.01
    mdiff[:30], lfc[:30] = 5.0, -2.0                   # hypermethylated and down
    t = cochange(mdiff, mfdr, mdiff, lfc, rfdr, lfc)
    assert t["table"] == [[30, 10], [30, 1930]] and t["verdict"] == "enriched" and t["odds_ratio"] > 50
    assert t["directions"] == {"hyper_up": 0, "hyper_down": 30, "hypo_up": 0, "hypo_down": 0}
    none = cochange(mdiff, np.full(n, 0.9), mdiff, lfc, rfdr, lfc)
    assert none["dm"] == 0 and none["verdict"] == "no enrichment"
    assert none["odds_ratio"] is None and none["ci"] is None and none["log_or"] is None


def test_cochange_gives_no_odds_ratio_for_an_empty_overlap_with_under_one_expected():
    # FALLET2022 F1 juveniles: 0 of 13 DMGs among 45 DEGs in 23,768 genes, 0.02 expected.
    # Adding 0.5 to each cell would give an odds ratio of 19 with a 95% CI of 1.1-330.
    n = 23768
    mfdr, rfdr = np.full(n, 0.9), np.full(n, 0.9)
    mfdr[:13], rfdr[13:58] = 0.01, 0.01
    x = np.zeros(n)
    t = cochange(x, mfdr, x, x, rfdr, x)
    assert t["table"] == [[0, 13], [45, n - 58]] and t["expected_both"] == 0.02
    assert t["odds_ratio"] is None and t["ci"] is None and t["odds_ratio_note"]
    assert t["p"] == 1.0 and t["verdict"] == "no enrichment"
    # an empty overlap where several are expected is still estimated (a depletion)
    mfdr, rfdr = np.full(n, 0.9), np.full(n, 0.9)
    mfdr[:400], rfdr[400:1400] = 0.01, 0.01
    d = cochange(x, mfdr, x, x, rfdr, x)
    assert d["table"][0][0] == 0 and d["expected_both"] > 1 and d["odds_ratio"] < 0.1


def test_pooled_cochange_skips_tables_without_an_odds_ratio():
    def study(sid, log_or):
        t = {"log_or": log_or, "log_or_se": None if log_or is None else 0.3}
        return {"study_id": sid, "change": {"contrasts": [{"contrast_id": "c", "cochange": {"gene_body": t, "promoter": t}}]}}
    out = pooled_cochange([study("A", 0.5), study("B", 0.4), study("C", None)])
    assert out["gene_body"]["studies"] == 2 and "reason" in out["gene_body"]
    out = pooled_cochange([study("A", 0.5), study("B", 0.4), study("C", None), study("D", 0.6)])
    assert out["gene_body"]["studies"] == 3


def test_plasticity_test_supports_larger_change_in_less_methylated_genes():
    rng = np.random.default_rng(5)
    meth = rng.uniform(0, 90, 3000)
    expr = rng.normal(5, 1, 3000)
    lfc = rng.normal(0, 1, 3000) * (1.2 - meth / 100)
    base = np.full(3000, 100.0)
    base[:100] = 5.0                                    # under PLASTIC_MIN_MEAN: left out
    de = np.where(abs(lfc) > 1, 0.01, 0.5)
    t = plasticity_test(meth, base, lfc, lfc / 2, expr, noise=rng.normal(0, 1, 3000), de=de)
    assert t["verdict"] == "supported" and t["genes"] == 2900
    assert t["shrunk"]["partial_rho"] < 0 and t["with_noise"]["partial_rho"] < 0
    assert t["de_share"][0]["share"] > t["de_share"][8]["share"]


def _rnaseq_inputs(repo):
    """Gene counts and lengths for the fixture's RNA-seq libraries."""
    r = repo / "data" / "studies" / "P2020_X_WGBS" / "rnaseq"
    libs = [f"R{i}" for i in range(1, 10)]
    _gz(r / "gene_counts.tsv.gz", [["gene_id", *libs], *[[g, *[100] * 9] for g in GENES]])
    _gz(r / "gene_length.tsv.gz", [["gene_id", *libs], *[[g, *[1500] * 9] for g in GENES]])
    return r


def test_rnaseq_differential_plan_follows_the_pairing(repo):
    _rnaseq_inputs(repo)
    p = plan(repo, "P2020_X_WGBS")
    assert p["formula"] == "~ group" and len(p["design"]) == 8          # R9 (24 h) is in no group
    (c,) = p["contrasts"]
    assert (c["contrast_id"], c["methylation_coef"], c["label"], c["reference_label"]) == ("heatH", "heatH", "heat", "ctrl")
    # a replicates_within column that only restates the group is not a covariate
    path = repo / "registry" / "studies" / "P2020_X_WGBS.yaml"
    s = yaml.safe_load(path.read_text())
    s["paired_rnaseq"]["replicates_within"] = ["temp"]
    path.write_text(yaml.safe_dump(s))
    assert plan(repo, "P2020_X_WGBS")["formula"] == "~ group"


def test_rnaseq_differential_needs_counts(repo):
    with pytest.raises(RnaseqDifferentialError, match="gene_counts"):
        plan(repo, "P2020_X_WGBS")


def _differential(repo, *, dss=True):
    """Fake DESeq2 and DSS outputs: |log2FC| falls with methylation; g0-g19 change on both sides."""
    r = _rnaseq_inputs(repo)
    p = plan(repo, "P2020_X_WGBS")
    dest = r / "differential"
    write_inputs(p, dest)
    pct = np.linspace(0, 99, len(GENES))
    rng = np.random.default_rng(11)
    lfc = rng.normal(0, 1, len(GENES)) * (1.5 - pct / 100)
    fdr = np.where(np.arange(len(GENES)) < 20, 0.001, 0.5)
    fdr[500:560] = 0.001
    _gz(dest / "heatH.tsv.gz", [["gene_id", "base_mean", "log2fc", "lfc_se", "stat", "p", "fdr", "log2fc_shrunk"],
                                *[[g, 200, round(lfc[i], 4), 0.2, round(lfc[i] / 0.2, 3), fdr[i], fdr[i],
                                   round(lfc[i] / 2, 4)] for i, g in enumerate(GENES)]])
    (dest / "run_info.tsv").write_text("key\tvalue\ndeseq2_version\t1.50.2\nmin_count_libs\t3\n")
    write_summary(p, dest, today="2026-12-14")
    if dss:
        m = repo / "data" / "studies" / "P2020_X_WGBS" / "differential"
        m.mkdir(parents=True, exist_ok=True)
        jobs = [{"job_id": "main", "model": "main", "stratum": None,
                 "all_units": {"regions": {"gene_body": {"tests": {"heatH": {}}}}}}]
        (m / "summary.yaml").write_text(yaml.safe_dump({"jobs": jobs}))
        mfdr = np.where(np.arange(len(GENES)) < 25, 0.001, 0.6)
        for region in ("gene_body", "promoter"):
            _gz(m / f"main.{region}.tsv.gz", [["gene_id", "diff_heatH", "stat_heatH", "fdr_heatH"],
                                             *[[g, -12.0 if i < 25 else 0.5, -4.0 if i < 25 else 0.2, mfdr[i]]
                                               for i, g in enumerate(GENES)]])


def test_change_reports_cochange_and_plasticity(repo):
    _differential(repo)
    data, tables = build(repo)
    ch = data["studies"][0]["change"]
    assert ch["reason"] == "" and ch["reference"] == "ctrl"
    (c,) = ch["contrasts"]
    assert c["methylation_job"] == "main" and c["rnaseq"]["fdr_lt_0.05"] == 80
    gb = c["cochange"]["gene_body"]
    assert gb["table"][0] == [20, 5] and gb["verdict"] == "enriched"
    assert gb["directions"]["hypo_up"] + gb["directions"]["hypo_down"] == 20
    assert c["plasticity"]["verdict"] == "supported" and "with_noise" in c["plasticity"]
    assert data["cochange_pooled"]["gene_body"] == {"studies": 1, "reason": "needs at least 3 studies"}
    row = tables["P2020_X_WGBS"][0]
    assert {"heatH.log2fc", "heatH.expr_fdr", "heatH.gene_body_diff", "heatH.promoter_fdr"} <= set(row)
    assert any("differentially methylated genes" in h for h in data["headline"])


def test_change_without_differential_results(repo):
    data, _ = build(repo)
    assert "rnaseq-differential" in data["studies"][0]["change"]["reason"]
    _differential(repo, dss=False)
    data, _ = build(repo)
    (c,) = data["studies"][0]["change"]["contrasts"]
    assert c["cochange"] is None and "whale differential" in c["cochange_reason"]
    assert c["plasticity"]["verdict"] == "supported"


def test_rnaseq_differential_cli_plan(repo, monkeypatch):
    _rnaseq_inputs(repo)
    monkeypatch.chdir(repo)
    res = CliRunner().invoke(main, ["rnaseq-differential", "--study", "P2020_X_WGBS", "--plan"])
    assert res.exit_code == 0, res.output
    assert "heatH: heat vs ctrl (methylation: heatH)" in res.output


# --------------------------------------------------------------------------- comparison sets and pools

def _fallet_like(repo, *, with_differential=False):
    """FALLET2022-shaped RNA-seq: larval pools sequenced as two libraries each (one BioSample), juvenile
    pools one library each from two families; one comparison set per stage, UV against exposed."""
    sid = "P2020_X_WGBS"
    path = repo / "registry" / "studies" / f"{sid}.yaml"
    s = yaml.safe_load(path.read_text())
    s["quality_flags"] = []
    s["paired_rnaseq"]["match"] = [
        {"label": "larvae UV", "set": "larvae", "methylation": {"trt": "C"}, "rnaseq": {"stage": "L", "src": "UV"}},
        {"label": "larvae exposed", "set": "larvae", "methylation": {"trt": "H"}, "rnaseq": {"stage": "L", "src": "Ex"}},
        {"label": "juveniles UV", "set": "juveniles", "methylation": {"trt": "C"}, "rnaseq": {"stage": "J", "src": "UV"}},
        {"label": "juveniles exposed", "set": "juveniles", "methylation": {"trt": "H"}, "rnaseq": {"stage": "J", "src": "Ex"}},
    ]
    s["paired_rnaseq"]["replicates_within"] = ["isolate"]
    path.write_text(yaml.safe_dump(s))
    r = repo / "data" / "studies" / sid / "rnaseq"
    rows = []
    for src in ("UV", "Ex"):
        for pool in range(3):                                   # 3 larval pools, 2 libraries each, one family
            for lib in "ab":
                rows.append({"sample_id": f"L{src}{pool}{lib}", "sample_accession": f"SAM_L{src}{pool}",
                             "stage": "L", "src": src, "isolate": "F32"})
        for pool, fam in enumerate(["F11", "F32", "F11", "F32"]):   # 4 juvenile pools, both families
            rows.append({"sample_id": f"J{src}{pool}", "sample_accession": f"SAM_J{src}{pool}",
                         "stage": "J", "src": src, "isolate": fam})
    _tsv(r / "samplesheet.tsv", rows)
    libs = [x["sample_id"] for x in rows]
    (r / "qc_summary.tsv").write_text("sample_id\tqc_pass\n" + "".join(f"{x}\ttrue\n" for x in libs))
    _gz(r / "gene_counts.tsv.gz", [["gene_id", *libs], *[[g, *[100] * len(libs)] for g in GENES]])
    _gz(r / "gene_length.tsv.gz", [["gene_id", *libs], *[[g, *[1500] * len(libs)] for g in GENES]])
    pct = np.linspace(0, 99, len(GENES))
    base = 2 ** (8 - ((pct - 60) / 25) ** 2) + 1
    rng = np.random.default_rng(5)
    tpm = base[:, None] * np.exp(rng.normal(0, 1, (len(GENES), len(libs))) * (0.8 - 0.7 * pct / 100)[:, None])
    _gz(r / "gene_tpm.tsv.gz", [["gene_id", *libs], *[[g, *np.round(t, 3)] for g, t in zip(GENES, tpm, strict=True)]])
    (r / "rnaseq_manifest.tsv").unlink()
    if with_differential:
        p = plan(repo, sid)
        dest = r / "differential"
        write_inputs(p, dest)
        for c in p["contrasts"]:
            _gz(dest / f"{c['contrast_id']}.tsv.gz",
                [["gene_id", "base_mean", "log2fc", "lfc_se", "stat", "p", "fdr", "log2fc_shrunk"],
                 *[[g, 200, 0.1, 0.2, 0.5, 0.6, 0.6, 0.05] for g in GENES]])
        (dest / "run_info.tsv").write_text("key\tvalue\ndeseq2_version\t1.50.2\nmin_count_libs\t3\n")
        write_summary(p, dest, today="2026-12-14")
    return r


def test_rnaseq_differential_plan_with_sets_and_pooled_libraries(repo):
    r = _fallet_like(repo)
    p = plan(repo, "P2020_X_WGBS")
    assert p["libraries"] == 20 and len(p["design"]) == 14               # 12 larval libraries are 6 pools
    pool = next(x for x in p["design"] if x["library"] == "SAM_LUV0")
    assert pool["libraries"] == "LUV0a,LUV0b" and pool["set"] == "larvae"
    # isolate varies within the juvenile groups only, so only the juvenile model has it
    assert p["formula"] == "per set" and p["covariates"] == ["isolate"]
    larvae, juveniles = p["contrasts"]
    assert (larvae["contrast_id"], larvae["formula"], larvae["reference_group"], larvae["group"]) == \
        ("larvae.heatH", "~ group", "g0", "g1")
    assert (juveniles["contrast_id"], juveniles["formula"], juveniles["reference_group"], juveniles["group"]) == \
        ("juveniles.heatH", "~ isolate + group", "g2", "g3")
    assert (larvae["samples"], larvae["libraries"]) == (3, 6) and larvae["methylation_coef"] == "heatH"
    dest = r / "differential"
    write_inputs(p, dest)
    design = (dest / "design.tsv").read_text().splitlines()
    assert design[0].split("\t") == ["library", "libraries", "set", "isolate", "group"]
    assert "SAM_LUV0\tLUV0a,LUV0b\tlarvae\t\tg0" in design
    contrasts = (dest / "contrasts.tsv").read_text().splitlines()
    assert contrasts[2].split("\t")[:4] == ["juveniles.heatH", "juveniles", "g3", "g2"]


def test_rnaseq_differential_set_with_one_group_is_refused(repo):
    _fallet_like(repo)
    path = repo / "registry" / "studies" / "P2020_X_WGBS.yaml"
    s = yaml.safe_load(path.read_text())
    s["paired_rnaseq"]["match"][3]["set"] = "juveniles exposed"
    path.write_text(yaml.safe_dump(s))
    with pytest.raises(RnaseqDifferentialError, match="set 'juveniles' needs at least two groups"):
        plan(repo, "P2020_X_WGBS")


def test_rnaseq_differential_a_shared_biosample_study_keeps_libraries_apart(repo):
    _fallet_like(repo)
    path = repo / "registry" / "studies" / "P2020_X_WGBS.yaml"
    s = yaml.safe_load(path.read_text())
    s["quality_flags"] = ["shared_biosample"]
    path.write_text(yaml.safe_dump(s))
    assert len(plan(repo, "P2020_X_WGBS")["design"]) == 20


def test_regulation_with_sets_uses_each_sets_reference_and_counts_pools_once(repo):
    _fallet_like(repo, with_differential=True)
    data, _ = build(repo)
    s = data["studies"][0]
    lu, le, ju, je = s["groups"]
    assert (lu["set"], lu["rnaseq_libraries"], lu["rnaseq_samples"]) == ("larvae", 6, 3)
    assert (ju["rnaseq_libraries"], ju["rnaseq_samples"]) == (4, 4)
    # noise is between pools: the larval cell has 3 samples, the juvenile groups split by family into 2 + 2
    assert lu["noise_cells"] == [3] and lu["opportunity"]["noise"] is not None
    assert ju["opportunity"]["noise"] is None
    ch = s["change"]
    assert [(c["contrast_id"], c["set"], c["reference"]) for c in ch["contrasts"]] == \
        [("larvae.heatH", "larvae", "larvae UV"), ("juveniles.heatH", "juveniles", "juveniles UV")]
    assert all("plasticity" in c for c in ch["contrasts"])


def test_regulation_skips_a_contrast_whose_reference_has_no_libraries(repo):
    r = _fallet_like(repo, with_differential=True)
    qc = (r / "qc_summary.tsv").read_text().splitlines()
    (r / "qc_summary.tsv").write_text("\n".join(x.replace("true", "false") if x.startswith("JUV") else x
                                                for x in qc) + "\n")
    data, _ = build(repo)
    larvae, juveniles = data["studies"][0]["change"]["contrasts"]
    assert "plasticity" in larvae
    assert juveniles["skipped"].startswith("the reference group of its set")


def test_cochange_uses_the_dss_stratum_that_holds_the_set(tmp_path):
    def job(job_id, model, stratum, coef="exposureEx"):
        return {"job_id": job_id, "model": model, "stratum": stratum,
                "all_units": {"regions": {"gene_body": {"tests": {coef: {}}}}}}
    d = tmp_path / "S"
    (d / "differential").mkdir(parents=True)
    (d / "differential" / "summary.yaml").write_text(yaml.safe_dump({"jobs": [
        job("main", "main", None),
        job("exposure.L", "exposure", "stage=L"),
        job("exposure.L.F1", "exposure", "stage=L,gen=F1"),
        job("exposure.J", "exposure", "stage=J"),
        job("other", "other", "stage=L", coef="genF2"),
    ]}))
    cols = {"stage": "dev_stage", "gen": "generation"}
    larvae_f1 = {"dev_stage": "L", "generation": "F1", "src": "UV"}
    assert _dss_tables(d, "exposureEx", larvae_f1, cols) == ("exposure.L.F1", "stage=L,gen=F1", "")   # most specific
    assert _dss_tables(d, "exposureEx", {"dev_stage": "J", "generation": "F2"}, cols)[:2] == ("exposure.J", "stage=J")
    assert _dss_tables(d, "exposureEx", {"src": "UV"}, cols)[:2] == ("main", "")   # no stratum holds it
    assert _dss_tables(d, "exposureEx")[:2] == ("main", "")
    assert _dss_tables(d, "genF2", larvae_f1, cols)[0] == "other"
    assert _dss_tables(d, "missing")[2] == "no differential-methylation job tests missing"
