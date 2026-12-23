"""Tests: (1) the per-gene summary reproduces the paper's tables exactly;
(2) predictions reproduce the published PAFTOL validation probabilities."""
import csv
import glob
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from a353ploidy.features import summarise_gene_table, read_gene_table, sample_features  # noqa: E402
from a353ploidy.predict import predict_proba, classify  # noqa: E402

FX = os.path.join(HERE, "fixtures")


def test_gene_table_matches_paper_pipeline():
    rows = summarise_gene_table(*(os.path.join(FX, f) for f in ("ref.fa", "calls.vcf", "depth.txt", "flags.txt")))
    expected = {r["gene"]: r for r in read_gene_table(os.path.join(FX, "expected.het.tsv"))}
    assert len(rows) == len(expected) == 12
    for r in rows:
        e = expected[r["gene"]]
        for k in ("length", "het_sites", "pct_het", "mean_depth", "paralog_flag"):
            assert str(r[k]) == e[k], (r["gene"], k, r[k], e[k])


def test_predictions_match_published_validation():
    exp = {r["run"]: r for r in csv.DictReader(open(os.path.join(ROOT, "examples", "expected_predictions.tsv")), delimiter="\t")}
    tables = sorted(glob.glob(os.path.join(ROOT, "examples", "het_tables", "*.het.tsv")))
    assert len(tables) == len(exp) == 6
    for t in tables:
        run = os.path.basename(t).split(".")[0]
        p = predict_proba(sample_features(read_gene_table(t)))
        assert math.isclose(p, float(exp[run]["expected_p_polyploid"]), abs_tol=1e-6), (run, p)
        is_poly = int(exp[run]["ploidy_level"]) >= 3
        assert (p >= 0.5) == is_poly


def test_classify_thresholds():
    assert classify(0.1) == "diploid" and classify(0.5) == "uncertain" and classify(0.9) == "polyploid"


def test_cli_predict(tmp_path=None):
    out = os.path.join(HERE, "_cli_out.tsv")
    tables = sorted(glob.glob(os.path.join(ROOT, "examples", "het_tables", "*.het.tsv")))
    subprocess.run([sys.executable, "-m", "a353ploidy.cli", "predict", *tables, "-o", out], check=True, cwd=ROOT)
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    os.remove(out)
    assert len(rows) == 6 and all(r["call"] in ("diploid", "uncertain", "polyploid") for r in rows)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
