"""Command-line interface: a353ploidy {call,predict,run,info}."""
import argparse
import os
import sys

from . import __version__
from .features import read_gene_table, sample_features
from .predict import load_model, predict_proba, classify, warnings_for

OUT_COLS = ["sample", "genes_recovered", "n_paralog_genes", "mean_depth", "locus_het_noparalog",
            "allele_div_noparalog", "par_rate", "p_polyploid", "call", "warnings"]


def _sample_name(path):
    b = os.path.basename(path)
    return b[:-len(".het.tsv")] if b.endswith(".het.tsv") else os.path.splitext(b)[0]


def predict_tables(paths, out=None, min_genes=100):
    model = load_model()
    fh = open(out, "w") if out else sys.stdout
    fh.write("\t".join(OUT_COLS) + "\n")
    for p in paths:
        f = sample_features(read_gene_table(p))
        prob = predict_proba(f, model)
        w = warnings_for(f, model, min_genes)
        call = classify(prob, model) if f["genes_recovered"] >= min_genes else "not_scored"
        vals = [_sample_name(p), f["genes_recovered"], f["n_paralog_genes"], f"{f['mean_depth']:.1f}",
                f"{f['locus_het_noparalog']:.2f}", f"{f['allele_div_noparalog']:.4f}", f"{f['par_rate']:.4f}",
                f"{prob:.4f}", call, ";".join(w) or "none"]
        fh.write("\t".join(map(str, vals)) + "\n")
    if out:
        fh.close()


def main(argv=None):
    ap = argparse.ArgumentParser(prog="a353ploidy", description="Screen Angiosperms353 samples for polyploidy.")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("call", help="map reads to a sample's HybPiper genes and write a per-gene heterozygosity table")
    c.add_argument("-s", "--sample", required=True, help="HybPiper sample name (directory name)")
    c.add_argument("-1", "--reads1", required=True, help="trimmed forward reads (FASTQ, may be gzipped)")
    c.add_argument("-2", "--reads2", required=True, help="trimmed reverse reads")
    c.add_argument("-d", "--hybpiper-dir", required=True, help="directory containing the HybPiper sample folder")
    c.add_argument("-o", "--outdir", default=".")
    c.add_argument("-t", "--threads", type=int, default=2)
    c.add_argument("--keep", action="store_true", help="keep BAM and index files")

    p = sub.add_parser("predict", help="predict ploidy class from one or more per-gene tables (*.het.tsv)")
    p.add_argument("tables", nargs="+")
    p.add_argument("-o", "--out", help="output TSV (default: stdout)")
    p.add_argument("--min-genes", type=int, default=100)

    r = sub.add_parser("run", help="call + predict for one sample")
    r.add_argument("-s", "--sample", required=True)
    r.add_argument("-1", "--reads1", required=True)
    r.add_argument("-2", "--reads2", required=True)
    r.add_argument("-d", "--hybpiper-dir", required=True)
    r.add_argument("-o", "--outdir", default=".")
    r.add_argument("-t", "--threads", type=int, default=2)
    r.add_argument("--keep", action="store_true")
    r.add_argument("--min-genes", type=int, default=100)

    sub.add_parser("info", help="print model summary")
    a = ap.parse_args(argv)

    if a.cmd in ("call", "run"):
        from .call import call_sample
        table = call_sample(a.sample, a.reads1, a.reads2, a.hybpiper_dir, a.outdir, a.threads, a.keep)
        print(f"wrote {table}", file=sys.stderr)
        if a.cmd == "run":
            predict_tables([table], os.path.join(a.outdir, f"{a.sample}.ploidy.tsv"), a.min_genes)
            with open(os.path.join(a.outdir, f"{a.sample}.ploidy.tsv")) as fh:
                sys.stdout.write(fh.read())
    elif a.cmd == "predict":
        predict_tables(a.tables, a.out, a.min_genes)
    elif a.cmd == "info":
        m = load_model()
        print(f"A353ploidy {__version__} - {m['name']}")
        print(f"Training: {m['training']['n']} species ({m['training']['n_polyploid']} polyploid, "
              f"{m['training']['n_families']} families); {m['training']['source']}")
        print(f"Performance: family-held-out AUC {m['performance']['family_held_out_cv_auc']}; "
              f"independent PAFTOL AUC {m['performance']['paftol_independent_auc']} "
              f"(n = {m['performance']['paftol_n']}, accuracy {m['performance']['paftol_accuracy']})")
        print("Calls: P <= {diploid_max} diploid; P >= {polyploid_min} polyploid; otherwise uncertain".format(**m["thresholds"]))
        for f, b in zip(m["features"], m["coef"]):
            print(f"  {f:24s} coef {b:+.3f}")


if __name__ == "__main__":
    main()
