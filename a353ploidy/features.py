"""Per-gene heterozygosity tables and per-sample features.

The per-gene summary reproduces exactly the procedure used in the paper:
a site counts as heterozygous if it is a biallelic or multiallelic SNP called
heterozygous by BCFtools, with summed allele depth >= MIN_DP and a
second-allele fraction >= MIN_AF. Per-gene pct_het is the number of such
sites divided by the number of positions with depth >= MIN_DP, times 100.
"""
import collections
import csv
import math
import statistics

MIN_AF = 0.15
MIN_DP = 10
HEADER = ["gene", "length", "het_sites", "pct_het", "mean_depth", "paralog_flag"]


def summarise_gene_table(ref_fa, calls_vcf, depth_txt, flags_txt, min_af=MIN_AF, min_dp=MIN_DP):
    """Return a list of per-gene rows (dicts) from the mapping/calling outputs."""
    lengths, cur = {}, None
    with open(ref_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip()
                lengths[cur] = 0
            elif cur is not None:
                lengths[cur] += len(line.strip())
    depth = collections.defaultdict(list)
    with open(depth_txt) as fh:
        for line in fh:
            g, _pos, d = line.split()
            depth[g].append(int(d))
    het = collections.Counter()
    with open(calls_vcf) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f[3]) != 1 or any(len(a) != 1 for a in f[4].split(",")):
                continue  # SNPs only
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            gt = fmt.get("GT", "0/0").replace("|", "/")
            if gt.split("/")[0] == gt.split("/")[-1]:
                continue  # homozygous call
            ad = [int(x) for x in fmt.get("AD", "0,0").split(",") if x != "."]
            dp = sum(ad)
            if dp < min_dp or len(ad) < 2:
                continue
            if sorted(ad)[-2] / dp < min_af:
                continue
            het[f[0]] += 1
    flags = set()
    if flags_txt:
        with open(flags_txt) as fh:
            flags = {x.strip() for x in fh if x.strip()}
    rows = []
    for g, n in lengths.items():
        d = depth.get(g, [0])
        md = sum(d) / len(d)
        cov = sum(1 for x in d if x >= min_dp)
        pct = 100 * het[g] / cov if cov else float("nan")
        rows.append({"gene": g, "length": n, "het_sites": het[g], "pct_het": f"{pct:.4f}",
                     "mean_depth": f"{md:.1f}", "paralog_flag": int(g in flags)})
    return rows


def write_gene_table(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HEADER, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_gene_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _het_metrics(rows):
    v = [float(r["pct_het"]) for r in rows if str(r["pct_het"]).lower() != "nan"]
    if not v:
        return math.nan, math.nan
    return 100 * sum(x > 0 for x in v) / len(v), statistics.mean(v)


def sample_features(rows):
    """Per-sample features used by the model (see model.json for definitions)."""
    if not rows:
        raise ValueError("empty gene table")
    n = len(rows)
    n_par = sum(int(r["paralog_flag"]) == 1 for r in rows)
    depth = statistics.mean(float(r["mean_depth"]) for r in rows)
    lh_all, ad_all = _het_metrics(rows)
    lh, ad = _het_metrics([r for r in rows if int(r["paralog_flag"]) == 0])
    return {
        "genes_recovered": n,
        "n_paralog_genes": n_par,
        "mean_depth": depth,
        "locus_het": lh_all,
        "allele_div": ad_all,
        "locus_het_noparalog": lh,
        "allele_div_noparalog": ad,
        "par_rate": n_par / n,
        "log_depth": math.log(depth) if depth > 0 else math.nan,
    }
