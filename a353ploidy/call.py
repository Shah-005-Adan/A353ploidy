"""Map a sample's reads back to its own HybPiper genes and call variants.

Requires bwa, samtools and bcftools on PATH. Mirrors the paper's pipeline:
reference = supercontig per gene where available (HybPiper --run_intronerate
output), otherwise the FNA exon sequence; BWA-MEM; BCFtools mpileup with
mapping and base quality >= 20 and call -mv --ploidy 2.
"""
import glob
import os
import shutil
import subprocess

from .features import summarise_gene_table, write_gene_table

TOOLS = ("bwa", "samtools", "bcftools")


def check_tools():
    missing = [t for t in TOOLS if shutil.which(t) is None]
    if missing:
        raise SystemExit("A353ploidy call: missing required tools on PATH: " + ", ".join(missing))


def build_reference(sample_dir, sample, out_fa):
    n = 0
    with open(out_fa, "w") as out:
        for gdir in sorted(glob.glob(os.path.join(sample_dir, "*", ""))):
            g = os.path.basename(os.path.normpath(gdir))
            sc = os.path.join(gdir, sample, "sequences", "intron", f"{g}_supercontig.fasta")
            fna = os.path.join(gdir, sample, "sequences", "FNA", f"{g}.FNA")
            f = sc if (os.path.exists(sc) and os.path.getsize(sc) > 0) else fna
            if not os.path.exists(f) or os.path.getsize(f) == 0:
                continue
            with open(f) as fh:
                lines = fh.read().splitlines()
            out.write(f">{g}\n" + "\n".join(lines[1:]) + "\n")
            n += 1
    return n


def paralog_flags(sample_dir, sample, out_txt):
    flags = set()
    p1 = os.path.join(sample_dir, f"{sample}_genes_with_long_paralog_warnings.txt")
    p2 = os.path.join(sample_dir, f"{sample}_genes_with_paralog_warnings_by_contig_depth.csv")
    if os.path.exists(p1):
        with open(p1) as fh:
            flags |= {l.strip().split("-")[-1] for l in fh if l.strip()}
    if os.path.exists(p2):
        with open(p2) as fh:
            for l in fh:
                parts = [p.strip() for p in l.rstrip("\n").split(", ")]
                if len(parts) >= 2 and parts[-1].startswith("True"):
                    flags.add(parts[1].replace("gene ", ""))
    with open(out_txt, "w") as fh:
        fh.write("".join(f"{g}\n" for g in sorted(flags)))
    return flags


def _run(cmd, **kw):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def call_sample(sample, r1, r2, hybpiper_dir, outdir, threads=2, keep=False):
    """Run mapping + calling for one sample; returns the path of the per-gene table."""
    check_tools()
    sample_dir = os.path.join(os.path.abspath(hybpiper_dir), sample)
    if not os.path.isdir(sample_dir):
        raise SystemExit(f"HybPiper sample directory not found: {sample_dir}")
    wd = os.path.join(os.path.abspath(outdir), f"{sample}_a353ploidy_work")
    os.makedirs(wd, exist_ok=True)
    ref = os.path.join(wd, "ref.fa")
    if build_reference(sample_dir, sample, ref) == 0:
        raise SystemExit(f"No recovered genes found for {sample}")
    flags = os.path.join(wd, "flags.txt")
    paralog_flags(sample_dir, sample, flags)
    r1, r2 = os.path.abspath(r1), os.path.abspath(r2)
    bam, vcf, dep = (os.path.join(wd, x) for x in ("map.bam", "calls.vcf", "depth.txt"))
    _run(f"bwa index {ref} 2>/dev/null")
    _run(f"bwa mem -t {threads} {ref} {r1} {r2} 2>/dev/null | samtools sort -@ {threads} -o {bam} - 2>/dev/null")
    _run(f"samtools index {bam}")
    _run(f"bcftools mpileup -Ou -f {ref} -a AD,DP -d 10000 -q 20 -Q 20 {bam} 2>/dev/null "
         f"| bcftools call -mv -Ov --ploidy 2 2>/dev/null > {vcf}")
    _run(f"samtools depth -a {bam} > {dep}")
    rows = summarise_gene_table(ref, vcf, dep, flags)
    out = os.path.join(os.path.abspath(outdir), f"{sample}.het.tsv")
    write_gene_table(rows, out)
    if not keep:
        for f in glob.glob(os.path.join(wd, "map.bam*")) + glob.glob(ref + ".*"):
            os.remove(f)
    return out
