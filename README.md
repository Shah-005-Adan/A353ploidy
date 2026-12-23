# A353ploidy

Screen Angiosperms353 target-capture samples for polyploidy.

A353ploidy takes a sample that has already been assembled with
[HybPiper](https://github.com/mossmatters/HybPiper). It maps the reads back to that sample's own recovered genes, counts heterozygous sites and paralogue warnings, and returns the probability that the sample is polyploid.

The model is a logistic regression on five features. It was trained on 65 Patagonian angiosperms with known chromosome counts (30 families) and evaluated in two ways:

| Evaluation | AUC | Accuracy |
|---|---|---|
| Cross-validation with whole families held out (65 species) | 0.85 | 0.78 (balanced) |
| Independent PAFTOL species, model applied unchanged (47 species, 18 families) | 0.92 | 0.89 |

On the PAFTOL test set, all 12 species with P ≤ 0.2 were diploid and 7 of 9 with P ≥ 0.8 were polyploid.

> **Use it as a screen, not a karyotype.** The signal is allelic divergence, not chromosome number. Highly heterozygous outcrossing diploids, apomictic complexes and genera with high base numbers of ancient polyploid origin (e.g. *Malus*, *Tilia*) can score as polyploid. Tetraploids with little allelic divergence can score as diploid. Confirm calls with flow cytometry or chromosome counts.

## Installation

```bash
git clone https://github.com/<user>/A353ploidy.git
cd A353ploidy
pip install .
```

- **`predict`** needs only Python ≥ 3.8; there are no Python dependencies.
- **`call` and `run`** also need `bwa`, `samtools` and `bcftools` on `PATH`. For example: `conda install -c bioconda bwa samtools bcftools`.

The model was developed with HybPiper 2.3.4, BWA 0.7.19, SAMtools/BCFtools 1.25 and fastp 1.4.0.

## Usage

### 1. From reads plus a HybPiper sample folder

Run HybPiper first, with `--run_intronerate` recommended so that supercontigs are used. Then:

```bash
a353ploidy run -s SAMPLE -1 SAMPLE_R1.trimmed.fq.gz -2 SAMPLE_R2.trimmed.fq.gz \
               -d /path/to/hybpiper_output -o results -t 4
```

This writes two files:
- `results/SAMPLE.het.tsv`: per-gene heterozygosity table.
- `results/SAMPLE.ploidy.tsv`: the prediction.

`a353ploidy call` runs only the first step.

### 2. From existing per-gene tables

```bash
a353ploidy predict results/*.het.tsv -o ploidy_predictions.tsv
```

### Output columns

| Column | Meaning |
|---|---|
| `genes_recovered` | genes with a recovered sequence |
| `n_paralog_genes`, `par_rate` | genes with a HybPiper paralogue warning (count, fraction) |
| `mean_depth` | mean per-gene read depth |
| `locus_het_noparalog` | % of non-paralogue genes with ≥ 1 heterozygous site |
| `allele_div_noparalog` | mean % heterozygous sites per non-paralogue gene |
| `p_polyploid` | predicted probability of polyploidy |
| `call` | `diploid` (P ≤ 0.2), `polyploid` (P ≥ 0.8), `uncertain`, or `not_scored` (< 100 genes) |
| `warnings` | low recovery, or features outside the training range |

`a353ploidy info` prints the model coefficients and training summary.

## Method

The procedure is the one used in the paper:
1. **Reference.** Build a per-sample reference from HybPiper supercontigs, falling back to exons where no supercontig exists.
2. **Map and call.** Map with BWA-MEM, then call variants with `bcftools mpileup -q 20 -Q 20 | bcftools call -mv --ploidy 2`.
3. **Count heterozygous sites.** A site counts if it is an SNP called heterozygous, with summed allele depth ≥ 10 and second-allele fraction ≥ 0.15.
4. **Per-gene value.** `pct_het` is the number of heterozygous sites divided by the number of positions with depth ≥ 10.
5. **Paralogue flags.** Taken from HybPiper's long-paralogue and contig-depth warnings.

Only the first 500,000 read pairs per sample (after fastp, Q ≥ 20, length ≥ 50) were used in training. Samples with fewer than 100 genes were re-assembled from 2,000,000 read pairs. Results are most reliable at similar depth (training range of mean depth: 13–239×).

The training data and the script that regenerates `model.json` are in `training/`.

## Tests

```bash
python tests/test_a353ploidy.py
```

The tests check two things:
- the per-gene summary reproduces the paper's tables exactly;
- predictions for six PAFTOL samples match the published validation probabilities.

## Citation

If you use A353ploidy, please cite:

> Shah, M. (2026). Universal target-capture data recover a transferable polyploidy signal across angiosperms but reveal no genomic signature of plant invasion. *Annals of Botany* (submitted).

and the software archive: Shah, M. (2026). A353ploidy v1.0.0. Zenodo. https://doi.org/10.5281/zenodo.25567769

Please also cite HybPiper (Johnson et al. 2016; Jackson et al. 2023), HybPhaser (Nauheimer et al. 2021), BWA, SAMtools/BCFtools and the Angiosperms353 probe set (Johnson et al. 2019).

## License

MIT
