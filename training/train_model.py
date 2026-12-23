#!/usr/bin/env python3
"""Regenerate a353ploidy/model.json coefficients from training/training_set.tsv.
Requires numpy, pandas and scikit-learn (training only; the tool itself has no dependencies)."""
import json, os
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["allele_div_noparalog", "locus_het_noparalog", "par_rate", "log_depth", "genes_recovered"]
t = pd.read_csv(os.path.join(HERE, "training_set.tsv"), sep="\t")
t["par_rate"] = t.n_paralog_genes / t.genes_recovered
t["log_depth"] = np.log(t.mean_depth)
m = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, class_weight="balanced", max_iter=2000)).fit(t[COLS], t.polyploid)
path = os.path.join(HERE, "..", "a353ploidy", "model.json")
model = json.load(open(path))
new = dict(scaler_mean=m[0].mean_.tolist(), scaler_scale=m[0].scale_.tolist(), coef=m[1].coef_[0].tolist(), intercept=float(m[1].intercept_[0]))
diff = max(abs(a - b) for k in ("coef", "scaler_mean", "scaler_scale") for a, b in zip(model[k], new[k]))
print(f"max difference from bundled model: {diff:.2e}")
if os.environ.get("WRITE"):
    model.update(new); json.dump(model, open(path, "w"), indent=2); print("model.json updated")
