"""Apply the bundled logistic model (pure Python, no scikit-learn needed)."""
import json
import math
import os

MODEL_PATH = os.path.join(os.path.dirname(__file__), "model.json")


def load_model(path=MODEL_PATH):
    with open(path) as fh:
        return json.load(fh)


def predict_proba(features, model=None):
    model = model or load_model()
    z = model["intercept"]
    for name, mu, sd, b in zip(model["features"], model["scaler_mean"], model["scaler_scale"], model["coef"]):
        x = features[name]
        if x is None or (isinstance(x, float) and math.isnan(x)):
            return math.nan
        z += b * (x - mu) / sd
    return 1.0 / (1.0 + math.exp(-z))


def classify(p, model=None):
    model = model or load_model()
    t = model["thresholds"]
    if math.isnan(p):
        return "NA"
    if p <= t["diploid_max"]:
        return "diploid"
    if p >= t["polyploid_min"]:
        return "polyploid"
    return "uncertain"


def warnings_for(features, model=None, min_genes=100):
    model = model or load_model()
    w = []
    if features["genes_recovered"] < min_genes:
        w.append(f"low_recovery(<{min_genes}_genes)")
    for name, (lo, hi) in model["training"]["feature_ranges"].items():
        x = features.get(name)
        if x is not None and not math.isnan(x) and (x < lo or x > hi):
            w.append(f"{name}_outside_training_range")
    return w
