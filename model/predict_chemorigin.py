"""
Predict the origin of compounds (anthropogenic, natural, hybrid) from their compound classes (CCs)
with the ChemOrigin model.

Input: CSV file with one row per compound and CC, columns "ID" and "compound_class".
       The CCs must be ClassyFire classes, including all parent classes of the ClassyFire
       taxonomy (as used for the training data). CCs not used by the model are ignored.
Output: CSV file with one row per compound: class probabilities and the assigned class
       (assigned only if one class reaches p >= 0.5, otherwise "unclassified").

Usage:
    python predict_chemorigin.py input.csv output.csv

Requires scikit-learn 1.6.1 (version used to fit the model; see README.md).
"""

import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

MODEL_DIR = Path(__file__).resolve().parent
THRESHOLD = 0.5
CLASS_LABELS = {"anthropogenic": "AC", "natural": "NC", "both": "hybrid"}


def predict(df_long: pd.DataFrame) -> pd.DataFrame:
    model = joblib.load(MODEL_DIR / "ChemOrigin_model.joblib")
    features = pd.read_csv(MODEL_DIR / "ChemOrigin_features.csv")["compound_class"].to_numpy()
    col_index = {cc: j for j, cc in enumerate(features)}

    df_long = df_long[["ID", "compound_class"]].drop_duplicates()
    ids = df_long["ID"].drop_duplicates().to_numpy()
    row_index = {i: r for r, i in enumerate(ids)}

    # Binary matrix (compound x CC) in the column order used for fitting the model
    known = df_long[df_long["compound_class"].isin(col_index)]
    X = csr_matrix(
        (np.ones(len(known)),
         (known["ID"].map(row_index).to_numpy(), known["compound_class"].map(col_index).to_numpy())),
        shape=(len(ids), len(features)),
    )

    proba = model.predict_proba(X)
    p_max = proba.max(axis=1)
    assigned = np.where(p_max >= THRESHOLD, model.classes_[proba.argmax(axis=1)], "unclassified")

    out = pd.DataFrame({"ID": ids})
    for cls in ["anthropogenic", "natural", "both"]:
        out[f"P_{CLASS_LABELS[cls]}"] = proba[:, list(model.classes_).index(cls)]
    out["assigned_class"] = [CLASS_LABELS.get(c, c) for c in assigned]
    out["n_CCs_used"] = np.asarray(X.sum(axis=1)).ravel().astype(int)

    # Compounds without any CC used by the model get the prior of the model only
    n_none = int((out["n_CCs_used"] == 0).sum())
    if n_none:
        print(f"Warning: {n_none} compound(s) without any CC used by the model.")
    return out


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: python predict_chemorigin.py input.csv output.csv")
    result = predict(pd.read_csv(sys.argv[1]))
    result.to_csv(sys.argv[2], index=False)
    print(f"Predictions for {len(result)} compounds written to {sys.argv[2]}")
