# ChemOrigin model

Final ChemOrigin model (multinomial logistic regression on 1,747 compound classes) for predicting
whether a compound is of anthropogenic origin (AC), of natural origin (NC), or both (hybrid).
The files are created by chapter 310 of `ChemOrigin.ipynb`.

| File | Content |
|---|---|
| `ChemOrigin_model.joblib` | fitted scikit-learn model |
| `ChemOrigin_features.csv` | the 1,747 compound classes (CCs) used by the model, in model order |
| `ChemOrigin_coefficients.csv` | intercepts and coefficients per class (to use the model without scikit-learn) |
| `predict_chemorigin.py` | prediction script |
| `example_input.csv`, `example_output.csv` | five non-target LC-HRMS features of the case study (samples from the contaminated site Trottheide) and their predictions |

## Input

A CSV file with one row per compound and CC (columns `ID`, `compound_class`), e.g.

```
ID,compound_class
peak_1,Organic compounds
peak_1,Benzenoids
peak_1,Benzene and substituted derivatives
```

- CC names are ClassyFire class names.
- As in the training data, each compound must carry **all** its ClassyFire classes, including all
  parent classes of the ClassyFire taxonomy. For CCs predicted by SIRIUS/CANOPUS, this study used a
  probability threshold of 0.8 and added missing parent classes from the ClassyFire taxonomy
  (see `030_reference_standards.R` or `050_trottheide.R`).
- CCs not used by the model are ignored; compounds without any CC used by the model are reported.

## Usage

```
python predict_chemorigin.py example_input.csv my_output.csv
```

Output: probabilities `P_AC`, `P_NC`, `P_hybrid`, the assigned class (`AC`, `NC`, `hybrid`, or
`unclassified` if no class reaches p ≥ 0.5) and the number of CCs used per compound.
`my_output.csv` should be identical to `example_output.csv`.

The model was fitted with Python 3.11.15, scikit-learn 1.6.1, NumPy 2.4.6, SciPy 1.17.1 and pandas 2.3.3.
Loading `ChemOrigin_model.joblib` requires scikit-learn 1.6.1 (other versions may fail to load the file
or give a warning); `ChemOrigin_coefficients.csv` can be used with any version (see below).

## Without scikit-learn

With `x` the binary vector of the 1,747 CCs (1 = CC present) in the order of `ChemOrigin_features.csv`:
`z_k = intercept_k + Σ_j x_j · coef_jk` for each class k, and `P_k = exp(z_k) / Σ_l exp(z_l)` (softmax).
