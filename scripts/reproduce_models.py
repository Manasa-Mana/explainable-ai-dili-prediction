"""Reproduce the baseline ML evaluations from the frozen descriptor snapshot."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import sklearn
from sklearn.base import clone
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, precision_score,
                             recall_score, f1_score, roc_auc_score, confusion_matrix)
from sklearn.model_selection import (train_test_split, GroupShuffleSplit, StratifiedKFold,
                                     StratifiedGroupKFold, cross_validate)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
FEATURES = ["MolWt", "LogP", "TPSA", "HBD", "HBA", "RotatableBonds",
            "AromaticRings", "RingCount", "HeavyAtomCount", "FractionCSP3",
            "LabuteASA", "MolMR"]

def evaluate(model, X, y):
    predictions = model.predict(X)
    probability = model.predict_proba(X)[:, 1]
    tn, fp, fn, tp = confusion_matrix(y, predictions, labels=[0, 1]).ravel()
    return {
        "Accuracy": accuracy_score(y, predictions),
        "Balanced Accuracy": balanced_accuracy_score(y, predictions),
        "Precision": precision_score(y, predictions, zero_division=0),
        "Sensitivity": recall_score(y, predictions, zero_division=0),
        "Specificity": tn / (tn + fp),
        "F1 Score": f1_score(y, predictions, zero_division=0),
        "ROC-AUC": roc_auc_score(y, probability),
    }

def validate_groups(groups, y, train, test):
    assert not (set(groups.iloc[train]) & set(groups.iloc[test]))
    assert y.iloc[train].nunique() == y.iloc[test].nunique() == 2

def main(output):
    output.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(ROOT / "data" / "DILI_Final_Dataset_With_Scaffolds.csv")
    X, y, groups = data[FEATURES], data["DILI_Target"], data["Scaffold"]
    assert len(data) == data["Standardised_SMILES"].nunique() == 277
    assert y.value_counts().to_dict() == {1: 150, 0: 127}
    assert groups.nunique() == 207
    assert np.isfinite(X.to_numpy()).all()
    models = {
        "Dummy Classifier": DummyClassifier(strategy="most_frequent"),
        "Logistic Regression": Pipeline([
            ("scaler", StandardScaler()),
            ("classifier", LogisticRegression(max_iter=2000, random_state=42))
        ]),
        "Random Forest": RandomForestClassifier(n_estimators=200, random_state=42, n_jobs=1),
    }
    rt, rv = train_test_split(np.arange(len(data)), test_size=0.2, random_state=42, stratify=y)
    st, sv = next(GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=42).split(X, y, groups))
    validate_groups(groups, y, st, sv)
    for label, train, test in [("Random_Split", rt, rv), ("Scaffold", st, sv)]:
        results = []
        for name, estimator in models.items():
            model = clone(estimator).fit(X.iloc[train], y.iloc[train])
            results.append({"Model": name, **evaluate(model, X.iloc[test], y.iloc[test])})
        pd.DataFrame(results).set_index("Model").to_csv(output / f"DILI_{label}_Model_Results.csv")

    scoring = {"Accuracy": "accuracy", "Balanced_Accuracy": "balanced_accuracy",
               "ROC_AUC": "roc_auc", "Sensitivity": "recall", "F1": "f1"}
    random_cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    scaffold_cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    for train, test in scaffold_cv.split(X, y, groups):
        validate_groups(groups, y, train, test)
    results = []
    for name, model in models.items():
        for strategy, cv, split_groups in [("Random", random_cv, None), ("Scaffold", scaffold_cv, groups)]:
            scores = cross_validate(clone(model), X, y, groups=split_groups, cv=cv,
                                    scoring=scoring, n_jobs=1, error_score="raise")
            row = {"Model": name, "Validation": strategy}
            for metric in scoring:
                values = scores[f"test_{metric}"]
                row[f"{metric}_Mean"] = values.mean()
                row[f"{metric}_SD"] = values.std()
            results.append(row)
    cv_results = pd.DataFrame(results)
    cv_results.to_csv(output / "DILI_Cross_Validation_Results.csv", index=False)
    print("scikit-learn:", sklearn.__version__)
    print(cv_results[["Model", "Validation", "ROC_AUC_Mean", "ROC_AUC_SD"]].round(3).to_string(index=False))

    # Compare with original Colab artifacts without overwriting them.
    for file in ["DILI_Random_Split_Model_Results.csv", "DILI_Scaffold_Model_Results.csv", "DILI_Cross_Validation_Results.csv"]:
        original = pd.read_csv(ROOT / "results" / file)
        rerun = pd.read_csv(output / file)
        keys = ["Model", "Validation"] if "Validation" in original.columns else ["Model"]
        a, b = original.set_index(keys).sort_index(), rerun.set_index(keys).sort_index()
        delta = (a - b).abs().to_numpy().max()
        print(f"{file}: maximum absolute metric difference = {delta:.8f}")
    print("Results saved in", output)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "reproduced" / "models")
    main(parser.parse_args().output)
