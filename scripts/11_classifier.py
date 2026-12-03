#!/usr/bin/env python3
"""11. Classifier, part 2 (Python): train on TCGA, test once on GSE15852.

Question: does a small gene set picked from TCGA RNA-seq still separate tumor from
normal tissue in a microarray dataset from different patients?

Features: for each sample, the 50 selected genes are replaced by their ranks
within that sample (1 = lowest), divided by 50. Ranks put RNA-seq counts and
microarray intensities on a common scale, and nothing is fitted across samples,
so no information from GSE15852 can reach training.

Order of work (the order matters, and the script enforces it):
  1. 5-fold cross-validation inside TCGA. Each fold uses the genes selected from
     its own training samples (script 10). Settings are tuned with an inner
     3-fold cross-validation on the training samples.
  2. The final models are tuned and trained on all TCGA samples.
  3. Only then is GSE15852 read, and the final models are applied to it once.

Input:  data/processed/cv_folds.tsv, classifier_tcga_counts.tsv, classifier_gse_values.tsv,
        gse15852_samples.tsv, results/tables/classifier_features.tsv
Output: results/tables/classifier_cv_folds.tsv, classifier_cv_predictions.tsv,
        classifier_external_predictions.tsv, classifier_final_model.tsv,
        results/numbers/11_classifier.json
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, confusion_matrix, roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
NUMBERS = ROOT / "results" / "numbers"
SEED = 20261202
AUC_TARGET = 0.90   # success rule from the proposal

MODELS = {
    # L1 penalty keeps a short list of genes. Balanced weights because TCGA has
    # about ten tumors for every normal sample.
    "l1_logistic": (
        # l1_ratio=1 is the L1 (lasso) penalty. The liblinear solver shuffles the
        # features as it works, so it needs the seed too.
        LogisticRegression(l1_ratio=1, solver="liblinear", class_weight="balanced", max_iter=5000,
                           random_state=SEED),
        {"C": [0.01, 0.03, 0.1, 0.3, 1, 3, 10]},
    ),
    "random_forest": (
        RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=SEED, n_jobs=1),
        {"max_depth": [None, 3, 5], "min_samples_leaf": [1, 5]},
    ),
}


def rank_features(values):
    """Rank the genes within each sample. `values` is samples x genes."""
    return rankdata(values, axis=1, method="average") / values.shape[1]


def tune_and_fit(model, grid, X, y, groups):
    """Inner 3-fold cross-validation (patients kept together), then refit on all of X."""
    inner = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=SEED)
    search = GridSearchCV(model, grid, scoring="roc_auc", cv=list(inner.split(X, y, groups)), refit=True, n_jobs=1)
    search.fit(X, y)
    return search


def metrics(y, prob):
    pred = (prob >= 0.5).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    return {"auc": roc_auc_score(y, prob), "balanced_accuracy": balanced_accuracy_score(y, pred),
            "sensitivity": tp / (tp + fn), "specificity": tn / (tn + fp),
            "tp": int(tp), "fn": int(fn), "tn": int(tn), "fp": int(fp)}


def bootstrap_auc_ci(y, prob, patients, n_boot=2000):
    """95% interval for the AUC, resampling patients (both samples of a patient stay together)."""
    rng = np.random.default_rng(SEED)
    ids = np.unique(patients)
    rows = {p: np.flatnonzero(patients == p) for p in ids}
    aucs = []
    for _ in range(n_boot):
        take = np.concatenate([rows[p] for p in rng.choice(ids, size=len(ids), replace=True)])
        aucs.append(roc_auc_score(y[take], prob[take]))
    return np.percentile(aucs, [2.5, 97.5])


def main():
    folds = pd.read_csv(PROC / "cv_folds.tsv", sep="\t")
    feats = pd.read_csv(TABLES / "classifier_features.tsv", sep="\t")
    counts = pd.read_csv(PROC / "classifier_tcga_counts.tsv", sep="\t", index_col=0)   # genes x samples
    folds = folds.set_index("sample").loc[counts.columns]
    y = (folds["condition"] == "tumor").astype(int).to_numpy()
    groups = folds["patient"].to_numpy()
    fold_id = folds["fold"].to_numpy()

    # ---------- 1. cross-validation inside TCGA ----------
    fold_rows, pred_rows = [], []
    for k in sorted(np.unique(fold_id)):
        genes = feats.loc[feats["set"] == f"fold{k}", "ensembl"].tolist()
        X = rank_features(counts.loc[genes].T.to_numpy())
        train, test = fold_id != k, fold_id == k
        assert not set(groups[train]) & set(groups[test]), "a patient is in both training and test"
        for name, (model, grid) in MODELS.items():
            search = tune_and_fit(model, grid, X[train], y[train], groups[train])
            prob = search.predict_proba(X[test])[:, 1]
            fold_rows.append({"fold": int(k), "model": name, "n_test": int(test.sum()),
                              "n_test_normal": int((y[test] == 0).sum()),
                              "best_params": json.dumps(search.best_params_), **metrics(y[test], prob)})
            pred_rows += [{"sample": s, "fold": int(k), "model": name, "tumor": int(t), "prob_tumor": float(p)}
                          for s, t, p in zip(counts.columns[test], y[test], prob)]
    cv = pd.DataFrame(fold_rows)
    cv_pred = pd.DataFrame(pred_rows)
    cv.to_csv(TABLES / "classifier_cv_folds.tsv", sep="\t", index=False)
    cv_pred.to_csv(TABLES / "classifier_cv_predictions.tsv", sep="\t", index=False)

    # ---------- 2. final models on all of TCGA ----------
    final = feats[feats["set"] == "final"].reset_index(drop=True)
    X_all = rank_features(counts.loc[final["ensembl"]].T.to_numpy())
    final_models = {name: tune_and_fit(model, grid, X_all, y, groups) for name, (model, grid) in MODELS.items()}
    coef = final_models["l1_logistic"].best_estimator_.coef_.ravel()
    importance = final_models["random_forest"].best_estimator_.feature_importances_
    model_table = final[["rank", "ensembl", "entrez", "gene_name", "wald_stat", "direction"]].copy()
    model_table["l1_coefficient"] = coef
    model_table["rf_importance"] = importance
    model_table.to_csv(TABLES / "classifier_final_model.tsv", sep="\t", index=False)

    # ---------- 3. GSE15852: read now, used once ----------
    gse = pd.read_csv(PROC / "classifier_gse_values.tsv", sep="\t")
    gse_samples = pd.read_csv(PROC / "gse15852_samples.tsv", sep="\t").set_index("gsm")
    assert gse["ensembl"].tolist() == final["ensembl"].tolist(), "gene order differs between TCGA and GSE15852"
    values = gse.drop(columns=["ensembl", "entrez"])
    X_gse = rank_features(values.T.to_numpy())
    y_gse = (gse_samples.loc[values.columns, "condition"] == "tumor").astype(int).to_numpy()
    ext_rows, ext = [], {}
    for name, search in final_models.items():
        prob = search.predict_proba(X_gse)[:, 1]
        ext[name] = metrics(y_gse, prob)
        ext[name]["auc_ci"] = bootstrap_auc_ci(y_gse, prob, gse_samples.loc[values.columns, "patient"].to_numpy())
        ext_rows += [{"sample": s, "model": name, "tumor": int(t), "prob_tumor": float(p)}
                     for s, t, p in zip(values.columns, y_gse, prob)]
    pd.DataFrame(ext_rows).to_csv(TABLES / "classifier_external_predictions.tsv", sep="\t", index=False)

    numbers = {"clf.auc_target": AUC_TARGET, "clf.bootstrap_resamples": 2000, "clf.tcga_samples": int(len(y)),
               "clf.tcga_tumor": int(y.sum()), "clf.tcga_normal": int((y == 0).sum()),
               "clf.gse_samples": int(len(y_gse))}
    for name in MODELS:
        c = cv[cv["model"] == name]
        pooled = cv_pred[cv_pred["model"] == name]
        m = metrics(pooled["tumor"].to_numpy(), pooled["prob_tumor"].to_numpy())
        numbers.update({
            f"clf.{name}.cv_auc_mean": round(float(c["auc"].mean()), 4),
            f"clf.{name}.cv_auc_min": round(float(c["auc"].min()), 4),
            f"clf.{name}.cv_auc_pooled": round(m["auc"], 4),
            f"clf.{name}.cv_balanced_accuracy": round(m["balanced_accuracy"], 4),
            f"clf.{name}.cv_sensitivity": round(m["sensitivity"], 4),
            f"clf.{name}.cv_specificity": round(m["specificity"], 4),
            f"clf.{name}.final_params": json.dumps(final_models[name].best_params_),
            f"clf.{name}.gse_auc": round(ext[name]["auc"], 4),
            f"clf.{name}.gse_auc_ci95_low": round(float(ext[name]["auc_ci"][0]), 3),
            f"clf.{name}.gse_auc_ci95_high": round(float(ext[name]["auc_ci"][1]), 3),
            f"clf.{name}.gse_balanced_accuracy": round(ext[name]["balanced_accuracy"], 4),
            f"clf.{name}.gse_sensitivity": round(ext[name]["sensitivity"], 4),
            f"clf.{name}.gse_specificity": round(ext[name]["specificity"], 4),
            f"clf.{name}.gse_true_positive": ext[name]["tp"], f"clf.{name}.gse_false_negative": ext[name]["fn"],
            f"clf.{name}.gse_true_negative": ext[name]["tn"], f"clf.{name}.gse_false_positive": ext[name]["fp"],
            f"clf.{name}.gse_meets_auc_target": bool(ext[name]["auc"] >= AUC_TARGET),
        })
    numbers["clf.l1_logistic.genes_with_nonzero_coefficient"] = int((coef != 0).sum())
    # The proposal's target (AUC of at least 0.90 on GSE15852) did not say which model
    # it applies to, so both are counted and both are reported.
    numbers["clf.models_tested"] = len(MODELS)
    numbers["clf.models_meeting_auc_target"] = int(sum(ext[name]["auc"] >= AUC_TARGET for name in MODELS))
    (NUMBERS / "11_classifier.json").write_text(json.dumps(numbers, indent=1))
    print(cv.drop(columns=["best_params"]).round(3).to_string(index=False))
    print(json.dumps(numbers, indent=1))


if __name__ == "__main__":
    main()
